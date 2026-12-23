#include <stdio.h>
#include <cerrno>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include "cmdline.h"
#include "common.h"
#include "options.h"
#include "unittest.h"
#include <iostream>
#include <unistd.h>
#include "repaq.h"
#include "util.h"

// Wait for both programs: successful xz output alone does not prove the
// encoder completed, and a successful decode cannot validate the xz trailer.
static int childExitCode(pid_t child) {
    if (child < 0) return -1;
    int status;
    pid_t waited;
    do {
        waited = waitpid(child, &status, 0);
    } while (waited < 0 && errno == EINTR);
    return waited == child && WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

static void redirectOrExit(int from, int to) {
    if (dup2(from, to) == -1) {
        perror("dup2");
        _exit(1);
    }
}

static int runWithXz(Options opt, int threads, int compression, int output = -1) {
    const bool encode = opt.mode == REPAQ_COMPRESS;
    vector<string> args = {"xz", "-c"};
    if (encode) {
        if (threads > 1)
            args.push_back("-T" + to_string(threads));
        if (compression <= 4) {
            args.push_back("-" + to_string(compression + 5));
        } else {
            const uint32 mib = compression == 9 ? 1536 : (64u << (compression - 4));
            args.push_back("--lzma2=dict=" + to_string(mib * 1024u * 1024u));
        }
        if (compression >= 4 && threads > 1)
            cerr << "WARNING: xz may use a single thread at this compression level." << endl;
    } else {
        args.push_back("-d");
        args.push_back("--");
        args.push_back(opt.mode == REPAQ_COMPARE ? opt.rfqCompare : opt.in1);
    }
    vector<char*> argv;
    for (string& arg : args) argv.push_back(&arg[0]);
    argv.push_back(NULL);

    int stream[2];
    if (pipe(stream) == -1) {
        perror("pipe");
        return 1;
    }
    pid_t xz = fork();
    if (xz == 0) {
        if (encode) {
            redirectOrExit(stream[0], STDIN_FILENO);
            redirectOrExit(output, STDOUT_FILENO);
            close(output);
        } else {
            redirectOrExit(stream[1], STDOUT_FILENO);
        }
        close(stream[0]);
        close(stream[1]);
        execvp("xz", argv.data());
        perror("xz");
        _exit(127);
    }
    pid_t codec = xz < 0 ? -1 : fork();
    if (codec == 0) {
        if (encode) {
            close(output);
            redirectOrExit(stream[1], STDOUT_FILENO);
            opt.outputToSTDOUT = true;
            opt.out1 = "/dev/stdout";
        } else {
            redirectOrExit(stream[0], STDIN_FILENO);
            opt.inputFromSTDIN = true;
            (opt.mode == REPAQ_COMPARE ? opt.rfqCompare : opt.in1) = "/dev/stdin";
        }
        close(stream[0]);
        close(stream[1]);
        Repaq(&opt).run();
        if (opt.mode == REPAQ_COMPARE) {
            // A read mismatch stops comparison early. Let xz finish checking
            // the container without treating that normal return as a SIGPIPE.
            char buffer[65536];
            ssize_t n;
            do {
                n = read(STDIN_FILENO, buffer, sizeof(buffer));
            } while (n > 0 || (n < 0 && errno == EINTR));
            if (n < 0) _exit(1);
        }
        cout.flush();
        cerr.flush();
        _exit(0);
    }
    close(stream[0]);
    close(stream[1]);
    const int codecStatus = childExitCode(codec);
    if (childExitCode(xz) != 0) {
        cerr << "xz failed" << endl;
        return 1;
    }
    return codecStatus;
}

static int writeArchive(Options opt, int threads, int compression, int output, bool useXz) {
    if (useXz) return runWithXz(opt, threads, compression, output);
    pid_t codec = fork();
    if (codec == 0) {
        redirectOrExit(output, STDOUT_FILENO);
        close(output);
        opt.out1 = "/dev/stdout";
        Repaq(&opt).run();
        _exit(0);
    }
    return childExitCode(codec);
}

static int compressArchive(Options opt, int threads, int compression) {
    const bool useXz = ends_with(opt.out1, ".xz");
    const string destination = opt.out1;
    struct stat info;
    const bool exists = lstat(destination.c_str(), &info) == 0;
    if (!exists && errno != ENOENT) error_exit("Cannot inspect archive " + destination);
    if (exists && !S_ISREG(info.st_mode)) {
        // Preserve the target of a symlink, pipe or device. Its output cannot be rolled back.
        if (!useXz) {
            Repaq(&opt).run();
            return 0;
        }
        int output = open(destination.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0666);
        if (output < 0) error_exit("Cannot open archive output for " + destination);
        int status = runWithXz(opt, threads, compression, output);
        close(output);
        return status == 0 ? 0 : 1;
    }
    const size_t slash = destination.find_last_of('/');
    string temporary = destination.substr(0, slash == string::npos ? 0 : slash + 1) + ".repaq-XXXXXX";
    int output = mkstemp(&temporary[0]);
    if (output < 0) error_exit("Cannot open archive output for " + destination);
    const mode_t mask = umask(0);
    umask(mask);
    const mode_t mode = exists ? info.st_mode & 0777 : 0666 & ~mask;
    opt.nameLayoutPolicy = NameLayoutPolicy::DuringEncoding;
    int status = writeArchive(opt, threads, compression, output, useXz);
    if (status == NAME_LAYOUT_MISMATCH) {
        cerr << "Restarting archive with literal read names" << endl;
        if (ftruncate(output, 0) != 0 || lseek(output, 0, SEEK_SET) < 0) {
            status = 1;
        } else {
            opt.nameLayoutPolicy = NameLayoutPolicy::ForceLiteral;
            status = writeArchive(opt, threads, compression, output, useXz);
        }
    }
    if (status == 0 && fchmod(output, mode) < 0) status = 1;
    if (close(output) < 0) status = 1;
    if (status != 0) {
        unlink(temporary.c_str());
        error_exit("Cannot complete archive " + destination);
    }
    if (rename(temporary.c_str(), destination.c_str()) == -1) {
        unlink(temporary.c_str());
        error_exit("Cannot publish archive " + destination);
    }
    return 0;
}

int main(int argc, char* argv[]){
    // display version info if no argument is given
    if(argc == 1) {
        cerr << "repaq: repack FASTQ to a smaller binary file (.rfq)" << endl << "version " << VERSION_NUM << endl;
    }
    if (argc == 2 && strcmp(argv[1], "test")==0){
        UnitTest tester;
        tester.run();
        return 0;
    }
    if (argc == 2 && strcmp(argv[1], "--version")==0){
        cout << "repaq " << VERSION_NUM << endl;
        return 0;
    }
    cmdline::parser cmd;
    // input/output
    cmd.add<string>("in1", 'i', "input file name", false, "");
    cmd.add<string>("out1", 'o', "output file name", false, "");
    cmd.add<string>("in2", 'I', "read2 input file name when encoding paired-end FASTQ files", false, "");
    cmd.add<string>("out2", 'O', "read2 output file name when decoding to paired-end FASTQ files", false, "");
    cmd.add("compress", 'c', "compress input to output");
    cmd.add("decompress", 'd', "decompress input to output");
    cmd.add<int>("chunk", 'k' , "the chunk size (kilo bases) for encoding, default 1000=1000kb.", false, 1000);
    cmd.add("stdin", 0, "input from STDIN. If the STDIN is interleaved paired-end FASTQ, please also add --interleaved_in.");
    cmd.add("stdout", 0, "write to STDOUT. When decompressing PE data, this option will result in interleaved FASTQ output for paired-end input. Disabled by defaut.");
    cmd.add("interleaved_in", 0, "indicate that <in1> is an interleaved paired-end FASTQ which contains both read1 and read2. Disabled by defaut.");
    cmd.add("verify", 'v', "verify the output stream to ensure compression is correct.");
    cmd.add("fast_verify", 'f', "only verify part (10%) of the output stream to save time.");
    cmd.add("compare", 'p', "compare the files read by read to check the compression consistency. <rfq_to_compare> should be specified in this mode.");
    cmd.add<string>("rfq_to_compare", 'r', "the RFQ file to be compared with the input. This option is only used in compare mode.", false, "");
    cmd.add<string>("json_compare_result", 'j', "the file to store the comparison result. This is optional since the result is also printed on STDOUT.", false, "");
    // threading
    cmd.add<int>("thread", 't', "thread number for xz compression (default 1). When compression level (-z) is >= 4, no threading will be used.", false, 1);
    // compression level
    cmd.add<int>("compression", 'z', "compression level. Higher level means higher compression ratio, and more RAM usage (1~9), default 3.", false, 3);

    cmd.parse_check(argc, argv);

    if(argc == 1) {
        cerr << cmd.usage() <<endl;
        return 0;
    }
    

    Options opt;

    opt.in1 = cmd.get<string>("in1");
    opt.out1 = cmd.get<string>("out1");
    opt.in2 = cmd.get<string>("in2");
    opt.out2 = cmd.get<string>("out2");
    opt.rfqCompare = cmd.get<string>("rfq_to_compare");
    opt.jsonFileForCompare = cmd.get<string>("json_compare_result");
    opt.chunkSize = max(100, cmd.get<int>("chunk")) * 1000; // use at least 100Kb chunk
    opt.inputFromSTDIN = cmd.exist("stdin");
    opt.outputToSTDOUT = cmd.exist("stdout");
    opt.interleavedInput = cmd.exist("interleaved_in");
    int threadNum = cmd.get<int>("thread");
    threadNum = max(1, min(16, threadNum));
    int compression = cmd.get<int>("compression");
    compression = max(1, min(9, compression));
    opt.completeCheck = cmd.exist("verify");
    opt.fastCheck = cmd.exist("fast_verify");

    int modeNum = 0;
    if(cmd.exist("compress"))
        modeNum++;
    if(cmd.exist("decompress"))
        modeNum++;
    if(cmd.exist("compare"))
        modeNum++;
    if(modeNum > 1)
        error_exit("repaq can run in compress/decompress/compare mode, you can only choose any one mode.");
    
    if(cmd.exist("decompress"))  {
        opt.mode = REPAQ_DECOMPRESS;
    }
    else if(cmd.exist("compare"))  {
        opt.mode = REPAQ_COMPARE;
    } else {
        // compress is the default mode
        opt.mode = REPAQ_COMPRESS;
    }

    if(opt.mode == REPAQ_COMPRESS && opt.outputToSTDOUT && !opt.out1.empty()) {
        cerr << "Output to STDOUT, ignore --out1 = " << opt.out1 << endl;
        opt.out1 = "";
    }

    if(opt.mode == REPAQ_DECOMPRESS && opt.inputFromSTDIN && !opt.in1.empty()) {
        cerr << "Input from STDIN, ignore --in1 = " << opt.in1 << endl;
        opt.in1 = "";
    }

    if(opt.mode == REPAQ_COMPARE && opt.inputFromSTDIN && !opt.rfqCompare.empty()) {
        cerr << "Input from STDIN, ignore --rfq_to_compare = " << opt.rfqCompare << endl;
        opt.rfqCompare = "";
    }

    opt.validate();

    if(ends_with(opt.in1, ".xz") || ends_with(opt.rfqCompare, ".xz")) {
        if(opt.inputFromSTDIN)
            error_exit("STDIN cannot be read when the input is a .xz file");
    }

    if(ends_with(opt.out1, ".xz") ) {
        if(opt.outputToSTDOUT)
            error_exit("STDOUT cannot be written when the output is a .xz file");
    }

    if (opt.mode == REPAQ_COMPRESS && !opt.outputToSTDOUT)
        return compressArchive(opt, threadNum, compression);

    if ((opt.mode == REPAQ_DECOMPRESS && ends_with(opt.in1, ".xz")) ||
        (opt.mode == REPAQ_COMPARE && ends_with(opt.rfqCompare, ".xz")))
        return runWithXz(opt, threadNum, compression);

    Repaq(&opt).run();
    return 0;
}
