#include "rfqcodec.h"
#include <time.h>
#include "util.h"
#include "mginame.h"
#include <memory.h>
#include <sstream>
#include "endian.h"

// The RFQ header selects the coordinate layout for every chunk.
static FastqMeta nameForHeader(const string& name, RfqHeader* header) {
    if (header->nameLayout() != NameLayout::Literal) {
        FastqMeta meta;
        if (!parseNameLayout(header->nameLayout(), name, meta)) {
            cerr << "Read name does not match the template recorded in the RFQ header" << endl;
            exit(NAME_LAYOUT_MISMATCH);
        }
        return meta;
    }

    // Each of the two text fields has a one-byte length.
    if (name.size() > 510)
        error_exit("Read name exceeds the 510-byte literal name limit in RFQ v2");
    FastqMeta meta;
    meta.namePart1 = name.substr(0, 255);
    if (name.size() > 255)
        meta.namePart2 = name.substr(255);
    return meta;
}

// Check the same suffix substitution that the decoder makes for read 2.
static bool matchesMateSuffix(string left, const string& right, size_t pos, char replacement) {
    if (replacement != '\0') {
        if (pos >= left.size())
            return false;
        left[pos] = replacement;
    }
    return left == right;
}

RfqCodec::RfqCodec() {
    mHeader = NULL;
}

RfqCodec::~RfqCodec(){
}

void RfqCodec::setHeader(RfqHeader* header) {
    mHeader = header;
}

RfqHeader* RfqCodec::makeHeader(vector<Read*>& reads) {
    if(reads.size() == 0)
        return NULL;

    RfqHeader* header = new RfqHeader();
    NameLayout layout = detectNameLayout(reads.front()->mName);
    int maxReadLen = 0;

    string qualStr;

    for(int i=0; i<reads.size(); i++) {
        Read* r = reads[i];
        FastqMeta meta;
        if (layout != NameLayout::Literal && !parseNameLayout(layout, r->mName, meta))
            layout = NameLayout::Literal;
        maxReadLen = max(maxReadLen, r->length());
        qualStr += r->mQuality;
    }

    header->setNameLayout(layout);

    header->makeQualityTable(reads, layout != NameLayout::Literal);

    if(maxReadLen>65535)
        header->mReadLengthBytes = 4;
    if(maxReadLen>255)
        header->mReadLengthBytes = 2;
    else
        header->mReadLengthBytes = 1;

    mHeader = header;
    return header;
}

RfqHeader* RfqCodec::makeHeader(vector<ReadPair*>& pairs) {
    if(pairs.size() == 0)
        return NULL;

    vector<Read*> allReads;

    RfqHeader* header = new RfqHeader();
    NameLayout layout = detectNameLayout(pairs.front()->mLeft->mName);
    int maxReadLen = 0;

    bool supportInterleaved = true;
    int name2DiffPos = 0;
    char name2DiffChar = '\0';

    string qualStr;

    for(int i=0; i<pairs.size(); i++) {
        Read* r1 = pairs[i]->mLeft;
        Read* r2 = pairs[i]->mRight;
        allReads.push_back(r1);
        allReads.push_back(r2);
        qualStr += r1->mQuality;
        qualStr += r2->mQuality;
        FastqMeta meta1, meta2;
        if (layout != NameLayout::Literal &&
                (!parseNameLayout(layout, r1->mName, meta1) || !parseNameLayout(layout, r2->mName, meta2)))
            layout = NameLayout::Literal;
        maxReadLen = max(maxReadLen, r1->length());
        maxReadLen = max(maxReadLen, r2->length());

        if(layout == NameLayout::Literal)
            supportInterleaved = false;
        else if(supportInterleaved){
            if(i == 0) {
                if (meta1.namePart2.size() == meta2.namePart2.size()) {
                    for (size_t p = 0; p < meta1.namePart2.size(); ++p) {
                        if (meta1.namePart2[p] != meta2.namePart2[p]) {
                            name2DiffPos = p;
                            name2DiffChar = meta2.namePart2[p];
                            break;
                        }
                    }
                }
            }
            supportInterleaved = matchesMateSuffix(meta1.namePart2, meta2.namePart2,
                                                   name2DiffPos, name2DiffChar);
        }
    }

    if(supportInterleaved) {
        header->mSupportInterleaved = supportInterleaved;
        header->mName2DiffPos = name2DiffPos;
        header->mName2DiffChar = name2DiffChar;
        header->mFlags |= BIT_ENCODE_PE_BY_OVERLAP;
    }

    header->makeQualityTable(allReads, layout != NameLayout::Literal);

    header->setNameLayout(layout);

    header->mFlags |= BIT_PAIRED_END;

    if(maxReadLen>65535)
        header->mReadLengthBytes = 4;
    if(maxReadLen>255)
        header->mReadLengthBytes = 2;
    else
        header->mReadLengthBytes = 1;

    mHeader = header;
    return header;
}

RfqChunk* RfqCodec::encodeChunk(vector<ReadPair*>& pairs) {
    if(mHeader == NULL)
        makeHeader(pairs);

    if(mHeader == NULL)
        return NULL;
    
    vector<Read*> reads;
    for(int i=0; i<pairs.size(); i++) {
        ReadPair* pair = pairs[i];
        reads.push_back(pair->mLeft);
        reads.push_back(pair->mRight);
    }
    return encodeChunk(reads, true);
}

RfqChunk* RfqCodec::encodeChunk(vector<Read*>& reads, bool isPE) {
    int s = reads.size();
    if(s == 0)
        return NULL;

    if(mHeader == NULL)
        makeHeader(reads);

    bool readLenSame = true;
    bool name1LenSame = true;
    bool name2LenSame = true;
    bool strandLenSame = true;
    bool strandSame = true;
    bool laneSame = true;
    bool tileSame = true;
    bool name1Same = true;
    bool name2Same = true;
    bool read1SuffixSame = true;

    Read* r0 = reads[0];
    FastqMeta meta0 = nameForHeader(r0->mName, mHeader);

    int readLen0 = r0->length();
    int name1Len0 = meta0.namePart1.length();
    int name2Len0 = meta0.namePart2.length();
    int strandLen0 = r0->mStrand.length();
    string strand0 = r0->mStrand;
    uint8 lane0 = meta0.lane;
    uint16 tile0 = meta0.tile;
    string name10 = meta0.namePart1;
    string name20 = meta0.namePart2;

    uint32 totalReadLen = 0;
    uint32 totalName1Len = 0;
    uint32 totalName2Len = 0;
    uint32 totalStrandLen = 0;

    uint8* laneBuf = new uint8[s];
    memset(laneBuf, 0, sizeof(uint8)*s);
    uint16* tileBuf = new uint16[s];
    memset(tileBuf, 0, sizeof(uint16)*s);
    uint32* xBuf = new uint32[s];
    memset(xBuf, 0, sizeof(uint32)*s);
    uint32* yBuf = new uint32[s];
    memset(yBuf, 0, sizeof(uint32)*s);

    // in this BIT_PE_INTERLEAVED mode
    // the reads are paired-end, interleaved, read2 sequence is reversed and complemented
    // tile, X and Y information are only stored once in odd read1
    // name2 are only stored once in read1, and name2 can be got by transfering read1 to read2 by replace 1 with 2 
    bool canBePeInterleaved = isPE && mHeader->supportInterleaved();


    string lastName2;
    uint32 lastX;
    uint32 lastY;
    uint16 lastTile;
    uint8 lastLane;
    const bool inferNFromQuality = !mHeader->encodeNPos();
    const char nQuality = mHeader->nBaseQual();
    for(int i=0; i<reads.size(); i++) {
        Read* r = reads[i];
        int rlen = r->length();
        if (inferNFromQuality) {
            // The decoder restores N exactly at positions with this quality.
            for (int p = 0; p < rlen; ++p) {
                if ((r->mSeq.mStr[p] == 'N') != (r->mQuality[p] == nQuality))
                    error_exit("Cannot encode this FASTQ losslessly: N positions disagree with the RFQ header's quality score");
            }
        }
        FastqMeta meta = nameForHeader(r->mName, mHeader);

        readLenSame &= readLen0 == rlen;
        name1LenSame &= name1Len0 == meta.namePart1.length();
        name2LenSame &= name2Len0 == meta.namePart2.length();
        strandLenSame &= strandLen0 == r->mStrand.length();
        strandSame  &= strand0 == r->mStrand;
        laneSame  &= lane0 == meta.lane;
        tileSame  &= tile0 == meta.tile;
        name1Same  &= name10 == meta.namePart1;
        name2Same &= name20 == meta.namePart2;
        if (canBePeInterleaved) {
            if (i % 2 == 0) {
                lastName2 = meta.namePart2;
                read1SuffixSame &= name20 == meta.namePart2;
            } else {
                canBePeInterleaved = matchesMateSuffix(lastName2, meta.namePart2,
                    mHeader->mName2DiffPos, mHeader->mName2DiffChar);
            }
        }

        laneBuf[i] = meta.lane;
        tileBuf[i] = meta.tile;
        xBuf[i] = meta.x;
        yBuf[i] = meta.y;

        if(canBePeInterleaved) {
            // read2, check its consistent with read1
            if(i%2 == 1) {
                canBePeInterleaved &= lastLane == meta.lane;
                canBePeInterleaved &= lastTile == meta.tile;
                canBePeInterleaved &= lastX == meta.x;
                canBePeInterleaved &= lastY == meta.y;
            } else {
                lastLane = meta.lane;
                lastTile = meta.tile;
                lastX = meta.x;
                lastY = meta.y;
            }
        }

        totalReadLen += rlen;
        totalName1Len += meta.namePart1.length();
        totalName2Len += meta.namePart2.length();
        totalStrandLen += r->mStrand.length();
    }


    bool encodeOverlap = canBePeInterleaved && (mHeader->mFlags & BIT_ENCODE_PE_BY_OVERLAP);
    if(canBePeInterleaved) {
        name2Same = read1SuffixSame;
        for(int p=0; p<s/2; p++) {
            // only keep read1
            laneBuf[p] = laneBuf[p*2];
            tileBuf[p] = tileBuf[p*2];
            xBuf[p] = xBuf[p*2];
            yBuf[p] = yBuf[p*2];
        }
    }

    uint8* readLenBuf = NULL;
    if(!readLenSame) 
        readLenBuf = new uint8[mHeader->mReadLengthBytes * s];
    uint16* readLenBuf16 = (uint16*)readLenBuf;
    uint32* readLenBuf32 = (uint32*)readLenBuf;

    uint8* name1LenBuf = NULL;
    if(!name1LenSame)
        name1LenBuf = new uint8[s];
    uint8* name2LenBuf = NULL;
    if(!name2LenSame)
        name2LenBuf = new uint8[s];
    uint8* strandLenBuf = NULL;
    if(!strandLenSame)
        strandLenBuf = new uint8[s];

    char* name1Buf = NULL;
    if(!name1Same)
        name1Buf = new char[totalName1Len];
    char* name2Buf = NULL;
    if(!name2Same)
        name2Buf = new char[totalName2Len];
    char* strandBuf = NULL;
    if(!strandSame)
        strandBuf = new char[totalStrandLen];

    char* seqBufOriginal = new char[totalReadLen];
    memset(seqBufOriginal, 0, totalReadLen);
    uint8* qualBufOriginal = new uint8[totalReadLen];
    memset(qualBufOriginal, 0, totalReadLen);

    char* overlapBuf = NULL;
    if(encodeOverlap) {
        overlapBuf = new char[s/2];
        memset(overlapBuf, 0, s/2);
    }

    int name1Copied = 0;
    int name2Copied = 0;
    int strandCopied = 0;
    int seqCopied = 0;
    int qualCopied = 0;

    for(int i=0; i<reads.size(); i++) {
        Read* r = reads[i];
        int rlen = r->length();

        if(!readLenSame) {
            if(mHeader->mReadLengthBytes == 1)
                readLenBuf[i] = rlen;
            else if(mHeader->mReadLengthBytes == 2)
                readLenBuf16[i] = rlen;
            else
                readLenBuf32[i] = rlen;
        }

        if(!name1Same || !name2Same) {
            FastqMeta meta = nameForHeader(r->mName, mHeader);
            if(!name1Same) {
                int name1len = meta.namePart1.length();
                memcpy(name1Buf + name1Copied, meta.namePart1.c_str(), name1len);
                name1Copied += name1len;
                if(!name1LenSame)
                    name1LenBuf[i] = name1len;
            }
            if(!name2Same) {
                int name2len = meta.namePart2.length();
                memcpy(name2Buf + name2Copied, meta.namePart2.c_str(), name2len);
                name2Copied += name2len;
                if(!name2LenSame)
                    name2LenBuf[i] = name2len;
            }
        }

        if(!strandSame) {
            int strandlen = r->mStrand.length();
            memcpy(strandBuf + strandCopied, r->mStrand.c_str(), strandlen);
            strandCopied += strandlen;
            if(!strandLenSame)
                strandLenBuf[i] = strandlen;
        }

        int overlapped = 0;
        if(canBePeInterleaved) {
            // read2
            if(i%2 == 1) {
                r->changeToReverseComplement();
                if(encodeOverlap){
                    overlapped = overlap(reads[i-1]->mSeq.mStr, r->mSeq.mStr);
                    // shift it to be better fit the range [-127,127]
                    if(overlapped + mHeader->mOverlapShift > 127)
                        overlapped = 0;
                    if(overlapped + mHeader->mOverlapShift < -127)
                        overlapped = 0;
                    overlapBuf[i/2] = overlapped + mHeader->mOverlapShift;
                }
            }
        }

        if(overlapped == 0) {
            memcpy(seqBufOriginal + seqCopied, r->mSeq.mStr.c_str(), rlen);
            seqCopied += rlen;
        } else if(overlapped > 0) {
            // forward
            // R1R1R1R1
            //     R2R2R2R2
            memcpy(seqBufOriginal + seqCopied, r->mSeq.mStr.c_str()+overlapped, rlen - overlapped);
            seqCopied += rlen-overlapped;
        } else {
            // backward
            //     R1R1R1R1
            // R2R2R2R2
            memcpy(seqBufOriginal + seqCopied, r->mSeq.mStr.c_str(), rlen + overlapped);
            seqCopied += rlen+overlapped;
        }

        memcpy(qualBufOriginal + qualCopied, r->mQuality.c_str(), rlen);
        qualCopied += rlen;
    }

    int encodedSeqBufLen = (seqCopied + 3) / 4;
    char* seqBufEncoded = new char[encodedSeqBufLen];
    memset(seqBufEncoded, 0, encodedSeqBufLen);
    vector<uint8> qualBufEncoded;
    encodeSeqQual(seqBufOriginal, qualBufOriginal, seqBufEncoded, qualBufEncoded, seqCopied, qualCopied);

    // if we need to encode N pos, we use the same method as we encode single quality
    uint8* nPosBuf = NULL;
    uint32 nPosBufSize = 0;
    if(mHeader->encodeNPos()) {
        nPosBuf = new uint8[seqCopied];
        memset(nPosBuf, 0, seqCopied);
        nPosBufSize = encodeSingleQualByCol((uint8*)seqBufOriginal, 'N', nPosBuf, seqCopied, NULL);
    }

    delete[] seqBufOriginal;
    seqBufOriginal = NULL;
    delete[] qualBufOriginal;
    qualBufOriginal = NULL;

    RfqChunk* chunk = new RfqChunk(mHeader);

    chunk->mReads = reads.size();

    if(canBePeInterleaved)
        chunk->mFlags |= BIT_PE_INTERLEAVED;

    if(readLenSame) chunk->mFlags |= BIT_READ_LEN_SAME;
    if(name1LenSame) chunk->mFlags |= BIT_NAME1_LEN_SAME;
    if(name2LenSame) chunk->mFlags |= BIT_NAME2_LEN_SAME;
    if(strandLenSame) chunk->mFlags |= BIT_STRAND_LEN_SAME;
    if(strandSame) chunk->mFlags |= BIT_STRAND_SAME;
    if(laneSame) chunk->mFlags |= BIT_LANE_SAME;
    if(tileSame) chunk->mFlags |= BIT_TILE_SAME;
    if(name1Same) chunk->mFlags |= BIT_NAME1_SAME;
    if(name2Same) chunk->mFlags |= BIT_NAME2_SAME;

    chunk->mSeqBufSize = encodedSeqBufLen;
    chunk->mQualBufSize = qualBufEncoded.size();

    if(readLenSame) {
        chunk->mReadLenBuf = new uint8[mHeader->mReadLengthBytes];
        memcpy(chunk->mReadLenBuf, &readLen0, mHeader->mReadLengthBytes);
        chunk->mReadLenBufSize = mHeader->mReadLengthBytes;
    } else {
        chunk->mReadLenBuf = readLenBuf;
        chunk->mReadLenBufSize = mHeader->mReadLengthBytes * s;
    }

    if(name1LenSame) {
        chunk->mName1LenBuf = new uint8[1];
        chunk->mName1LenBuf[0] = name1Len0;
        chunk->mName1LenBufSize = 1;
    } else {
        chunk->mName1LenBuf = name1LenBuf;
        chunk->mName1LenBufSize = s;
    }

    if(name2LenSame) {
        chunk->mName2LenBuf = new uint8[1];
        chunk->mName2LenBuf[0] = name2Len0;
        chunk->mName2LenBufSize = 1;
    } else {
        chunk->mName2LenBuf = name2LenBuf;
        chunk->mName2LenBufSize = s;
    }

    if(strandLenSame) {
        chunk->mStrandLenBuf = new uint8[1];
        chunk->mStrandLenBuf[0] = strandLen0;
        chunk->mStrandLenBufSize = 1;
    } else {
        chunk->mStrandLenBuf = strandLenBuf;
        chunk->mStrandLenBufSize = s;
    }

    if(laneSame) {
        chunk->mLaneBuf = new uint8[1];
        chunk->mLaneBuf[0] = lane0;
        delete[] laneBuf;
        laneBuf = NULL;
        chunk->mLaneBufSize = 1;
    } else {
        chunk->mLaneBuf = laneBuf;
        if(canBePeInterleaved)
            chunk->mLaneBufSize = s/2;
        else
            chunk->mLaneBufSize = s;
    }

    if(tileSame) {
        chunk->mTileBuf = new uint16[1];
        chunk->mTileBuf[0] = tile0;
        delete[] tileBuf;
        tileBuf = NULL;
        chunk->mLaneBufSize = sizeof(uint16);
    } else {
        chunk->mTileBuf = tileBuf;
        if(canBePeInterleaved)
            chunk->mLaneBufSize = sizeof(uint16) * s/2;
        else
            chunk->mLaneBufSize = sizeof(uint16) * s;
    }

    // TODO
    if(mHeader->hasX()) {
        uint32 num = s;
        if(canBePeInterleaved)
            num /= 2;
        uint8* xBufEncoded = new uint8[num*3];
        uint32 xBufLen = encodeCoords(xBuf, xBufEncoded, num);
        chunk->mXBufSize = xBufLen;
        chunk->mXBuf = xBufEncoded;
    }
    if(mHeader->hasY()) {
        uint32 num = s;
        if(canBePeInterleaved)
            num /= 2;
        uint8* yBufEncoded = new uint8[num*3];
        uint32 yBufLen = encodeCoords(yBuf, yBufEncoded, num);
        chunk->mYBufSize = yBufLen;
        chunk->mYBuf = yBufEncoded;
    }
    delete[] xBuf;
    delete[] yBuf;

    if(name1Same) {
        chunk->mName1Buf = new char[name1Len0];
        memcpy(chunk->mName1Buf, name10.c_str(), name1Len0);
        chunk->mName1BufSize = name1Len0;
    } else {
        chunk->mName1Buf = name1Buf;
        chunk->mName1BufSize = totalName1Len;
    }

    if(name2Same) {
        chunk->mName2Buf = new char[name2Len0];
        memcpy(chunk->mName2Buf, name20.c_str(), name2Len0);
        chunk->mName2BufSize = name2Len0;
    } else {
        chunk->mName2Buf = name2Buf;
        chunk->mName2BufSize = totalName2Len;
    }

    if(strandSame) {
        chunk->mStrandBuf = new char[strandLen0];
        memcpy(chunk->mStrandBuf, strand0.c_str(), strandLen0);
        chunk->mStrandBufSize = strandLen0;
    } else {
        chunk->mStrandBuf = strandBuf;
        chunk->mStrandBufSize = totalStrandLen;
    }

    chunk->mSeqBuf = seqBufEncoded;

    chunk->mQualBuf = new uint8[chunk->mQualBufSize];
    memcpy(chunk->mQualBuf, qualBufEncoded.data(), chunk->mQualBufSize);

    if(encodeOverlap)
        chunk->mOverlapBuf = overlapBuf;

    if(mHeader->encodeNPos()) {
        chunk->mNPosBuf = new uint8[nPosBufSize];
        chunk->mNPosBufSize = nPosBufSize;
        memcpy(chunk->mNPosBuf, nPosBuf, nPosBufSize);
        delete[] nPosBuf;
    }

    chunk->calcTotalBufSize();

    return chunk;
}

void RfqCodec::encodeSeqQual(char* seq, uint8* qual, char* seqEncoded, vector<uint8>& qualEncoded, uint32 seqLen, uint32 quaLen) {
    // encode seq first
    for(int i=0; i<seqLen; i++) {
        char c = seq[i];
        uint8 val = 0;
        switch(c) {
            case 'G': val=0; break;
            case 'A': val=1; break;
            case 'T': val=2; break;
            case 'C': val=3; break;
            default: break;
        }
        int pos = i>>2;
        int offset = i & 0x03;
        val = val << (offset*2);
        seqEncoded[pos] |= val;

        // mask N base in quality string
        /*if(c == 'N') {
            qual[i] = -1;
        }*/
    }

    // dont encode qual
    if(mHeader->mFlags & BIT_DONT_ENCODE_QUAL) {
        qualEncoded.assign(qual, qual + quaLen);
    } else if (mHeader->mFlags & BIT_ENCODE_QUAL_BY_COL) {
        encodeQualByCol(qual, quaLen, qualEncoded);
    } else {
        qualEncoded.resize(quaLen);
        const uint32 size = encodeQualRunLenCoding(seq, qual, seqEncoded,
            reinterpret_cast<char*>(qualEncoded.data()), seqLen, quaLen);
        qualEncoded.resize(size);
    }
}

uint32 RfqCodec::encodeSingleQualByCol(uint8* qual, uint8 q, uint8* encoded, uint32 quaLen, bool* qualMask) {
    uint32 bufLen = 0;
    int last = -1;
    int cur = 0;

    while(cur<quaLen) {
        // get the pos matches this single qual
        while(qual[cur] != q) {
            cur++;
            if(cur >= quaLen)
                return bufLen;
        }

        if(qualMask)
            qualMask[cur] = true;

        // we get a consective q
        // find the consective len
        // encoded it with 110xxxxx, where xxxxx denotes the consective len (1 ~ 32)
        if(cur-last == 1 && cur > 1) {
            // get the consective len
            uint8 consectiveLen = 1;
            while(true) {
                if(cur + consectiveLen == quaLen || consectiveLen >= 32)
                    break;
                if(qual[cur + consectiveLen] == q) 
                    consectiveLen++;
                else
                    break;
            }
            // mask that this qual is normal, and is being processed
            if(qualMask)
                memset(qualMask + cur, true, sizeof(bool)*consectiveLen);
            // dec by another 1 to be encoded
            uint8 data = consectiveLen - 1;
            encoded[bufLen] =  data | 0xC0; //1100 0000
            bufLen++;
            cur += consectiveLen;
            last = cur - 1;

            continue;
        }

        // not consective
        int distance = cur - last;

        // encoded in 1 byte:0xxxxxxx
        if(distance <= 128) {
            uint8 data = distance -1;
            encoded[bufLen] = data;
            bufLen++;
            last = cur;
            cur++;
        }
        // encoded in 2 bytes: 10xxxxxx xxxxxxxx
        else if(distance <= (1<<14)) {
            uint16 data = distance - 1;
            uint8 byte0 = data >> 8;
            uint8 byte1 = data & 0xFF;
            byte0 |= 0x80; // 1000 0000
            encoded[bufLen] = byte0;
            encoded[bufLen+1] = byte1;
            bufLen+=2;
            last = cur;
            cur++;
        }
        // encoded in 4 bytes: 111xxxxx xxxxxxxx xxxxxxxx xxxxxxxx
        else {
            uint32 data = distance - 1;
            uint8 byte0 = data >> 24;
            uint8 byte1 = (data >> 16) & 0xFF;
            uint8 byte2 = (data >> 8) & 0xFF;
            uint8 byte3 = data & 0xFF;
            byte0 |= 0xE0; // 1110 0000
            encoded[bufLen] = byte0;
            encoded[bufLen+1] = byte1;
            encoded[bufLen+2] = byte2;
            encoded[bufLen+3] = byte3;
            bufLen+=4;
            last = cur;
            cur++;
        }
    }

    return bufLen;
}

void RfqCodec::encodeQualByCol(uint8* qual, uint32 quaLen, vector<uint8>& encoded) {
    const uint8 bins = mHeader->normalQualBins();
    uint8* binValues = mHeader->normalQualBuf();
    bool* normal = new bool[quaLen]();
    // For a single column, encoding a distance or run never takes more
    // bytes than the number of positions it covers.
    vector<uint8> column(quaLen);
    encoded.resize(bins * sizeof(uint32));
    for (uint8 i = 0; i < bins; ++i) {
        const uint32 bytes = encodeSingleQualByCol(qual, binValues[i], column.data(), quaLen, normal);
        const uint32 length = adaptToLittleEndian(bytes);
        memcpy(encoded.data() + i * sizeof(length), &length, sizeof(length));
        encoded.insert(encoded.end(), column.begin(), column.begin() + bytes);
    }

    const uint8 major = mHeader->majorQual();
    for (uint32 i = 0; i < quaLen; ++i) {
        if (!normal[i] && qual[i] != major) {
            encoded.push_back(qual[i]);
            const uint32 pos = adaptToLittleEndian(i);
            const uint8* bytes = reinterpret_cast<const uint8*>(&pos);
            encoded.insert(encoded.end(), bytes, bytes + sizeof(pos));
        }
    }
    delete[] normal;
    delete[] binValues;
}

uint32 RfqCodec::encodeQualRunLenCoding(char* seq, uint8* qual, char* seqEncoded, char* qualEncoded, uint32 seqLen, uint32 quaLen) {
    // encode quality
    uint32 qualBufLen = 0;
    char mq = mHeader->majorQual();
    int mqNumBits = mHeader->majorQualNumBits();
    int nqNumBits = mHeader->normalQualNumBits();
    int mqNumMax = (0x01 << mqNumBits);
    int nqNumMax = (0x01 << nqNumBits);
    char curQual = qual[0];
    int first = 0;
    int i=1;
    while(i < quaLen) {
        char q = qual[i];

        bool needRestart = false;
        if(q != curQual)
            needRestart = true;
        else {
            if(curQual == mq && i-first >= mqNumMax)
                needRestart = true;
            if(curQual != mq && i-first >= nqNumMax)
                needRestart = true;
        }

        if(needRestart) {
            // num = 0 means 1 continue
            uint8 num = i - first - 1;
            char qualBit = mHeader->qual2bit(curQual);
            uint8 enQual;
            if(curQual == mq) {
                enQual = qualBit | (num << (8 - mqNumBits));
            } else {
                enQual = qualBit | (num << (8 - nqNumBits));
            }
            qualEncoded[qualBufLen] = enQual;
            qualBufLen++;

            first = i;
            curQual = q;
        }

        i++;
    }
    // encode last one
    // num = 0 means 1 continue
    uint8 num = quaLen - first - 1;
    char qualBit = mHeader->qual2bit(curQual);
    uint8 enQual;
    if(curQual == mq) {
        enQual = qualBit | (num << (8 - mqNumBits));
    } else {
        enQual = qualBit | (num << (8 - nqNumBits));
    }
    qualEncoded[qualBufLen] = enQual;
    qualBufLen++;

    return qualBufLen;
}

void RfqCodec::decodeSeqQual(RfqChunk* chunk, string& seq, string& qual, uint32 len, uint32* readLenBuf) {
    if(len == 0)
        return;
    bool encodeOverlap = (chunk->mFlags & BIT_PE_INTERLEAVED) && (mHeader->mFlags & BIT_ENCODE_PE_BY_OVERLAP);

    uint32 decoded = 0;
    // decode sequence
    for(int i=0; i<chunk->mSeqBufSize; i++) {
        char seqEncoded = chunk->mSeqBuf[i];
        for(int b=0; b<4; b++) {
            char basebits = (seqEncoded & (0x03<<(b*2))) >> (b*2);
            char base = 'N';
            switch(basebits) {
                case 0: base = 'G'; break;
                case 1: base = 'A'; break;
                case 2: base = 'T'; break;
                case 3: base = 'C'; break;
                default: break;
            }
            if(decoded < len) {
                seq[decoded] = base;
                decoded++;
            } else 
                break;
        }
        if(decoded >= len)
            break;
    }

    // if N positions are encoded, we restore them use the same method as decoding single quality
    if(mHeader->encodeNPos()) {
        decodeSingleQualByCol(chunk->mNPosBuf, chunk->mNPosBufSize, 'N', seq, seq);
    }

    if(encodeOverlap) {
        const char* srcBuf = seq.c_str();
        char* dstBuf = new char[len];
        uint32 srcPos = 0;
        uint32 dstPos = 0;
        for(int r=0; r<chunk->mReads; r++) {
            uint32 rlen = readLenBuf[r];
            // read1
            if(r%2 == 0) {
                memcpy(dstBuf + dstPos, srcBuf + srcPos, rlen);
                dstPos += rlen;
                srcPos += rlen;
            }
            // read2
            else {
                int overlapped = chunk->mOverlapBuf[r/2];
                // shift it back to get the real overlap
                overlapped -= mHeader->mOverlapShift;
                if(overlapped == 0) {
                    memcpy(dstBuf + dstPos, srcBuf + srcPos, rlen);
                    dstPos += rlen;
                    srcPos += rlen;
                } else if(overlapped > 0) {
                    // copy the overlap
                    memcpy(dstBuf + dstPos, srcBuf + srcPos - overlapped, overlapped);
                    memcpy(dstBuf + dstPos + overlapped, srcBuf + srcPos, rlen - overlapped);
                    dstPos += rlen;
                    srcPos += rlen - overlapped;
                } else {
                    memcpy(dstBuf + dstPos, srcBuf + srcPos, rlen + overlapped);
                    int lastRlen = readLenBuf[r-1];
                    // copy the overlap
                    memcpy(dstBuf + dstPos + rlen + overlapped, srcBuf + srcPos - lastRlen, - overlapped);
                    dstPos += rlen;
                    srcPos += rlen + overlapped;
                }
            }
        }
        seq = string(dstBuf, len);
        delete dstBuf;
        dstBuf = NULL;
    }


    // qual is not encoded
    if(mHeader->mFlags & BIT_DONT_ENCODE_QUAL) {
        for(int i=0; i<chunk->mQualBufSize; i++) {
            qual[i] = chunk->mQualBuf[i];
        }
        return;
    }

    // encode qual by colum mode (such like NovaSeq data)
    if(mHeader->mFlags & BIT_ENCODE_QUAL_BY_COL)
        return decodeQualByCol(chunk, seq, qual, len);
    else
        return decodeQualByRunLenCoding(chunk, seq, qual, len);
}

void RfqCodec::decodeQualByRunLenCoding(RfqChunk* chunk, string& seq, string& qual, uint32 len) {
    int mqNumBits = mHeader->majorQualNumBits();
    int nqNumBits = mHeader->normalQualNumBits();
    char nBaseQual = mHeader->nBaseQual();
    char nBaseBit = mHeader->nBaseBit();
    char nqMask = 0;
    for(int b=0; b<(8-nqNumBits); b++)
        nqMask |= (0x01 << b);
    uint32 decoded = 0;
    while(decoded < len) {
        for(int i=0; i<chunk->mQualBufSize; i++) {
            uint8 qualEncoded = chunk->mQualBuf[i];
            char q = 0;
            uint8 num = 0;
            // major qual
            if( (qualEncoded & 0x01) == 0) {
                q = 0;
                num = qualEncoded >> (8 - mqNumBits);
            } else {
                q = qualEncoded & nqMask;
                num = qualEncoded >> (8 - nqNumBits);
            }
            // num = 0 means 1 continue, so we increase it by 1 here
            num += 1;
            char qualVal = mHeader->bit2qual(q);
            // this is a N base, restore its quality
            if(q == -1)
                qualVal = nBaseQual;
            for(int fill = decoded; fill < decoded + num && fill < len; fill++) {
                qual[fill] = qualVal;
            }
            decoded += num;
            if(decoded >= len)
                break;
        }
    }
}

void RfqCodec::decodeSingleQualByCol(uint8* buf, uint32 bufLen, uint8 q, string& seq, string& qual) {
    uint32 consumed = 0;
    int last=-1;
    uint8 byte0, byte1, byte2, byte3;
    int distance;
    while(consumed < bufLen) {
        byte0 = buf[consumed];
        // encoded in 1 byte: 0xxxxxxx
        if( (byte0 & 0x80)==0 ) {
            distance = byte0 + 1;
            qual[last + distance] = q;
            consumed += 1;
            last += distance;
        }
        // encoded in 2 bytes: 10xxxxxx xxxxxxxx
        else if( (byte0 & 0x40)==0 ) {
            distance = byte0;
            byte1 = buf[consumed+1];
            distance = ((distance & 0x3F) << 8) | byte1;
            distance += 1;
            qual[last + distance] = q;
            consumed += 2;
            last += distance;
        }
        // encoded in 1 bytes, but representing the consenctive: 110xxxxx
        else if( (byte0 & 0x20)==0 ) {
            uint8 consectiveLen = byte0 & 0x1F;
            consectiveLen += 1;
            for(int i=1; i<=consectiveLen; i++) {
                qual[i+last] = q;
            }
            consumed += 1;
            last += consectiveLen;
        }
        // encoded in 4 bytes:111xxxxx xxxxxxxx xxxxxxxx xxxxxxxx
        else {
            distance = byte0;
            byte1 = buf[consumed+1];
            byte2 = buf[consumed+2];
            byte3 = buf[consumed+3];
            distance = distance & 0x1F;
            distance = (distance<<8) | byte1;
            distance = (distance<<8) | byte2;
            distance = (distance<<8) | byte3;
            distance += 1;
            qual[last + distance] = q;
            consumed += 4;
            last += distance;
        }
    }
}

void RfqCodec::decodeQualByCol(RfqChunk* chunk, string& seq, string& qual, uint32 len) {
    // decode quality
    uint8 qualBins = mHeader->normalQualBins();
    uint8* qualBuf = mHeader->normalQualBuf();

    uint32 decoded = 0;
    uint32 consumed = 0;

    uint32* singleQualLens = new uint32[qualBins];
    memcpy(singleQualLens, chunk->mQualBuf, sizeof(uint32)*qualBins);
    // convert from little endian if the system is big endian
    if(!isLittleEndian()) {
        for(int i=0; i<qualBins; i++) {
            singleQualLens[i] = adaptToLittleEndian(singleQualLens[i]);
        }
    }
    consumed += sizeof(uint32)*qualBins;

    char mq = mHeader->majorQual();

    for(int i=0; i<qualBins; i++) {
        decodeSingleQualByCol(chunk->mQualBuf + consumed, singleQualLens[i], qualBuf[i], seq, qual);
        consumed += singleQualLens[i];
    }

    while(consumed < chunk->mQualBufSize) {
        char q = chunk->mQualBuf[consumed];
        consumed++;
        uint32 pos=0;
        memcpy(&pos, chunk->mQualBuf + consumed, sizeof(uint32));
        consumed+=sizeof(uint32);
        //pos = adaptFromLittleEndian(pos);
        if(pos < qual.length())
            qual[pos] = q;
    }

    delete[] qualBuf;
    delete[] singleQualLens;
}

vector<Read*> RfqCodec::decodeChunk(RfqChunk* chunk) {
    vector<Read*> ret;

    if(mHeader == NULL)
        return ret;

    bool peInterleaved = chunk->mFlags & BIT_PE_INTERLEAVED;
    bool encodeOverlap = peInterleaved && (mHeader->mFlags & BIT_ENCODE_PE_BY_OVERLAP);

    uint32 readLen0 = 0;
    uint16* rlenBuf16 = (uint16*)chunk->mReadLenBuf;
    uint32* rlenBuf32 = (uint32*)chunk->mReadLenBuf;
    switch(mHeader->mReadLengthBytes) {
        case 1: readLen0 = chunk->mReadLenBuf[0]; break;
        case 2: readLen0 = rlenBuf16[0]; break;
        case 4: readLen0 = rlenBuf32[0]; break;
        default: error_exit("header incorrect: read length bytes should be 1/2/4");
    }

    uint32 seqLen = 0;
    uint32* readLenBuf = new uint32[chunk->mReads];
    if(chunk->mFlags & BIT_READ_LEN_SAME) {
        seqLen = readLen0 * chunk->mReads;
        for(int i=0; i<chunk->mReads; i++) {
            readLenBuf[i] = readLen0;
        }
    }
    else {
        for(int i=0; i<chunk->mReads; i++) {
            switch(mHeader->mReadLengthBytes) {
                case 1: readLenBuf[i] = chunk->mReadLenBuf[i]; break;
                case 2: readLenBuf[i] = rlenBuf16[i]; break;
                case 4: readLenBuf[i] = rlenBuf32[i]; break;
                default: error_exit("header incorrect: read length bytes should be 1/2/4");
            }
            seqLen += readLenBuf[i];
        }
    }

    string allSeq(seqLen, 'N');
    string allQual(seqLen, mHeader->majorQual());

    decodeSeqQual(chunk, allSeq, allQual, seqLen, readLenBuf);

    if(!mHeader->encodeNPos()) {
        char nBaseQual = mHeader->nBaseQual();
        for (unsigned int i=0; i<seqLen; i++) {
            if(allQual[i] == nBaseQual) {
                allSeq[i] = 'N';
            }
        }
    }

    int name1Len0 = chunk->mName1LenBuf[0];
    string name10(chunk->mName1Buf, name1Len0);
    int strandLen0 = chunk->mStrandLenBuf[0];
    string strand0(chunk->mStrandBuf, strandLen0);

    int name2Len0 = 0;
    string name20;
    uint8 lane0 = 0;
    uint16 tile0 = 0;

    uint32 xyNum = chunk->mReads;
    if(peInterleaved)
        xyNum /= 2;
    uint32* xBuf = new uint32[xyNum];
    uint32* yBuf = new uint32[xyNum];
    memset(xBuf, 0, sizeof(uint32) * xyNum);
    memset(yBuf, 0, sizeof(uint32) * xyNum);
    if(mHeader->hasX()) {
        decodeCoords(chunk->mXBuf, chunk->mXBufSize, xBuf, xyNum);
    }
    if(mHeader->hasY()) {
        decodeCoords(chunk->mYBuf, chunk->mYBufSize, yBuf, xyNum);
    }

    char* curName1 = chunk->mName1Buf;
    char* curName2 = chunk->mName2Buf;
    char* curStrand = chunk->mStrandBuf;
    uint32 curSeq = 0;

    if(mHeader->hasName2()) {
        name2Len0 = chunk->mName2LenBuf[0];
        name20 = string(chunk->mName2Buf, name2Len0);
    }

    if(mHeader->hasLane())
        lane0 = chunk->mLaneBuf[0];
    if(mHeader->hasTile())
        tile0 = chunk->mTileBuf[0];

    for(int r=0; r<chunk->mReads; r++) {
        uint32 rlen = readLen0;
        if( (chunk->mFlags & BIT_READ_LEN_SAME) == false) {
            switch(mHeader->mReadLengthBytes) {
                case 1: rlen = chunk->mReadLenBuf[r]; break;
                case 2: rlen = rlenBuf16[r]; break;
                case 4: rlen = rlenBuf32[r]; break;
                default: error_exit("header incorrect: read length bytes should be 1/2/4");
            }
        }

        string sequence = allSeq.substr(curSeq, rlen);
        string quality = allQual.substr(curSeq, rlen);
        curSeq += rlen;

        // get name;
        stringstream ss;
        // get name1
        string name1;
        if(chunk->mFlags & BIT_NAME1_SAME)
            name1 = name10;
        else if(chunk->mFlags & BIT_NAME1_LEN_SAME) {
            name1 = string(curName1, name1Len0);
            curName1 += name1Len0;
        }
        else {
            int name1Len = chunk->mName1LenBuf[r];
            name1 = string(curName1, name1Len);
            curName1 += name1Len;
        }

        ss << name1;

        int xyPos = r;
        if(peInterleaved)
            xyPos = r/2;

        if (mHeader->mAlgorithmVersion == TEMPLATE_ALGORITHM_VER) {
            const uint8 lane = (chunk->mFlags & BIT_LANE_SAME) ? lane0 : chunk->mLaneBuf[xyPos];
            const uint16 tile = (chunk->mFlags & BIT_TILE_SAME) ? tile0 : chunk->mTileBuf[xyPos];
            if (mHeader->nameLayout() == NameLayout::MGI)
                ss << formatMgiCoords(lane, tile, xBuf[xyPos], yBuf[xyPos]);
            else
                ss << FastqMeta::formatAE01(lane, tile, xBuf[xyPos], yBuf[xyPos]);
        } else {
            if(mHeader->hasLane()) {
                uint8 lane = lane0;
                if((chunk->mFlags & BIT_LANE_SAME) == false)
                    lane = chunk->mLaneBuf[xyPos];

                ss << ":" << (int)lane;
            }

            if(mHeader->hasTile()) {
                uint16 tile = tile0;
                if((chunk->mFlags & BIT_TILE_SAME) == false)
                    tile = chunk->mTileBuf[xyPos];

                ss << ":" << tile;
            }

            if(mHeader->hasX()) {
                uint32 x = xBuf[xyPos];
                ss << ":" << x;
            }

            if(mHeader->hasY()) {
                uint32 y = yBuf[xyPos];
                ss << ":" << y;
            }
        }

        if(mHeader->hasName2()) {
            // get name2
            string name2;
            if(chunk->mFlags & BIT_NAME2_SAME) {
                name2 = name20;
                if(peInterleaved) {
                    // is read2
                    if(r % 2 == 1) {
                        // !='\0' means it has only one difference
                        if(mHeader->mName2DiffChar != '\0')
                            name2[mHeader->mName2DiffPos] = mHeader->mName2DiffChar;
                    }
                }
            }
            else if(chunk->mFlags & BIT_NAME2_LEN_SAME) {
                name2 = string(curName2, name2Len0);
                curName2 += name2Len0;
            }
            else {
                int name2Len = chunk->mName2LenBuf[r];
                name2 = string(curName2, name2Len);
                curName2 += name2Len;
            }

            ss << name2;
        }

        string name = ss.str();

        // get strand
        string strand;
        if(chunk->mFlags & BIT_STRAND_SAME)
            strand = strand0;
        else if(chunk->mFlags & BIT_STRAND_LEN_SAME) {
            strand = string(curStrand, strandLen0);
            curStrand += strandLen0;
        }
        else {
            int strandLen = chunk->mStrandLenBuf[r];
            strand = string(curStrand, strandLen);
            curStrand += strandLen;
        }

        Read* read = new Read(name, sequence, strand, quality);
        if(peInterleaved) {
            // read2
            if(r % 2 == 1)
                read->changeToReverseComplement();
        }
        ret.push_back(read);
    }

    delete xBuf;
    delete yBuf;

    return ret;
}

uint32 RfqCodec::encodeCoords(uint32* data, uint8* buf, uint32 num) {
    //0xxxxxxx: + next byte to form 0~32767 (15 bits)
    //10xxxxxx: = last + 1~64 (6 bits)
    //110xxxxx: repeat last value for 1~32 times (5 bits)
    //111xxxxx: + next two byte to form 0~2M(21 bits)

    //1000 is optimized for Illumina FASTQ
    uint32 last = 1000;
    uint8 repeat = 0;
    uint32 bufLen = 0;
    for(uint32 i=0; i<num; i++) {
        uint32 val = data[i];
        // encode last repeat
        if(repeat >0) {
            if(val != last || repeat==32) {
                uint8 out = repeat - 1;
                buf[bufLen] = out | 0xC0; //110xxxxx
                bufLen++;
                repeat = 0;
            }
        }
        if(val == last) {
            repeat++;
            continue;
        }
        
        int diff = val - last;
        last = val;

        if(diff >0 && diff <= 64) {
            uint8 out = diff - 1;
            buf[bufLen] = out | 0x80; //10xxxxxx
            bufLen++;
            continue;
        }

        if(val <= 32767) {
            uint8 byte0 = (val >> 8);
            uint8 byte1 = val & 0xFF;
            buf[bufLen] = byte0;
            bufLen++;
            buf[bufLen] = byte1;
            bufLen++;
        } else if(val < (1<<21)) {
            uint8 byte0 = (val >> 16) | 0xE0; //111xxxxx
            uint8 byte1 = (val >> 8) & 0xFF;
            uint8 byte2 = val & 0xFF;
            buf[bufLen] = byte0;
            bufLen++;
            buf[bufLen] = byte1;
            bufLen++;
            buf[bufLen] = byte2;
            bufLen++;
        } else {
            error_exit("The X/Y coordinate cannot be larger than 2M, but we get: " + to_string(val));
        }

    }

    // encode the final repeat
    if(repeat >0) {
        uint8 out = repeat - 1;
        buf[bufLen] = out | 0xC0; //110xxxxx
        bufLen++;
        repeat = 0;
    }

    return bufLen;
}

void RfqCodec::decodeCoords(uint8* buf, uint32 bufLen, uint32* data, uint32 num) {
    //0xxxxxxx: + next byte to form 0~32767 (15 bits)
    //10xxxxxx: = last + 1~64 (6 bits)
    //110xxxxx: repeat last value for 1~32 times (5 bits)
    //111xxxxx: + next two byte to form 0~2M(21 bits)

    //1000 is optimized for Illumina FASTQ
    uint32 last = 1000;
    uint32 consumed = 0;
    uint32 decoded = 0;
    while(consumed < bufLen) {
        uint32 byte0 = buf[consumed];
        consumed++;
        //0xxxxxxx: + next byte to form 0~32767 (15 bits)
        if( (byte0 & 0x80) == 0) {
            uint8 byte1 = buf[consumed];
            consumed++;
            uint32 val = (byte0<<8) | byte1;
            data[decoded] = val;
            decoded++;
            last = val;
            continue;
        }
        //10xxxxxx: = last + 1~64 (6 bits)
        if( (byte0 & 0x40) == 0) {
            uint8 diff = (byte0 & 0x3F) + 1;  // get last 6 bits
            uint32 val = last + diff;
            data[decoded] = val;
            decoded++;
            last = val;
            continue;
        }
        //110xxxxx: repeat last value for 1~32 times (5 bits)
        if( (byte0 & 0x20) == 0) {
            uint8 repeat = (byte0 & 0x1F) + 1;  // get last 5 bits
            for(int i=0; i<repeat; i++) {
                data[decoded] = last;
                decoded++;
            }
            continue;
        }
        //111xxxxx: + next two byte to form 0~2M(21 bits)
        if( (byte0 & 0x20) == 0x20) {
            uint32 byte1 = buf[consumed];
            consumed++;
            uint32 byte2 = buf[consumed];
            consumed++;
            uint32 val = (byte0 & 0x1F)<<16;
            val |= (byte1<<8);
            val |= byte2;
            data[decoded] = val;
            decoded++;
            last = val;
            continue;
        }
    }

}

int RfqCodec::overlap(string& r1, string& r2) {
    const int start = 12;
    const int len1 = r1.length();
    const int len2 = r2.length();
    const int minlen = min(len1, len2);
    const char* data1 = r1.c_str();
    const char* data2 = r2.c_str();
    // o = overlap len

    // forward
    // R1R1R1R1
    //     R2R2R2R2
    for(int o = start; o<=minlen; o++) {
        bool overlapped = true;
        for(int i=0; i<o; i++) {
            if(data1[len1 - o + i] != data2[i]) {
                overlapped = false;
                break;
            }
        }
        if(overlapped) {
            //cerr << r1.substr(len1-o, o) << endl;
            //cerr << r2.substr(0, o) << endl;
            return o;
        }
    }

    // backward
    //     R1R1R1R1
    // R2R2R2R2
    for(int o = start; o<=minlen; o++) {
        bool overlapped = true;
        for(int i=0; i<o; i++) {
            if(data2[len2 - o + i] != data1[i]) {
                overlapped = false;
                break;
            }
        }
        if(overlapped) {
            //cerr << r1.substr(0, o) << endl;
            //cerr << r2.substr(len2-o, o) << endl;
            return -o;
        }
    }

    // not overlapped
    return 0;
}
