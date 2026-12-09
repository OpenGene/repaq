#include "fastqmeta.h"
#include <iostream>
#include <limits>
#include <cstdio>
#include "util.h"

FastqMeta::FastqMeta(){
    lane = 0;
    tile = 0;
    x = 0;
    y = 0;
    hasLaneTileXY = false;
}

void FastqMeta::print() {
    if(hasLaneTileXY)
        cerr << namePart1 << ":" << (int)lane << ":" << tile << ":" << x << ":" << y << namePart2 << endl;
    else
        cerr << namePart1;
}

// RFQ writes each coordinate back as an unsigned decimal without padding.
static bool readCoordinate(const string& name, size_t& pos, uint32 limit, uint32& value) {
    const size_t start = pos;
    value = 0;
    while (pos < name.size() && name[pos] >= '0' && name[pos] <= '9') {
        uint32 digit = name[pos] - '0';
        if (value > (limit - digit) / 10)
            return false;
        value = value * 10 + digit;
        ++pos;
    }
    return pos > start && (name[start] != '0' || pos - start == 1);
}

static bool parseCoordinates(const string& name, FastqMeta& meta) {
    // <instrument>:<run>:<flowcell>:<lane>:<tile>:<x>:<y><suffix>
    size_t pos = 0;
    for (int i = 0; i < 3; ++i) {
        pos = name.find_first_of(": ", pos);
        if (pos == string::npos || name[pos] != ':')
            return false;
        ++pos;
    }

    const size_t prefixEnd = pos - 1;
    // The RFQ coordinate codec stores absolute X and Y in at most 21 bits.
    const uint32 maxXY = (1U << 21) - 1;
    const uint32 limits[] = {numeric_limits<uint8>::max(), numeric_limits<uint16>::max(),
                             maxXY, maxXY};
    uint32 values[4];
    for (int i = 0; i < 4; ++i) {
        if (!readCoordinate(name, pos, limits[i], values[i]))
            return false;
        if (i < 3) {
            if (pos == name.size() || name[pos] != ':')
                return false;
            ++pos;
        }
    }
    if (pos != name.size() && name[pos] != ' ' && name[pos] != ':')
        return false;

    if (prefixEnd > numeric_limits<uint8>::max() || name.size() - pos > numeric_limits<uint8>::max())
        return false;

    meta.namePart1 = name.substr(0, prefixEnd);
    meta.lane = static_cast<uint8>(values[0]);
    meta.tile = static_cast<uint16>(values[1]);
    meta.x = values[2];
    meta.y = values[3];
    meta.namePart2 = name.substr(pos);
    meta.hasLaneTileXY = true;
    return true;
}

FastqMeta FastqMeta::parse(string name) {
    FastqMeta meta;
    if (!parseCoordinates(name, meta))
        meta.namePart1 = name;
    return meta;
}

// RFQ v3 template 1 is exactly :Ldd:RdddCddd:dddd:dddd.
string FastqMeta::formatAE01(uint8 lane, uint16 tile, uint32 x, uint32 y) {
    if (lane > 99 || x > 9999 || y > 9999)
        error_exit("AE01 template coordinate outside the declared fixed width");
    char fields[24];
    std::snprintf(fields, sizeof(fields), ":L%02u:R%03uC%03u:%04u:%04u",
                  unsigned(lane), unsigned(tile) / 1000, unsigned(tile) % 1000, x, y);
    return string(fields);
}

static bool fixedDigits(const string& text, size_t offset, size_t width, uint32& result) {
    result = 0;
    for (size_t i = 0; i < width; ++i) {
        const char c = text[offset + i];
        if (c < '0' || c > '9') return false;
        result = 10 * result + (c - '0');
    }
    return true;
}

bool FastqMeta::tryParseAE01(const string& name, FastqMeta& out) {
    const size_t width = 23; // :Ldd:RdddCddd:dddd:dddd
    const size_t pos = name.find(":L");
    if (pos == string::npos || pos > 255 || name.size() - pos < width ||
        name.size() - pos - width > 255 || name.find_first_of(" \t") < pos)
        return false;
    const size_t end = pos + width;
    if (end < name.size() && name[end] != ' ' && name[end] != ':' && name[end] != '\t')
        return false;

    uint32 lane, row, col, x, y;
    if (!fixedDigits(name, pos + 2, 2, lane) || !fixedDigits(name, pos + 6, 3, row) ||
        !fixedDigits(name, pos + 10, 3, col) || !fixedDigits(name, pos + 14, 4, x) ||
        !fixedDigits(name, pos + 19, 4, y))
        return false;
    const uint32 tile = row * 1000 + col;
    if (tile > numeric_limits<uint16>::max() ||
        name.compare(pos, width, formatAE01(static_cast<uint8>(lane), static_cast<uint16>(tile), x, y)) != 0)
        return false;

    out.namePart1 = name.substr(0, pos);
    out.namePart2 = name.substr(end);
    out.lane = static_cast<uint8>(lane);
    out.tile = static_cast<uint16>(tile);
    out.x = x;
    out.y = y;
    out.hasLaneTileXY = true;
    return true;
}

bool FastqMeta::test() {
    FastqMeta meta = FastqMeta::parse("@A00251:28:H3YV7DSXX:40:1101:2356:1000 1:N:0:TAAGTGGC");
    meta.print();
    if(meta.namePart1 != "@A00251:28:H3YV7DSXX") {
        cerr << "namePart1 is wrong:" << meta.namePart1 << endl;
        return false;
    }
    if(meta.lane != 40) {
        cerr << "lane is wrong:" << meta.lane << endl;
        return false;
    }
    if(meta.tile != 1101) {
        cerr << "tile is wrong:" << meta.tile << endl;
        return false;
    }
    if(meta.x != 2356) {
        cerr << "x is wrong:" << meta.x << endl;
        return false;
    }
    if(meta.y != 1000) {
        cerr << "y  is wrong:" << meta.y << endl;
        return false;
    }
    if(meta.namePart2 != " 1:N:0:TAAGTGGC") {
        cerr << "namePart2 is wrong:" << meta.namePart2 << endl;
        return false;
    }
    const string prefix = "@example:1:FC";
    for (const char* suffix : {"", " 1:N:0:ACGT", ":UMI:42"}) {
        const string name = prefix + ":255:65535:2097151:0" + suffix;
        const FastqMeta parsed = parse(name);
        if (!parsed.hasLaneTileXY || parsed.namePart1 != prefix || parsed.namePart2 != suffix ||
                parsed.lane != 255 || parsed.tile != 65535 || parsed.x != 2097151 || parsed.y != 0)
            return false;
    }
    for (const char* coords : {":L04:R001C005:0000:0073", ":1:12A:0:3", ":1:2:00:3",
                               ":1:2:3:+4", ":1:2:3:-4", ":1:2::4", ":1:2:3:4x",
                               ":256:2:3:4", ":1:65536:3:4", ":1:2:2097152:4",
                               ":1:2:3:999999999999999999999"}) {
        const string name = prefix + coords + " 2:N:0:ACGT";
        const FastqMeta parsed = parse(name);
        if (parsed.hasLaneTileXY || parsed.namePart1 != name || !parsed.namePart2.empty())
            return false;
    }
    for (size_t length : {255, 256}) {
        const string longPrefix = string(length - 4, 'X') + ":1:F";
        const string longSuffix = " " + string(length - 1, 'U');
        if (parse(longPrefix + ":1:2:3:4").hasLaneTileXY != (length == 255) ||
                parse(prefix + ":1:2:3:4" + longSuffix).hasLaneTileXY != (length == 255))
            return false;
    }
    const string ae01 = ":L00:R065C535:0000:9999";
    FastqMeta formatted;
    if (!tryParseAE01(prefix + ae01 + "\t1:N", formatted) || !formatted.hasLaneTileXY ||
        formatted.namePart1 != prefix || formatted.namePart2 != "\t1:N" ||
        formatted.lane != 0 || formatted.tile != 65535 || formatted.x != 0 || formatted.y != 9999 ||
        formatAE01(formatted.lane, formatted.tile, formatted.x, formatted.y) != ae01)
        return false;
    for (const string& bad : {prefix + ":L00:R065C536:0000:9999", prefix + ":L00:R000C005:0001",
                              prefix + ":L00:R000X005:0001:0000", prefix + ae01 + "0",
                              string(256, 'X') + ae01, prefix + ae01 + " " + string(255, 'X')}) {
        if (tryParseAE01(bad, formatted) || formatted.tile != 65535 || formatted.namePart1 != prefix)
            return false;
    }
    return true;
}