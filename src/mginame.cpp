#include "mginame.h"
#include "fastqmeta.h"
#include "util.h"

namespace {
const size_t coordLength = 18;  // LdCdddRddd followed by an eight-digit cluster
const uint32 clusterSplit = 1000000;

bool decimalField(const std::string& name, size_t pos, size_t width, uint32& result) {
    result = 0;
    for (size_t i = 0; i < width; ++i) {
        const char c = name[pos + i];
        if (c < '0' || c > '9')
            return false;
        result = result * 10 + (c - '0');
    }
    return true;
}

void writeDigits(std::string& out, size_t end, size_t width, uint32 value) {
    for (size_t i = 0; i < width; ++i) {
        out[--end] = static_cast<char>('0' + value % 10);
        value /= 10;
    }
}
}

bool parseMgiName(const std::string& name, FastqMeta& meta) {
    const size_t whitespace = name.find_first_of(" \t");
    const size_t idEnd = whitespace == std::string::npos ? name.size() : whitespace;
    // Prefix contains the '@' and at least one flowcell character.
    if (idEnd < 2 + coordLength + 2 || name[0] != '@')
        return false;
    const size_t suffix = idEnd - 2;
    const size_t pos = suffix - coordLength;
    if (pos > 255 || name.size() - suffix > 255 || name[suffix] != '/' ||
        (name[suffix + 1] != '1' && name[suffix + 1] != '2'))
        return false;
    if (name[pos] != 'L' || name[pos + 2] != 'C' || name[pos + 6] != 'R')
        return false;

    // Anchor the coordinates at the end of the read ID. The flowcell prefix
    // may itself contain L, C or R and is retained literally.
    for (size_t i = 1; i < pos; ++i) {
        const char c = name[i];
        if (!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') ||
              (c >= '0' && c <= '9') || c == '-' || c == '_'))
            return false;
    }
    uint32 lane, col, row, cluster;
    if (!decimalField(name, pos + 1, 1, lane) || !decimalField(name, pos + 3, 3, col) ||
        !decimalField(name, pos + 7, 3, row) || !decimalField(name, pos + 10, 8, cluster))
        return false;

    // The coordinate codec permits 21 bits per coordinate. Keep the high two
    // cluster digits with the row and the low six in the delta-coded Y field.
    meta.lane = static_cast<uint8>(lane);
    meta.tile = static_cast<uint16>(col);
    meta.x = row * 100 + cluster / clusterSplit;
    meta.y = cluster % clusterSplit;
    meta.namePart1 = name.substr(0, pos);
    meta.namePart2 = name.substr(suffix);
    meta.hasLaneTileXY = true;
    return true;
}

std::string formatMgiCoords(uint8 lane, uint16 tile, uint32 x, uint32 y) {
    if (lane > 9 || tile > 999 || x > 99999 || y >= clusterSplit)
        error_exit("MGI compact name coordinates exceed their declared widths");
    std::string fields("L0C000R00000000000");
    writeDigits(fields, 2, 1, lane);
    writeDigits(fields, 6, 3, tile);
    writeDigits(fields, 12, 5, x); // Three row digits and the high two cluster digits
    writeDigits(fields, coordLength, 6, y);
    return fields;
}
