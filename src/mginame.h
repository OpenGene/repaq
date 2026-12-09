#ifndef MGI_NAME_H
#define MGI_NAME_H

#include "common.h"
#include <string>

class FastqMeta;

// A failed match leaves the output untouched so the caller can try another layout.
bool parseMgiName(const std::string& name, FastqMeta& meta);
std::string formatMgiCoords(uint8 lane, uint16 tile, uint32 x, uint32 y);

#endif
