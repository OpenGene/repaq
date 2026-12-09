#ifndef REPAQ_NAMELAYOUT_H
#define REPAQ_NAMELAYOUT_H

#include "fastqmeta.h"

// Literal and Illumina use the original RFQ v2 flags. The numeric values for
// AE01 and MGI are persisted as the one-byte RFQ v3 template ID.
enum class NameLayout : uint8 { AE01 = 1, MGI = 2, Illumina, Literal };

NameLayout detectNameLayout(const string& name);
bool parseNameLayout(NameLayout layout, const string& name, FastqMeta& meta);

#endif
