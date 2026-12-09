#include "namelayout.h"
#include "mginame.h"

bool parseNameLayout(NameLayout layout, const string& name, FastqMeta& meta) {
    switch (layout) {
        case NameLayout::Illumina:
            meta = FastqMeta::parse(name);
            return meta.hasLaneTileXY;
        case NameLayout::AE01: return FastqMeta::tryParseAE01(name, meta);
        case NameLayout::MGI: return parseMgiName(name, meta);
        case NameLayout::Literal: return false;
    }
    return false;
}

NameLayout detectNameLayout(const string& name) {
    FastqMeta meta;
    for (NameLayout layout : {NameLayout::Illumina, NameLayout::AE01, NameLayout::MGI})
        if (parseNameLayout(layout, name, meta))
            return layout;
    return NameLayout::Literal;
}
