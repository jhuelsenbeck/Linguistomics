#ifndef TaxonMask_hpp
#define TaxonMask_hpp

#include <cstddef>
#include <cstdint>
#include "BitSet.hpp"

/* The taxa of a word: bit i is on when taxon i of the "Taxa" list of the
   JSON file is in the word. This was an unsigned, which held 32 taxa; it
   is a BitSet with one bit for every taxon, so there is no limit.

   The trees of the words are kept in a std::set and in unordered maps
   with the mask as the key. TaxonMaskLess and TaxonMaskHash give, for 32
   taxa or fewer, the order and the hash value that the unsigned had (bit
   i with the value 2^i), so that the trees are made and visited in the
   order they were before. */
typedef BitSet TaxonMask;

struct TaxonMaskLess {

    bool operator()(const TaxonMask& a, const TaxonMask& b) const {

        if (a.size() != b.size())
            return a.size() < b.size();
        for (size_t i=a.size(); i>0; i--)
            {
            const bool x = a.isSet(i-1), y = b.isSet(i-1);
            if (x != y)
                return y;
            }
        return false;
    }
};

struct TaxonMaskHash {

    size_t operator()(const TaxonMask& a) const {

        uint64_t h = 0;
        for (size_t i=0; i<a.size(); i++)
            {
            if (a.isSet(i) == true)
                h ^= ((uint64_t)1 << (i % 64)) * (uint64_t)(1 + 2 * (i / 64));
            }
        return (size_t)h;
    }
};

#endif
