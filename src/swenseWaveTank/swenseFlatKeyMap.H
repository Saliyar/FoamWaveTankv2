/*---------------------------------------------------------------------------*\
Class
    Foam::swenseFlatKeyMap

Description
    Open-addressing map from an integer key pair to a label, for the distinct
    rows of the SWENSE point tables (swenseIncident::buildPointTables,
    Air2AirEnhanced::buildTables). Linear probing in one flat array sized for
    the number of keys, so an insert allocates nothing. The rows keep the
    order of first appearance, as with std::unordered_map.

SourceFiles
    swenseFlatKeyMap.H (header only)

\*---------------------------------------------------------------------------*/

#ifndef swenseFlatKeyMap_H
#define swenseFlatKeyMap_H

#include "label.H"
#include <cstdint>
#include <vector>

namespace Foam
{

class swenseFlatKeyMap
{
    struct slot
    {
        long long a, b;
        label v;            // -1 = empty
    };

    std::vector<slot> s_;
    std::size_t mask_;

    static std::uint64_t mix(std::uint64_t x)
    {
        // splitmix64 finaliser
        x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27; x *= 0x94d049bb133111ebULL;
        x ^= x >> 31;
        return x;
    }

public:

    //- Room for up to n keys (table at least 2n, a power of two)
    explicit swenseFlatKeyMap(const std::size_t n)
    {
        std::size_t c = 16;
        while (c < 2*n) c <<= 1;
        s_.assign(c, slot{0, 0, -1});
        mask_ = c - 1;
    }

    //- Label of key (a, b); when absent, store next and return it
    label findOrInsert(const long long a, const long long b, const label next)
    {
        std::size_t i =
            mix(std::uint64_t(a)*0x9e3779b97f4a7c15ULL ^ std::uint64_t(b)) & mask_;

        while (true)
        {
            slot& e = s_[i];

            if (e.v < 0)
            {
                e = slot{a, b, next};
                return next;
            }
            if (e.a == a && e.b == b)
            {
                return e.v;
            }
            i = (i + 1) & mask_;
        }
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
