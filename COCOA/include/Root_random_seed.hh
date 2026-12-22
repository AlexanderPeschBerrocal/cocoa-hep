#ifndef __ROOT_RANDOM_SEED_H__
#define __ROOT_RANDOM_SEED_H__

#include <cstdint>

// Seed of ROOT's gRandom from the run seed (issues #31, #257). TRandom3 takes
// 32 bits, and 0 would seed it from the clock.
//
// Run seeds 1 to 2^32 - 1 are mapped one-to-one onto the nonzero 32-bit
// numbers, so two of them never give the same noise. The mapping is the
// finaliser of MurmurHash3: every step can be inverted, and 0 is mapped to 0.
// Other run seeds (0, negative, 2^32 and above) are valid, but cannot all have
// a ROOT seed of their own: they are folded to 32 bits as version 1 did.
//
// Version 1 (issue #31) folded every run seed, and e.g. 12158 and 16372 gave
// the same ROOT seed. If the mapping changes, increase kVersion and add the
// new version to util/validate_output.py, which keeps the old ones.
namespace RootRandomSeed
{
constexpr int kVersion = 2;
constexpr long long kMaxUnique = 0xFFFFFFFFLL;

constexpr bool IsUnique(long long run_seed)
{
    return run_seed >= 1 && run_seed <= kMaxUnique;
}

constexpr std::uint32_t FromRunSeed(long long run_seed)
{
    if (IsUnique(run_seed))
    {
        std::uint32_t z = static_cast<std::uint32_t>(run_seed);
        z = (z ^ (z >> 16)) * 0x85EBCA6BU;
        z = (z ^ (z >> 13)) * 0xC2B2AE35U;
        return z ^ (z >> 16);
    }
    // splitmix64, folded to 32 bits.
    std::uint64_t z = static_cast<std::uint64_t>(run_seed) + 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    const std::uint32_t seed = static_cast<std::uint32_t>(z ^ (z >> 32));
    return seed == 0 ? 1u : seed;
}
} // namespace RootRandomSeed

#endif // __ROOT_RANDOM_SEED_H__
