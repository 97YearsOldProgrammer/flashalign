#pragma once
// Leftover words: the read's words of few copies that no candidate of the
// whole-read vote explains. The vote reads one seed in many, so a small piece
// of a long read can draw too few votes for a peak; where enough of its words
// lie together they name a place of their own.

#include "dna.h"

#include <cstdint>
#include <vector>

namespace fa::cpu::lr {

// The copies in the reference a leftover word may have.
inline constexpr std::uint32_t kLeftoverMaxOcc = 3;
// The diagonal bin its postings are counted in, and the longest step between
// two words of one place on the read.
inline constexpr int kLeftoverBinWidth = 64;
inline constexpr int kLeftoverMaxStep = 400;
// A place over the bases of a better one, half of the shorter span shared,
// needs a word for every this many of the better one's.
inline constexpr int kLeftoverRivalRatio = 4;

// Appends to `family`, the whole-read vote's catalogue, one candidate per
// place that at least opts.leftover_min_words non-overlapping leftover words
// of `seeds` name, best first and at most catalogue_lane_bound of them.
// `seeds` is the forward stream the vote read and `slots` its captured slots
// of `lookups`; no index lookup is made. A word is explained when a posting
// of it lies in a candidate's pass window on that candidate's lane. The
// candidates are chained, owned and priced as the vote's.
void append_leftover_candidates(const DnaContext& context,
                                const LongReadSeedContext& seed_ctx,
                                const std::vector<QuerySeed>& seeds,
                                const std::vector<std::uint32_t>& slots,
                                const ChainSeedLookupCache& lookups,
                                DnaPlacementFamily& family);

} // namespace fa::cpu::lr
