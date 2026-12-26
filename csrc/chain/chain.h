// Anchor, Chain and ChainResult, the chaining parameters, query intervals and the mask-level overlap test, and the chainers' declarations.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

/**** anchor ****/
// Anchor type shared by the DNA and RNA chainers.

namespace fa {
namespace cpu {
namespace chaining {

// As minimap2's MM_SEED_IGNORE, MM_SEED_TANDEM and MM_SEED_LONG_JOIN.
enum AnchorFlag : uint32_t {
  ANCHOR_IGNORE = 1u << 0,
  ANCHOR_TANDEM = 1u << 1,
  ANCHOR_LONG_JOIN = 1u << 2,
  // Marks of the DNA register test (dna/dna.h). It took the anchor out: off
  // the path with ANCHOR_IGNORE, only as a corner without.
  ANCHOR_CROSSED = 1u << 3,
  // It set the anchor's ANCHOR_LONG_JOIN.
  ANCHOR_CROSSED_JOIN = 1u << 4,
  // Taken out, then given back when the fill across it failed; it is not
  // tested again.
  ANCHOR_GIVEN_BACK = 1u << 5,
};

// `r` and `q` are reference/query coordinates. The recurrence uses pairwise
// differences, so uniform-span START and END coordinates are equivalent.
struct Anchor {
  int32_t r = 0;
  int32_t q = 0;
  int32_t span = 0;
  int32_t id = -1;
  uint32_t flags = 0;

  int32_t q_end() const { return q + span; }
  int32_t r_end() const { return r + span; }
};

}  // namespace chaining
}  // namespace cpu
}  // namespace fa

/**** result ****/

namespace fa {
namespace cpu {
namespace chaining {

struct Chain {
  std::vector<int32_t> idx;
  int32_t score = 0;
};

struct ChainResult {
  std::vector<Anchor> anchors;
  std::vector<Chain> chains;
};

}  // namespace chaining
}  // namespace cpu
}  // namespace fa

/**** colinear_params ****/

namespace fa {
namespace cpu {
namespace chaining {

// minimap2 single-segment DNA chaining defaults (map-ont).
struct ColinearChainParams {
  int32_t max_dist_x = 5000;
  int32_t max_dist_y = 5000;
  int32_t bw = 500;
  int32_t max_skip = 25;
  int32_t max_iter = 5000;
  int32_t min_cnt = 3;
  int32_t min_sc = 40;
  float chn_pen_gap = 0.168f;
  float chn_pen_skip = 0.0f;
};

// Spliced (cDNA) chaining, as minimap2's: forward reference gaps pay the cheaper of the
// linear and log penalties, spans are uncapped, max_dist_y is not floored to bw, and the
// chain Z-drop is off.
struct SplicedChainParams {
  int32_t max_dist_x = 5000;
  int32_t max_dist_y = 5000;
  int32_t bw = 500;
  int32_t max_skip = 25;
  int32_t max_iter = 5000;
  int32_t min_cnt = 3;
  int32_t min_sc = 40;
  float chn_pen_gap = 0.168f;
  float chn_pen_skip = 0.0f;
};

}  // namespace chaining
}  // namespace cpu
}  // namespace fa

/**** coordinates ****/
// Query intervals and strands for split mapping. An interval passed between stages is in
// forward-read coordinates; the strand frame is used only inside realization.

namespace fa {
namespace cpu {
namespace split {

// Strand of a placement: Forward is the read as given, Reverse its reverse complement.
enum class Strand : uint8_t { Forward = 0, Reverse = 1 };

// Conversions to and from the `bool is_reverse` form.
constexpr Strand strand_from_is_reverse(bool is_reverse) noexcept {
  return is_reverse ? Strand::Reverse : Strand::Forward;
}
constexpr bool is_reverse_strand(Strand s) noexcept {
  return s == Strand::Reverse;
}

// Half-open query interval [begin, end).
struct QueryInterval {
  int begin = 0;
  int end = 0;

  // 0 for an empty or inverted interval.
  constexpr int length() const noexcept { return end > begin ? end - begin : 0; }
  constexpr bool valid() const noexcept { return end > begin; }

  friend constexpr bool operator==(const QueryInterval &a,
                                   const QueryInterval &b) noexcept {
    return a.begin == b.begin && a.end == b.end;
  }
  friend constexpr bool operator!=(const QueryInterval &a,
                                   const QueryInterval &b) noexcept {
    return !(a == b);
  }
};

// [b, e) on a read of length L maps to [L - e, L - b). Its own inverse.
constexpr QueryInterval reverse_complement_interval(QueryInterval qi,
                                                    int read_len) noexcept {
  return QueryInterval{read_len - qi.end, read_len - qi.begin};
}

// Forward-read interval to the strand frame used for chaining and realization.
constexpr QueryInterval to_strand_frame(QueryInterval forward, int read_len,
                                        Strand s) noexcept {
  return s == Strand::Reverse ? reverse_complement_interval(forward, read_len)
                              : forward;
}

// Strand-frame interval back to forward-read coordinates.
constexpr QueryInterval to_forward(QueryInterval strand_frame, int read_len,
                                   Strand s) noexcept {
  return s == Strand::Reverse
             ? reverse_complement_interval(strand_frame, read_len)
             : strand_frame;
}

} // namespace split
} // namespace cpu
} // namespace fa

/**** query_geometry ****/
// Query-overlap test that decides whether two placements are rivals for the same read span or
// separate pieces of the read: minimap2's mask_level test (mm_set_parent).

namespace fa {
namespace cpu {
namespace split {

// Relationship between two query intervals for split-mapping selection.
enum class QueryRelation : uint8_t {
  DisjointSegment, // separately alignable piece of the read (supplementary)
  Rival            // alternative placement of the same span (secondary/f2)
};

// Overlap fraction of the shorter interval at or above which the pair are rivals. The
// threshold is rounded down.
struct QueryMaskPolicy {
  uint32_t numerator = 1;
  uint32_t denominator = 2;
};

inline constexpr QueryMaskPolicy kHalfFloor{1, 2};

// Rival when the overlap reaches the policy fraction of the shorter interval; no overlap or
// an empty interval is always DisjointSegment.
// Inline: called per rival chain from partition_chains (colinear_chain.cpp).
inline QueryRelation classify_query_relation(QueryInterval a, QueryInterval b,
                                             QueryMaskPolicy p = {}) noexcept {
  const int overlap =
      std::min(a.end, b.end) - std::max(a.begin, b.begin);
  if (overlap <= 0)
    return QueryRelation::DisjointSegment;
  const int shorter = std::min(a.length(), b.length());
  if (shorter <= 0)
    return QueryRelation::DisjointSegment;
  const int64_t scaled =
      static_cast<int64_t>(shorter) * static_cast<int64_t>(p.numerator);
  const int64_t den = static_cast<int64_t>(p.denominator);
  const int threshold = static_cast<int>(scaled / den);
  return overlap >= threshold ? QueryRelation::Rival
                              : QueryRelation::DisjointSegment;
}

} // namespace split
} // namespace cpu
} // namespace fa

/**** colinear_chain ****/
// Colinear chaining as minimap2's mg_lchain_dp, for DNA and spliced (cDNA) anchors.

namespace fa {
namespace cpu {
namespace chaining {

ChainResult chain_colinear(std::vector<Anchor> anchors,
                           ColinearChainParams params);

ChainResult chain_spliced_colinear(std::vector<Anchor> anchors,
                                   SplicedChainParams params);

int best_chain_index(const ChainResult& result);

}  // namespace chaining
}  // namespace cpu
}  // namespace fa

/**** partition ****/
// Picks the primary chain and counts its rivals (n_sub, f2) for MAPQ.

namespace fa {
namespace cpu {
namespace chaining {

struct ChainPartition {
  int primary = -1;
  int32_t f2 = 0;
  // Index in ChainResult::chains of the best-scoring rival (the chain f2 comes from);
  // -1 when no chain rivals the primary.
  int f2_index = -1;
  int n_sub = 0;
};

ChainPartition partition_chains(
    const ChainResult& result,
    ::fa::cpu::split::QueryMaskPolicy policy =
        ::fa::cpu::split::kHalfFloor);

}  // namespace chaining
}  // namespace cpu
}  // namespace fa

/**** dense_chain ****/
// Dense-pool colinear chaining: collapse an anchor pool to same-diagonal runs, run the
// minimap2 recurrence over the runs and expand the run chains back to anchors. With one
// anchor per run the recurrence is minimap2's anchor chain.

namespace fa {
namespace cpu {
namespace chaining {

struct DenseChainParams {
  explicit DenseChainParams(int32_t crossover) : diag_min_runs(crossover) {}

  // The seed length k: every anchor's span, and the run rule's reach.
  int32_t span = 21;
  int32_t max_dist_x = 20000;
  int32_t max_dist_y = 20000;
  int32_t bw = 20000;
  // Additional inclusive cap on both dq and dr. Zero disables it.
  // Never raised to the band and independent of the backtrack drop.
  int32_t link_gap = 0;
  int32_t min_sc = 1;
  int32_t min_cnt = 1;
  float chn_pen_gap = 0.168f;
  // Above 0, what a change of diagonal costs instead: these points for each
  // doubling of its length.
  float gap_doubling = 0.0f;
  // Switch from signed jumps to coordinate partitions at this many
  // collapsed runs per target and strand.
  int32_t diag_min_runs;
};

// Pool -> runs -> run DP -> anchor chains. The result owns the pool; every chain's anchor
// indices are strictly ascending in both q and r.
ChainResult chain_dense_colinear(std::vector<Anchor> anchors,
                                 DenseChainParams params);

// The heap bytes of the calling thread's dense chain scratch, which calls keep
// at capacity, and its release; the next call regrows it.
std::size_t dense_chain_scratch_bytes();
void release_dense_chain_scratch();

} // namespace chaining
} // namespace cpu
} // namespace fa
