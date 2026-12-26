// The anchor path of one block and the pre-DP control minimap2's mm_align1 does before the kernels run.
#include "dna.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <vector>

/**** ordered_anchor_path ****/

namespace fa {
namespace cpu {
namespace lr {
namespace ordered_anchor {
namespace {

constexpr std::uint32_t kKnownAnchorFlags =
    chaining::ANCHOR_IGNORE | chaining::ANCHOR_LONG_JOIN |
    chaining::ANCHOR_CROSSED | chaining::ANCHOR_CROSSED_JOIN |
    chaining::ANCHOR_GIVEN_BACK;

bool anchor_in_bounds(const ::fa::cpu::chaining::Anchor& anchor,
                      int query_length, int target_length) {
  if (anchor.span <= 0 || anchor.q < 0 || anchor.r < 0)
    return false;
  const std::int64_t query_end =
      static_cast<std::int64_t>(anchor.q) + anchor.span;
  const std::int64_t target_end =
      static_cast<std::int64_t>(anchor.r) + anchor.span;
  return query_end <= query_length && target_end <= target_length;
}

bool anchor_in_path_bounds(const ::fa::cpu::chaining::Anchor& anchor,
                           const OrderedAnchorPath& path) {
  return anchor.q >= path.query_bound_begin &&
         anchor.r >= path.target_bound_begin &&
         static_cast<std::int64_t>(anchor.q) + anchor.span <=
             path.query_bound_end &&
         static_cast<std::int64_t>(anchor.r) + anchor.span <=
             path.target_bound_end;
}

ValidationResult validate_anchor_vector(const AnchorWindow& anchors,
                                        int query_length, int target_length) {
  for (std::size_t i = 0; i < anchors.size(); ++i) {
    const auto& anchor = anchors[i];
    if (anchor.span <= 0)
      return {ValidationCode::InvalidAnchorSpan, i};
    if (!anchor_in_bounds(anchor, query_length, target_length))
      return {ValidationCode::AnchorOutOfBounds, i};
    if ((anchor.flags & ~kKnownAnchorFlags) != 0)
      return {ValidationCode::InvalidAnchorFlags, i};
    if (i == 0)
      continue;
    const auto& previous = anchors[i - 1];
    if (anchor.q <= previous.q || anchor.r <= previous.r)
      return {ValidationCode::NonMonotoneSelectedPath, i};
  }
  return {};
}

int score_expanded_reference_span(int query_span,
                                  const TerminalWindowControl& control) {
  std::int64_t span = query_span;
  const std::int64_t reward = span * static_cast<std::int64_t>(control.match);
  if (reward > control.gap_open) {
    span += (reward - control.gap_open) / control.gap_extend;
  }
  span = std::min<std::int64_t>(span, control.max_gap);
  return static_cast<int>(
      std::min<std::int64_t>(span, std::numeric_limits<int>::max()));
}

int fuzzy_match_length(const OrderedAnchorPath& path, std::size_t begin,
                       std::size_t end) {
  if (begin >= end)
    return 0;
  int length = path.selected[begin].span;
  for (std::size_t i = begin + 1; i < end; ++i) {
    const auto& anchor = path.selected[i];
    const auto& previous = path.selected[i - 1];
    const int target_length = anchor.r - previous.r;
    const int query_length = anchor.q - previous.q;
    length += target_length > anchor.span && query_length > anchor.span
                  ? anchor.span
                  : std::min(target_length, query_length);
  }
  return length;
}

std::vector<std::size_t> collect_long_gaps(const OrderedAnchorPath& path,
                                           std::size_t begin, std::size_t end,
                                           int minimum_gap) {
  std::vector<std::size_t> positions;
  for (std::size_t offset = 1; begin + offset < end; ++offset) {
    const auto& anchor = path.selected[begin + offset];
    const auto& previous = path.selected[begin + offset - 1];
    const int gap = (anchor.q - previous.q) - (anchor.r - previous.r);
    if (gap < -minimum_gap || gap > minimum_gap)
      positions.push_back(offset);
  }
  // As minimap2's collect_long_gaps: fewer than two long gaps count as none.
  if (positions.size() <= 1)
    positions.clear();
  return positions;
}

void filter_bad_seeds_alt(OrderedAnchorPath& path, int minimum_gap,
                          int maximum_extension) {
  const std::size_t begin = path.realization_begin;
  const std::vector<std::size_t> gaps =
      collect_long_gaps(path, begin, path.realization_end, minimum_gap);
  if (gaps.empty())
    return;

  for (std::size_t k = 0; k < gaps.size();) {
    const std::size_t i = gaps[k];
    const auto& anchor = path.selected[begin + i];
    const auto& previous = path.selected[begin + i - 1];
    const int jump = (anchor.q - previous.q) - (anchor.r - previous.r);
    int gap1 = std::abs(jump);
    int target_end1 = anchor.r;
    int query_end1 = anchor.q;
    std::size_t l = k + 1;
    for (; l < gaps.size(); ++l) {
      const std::size_t j = gaps[l];
      const auto& next = path.selected[begin + j];
      if (next.q - query_end1 > maximum_extension ||
          next.r - target_end1 > maximum_extension)
        break;
      const auto& next_previous = path.selected[begin + j - 1];
      const int next_jump =
          (next.q - next_previous.q) - (next.r - next_previous.r);
      if ((next_jump > 0) != (jump > 0))
        break;
      const int gap2 = std::abs(next_jump);
      const int target_start2 = next_previous.r + next_previous.span;
      const int query_start2 = next_previous.q + next_previous.span;
      const int matching_span =
          std::min(target_start2 - target_end1, query_start2 - query_end1);
      if (matching_span > gap1 + gap2)
        break;
      target_end1 = next.r;
      query_end1 = next.q;
      gap1 = gap2;
    }
    if (l > k + 1) {
      const std::size_t end = gaps[l - 1];
      for (std::size_t j = gaps[k]; j < end; ++j) {
        path.selected[begin + j].flags |= chaining::ANCHOR_IGNORE;
      }
      path.selected[begin + end].flags |= chaining::ANCHOR_LONG_JOIN;
    }
    k = l;
  }
}

// How many of the `count` anchors a trim cut from `at` outward (`step` -1 or 1)
// come back: those up to the best of their running points, when that has
// `min_points`.
std::size_t returned_anchors(const OrderedAnchorPath& path, std::size_t at,
                             std::size_t count, int step, int min_points) {
  double sum = path.minimizer_k;
  double best = sum;
  std::size_t kept = 1;
  for (std::size_t n = 1; n < count; ++n) {
    const chaining::Anchor& inner = path.selected[at];
    const chaining::Anchor& outer = path.selected[at += step];
    sum += step < 0 ? linked_points(outer, inner) : linked_points(inner, outer);
    if (sum > best) {
      best = sum;
      kept = n + 1;
    }
  }
  return count > 0 && best >= min_points ? kept : 0;
}

} // namespace

ValidationResult validate(const OrderedAnchorPath& path) {
  if (path.selected.empty())
    return {ValidationCode::EmptySelectedPath, 0};
  if (path.reference_id < 0)
    return {ValidationCode::InvalidReference, 0};
  if (path.query_length <= 0 || path.target_length <= 0 ||
      path.minimizer_k <= 0)
    return {ValidationCode::InvalidBounds, 0};
  if (path.query_bound_begin < 0 ||
      path.query_bound_begin >= path.query_bound_end ||
      path.query_bound_end > path.query_length || path.target_bound_begin < 0 ||
      path.target_bound_begin >= path.target_bound_end ||
      path.target_bound_end > path.target_length)
    return {ValidationCode::InvalidBounds, 0};
  if (path.realization_begin >= path.realization_end ||
      path.realization_end > path.selected.size())
    return {ValidationCode::InvalidSelectedSubrange, 0};
  if (path.coordinate_convention != CoordinateConvention::ExactKmerStart)
    return {ValidationCode::UnsupportedCoordinateConvention, 0};
  if (path.homopolymer_compressed)
    return {ValidationCode::UnsupportedHomopolymerCompression, 0};

  const ValidationResult result = validate_anchor_vector(
      path.selected, path.query_length, path.target_length);
  if (!result)
    return result;
  for (std::size_t i = 0; i < path.selected.size(); ++i) {
    if (path.selected[i].span != path.minimizer_k)
      return {ValidationCode::InconsistentMinimizerSpan, i};
    if (!anchor_in_path_bounds(path.selected[i], path))
      return {ValidationCode::AnchorOutOfBounds, i};
  }
  return {};
}

AdjustedEndpoint adjusted_endpoint(const OrderedAnchorPath& path,
                                   const ::fa::cpu::chaining::Anchor& anchor) {
  // minimap2 stores the inclusive k-mer end and subtracts floor(k/2);
  // validate() guarantees span == k.
  const int shift = path.minimizer_k - 1 - (path.minimizer_k >> 1);
  return {anchor.q + shift, anchor.r + shift};
}

ValidationResult normalize_for_realization(OrderedAnchorPath& path,
                                           const NormalizationControl& control) {
  if (control.bandwidth <= 0 || control.min_chain_score <= 0 ||
      control.max_gap <= 0)
    return {ValidationCode::InvalidControl, 0};

  const std::size_t original_begin = path.realization_begin;
  const std::size_t original_end = path.realization_end;
  if (original_end - original_begin >= 3) {
    const int fuzzy_length =
        fuzzy_match_length(path, original_begin, original_end);
    std::size_t begin = original_begin;
    int length = path.selected[original_begin].span;
    int matched = length;
    for (std::size_t i = original_begin + 1; i + 1 < original_end; ++i) {
      const auto& anchor = path.selected[i];
      const auto& previous = path.selected[i - 1];
      if ((anchor.flags & chaining::ANCHOR_LONG_JOIN) != 0)
        break;
      const int target_length = anchor.r - previous.r;
      const int query_length = anchor.q - previous.q;
      const int minimum = std::min(target_length, query_length);
      const int maximum = std::max(target_length, query_length);
      if (maximum - minimum > (length >> 1))
        begin = i;
      length += minimum;
      matched += std::min(minimum, anchor.span);
      if (length >= (control.bandwidth << 1) ||
          (matched >= control.min_chain_score * 2 &&
           matched >= control.bandwidth) ||
          matched >= (fuzzy_length >> 1))
        break;
    }

    std::size_t end = original_end;
    length = path.selected[original_end - 1].span;
    matched = length;
    for (std::size_t i = original_end - 2; i > begin; --i) {
      const auto& anchor = path.selected[i];
      const auto& next = path.selected[i + 1];
      if ((next.flags & chaining::ANCHOR_LONG_JOIN) != 0)
        break;
      const int target_length = next.r - anchor.r;
      const int query_length = next.q - anchor.q;
      const int minimum = std::min(target_length, query_length);
      const int maximum = std::max(target_length, query_length);
      if (maximum - minimum > (length >> 1))
        end = i + 1;
      length += minimum;
      matched += std::min(minimum, next.span);
      if (length >= (control.bandwidth << 1) ||
          (matched >= control.min_chain_score * 2 &&
           matched >= control.bandwidth) ||
          matched >= (fuzzy_length >> 1))
        break;
    }
    if (control.flank_min_points > 0) {
      const std::size_t before =
          returned_anchors(path, begin - 1, begin - original_begin, -1,
                           control.flank_min_points);
      const std::size_t after = returned_anchors(
          path, end, original_end - end, 1, control.flank_min_points);
      begin -= before;
      end += after;
      path.flank_returned = before + after > 0;
    }
    if (control.trim_left)
      path.realization_begin = begin;
    if (control.trim_right)
      path.realization_end = end;
  }

  // minimap2's constants for non-splice long reads. A continuation that ends
  // where the last filter did has its flags already: a group is a chain of
  // links between neighbouring long gaps, so a suffix holds no new one.
  if (path.realization_end != path.filtered_end)
    filter_bad_seeds_alt(path, /*minimum_gap=*/30,
                         /*maximum_extension=*/control.max_gap >> 1);
  path.filtered_end = path.realization_end;
  return {};
}

namespace {

// adjusted_endpoint() shifts both axes equally, so raw and adjusted
// coordinates lie on the same diagonal.
int diagonal(const OrderedAnchorPath& path, std::size_t i) {
  return path.selected[i].r - path.selected[i].q;
}

// Skipped as in minimap2; never the block's first anchor or its last.
bool skipped(const OrderedAnchorPath& path, std::size_t i) {
  return i != path.realization_begin && i + 1 != path.realization_end &&
         (path.selected[i].flags & chaining::ANCHOR_IGNORE) != 0;
}

bool long_join(const OrderedAnchorPath& path, std::size_t i) {
  return (path.selected[i].flags & chaining::ANCHOR_LONG_JOIN) != 0;
}

bool given_back(const OrderedAnchorPath& path, std::size_t first,
                std::size_t last) {
  for (std::size_t i = first; i <= last; ++i)
    if ((path.selected[i].flags & chaining::ANCHOR_GIVEN_BACK) != 0)
      return true;
  return false;
}

// Whether the fill between two anchors is over the matrix cap: the block
// splits there, so both stay corners.
bool over_cap(const OrderedAnchorPath& path, const GeometryControl& control,
              std::size_t left, std::size_t right) {
  const auto& lo = path.selected[left];
  const auto& hi = path.selected[right];
  return static_cast<std::int64_t>(hi.q - lo.q) * (hi.r - lo.r) >
         control.max_sw_mat;
}

// The fill row's g(n).
std::int64_t gap_cost(std::int64_t n, const FillRow& row) {
  if (n == 0)
    return 0;
  return std::min(row.gap_open1 + row.gap_extend1 * n,
                  row.gap_open2 + row.gap_extend2 * n);
}

// The price of a diagonal change of n: a gap's, at most four mismatches'.
std::int64_t event_cost(std::int64_t n, const FillRow& row) {
  return std::min<std::int64_t>(gap_cost(std::abs(n), row),
                                4 * (row.match + row.mismatch));
}

// The longest gap that costs no more than `x`, or `limit`.
int gap_reach(std::int64_t x, std::int64_t limit, const FillRow& row) {
  std::int64_t reach = 0;
  if (x >= row.gap_open1)
    reach = (x - row.gap_open1) / row.gap_extend1;
  if (x >= row.gap_open2)
    reach = row.gap_extend2 == 0
                ? limit
                : std::max(reach, (x - row.gap_open2) / row.gap_extend2);
  return static_cast<int>(std::min(reach, limit));
}

// What query bases [begin, end) lose against matching all, laid ungapped on
// diagonal `d`; it stops past `limit`.
std::int64_t
ungapped_loss(const FillRow& row, int begin, int end, int d,
              std::int64_t limit = std::numeric_limits<std::int64_t>::max()) {
  std::int64_t loss = 0;
  for (std::int64_t q = begin; q < end && loss <= limit; ++q) {
    const int x = std::min<int>(row.query[q], 4);
    const int y = std::min<int>(row.target.at(q + d), 4);
    loss += row.match - row.matrix[static_cast<std::size_t>(x * 5 + y)];
  }
  return loss;
}

// The run of retained anchors first..last on one diagonal. `gaps`, when given,
// gets every gap, from the run's first center.
RunLoss run_loss(const OrderedAnchorPath& path, const FillRow& row,
                 std::size_t first, std::size_t last,
                 std::vector<::fa::cpu::lr::RegionGap>* gaps = nullptr) {
  RunLoss run;
  const int d = diagonal(path, first);
  const int origin = adjusted_endpoint(path, path.selected[first]).query;
  int begin = path.selected[first].q_end();
  for (std::size_t i = first + 1; i <= last; ++i) {
    if (skipped(path, i))
      continue;
    const int end = path.selected[i].q;
    if (end > begin) {
      const std::int64_t loss = ungapped_loss(row, begin, end, d);
      run.loss += loss;
      // S0 = L * a - loss; a gap of one base always passes.
      if (end - begin > 1 && loss > row.match + 2 * gap_cost(1, row))
        ++run.failing_gaps;
      if (gaps != nullptr)
        gaps->push_back({begin - origin, end - origin});
    }
    begin = path.selected[i].q_end();
  }
  return run;
}

// Whether a path can cross query bases [begin, end) from diagonal `d`, forward
// from the first or backward from the last, and lose less than `limit`, the
// price of its net change of diagonal not counted. With R the longest match on
// any diagonal of the band over x bases, its matches are at most R long. What
// parts two of them is a mismatch, which covers one base more, a gap's opening,
// the first gap being free, or an inserted base, which loses its match. So it
// loses at least (x - 2 R) * min((a + b) / (R + 1), q / R, a).
bool may_cross(const FillRow& row, int begin, int end, bool forward, int d,
               int band, std::int64_t limit) {
  constexpr int kBases = 192; // a run fits a byte
  constexpr int kWidth = 256;
  const int width = 2 * band + 1;
  const int n = std::min(end - begin, kBases);
  const std::int64_t low =
      static_cast<std::int64_t>(forward ? begin : end - n) + d - band;
  if (width > kWidth || low < row.target.lo ||
      low + n - 1 + width > row.target.hi)
    return true;
  const std::int64_t open = std::min<std::int64_t>(
      {row.gap_open1, row.gap_open2, event_cost(1, row)});
  std::array<std::uint8_t, kWidth> run{};
  std::uint8_t longest = 0;
  std::uint8_t ambiguous = 0;
  for (int i = 0; i < n; ++i) {
    const int q = forward ? begin + i : end - 1 - i;
    const std::uint8_t base = row.query[q];
    const std::uint8_t* target =
        row.target.ptr(static_cast<std::int64_t>(q) + d - band);
    ambiguous |= base;
    for (int k = 0; k < width; ++k) {
      run[k] = target[k] == base ? run[k] + 1 : 0;
      longest = std::max(longest, run[k]);
      ambiguous |= target[k];
    }
    if ((i + 1) % 64 != 0 && i + 1 != n)
      continue;
    if (ambiguous > 3)
      return true; // an N costs less than a mismatch
    const std::int64_t parted = i + 1 - 2 * longest;
    if (parted * (row.match + row.mismatch) >= limit * (longest + 1) &&
        parted * open >= limit * longest && parted * row.match >= limit)
      return false;
  }
  return true;
}

// ksw2 over the query of anchors first..last: from diagonal `d` forward from
// their first base, or backward from their last.
struct Extension {
  bool reached = false; // it reaches their other end
  std::int64_t score = 0;
  int d = 0; // the diagonal it ends on
};

Extension extend(const OrderedAnchorPath& path, const FillRow& row,
                 std::size_t first, std::size_t last, bool forward, int d,
                 int band, std::int64_t zdrop) {
  Extension out;
  const int begin = path.selected[first].q;
  const int end = path.selected[last].q_end();
  const int n = end - begin;
  const std::int64_t at = static_cast<std::int64_t>(forward ? begin : end) + d;
  // Bases the window does not hold disprove nothing.
  const std::int64_t behind = forward ? at - row.target.lo : row.target.hi - at;
  const std::int64_t ahead = forward ? row.target.hi - at : at - row.target.lo;
  if (behind < 0 || ahead < (band > 0 ? 1 : n))
    return out;
  // The kernel stops after one cell in a band of 0.
  if (band == 0) {
    const std::int64_t loss = ungapped_loss(row, begin, end, d, zdrop);
    return {loss <= zdrop, static_cast<std::int64_t>(n) * row.match - loss, d};
  }
  const int length = static_cast<int>(std::min<std::int64_t>(n + band, ahead));
  const std::uint8_t* query = row.query + begin;
  const std::uint8_t* target = row.target.ptr(forward ? at : at - length);
  std::vector<std::uint8_t> reversed;
  if (!forward) {
    reversed.assign(std::make_reverse_iterator(query + n),
                    std::make_reverse_iterator(query));
    reversed.insert(reversed.end(), std::make_reverse_iterator(target + length),
                    std::make_reverse_iterator(target));
    query = reversed.data();
    target = query + n;
  }
  int used = 0;
  out.score =
      ::fa::cpu::dp::dp_score(row.matrix.data(), row.gap_open1, row.gap_extend1,
                              row.gap_open2, row.gap_extend2, n, query, length,
                              target, band, static_cast<int>(zdrop), &used);
  out.reached = out.score != KSW_NEG_INF;
  out.d = forward ? d + (used - n) : d - (used - n);
  return out;
}

// Whether ksw2 disproves T between U, whose last diagonal is `d_u`, and N,
// whose first is `d_n` (align.cpp, kernel_packets). `corner`: T is one run and
// the test decides whether it is a corner, not whether it stays on the path.
// `head` is its first run's loss.
bool disproved(const OrderedAnchorPath& path, const FillRow& row,
               const Register& t, const RunLoss& head, std::int64_t d_u,
               std::int64_t d_n, bool corner) {
  const std::int64_t a = diagonal(path, t.first) - d_u;
  const std::int64_t b = d_n - diagonal(path, t.last);
  const std::int64_t events = event_cost(a, row) + event_cost(b, row);
  const std::int64_t extra = events - event_cost(a + b, row);
  if (extra <= 0)
    return false;
  const int band_u = gap_reach(extra, std::abs(a) - 1, row);
  const int band_n = gap_reach(extra, std::abs(b) - 1, row);
  const auto bases = [&](std::size_t first, std::size_t last) {
    return path.selected[last].q_end() - path.selected[first].q;
  };
  const auto global = [&](std::size_t first, std::size_t last, int band) {
    const auto& head = path.selected[first];
    return ::fa::cpu::dp::dp_score(
        row.matrix.data(), row.gap_open1, row.gap_extend1, row.gap_open2,
        row.gap_extend2, bases(first, last), row.query + head.q,
        path.selected[last].r_end() - head.r, row.target.ptr(head.r), band, -1,
        nullptr);
  };
  const auto most = [&](std::size_t first, std::size_t last) {
    return static_cast<std::int64_t>(bases(first, last)) * row.match;
  };
  const auto side = [&](bool forward, std::size_t first, std::size_t last,
                        int spread, std::int64_t own) {
    return extend(path, row, first, last, forward,
                  static_cast<int>(forward ? d_u : d_n),
                  (forward ? band_u : band_n) + spread,
                  extra + most(first, last) - own);
  };
  const auto may_win = [&](bool forward, std::int64_t limit) {
    const int band = (forward ? band_u : band_n) + t.spread;
    return band <= 0 ||
           may_cross(row, path.selected[t.first].q, path.selected[t.last].q_end(),
                     forward, static_cast<int>(forward ? d_u : d_n), band, limit);
  };

  // T's own score: laid ungapped when every gap of it is certified, else
  // ksw2's along its own diagonals, asked for only when a side crosses the run
  // next to it.
  std::int64_t own = most(t.first, t.head_last) - head.loss;
  const bool one_run = t.head_last == t.last;
  if (!one_run || head.failing_gaps > 0) {
    if (one_run && !may_win(true, extra + head.loss) &&
        !may_win(false, extra + head.loss))
      return false;
    // The run's own score sets the stop; laid ungapped it sets a looser one,
    // tried first.
    const auto crosses = [&](bool forward, std::size_t first, std::size_t last,
                             const RunLoss& run) {
      own = most(first, last) - run.loss;
      if (!side(forward, first, last, 0, own).reached)
        return false;
      if (run.failing_gaps == 0 || (band_u <= 0 && band_n <= 0))
        return true;
      own = std::max<std::int64_t>(
          own, global(first, last,
                      std::max(1, gap_reach(extra, bases(first, last), row))));
      return side(forward, first, last, 0, own).reached;
    };
    if (!crosses(true, t.first, t.head_last, head) &&
        !crosses(false, t.tail_first, t.last,
                 one_run ? head : run_loss(path, row, t.tail_first, t.last)))
      return false;
    if (!corner)
      own = global(t.first, t.last, t.spread + 1);
  }

  const std::int64_t limit =
      events - event_cost(d_n - d_u, row) + most(t.first, t.last) - own;
  const auto wins = [&](bool forward) {
    if (!may_win(forward, limit))
      return false;
    const Extension rival = side(forward, t.first, t.last, t.spread, own);
    return rival.reached &&
           rival.score - event_cost((forward ? d_n : d_u) - rival.d, row) >
               own - events;
  };
  return wins(true) || wins(false);
}

} // namespace

GeometryPlanner::GeometryPlanner(
    OrderedAnchorPath& path, const GeometryControl& control, const FillRow& row,
    const ::fa::cpu::engine::ReferenceWindow& block, GeometryPlan& plan)
    : path_(path), control_(control), register_row_(row), row_(row),
      plan_(plan), last_(path.realization_end - 1),
      read_(path.realization_begin), scan_(path.realization_begin),
      corner_(path.realization_begin) {
  plan_ = GeometryPlan{};
  row_.target = block;
  const AdjustedEndpoint opening =
      adjusted_endpoint(path_, path_.selected[corner_]);
  const AdjustedEndpoint closing =
      adjusted_endpoint(path_, path_.selected[last_]);
  plan_.initial_query_cursor = opening.query;
  plan_.initial_target_cursor = opening.target;
  plan_.final_query_cursor = closing.query;
  plan_.final_target_cursor = closing.target;
}

bool GeometryPlanner::reach(std::size_t s) {
  while (plan_.steps.size() <= s)
    if (!advance())
      return false;
  return true;
}

bool GeometryPlanner::give_back(std::size_t s) {
  const std::size_t left =
      s > 0 ? plan_.steps[s - 1].selected_index : path_.realization_begin;
  const std::size_t right = plan_.steps[s].selected_index;
  const auto crossed = [&](std::size_t i) {
    return (path_.selected[i].flags & chaining::ANCHOR_CROSSED) != 0;
  };
  std::size_t any = left + 1;
  while (any < right && !crossed(any))
    ++any;
  if (any == right)
    return false;
  for (std::size_t i = left + 1; i <= right; ++i) {
    std::uint32_t& flags = path_.selected[i].flags;
    if ((flags & chaining::ANCHOR_CROSSED_JOIN) != 0)
      flags &= ~(chaining::ANCHOR_CROSSED_JOIN | chaining::ANCHOR_LONG_JOIN);
    if (i < right && crossed(i)) {
      flags &= ~(chaining::ANCHOR_CROSSED | chaining::ANCHOR_IGNORE);
      flags |= chaining::ANCHOR_GIVEN_BACK;
    }
  }
  plan_.steps.resize(s);
  corner_ = left;
  previous_verified_ =
      s > 0 && plan_.steps[s - 1].kind == GeometryStepKind::Verified;
  pending_ = GeometryStretch{};
  regions_.clear();
  kept_.clear();
  next_ = 0;
  scan_ = left + 1;
  return true;
}

// Cuts the retained anchors into registers and tests them, left to right with a
// stack of the kept, until anchor `i` is settled: before N is pushed, the top
// is tested between the one under it and N, and popped while it fails. Once the
// fill from the one under it to N is over the matrix cap, as it then is to
// every later N, a register stays, and all under it.
void GeometryPlanner::drop_registers(std::size_t i) {
  while (read_ <= last_ &&
         i >= (settled_ < registers_.size() ? registers_[settled_].first
                                            : read_)) {
    const std::size_t n = read_++;
    if (skipped(path_, n))
      continue;
    if (!registers_.empty()) {
      Register& open = registers_.back();
      const std::int64_t step = std::abs(static_cast<std::int64_t>(
          diagonal(path_, n) - diagonal(path_, open.last)));
      if (step == 0) {
        if (open.head_last == open.last)
          open.head_last = n;
        open.last = n;
        continue;
      }
      if (row_.gap_open1 + row_.gap_extend1 * step <=
          row_.gap_open2 + row_.gap_extend2 * step) {
        open.last = open.tail_first = n;
        open.spread =
            std::max(open.spread, std::abs(diagonal(path_, n) -
                                           diagonal(path_, open.first)));
        continue;
      }
    }
    for (; registers_.size() > 1; registers_.pop_back()) {
      const Register& u = registers_[registers_.size() - 2];
      const Register& t = registers_.back();
      if (given_back(path_, t.first, t.last) ||
          over_cap(path_, control_, u.last, n) ||
          !disproved(path_, register_row_, t,
                     run_loss(path_, register_row_, t.first, t.head_last),
                     diagonal(path_, u.last), diagonal(path_, n),
                     /*corner=*/false))
        break;
      for (std::size_t k = t.first; k <= t.last; ++k)
        if (!skipped(path_, k))
          path_.selected[k].flags |=
              chaining::ANCHOR_IGNORE | chaining::ANCHOR_CROSSED;
      if (!long_join(path_, n))
        path_.selected[n].flags |=
            chaining::ANCHOR_LONG_JOIN | chaining::ANCHOR_CROSSED_JOIN;
    }
    registers_.push_back({n, n, n, n, 0});
    while (settled_ < registers_.size() &&
           over_cap(path_, control_, registers_[settled_ - 1].last, n))
      ++settled_;
  }
}

// Cuts the next region, verifies it gap by gap and tests the corners before
// it. Bases under a skipped anchor are verified too: that anchor may lie on
// another diagonal.
void GeometryPlanner::scan_region() {
  GeometryRegion region;
  for (; scan_ <= last_; ++scan_) {
    drop_registers(scan_);
    if (skipped(path_, scan_))
      continue;
    if (region.anchors == 0)
      region.first = scan_;
    else if (long_join(path_, scan_) ||
             diagonal(path_, scan_) != diagonal(path_, region.last))
      break;
    region.last = scan_;
    ++region.anchors;
    // The mark of a layout before a split or a give-back.
    path_.selected[scan_].flags &= ~chaining::ANCHOR_CROSSED;
  }
  if (region.anchors > 1) {
    region.gap_begin = plan_.gaps.size();
    region.loss =
        run_loss(path_, row_, region.first, region.last, &plan_.gaps);
    region.verified = region.loss.failing_gaps == 0;
    if (!region.verified)
      plan_.gaps.resize(region.gap_begin);
    region.gap_count = plan_.gaps.size() - region.gap_begin;
  }
  regions_.push_back(region);

  // drop_registers()'s scan over the verified regions, each tested between its
  // neighbouring corners. The last region is the block's last corner, verified
  // or not.
  if (!region.verified && scan_ <= last_)
    return;
  for (; !kept_.empty() && kept_.back() >= next_; kept_.pop_back()) {
    GeometryRegion& t = regions_[kept_.back()];
    const std::size_t u =
        kept_.size() > 1 ? regions_[kept_[kept_.size() - 2]].first : corner_;
    if (!cross(u, t, regions_[kept_.back() + 1].first, region.first))
      break;
    t.verified = false;
  }
  kept_.push_back(regions_.size() - 1);
}

// Whether `run`, `next` the retained anchor after it, is no corner between the
// corners `left` and `right`: flags it when so.
bool GeometryPlanner::cross(std::size_t left, const GeometryRegion& run,
                            std::size_t next, std::size_t right) {
  if (diagonal(path_, run.first) == diagonal(path_, left) ||
      over_cap(path_, control_, run.last, next) ||
      given_back(path_, run.first, run.last) ||
      !disproved(path_, row_, {run.first, run.last, run.last, run.first, 0},
                 run.loss, diagonal(path_, left), diagonal(path_, right),
                 /*corner=*/true))
    return false;
  for (std::size_t i = run.first; i <= run.last; ++i)
    if (!skipped(path_, i))
      path_.selected[i].flags |= chaining::ANCHOR_CROSSED;
  return true;
}

// One fill step [center(left), center(right)): a seam or a piece.
GeometryStep GeometryPlanner::fill(GeometryStepKind kind, std::size_t left,
                                   std::size_t right) const {
  const ::fa::cpu::chaining::Anchor& prev = path_.selected[left];
  const ::fa::cpu::chaining::Anchor& next = path_.selected[right];
  const AdjustedEndpoint lo = adjusted_endpoint(path_, prev);
  const AdjustedEndpoint hi = adjusted_endpoint(path_, next);
  GeometryStep step;
  step.kind = kind;
  step.selected_index = right;
  step.query_begin = lo.query;
  step.query_end = hi.query;
  step.target_begin = lo.target;
  step.target_end = hi.target;
  step.long_join = (next.flags & chaining::ANCHOR_LONG_JOIN) != 0;
  const int query_span = hi.query - lo.query;
  const int target_span = hi.target - lo.target;
  step.selected_band = step.long_join ? std::max(query_span, target_span)
                                      : control_.normal_long_band;
  step.anchor_free = std::max(next.q - prev.q_end(), next.r - prev.r_end());
  return step;
}

// A stretch from corner `start` to corner `end`, cut as minimap2's loop
// does: a piece ends at the stretch end, at a long join, or once both spans
// since the previous corner reach min_ksw_len, there unless the register test
// takes the anchor's run out.
void GeometryPlanner::emit_stretch(std::size_t start, std::size_t end,
                                   GeometryStretch stretch) {
  stretch.first_step = plan_.steps.size();
  stretch.query_bases = path_.selected[end].q - path_.selected[start].q;
  const int index = static_cast<int>(plan_.stretches.size());
  std::size_t corner = start;
  std::size_t passed = start; // the last anchor of the last run taken out
  int crossed = 0;
  for (std::size_t i = start + 1; i <= end; ++i) {
    if (skipped(path_, i))
      continue;
    bool cut = i == end || long_join(path_, i);
    if (!cut && i > passed &&
        path_.selected[i].q - path_.selected[corner].q >=
            control_.min_ksw_len &&
        path_.selected[i].r - path_.selected[corner].r >=
            control_.min_ksw_len) {
      passed = std::max(passed, cross_stride(corner, i, end));
      cut = i > passed;
    }
    if (!cut) {
      ++crossed;
      continue;
    }
    GeometryStep step = fill(GeometryStepKind::Piece, corner, i);
    step.stretch = index;
    step.piece = stretch.pieces++;
    step.anchor_count = crossed;
    plan_.steps.push_back(step);
    corner = i;
    crossed = 0;
  }
  plan_.stretches.push_back(stretch);
}

// The run a stride corner `i` opens, up to a long join or `end`, is tested
// between the last corner and the anchor after it, when it is off the corner's
// diagonal and near it. Returns the last anchor of a run taken out, else 0.
std::size_t GeometryPlanner::cross_stride(std::size_t corner, std::size_t i,
                                          std::size_t end) {
  if (std::max(path_.selected[i].q - path_.selected[corner].q,
               path_.selected[i].r - path_.selected[corner].r) >=
      control_.max_gap / 2)
    return 0;
  GeometryRegion run{i, i};
  std::size_t next = i + 1;
  for (; next < end; ++next) {
    if (skipped(path_, next))
      continue;
    if (long_join(path_, next) || diagonal(path_, next) != diagonal(path_, i))
      break;
    run.last = next;
  }
  if (diagonal(path_, i) == diagonal(path_, corner))
    return 0;
  run.loss = run_loss(path_, row_, i, run.last);
  return cross(corner, run, next, next) ? run.last : 0;
}

// Lays out the next region, once a kept corner starts look_ahead past it.
bool GeometryPlanner::advance() {
  while (scan_ <= last_ &&
         (kept_.empty() || path_.selected[regions_[kept_.back()].first].q -
                                   path_.selected[regions_[next_].last].q <
                               control_.look_ahead))
    scan_region();
  if (next_ == regions_.size())
    return false;
  const GeometryRegion& region = regions_[next_++];
  if (!region.verified) {
    previous_verified_ = false;
    if (region.anchors < 2) {
      ++pending_.lone_anchors;
    } else {
      ++pending_.failed_regions;
      pending_.failed_anchors += region.anchors;
      pending_.failed_bases +=
          path_.selected[region.last].q - path_.selected[region.first].q;
      pending_.failing_gaps += region.loss.failing_gaps;
    }
  } else {
    if (region.first != corner_) {
      // A neighbour has no retained anchor between the two regions.
      if (previous_verified_)
        plan_.steps.push_back(
            fill(GeometryStepKind::Seam, corner_, region.first));
      else
        emit_stretch(corner_, region.first, pending_);
      pending_ = GeometryStretch{};
    }
    const AdjustedEndpoint lo =
        adjusted_endpoint(path_, path_.selected[region.first]);
    const AdjustedEndpoint hi =
        adjusted_endpoint(path_, path_.selected[region.last]);
    GeometryStep step;
    step.kind = GeometryStepKind::Verified;
    step.selected_index = region.last;
    step.query_begin = lo.query;
    step.query_end = hi.query;
    step.target_begin = lo.target;
    step.target_end = hi.target;
    step.selected_band = control_.normal_long_band;
    step.gap_begin = region.gap_begin;
    step.gap_count = region.gap_count;
    step.anchor_count = region.anchors;
    plan_.steps.push_back(step);
    corner_ = region.last;
    previous_verified_ = true;
  }
  if (next_ == regions_.size() && corner_ != last_)
    emit_stretch(corner_, last_, pending_);
  return true;
}

TerminalWindowPlan plan_terminal_windows(const OrderedAnchorPath& path,
                                         const TerminalWindowControl& control) {
  TerminalWindowPlan plan;
  if (control.max_gap <= 0 || control.match <= 0 || control.gap_open < 0 ||
      control.gap_extend <= 0) {
    plan.validation = {ValidationCode::InvalidControl, 0};
    return plan;
  }

  const auto& first_anchor = path.selected[path.realization_begin];
  const auto& last_anchor = path.selected[path.realization_end - 1];
  plan.first_adjusted = adjusted_endpoint(path, first_anchor);
  plan.last_adjusted = adjusted_endpoint(path, last_anchor);

  // Left window, as minimap2's mm_align1. The raw bound is the first seed's
  // exact start; the adjusted endpoint is its center.
  int target_start0 = path.selected.front().r;
  int query_start0 = path.selected.front().q;
  int target_start1 = path.target_bound_begin;
  int query_start1 = path.query_bound_begin;
  if (control.left_cap) {
    target_start1 = std::max(target_start1, control.left_cap_target);
    query_start1 = std::max(query_start1, control.left_cap_query);
  }
  const int adjusted_query_start = plan.first_adjusted.query;
  const int adjusted_target_start = plan.first_adjusted.target;
  if (adjusted_query_start > path.query_bound_begin &&
      adjusted_target_start > path.target_bound_begin) {
    int query_span = std::min(adjusted_query_start - path.query_bound_begin,
                              control.max_gap);
    query_start1 = std::max(query_start1, adjusted_query_start - query_span);
    query_start0 = std::min(query_start0, query_start1);
    int target_span = score_expanded_reference_span(query_span, control);
    target_span =
        std::min(target_span, adjusted_target_start - path.target_bound_begin);
    target_start1 =
        std::max(target_start1, adjusted_target_start - target_span);
    target_start0 = std::min(target_start0, target_start1);
    target_start0 = std::min(target_start0, adjusted_target_start);
  } else {
    target_start0 = adjusted_target_start;
    query_start0 = adjusted_query_start;
  }

  // Right window; the raw bound is the last seed's exact k-mer end.
  int target_end0 = path.selected.back().r + path.selected.back().span;
  int query_end0 = path.selected.back().q + path.selected.back().span;
  int target_end1 = path.target_bound_end;
  int query_end1 = path.query_bound_end;
  if (control.right_cap) {
    target_end1 = std::min(target_end1, control.right_cap_target);
    query_end1 = std::min(query_end1, control.right_cap_query);
  }
  const int adjusted_query_end = plan.last_adjusted.query;
  const int adjusted_target_end = plan.last_adjusted.target;
  if (adjusted_query_end < path.query_bound_end &&
      adjusted_target_end < path.target_bound_end) {
    int query_span =
        std::min(path.query_bound_end - adjusted_query_end, control.max_gap);
    query_end1 = std::min(query_end1, adjusted_query_end + query_span);
    query_end0 = std::max(query_end0, query_end1);
    int target_span = score_expanded_reference_span(query_span, control);
    target_span =
        std::min(target_span, path.target_bound_end - adjusted_target_end);
    target_end1 = std::min(target_end1, adjusted_target_end + target_span);
    target_end0 = std::max(target_end0, target_end1);
  } else {
    target_end0 = adjusted_target_end;
    query_end0 = adjusted_query_end;
  }

  plan.query_start = query_start0;
  plan.target_start = target_start0;
  plan.query_end = query_end0;
  plan.target_end = target_end0;
  return plan;
}

} // namespace ordered_anchor
} // namespace lr
} // namespace cpu
} // namespace fa
