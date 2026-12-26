#include "chain.h"
#include "../core/core.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

namespace fa {
namespace cpu {
namespace chaining {
namespace {

// A maximal run of touching or overlapping k-mers on one diagonal.
// Its weight is the number of bases covered.
struct DenseRun {
  int64_t d = 0;
  int32_t q_begin = 0;
  int32_t q_end = 0;
  int32_t r_begin = 0;
  int32_t r_end = 0;
  int32_t w = 0;
  int32_t raw_count = 0;
  // Pool indices of the run's first and last anchor; with the builder's `links` they
  // expand the run to its anchors in ascending r (and q).
  int32_t first = -1;
  int32_t last = -1;
};

struct DenseRunChain {
  std::vector<int32_t> idx; // run indices, query order
  int32_t score = 0;
};

struct DenseRunResult {
  std::vector<DenseRunChain> chains;
  std::vector<int32_t> scores;
};

// minimap2's fast log2, as in colinear_chain.cpp.
float mg_log2(float x) {
  static_assert(sizeof(float) == sizeof(uint32_t) &&
                std::numeric_limits<float>::is_iec559);
  uint32_t bits;
  std::memcpy(&bits, &x, sizeof(bits));
  float log_2 = static_cast<float>(((bits >> 23) & 255)) - 128.0f;
  bits &= ~(255u << 23);
  bits += 127u << 23;
  std::memcpy(&x, &bits, sizeof(x));
  log_2 += (-0.34484843f * x + 2.02466578f) * x - 0.67487759f;
  return log_2;
}

bool run_order_less(const DenseRun& left, const DenseRun& right) {
  if (left.r_begin != right.r_begin)
    return left.r_begin < right.r_begin;
  if (left.q_begin != right.q_begin)
    return left.q_begin < right.q_begin;
  return left.q_end < right.q_end;
}

// colinear_chain.cpp's backtrack_end, over runs.
int64_t backtrack_end(int32_t max_drop, int32_t score_end,
                      const std::vector<int32_t>& scores,
                      const std::vector<int32_t>& predecessors,
                      std::vector<int32_t>& marks, int64_t start) {
  int64_t i = start;
  int64_t end_i = -1;
  int64_t max_i = i;
  int32_t max_score = 0;
  if (i < 0 || marks[static_cast<size_t>(i)] != 0)
    return i;
  do {
    marks[static_cast<size_t>(i)] = 2;
    end_i = i = predecessors[static_cast<size_t>(i)];
    const int32_t score =
        i < 0 ? score_end : score_end - scores[static_cast<size_t>(i)];
    if (score > max_score) {
      max_score = score;
      max_i = i;
    } else if (max_score - score > max_drop) {
      break;
    }
  } while (i >= 0 && marks[static_cast<size_t>(i)] == 0);
  for (i = start; i >= 0 && i != end_i;
       i = predecessors[static_cast<size_t>(i)])
    marks[static_cast<size_t>(i)] = 0;
  return max_i;
}

// Bias the collapse key. FlatInt64Map's hash folds the
// high word into the low one, which sends diagonal -a to the slot of a - 1.
// Biased by 2^31, every diagonal of int32 coordinates is a key in [0, 2^32),
// where that hash is the identity, so a diagonal d >= 0 keeps its slot.
inline int64_t dense_diagonal_key(int64_t d) { return d + (int64_t{1} << 31); }

// A placement run has weight Q-q = R-r, diagonal d = r-q = R-Q.
// Extending a chain adds the target weight less overlap and drift.
// A zero carry starts fresh.
namespace dense_search {

constexpr int scale = 250;
constexpr int leaf_size = 8;

inline int drift(int64_t d, float gap) {
  if (d == 0)
    return 0;
  const float linear = gap * static_cast<float>(d);
  return static_cast<int>(linear + 0.5f * mg_log2(static_cast<float>(d + 1)));
}

// The scan needs P(D) >= floor(slope*D/scale) for both signed jumps.
// The tree also needs the suffix minimum of scale*P(D) - slope*D.
struct TabulatedPrices {
  static constexpr int span = 21;
  static constexpr int slope = 2 * span;
  static constexpr int limit = 100000;
  int fee[limit + 1], residual[limit + 1];
  bool valid = true;

  TabulatedPrices() {
    int low = INT32_MAX;
    for (int d = limit; d >= 0; --d) {
      fee[d] = drift(d, 0.008f * span);
      if ((d < limit && fee[d] > fee[d + 1]) || fee[d] < slope * d / scale)
        valid = false;
      low = std::min(low, scale * fee[d] - slope * d);
      residual[d] = low;
    }
  }

  int cost(int64_t d) const { return fee[d]; }
  int lower(int64_t d) const { return fee[d]; }
  int correction(int64_t d) const { return residual[d]; }
};

// No table proportional to the user's band. For 1 <= k <= 23, the
// margin of 1 in 2k-1 covers binary32 roundoff in 0.008f*k*D.
// Truncation loses at most scale-1 in the scaled integer bound.
struct DirectPrices {
  int slope;
  float gap;

  int cost(int64_t d) const { return drift(d, gap); }
  int lower(int64_t d) const { return static_cast<int>(slope * d / scale); }
  int correction(int64_t) const { return 1 - scale; }
};

// DenseChainParams::gap_doubling. A logarithm grows ever slower, so the
// searches' linear bound on it is 0.
struct DoublingPrices {
  static constexpr int slope = 0;
  float points;

  int cost(int64_t d) const {
    return d == 0 ? 0
                  : static_cast<int>(points *
                                     mg_log2(static_cast<float>(d + 1)));
  }
  int lower(int64_t d) const { return cost(d); }
  int correction(int64_t d) const { return scale * cost(d); }
};

// Both ordinary reaches constrain dq. Only a positive link cap also
// constrains dr. Express them as inclusive lower bounds on source ends.
template <bool capped> struct Reach {
  int64_t q, r;

  static Reach offsets(const DenseChainParams& p) {
    const int limit = std::min(p.max_dist_x, p.max_dist_y);
    const int64_t k = p.span;
    return {k - (capped ? std::min(limit, p.link_gap) : limit), k - p.link_gap};
  }

  Reach from(int query, int reference) const {
    return {query + q, reference + r};
  }

  bool admits(int Q, int R) const { return Q >= q && (!capped || R >= r); }
};

struct Link {
  int upper, max_Q, max_R;
  int16_t plus, minus;
};

// A reverse scan takes only strict improvements. Each signed key links to
// the previous strictly larger value. The links are also the build stacks.
template <class Prices, bool capped>
void scan(const Prices& price, Reach<capped> reach,
          const std::vector<DenseRun>& runs, int band, std::vector<Link>& links,
          std::vector<int32_t>& pred, std::vector<int32_t>& score) {
  const int n = int(runs.size());
  links.resize(n);
  pred.resize(n);
  score.resize(n);
  const int64_t slope = price.slope;
  const auto key = [&](int j, int sign) {
    return int64_t{scale} * score[j] + slope * sign * runs[j].d;
  };
  int row = 0, fall = 0, fall_Q = 0, fall_R = 0;
  int upper = 0, max_Q = 0, max_R = 0;
  for (int i = 0; i < n; ++i) {
    const auto& b = runs[i];
    // A suffix nonincreasing in any required coordinate has no predecessor.
    if (i) {
      const auto& prev = runs[i - 1];
      if (prev.r_begin != b.r_begin)
        row = i;
      if (prev.q_begin < b.q_begin)
        fall = i;
      if (prev.q_end < b.q_end)
        fall_Q = i;
      if (prev.r_end < b.r_end)
        fall_R = i;
    }
    const auto low = reach.from(b.q_begin, b.r_begin);
    int carry = 0, parent = -1;
    const int64_t tilt = slope * b.d;
    for (int j = std::min({row, fall, fall_Q, fall_R}) - 1; j >= 0;) {
      const auto& a = runs[j];
      const auto& link = links[j];
      if (link.upper <= carry || !low.admits(link.max_Q, link.max_R))
        break;
      if (key(j, 1) <= int64_t{scale} * carry + tilt) {
        j = link.plus;
        continue;
      }
      if (key(j, -1) <= int64_t{scale} * carry - tilt) {
        j = link.minus;
        continue;
      }
      if (a.q_begin < b.q_begin && a.q_end < b.q_end && a.r_end < b.r_end &&
          low.admits(a.q_end, a.r_end)) {
        const int64_t d = std::abs(a.d - b.d);
        if (d <= band) {
          const int overlap =
              std::max({0, a.q_end - b.q_begin, a.r_end - b.r_begin});
          const int v = score[j] - overlap - price.cost(d);
          if (v > carry) {
            carry = v;
            parent = j;
            if (carry == std::min(b.q_begin, b.r_begin))
              break;
          }
        }
      }
      --j;
    }
    pred[i] = parent;
    score[i] = b.w + carry;
    upper = std::max(upper, score[i]);
    max_Q = std::max(max_Q, b.q_end);
    if constexpr (capped)
      max_R = std::max(max_R, b.r_end);
    int u = i - 1, v = i - 1;
    while (u >= 0 && key(u, 1) <= key(i, 1))
      u = links[u].plus;
    while (v >= 0 && key(v, -1) <= key(i, -1))
      v = links[v].minus;
    links[i] = {upper, max_Q, max_R, int16_t(u), int16_t(v)};
  }
}

// A split on any of the four coordinates is a topological cut.
// Publish the left child's completed summary while solving its right sibling.
struct Point {
  int q, r, Q, R, d, id,
      score; // starts, exclusive ends, diagonal, original index, DP
};

struct Node {
  int64_t plus = INT64_MIN, minus = INT64_MIN, trim_q = INT64_MIN,
          trim_r = INT64_MIN;
  int upper = 0, last = -1, lo = INT32_MAX, hi = INT32_MIN;
  int q = INT32_MAX, r = INT32_MAX, Q = INT32_MAX, R = INT32_MAX;
  int max_Q = 0, max_R = 0;
  int64_t left, right; // children, or [-1-left, right) for a leaf (left < 0)

  void add(const Point& a, int64_t slope) {
    const int64_t s = int64_t{scale} * a.score, t = slope * a.d;
    plus = std::max(plus, s + t);
    minus = std::max(minus, s - t);
    trim_q = std::max(trim_q, s + t - int64_t{scale} * a.Q);
    trim_r = std::max(trim_r, s - t - int64_t{scale} * a.R);
    upper = std::max(upper, a.score);
    last = std::max(last, a.id);
    lo = std::min(lo, a.d);
    hi = std::max(hi, a.d);
    q = std::min(q, a.q);
    r = std::min(r, a.r);
    Q = std::min(Q, a.Q);
    R = std::min(R, a.R);
    max_Q = std::max(max_Q, a.Q);
    max_R = std::max(max_R, a.R);
  }

  void join(const Node& a, const Node& b) {
    plus = std::max(a.plus, b.plus);
    minus = std::max(a.minus, b.minus);
    trim_q = std::max(a.trim_q, b.trim_q);
    trim_r = std::max(a.trim_r, b.trim_r);
    upper = std::max(a.upper, b.upper);
    last = std::max(a.last, b.last);
    lo = std::min(a.lo, b.lo);
    hi = std::max(a.hi, b.hi);
    q = std::min(a.q, b.q);
    r = std::min(a.r, b.r);
    Q = std::min(a.Q, b.Q);
    R = std::min(a.R, b.R);
    max_Q = std::max(a.max_Q, b.max_Q);
    max_R = std::max(a.max_R, b.max_R);
  }
};

struct Scratch {
  std::vector<Point> points;
  std::vector<Node> nodes;
  std::vector<int> hints;
};

template <class Prices, bool capped> struct Search {
  Scratch& mem;
  std::vector<int32_t>& pred;
  std::vector<int32_t>& scores;
  const Prices& price;
  const int band;
  const Reach<capped> reach;
  Point* pts;
  int mask;
  struct Root {
    int64_t node;
    int upper, max_Q, max_R;
  };
  // After 32 spatial cuts, median partitions take at most 30 more.
  Root roots[64];
  int depth = 0;
  Point b;
  int carry, parent;
  int64_t tilt;
  Reach<capped> low;

  Search(const Prices& costs, Reach<capped> offsets, Scratch& s,
         std::vector<int32_t>& p, std::vector<int32_t>& f, int bw)
      : mem(s), pred(p), scores(f), price(costs), band(bw), reach(offsets) {}

  // A positive tie goes to the last original index, even across cuts.
  bool better(int v, int id) const {
    return v > carry || (v == carry && parent >= 0 && id > parent);
  }

  void offer(int i) {
    const auto& a = pts[i];
    if (!better(a.score, a.id) || a.q >= b.q || a.r >= b.r || a.Q >= b.Q ||
        a.R >= b.R || !low.admits(a.Q, a.R))
      return;
    const int64_t d = std::abs(int64_t(a.d) - b.d);
    if (d > band)
      return;
    const int v = a.score - std::max({0, a.Q - b.q, a.R - b.r}) - price.cost(d);
    if (better(v, a.id)) {
      carry = v;
      parent = a.id;
    }
  }

  int bound(const Node& a) {
    if (a.q >= b.q || a.r >= b.r || a.Q >= b.Q || a.R >= b.R ||
        !low.admits(a.max_Q, a.max_R) || !better(a.upper, a.last))
      return -1;
    const int64_t d =
        std::max({int64_t(0), int64_t(a.lo) - b.d, int64_t(b.d) - a.hi});
    if (d > band)
      return -1;
    const int raw = a.upper - price.lower(d);
    if (!better(raw, a.last))
      return -1;
    // Each sign gives an upper bound with and without its associated trim.
    const int64_t v =
        std::min(std::min(a.plus, a.trim_q + int64_t{scale} * b.q) - tilt,
                 std::min(a.minus, a.trim_r + int64_t{scale} * b.r) + tilt) -
        price.correction(d);
    if (v < 0)
      return -1;
    const int t = int(std::min<int64_t>(raw, v / scale));
    return better(t, a.last) ? t : -1;
  }

  void visit(int64_t k) {
    const auto* nodes = mem.nodes.data();
    while (nodes[k].left >= 0) {
      int64_t l = nodes[k].left, r = nodes[k].right;
      int x = bound(nodes[l]), y = bound(nodes[r]);
      if (y > x || (y == x && nodes[r].last > nodes[l].last)) {
        std::swap(l, r);
        std::swap(x, y);
      }
      if (x < 0)
        return;
      if (y >= 0) {
        visit(l);
        if (!better(y, nodes[r].last))
          return;
        k = r;
      } else
        k = l;
    }
    for (int i = int(nodes[k].right) - 1; i >= -1 - nodes[k].left; --i)
      offer(i);
  }

  void query(int lo, int stop, bool tied) {
    for (int j = lo; j < stop; ++j) {
      b = pts[j];
      low = reach.from(b.q, b.r);
      tilt = int64_t{price.slope} * b.d;
      carry = 0;
      parent = -1;
      int& hint = mem.hints[uint32_t(b.d) & mask];
      if (hint >= 0)
        offer(hint);
      if (!tied)
        for (int i = j - 1; i >= lo; --i)
          offer(i);
      // Each root carries the maxima over itself and all older roots.
      for (int t = depth - 1; t >= 0; --t) {
        const Root& a = roots[t];
        if (a.upper < carry || !low.admits(a.max_Q, a.max_R))
          break;
        if (bound(mem.nodes[a.node]) >= 0)
          visit(a.node);
      }
      pred[b.id] = parent;
      pts[j].score = scores[b.id] = carry + (b.Q - b.q);
      hint = j;
    }
  }

  int64_t node(int64_t l, int64_t r) {
    const int64_t index = static_cast<int64_t>(mem.nodes.size());
    mem.nodes.emplace_back();
    mem.nodes.back().left = l;
    mem.nodes.back().right = r;
    return index;
  }

  static int coord(const Point& a, int t) {
    return t == 0 ? a.q : t == 1 ? a.r : t == 2 ? a.Q : a.R;
  }

  // Outliers can stretch a dense axis. Cancel distinct pairs, then
  // verify the surviving candidate has a strict majority.
  bool majority(int lo, int stop, int t) const {
    int value = 0, votes = 0;
    for (int i = lo; i < stop; ++i) {
      const int x = coord(pts[i], t);
      if (votes == 0)
        value = x;
      votes += x == value ? 1 : -1;
    }
    if (votes == 0)
      return false;
    int hits = 0;
    for (int i = lo; i < stop; ++i)
      hits += coord(pts[i], t) == value;
    return hits > (stop - lo) / 2;
  }

  // Prefer two distinct levels, then a dense axis. At a tied coordinate
  // its opposite varies exactly with the diagonal. Use that instead of
  // the widest axis when neither dense split applies.
  int axis(int lo, int stop, const int* first, const int* last) const {
    int k = 0;
    for (int t = 0; t < 4; ++t) {
      if (last[t] == first[t])
        continue;
      int i = lo;
      for (; i < stop; ++i) {
        const int x = coord(pts[i], t);
        if (x != first[t] && x != last[t])
          break;
      }
      if (i == stop)
        return t;
      if (last[t] - first[t] >= last[k] - first[k])
        k = t;
    }
    for (int t = 0; t < 4; ++t) {
      if (first[t] == last[t] && first[t ^ 1] != last[t ^ 1]) {
        k = t ^ 1;
        break;
      }
    }
    for (int t = 0; t < 4; ++t) {
      const int64_t length = int64_t(last[t]) - first[t] + 1;
      if (length > 1 && length - 1 < last[k] - first[k] &&
          (length * length <= stop - lo ||
           (length < stop - lo && majority(lo, stop, t))))
        k = t;
    }
    return k;
  }

  int64_t partition(int lo, int stop, bool tied, int level, bool needed) {
    if (stop - lo <= leaf_size) {
      if (!tied)
        std::sort(pts + lo, pts + stop,
                  [](const Point& a, const Point& c) { return a.id < c.id; });
      query(lo, stop, tied);
      if (!needed)
        return -1;
      const int64_t k = node(-1 - lo, stop);
      for (int i = lo; i < stop; ++i)
        mem.nodes[k].add(pts[i], price.slope);
      return k;
    }
    int first[4] = {INT32_MAX, INT32_MAX, INT32_MAX, INT32_MAX}, last[4] = {};
    for (int i = lo; i < stop; ++i) {
      for (int t = 0; t < 4; ++t) {
        const int x = coord(pts[i], t);
        first[t] = std::min(first[t], x);
        last[t] = std::max(last[t], x);
      }
    }
    for (int t = 0; t < 4; ++t)
      if (first[t] == last[t])
        tied = true;
    // No internal edge and no future consumer.
    if (tied && !needed) {
      query(lo, stop, true);
      return -1;
    }
    const int t = axis(lo, stop, first, last);
    int mid = lo + (stop - lo) / 2;
    if (level < 32 && first[t] < last[t]) {
      const int cut = first[t] + (last[t] - first[t]) / 2;
      mid = int(
          std::partition(pts + lo, pts + stop,
                         [=](const Point& a) { return coord(a, t) <= cut; }) -
          pts);
    } else {
      std::nth_element(pts + lo, pts + mid, pts + stop,
                       [=](const Point& a, const Point& c) {
                         return coord(a, t) < coord(c, t);
                       });
    }
    const int64_t l = partition(lo, mid, tied, level + 1, needed || !tied);
    if (!tied) {
      const Node& a = mem.nodes[l];
      Root root{l, a.upper, a.max_Q, a.max_R};
      if (depth) {
        const Root& prev = roots[depth - 1];
        root.upper = std::max(root.upper, prev.upper);
        root.max_Q = std::max(root.max_Q, prev.max_Q);
        if constexpr (capped)
          root.max_R = std::max(root.max_R, prev.max_R);
      }
      roots[depth++] = root;
    }
    const int64_t r = partition(mid, stop, tied, level + 1, needed);
    if (!tied)
      --depth;
    if (!needed)
      return -1;
    const int64_t k = node(l, r);
    mem.nodes[k].join(mem.nodes[l], mem.nodes[r]);
    return k;
  }

  void run(const std::vector<DenseRun>& runs) {
    const int n = int(runs.size());
    pred.resize(n);
    scores.resize(n);
    mem.points.resize(n);
    pts = mem.points.data();
    for (int j = 0; j < n; ++j) {
      const auto& a = runs[j];
      pts[j] = {a.q_begin, a.r_begin, a.q_end, a.r_end, int(a.d), j, 0};
    }
    mem.nodes.clear();
    mem.nodes.reserve(n / 2 + leaf_size);
    mask = 1;
    while (mask < n && mask < 65536)
      mask *= 2;
    mem.hints.assign(mask, -1);
    --mask;
    partition(0, n, false, 0, false);
  }
};
} // namespace dense_search

// Per-thread scratch for dense_run_chain and chain_dense_colinear, kept at capacity across
// calls. Every vector is resized or assigned before it is read.
struct DenseChainScratch {
  ::fa::cpu::lr::FlatInt64Map<int32_t> open_runs;
  std::vector<int32_t> previous_r;
  std::vector<dense_search::Link> jumps;
  dense_search::Scratch regions;
  std::vector<int32_t> predecessors;
  std::vector<int32_t> marks;
  std::vector<std::pair<int32_t, int64_t>> ranked_ends;
  std::vector<int32_t> links;
};

DenseChainScratch& dense_chain_scratch() {
  static thread_local DenseChainScratch scratch;
  return scratch;
}

// The input is sorted by (r, q). Each diagonal keeps its open run.
std::vector<DenseRun>
dense_collapse_runs_stream(const std::vector<Anchor>& pool, int32_t span,
                           std::vector<int32_t>& links) {
  links.assign(pool.size(), -1);
  std::vector<DenseRun> runs;
  if (pool.empty())
    return runs;
  // d -> index of that diagonal's open run. The pool is ascending in r, so each diagonal's
  // anchors arrive in ascending r and its cuts do not depend on other diagonals.
  DenseChainScratch& scratch = dense_chain_scratch();
  ::fa::cpu::lr::FlatInt64Map<int32_t>& open = scratch.open_runs;
  open.clear();
  // At most one open run per anchor, held at load <= 0.5. The map is read only by key,
  // so its capacity moves no run.
  open.reserve(pool.size());
  std::vector<int32_t>& previous_r = scratch.previous_r; // parallel to `runs`
  previous_r.clear();
  runs.reserve(pool.size() / 4 + 1);
  previous_r.reserve(pool.size() / 4 + 1);
  for (size_t at_pool = 0; at_pool < pool.size(); ++at_pool) {
    const Anchor& anchor = pool[at_pool];
    const int32_t index = static_cast<int32_t>(at_pool);
    const int64_t d = static_cast<int64_t>(anchor.r) - anchor.q;
    auto found = open.find(dense_diagonal_key(d));
    const bool inserted = found == open.end();
    int32_t& which =
        inserted ? (open[dense_diagonal_key(d)] = -1) : found->second;
    if (!inserted && which >= 0) {
      const size_t at = static_cast<size_t>(which);
      const int64_t step = static_cast<int64_t>(anchor.r) - previous_r[at];
      if (step <= static_cast<int64_t>(span)) {
        // The k-mers overlap or touch, so the step is the newly matched
        // length.
        DenseRun& current = runs[at];
        current.w += static_cast<int32_t>(step);
        current.q_end = anchor.q + span;
        current.r_end = anchor.r + span;
        ++current.raw_count;
        links[static_cast<size_t>(current.last)] = index;
        current.last = index;
        previous_r[at] = anchor.r;
        continue;
      }
    }
    DenseRun current;
    current.d = d;
    current.q_begin = anchor.q;
    current.q_end = anchor.q + span;
    current.r_begin = anchor.r;
    current.r_end = anchor.r + span;
    current.w = span;
    current.raw_count = 1;
    current.first = current.last = index;
    which = static_cast<int32_t>(runs.size());
    runs.push_back(current);
    previous_r.push_back(anchor.r);
  }
  std::sort(runs.begin(), runs.end(), run_order_less);
  return runs;
}

DenseRunResult dense_run_chain(const std::vector<DenseRun>& runs,
                               const DenseChainParams& params) {
  DenseRunResult result;
  const int64_t count = static_cast<int64_t>(runs.size());
  if (count == 0)
    return result;
  DenseChainScratch& scratch = dense_chain_scratch();
  const auto solve = [&](const auto& prices, auto reach) {
    // Signed links hold the earlier indices and the -1 sentinel.
    if (count < params.diag_min_runs && count <= INT16_MAX) {
      dense_search::scan(prices, reach, runs, params.bw, scratch.jumps,
                         scratch.predecessors, result.scores);
    } else {
      dense_search::Search solver(prices, reach, scratch.regions,
                                  scratch.predecessors, result.scores,
                                  params.bw);
      solver.run(runs);
    }
  };
  const auto dispatch = [&](const auto& prices) {
    if (params.link_gap > 0)
      solve(prices, dense_search::Reach<true>::offsets(params));
    else
      solve(prices, dense_search::Reach<false>::offsets(params));
  };
  static const dense_search::TabulatedPrices table;
  if (params.gap_doubling > 0.0f)
    dispatch(dense_search::DoublingPrices{params.gap_doubling});
  else if (params.span == table.span && params.bw <= table.limit && table.valid)
    dispatch(table);
  else
    dispatch(
        dense_search::DirectPrices{2 * params.span - 1, params.chn_pen_gap});

  const auto& scores = result.scores;
  const auto& predecessors = scratch.predecessors;
  std::vector<std::pair<int32_t, int64_t>>& ranked_ends = scratch.ranked_ends;
  ranked_ends.clear();
  ranked_ends.reserve(static_cast<size_t>(count));
  for (int64_t i = 0; i < count; ++i) {
    if (scores[static_cast<size_t>(i)] >= params.min_sc)
      ranked_ends.emplace_back(scores[static_cast<size_t>(i)], i);
  }
  if (ranked_ends.empty())
    return result;
  std::sort(ranked_ends.begin(), ranked_ends.end(),
            [](const std::pair<int32_t, int64_t>& left,
               const std::pair<int32_t, int64_t>& right) {
              if (left.first != right.first)
                return left.first < right.first;
              return left.second < right.second;
            });
  auto& marks = scratch.marks;
  marks.assign(runs.size(), 0);
  const int32_t max_drop = params.bw;
  for (int64_t k = static_cast<int64_t>(ranked_ends.size()) - 1; k >= 0; --k) {
    const int64_t chain_start = ranked_ends[static_cast<size_t>(k)].second;
    if (marks[static_cast<size_t>(chain_start)] != 0)
      continue;
    const int32_t score_end = ranked_ends[static_cast<size_t>(k)].first;
    const int64_t end_i = backtrack_end(max_drop, score_end, scores,
                                        predecessors, marks, chain_start);
    int64_t length = 0;
    for (int64_t walk = chain_start; walk != end_i;
         walk = predecessors[static_cast<size_t>(walk)])
      ++length;
    // The cut run. chain_driver excludes the node whose net-negative link the chain would
    // pay for, which forfeits one span for an anchor but a whole run here, never re-seeded.
    // When no kept chain owns the cut run, it starts this chain at its fresh-start weight.
    const bool adopt_cut_run =
        end_i >= 0 && marks[static_cast<size_t>(end_i)] == 0;
    if (adopt_cut_run)
      ++length;
    std::vector<int32_t> indices(static_cast<size_t>(length));
    size_t fill = static_cast<size_t>(length);
    int64_t i = chain_start;
    for (; i != end_i; i = predecessors[static_cast<size_t>(i)]) {
      indices[--fill] = static_cast<int32_t>(i);
      marks[static_cast<size_t>(i)] = 1;
    }
    int32_t score =
        i < 0 ? score_end : score_end - scores[static_cast<size_t>(i)];
    if (adopt_cut_run) {
      indices[--fill] = static_cast<int32_t>(end_i);
      marks[static_cast<size_t>(end_i)] = 1;
      score += runs[static_cast<size_t>(end_i)].w;
    }
    // min_cnt counts runs here, where chain_driver counts anchors.
    if (score >= params.min_sc &&
        static_cast<int32_t>(indices.size()) >= params.min_cnt) {
      DenseRunChain chain;
      chain.idx = std::move(indices);
      chain.score = score;
      result.chains.push_back(std::move(chain));
    }
  }
  return result;
}

} // namespace

ChainResult chain_dense_colinear(std::vector<Anchor> anchors,
                                 DenseChainParams params) {
  ChainResult result;
  if (params.max_dist_x < params.bw)
    params.max_dist_x = params.bw;
  if (params.max_dist_y < params.bw)
    params.max_dist_y = params.bw;
  if (anchors.empty())
    return result;

  // Callers usually pass anchors strictly sorted by (r, q), the streaming builder's
  // precondition; sort only when an O(n) check fails.
  const auto rq_strictly_less = [](const Anchor& left, const Anchor& right) {
    if (left.r != right.r)
      return left.r < right.r;
    return left.q < right.q;
  };
  const bool rq_strictly_sorted =
      std::adjacent_find(
          anchors.begin(), anchors.end(),
          [&rq_strictly_less](const Anchor& left, const Anchor& right) {
            return !rq_strictly_less(left, right);
          }) == anchors.end();
  if (!rq_strictly_sorted)
    std::sort(anchors.begin(), anchors.end(), rq_strictly_less);
  result.anchors = std::move(anchors);

  std::vector<int32_t>& links = dense_chain_scratch().links;
  const std::vector<DenseRun> runs =
      dense_collapse_runs_stream(result.anchors, params.span, links);
  const DenseRunResult collapsed = dense_run_chain(runs, params);

  // Expand each run chain to its anchors. Within a run they ascend in r and q; across runs
  // a successor may overlap its predecessor, and its overlapped head, already discounted
  // by the trim, is dropped so the chain is strictly ascending in (q, r).
  result.chains.reserve(collapsed.chains.size());
  for (size_t which_chain = 0; which_chain < collapsed.chains.size();
       ++which_chain) {
    const DenseRunChain& chain = collapsed.chains[which_chain];
    std::vector<int32_t> idx;
    int32_t reserve = 0;
    for (const int32_t which : chain.idx)
      reserve += runs[static_cast<size_t>(which)].raw_count;
    idx.reserve(static_cast<size_t>(reserve));
    int32_t last_q = INT32_MIN;
    int32_t last_r = INT32_MIN;
    const auto emit_run = [&](const DenseRun& run) {
      for (int32_t at = run.first; at >= 0;
           at = links[static_cast<size_t>(at)]) {
        const Anchor& anchor = result.anchors[static_cast<size_t>(at)];
        if (anchor.q <= last_q || anchor.r <= last_r)
          continue;
        idx.push_back(at);
        last_q = anchor.q;
        last_r = anchor.r;
      }
    };
    for (size_t position = 0; position < chain.idx.size(); ++position)
      emit_run(runs[static_cast<size_t>(chain.idx[position])]);
    if (idx.empty())
      continue;
    result.chains.push_back(Chain{std::move(idx), chain.score});
  }
  return result;
}

std::size_t dense_chain_scratch_bytes() {
  const DenseChainScratch& s = dense_chain_scratch();
  return capacity_bytes(s.previous_r, s.jumps, s.regions.points, s.regions.nodes,
                        s.regions.hints, s.predecessors, s.marks, s.ranked_ends,
                        s.links) +
         s.open_runs.heap_bytes();
}

void release_dense_chain_scratch() {
  dense_chain_scratch() = DenseChainScratch{};
}

} // namespace chaining
} // namespace cpu
} // namespace fa
