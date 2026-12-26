// The places the read's leftover words name: rare words no candidate explains, voting on fine diagonal bins and cut where they stop lying together.
#include "leftover.h"

#include "../seed/scratch.h"
#include "../vote/vote.h"

#include <algorithm>
#include <cstddef>
#include <tuple>
#include <utility>

namespace fa::cpu::lr {
namespace {

// A reference position on a lane as one word: lane, contig, position.
std::uint64_t lane_word(PackedRefPos posting, std::uint32_t lane) {
  return (static_cast<std::uint64_t>(lane) << 63) | (posting >> 1);
}

// The candidates' pass windows, the best candidate's first.
class PassWindows {
 public:
  PassWindows(const DnaContext& context, const DnaPlacementFamily& family) {
    windows_.reserve(family.candidates.size());
    for (const DnaPlacementCandidate& candidate : family.candidates) {
      const int contig = candidate.peak.chr;
      const internal::HarvestWindow window = internal::pass_window(
          context, family, candidate,
          static_cast<int>(context.ref.contig_length(contig)));
      if (window.high <= window.low) continue;
      windows_.push_back(
          {lane_word(pack_ref_pos(static_cast<std::uint32_t>(contig),
                                  static_cast<std::uint32_t>(window.low)),
                     candidate.peak.is_rc ? 1 : 0),
           static_cast<std::uint64_t>(window.high - window.low)});
    }
  }

  bool hold(std::uint64_t word) const {
    for (const Window& window : windows_)
      if (word - window.low < window.length) return true;
    return false;
  }

 private:
  struct Window {
    std::uint64_t low = 0;
    std::uint64_t length = 0;
  };
  std::vector<Window> windows_;
};

// One posting of a leftover word: its diagonal bin with the contig and lane
// above it, its diagonal (position less the word's start on the lane), and the
// word's forward start and copies.
struct Vote {
  std::uint64_t bin = 0;
  std::int64_t diagonal = 0;
  int start = 0;
  std::uint32_t occurrence = 0;

  int contig() const { return static_cast<int>(bin >> 33); }
  int lane() const { return static_cast<int>(bin >> 32 & 1); }
};

// Keeps a bin before its contig's start positive.
constexpr std::int64_t kBinBase = std::int64_t{1} << 26;

std::uint64_t vote_bin(std::uint32_t contig, std::uint32_t lane,
                       std::int64_t diagonal) {
  const std::int64_t base = kBinBase * kLeftoverBinWidth;
  return static_cast<std::uint64_t>(contig) << 33 |
         static_cast<std::uint64_t>(lane) << 32 |
         static_cast<std::uint64_t>((diagonal + base) / kLeftoverBinWidth);
}

struct Place {
  int words = 0; // without overlap
  int contig = 0;
  int lane = 0;
  std::int64_t diagonal = 0; // the votes' median
  int begin = 0;             // forward span, the last word included
  int end = 0;
  std::uint32_t occurrence = 0; // the votes' median
};

// The votes of the read's leftover words, none when under `need` words are
// left.
std::vector<Vote> leftover_votes(const DnaContext& context,
                                 const DnaPlacementFamily& family,
                                 const std::vector<QuerySeed>& seeds,
                                 const std::vector<std::uint32_t>& slots,
                                 const ChainSeedLookupCache& lookups,
                                 int need) {
  // The rare seeds, picked without a branch: nothing would predict it.
  std::vector<std::uint32_t> rare(seeds.size() + 1);
  std::size_t count = 0;
  for (std::size_t at = 0; at < seeds.size(); ++at) {
    rare[count] = static_cast<std::uint32_t>(at);
    count += lookups.view_at(slots[at]).occurrence - 1u < kLeftoverMaxOcc;
  }
  // A list of several postings is read from the index: its line is requested
  // this many words ahead. The harvest reads the same lists next.
  constexpr std::size_t kPrefetchAhead = 12;
  const PassWindows windows(context, family);
  std::vector<Vote> votes;
  int left = 0;
  for (std::size_t at = 0; at < count; ++at) {
    if (at + kPrefetchAhead < count) {
      const KmerPostingView& ahead =
          lookups.view_at(slots[rare[at + kPrefetchAhead]]);
      if (ahead.occurrence > 1) __builtin_prefetch(ahead.positions.data());
    }
    const QuerySeed& seed = seeds[rare[at]];
    const std::uint32_t slot = slots[rare[at]];
    const KmerPostingView& view = lookups.view_at(slot);
    const PackedRefPos single = lookups.single_at(slot);
    const PackedRefPos* postings =
        view.count == 1 ? &single : view.positions.data();
    const auto lane_of = [&seed](PackedRefPos posting) {
      return (seed.z & 1u) ^ packed_ref_strand(posting);
    };
    bool explained = false;
    for (std::uint32_t i = 0; i < view.count && !explained; ++i)
      explained = windows.hold(lane_word(postings[i], lane_of(postings[i])));
    if (explained) continue;
    ++left;
    for (std::uint32_t i = 0; i < view.count; ++i) {
      const std::uint32_t lane = lane_of(postings[i]);
      Vote vote;
      vote.start = seed.read_pos;
      vote.diagonal =
          static_cast<std::int64_t>(packed_ref_local(postings[i])) -
          (lane == 0
               ? seed.read_pos
               : family.read_length - family.seed_length - seed.read_pos);
      vote.bin = vote_bin(packed_ref_contig(postings[i]), lane, vote.diagonal);
      vote.occurrence = view.occurrence;
      votes.push_back(vote);
    }
  }
  if (left < need) votes.clear();
  return votes;
}

template <class T>
T upper_median(std::vector<T>& values) {
  const auto middle =
      values.begin() + static_cast<std::ptrdiff_t>(values.size() / 2);
  std::nth_element(values.begin(), middle, values.end());
  return *middle;
}

// Cuts the votes of three neighbouring bins at the steps over
// kLeftoverMaxStep and keeps the pieces of at least `need` words.
void cut_places(std::vector<Vote>& votes, int seed_length, int need,
                std::vector<Place>& places) {
  std::sort(votes.begin(), votes.end(), [](const Vote& a, const Vote& b) {
    return a.start < b.start;
  });
  std::vector<std::int64_t> diagonals;
  std::vector<std::uint32_t> occurrences;
  for (std::size_t first = 0, last = 0; first < votes.size(); first = last) {
    Place place;
    diagonals.clear();
    occurrences.clear();
    int covered = 0;
    for (last = first; last < votes.size(); ++last) {
      const Vote& vote = votes[last];
      if (last != first && vote.start - votes[last - 1].start > kLeftoverMaxStep)
        break;
      if (vote.start >= covered) {
        ++place.words;
        covered = vote.start + seed_length;
      }
      diagonals.push_back(vote.diagonal);
      occurrences.push_back(vote.occurrence);
    }
    if (place.words < need) continue;
    place.contig = votes[first].contig();
    place.lane = votes[first].lane();
    place.diagonal = upper_median(diagonals);
    place.begin = votes[first].start;
    place.end = votes[last - 1].start + seed_length;
    place.occurrence = upper_median(occurrences);
    places.push_back(place);
  }
}

// The places the votes name. A bin with more votes than the one below it and
// no fewer than the one above it gathers the votes of all three.
std::vector<Place> voted_places(std::vector<Vote>& votes, int seed_length,
                                int need) {
  std::sort(votes.begin(), votes.end(), [](const Vote& a, const Vote& b) {
    return a.bin < b.bin;
  });
  struct Bin {
    std::size_t begin = 0;
    std::size_t end = 0;
    std::size_t size() const { return end - begin; }
  };
  std::vector<Bin> bins;
  for (std::size_t at = 0; at < votes.size(); ++at) {
    if (at == 0 || votes[at - 1].bin != votes[at].bin)
      bins.push_back({at, at});
    bins.back().end = at + 1;
  }
  std::vector<Place> places;
  std::vector<Vote> gathered;
  for (std::size_t b = 0; b < bins.size(); ++b) {
    const std::uint64_t own = votes[bins[b].begin].bin;
    const std::size_t low =
        b > 0 && votes[bins[b - 1].begin].bin == own - 1 ? b - 1 : b;
    const std::size_t high =
        b + 1 < bins.size() && votes[bins[b + 1].begin].bin == own + 1 ? b + 1
                                                                       : b;
    if ((low != b && bins[low].size() >= bins[b].size()) ||
        bins[high].size() > bins[b].size())
      continue;
    if (bins[high].end - bins[low].begin < static_cast<std::size_t>(need))
      continue;
    gathered.assign(
        votes.begin() + static_cast<std::ptrdiff_t>(bins[low].begin),
        votes.begin() + static_cast<std::ptrdiff_t>(bins[high].end));
    cut_places(gathered, seed_length, need, places);
  }
  return places;
}

// Sorts the places best first and drops those a better one over the same
// bases outweighs, and those past `limit`.
void keep_best_places(std::vector<Place>& places, std::size_t limit) {
  std::sort(places.begin(), places.end(), [](const Place& a, const Place& b) {
    return std::tie(b.words, a.contig, a.lane, a.diagonal, a.begin, a.end) <
           std::tie(a.words, b.contig, b.lane, b.diagonal, b.begin, b.end);
  });
  const auto outweighs = [](const Place& better, const Place& place) {
    const int shared =
        std::min(better.end, place.end) - std::max(better.begin, place.begin);
    return 2 * shared >= std::min(better.end - better.begin,
                                  place.end - place.begin) &&
           place.words * kLeftoverRivalRatio < better.words;
  };
  std::vector<Place> kept;
  for (const Place& place : places) {
    if (kept.size() >= limit) break;
    if (std::none_of(kept.begin(), kept.end(), [&](const Place& better) {
          return outweighs(better, place);
        }))
      kept.push_back(place);
  }
  places.swap(kept);
}

// The place as a whole-read peak of its words, on the vote's bin width.
DnaPlacementCandidate place_candidate(const DnaContext& context,
                                      const DnaPlacementFamily& family,
                                      const Place& place, int width) {
  const int last_start = place.end - family.seed_length;
  const auto oriented = [&](int start) {
    return place.lane == 0
               ? start
               : family.read_length - family.seed_length - start;
  };
  DnaPlacementCandidate candidate;
  VotePeak& peak = candidate.peak;
  peak.read_lo = 0;
  peak.read_hi = family.read_length;
  peak.chr = place.contig;
  peak.is_rc = place.lane == 1;
  peak.raw_ref_start = place.diagonal;
  peak.ref_pos = static_cast<int>(std::clamp<std::int64_t>(
      place.diagonal, 0,
      std::max<std::int64_t>(0, context.ref.contig_length(place.contig) -
                                    family.read_length)));
  peak.support = place.words;
  peak.center_support = place.words;
  peak.vote_score = place.words;
  peak.fold = place.words;
  peak.anchor.ref_start_bin =
      vote_floor_div(static_cast<int>(place.diagonal), width);
  peak.anchor.ref_start_bin_width = width;
  peak.anchor.median_occurrence = place.occurrence;
  peak.evidence_read_lo = std::min(oriented(place.begin), oriented(last_start));
  peak.evidence_read_hi = std::max(oriented(place.begin), oriented(last_start));
  const auto tile = [&family](int position) {
    return ::fa::cpu::voting::query_tile_for_position(
        position, family.read_length, family.seed_length, family.tile_count);
  };
  for (int at = tile(place.begin); at <= tile(place.end - 1); ++at)
    candidate.support.set(at);
  candidate.lane = place.lane;
  candidate.vote_evidence = place.words;
  return candidate;
}

} // namespace

void append_leftover_candidates(const DnaContext& context,
                                const LongReadSeedContext& seed_ctx,
                                const std::vector<QuerySeed>& seeds,
                                const std::vector<std::uint32_t>& slots,
                                const ChainSeedLookupCache& lookups,
                                DnaPlacementFamily& family) {
  const int need = context.opts.leftover_min_words;
  std::vector<Vote> votes =
      leftover_votes(context, family, seeds, slots, lookups, need);
  if (votes.empty()) return;
  std::vector<Place> places = voted_places(votes, family.seed_length, need);
  if (places.empty()) return;
  keep_best_places(
      places, static_cast<std::size_t>(context.opts.catalogue_lane_bound));
  const int width = std::max(
      1, effective_vote_diag_bin_width(seed_ctx, family.read_length));
  DnaPlacementFamily named;
  for (const Place& place : places) {
    DnaPlacementCandidate candidate =
        place_candidate(context, family, place, width);
    candidate.catalogue_rank = static_cast<int>(named.candidates.size());
    candidate.equivalence_key = named.candidates.size() + 1;
    ++(place.lane == 1 ? named.reverse_candidates : named.forward_candidates);
    named.candidates.push_back(std::move(candidate));
  }
  append_stretch_family(family, std::move(named));
}

} // namespace fa::cpu::lr
