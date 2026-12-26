// The presets' defaults, and the resolver every front shares: defaults, preset, the index's k and s, the typed settings, derived rules and checks.
#include "options.h"

#include "../index/format.h"
#include "../seed/seed.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

/**** dna_profile ****/

namespace fa {
namespace cpu {
namespace lr {

int dna_chain_max_candidates(const DnaLongOptions& mapping) noexcept {
  if (mapping.max_cands > 0)
    return mapping.max_cands;
  return std::max(mapping.chain_max_candidates_per_window,
                  mapping.vote_admission_ratio > 0.0
                      ? ::fa::cpu::voting::kCatalogueLaneBound
                      : ::fa::cpu::voting::kCountAdmissionLaneBound);
}

// N, the vote's occurrence cap for this run; 0 is no cap. Before an index is
// attached, the Platform rule gives the preset floor.
static int dna_resolved_vote_occ_cap(const DnaLongOptions& mapping) noexcept {
  LongOccPolicyConfig policy;
  policy.policy = mapping.long_occ_policy;
  policy.primary_occ_cap = mapping.long_primary_occ_cap;
  policy.platform_occ_cap = mapping.long_occ_cap;
  return effective_long_primary_occ_cap(policy);
}

DnaChainOccThresholds dna_chain_occ_thresholds(
    const DnaLongOptions& mapping) noexcept {
  const int vote_cap = dna_resolved_vote_occ_cap(mapping);
  DnaChainOccThresholds thresholds;
  thresholds.pool_gate_occ = mapping.dna_pool_gate_occ == kDnaPoolGateVoteCap
                                 ? vote_cap
                                 : mapping.dna_pool_gate_occ;
  return thresholds;
}

} // namespace lr
} // namespace cpu
} // namespace fa

/**** presets ****/

namespace fa {
namespace cpu {
namespace options {

// Asm marks the experimental assembly-to-reference rows.
enum class DnaPresetKind { Ont, HiFi, Asm };

// The placement values: the vote's seeds per strand and the query tiles per
// read, which -v sets.
struct DnaPlacementDefaults {
  int vote_seeds;
  int query_tiles;
};

constexpr DnaPlacementDefaults kReadPlacement{
    128, ::fa::cpu::voting::kQueryTileCount};
// Above 128 vote seeds the nested sampler applies (seed/seed.h).
constexpr DnaPlacementDefaults kAssemblyPlacement{4096, 2048};
constexpr DnaPlacementDefaults kOntOverlapPlacement{
    256, ::fa::cpu::voting::kQueryTileCount};

// An all-vs-all overlap row turns on both of its mechanisms (options.h
// skip_self, all_chains) and replaces --max-cands and --vote-ratio, and -m and
// --min-support where positive. Off on every other row.
struct DnaOverlapDefaults {
  bool on;
  int max_cands;
  double vote_ratio;
  int min_chain_score;
  int min_support;
  // --dual's default (options.h dual).
  bool dual;
};

constexpr DnaOverlapDefaults kNoOverlap{false, 0, 0.0, 0, 0, true};
// The all-chains lane's widest bound and count admission, minimap2's ava -m100
// and --dual=no.
constexpr DnaOverlapDefaults kHiFiOverlap{
    true, ::fa::cpu::voting::kAllChainsLaneBound, 0.0, 100, 0, false};
// The same with --min-support 2.
constexpr DnaOverlapDefaults kOntOverlap{
    true, ::fa::cpu::voting::kAllChainsLaneBound, 0.0, 100, 2, false};

// The mechanisms of the asm rows (options.h chain_two_pass,
// divergence_contrast, vote_stretch).
struct DnaAssemblyDefaults {
  bool chain_two_pass;
  bool divergence_contrast;
  int vote_stretch;
};

constexpr DnaAssemblyDefaults kNoAssembly{false, true, 0};
constexpr DnaAssemblyDefaults kAssembly{true, false, 1000000};

struct DnaPresetProfile {
  std::string_view name;
  DnaPresetKind kind;
  int k;
  int syncmer_s;
  int vote_diag_bin_width;
  // Adaptive vote width: W(L) = clamp(L / vote_diag_slope_den,
  // vote_diag_bin_width, vote_diag_width_max), in integers. A denominator of
  // 0 or less drops the length term.
  int vote_diag_slope_den;
  int vote_diag_width_max;
  int cigar_dp_match;
  int cigar_dp_mismatch;
  int cigar_dp_ambi;
  int cigar_dp_gap_open1;
  int cigar_dp_gap_extend1;
  int cigar_dp_gap_open2;
  int cigar_dp_gap_extend2;
  int cigar_dp_tail_zdrop;
  int cigar_dp_tail_end_bonus;
  int cigar_dp_bw;
  int cigar_dp_bw_long;
  int cigar_dp_max_gap;
  int inversion_gap;
  int cigar_dp_min_dp_max;
  // The gap-fill row -A -B -O -E -z --score-N set; the cigar_dp_* row above
  // is the end row, which prices every path. On an Asm row the two are equal
  // and the letters set both (options/options.cpp).
  int fill_dp_match;
  int fill_dp_mismatch;
  int fill_dp_ambi;
  int fill_dp_gap_open1;
  int fill_dp_gap_extend1;
  int fill_dp_gap_open2;
  int fill_dp_gap_extend2;
  int fill_dp_tail_zdrop;
  int fill_dp_inversion_zdrop;
  DnaPlacementDefaults placement;
  DnaOverlapDefaults overlap;
  DnaAssemblyDefaults assembly;
};

constexpr std::array<DnaPresetProfile, 7> kDnaPresetProfiles{{
    // End row as minimap2: lr is map-ont (-A2 -B4 -O4,24 -E2,1), lr:hq is
    // map-hifi (-A1 -B4 -O6,26 -E2,1). The fill rows are gentler on gaps.
    // lr:hq's -g is 5000, under map-hifi's 10000, which its strand floor and
    // inversion bounds keep.
    {"lr", DnaPresetKind::Ont, 21, 9, 64, 128, 2048,
     2, 4, 1, 4, 2, 24, 1, 400, -1, 500, 20000,
     5000, 5000, 80,
     4, 8, 2, 8, 4, 48, 1, 800, 200,
     kReadPlacement, kNoOverlap, kNoAssembly},
    {"lr:hq", DnaPresetKind::HiFi, 21, 5, 48, 64, 2048,
     1, 4, 1, 6, 2, 26, 1, 400, -1, 500, 20000,
     5000, 10000, 200,
     3, 12, 3, 18, 6, 78, 1, 1200, 600,
     kReadPlacement, kNoOverlap, kNoAssembly},
    // minimap2's asm5, asm10 and asm20 scoring with its -r1k,100k -g10k -s200
    // -z200, one row for the fills and the read ends; lr's seeding and vote
    // width.
    {"asm5", DnaPresetKind::Asm, 21, 9, 64, 128, 2048,
     1, 19, 1, 39, 3, 81, 1, 200, -1, 1000, 100000,
     10000, 10000, 200,
     1, 19, 1, 39, 3, 81, 1, 200, 200,
     kAssemblyPlacement, kNoOverlap, kAssembly},
    {"asm10", DnaPresetKind::Asm, 21, 9, 64, 128, 2048,
     1, 9, 1, 16, 2, 41, 1, 200, -1, 1000, 100000,
     10000, 10000, 200,
     1, 9, 1, 16, 2, 41, 1, 200, 200,
     kAssemblyPlacement, kNoOverlap, kAssembly},
    {"asm20", DnaPresetKind::Asm, 21, 9, 64, 128, 2048,
     1, 4, 1, 6, 2, 26, 1, 200, -1, 1000, 100000,
     10000, 10000, 200,
     1, 4, 1, 6, 2, 26, 1, 200, 200,
     kAssemblyPlacement, kNoOverlap, kAssembly},
    // Experimental all-vs-all read overlap, map-only: lr's row at k17 with
    // the vote width L/64, and lr:hq's row, as overlap rows. They follow the
    // row of their kind, which dna_preset_profile returns.
    {"ava-ont", DnaPresetKind::Ont, 17, 9, 64, 64, 2048,
     2, 4, 1, 4, 2, 24, 1, 400, -1, 500, 20000,
     5000, 5000, 80,
     4, 8, 2, 8, 4, 48, 1, 800, 200,
     kOntOverlapPlacement, kOntOverlap, kNoAssembly},
    {"ava-hifi", DnaPresetKind::HiFi, 21, 5, 48, 64, 2048,
     1, 4, 1, 6, 2, 26, 1, 400, -1, 500, 20000,
     5000, 10000, 200,
     3, 12, 3, 18, 6, 78, 1, 1200, 600,
     kReadPlacement, kHiFiOverlap, kNoAssembly},
}};

static const DnaPresetProfile* find_dna_preset_profile(
    std::string_view preset) {
  for (const auto& profile : kDnaPresetProfiles) {
    if (profile.name == preset) return &profile;
  }
  return nullptr;
}

// The seeds a vote peak needs: 3, or an overlap row's own where positive.
static int dna_min_support(const DnaPresetProfile& profile) {
  return profile.overlap.on && profile.overlap.min_support > 0
             ? profile.overlap.min_support
             : 3;
}

static const DnaPresetProfile& dna_preset_profile(DnaPresetKind kind) {
  for (const auto& profile : kDnaPresetProfiles) {
    if (profile.kind == kind) return profile;
  }
  throw std::logic_error("missing DNA preset profile");
}

// Installs a DNA preset's mapping defaults. (k, s) are resolved separately.
static void set_dna_long_platform_fields(
    lr::DnaLongOptions& mapping, CommonOptions& common,
    const DnaPresetProfile& profile) {
    mapping.vote_diag_bin_width = profile.vote_diag_bin_width;
    mapping.vote_diag_bin_width_adaptive = true;
    mapping.vote_diag_slope_den = profile.vote_diag_slope_den;
    mapping.vote_diag_width_max = profile.vote_diag_width_max;
    // The floor of the vote occurrence cap, on the splice presets too. The
    // engine raises it to the index's mid-occurrence quantile when larger
    // (seed/seed.h), up to long_occ_ceiling.
    mapping.long_occ_cap = 200;
    mapping.query_tiles = profile.placement.query_tiles;
    mapping.vote_admission_ratio = lr::kDnaProductionVoteAdmissionRatio;
    common.min_support = dna_min_support(profile);
    if (profile.overlap.on) {
      mapping.skip_self = true;
      mapping.all_chains = true;
      mapping.max_cands = profile.overlap.max_cands;
      mapping.vote_admission_ratio = profile.overlap.vote_ratio;
      if (profile.overlap.min_chain_score > 0)
        mapping.min_chain_score = profile.overlap.min_chain_score;
      mapping.dual = profile.overlap.dual;
    }
    // minimap2's min_ksw_len, the piece length of its gap-filling loop.
    mapping.cigar_dp_min_ksw_len = lr::kDnaMinKswLen;
    const bool hifi_row = profile.kind == DnaPresetKind::HiFi;
    // The vote's cap N is also the dense chain's pool gate
    // (engine/engine.cpp make_dna_context). lr:hq caps N at minimap2's
    // map-hifi 500. --max-chain-occ replaces N on the gate only.
    mapping.long_occ_ceiling =
        hifi_row ? lr::kDnaHiFiOccCeiling : lr::kDnaOccCeiling;
    mapping.dna_pool_gate_occ = lr::kDnaPoolGateVoteCap;
    // The within-read repeat filter; the all-chains lane keeps every seed.
    mapping.query_occ_frac =
        profile.overlap.on ? 0.0 : lr::kQueryOccFrac;
    // The vote's empty-tile rescue past N, up to M (seed/seed.h).
    mapping.dna_tile_rescue_occ =
        hifi_row ? lr::kDnaHiFiTileRescueOcc : lr::kDnaTileRescueOcc;
    // HiFi only: the chain MAPQ margin rule (dna/dna.h).
    mapping.chain_mapq_hifi_margin = profile.kind == DnaPresetKind::HiFi;
    // lr and lr:hq only: the chain MAPQ's vote ratios read the voters' fold,
    // its n_sub adds the vote's undrained copies, a record with no DP pair
    // reads mapq_alt on its chain pair, and the vote floor reads the vote
    // against the voters a query of its length can field (options.h
    // chain_mapq_voter_fold, chain_mapq_undrained_nsub, chain_mapq_chain_alt,
    // vote_floor_capacity); and the words no candidate explains name places
    // (options.h leftover_min_words).
    const bool read_row =
        profile.kind != DnaPresetKind::Asm && !profile.overlap.on;
    mapping.chain_mapq_voter_fold = read_row;
    mapping.chain_mapq_undrained_nsub = read_row;
    mapping.chain_mapq_chain_alt = read_row;
    mapping.vote_floor_capacity =
        read_row ? lr::kDnaChainMapqVoteFloorVoters : 0;
    mapping.leftover_min_words = read_row ? lr::kDnaLeftoverMinWords : 0;
    // lr and lr:hq only: a large gap stays inside one record and is drawn
    // along two paths (options.h flank_min_points, second_path).
    mapping.flank_min_points = read_row ? lr::kDnaFlankMinPoints : 0;
    mapping.second_path = read_row;
    // lr and lr:hq only: minimap2's seed selection (-e), whose seeds the pool
    // gates admit and the vote does not (options.h kOccDist).
    mapping.occ_dist = read_row ? lr::kOccDist : 0;
    // HiFi only: the late inversion probe's local-chain gate
    // (dna/dna.h).
    mapping.inversion_probe_local_gate = profile.kind == DnaPresetKind::HiFi;
    // The asm rows only: two chain passes, no divergence contrast cap and the
    // vote per stretch (options.h chain_two_pass, divergence_contrast,
    // vote_stretch).
    mapping.chain_two_pass = profile.assembly.chain_two_pass;
    mapping.divergence_contrast = profile.assembly.divergence_contrast;
    mapping.vote_stretch = profile.assembly.vote_stretch;
    common.max_query_seeds_per_strand = profile.placement.vote_seeds;
    mapping.cigar_dp_match = profile.cigar_dp_match;
    mapping.cigar_dp_mismatch = profile.cigar_dp_mismatch;
    mapping.cigar_dp_ambi = profile.cigar_dp_ambi;
    mapping.cigar_dp_gap_open1 = profile.cigar_dp_gap_open1;
    mapping.cigar_dp_gap_extend1 = profile.cigar_dp_gap_extend1;
    mapping.cigar_dp_gap_open2 = profile.cigar_dp_gap_open2;
    mapping.cigar_dp_gap_extend2 = profile.cigar_dp_gap_extend2;
    mapping.cigar_dp_tail_zdrop = profile.cigar_dp_tail_zdrop;
    mapping.cigar_dp_tail_end_bonus = profile.cigar_dp_tail_end_bonus;
    mapping.cigar_dp_bw = profile.cigar_dp_bw;
    mapping.cigar_dp_bw_long = profile.cigar_dp_bw_long;
    mapping.cigar_dp_max_gap = profile.cigar_dp_max_gap;
    mapping.inversion_gap = profile.inversion_gap;
    mapping.cigar_dp_min_dp_max = profile.cigar_dp_min_dp_max;
    mapping.fill_dp_match = profile.fill_dp_match;
    mapping.fill_dp_mismatch = profile.fill_dp_mismatch;
    mapping.fill_dp_ambi = profile.fill_dp_ambi;
    mapping.fill_dp_gap_open1 = profile.fill_dp_gap_open1;
    mapping.fill_dp_gap_extend1 = profile.fill_dp_gap_extend1;
    mapping.fill_dp_gap_open2 = profile.fill_dp_gap_open2;
    mapping.fill_dp_gap_extend2 = profile.fill_dp_gap_extend2;
    mapping.fill_dp_tail_zdrop = profile.fill_dp_tail_zdrop;
    mapping.fill_dp_inversion_zdrop = profile.fill_dp_inversion_zdrop;
}

bool is_assembly_preset(std::string_view preset) {
    const auto* profile = find_dna_preset_profile(preset);
    return profile && profile->kind == DnaPresetKind::Asm;
}

bool is_overlap_preset(std::string_view preset) {
    const auto* profile = find_dna_preset_profile(preset);
    return profile && profile->overlap.on;
}

bool lane_runs_stage(LaneStage stage, std::string_view preset) {
    const bool overlap = is_overlap_preset(preset);
    switch (stage) {
        case LaneStage::None:
            return true;
        case LaneStage::BaseLevelOutput:
        case LaneStage::BaseAlignment:
        case LaneStage::SamOutput:
        case LaneStage::Selection:
            return !overlap;
        case LaneStage::OverlapPairs:
            return overlap;
    }
    return true;
}

bool is_rna_preset(std::string_view preset) {
    return preset == "splice" || preset == "splice:hq";
}
static bool is_rna_hifi_preset(std::string_view preset) {
    return preset == "splice:hq";
}

static bool is_dna_long_preset(std::string_view preset) {
    return find_dna_preset_profile(preset) != nullptr;
}
bool preset_is_valid(std::string_view preset) {
    return is_dna_long_preset(preset) || is_rna_preset(preset);
}

PresetVoteDefaults preset_vote_defaults(std::string_view preset) {
  const DnaPresetProfile* profile = find_dna_preset_profile(preset);
  if (profile == nullptr)
    throw std::logic_error("preset_vote_defaults: not a DNA preset");
  return {profile->placement.vote_seeds, dna_min_support(*profile)};
}

PresetSeeding resolve_preset_seeding(std::string_view preset) {
    if (const auto* profile = find_dna_preset_profile(preset)) {
      return PresetSeeding{profile->k, profile->syncmer_s};
    }
    // Matches the seed density of minimap2's k=15, w=5 minimizers: closed
    // syncmers with k=15, s=10 have density 2/(k-s+1) = 1/3.
    return PresetSeeding{15, 10};
}

std::string seeding_note(std::string_view preset, int k, int s) {
  const PresetSeeding own = resolve_preset_seeding(preset);
  std::string kept;
  std::string wanted;
  const auto compare = [&](const std::string& name, int in_index, int in_preset) {
    if (in_index == in_preset) return;
    const std::string mark = (kept.empty() ? "{" : " and {") + name + "=";
    kept += mark + std::to_string(in_index) + "}";
    wanted += mark + std::to_string(in_preset) + "}";
  };
  compare("k", k, own.k);
  compare("s", s, own.syncmer_s);
  if (kept.empty()) return {};
  return "the index keeps the " + kept + " it was built with, not the " + wanted +
         " of preset '" + std::string(preset) +
         "'; for the preset's, build the index with that preset";
}

std::string no_junction_note(const std::string& path) {
  return "{junc_bed} changes nothing: " + path + " holds no junction";
}

std::vector<std::string_view> preset_names() {
  std::vector<std::string_view> names;
  const auto experimental = [](const DnaPresetProfile& profile) {
    return profile.kind == DnaPresetKind::Asm || profile.overlap.on;
  };
  for (const auto& profile : kDnaPresetProfiles)
    if (!experimental(profile)) names.push_back(profile.name);
  names.push_back("splice");
  names.push_back("splice:hq");
  for (const auto& profile : kDnaPresetProfiles)
    if (experimental(profile)) names.push_back(profile.name);
  return names;
}

// minimap2's names for the presets that have another here.
constexpr std::pair<std::string_view, std::string_view> kMinimap2Presets[] = {
    {"map-ont", "lr"},    {"map-hifi", "lr:hq"}, {"map-ccs", "lr:hq"},
    {"cdna", "splice"},   {"ava-pb", ""}};

std::string unknown_preset_text(std::string_view preset,
                                const std::vector<std::string_view>& known) {
  std::string text = "unknown preset '" + std::string(preset) + "'";
  std::string_view meant;
  bool minimap2s = false;
  for (const auto& [theirs, ours] : kMinimap2Presets) {
    if (theirs != preset) continue;
    minimap2s = true;
    meant = ours;
  }
  if (minimap2s && meant.empty())
    text += "; minimap2's " + std::string(preset) +
            " is for PacBio CLR reads, which have no preset here";
  else if (minimap2s)
    text += "; minimap2's " + std::string(preset) + " is {preset=" +
            std::string(meant) + "} here";
  else if (const std::string_view near = closest(preset, known); !near.empty())
    text += "; did you mean {preset=" + std::string(near) + "}?";
  text += minimap2s || text.back() != '?' ? "; the presets are " : " The presets are ";
  for (std::size_t i = 0; i < known.size(); ++i)
    text += (i == 0 ? "" : ", ") + std::string(known[i]);
  return text;
}

// Splice presets start from the matching DNA preset's placement defaults,
// then install minimap2 2.30's splice scoring. Explicit overrides come after.
static void set_splice_fields(
    lr::rna::RnaLongOptions& mapping, CommonOptions& common, bool hq) {
    set_dna_long_platform_fields(
        mapping.base, common,
        dna_preset_profile(hq ? DnaPresetKind::HiFi : DnaPresetKind::Ont));
    // RNA diagonals move with splicing, not indel drift, so RNA uses the
    // fixed vote width.
    mapping.base.vote_diag_bin_width_adaptive = false;
    mapping.base.vote_diag_slope_den = 0;
    mapping.base.vote_diag_width_max = mapping.base.vote_diag_bin_width;
    // Clear DNA-only settings inherited from the DNA preset. RNA never reads
    // them, but the resolved configuration should not show them.
    mapping.base.vote_admission_ratio = 0.0;
    mapping.base.cigar_dp_min_ksw_len = 0;
    mapping.base.chain_mapq_hifi_margin = false;
    mapping.base.chain_mapq_voter_fold = false;
    mapping.base.chain_mapq_undrained_nsub = false;
    mapping.base.chain_mapq_chain_alt = false;
    mapping.base.vote_floor_capacity = 0;
    mapping.base.leftover_min_words = 0;
    mapping.base.flank_min_points = 0;
    mapping.base.second_path = false;
    mapping.base.inversion_probe_local_gate = false;
    mapping.base.dna_pool_gate_occ = 0;
    mapping.base.dna_tile_rescue_occ = 0;
    // The vote's cap rule with the RNA seed shape's f, the DNA floor and no
    // ceiling; its N is every RNA occurrence gate's (options.h).
    mapping.base.long_occ_quantile_f = lr::kRnaOccQuantileF;
    mapping.base.long_occ_ceiling = 0;
    // The within-read repeat filter and the seed selection, at the vote's cap.
    mapping.base.query_occ_frac = lr::kQueryOccFrac;
    mapping.base.occ_dist = lr::kOccDist;
    // RNA's own support floor.
    common.min_support = 2;

    // minimap2's splice: a=1,b=2,q=2,e=1,q2=32,e2=0; splice:hq: b=4,q=6,q2=24.
    mapping.base.cigar_dp_match       = 1;
    mapping.base.cigar_dp_mismatch    = hq ? 4 : 2;
    mapping.base.cigar_dp_ambi        = 1;
    mapping.base.cigar_dp_gap_open1   = hq ? 6 : 2;
    mapping.base.cigar_dp_gap_extend1 = 1;
    mapping.base.cigar_dp_gap_open2   = hq ? 24 : 32;
    mapping.base.cigar_dp_gap_extend2 = 0;
    mapping.base.cigar_dp_tail_zdrop = 200;
    mapping.base.cigar_dp_tail_end_bonus = -1;
    mapping.base.cigar_dp_min_dp_max = 80;
    // -r: the fine chain's band, and a bound on it; -G sets both.
    mapping.base.cigar_dp_bw = 200000;
    mapping.base.cigar_dp_bw_long = 200000;
    // minimap2's max_gap under splice, also the fine chain's query gap.
    mapping.base.cigar_dp_max_gap = 2000;
    mapping.splice_transition = 0;
    // The penalty is used only by ksw2's scored-splice-site mode, which is
    // not exposed.
    mapping.splice_junction_bonus = 9;
    mapping.splice_junction_penalty = 5;
    mapping.splice_inversion_zdrop = 100;
    // Both strands, the GT-AG motif deciding: minimap2's -ub.
    mapping.strand_mode = 0;
    mapping.min_intron = 20;
    mapping.max_intron = 200000;
    // One vote seed per this many query bases, above the 128 per strand.
    mapping.vote_seed_spacing = hq ? 16 : 8;

    // RNA MAPQ parameters (rna/hit.cpp). ONT cDNA alignments often
    // cover less of the read, so `splice` uses a lower coverage threshold.
    mapping.rna_mapq_qcov_tau = hq ? 0.70 : 0.55;
    // Map-only, a second locus the vote found counts toward ambiguity whether or
    // not it was chained, discounted because nothing tested it.
    mapping.rna_mapq_disjoint_vote_damp = 0.90;
}

} // namespace options
} // namespace cpu
} // namespace fa

/**** resolve ****/

namespace fa::cpu::options {

using ::fa::cpu::lr::LongOccPolicy;

namespace {

using DnaOptions = ::fa::cpu::lr::DnaLongOptions;
using RnaOptions = ::fa::cpu::lr::rna::RnaLongOptions;

// A setting and its value in force, for a message.
std::string shown(std::string_view name, int value) {
  return "{" + std::string(name) + "=" + std::to_string(value) + "}";
}
std::string shown(std::string_view name, int first, int second) {
  return "{" + std::string(name) + "=" + std::to_string(first) + "," +
         std::to_string(second) + "}";
}

// Where a value in a message comes from when nobody typed it.
std::string source(bool typed) { return typed ? "" : "the preset's"; }

// Refuses two values that do not go together, each with its source.
[[noreturn]] void refuse_pair(const std::string& left, const std::string& left_source,
                              const std::string& relation, const std::string& right,
                              const std::string& right_source, const std::string& tail = "") {
  throw SettingError(left + (left_source.empty() ? " " : ", " + left_source + ", ") + relation +
                     " " + right + (right_source.empty() ? "" : ", " + right_source) + tail);
}

// k and s: the index's own, which a typed value must equal; without an index
// the typed value, else the preset's.
void apply_seeding(const ResolveRequest& request, const PresetSeeding& seeding,
                   IndexIdentity& index) {
  const UserOverrides& user = request.user;
  if (!request.index.has_index) {
    index.k = user.k.value_or(seeding.k);
    index.syncmer_s = user.s.value_or(seeding.syncmer_s);
    // s == k is legal, like minimap2's -w 1.
    if (user.s && *user.s > index.k)
      throw SettingError("{s} must be from 1 to k, which is " +
                         std::to_string(index.k) + ", got " +
                         std::to_string(*user.s));
    return;
  }
  index.k = request.index.k;
  index.syncmer_s = request.index.syncmer_s;
  const auto must_match = [](const char* name, const std::optional<int>& typed,
                             int built) {
    if (!typed || *typed == built) return;
    throw SettingError(shown(name, *typed) + " does not match the index, which was built with " +
                       shown(name, built) + " and keeps it; leave {" + name +
                       "} out, or build an index with " + shown(name, *typed));
  };
  must_match("k", user.k, index.k);
  must_match("s", user.s, index.syncmer_s);
}

// Threads, the CIGAR, which --cs and --MD imply as in minimap2, and the
// difference strings; every realizer writes those.
void apply_output(const ResolveRequest& request, bool overlap, CommonOptions& common) {
  const UserOverrides& user = request.user;
  if (user.threads) common.num_threads = *user.threads;
  if (user.cigar) common.enable_full_read_cigar = *user.cigar;
  if (user.cs) common.cs = *user.cs;
  if (user.MD) common.emit_md = *user.MD;
  if (user.eqx) common.emit_eqx = *user.eqx;
  if (common.cs != CsMode::None || common.emit_md)
    common.enable_full_read_cigar = true;
  // The CLI refuses this first, as a usage error.
  if (overlap && common.enable_full_read_cigar)
    throw SettingError("{preset=" + request.preset +
                       "} prints placements only; it is refused with a requested CIGAR");
}

// The vote, its occurrence cap and the seed filters.
void apply_vote(const UserOverrides& user, bool overlap, CommonOptions& common,
                DnaOptions& mapping, RnaOptions* rna) {
  if (user.min_support) common.min_support = *user.min_support;
  if (user.vote_seeds) common.max_query_seeds_per_strand = *user.vote_seeds;
  if (user.vote_tiles) mapping.query_tiles = *user.vote_tiles;
  if (user.vote_spacing) rna->vote_seed_spacing = *user.vote_spacing;
  if (user.vote_ratio) mapping.vote_admission_ratio = *user.vote_ratio;
  if (user.min_chain_score) mapping.min_chain_score = *user.min_chain_score;
  if (user.max_cands) {
    // The all-chains lane chains each contig and strand once and takes a
    // wider bound.
    if (!mapping.all_chains && *user.max_cands > ::fa::cpu::voting::kMaxCatalogueLaneBound)
      throw SettingError("{max_cands} must be from 1 to 64, or to 16383 on the overlap "
                         "presets, got " + std::to_string(*user.max_cands));
    mapping.max_cands = *user.max_cands;
  }
  // 0 is no cap; a value fixes the cap, which the index then does not move.
  if (user.max_vote_occ) {
    mapping.long_occ_policy =
        *user.max_vote_occ > 0 ? LongOccPolicy::Fixed : LongOccPolicy::Off;
    if (*user.max_vote_occ > 0) mapping.long_primary_occ_cap = *user.max_vote_occ;
  }
  // Replaces the vote's cap on the chain's pool only; 0 is ungated.
  if (user.max_chain_occ) mapping.dna_pool_gate_occ = *user.max_chain_occ;
  if (user.occ_dist) mapping.occ_dist = *user.occ_dist;
  if (user.q_occ_frac) {
    // The all-chains lane keeps every seed.
    if (overlap)
      throw SettingError("{q_occ_frac} is not read by the overlap presets, which keep every seed");
    mapping.query_occ_frac = *user.q_occ_frac;
  }
  if (user.dual) {
    if (!overlap) throw SettingError("--dual is valid only with ava-ont or ava-hifi");
    mapping.dual = *user.dual;
  }
  // A typed width leaves the preset's adaptive model on; a divisor of 0
  // drops its length term. While the term is on, a cap below the base width
  // would silently drop it.
  if (user.vote_width) mapping.vote_diag_bin_width = *user.vote_width;
  if (user.vote_width_div) mapping.vote_diag_slope_den = *user.vote_width_div;
  if (user.dw_max) mapping.vote_diag_width_max = *user.dw_max;
  if (mapping.vote_diag_bin_width_adaptive && mapping.vote_diag_slope_den > 0 &&
      mapping.vote_diag_width_max < mapping.vote_diag_bin_width)
    refuse_pair(shown("dw_max", mapping.vote_diag_width_max), source(user.dw_max.has_value()),
                "must be at least", shown("vote_width", mapping.vote_diag_bin_width),
                source(user.vote_width.has_value()), ", unless {vote_width_div} is 0");
}

// minimap2's max_gap, bw and bw_long. On a splice preset the longest intron
// sets both bands, as in mm_mapopt_max_intron_len, and a typed band then
// replaces it; the parser drops a -r typed before -G.
void apply_bands(const UserOverrides& user, DnaOptions& mapping, RnaOptions* rna) {
  if (user.max_intron_len) {
    rna->max_intron = *user.max_intron_len;
    mapping.cigar_dp_bw = *user.max_intron_len;
    mapping.cigar_dp_bw_long = *user.max_intron_len;
  }
  if (user.bw) mapping.cigar_dp_bw = *user.bw;
  if (user.bw_long) mapping.cigar_dp_bw_long = *user.bw_long;
  if (mapping.cigar_dp_bw > mapping.cigar_dp_bw_long) {
    const auto band_source = [&](bool typed) {
      return !typed && user.max_intron_len ? "which {max_intron_len} sets" : source(typed);
    };
    refuse_pair(shown("bw", mapping.cigar_dp_bw), band_source(user.bw.has_value()),
                "must not be larger than", shown("bw_long", mapping.cigar_dp_bw_long),
                band_source(user.bw_long.has_value()));
  }
  // The DP's gap; on a splice preset also the fine chain's query gap, on an
  // overlap preset the chain link's bound.
  if (user.max_gap) mapping.cigar_dp_max_gap = *user.max_gap;
}

// -p and -N, whose 0 keeps the preset's count (whoever prints the records
// leaves the secondary ones out), and the splice presets' own settings.
void apply_selection(const UserOverrides& user, DnaOptions& mapping, RnaOptions* rna) {
  if (user.pri_ratio) (rna ? rna->rival_pri_ratio : mapping.pri_ratio) = *user.pri_ratio;
  if (user.best_n && *user.best_n > 0) {
    if (rna) {
      rna->max_locus_chains = *user.best_n + 1;
      rna->rival_realize_max = *user.best_n;
    } else {
      mapping.secondary_max = *user.best_n;
    }
  }
  if (!rna) return;
  if (user.rival_min_diff) rna->rival_min_diff = *user.rival_min_diff;
  if (user.junc_bed) rna->junction_bed = *user.junc_bed;
  if (user.junc_bonus) rna->splice_junction_bonus = *user.junc_bonus;
  // rna::StrandMode: 0 both strands, 1 forward, 2 reverse, 3 no GT-AG.
  if (user.splice_strand)
    rna->strand_mode = static_cast<int>(std::string_view("bfrn").find(*user.splice_strand));
}

// The scoring row the settings set: on lr and lr:hq the gap fills', where the
// read ends keep the preset's; on a splice or assembly preset the one row.
void apply_scoring(const UserOverrides& user, bool assembly, bool cigar, DnaOptions& mapping,
                   RnaOptions* rna) {
  const bool fill = !rna && !assembly;
  int& match = fill ? mapping.fill_dp_match : mapping.cigar_dp_match;
  int& mismatch = fill ? mapping.fill_dp_mismatch : mapping.cigar_dp_mismatch;
  int& ambi = fill ? mapping.fill_dp_ambi : mapping.cigar_dp_ambi;
  int& open1 = fill ? mapping.fill_dp_gap_open1 : mapping.cigar_dp_gap_open1;
  int& open2 = fill ? mapping.fill_dp_gap_open2 : mapping.cigar_dp_gap_open2;
  int& extend1 = fill ? mapping.fill_dp_gap_extend1 : mapping.cigar_dp_gap_extend1;
  int& extend2 = fill ? mapping.fill_dp_gap_extend2 : mapping.cigar_dp_gap_extend2;
  int& zdrop = fill ? mapping.fill_dp_tail_zdrop : mapping.cigar_dp_tail_zdrop;
  int& zdrop_inv = rna    ? rna->splice_inversion_zdrop
                   : fill ? mapping.fill_dp_inversion_zdrop
                          : mapping.cigar_dp_inversion_zdrop;
  if (user.match) match = *user.match;
  if (user.mismatch) mismatch = *user.mismatch;
  if (user.score_N) ambi = *user.score_N;
  if (user.gap_open) std::tie(open1, open2) = *user.gap_open;
  if (user.gap_extend) std::tie(extend1, extend2) = *user.gap_extend;
  if (user.zdrop) zdrop = *user.zdrop;
  if (user.zdrop_inv) zdrop_inv = *user.zdrop_inv;
  // A splice preset looks for no inversion; its value only has to fit under zdrop.
  if (rna && !user.zdrop_inv) zdrop_inv = std::min(zdrop_inv, zdrop);
  if (rna && user.zdrop_inv) mapping.cigar_dp_inversion_zdrop = zdrop_inv;
  if (user.end_bonus) mapping.cigar_dp_tail_end_bonus = *user.end_bonus;
  if (user.min_dp_score) mapping.cigar_dp_min_dp_max = *user.min_dp_score;

  // minimap2's mm_check_opt.
  if (ambi >= mismatch)
    refuse_pair(shown("score_N", ambi), source(user.score_N.has_value()), "must be less than",
                shown("mismatch", mismatch), source(user.mismatch.has_value()));
  const std::string gaps = shown("gap_open", open1, open2) +
                           (user.gap_open ? "" : ", the preset's,") + " and " +
                           shown("gap_extend", extend1, extend2) +
                           (user.gap_extend ? "" : ", the preset's,");
  if (rna && extend2 != 0)
    throw SettingError(shown("gap_extend", extend1, extend2) +
                       ": the second value must be 0 on the splice presets, where a long gap "
                       "is an intron and costs the same at any length");
  const std::int64_t first = static_cast<std::int64_t>(open1) + extend1;
  const std::int64_t second = static_cast<std::int64_t>(open2) + extend2;
  if ((open1 != open2 || extend1 != extend2) && !(extend1 > extend2 && first < second))
    throw SettingError(gaps +
                       " do not fit together: the second gap cost must open dearer and extend "
                       "cheaper than the first (O1+E1 < O2+E2 and E1 > E2)");
  if (first + second > 127)
    throw SettingError(gaps + " are too large: O1+E1+O2+E2 must be at most 127, and is " +
                       std::to_string(first + second));
  // Two gaps would be cheaper than a mismatch, and the kernels return without an alignment.
  if (cigar && mismatch > 2 * first)
    throw SettingError(shown("mismatch", mismatch) + (user.mismatch ? "" : ", the preset's,") +
                       " is too large beside " + gaps.substr(0, gaps.find_last_not_of(',') + 1) +
                       ": it must be at most 2*(O1+E1), which is " + std::to_string(2 * first) +
                       ", or reads do not align");
  if (zdrop < zdrop_inv)
    refuse_pair(shown("zdrop_inv", zdrop_inv), source(user.zdrop_inv.has_value()),
                "must not be larger than", shown("zdrop", zdrop),
                source(user.zdrop.has_value()));

  // An assembly preset fills its gaps under that one row.
  if (assembly) {
    mapping.fill_dp_match = match;
    mapping.fill_dp_mismatch = mismatch;
    mapping.fill_dp_ambi = ambi;
    mapping.fill_dp_gap_open1 = open1;
    mapping.fill_dp_gap_extend1 = extend1;
    mapping.fill_dp_gap_open2 = open2;
    mapping.fill_dp_gap_extend2 = extend2;
    mapping.fill_dp_tail_zdrop = zdrop;
    mapping.fill_dp_inversion_zdrop = zdrop_inv;
  }
  // -S is in the end row's units; the inversion gates of a fill compare
  // fill-row scores.
  mapping.fill_dp_min_dp_max = static_cast<int>(std::min<std::int64_t>(
      std::numeric_limits<int>::max(),
      static_cast<std::int64_t>(mapping.cigar_dp_min_dp_max) *
          mapping.fill_dp_match / mapping.cigar_dp_match));
}

} // namespace

ResolvedMapOptions resolve_options(const ResolveRequest& request) {
  if (!preset_is_valid(request.preset))
    throw SettingError(unknown_preset_text(request.preset, preset_names()));
  const UserOverrides& user = request.user;
  check_limits(user);
  check_read_by(user, request.preset);

  const bool overlap = is_overlap_preset(request.preset);
  ResolvedMapOptions output;
  output.resolved_.index.from_index = request.index.has_index;
  if (is_rna_preset(request.preset)) {
    output.resolved_.mapping = RnaOptions{};
    set_splice_fields(*output.resolved_.rna(), output.resolved_.common,
                      is_rna_hifi_preset(request.preset));
  } else {
    output.resolved_.mapping = DnaOptions{};
    set_dna_long_platform_fields(output.resolved_.long_read(),
                                 output.resolved_.common,
                                 *find_dna_preset_profile(request.preset));
  }
  CommonOptions& common = output.resolved_.common;
  DnaOptions& mapping = output.resolved_.long_read();
  RnaOptions* rna = output.resolved_.rna();

  apply_seeding(request, resolve_preset_seeding(request.preset), output.resolved_.index);
  apply_output(request, overlap, common);
  apply_vote(user, overlap, common, mapping, rna);
  apply_bands(user, mapping, rna);
  apply_selection(user, mapping, rna);
  apply_scoring(user, is_assembly_preset(request.preset), common.enable_full_read_cigar, mapping,
                rna);
  return output;
}

} // namespace fa::cpu::options
