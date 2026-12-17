#pragma once

#include <optional>
#include <string>
#include <utility>

namespace flashalign {

/** Form of the cs:Z difference string (minimap2 --cs[=short|long]); None emits none. */
enum class CsMode { None, Short, Long };

/**
 * Mapping options, mirroring the alignment options in `flashalign align --help` and
 * `flashalign.1`. Unset optional fields inherit the preset's value; explicit values are
 * validated by the option resolver (throwing std::invalid_argument on refusal).
 */
struct Config {
  std::string preset = "lr";           ///< 'lr', 'lr:hq', 'splice', 'splice:hq', 'asm5', 'asm10', 'asm20' [-x]
  std::optional<int> k;                ///< seed k-mer length [-k]; validated against a prebuilt index
  std::optional<int> syncmer_s;        ///< closed-syncmer s [-s]; validated against a prebuilt index
  int threads = 0;                     ///< worker threads [-t]; 0 = available CPUs
  bool full_read_cigar = true;         ///< realize base-level CIGARs; false maps only (plain PAF)

  // Placement
  std::optional<int> dp_max_gap;           ///< maximum elongation/chain gap [-g]
  std::optional<int> dp_bw;                ///< bandwidth NUM1 [-r]
  std::optional<int> dp_bw_long;           ///< bandwidth NUM2 [-r]
  std::optional<int> min_chain_score;      ///< minimal chaining score [-m]; DNA only
  std::optional<double> pri_ratio;         ///< secondary-to-primary score ratio [-p], [0, 1]
  std::optional<int> best_n;               ///< secondary alignments retained per read [-N]; 0 suppresses secondaries
  std::optional<int> min_support;          ///< minimal seeds on a vote peak [--min-support]
  std::optional<int> max_vote_occ;         ///< vote seed occurrence cap [--max-vote-occ]; 0 = off, unset = preset/index rule
  std::optional<double> vote_ratio;        ///< vote admission ratio [--vote-ratio], [0, 1]; DNA only
  std::optional<int> max_chain_occ;        ///< dense-chain pool occurrence gate [--max-chain-occ]; 0 = off; DNA only
  std::optional<double> q_occ_frac;        ///< within-read repeat filter [--q-occ-frac], [0, 1]; 0 = off
  std::optional<int> occ_dist;             ///< seed-selection streak spacing [-e]; 0 = off
  std::optional<int> max_query_seeds;      ///< vote seeds per strand [-v NUM1]; 0 = all; DNA only
  std::optional<int> query_tiles;          ///< query tiles per read [-v NUM2], 1..4096; DNA only
  std::optional<int> vote_diag_bin_width;  ///< base vote diagonal bin width [-W NUM1]
  std::optional<int> vote_diag_slope_den;  ///< read-length divisor [-W NUM2]; 0 = fixed width; DNA only
  std::optional<int> vote_diag_width_max;  ///< cap on adaptive vote bin width [--dw-max]; DNA only
  std::optional<int> max_cands;            ///< placement candidates per strand [--max-cands], 1..64; DNA only

  // Alignment
  std::optional<int> dp_match;         ///< matching score [-A]
  std::optional<int> dp_mismatch;      ///< mismatch penalty [-B]
  std::optional<int> dp_score_n;       ///< ambiguous-base penalty [--score-N]
  std::optional<int> dp_gap_open1;     ///< first gap-open penalty [-O]
  std::optional<int> dp_gap_extend1;   ///< first gap-extension penalty [-E]
  std::optional<int> dp_gap_open2;     ///< second gap-open penalty [-O]
  std::optional<int> dp_gap_extend2;   ///< second gap-extension penalty [-E]
  std::optional<int> dp_zdrop;         ///< Z-drop score [-z NUM1]
  std::optional<int> dp_zdrop_inv;     ///< inversion Z-drop score [-z NUM2]; unset follows dp_zdrop
  std::optional<int> dp_end_bonus;     ///< alignment end bonus [--end-bonus], >= -1
  std::optional<int> dp_min_score;     ///< minimal peak DP alignment score [-S / --min-dp-score]

  // Splice
  std::optional<int> rna_max_intron;          ///< maximum intron length [-G]; sets dp_bw/dp_bw_long; splice only
  /// Transcript strand [-u]: 'auto'/'b', 'forward'/'f', 'reverse'/'r', 'none'/'n'; splice only.
  std::optional<std::string> rna_strand_mode;
  std::optional<std::string> rna_junction_bed;  ///< known junctions BED6/BED12 [--junc-bed]; splice only
  std::optional<int> rna_junction_bonus;        ///< known-junction bonus [--junc-bonus], [0, 127]; splice only
  std::optional<int> vote_seed_spacing;         ///< one vote seed per INT bases [--vote-spacing]; 0 = fixed 128; splice only

  // Output content
  CsMode cs = CsMode::None;   ///< cs:Z difference string [--cs]; implies full_read_cigar
  bool emit_md = false;       ///< MD:Z difference string [--MD]; implies full_read_cigar
  bool emit_eqx = false;      ///< =/X CIGAR operators [--eqx]
};

/**
 * The (k, syncmer_s) pair a preset builds its index with.
 * @throws std::invalid_argument for an unknown or refused preset
 */
std::pair<int, int> preset_seeding(const std::string& preset);

}  // namespace flashalign
