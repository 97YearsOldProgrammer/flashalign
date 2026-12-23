#pragma once

#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace flashalign {

/** Form of the cs:Z difference string (minimap2 --cs[=short|long]); None writes none. */
enum class CsMode { None, Short, Long };

/**
 * The settings of an Aligner. An unset one takes the preset's value.
 *
 * A setting has the name of the command line's long option. Where the option is a letter, it has
 * mappy's or minimap2's word for it, else a plain one. settings() lists every one with its option
 * and what it does, and the manual flashalign.1 says more.
 */
struct Config {
  /// [-x] 'lr', 'lr:hq', 'splice', 'splice:hq', 'asm5', 'asm10' or 'asm20'. Empty takes the
  /// preset the index was built for, else 'lr'.
  std::string preset;
  std::optional<int> k;            ///< [index -k] fixed by a loaded index
  std::optional<int> s;            ///< [index -s] fixed by a loaded index
  std::optional<int> threads;      ///< [-t] 0 or unset: one per available CPU
  std::optional<bool> cigar;       ///< [-c] base-level alignment; unset is on

  // Placement
  std::optional<int> max_gap;          ///< [-g]
  std::optional<int> bw;               ///< [-r NUM1]
  std::optional<int> bw_long;          ///< [-r NUM2]
  std::optional<int> min_chain_score;  ///< [-m] DNA presets
  std::optional<double> pri_ratio;     ///< [-p]
  std::optional<int> best_n;           ///< [-N]
  std::optional<int> max_vote_occ;     ///< [--max-vote-occ]

  // Base-level alignment
  std::optional<int> match;                        ///< [-A]
  std::optional<int> mismatch;                     ///< [-B]
  std::optional<std::pair<int, int>> gap_open;     ///< [-O]
  std::optional<std::pair<int, int>> gap_extend;   ///< [-E]
  std::optional<int> score_N;                      ///< [--score-N]
  std::optional<int> zdrop;                        ///< [-z INT1]
  std::optional<int> zdrop_inv;                    ///< [-z INT2] a lone -z sets both
  std::optional<int> end_bonus;                    ///< [--end-bonus]
  std::optional<int> min_dp_score;                 ///< [-S]

  // Splice presets
  std::optional<int> max_intron_len;          ///< [-G] also sets bw and bw_long when those are unset
  std::optional<std::string> splice_strand;   ///< [-u] "f", "b", "r" or "n"
  std::optional<std::string> junc_bed;        ///< [--junc-bed]
  std::optional<int> junc_bonus;              ///< [--junc-bonus]

  // Output
  std::optional<CsMode> cs;   ///< [--cs]
  std::optional<bool> MD;     ///< [--MD]
  std::optional<bool> eqx;    ///< [--eqx]
};

/** One setting of Config, for a program that lists settings or reads them by name. */
struct Setting {
  using Member = std::variant<
      std::optional<int> Config::*, std::optional<double> Config::*,
      std::optional<bool> Config::*, std::optional<std::string> Config::*,
      std::optional<std::pair<int, int>> Config::*, std::optional<CsMode> Config::*>;

  std::string_view name;    ///< the member's name
  std::string_view option;  ///< the command line's option
  std::string_view about;   ///< what it does
  Member member;
};

/** Every setting but the preset, in the order of Config. */
const std::vector<Setting>& settings();

/** Why Config has no setting `name`, in a sentence: its name today, mappy's word, the command
 *  line's option, or the setting most like it. */
std::string unknown_setting(std::string_view name);

/**
 * Checks the settings that can be judged without an index.
 * @throws std::invalid_argument for a value outside its limits and, with a preset named, for a
 *         setting or a combination the preset refuses
 */
void check(const Config& config);

/**
 * The (k, s) pair a preset builds its index with.
 * @throws std::invalid_argument for a preset this API does not have
 */
std::pair<int, int> preset_seeding(const std::string& preset);

}  // namespace flashalign
