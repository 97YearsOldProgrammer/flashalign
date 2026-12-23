// The settings a user can type. One table gives each its name, its command-line option, its limits
// and the presets that read it; the command line, the C++ API and Python all go by it.
//
// A setting is a field here or in flashalign::Config, a row of the table in settings.cpp, and its
// use in resolve_options(). The help line of the option is in cli/parse.cpp.
#pragma once

#include <flashalign/config.hpp>

#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace fa::cpu::options {

using CsMode = ::flashalign::CsMode;

// What a user typed; an unset field keeps the value of the preset. The fields of
// flashalign::Config are public, these are the command line's alone.
struct UserOverrides : ::flashalign::Config {
  std::optional<int> min_support;
  std::optional<double> vote_ratio;
  std::optional<int> max_chain_occ;
  std::optional<double> q_occ_frac;
  std::optional<int> occ_dist;
  // -v: the vote's seeds per strand, 0 for every seed, and its query tiles per read.
  std::optional<int> vote_seeds;
  std::optional<int> vote_tiles;
  // -W and --dw-max: a read of length L votes into bins of clamp(L / vote_width_div, vote_width,
  // dw_max) bases; a divisor of 0 drops the length term.
  std::optional<int> vote_width;
  std::optional<int> vote_width_div;
  std::optional<int> dw_max;
  std::optional<int> max_cands;
  std::optional<int> vote_spacing;
  std::optional<int> rival_min_diff;
  // Overlap presets: print a pair from both of its reads.
  std::optional<bool> dual;
};

// The presets that read a setting; no other takes it.
enum class ReadBy { EveryPreset, DnaPresets, SplicePresets };

struct Setting {
  using Member = std::variant<
      std::optional<int> UserOverrides::*, std::optional<double> UserOverrides::*,
      std::optional<bool> UserOverrides::*, std::optional<std::string> UserOverrides::*,
      std::optional<std::pair<int, int>> UserOverrides::*,
      std::optional<CsMode> UserOverrides::*>;

  std::string_view name;    // the field; Python's keyword
  std::string_view option;  // one option may hold two settings, in table order
  Member member;
  double lo;  // the limits of a number; of a pair, those of its first value
  double hi;
  ReadBy read_by;
  bool base_level;         // acts on base-level alignment only, under every preset
  std::string_view about;  // Python's help; empty on the command line's own
};

const std::vector<Setting>& setting_table();
const Setting& setting(std::string_view name);

// How a caller writes a setting: best_n=5 in Python, -N 5 on the command line.
enum class Voice { Keyword, Option };

// `text` with every {name} and {name=value} written in `voice`. Of an option that holds two
// settings it says which value is meant; {name*} is the option as a whole.
std::string spell(std::string_view text, Voice voice);

// A refused setting. what() is in keywords; the command line spells text() in its options.
class SettingError : public std::invalid_argument {
 public:
  explicit SettingError(std::string text)
      : std::invalid_argument(spell(text, Voice::Keyword)), text_(std::move(text)) {}
  const std::string& text() const { return text_; }

 private:
  std::string text_;
};

// Each throws SettingError: a value outside its limits, for one setting or for all; a setting the
// preset does not read.
void check_limits(const Setting& setting, const UserOverrides& typed);
void check_limits(const UserOverrides& typed);
void check_read_by(const UserOverrides& typed, std::string_view preset);

// The typed settings that under `preset` act on base-level alignment only, in table order.
std::vector<const Setting*> typed_base_level(const UserOverrides& typed, std::string_view preset);

// The entry of `words` most like `word`, or "" when none is close.
std::string_view closest(std::string_view word, const std::vector<std::string_view>& words);

// Why no setting is called `name` (flashalign::unknown_setting).
std::string unknown_setting_text(std::string_view name);

}  // namespace fa::cpu::options
