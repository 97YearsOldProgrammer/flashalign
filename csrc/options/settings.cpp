// The table of settings, their limits, and how a message names them.
#include "settings.h"

#include "../index/format.h"
#include "../vote/vote.h"
#include "options.h"

#include <algorithm>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <type_traits>

namespace fa::cpu::options {

namespace {

using U = UserOverrides;

constexpr double kAny = std::numeric_limits<int>::max();
constexpr ReadBy kEvery = ReadBy::EveryPreset;
constexpr ReadBy kDna = ReadBy::DnaPresets;
constexpr ReadBy kSplice = ReadBy::SplicePresets;

}  // namespace

const std::vector<Setting>& setting_table() {
  // name, option, field, lowest, highest, read by, base-level only, about
  static const std::vector<Setting> kTable = {
      {"k", "-k", &U::k, 1, kFaixMaxK, kEvery, false,
       "Length of the seed words. An index keeps the k it was built with."},
      {"s", "-s", &U::s, 1, kFaixMaxK, kEvery, false,
       "Syncmer size, 1 to k: a larger s samples more words. An index keeps its own."},
      {"threads", "-t", &U::threads, 0, kAny, kEvery, false,
       "Threads of map_batch() and of building an index; 0 is one per CPU."},
      {"cigar", "-c", &U::cigar, 0, 1, kEvery, false,
       "Align base by base. False only maps: no CIGAR, approximate ends, faster."},

      {"max_gap", "-g", &U::max_gap, 1, kAny, kEvery, false,
       "Longest gap a chain or an extension crosses, in bases."},
      {"bw", "-r", &U::bw, 1, kAny, kEvery, false,
       "Bandwidth at the ends of a read; on the splice presets, of the chain."},
      {"bw_long", "-r", &U::bw_long, 1, kAny, kEvery, false,
       "Bandwidth of the chain and between its seeds; at least bw, which on the splice presets "
       "is all it does."},
      {"min_chain_score", "-m", &U::min_chain_score, 1, kAny, kDna, false,
       "DNA presets: lowest score of a chain that is kept."},
      {"pri_ratio", "-p", &U::pri_ratio, 0, 1, kEvery, false,
       "Lowest score of a secondary alignment, as a share of its primary's."},
      {"best_n", "-N", &U::best_n, 0, kAny - 1, kEvery, false,
       "Most secondary alignments kept per read; 0 reports none."},
      {"max_vote_occ", "--max-vote-occ", &U::max_vote_occ, 0, kAny, kEvery, false,
       "Skip a seed found more often than this in the reference; 0 skips none. Unset, it "
       "follows the index."},

      {"match", "-A", &U::match, 1, 127, kEvery, true, "Score of a matching base."},
      {"mismatch", "-B", &U::mismatch, 1, 127, kEvery, true, "Penalty of a mismatch."},
      {"gap_open", "-O", &U::gap_open, 1, kAny, kEvery, true,
       "Penalty of opening a gap, (O1, O2); one number sets both."},
      {"gap_extend", "-E", &U::gap_extend, 1, kAny, kEvery, true,
       "Penalty of a gap base, (E1, E2): n bases cost min(O1 + n*E1, O2 + n*E2)."},
      {"score_N", "--score-N", &U::score_N, 0, kAny, kEvery, true,
       "Penalty of a base against an N; below mismatch."},
      {"zdrop", "-z", &U::zdrop, 0, kAny, kEvery, true,
       "How far the score may fall before the alignment is cut."},
      {"zdrop_inv", "-z", &U::zdrop_inv, 0, kAny, kDna, true,
       "DNA presets: the same where the cut may be an inversion; at most zdrop."},
      {"end_bonus", "--end-bonus", &U::end_bonus, -1, kAny, kEvery, true,
       "Score for reaching the end of the read; -1 is off."},
      {"min_dp_score", "-S", &U::min_dp_score, 0, kAny, kEvery, true,
       "Lowest alignment score of a record that is kept."},

      // The splice presets have no intron under 20 bases.
      {"max_intron_len", "-G", &U::max_intron_len, 20, kAny, kSplice, false,
       "Splice presets: longest intron, in bases. It also sets bw and bw_long when they are "
       "unset."},
      {"splice_strand", "-u", &U::splice_strand, 0, 0, kSplice, true,
       "Splice presets: how to find GT-AG. 'f' the reads are on the transcript strand, 'r' on "
       "the other, 'b' on either, 'n' leave it out."},
      {"junc_bed", "--junc-bed", &U::junc_bed, 0, 0, kSplice, true,
       "Splice presets: BED file of known junctions, which the alignment prefers."},
      {"junc_bonus", "--junc-bonus", &U::junc_bonus, 0, 127, kSplice, true,
       "Splice presets: score for a junction end found in junc_bed."},

      {"cs", "--cs", &U::cs, 0, 0, kEvery, true,
       "Write the cs difference string: True or 'short', or 'long'."},
      {"MD", "--MD", &U::MD, 0, 1, kEvery, true, "Write the MD difference string."},
      {"eqx", "--eqx", &U::eqx, 0, 1, kEvery, true, "Write = and X in the CIGAR instead of M."},

      // The command line's own.
      {"min_support", "--min-support", &U::min_support, 0, kAny, kEvery, false, ""},
      {"vote_ratio", "--vote-ratio", &U::vote_ratio, 0, 1, kDna, false, ""},
      {"max_chain_occ", "--max-chain-occ", &U::max_chain_occ, 0, kAny, kDna, false, ""},
      {"q_occ_frac", "--q-occ-frac", &U::q_occ_frac, 0, 1, kEvery, false, ""},
      {"occ_dist", "-e", &U::occ_dist, 0, kAny, kEvery, false, ""},
      {"vote_seeds", "-v", &U::vote_seeds, 0, kAny, kDna, false, ""},
      {"vote_tiles", "-v", &U::vote_tiles, 1, voting::kMaxQueryTiles, kDna, false, ""},
      {"vote_width", "-W", &U::vote_width, 1, kAny, kEvery, false, ""},
      {"vote_width_div", "-W", &U::vote_width_div, 0, kAny, kDna, false, ""},
      {"dw_max", "--dw-max", &U::dw_max, 1, kAny, kDna, false, ""},
      {"max_cands", "--max-cands", &U::max_cands, 1, voting::kAllChainsLaneBound, kDna, false,
       ""},
      {"vote_spacing", "--vote-spacing", &U::vote_spacing, 0, kAny, kSplice, false, ""},
      {"rival_min_diff", "--rival-min-diff", &U::rival_min_diff, 0, kAny, kSplice, false, ""},
  };
  return kTable;
}

namespace {

const Setting* find_setting(std::string_view name) {
  for (const Setting& row : setting_table())
    if (row.name == name) return &row;
  return nullptr;
}

std::string text_of(int value) { return std::to_string(value); }
std::string text_of(double value) {
  std::ostringstream out;
  out << value;
  return out.str();
}
std::string text_of(const std::pair<int, int>& value) {
  return std::to_string(value.first) + "," + std::to_string(value.second);
}

// 0 when the option holds this setting alone, else its place in the option, from 1.
int place_in_option(const Setting& setting) {
  int place = 0;
  int held = 0;
  for (const Setting& row : setting_table()) {
    if (row.option != setting.option) continue;
    ++held;
    if (row.name == setting.name) place = held;
  }
  return held > 1 ? place : 0;
}

bool holds_text(const Setting& setting) {
  return std::holds_alternative<std::optional<std::string> U::*>(setting.member) ||
         std::holds_alternative<std::optional<CsMode> U::*>(setting.member);
}
bool holds_pair(const Setting& setting) {
  return std::holds_alternative<std::optional<std::pair<int, int>> U::*>(setting.member);
}

std::string in_keywords(const Setting& setting, std::string_view value) {
  std::string out(setting.name);
  if (value.empty()) return out;
  if (holds_text(setting)) return out + "='" + std::string(value) + "'";
  if (!holds_pair(setting)) return out + "=" + std::string(value);
  const std::size_t comma = value.find(',');
  return out + "=(" + std::string(value.substr(0, comma)) + ", " +
         std::string(value.substr(comma + 1)) + ")";
}

std::string in_options(const Setting& setting, std::string_view value) {
  const int place = place_in_option(setting);
  if (place == 0)
    return std::string(setting.option) + (value.empty() ? "" : " " + std::string(value));
  const std::string out = std::string(place == 1 ? "the first" : "the second") + " value of " +
                          std::string(setting.option);
  return value.empty() ? out : out + " (" + std::string(value) + ")";
}

}  // namespace

const Setting& setting(std::string_view name) {
  if (const Setting* row = find_setting(name)) return *row;
  throw std::logic_error("no setting " + std::string(name));
}

std::string spell(std::string_view text, Voice voice) {
  std::string out;
  while (!text.empty()) {
    const std::size_t open = text.find('{');
    out += text.substr(0, open);
    if (open == std::string_view::npos) break;
    text.remove_prefix(open);
    const std::size_t close = text.find('}');
    const std::string_view mark =
        text.substr(1, close == std::string_view::npos ? close : close - 1);
    const std::size_t equals = mark.find('=');
    std::string_view name = mark.substr(0, equals);
    const bool whole = !name.empty() && name.back() == '*';
    if (whole) name.remove_suffix(1);
    const std::string_view value =
        equals == std::string_view::npos ? std::string_view() : mark.substr(equals + 1);
    const Setting* row = find_setting(name);
    if (close == std::string_view::npos || (row == nullptr && name != "preset")) {
      out += '{';
      text.remove_prefix(1);
      continue;
    }
    if (row != nullptr)
      out += voice == Voice::Keyword ? in_keywords(*row, value)
             : whole                 ? std::string(row->option)
                                     : in_options(*row, value);
    else if (voice == Voice::Keyword)
      out += "preset" + (value.empty() ? "" : "='" + std::string(value) + "'");
    else
      out += "-x" + (value.empty() ? "" : " " + std::string(value));
    text.remove_prefix(close + 1);
  }
  return out;
}

void check_limits(const Setting& setting, const UserOverrides& typed) {
  const std::string name = "{" + std::string(setting.name) + "}";
  const auto with = [&](const std::string& value) {
    return "{" + std::string(setting.name) + "=" + value + "}";
  };
  std::visit(
      [&](auto member) {
        const auto& value = typed.*member;
        if (!value) return;
        using Value = std::decay_t<decltype(*value)>;
        if constexpr (std::is_same_v<Value, int> || std::is_same_v<Value, double>) {
          if (*value >= setting.lo && *value <= setting.hi) return;
          // The resolver holds s to the k in force.
          const std::string limits =
              setting.name == "s" ? "from 1 to k"
              : setting.name == "max_cands"
                  ? "from 1 to 64, or to 16383 on the overlap presets"
              : setting.hi >= kAny - 1
                  ? text_of(setting.lo) + " or more"
                  : "from " + text_of(setting.lo) + " to " + text_of(setting.hi);
          throw SettingError(name + " must be " + limits + ", got " + text_of(*value));
        } else if constexpr (std::is_same_v<Value, std::pair<int, int>>) {
          if (value->first < setting.lo || value->second < 0)
            throw SettingError(with(text_of(*value)) +
                               ": the first value must be 1 or more, the second 0 or more");
        } else if constexpr (std::is_same_v<Value, std::string>) {
          if (setting.name == "splice_strand" && *value != "f" && *value != "b" &&
              *value != "r" && *value != "n")
            throw SettingError(name +
                               " must be 'f' (reads on the transcript strand), 'r' (on the "
                               "other), 'b' (either) or 'n' (no GT-AG), got '" + *value + "'");
          if (setting.name == "junc_bed" && value->empty())
            throw SettingError(name + " must be a path, got ''");
        }
      },
      setting.member);
}

void check_limits(const UserOverrides& typed) {
  for (const Setting& row : setting_table()) check_limits(row, typed);
}

namespace {

bool is_typed(const Setting& setting, const UserOverrides& typed) {
  return std::visit(
      [&](auto member) {
        const auto& value = typed.*member;
        using Value = std::decay_t<decltype(*value)>;
        // Off is what these are when nobody asks.
        if constexpr (std::is_same_v<Value, bool>) return value.value_or(false);
        if constexpr (std::is_same_v<Value, CsMode>)
          return value.value_or(CsMode::None) != CsMode::None;
        return value.has_value();
      },
      setting.member);
}

bool reads(std::string_view preset, const Setting& setting) {
  return setting.read_by == ReadBy::EveryPreset ||
         (setting.read_by == ReadBy::SplicePresets) == is_rna_preset(preset);
}

// Whether `setting` acts under `preset` on base-level alignment only.
bool needs_cigar(const Setting& setting, std::string_view preset) {
  const bool splice = is_rna_preset(preset);
  // The splice presets band their chain with bw, and the assembly presets their first pass.
  if (setting.name == "bw") return !splice && !is_assembly_preset(preset);
  // Only their CIGAR path weighs one locus against another by score.
  if (setting.name == "pri_ratio" || setting.name == "rival_min_diff") return splice;
  return setting.base_level;
}

}  // namespace

void check_read_by(const UserOverrides& typed, std::string_view preset) {
  const bool splice = is_rna_preset(preset);
  for (const Setting& row : setting_table()) {
    if (reads(preset, row) || !is_typed(row, typed)) continue;
    // The command line takes -z whole under every preset, as minimap2 does.
    if (row.name == "zdrop_inv") continue;
    // Every preset reads the first value of -W.
    const bool whole = row.name != "vote_width_div";
    std::string text = "{" + std::string(row.name) + (whole ? "*" : "") + "} belongs to the " +
                       (splice ? "DNA presets" : "splice presets (splice, splice:hq)") +
                       ", and this is preset '" + std::string(preset) + "'";
    if (row.option == "-v") text += "; the splice presets take {vote_spacing}";
    throw SettingError(text);
  }
}

std::vector<const Setting*> typed_base_level(const UserOverrides& typed, std::string_view preset) {
  std::vector<const Setting*> out;
  for (const Setting& row : setting_table())
    if (needs_cigar(row, preset) && reads(preset, row) && is_typed(row, typed)) out.push_back(&row);
  return out;
}

std::string_view closest(std::string_view word, const std::vector<std::string_view>& words) {
  std::string_view best;
  double best_likeness = 0.6;  // the cutoff of Python's difflib
  for (const std::string_view other : words) {
    // Twice the longest common subsequence over both lengths.
    std::vector<int> row(other.size() + 1, 0);
    for (const char letter : word) {
      int diagonal = 0;
      for (std::size_t j = 0; j < other.size(); ++j) {
        const int above = row[j + 1];
        row[j + 1] = letter == other[j] ? diagonal + 1 : std::max(above, row[j]);
        diagonal = above;
      }
    }
    const double likeness =
        2.0 * row.back() / static_cast<double>(std::max<std::size_t>(1, word.size() + other.size()));
    if (likeness > best_likeness) {
      best_likeness = likeness;
      best = other;
    }
  }
  return best;
}

namespace {

struct Named {
  std::string_view name;
  std::string_view text;
};

// The settings of flashalign 0.5.1 that have another name now, or none.
constexpr Named kOldNames[] = {
    {"syncmer_s", "is now 's'"},
    {"full_read_cigar", "is now 'cigar'"},
    {"dp_bw", "is now 'bw'"},
    {"dp_bw_long", "is now 'bw_long'"},
    {"dp_match", "is now 'match'"},
    {"dp_mismatch", "is now 'mismatch'"},
    {"dp_gap_open1", "is now the first value of 'gap_open', as gap_open=(4, 24)"},
    {"dp_gap_open2", "is now the second value of 'gap_open', as gap_open=(4, 24)"},
    {"dp_gap_extend1", "is now the first value of 'gap_extend', as gap_extend=(2, 1)"},
    {"dp_gap_extend2", "is now the second value of 'gap_extend', as gap_extend=(2, 1)"},
    {"dp_score_n", "is now 'score_N'"},
    {"dp_zdrop", "is now 'zdrop'"},
    {"dp_zdrop_inv", "is now 'zdrop_inv'"},
    {"dp_end_bonus", "is now 'end_bonus'"},
    {"dp_min_score", "is now 'min_dp_score'"},
    {"rna_max_intron", "is now 'max_intron_len'"},
    {"rna_strand_mode", "is now 'splice_strand', with 'b', 'f', 'r' and 'n' for 0, 1, 2 and 3"},
    {"rna_junction_bed", "is now 'junc_bed'"},
    {"rna_junction_bonus", "is now 'junc_bonus'"},
    {"rna_rival_pri_ratio", "is now 'pri_ratio', on every preset"},
    {"rna_max_loci", "is now 'best_n', which counts one fewer: rna_max_loci=6 is best_n=5"},
    {"emit_md", "is now 'MD'"},
    {"emit_eqx", "is now 'eqx'"},
    {"long_occ_cap", "is gone; 'max_vote_occ' sets the cap"},
    {"long_primary_occ_cap", "is gone, it had no effect; 'max_vote_occ' sets the cap"},
    {"rna_min_intron", "is gone, it had no effect: the shortest intron is always 20"},
    {"syncmer_downsample", "is gone: every seed of a read is used"},
    {"max_query_seeds", "is on the command line only, as -v"},
    {"vote_seed_spacing", "is on the command line only, as --vote-spacing"},
    {"vote_diag_bin_width", "is on the command line only, as -W"},
};

constexpr Named kMappyNames[] = {
    {"fn_idx_in", "give the reference first, as Aligner('ref.fa')"},
    {"fn_idx_out", "write an index with Aligner('ref.fa').index.save('ref.faix')"},
    {"seq", "give sequences in place of a file, as Aligner({'name': sequence})"},
    {"n_threads", "here it is 'threads'"},
    {"scoring", "here it is 'match', 'mismatch', 'gap_open', 'gap_extend' and 'score_N'"},
    {"sc_ambi", "here it is 'score_N'"},
    {"w", "seeds here are closed syncmers, which 's' sets"},
    {"min_cnt", "here 'min_chain_score' alone drops weak chains"},
    {"max_chain_skip", "chaining here skips nothing"},
    {"max_frag_len", "there are no paired reads here"},
    {"extra_flags", "every flag here is a setting of its own, such as 'eqx'"},
};

// The longest of `words` that is a whole part of `name`, as match is of match_score.
std::string_view part_of(std::string_view name, const std::vector<std::string_view>& words) {
  const std::string within = "_" + std::string(name) + "_";
  std::string_view longest;
  for (const std::string_view word : words)
    if (word.size() > longest.size() &&
        within.find("_" + std::string(word) + "_") != std::string::npos)
      longest = word;
  return longest;
}

}  // namespace

std::string unknown_setting_text(std::string_view name) {
  const std::string quoted = "'" + std::string(name) + "'";
  for (const Named& old : kOldNames)
    if (old.name == name) return quoted + " " + std::string(old.text);
  for (const Named& theirs : kMappyNames)
    if (theirs.name == name) return quoted + " is mappy's: " + std::string(theirs.text);
  std::vector<std::string_view> names{"preset"};
  for (const Setting& row : setting_table()) {
    if (!row.about.empty())
      names.push_back(row.name);
    else if (row.name == name)
      return quoted + " is on the command line only, as " + std::string(row.option);
  }
  std::string_view near = part_of(name, names);
  if (near.empty()) near = closest(name, names);
  return "there is no setting " + quoted +
         (near.empty() ? "; Config lists them" : "; did you mean '" + std::string(near) + "'?");
}

}  // namespace fa::cpu::options
