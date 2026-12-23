// Option parsing: the registry table that drives the parser and the help screens, and -R/--rg validation.
#include "cli/cli.h"

#include "api/api.h" // preset_is_valid

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

/**** option_registry ****/

namespace fa::cpu::cli {

namespace {

// Row fields, as in OptionSpec:
//   { id, short, long, kind, tier, modes, metavar, section, help, study,
//     stage, setting }
constexpr ValueKind kNone = ValueKind::None;
constexpr ValueKind kInt = ValueKind::Int;
constexpr ValueKind kPair = ValueKind::IntPair;
constexpr ValueKind kSizePair = ValueKind::SizePair;
constexpr ValueKind kSize = ValueKind::Size;
constexpr ValueKind kStr = ValueKind::Str;

constexpr HelpTier kStable = HelpTier::Stable;
constexpr HelpTier kDev = HelpTier::Dev;

constexpr unsigned A = ModeAlign;
constexpr unsigned I = ModeIndex;

constexpr LaneStage kBaseOutput = LaneStage::BaseLevelOutput;
constexpr LaneStage kBaseAlign = LaneStage::BaseAlignment;
constexpr LaneStage kSamOutput = LaneStage::SamOutput;
constexpr LaneStage kSelection = LaneStage::Selection;

// Section headers of the align screen, in screen order. The index screen is
// one list under "Options:".
constexpr std::string_view SEC_PLACEMENT = "Placement:";
constexpr std::string_view SEC_ALIGN = "Alignment:";
constexpr std::string_view SEC_SPLICE = "Splice:";
constexpr std::string_view SEC_IO = "Input/Output:";
constexpr std::string_view SEC_PRESET = "Preset:";
constexpr std::string_view SEC_IOPT = "options:"; // index subcommand
constexpr std::string_view HIDDEN = "";           // Dev rows render nowhere

// Why a Dev row is off the help screen (OptionSpec::study).
constexpr std::string_view STUDY_CLI_MANUAL =
    "documented in flashalign.1, not on the help screen";

// The row of a setting. options/settings.cpp owns its spelling, its limits and
// the presets that read it.
OptionSpec setting_row(std::string_view name, ValueKind kind,
                       std::string_view metavar, std::string_view section,
                       std::string_view help,
                       LaneStage stage = LaneStage::None, unsigned mode = A) {
  const std::string_view option = fa::cpu::options::setting(name).option;
  const bool letter = option.size() == 2;
  return {OptionId::Setting, letter ? option[1] : '\0',
          letter ? std::string_view() : option, kind, kStable, mode, metavar,
          section, help, "", stage, name};
}

// A spelling of a setting that is on no help screen.
OptionSpec hidden_setting_row(std::string_view name, std::string_view spelling,
                              ValueKind kind) {
  return {OptionId::Setting, '\0', spelling, kind, kDev, A, "", HIDDEN, "",
          STUDY_CLI_MANUAL, LaneStage::None, name};
}

const std::vector<OptionSpec>& specs_table() {
  // clang-format off: preserve the hand-aligned option table.
    static const std::vector<OptionSpec> kSpecs = {
        // align, shown by --help
        // minimap2's -g. On a DNA preset the chains' reach is max(-r's NUM2,
        // NUM), as minimap2's long join; on a splice preset it also sets the
        // fine chain's query gap, which the band does not raise; on an overlap
        // preset a chain link is also taken only within NUM on the query and
        // the target.
        setting_row("max_gap", kSize, "NUM", SEC_PLACEMENT,
         "stop alignment elongation if there are no seeds in NUM-bp [5000]"),
        // minimap2's -r. On a DNA preset NUM1 bands the read-end extensions,
        // and NUM2 the gap fills and the dense (whole-query) chains. On a
        // splice preset NUM1 bands the fine chain and NUM2 only bounds NUM1.
        setting_row("bw", kSizePair, "NUM[,NUM]", SEC_PLACEMENT,
         "alignment bandwidth, and gap-fill and chaining bandwidth [500,20000]", kBaseAlign),
        // minimap2's -m. DNA presets only; the splice presets keep their own
        // chain floors.
        setting_row("min_chain_score", kInt, "INT", SEC_PLACEMENT,
         "minimal chaining score (matching bases minus log gap penalty) [40]"),
        setting_row("pri_ratio", kStr, "FLOAT", SEC_PLACEMENT,
         "min secondary-to-primary score ratio [0.8]", kSelection),
        // As in minimap2: -N 5 keeps the best locus and at most five rivals,
        // and -N 0 is --secondary no. On a splice preset up to INT rivals are
        // realized; on a DNA preset both lanes retain at most INT secondary
        // alignments.
        setting_row("best_n", kInt, "INT", SEC_PLACEMENT,
         "retain at most INT secondary alignments [5]", kSelection),
        setting_row("min_support", kInt, "INT", SEC_PLACEMENT,
         "minimal number of seeds on a vote peak [3]"),
        // Unset, the cap is max(the preset's cap, the index's mid-occurrence
        // quantile); 0 disables it and a positive value fixes it. Every
        // occurrence gate of the lane follows it.
        setting_row("max_vote_occ", kInt, "INT", SEC_PLACEMENT,
         "max seed occurrences in voting [200]"),
        // Keeps every vote peak within ratio R of the read's best vote; 0
        // admits by count instead. A float, so parsed from a string like -p.
        // DNA presets only.
        setting_row("vote_ratio", kStr, "FLOAT", SEC_PLACEMENT,
         "min vote-to-best-vote ratio to keep a peak [0.25]"),
        // Drops seeds with more than N reference occurrences from the dense
        // chain's anchor pool, except the seeds the vote rescued. Unset, N is
        // the vote's cap; 0 is no gate. DNA presets only. Only this gate
        // bounds the pool; at 0 nothing does.
        setting_row("max_chain_occ", kInt, "INT", SEC_PLACEMENT,
         "max seed occurrences in chaining; 0 to disable, leaving repeats unbounded [200]"),
        // minimap2's --q-occ-frac: a read drops every seed key it holds more
        // times than the lane's occurrence cap (the chain cap on a DNA
        // preset, the vote cap on a splice preset) and in more than FLOAT of
        // its seeds. A float, so parsed from a string like -p. Every preset
        // but the overlap ones.
        setting_row("q_occ_frac", kStr, "FLOAT", SEC_PLACEMENT,
         "drop a seed repeated in the read past the occurrence cap and FLOAT of its seeds; 0 to disable [0.01]"),
        // minimap2's -e, occ_dist: each streak of the read's seeds over the
        // occurrence cap re-admits its rarest, one per INT bases of the
        // streak (minimap2's mm_seed_select), through every pool gate and,
        // on the splice presets, the vote. Every preset; lr, lr:hq and the
        // splice presets install 500, the others 0.
        setting_row("occ_dist", kInt, "INT", SEC_PLACEMENT,
         "sample a seed over the occurrence cap every INT bp; 0 to disable [500; experimental presets 0]"),
        // Above 128 seeds a DNA preset keeps the 128-seed selection and fills
        // it from the larger one (seed/seed.h). NUM2 is the catalogue's tile grid; a lone NUM1 keeps
        // the preset's. DNA presets only; the splice presets take
        // --vote-spacing.
        setting_row("vote_seeds", kPair, "NUM[,NUM]", SEC_PLACEMENT,
         "seeds per strand that vote (0 for all; at least --min-support), query tiles per read [128,128]"),
        // A read of length L votes into bins of clamp(L / NUM2, NUM1,
        // --dw-max) reference bases. NUM1 alone keeps the preset's NUM2, and
        // NUM2 0 fixes the width at NUM1. The splice presets take NUM1 alone;
        // --dw-max is DNA only.
        setting_row("vote_width", kPair, "NUM[,NUM]", SEC_PLACEMENT,
         "vote bin width in reference bases, read-length divisor that widens it [64,128]"),
        setting_row("dw_max", kInt, "INT", SEC_PLACEMENT,
         "cap on the vote bin width [2048]"),
        // The lane bound, DNA presets only, 1..64: the vote's peaks and the
        // catalogue's candidates per strand. Unset, 16 under ratio admission
        // and 4 under count admission (--vote-ratio 0).
        setting_row("max_cands", kInt, "INT", SEC_PLACEMENT,
         "max placement candidates per strand [16]"),

        // On lr and lr:hq -A -B -O -E -z --score-N set the DP row of the gap
        // fills between anchors; the read ends keep the preset's own row,
        // which also prices every path. On a splice or assembly preset they
        // set its one row. Defaults are lr's.
        setting_row("match", kInt, "INT", SEC_ALIGN,
         "matching score [4]", kBaseAlign),
        setting_row("mismatch", kInt, "INT", SEC_ALIGN,
         "mismatch penalty (larger value for lower divergence) [8]", kBaseAlign),
        setting_row("gap_open", kPair, "INT[,INT]", SEC_ALIGN,
         "gap open penalty [8,48]", kBaseAlign),
        setting_row("gap_extend", kPair, "INT[,INT]", SEC_ALIGN,
         "gap extension penalty; a k-long gap costs min{O1+k*E1,O2+k*E2} [4,1]", kBaseAlign),
        setting_row("zdrop", kPair, "INT[,INT]", SEC_ALIGN,
         "Z-drop score and inversion Z-drop score [800,200]", kBaseAlign),
        // minimap2's -s. RNA prints a supplementary piece only when its DP
        // maximum reaches it; a primary below it keeps its placement. DNA uses it as
        // the per-record emission floor when a CIGAR is realized, as
        // minimap2's mm_filter_regs; map-only ignores it.
        setting_row("min_dp_score", kInt, "INT", SEC_ALIGN,
         "minimal peak DP alignment score [80]", kBaseAlign),
        setting_row("score_N", kInt, "INT", SEC_ALIGN,
         "penalty of a mismatch involving ambiguous bases [2]", kBaseAlign),
        setting_row("end_bonus", kInt, "INT", SEC_ALIGN,
         "score bonus when alignment extends to the end of the query sequence [-1]", kBaseAlign),

        // As minimap2's -G, it also sets both -r values; between -G and -r
        // the later typed wins.
        setting_row("max_intron_len", kSize, "NUM", SEC_SPLICE,
         "max intron length (effective with -xsplice; changing -r) [200k]"),
        setting_row("splice_strand", kStr, "CHAR", SEC_SPLICE,
         "how to find GT-AG. f:transcript strand, b:both strands, r:reverse strand, n:don't match GT-AG [b]"),
        setting_row("junc_bed", kStr, "FILE", SEC_SPLICE,
         "junctions to prefer during base alignment []"),
        setting_row("junc_bonus", kInt, "INT", SEC_SPLICE,
         "score bonus for a splice donor or acceptor found in annotation [9]"),
        // A read of length L votes max(128, ceil(L / INT)) seeds per strand.
        setting_row("vote_spacing", kInt, "INT", SEC_SPLICE,
         "one vote seed per INT query bases, at least 128 per strand; 0 for a fixed 128 [8; splice:hq 16]"),

        {OptionId::Output,   'o', "--output", kStr, kStable, A,
         "FILE", SEC_IO, "output alignments to FILE [stdout]"},
        {OptionId::OutputSam, 'a', "", kNone, kStable, A,
         "", SEC_IO, "output in the SAM format (PAF by default)", "",
         kBaseOutput},
        {OptionId::PafCigar, 'c', "", kNone, kStable, A,
         "", SEC_IO, "output CIGAR in PAF", "", kBaseOutput},
        // As in minimap2 the value can only be attached (--cs=long); a bare
        // --cs means short.
        {OptionId::Cs, '\0', "--cs", kNone, kStable, A,
         "[=STR]", SEC_IO,
         "output the cs tag; STR is 'short' (if absent) or 'long' [none]", "",
         kBaseOutput},
        {OptionId::Md, '\0', "--MD", kNone, kStable, A,
         "", SEC_IO,
         "output the MD tag", "", kBaseOutput},
        // Applies to every realized CIGAR (SAM, SA:Z, cg:Z); plain PAF
        // has none.
        {OptionId::Eqx, '\0', "--eqx", kNone, kStable, A,
         "", SEC_IO,
         "write =/X CIGAR operators", "", kBaseAlign},
        {OptionId::SoftClipSupp, 'Y', "--soft-clip-supp", kNone, kStable, A,
         "", SEC_IO, "use soft clipping for supplementary alignments", "", kSamOutput},
        {OptionId::ReadGroup, 'R', "--rg", kStr, kStable, A,
         "STR", SEC_IO,
         "SAM read group line in a format like '@RG\\tID:foo\\tSM:bar' []", "", kSamOutput},
        {OptionId::SamHitOnly, '\0', "--sam-hit-only", kNone, kStable, A,
         "", SEC_IO,
         "in SAM, don't output unmapped reads", "", kSamOutput},
        {OptionId::PafNoHit, '\0', "--paf-no-hit", kNone, kStable, A,
         "", SEC_IO,
         "in PAF, output unmapped queries; the strand and the reference name fields are set to '*'"},
        // Also --secondary yes, the value as a separate word. yes emits one
        // record per mapped alternative (FLAG 0x100, tp:A:S, MAPQ 0, no SEQ); either
        // way the alternatives appear on the primary's XA:Z, md:i and s2:i.
        {OptionId::Secondary, '\0', "--secondary", kStr, kStable, A,
         "=yes|no", SEC_IO,
         "whether to output secondary alignments [no]", "", kSelection},
        // Also --dual yes|no. The overlap presets only; no prints a pair once,
        // from its shorter read, ties broken by name (options/options.h dual).
        {OptionId::Dual, '\0', "--dual", kStr, kStable, A,
         "=yes|no", SEC_IO,
         "print an overlap from both of its reads, or once from the shorter [no]", "",
         LaneStage::OverlapPairs},
        {OptionId::NoHeader, '\0', "--no-header", kNone, kStable, A,
         "", SEC_IO,
         "don't output the SAM header", "", kSamOutput},
        // PAF and SAM copy the comment verbatim, as minimap2 does.
        {OptionId::CopyComment, 'y', "", kNone, kStable, A,
         "", SEC_IO,
         "copy FASTA/Q comments to output SAM and PAF"},
        {OptionId::Threads, 't', "", kInt, kStable, A,
         // Unset, two cores are left for the reader and writer. Parallel
         // decoding shares the -t budget.
         "INT", SEC_IO,
         "number of threads [all-2]"},
        {OptionId::BatchBp, 'K', "--batch-bp", kSize, kStable, A,
         "NUM", SEC_IO,
         "bases in memory from read to written [500M]"},
        {OptionId::ShowConfig, '\0', "--show-config", kNone, kStable, A,
         "", SEC_IO,
         "print the resolved configuration and exit"},
        {OptionId::Stats, '\0', "--stats", kNone, kStable, A,
         "", SEC_IO, "print a run summary to stderr"},
        {OptionId::Progress, '\0', "--progress", kNone, kStable, A,
         "", SEC_IO, "print progress to stderr"},
        {OptionId::Quiet, '\0', "--quiet", kNone, kStable, A,
         "", SEC_IO, "suppress non-error logging"},
        {OptionId::Help, '\0', "--help", kNone, kStable, A,
         "", SEC_IO, "print this help message"},

        {OptionId::Preset, 'x', "--preset", kStr, kStable, A,
         "STR", SEC_PRESET,
         "preset: lr, lr:hq, splice, splice:hq; experimental: asm5, asm10, asm20, ava-ont, ava-hifi (see 'flashalign index') [lr]"},

        // align, not on the help screen; the manual page lists these.
        // --io-staging MIB [0]: ceiling on the parallel gzip decoder's
        // read-ahead; 0 scales it with -t.
        {OptionId::IoStaging, '\0', "--io-staging", kInt, kDev, A,
         "", HIDDEN, "", STUDY_CLI_MANUAL},
        // minimap2's long forms of -G, -S (its -s) and -m.
        hidden_setting_row("max_intron_len", "--max-intron-len", kSize),
        hidden_setting_row("min_dp_score", "--min-dp-score", kInt),
        hidden_setting_row("min_chain_score", "--min-chain-score", kInt),
        // RNA presets only: --rival-min-diff INT [30], the absolute retention
        // band beside -p.
        hidden_setting_row("rival_min_diff", "--rival-min-diff", kInt),

        // index, shown by --help
        {OptionId::Preset, 'x', "--preset", kStr, kStable, I,
         "STR", SEC_IOPT,
         // (k, s) per preset: resolve_preset_seeding() in options/options.cpp.
         "preset [lr]\n"
         "  lr         noisy long reads (Nanopore) vs reference mapping                 [-k21 -s9]\n"
         "  lr:hq      accurate long reads (HiFi, error rate <1%) vs reference mapping  [-k21 -s5]\n"
         "  splice     spliced alignment for long RNA reads                             [-k15 -s10]\n"
         "  splice:hq  spliced alignment for accurate long RNA reads                    [-k15 -s10]\n"
         "  asm5       experimental: assembly vs reference, ~0.1% divergence            [-k21 -s9]\n"
         "  asm10      experimental: assembly vs reference, ~1% divergence              [-k21 -s9]\n"
         "  asm20      experimental: assembly vs reference, several % divergence        [-k21 -s9]\n"
         "  ava-ont    experimental: all-vs-all overlap of noisy long reads (Nanopore)  [-k17 -s9]\n"
         "  ava-hifi   experimental: all-vs-all overlap of accurate long reads (HiFi)   [-k21 -s5]"},
        // Unlike minimap2, where -s is the minimum DP score.
        setting_row("k", kInt, "INT", SEC_IOPT,
         "k-mer size (no larger than 23) [21]", LaneStage::None, I),
        setting_row("s", kInt, "INT", SEC_IOPT,
         "closed-syncmer s-mer size [9]", LaneStage::None, I),
        {OptionId::IndexBatchBp, 'I', "", kSize, kStable, I,
         "NUM", SEC_IOPT,
         "split index for every ~NUM input bases [no split]"},
        {OptionId::Threads, 't', "", kInt, kStable, I,
         "INT", SEC_IOPT, "number of threads [all]"},
        {OptionId::Quiet, '\0', "--quiet", kNone, kStable, I,
         "", SEC_IOPT, "suppress non-error logging"},
        {OptionId::Help, '\0', "--help", kNone, kStable, I,
         "", SEC_IOPT, "print this help message"},

        // index, not on the help screen (as in minimap2)
        {OptionId::IdxNoSeq, '\0', "--idx-no-seq", kNone, kDev, I, "", HIDDEN,
         "", STUDY_CLI_MANUAL},
    };
  // clang-format on
  return kSpecs;
}

// The registry, ordered align-Stable (grouped by section), align-Dev,
// index-Stable, index-Dev, so help can print each section header once.
const std::vector<OptionSpec>& option_specs() { return specs_table(); }

// The spec a token selects in `mode`, or nullptr if none matches.
const OptionSpec* find_option_spec(std::string_view token, unsigned mode) {
  for (const OptionSpec& s : specs_table()) {
    if (!(s.modes & mode))
      continue;
    if (s.short_name != '\0' && token.size() == 2 && token[0] == '-' &&
        token[1] == s.short_name) {
      return &s;
    }
    if (!s.long_name.empty() && token == s.long_name)
      return &s;
  }
  return nullptr;
}

} // namespace

} // namespace fa::cpu::cli

/**** help ****/

namespace fa::cpu::cli {

namespace {

// Description column of each screen. A left block that reaches it is followed
// by a single space instead.
constexpr std::size_t kAlignDescCol = 28;
constexpr std::size_t kIndexDescCol = 20;

// Row indent under section headers, and for the index screen's flat list.
constexpr std::size_t kSectionIndent = 4;
constexpr std::size_t kFlatIndent = 2;

// The left-hand block "-s, --long METAVAR" of one option. long_name is empty
// for a flag shown short-only.
std::string left_column(const OptionSpec& s, std::size_t indent) {
    std::string left(indent, ' ');
    bool have_tok = false;
    if (s.short_name != '\0') {
        left += '-';
        left += s.short_name;
        have_tok = true;
    }
    if (!s.long_name.empty()) {
        if (have_tok) left += ", ";
        left += std::string(s.long_name);
        have_tok = true;
    }
    // A metavar starting with '=' or '[' is an attached value (--cs[=STR]).
    if (!s.metavar.empty()) {
        if (s.metavar.front() != '=' && s.metavar.front() != '[') left += ' ';
        left += std::string(s.metavar);
    }
    return left;
}

// One option row. A '\n' in the help text starts a continuation line indented
// to the description column.
void render_row(std::ostream& out, const OptionSpec& s, std::size_t desc_col,
                std::size_t indent) {
    const std::string left = left_column(s, indent);
    const std::size_t gap =
        (left.size() + 1 > desc_col) ? 1 : desc_col - left.size();
    out << left << std::string(gap, ' ');
    const std::string_view help = s.help;
    std::size_t pos = 0;
    bool first = true;
    while (pos <= help.size()) {
        const std::size_t nl = help.find('\n', pos);
        const std::string_view line = help.substr(
            pos, nl == std::string_view::npos ? std::string_view::npos : nl - pos);
        if (!first) out << std::string(desc_col, ' ');
        out << line << '\n';
        first = false;
        if (nl == std::string_view::npos) break;
        pos = nl + 1;
    }
}

// The registry rows for `mode` and `tier`, in order, under their section
// headers. Rows with an empty section are parseable but never shown.
void render_sections(std::ostream& out, unsigned mode, HelpTier tier,
                     bool headers, std::size_t desc_col, std::size_t indent) {
    std::string_view cur_section;
    for (const OptionSpec& s : option_specs()) {
        if (!(s.modes & mode)) continue;
        if (s.tier != tier || s.section.empty()) continue;
        if (headers && s.section != cur_section) {
            out << std::string(indent - 2, ' ') << std::string(s.section)
                << '\n';
            cur_section = s.section;
        }
        render_row(out, s, desc_col, indent);
    }
}

}  // namespace

void print_top_help(std::ostream& out) {
    out
        << "Usage: flashalign <command> <arguments>\n"
        << "Commands:\n"
        << "  index      index reference FASTA\n"
        << "  align      read alignment\n"
        << "  version    print the version number\n";
}

void print_align_help(std::ostream& out) {
    out
        << "Usage: flashalign align [options] <ref.fa|ref.faix> <reads.fq> [...]\n"
        << "Options:\n";
    render_sections(out, ModeAlign, HelpTier::Stable, /*headers=*/true,
                    kAlignDescCol, kSectionIndent);
}

void print_index_help(std::ostream& out) {
    out
        << "Usage: flashalign index [options] <ref.fa> [out.faix]\n"
        << "Options:\n";
    // One flat list under "Options:", as minibwa index prints it.
    render_sections(out, ModeIndex, HelpTier::Stable, /*headers=*/false,
                    kIndexDescCol, kFlatIndent);
}

}  // namespace fa::cpu::cli

/**** read_group ****/

namespace fa::cpu::cli {

// Throws UsageError with a diagnostic naming the defect. An empty
// spec is rejected like any other non-@RG line.
static ReadGroup parse_read_group(const std::string& spec) {
  if (spec.rfind("@RG", 0) != 0) {
    throw UsageError(
        "-R/--rg: the read group line is not started with @RG");
  }
  if (spec.find('\t') != std::string::npos) {
    throw UsageError(
        "-R/--rg: the read group line contained literal <tab> characters -- "
        "replace literal tabs with escaped tabs: \\t");
  }
  ReadGroup group;
  for (std::size_t i = 0; i < spec.size(); ++i) {
    if (spec[i] != '\\') {
      group.line.push_back(spec[i]);
      continue;
    }
    if (i + 1 == spec.size()) {
      throw UsageError(
          "-R/--rg: the read group line ends with a dangling backslash");
    }
    const char escaped = spec[i + 1];
    if (escaped == 't')
      group.line.push_back('\t');
    else if (escaped == '\\')
      group.line.push_back('\\');
    else
      throw UsageError(
          std::string("-R/--rg: unsupported escape '\\") + escaped +
          "' in the read group line; only \\t and \\\\ are recognized");
    ++i;
  }
  const std::size_t id_field = group.line.find("\tID:");
  if (id_field == std::string::npos) {
    throw UsageError("-R/--rg: no ID within the read group line");
  }
  const std::size_t begin = id_field + 4;
  std::size_t end = begin;
  while (end < group.line.size() && group.line[end] != '\t' &&
         group.line[end] != '\n') {
    ++end;
  }
  group.id = group.line.substr(begin, end - begin);
  if (group.id.size() > 255) {
    throw UsageError(
        "-R/--rg: @RG:ID is longer than 255 characters");
  }
  if (group.id.empty()) {
    throw UsageError("-R/--rg: @RG:ID is empty");
  }
  return group;
}

std::string read_group_line_id(const std::string& line) {
  const std::size_t id_field = line.find("\tID:");
  if (id_field == std::string::npos)
    return std::string();
  const std::size_t begin = id_field + 4;
  std::size_t end = begin;
  while (end < line.size() && line[end] != '\t' && line[end] != '\n')
    ++end;
  return line.substr(begin, end - begin);
}

} // namespace fa::cpu::cli

/**** option_values ****/
// Option values: integers, k/m/g sizes, ratios and INT[,INT] pairs; a bad value
// throws UsageError naming the option.

namespace fa::cpu::cli {

namespace {

int parse_int(const std::string& value, const std::string& name) {
    char* end = nullptr;
    errno = 0;
    const long parsed = std::strtol(value.c_str(), &end, 10);
    if (end == value.c_str() || *end != '\0') {
        throw UsageError("invalid integer for " + name + ": " + value);
    }
    // Reject overflow of long and of int, so the narrowing cast cannot wrap.
    if (errno == ERANGE || parsed < std::numeric_limits<int>::min() ||
        parsed > std::numeric_limits<int>::max()) {
        throw UsageError(
            "integer out of range for " + name + ": " + value);
    }
    return static_cast<int>(parsed);
}

// Parse INT or INT,INT. Without a comma, return the value in both elements.
std::pair<int, int> parse_int_pair(const std::string& value, const std::string& name) {
    const auto comma = value.find(',');
    if (comma == std::string::npos) {
        const int v = parse_int(value, name);
        return {v, v};
    }
    const int a = parse_int(value.substr(0, comma), name);
    const int b = parse_int(value.substr(comma + 1), name);
    return {a, b};
}

// A base-pair size with an optional decimal k/m/g suffix, as minimap2 -K
// ("100m", "1.5g").
int64_t parse_size(const std::string& value, const std::string& name) {
    char* end = nullptr;
    const double parsed = std::strtod(value.c_str(), &end);
    int64_t mult = 1;
    if (end != value.c_str() && *end != '\0') {
        switch (*end) {
            case 'k': case 'K': mult = 1000LL; ++end; break;
            case 'm': case 'M': mult = 1000000LL; ++end; break;
            case 'g': case 'G': mult = 1000000000LL; ++end; break;
            default: break;
        }
    }
    if (end == value.c_str() || *end != '\0' || parsed < 0.0) {
        throw UsageError("invalid size for " + name + ": " + value);
    }
    // Range-check before the cast, which is undefined out of range. This also
    // catches strtod's HUGE_VAL.
    const double scaled = parsed * static_cast<double>(mult);
    if (!(scaled <= static_cast<double>(std::numeric_limits<int64_t>::max()))) {
        throw UsageError(
            "integer out of range for " + name + ": " + value);
    }
    return static_cast<int64_t>(scaled);
}

// A size that must fit an int (-r, -g, -G).
int parse_int_size(const std::string& value, const std::string& name) {
    const int64_t size = parse_size(value, name);
    if (size > std::numeric_limits<int>::max()) {
        throw UsageError(
            "integer out of range for " + name + ": " + value);
    }
    return static_cast<int>(size);
}

double parse_number(const std::string& value, const std::string& name) {
    char* end = nullptr;
    const double parsed = std::strtod(value.c_str(), &end);
    if (end == value.c_str() || *end != '\0')
        throw UsageError("invalid number for " + name + ": " + value);
    return parsed;
}

// The option's value into the setting it holds, or, for NUM1[,NUM2], into the
// two: a lone NUM1 leaves the second alone. Each value is checked against its
// limits, and a refusal names the spelling the user typed.
void store_setting(fa::cpu::api::UserOverrides& settings, const OptionSpec& spec,
                   const std::string& arg, const std::string& value) {
    using namespace fa::cpu::options;
    std::vector<const Setting*> held;
    const std::string_view option = setting(spec.setting).option;
    for (const Setting& row : setting_table())
        if (row.option == option) held.push_back(&row);
    const bool sizes =
        spec.kind == ValueKind::Size || spec.kind == ValueKind::SizePair;
    const std::size_t comma =
        held.size() > 1 ? value.find(',') : std::string::npos;
    for (std::size_t i = 0; i < held.size(); ++i) {
        if (i > 0 && comma == std::string::npos) break;
        const std::string text =
            i == 0 ? value.substr(0, comma) : value.substr(comma + 1);
        std::visit([&](auto member) {
            using Field = std::decay_t<decltype(settings.*member)>;
            if constexpr (std::is_same_v<Field, std::optional<int>>)
                settings.*member =
                    sizes ? parse_int_size(text, arg) : parse_int(text, arg);
            else if constexpr (std::is_same_v<Field, std::optional<double>>)
                settings.*member = parse_number(text, arg);
            else if constexpr (std::is_same_v<Field, std::optional<std::string>>)
                settings.*member = text;
            else if constexpr (std::is_same_v<Field,
                                              std::optional<std::pair<int, int>>>)
                settings.*member = parse_int_pair(text, arg);
            else
                throw UsageError(arg + " takes no value");
        }, held[i]->member);
        try {
            check_limits(*held[i], settings);
        } catch (const SettingError& e) {
            std::string message = spell(e.text(), Voice::Option);
            if (const std::size_t at = message.find(option);
                at != std::string::npos)
                message.replace(at, option.size(), arg);
            throw UsageError(message);
        }
    }
}

}  // namespace

}  // namespace fa::cpu::cli

/**** minimap2_hints ****/
// minimap2 spellings this tool does not take, and the hint each refusal carries.
// Its preset names are in options/options.cpp.

namespace fa::cpu::cli {

namespace {

// minimap2 spellings this tool does not take, and what to use instead. The
// refusal stands; the hint only names the way here.
struct Minimap2Hint {
    std::string_view spelling;
    std::string_view hint;
};

constexpr std::string_view kSyncmerHint =
    "seeds are closed syncmers, set when the index is built: flashalign "
    "index -k -s";
constexpr std::string_view kSpliceModelHint =
    "FlashAlign always runs minimap2's default splice model (-J1), where it "
    "has no effect";
constexpr std::string_view kSpliceScoreHint =
    "--junc-bed gives annotated junctions a bonus";
constexpr std::string_view kEndFilterHint =
    "the end filters are always on, at minimap2's defaults: the bad-end trim "
    "on DNA, the terminal-exon filter on RNA";
constexpr std::string_view kAltHint = "map to a reference without ALT contigs";
constexpr std::string_view kOverlapHint =
    "-x ava-ont and -x ava-hifi already leave out each read's own diagonal "
    "(-D), set no primary chain (-P) and chain each candidate once, with no "
    "long-join re-chain (--no-long-join)";

constexpr Minimap2Hint kAlignHints[] = {
    {"-s", "minimap2's -s, the minimal peak DP score, is -S here"},
    {"-f", "minimap2's -f FLOAT is --max-vote-occ INT here, a seed "
           "occurrence cap"},
    {"-k", "k is set when the index is built: flashalign index -k"},
    {"-w", kSyncmerHint},
    {"-U", "the occurrence cap's floor (200) and lr:hq's ceiling (500) are "
           "built in; --max-vote-occ fixes the cap"},
    {"-I", "-I is an index option: flashalign index -I"},
    {"-d", "build the index with flashalign index ref.fa out.faix"},
    {"--split-prefix",
     "map against a one-part index (flashalign index without -I)"},
    {"-L", "samtools moves a CIGAR of over 65535 operations to CG:B,I "
           "when it writes BAM"},
    {"-2", "drop it: input and output already run on their own threads"},
    {"--cap-kalloc", "drop it: there is no such memory cap"},
    {"--cap-sw-mem", "the DP matrix cap is fixed at minimap2's default, 100M "
                     "cells"},
    {"--alt", kAltHint},
    {"--alt-drop", kAltHint},
    {"-J", "FlashAlign always runs minimap2's default splice model, -J1"},
    {"-C", kSpliceModelHint},
    {"--splice-flank", kSpliceModelHint},
    {"--end-seed-pen", kEndFilterHint},
    {"--no-end-flt", kEndFilterHint},
    {"--spsc", kSpliceScoreHint},
    {"--spsc0", kSpliceScoreHint},
    {"--junc-pen", kSpliceScoreHint},
    {"--spsc-scale", kSpliceScoreHint},
    {"--write-junc",
     "paftools.js splice2bed writes the junctions of SAM or PAF -c output"},
    {"-X", "-x ava-ont and -x ava-hifi with --dual=no do what -X does"},
    {"-D", kOverlapHint},
    {"-P", kOverlapHint},
    {"--no-long-join", kOverlapHint},
    {"-H", "FlashAlign's seeds are not homopolymer-compressed"},
    {"-n", "FlashAlign has no such option"},
};

constexpr Minimap2Hint kIndexHints[] = {
    {"-w", "seeds are closed syncmers: -k and -s set their density"},
    {"-d", "the output is the second operand: flashalign index ref.fa out.faix"},
};

// What to type in place of an unknown option, as "; <hint>", else "": the option
// here where minimap2 has the spelling or it is a setting's Python name, else a
// long option much like it. A long spelling may carry its value
// (--splice-flank=no).
std::string unknown_option_hint(std::string_view token, unsigned mode) {
    const std::string_view spelling = token.substr(0, token.find('='));
    if (mode == ModeAlign) {
        for (const Minimap2Hint& h : kAlignHints)
            if (h.spelling == spelling) return "; " + std::string(h.hint);
    } else {
        for (const Minimap2Hint& h : kIndexHints)
            if (h.spelling == spelling) return "; " + std::string(h.hint);
    }
    if (spelling.size() < 4 || spelling.substr(0, 2) != "--") return {};
    std::string name(spelling.substr(2));
    std::replace(name.begin(), name.end(), '-', '_');
    for (const fa::cpu::options::Setting& row : fa::cpu::options::setting_table())
        if (row.name == name && find_option_spec(row.option, mode) != nullptr)
            return "; that is " + std::string(row.option) + " here";
    std::vector<std::string_view> spellings;
    for (const OptionSpec& spec : option_specs())
        if ((spec.modes & mode) && !spec.long_name.empty())
            spellings.push_back(spec.long_name.substr(2));
    const std::string_view near =
        fa::cpu::options::closest(spelling.substr(2), spellings);
    return near.empty() ? "" : "; did you mean --" + std::string(near) + "?";
}

// Throws the refusal of an unknown -x.
void check_preset(const std::string& preset) {
    if (fa::cpu::api::preset_is_valid(preset)) return;
    throw UsageError(fa::cpu::options::spell(
        fa::cpu::options::unknown_preset_text(preset,
                                              fa::cpu::options::preset_names()),
        fa::cpu::options::Voice::Option));
}

}  // namespace

}  // namespace fa::cpu::cli

/**** tokens ****/
// argv as tokens: getopt-style short-option bundles expanded, an option's value
// consumed, SPELLING=VALUE.

namespace fa::cpu::cli {

namespace {

// argv with short-option bundles expanded. `attached` marks a value that was
// glued to its letter ("8" from "-t8").
struct TokenStream {
    std::vector<std::string> tokens;
    std::vector<char> attached;

    void push(std::string token, bool was_attached) {
        tokens.push_back(std::move(token));
        attached.push_back(was_attached ? 1 : 0);
    }
    std::size_t size() const { return tokens.size(); }
};

// A negative number such as "-12" is never expanded as a bundle, so a stray
// one is reported whole.
bool looks_like_negative_number(const std::string& token) {
    if (token.size() < 2 || token[0] != '-') return false;
    for (std::size_t i = 1; i < token.size(); ++i) {
        const unsigned char ch = static_cast<unsigned char>(token[i]);
        if (!std::isdigit(ch) && ch != '.') return false;
    }
    return true;
}

// getopt-style short-option bundling (`-ax lr:hq`, `-ct8`). A bundle is a
// single-dash token longer than two characters that is not a registered
// spelling or a negative number. The first value-taking letter ends it; the
// rest of the token, if any, is its value.
TokenStream expand_short_bundles(
    int argc, char** argv, int start, unsigned mode, const std::string& verb) {
    TokenStream out;
    bool end_of_options = false;
    for (int i = start; i < argc; ++i) {
        const std::string arg = argv[i];
        const bool bundle = !end_of_options && arg.size() > 2 &&
                            arg[0] == '-' && arg[1] != '-' &&
                            !looks_like_negative_number(arg) &&
                            find_option_spec(arg, mode) == nullptr;
        if (arg == "--") end_of_options = true;
        if (!bundle) {
            out.push(arg, false);
            continue;
        }
        for (std::size_t j = 1; j < arg.size(); ++j) {
            const std::string letter = std::string("-") + arg[j];
            const OptionSpec* spec = find_option_spec(letter, mode);
            if (spec == nullptr) {
                throw UsageError(
                    "unknown " + verb + " option: " + letter + " (in " + arg +
                    ")" + unknown_option_hint(letter, mode));
            }
            out.push(letter, false);
            if (spec->kind == ValueKind::None) continue;
            const std::string rest = arg.substr(j + 1);
            if (!rest.empty()) out.push(rest, true);
            break;
        }
    }
    return out;
}

// A long option and the value attached to it with '=', as in minimap2
// (--end-bonus=100); the token itself and no value otherwise.
struct LongToken {
    std::string spelling;
    std::optional<std::string> attached;
};

LongToken split_long_token(const std::string& arg) {
    const std::size_t eq = arg.find('=');
    if (arg.size() < 3 || arg.compare(0, 2, "--") != 0 ||
        eq == std::string::npos)
        return {arg, std::nullopt};
    return {arg.substr(0, eq), arg.substr(eq + 1)};
}

// Consumes the value after `opt`. A registered spelling, with or without an
// attached value, or "--" in that position means the value is missing
// (`-t --quiet`); anything else, such as a negative number or "-", is a value.
// A value glued to its letter is always accepted.
std::string require_value(
    std::size_t& i, const TokenStream& ts, const std::string& opt,
    unsigned mode) {
    if (i + 1 >= ts.size()) throw UsageError("missing value for " + opt);
    const std::string& next = ts.tokens[i + 1];
    if (!ts.attached[i + 1] &&
        (next == "--" ||
         find_option_spec(split_long_token(next).spelling, mode) != nullptr)) {
        throw UsageError(opt + " expects a value");
    }
    return ts.tokens[++i];
}

// The value of `spec`: attached with '=', else the next token. --cs takes
// its value only attached, which its dispatch reads; any other option that
// takes no value refuses one.
std::string option_value(std::size_t& i, const TokenStream& ts,
                         const OptionSpec& spec, const LongToken& tok,
                         unsigned mode) {
    if (spec.kind == ValueKind::None) {
        if (tok.attached && spec.id != OptionId::Cs)
            throw UsageError(tok.spelling + " takes no value (got " +
                             ts.tokens[i] + ")");
        return {};
    }
    if (!tok.attached) return require_value(i, ts, tok.spelling, mode);
    if (tok.attached->empty())
        throw UsageError("missing value for " + tok.spelling);
    return *tok.attached;
}

}  // namespace

}  // namespace fa::cpu::cli

/**** preset_checks ****/
// The checks that read the preset, in settle_preset_options: after the parse
// for a typed -x, in cli/align.cpp once the index or the default settled it.

namespace fa::cpu::cli {

namespace {

// A stage's refusal, checked in this order. {preset} is the preset, {options}
// every spelling of the stage and {is} "is" or "are" to agree with them.
struct StageRefusal {
    LaneStage stage;
    std::string_view text;
};

constexpr StageRefusal kStageRefusals[] = {
    {LaneStage::BaseLevelOutput,
     "-x {preset} prints map-only PAF; it is refused with {options}"},
    {LaneStage::BaseAlignment,
     "-x {preset} prints map-only PAF; {options} set base-level alignment and "
     "are refused"},
    {LaneStage::SamOutput,
     "-x {preset} prints map-only PAF; {options} shape SAM output and are "
     "refused"},
    {LaneStage::Selection,
     "-x {preset} prints every chain; {options} are refused"},
    {LaneStage::OverlapPairs,
     "{options} {is} valid only with ava-ont or ava-hifi"},
};

void replace_all(std::string& text, std::string_view key,
                 const std::string& value) {
    for (std::size_t at = text.find(key); at != std::string::npos;
         at = text.find(key, at + value.size()))
        text.replace(at, key.size(), value);
}

// The refusal of an option in `given` whose stage (OptionSpec::stage) the lane
// of `preset` does not run, or none. Every option of that stage is named, in
// registry order.
std::optional<std::string> option_stage_refusal(
    const std::set<OptionKey>& given, const std::string& preset) {
    for (const StageRefusal& refusal : kStageRefusals) {
        if (fa::cpu::api::lane_runs_stage(refusal.stage, preset)) continue;
        // One spelling per option, the short one where there is one.
        std::set<OptionKey> listed;
        std::vector<std::string> spellings;
        bool was_given = false;
        for (const OptionSpec& spec : option_specs()) {
            if (spec.stage != refusal.stage || !(spec.modes & ModeAlign) ||
                !listed.insert(spec.key()).second)
                continue;
            was_given = was_given || given.count(spec.key()) != 0;
            spellings.push_back(spec.short_name != '\0'
                                    ? std::string{'-', spec.short_name}
                                    : std::string(spec.long_name));
        }
        if (!was_given) continue;
        std::string options;
        for (std::size_t i = 0; i < spellings.size(); ++i) {
            if (i > 0) options += i + 1 == spellings.size() ? " and " : ", ";
            options += spellings[i];
        }
        std::string text(refusal.text);
        replace_all(text, "{preset}", preset);
        replace_all(text, "{options}", options);
        replace_all(text, "{is}", spellings.size() == 1 ? "is" : "are");
        return text;
    }
    return std::nullopt;
}

}  // namespace

fa::cpu::api::ResolvedOptions resolve_typed(
    const std::string& preset, const fa::cpu::api::UserOverrides& typed) {
    fa::cpu::api::ResolveRequest request;
    request.preset = preset;
    request.user = typed;
    try {
        return fa::cpu::api::resolve_options(request).resolved();
    } catch (const fa::cpu::options::SettingError& e) {
        throw UsageError(fa::cpu::options::spell(
            e.text(), fa::cpu::options::Voice::Option));
    }
}

// What the preset decides, once it is settled: the stages it runs, then the
// typed settings, which the resolver judges for the API as well.
void settle_preset_options(const AlignOptions& opt) {
    if (const auto refusal =
            option_stage_refusal(opt.given_options, opt.preset))
        throw UsageError(*refusal);
    fa::cpu::api::UserOverrides typed = opt.settings;
    typed.cigar = opt.format == "sam" || opt.paf_cigar;
    const auto resolved = resolve_typed(opt.preset, typed);
    // Fewer voters than a peak needs map almost nothing; minimap2's -v, its
    // verbosity, is a common way to get here. A splice preset's voters grow
    // with the read.
    const int voters = resolved.common.max_query_seeds_per_strand;
    const int support = resolved.common.min_support;
    if (resolved.is_rna() || voters == 0 || voters >= support) return;
    const auto preset = fa::cpu::api::preset_vote_defaults(opt.preset);
    const std::string need = std::to_string(support);
    throw UsageError(
        "a vote peak needs --min-support " + need + " seeds, but only " +
        std::to_string(voters) + " per strand vote (-v), so almost no read would "
        "map; give -v " + need + " or more (default " +
        std::to_string(preset.vote_seeds) + "; 0 votes with every seed) or a "
        "lower --min-support (default " + std::to_string(preset.min_support) + ")" +
        (typed.vote_seeds
             ? ". minimap2's -v is its verbosity level: here that is --quiet"
             : ""));
}

}  // namespace fa::cpu::cli

/**** parse ****/

namespace fa::cpu::cli {

namespace {

// One parsed option's value into `opt`: the typed parse, its range, and the
// field it sets. --secondary and --dual are taken before the dispatch;
// --help prints and exits.
void dispatch_align_option(AlignOptions& opt, bool& secondary_off_by_n,
                           const std::string& arg,
                           const std::optional<std::string>& attached,
                           const OptionSpec* spec, const std::string& val) {
    switch (spec->id) {
        case OptionId::Help:
            print_align_help(std::cout);
            std::exit(0);
        case OptionId::Output:     opt.output_path = val; break;
        case OptionId::PafCigar:   opt.paf_cigar = true; break;
        case OptionId::OutputSam:  opt.format = "sam"; break;
        case OptionId::Cs: {
          const std::string form = attached.value_or("short");
          if (form != "short" && form != "long") {
            throw UsageError(
                "--cs expects 'short' or 'long' (got '" + form + "')");
          }
          opt.settings.cs = form == "long" ? fa::cpu::options::CsMode::Long
                                           : fa::cpu::options::CsMode::Short;
          break;
        }
        case OptionId::Md:
          opt.settings.MD = true;
          break;
        case OptionId::Eqx:
          opt.settings.eqx = true;
          break;
        case OptionId::NoHeader:   opt.no_header = true; break;
        case OptionId::SamHitOnly: opt.sam_hit_only = true; break;
        case OptionId::PafNoHit:   opt.paf_no_hit = true; break;
        case OptionId::SoftClipSupp: opt.soft_clip_supp = true; break;
        case OptionId::CopyComment: opt.copy_comment = true; break;
        case OptionId::ReadGroup: {
            const ReadGroup group = parse_read_group(val);
            opt.read_group_line = group.line;
            opt.read_group_id = group.id;
            break;
        }
        // An explicit -x outranks the preset an index records; run_align
        // only replaces a "builtin" preset.
        case OptionId::Preset:
            opt.preset = val;
            opt.preset_source = "explicit";
            break;
        case OptionId::Stats:      opt.stats = true; break;
        case OptionId::ShowConfig: opt.show_config = true; break;
        case OptionId::Threads:    opt.settings.threads = parse_int(val, arg); break;
        case OptionId::BatchBp:    opt.batch_bp = parse_size(val, arg); break;
        case OptionId::IoStaging:  opt.io_staging_mib = parse_int(val, arg); break;
        case OptionId::Progress:   opt.progress = true; break;
        case OptionId::Quiet:      opt.quiet = true; break;
        case OptionId::Secondary:
        case OptionId::Dual:
            // Taken by parse_align_args before the dispatch.
            break;
        case OptionId::Setting: {
            fa::cpu::api::UserOverrides& settings = opt.settings;
            const std::optional<int> best_n = settings.best_n;
            store_setting(settings, *spec, arg, val);
            // -N 0 keeps the loci and turns secondary output off, as minimap2
            // rewrites it to --secondary=no.
            if (spec->setting == "best_n") {
                secondary_off_by_n = *settings.best_n == 0;
                if (secondary_off_by_n) settings.best_n = best_n;
            }
            // A lone -z sets the inversion Z-drop too, as in minimap2.
            if (spec->setting == "zdrop" && val.find(',') == std::string::npos)
                settings.zdrop_inv = settings.zdrop;
            // -G sets both -r values, so a -r typed before it is dropped and
            // only a later one applies.
            if (spec->setting == "max_intron_len") {
                settings.bw.reset();
                settings.bw_long.reset();
            }
            break;
        }
        default:
            // Unreachable: the align mode admits only the ids above.
            throw UsageError("unknown align option: " + arg);
    }
}

// 0, which is one thread per CPU to the API, is refused here as in minimap2.
void check_threads(const fa::cpu::api::UserOverrides& settings) {
    if (settings.threads && *settings.threads < 1)
        throw UsageError("-t must be 1 or more, got " +
                         std::to_string(*settings.threads));
}

// After the full parse, so argument order does not matter: the operands, the
// ranges, the rules that combine options (-N 0, --cs and --MD imply -c) and,
// for a typed -x, the options valid with one kind of preset only.
void settle_align_options(AlignOptions& opt, bool secondary_off_by_n,
                          const std::vector<std::string>& positional) {
    // --show-config reads no sequence, so its operands are optional.
    if (positional.size() < 2 && !opt.show_config) {
        throw UsageError(
            "align expects <ref.fa|ref.faix> and one or more <reads.fq[.gz]> "
            "('-' for stdin)");
    }
    if (opt.batch_bp <= 0) {
        throw UsageError("--batch-bp must be positive");
    }
    check_threads(opt.settings);
    // 0 is the auto scale; a smaller ceiling would make the decoder thrash.
    if (opt.io_staging_mib != 0 && opt.io_staging_mib < 64) {
        throw UsageError(
            "--io-staging must be 0 (auto) or at least 64 (MiB)");
    }
    // <ref.fa|ref.faix> <reads>...; run_align tells FASTA from index by
    // content.
    if (!positional.empty()) {
        opt.target_path = positional[0];
        opt.reads_paths.assign(positional.begin() + 1, positional.end());
    }
    check_preset(opt.preset);
    if (secondary_off_by_n)
        opt.output_secondary = false;
    // --cs and --MD imply a CIGAR, as minimap2's --cs does.
    if (opt.settings.cs || opt.settings.MD)
      opt.paf_cigar = true;
    // Without -x the index or the default sets the preset: cli/align.cpp
    // runs these once it is settled.
    if (opt.preset_source != "builtin")
        settle_preset_options(opt);
}

}  // namespace

AlignOptions parse_align_args(int argc, char** argv, int start) {
    AlignOptions opt;
    // @PG CL: as minimap2 writes it, but with the program name instead of
    // argv[0] so the header does not carry the install path.
    opt.command_line = "flashalign";
    for (int i = 1; i < argc; ++i) {
        opt.command_line.push_back(' ');
        opt.command_line += argv[i];
    }
    bool secondary_off_by_n = false;
    std::vector<std::string> positional;
    // Everything after "--" is an operand.
    bool end_of_options = false;
    const TokenStream ts =
        expand_short_bundles(argc, argv, start, ModeAlign, "align");
    for (std::size_t i = 0; i < ts.size(); ++i) {
        const std::string arg = ts.tokens[i];
        if (end_of_options) {
            positional.push_back(arg);
            continue;
        }
        if (arg == "--") {
            end_of_options = true;
            continue;
        }
        const LongToken tok = split_long_token(arg);
        const OptionSpec* spec = find_option_spec(tok.spelling, ModeAlign);
        if (spec == nullptr) {
            if (arg.size() > 1 && arg[0] == '-') {
                throw UsageError("unknown align option: " + arg +
                                 unknown_option_hint(arg, ModeAlign));
            }
            // A bare "-" is the stdin marker, not an option -> positional.
            positional.push_back(arg);
            continue;
        }
        opt.given_options.insert(spec->key());
        const std::string val = option_value(i, ts, *spec, tok, ModeAlign);
        if (spec->id == OptionId::Secondary) {
            if (val != "yes" && val != "no")
                throw UsageError("--secondary must be yes or no");
            opt.output_secondary = val == "yes";
            continue;
        }
        if (spec->id == OptionId::Dual) {
            if (val != "yes" && val != "no")
                throw UsageError("--dual must be yes or no");
            opt.settings.dual = val == "yes";
            continue;
        }
        dispatch_align_option(opt, secondary_off_by_n, tok.spelling,
                              tok.attached, spec, val);
    }
    settle_align_options(opt, secondary_off_by_n, positional);
    return opt;
}

IndexOptions parse_index_args(int argc, char** argv, int start) {
    IndexOptions opt;
    std::vector<std::string> positional;
    bool end_of_options = false;
    const TokenStream ts =
        expand_short_bundles(argc, argv, start, ModeIndex, "index");
    for (std::size_t i = 0; i < ts.size(); ++i) {
        const std::string arg = ts.tokens[i];
        if (end_of_options) {
            positional.push_back(arg);
            continue;
        }
        if (arg == "--") {
            end_of_options = true;
            continue;
        }
        const LongToken tok = split_long_token(arg);
        const OptionSpec* spec = find_option_spec(tok.spelling, ModeIndex);
        if (spec == nullptr) {
            // A bare "-" is stdin.
            if (arg.size() > 1 && arg[0] == '-') {
                throw UsageError("unknown index option: " + arg +
                                 unknown_option_hint(arg, ModeIndex));
            }
            positional.push_back(arg);
            continue;
        }
        const std::string val = option_value(i, ts, *spec, tok, ModeIndex);
        const std::string& name = tok.spelling;
        switch (spec->id) {
            case OptionId::Help:
                print_index_help(std::cout);
                std::exit(0);
            case OptionId::Setting:
                store_setting(opt.settings, *spec, name, val);
                break;
            case OptionId::Preset:   opt.preset = val; break;
            case OptionId::Threads:
                opt.settings.threads = parse_int(val, name);
                break;
            case OptionId::IdxNoSeq: opt.no_seq = true; break;
            case OptionId::IndexBatchBp:
                opt.batch_bp = parse_size(val, name);
                break;
            case OptionId::Quiet:    opt.quiet = true; break;
            default:
                // Unreachable: the index mode admits only the ids above.
                throw UsageError("unknown index option: " + arg);
        }
    }
    // The output defaults to the input path plus ".faix".
    if (positional.empty() || positional.size() > 2) {
        throw UsageError("index expects <ref.fa> [out.faix]");
    }
    opt.ref_path = positional[0];
    opt.out_path =
        positional.size() == 2 ? positional[1] : positional[0] + ".faix";
    check_threads(opt.settings);
    if (opt.batch_bp && *opt.batch_bp < 1) {
        throw UsageError("-I must be at least 1 base");
    }
    // A multi-part build reads the FASTA more than once.
    if (opt.batch_bp && opt.ref_path == "-") {
        throw UsageError(
            "-I needs the reference as a file: a multi-part index reads the "
            "FASTA once per part, which stdin cannot repeat");
    }
    check_preset(opt.preset);
    return opt;
}

}  // namespace fa::cpu::cli
