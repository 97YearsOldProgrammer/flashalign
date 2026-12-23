// The CLI's parsed command lines, option registry, errors, output writer and report declarations.
#pragma once

#include "../core/core.h"
#include "../io/io.h"
#include "api/api.h" // LaneStage
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <map>
#include <memory>
#include <optional>
#include <ostream>
#include <set>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

/**** errors ****/
// UsageError means the command line is wrong (main() exits 2 with a hint);
// any other exception means the run failed (main() exits 1).

namespace fa::cpu::cli {

class UsageError : public std::invalid_argument {
public:
  explicit UsageError(const std::string& what) : std::invalid_argument(what) {}
  explicit UsageError(const char* what) : std::invalid_argument(what) {}
};

} // namespace fa::cpu::cli

/**** option_registry ****/
// The CLI option registry: one table drives both the parser (parse.cpp) and
// the help screens (parse.cpp).
//
// Single letters keep minimap2's meanings, with one exception: -s is the
// closed-syncmer size, so minimap2's minimum DP score is -S here.
// Flash-specific tuning is preset-owned and reported by --show-config.

namespace fa::cpu::cli {

// The field a spelling assigns into. Several spellings may share one id (e.g.
// -x and --preset).
enum class OptionId {
  // clang-format off: the ids are grouped by CLI section.
    Help,
    // align: input/output
    Output, PafCigar, NoHeader, SamHitOnly, PafNoHit, SoftClipSupp,
    CopyComment,
    Secondary, ReadGroup,
    // align: the overlap presets' --dual, minimap2's spelling
    Dual,
    // -a, minimap2's "output SAM".
    OutputSam,
    Cs, Md, Eqx,
    Preset,
    // index: build the .faix without reference bases. Names and lengths are
    // still written, so the index supports plain PAF only.
    IdxNoSeq,
    // index: -I, at most NUM reference bases (whole contigs) per index part;
    // align maps one part at a time.
    IndexBatchBp,
    // align: runtime
    Threads, BatchBp, IoStaging, Progress, Quiet,
    // a setting of options/settings.h, named by OptionSpec::setting
    Setting,
    // align: reporting
    Stats, ShowConfig,
  // clang-format on
};

// Whether a spelling consumes an argument. The typed parse is done by
// parse.cpp's dispatch switch.
enum class ValueKind {
  None,    // boolean flag, no value
  Int,     // single integer
  IntPair, // INT or INT,INT
  Size,    // base-pair size with optional k/m/g suffix
  SizePair, // NUM or NUM,NUM, each a size
  Str,     // free string
};

// --help shows Stable rows. Dev rows parse but are never shown.
enum class HelpTier {
  Stable,
  Dev,
};

// Which subcommands accept a spelling.
enum ModeMask : unsigned {
  ModeNone = 0,
  ModeAlign = 1u << 0,
  ModeIndex = 1u << 1,
};

using ::fa::cpu::api::LaneStage;

// An option, whichever of its spellings was typed.
using OptionKey = std::pair<OptionId, std::string_view>;

// One row of the registry. Either spelling may be absent.
struct OptionSpec {
  OptionId id;
  char short_name;            // '\0' if none
  std::string_view long_name; // includes "--"; "" if none
  ValueKind kind;
  HelpTier tier;
  unsigned modes; // bitmask of ModeMask
  std::string_view metavar; // value placeholder, "" if none
  std::string_view section; // help section header, "" for Dev/hidden rows
  std::string_view help;    // description; '\n' forces a wrapped help line
  // Dev rows only: why the row is off the help screen.
  std::string_view study = "";
  // The stage the option configures; refused where the preset's lane does
  // not run it (cli/parse.cpp option_stage_refusal).
  LaneStage stage = LaneStage::None;
  // OptionId::Setting only: the setting, the first of two for NUM1[,NUM2].
  std::string_view setting = "";

  OptionKey key() const { return {id, setting}; }
};

} // namespace fa::cpu::cli

/**** parse ****/

namespace fa::cpu::cli {

// Parsed align command line. An unset optional means the option was not given
// and the preset value stands. Seeding (k, s) is not here: align takes it from
// the target .faix or the preset.
struct AlignOptions {
    // The @PG CL: value: "flashalign" (not argv[0], which carries the install
    // path) and argv[1..] joined by spaces, as minimap2 writes it.
    std::string command_line;
    // <ref.fa|ref.faix>. The parser does no I/O; run_align decides which of
    // the two it is from the file's first bytes.
    std::string target_path;
    std::vector<std::string> reads_paths;
    std::string output_path = "-";
    std::string format = "paf";
    bool no_header = false;
    // --sam-hit-only: omit unmapped reads from SAM. PAF has them only
    // with --paf-no-hit.
    bool sam_hit_only = false;
    bool paf_no_hit = false;
    bool paf_cigar = false;
    // -Y/--soft-clip-supp: soft-clip supplementary records, keeping the full
    // SEQ. The default is hard clipping, as in minimap2.
    bool soft_clip_supp = false;
    // -y: copy the FASTA/Q comment onto the output records (minimap2 -y),
    // verbatim. uBAM input has no comment.
    bool copy_comment = false;
    // --secondary yes|no: emit one record per mapped alternative (FLAG 0x100,
    // tp:A:S) in every format. The primary's XA:Z lists them either way.
    bool output_secondary = false;
    // -R/--rg: the unescaped @RG header line and its ID; empty when not given.
    std::string read_group_line;
    std::string read_group_id;
    bool progress = false;
    bool quiet = false;
    bool stats = false;        // --stats: print the human run-summary block to stderr
    bool show_config = false;  // --show-config: print the resolved config and exit 0
    // The resolved preset: the builtin "lr", overridden by the preset the
    // target .faix records, overridden by an explicit -x. preset_source says
    // which, for --show-config.
    std::string preset = "lr";
    std::string preset_source = "builtin";
    // The typed settings (options/settings.h); -t is among them. preset and
    // cigar are not: they are `preset` and paf_cigar here.
    fa::cpu::api::UserOverrides settings;
    // -K [default 500M]: from -t 2, the bound on the bases alive from read to
    // written; at -t 1, the bases per batch. The reader closes a batch or chunk
    // after the cumulative input length reaches its budget; a single
    // over-budget read forms a singleton.
    int64_t batch_bp = 500'000'000;
    // --io-staging: MiB of decompressed input the parallel gzip decoder may
    // hold ahead of the reader, as a ceiling; 0 scales it with -t.
    int io_staging_mib = 0;
    // Every option the command line gave, filled where the parser dispatches
    // a spelling.
    std::set<OptionKey> given_options;
};

struct IndexOptions {
    std::string ref_path;
    std::string out_path;
    std::string preset = "lr";
    fa::cpu::api::UserOverrides settings;  // -k, -s and -t
    bool no_seq = false;           // --idx-no-seq: write no reference payload
    // -I: at most this many reference bases per index part; unset is one part.
    std::optional<int64_t> batch_bp;
    bool quiet = false;
};

AlignOptions parse_align_args(int argc, char** argv, int start);
// The checks that read opt.preset, once it is settled; throws UsageError for an
// option of a stage the preset's lane does not run and for whatever the
// resolver refuses.
void settle_preset_options(const AlignOptions& opt);
// resolve_options() of what was typed; a refusal is a UsageError in the
// spelling of the options.
fa::cpu::api::ResolvedOptions resolve_typed(
    const std::string& preset, const fa::cpu::api::UserOverrides& typed);
IndexOptions parse_index_args(int argc, char** argv, int start);

}  // namespace fa::cpu::cli

/**** help ****/

namespace fa::cpu::cli {

void print_top_help(std::ostream& out);
void print_align_help(std::ostream& out);
void print_index_help(std::ostream& out);

}  // namespace fa::cpu::cli

/**** read_group ****/
// -R/--rg validation and unescaping, as minimap2's sam_write_rg_line and
// mm_escape, except that an unrecognized escape is an error instead of being
// silently dropped.

namespace fa::cpu::cli {

struct ReadGroup {
  std::string line; // unescaped @RG header line (real tab characters)
  std::string id;   // the ID: field value, for RG:Z and duplicate detection
};

// The ID declared by an @RG header line (e.g. a uBAM passthrough line), or an
// empty string when the line declares none.
std::string read_group_line_id(const std::string& line);

} // namespace fa::cpu::cli

/**** output_writer ****/

namespace fa::cpu::cli {

// The tag keys FlashAlign writes on SAM records. An input tag with one of
// them is dropped from the passthrough in favour of ours, with one warning
// per key.
class OwnTagKeys {
 public:
    explicit OwnTagKeys(std::vector<std::string> keys);
    // True when the two characters at `key` are one of ours.
    bool drop(const char* key) const;

 private:
    std::vector<std::string> keys_;
    std::unique_ptr<std::atomic<bool>[]> warned_;
};

struct AlignmentOutputContext {
    std::ostream& text;
    const std::unordered_map<std::string, int64_t>* reference_lengths = nullptr;
    std::string format;
    bool include_unmapped = false;
    bool paf_cigar = false;
    // -y: copy the read's FASTA/Q comment onto the record (minimap2 -y).
    bool copy_comment = false;
    output::SamEmitOptions sam;
    const OwnTagKeys* own_tag_keys = nullptr;
};

// The header lines a run carries over from its BAM inputs, in input order:
// every @PG line (the first of each ID), the union of the @RG lines by ID,
// and every @CO line.
struct InputHeader {
    std::vector<std::string> program_lines;
    // @RG and @CO lines, in the order read.
    std::vector<std::string> passthrough;
    // The ID of the last @PG line of the first input that has one: our @PG's PP.
    std::string previous_program;
};

class AlignmentOutputWriter {
 public:
    AlignmentOutputWriter(
        const std::string& path,
        const std::string& format,
        const io::GenomeLoad& genome,
        // @PG CL: value; empty omits the field.
        const std::string& command_line = {},
        // @RG line to declare, already validated and unescaped; empty means
        // no read group.
        const std::string& read_group_line = {});
    ~AlignmentOutputWriter();

    AlignmentOutputWriter(const AlignmentOutputWriter&) = delete;
    AlignmentOutputWriter& operator=(const AlignmentOutputWriter&) = delete;

    void write_header(
        const InputHeader& input_header,
        bool suppress_sam_header);
    // `own_tag_keys`: the SAM tag keys this run writes (see OwnTagKeys).
    AlignmentOutputContext context(
        bool include_unmapped,
        bool paf_cigar,
        bool copy_comment,
        output::SamEmitOptions sam,
        std::vector<std::string> own_tag_keys);
    void close();
    void flush();

 private:
    std::string format_;
    std::string command_line_;
    std::string read_group_line_;
    std::string read_group_id_;
    // Declared first, so the stream below is destroyed (and flushed) before it.
    std::unique_ptr<std::streambuf> stdout_sink_;
    std::unique_ptr<std::ostream> owner_;
    std::ostream* text_ = nullptr;
    std::vector<output::SamReference> references_;
    std::unordered_map<std::string, int64_t> reference_lengths_;
    std::unique_ptr<OwnTagKeys> own_tag_keys_;
};

}  // namespace fa::cpu::cli

/**** report ****/

namespace fa::cpu::cli {

// What --stats prints. Over a multi-part index the read counts sum over the
// passes; bases are counted once.
struct RunSummary {
  std::string preset;
  std::string output_format;
  bool rna = false;
  int64_t reads = 0;
  int64_t bases = 0;
  int64_t mapped_reads = 0;
  int64_t records = 0; // every record written, unmapped SAM rows included
  int64_t supplementary_records = 0;
  int64_t secondary_records = 0; // written only with --secondary yes
  // RNA: reads whose primary alignment has an intron, and the introns (N
  // operators) of all primary alignments.
  int64_t spliced_reads = 0;
  int64_t junctions = 0;
  double wall_seconds = 0.0; // from before the index is loaded
  double map_seconds = 0.0;  // the mapping passes alone, for throughput
  int64_t peak_rss_bytes = 0;
};

// The closing stderr lines of every align and index run: version, the command
// line as typed, and real time, CPU time and peak RSS.
void write_run_footer(int argc, char** argv, double real_seconds);

}  // namespace fa::cpu::cli

/**** align_command ****/

namespace fa::cpu::cli {

int run_align(const AlignOptions& opt);

} // namespace fa::cpu::cli
