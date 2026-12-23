// Internal façade over the engine for the CLI, the public API and the Python module.
#pragma once

#include "../engine/engine.h"
#include "../options/options.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

/**** aligner ****/
// Internal façade over the long-read engine for the CLI, the public API and the Python
// binding. It hides the engine behind a PIMPL.

// Forward declaration; repeating the alias is valid alongside index/index.h.
namespace fa {
namespace cpu {
class FaixIndex;
using SeedIndex = FaixIndex;
} // namespace cpu
} // namespace fa

namespace fa {
namespace cpu {
namespace api {

using Alignment = ::fa::cpu::AlignResult;

using ::fa::cpu::options::BackendMode;
using ::fa::cpu::options::IndexMetadata;
using ::fa::cpu::options::LaneStage;
using ::fa::cpu::options::ResolveRequest;
using ::fa::cpu::options::ResolvedMapOptions;
using ::fa::cpu::options::UserOverrides;
using ::fa::cpu::options::resolve_options;

using ::fa::cpu::options::CommonOptions;
using ::fa::cpu::options::IndexIdentity;
using ::fa::cpu::options::ResolvedOptions;
using ::fa::cpu::lr::DnaLongOptions;
using ::fa::cpu::lr::DnaChainGeometry;
using ::fa::cpu::lr::DnaReadGeometry;
using RnaLongOptions = ::fa::cpu::lr::rna::RnaLongOptions;

// Preset queries.
// A DNA preset's -v NUM1 and --min-support defaults.
struct PresetVoteDefaults {
  int vote_seeds = 0;
  int min_support = 0;
};
PresetVoteDefaults preset_vote_defaults(std::string_view preset);
bool is_assembly_preset(std::string_view preset);
bool is_overlap_preset(std::string_view preset);
bool lane_runs_stage(LaneStage stage, std::string_view preset);
bool is_rna_preset(std::string_view preset);
bool preset_is_valid(std::string_view preset);

// What a reference argument holds, judged from its content (reference_kind).
enum class ReferenceKind { Index, Sequences };

// A FlashAlign index by its magic, including one from a development build that the loader
// then refuses by name; otherwise FASTA or FASTQ, plain or gzip, by the first record
// character after decompression. "-" and other inputs that are not regular files are
// Sequences, since they cannot be inspected without consuming them. Throws
// std::runtime_error naming `path` for a file that cannot be read, is empty, or is neither.
ReferenceKind reference_kind(const std::string &path);

// Throws std::runtime_error naming `path` for a file of reads that is neither FASTA nor FASTQ,
// where the reader would find no record. An empty file holds no reads and passes.
void check_reads_file(const std::string &path);

// What an index file's header says (LongReadAligner::probe_index_header).
struct IndexProbe {
  // The file starts with an index magic, current or from a development build.
  bool is_index = false;
  // Why this build cannot use the index; empty when it can. The fields below are set only
  // when it can.
  std::string error;
  int k = 0;
  int syncmer_s = 0;
  std::uint64_t reference_sequences = 0;
  bool has_reference = false;
  // A `flashalign index -I` file, mapped one part at a time.
  bool multipart = false;
  // The preset the index was built with, or "" when it records none. A run without -x
  // uses it.
  std::string preset;
};

// Byte span of one part of a multi-part index; both 0 means the whole file.
struct IndexImageSpan {
  std::uint64_t offset = 0;
  std::uint64_t bytes = 0;
};

class StreamAlignSession;

// A chunk returned by StreamAlignSession::collect(): the submitted reads, given back, and
// one result per read in submission order.
struct AlignedReadBatch {
  std::vector<std::string> reads;
  std::vector<Alignment> results;
};

class LongReadAligner {
public:
  LongReadAligner(LongReadAligner &&) noexcept;
  LongReadAligner &operator=(LongReadAligner &&) noexcept;
  ~LongReadAligner();
  LongReadAligner(const LongReadAligner &) = delete;
  LongReadAligner &operator=(const LongReadAligner &) = delete;

  // Builds the index over `genome` ({name: sequence}). `packed_reference`
  // keeps the bases packed in that index (LongReadEngine).
  explicit LongReadAligner(std::unordered_map<std::string, std::string> genome,
                           int k = 15, int min_support = 3,
                           int chain_syncmer_s = 9,
                           int chain_syncmer_downsample = 1,
                           int build_threads = 0,
                           bool packed_reference = false);
  // Loads a prebuilt .faix; k and s are taken from the index (LongReadEngine::from_index).
  // `n_threads` <= 0 uses the default. With `reference_bases_needed` false (DNA map-only
  // PAF) the reference is not loaded. `image` selects one part of a multi-part index.
  // `packed_reference` keeps the needed bases packed (LongReadEngine::from_index).
  static LongReadAligner
  from_index(std::unordered_map<std::string, std::string> genome,
             const std::string &index_path, int min_support = 3,
             int chain_syncmer_downsample = 1, int n_threads = 0,
             bool reference_bases_needed = true, IndexImageSpan image = {},
             bool packed_reference = false);
  // Aligner over an already-loaded index, which may be shared.
  static LongReadAligner from_shared_index(std::shared_ptr<SeedIndex> index,
                                           const ResolvedOptions& config);
  // Reads only the file header. Never throws; a path that cannot be opened is not an index.
  static IndexProbe probe_index_header(const std::string &path);

  ResolvedOptions config() const;
  void reconfigure(const ResolvedOptions& config);
  void update_cigar_replay(::fa::cpu::options::CsMode cs, bool emit_md);

  int get_index_syncmer_s() const;
  std::uint64_t known_introns() const;
  // LongReadEngine::dna_read_geometry, dna_chain_geometry.
  DnaReadGeometry dna_read_geometry(int read_length) const;
  DnaChainGeometry dna_chain_geometry() const;

  // `read_name_hash` is tie_name_hash() of the read name, used to break exact ties; 0 for no
  // name.
  Alignment align(const std::string &read,
                  std::uint32_t read_name_hash = 0) const;
  // `read_name_hashes` is null or holds one hash per read. `self_contigs` is null or holds
  // one contig_id() per read, read only where the preset leaves a read out of its own vote.
  // `name_ranks` is null or holds one contig_dual_rank() per read, read only where the
  // preset prints a pair once (--dual=no).
  std::vector<Alignment>
  align_batch(const std::vector<std::string> &reads,
              const std::vector<std::uint32_t> *read_name_hashes = nullptr,
              const std::vector<int> *self_contigs = nullptr,
              const std::vector<int> *name_ranks = nullptr) const;

  // Session that maps a stream of chunks with at most `max_alive` bases alive (plus one
  // chunk), on the configured thread count. `helper_threads` of those threads are not
  // started here; the caller's own threads lend time through StreamAlignSession::try_help.
  // At least one worker stays the session's. The session borrows this aligner: destroy it
  // first, and do not reconfigure meanwhile. Results equal align_batch for any chunking.
  std::unique_ptr<StreamAlignSession>
  make_stream_session(int helper_threads, std::uint64_t max_alive) const;

  std::vector<std::string> chromosome_names() const;
  std::vector<int64_t> chromosome_lengths() const;
  // The reference sequence named exactly `name`, as its index in chromosome_names(); -1
  // when there is none.
  int contig_id(std::string_view name) const;
  // A read's rank in the overlap presets' --dual=no pair order: the number of
  // reference sequences ordered before a read of this name and length, by
  // length, then name (strcmp). 0 outside that lane.
  int contig_dual_rank(std::string_view name, std::int64_t length) const;
private:
  friend class StreamAlignSession;
  LongReadAligner();
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

// Ordered mapping stream (engine/engine.h StreamAlignSession). One reader thread calls
// wait_room() before each read, submit() and, at the end of the input, close(); one writer
// thread calls collect() and, once a chunk is written, release() with its bases. Either
// calls abort() on an error. Join the reader and end the writer before destroying it.
class StreamAlignSession {
public:
  ~StreamAlignSession();
  StreamAlignSession(const StreamAlignSession &) = delete;
  StreamAlignSession &operator=(const StreamAlignSession &) = delete;

  // False after abort().
  bool wait_room();
  // Reader thread, before a wait_room(): whether the stream holds under three quarters of
  // its bound, or has not been full since it did.
  bool short_of_input();
  // `read_name_hashes` is empty or holds one hash per read, `self_contigs` is empty or
  // holds one LongReadAligner::contig_id() per read, and `name_ranks` is empty or holds
  // one LongReadAligner::contig_dual_rank() per read.
  void submit(std::vector<std::string> reads,
              std::vector<std::uint32_t> read_name_hashes = {},
              std::vector<int> self_contigs = {},
              std::vector<int> name_ranks = {});
  void close();
  // The oldest chunk, or std::nullopt at the end of the stream or after abort(); rethrows
  // the chunk's first per-read exception.
  std::optional<AlignedReadBatch> collect();
  void release(std::uint64_t bases);
  void abort();
  // For helper threads only: maps at most one read and returns whether one was available.
  // `tid` must lie in [thread_count - helper_threads, thread_count) after clamping. Safe to
  // call concurrently with the other calls and with other tids.
  bool try_help(int tid);

private:
  friend class LongReadAligner;
  StreamAlignSession(const LongReadAligner &aligner, int helper_threads,
                     std::uint64_t max_alive);
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace api
} // namespace cpu
} // namespace fa
