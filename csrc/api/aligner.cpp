// Instantiates the engine templates for both lanes behind the façade; the reference-kind probe.
#include "api.h"

#include "../engine/engine.h"
#include "../index/format.h"
#include "../index/index.h"
#include "../io/io.h"
#include "../options/options.h"
#include "../rna/rna.h"

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#include <cerrno>
#include <cstddef>
#include <cstring>
#include <memory>
#include <mutex>
#include <optional>
#include <shared_mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

/**** aligner ****/
// The only translation unit that instantiates the engine templates (engine/engine.h), so
// they are compiled once, here. Every method forwards to LongReadEngine.

namespace fa {
namespace cpu {
namespace api {

struct LongReadAligner::Impl {
  // Mapping calls hold it shared; reconfiguration holds it exclusively.
  mutable std::shared_mutex state_mutex;

  std::unique_ptr<::fa::cpu::lr::LongReadEngine> a;
  // Stateless backend tag chosen from the config; align calls std::visit it.
  std::variant<::fa::cpu::lr::dna::DnaBackend, ::fa::cpu::lr::rna::RnaBackend>
      backend;

  void select_backend() {
    if (a && a->config().is_rna())
      backend.emplace<::fa::cpu::lr::rna::RnaBackend>();
    else
      backend.emplace<::fa::cpu::lr::dna::DnaBackend>();
  }

  template <class Function>
  decltype(auto) read(Function &&function) const {
    std::shared_lock<std::shared_mutex> lock(state_mutex);
    return std::forward<Function>(function)();
  }

  template <class Function>
  decltype(auto) write(Function &&function) {
    std::unique_lock<std::shared_mutex> lock(state_mutex);
    return std::forward<Function>(function)();
  }
};

PresetVoteDefaults preset_vote_defaults(std::string_view preset) {
  const ::fa::cpu::options::PresetVoteDefaults d =
      ::fa::cpu::options::preset_vote_defaults(preset);
  return PresetVoteDefaults{d.vote_seeds, d.min_support};
}
bool is_assembly_preset(std::string_view preset) {
  return ::fa::cpu::options::is_assembly_preset(preset);
}
bool is_overlap_preset(std::string_view preset) {
  return ::fa::cpu::options::is_overlap_preset(preset);
}
bool lane_runs_stage(LaneStage stage, std::string_view preset) {
  return ::fa::cpu::options::lane_runs_stage(stage, preset);
}
bool is_rna_preset(std::string_view preset) {
  return ::fa::cpu::options::is_rna_preset(preset);
}
bool preset_is_valid(std::string_view preset) {
  return ::fa::cpu::options::preset_is_valid(preset);
}
LongReadAligner::LongReadAligner() = default;
LongReadAligner::LongReadAligner(LongReadAligner &&) noexcept = default;
LongReadAligner &LongReadAligner::operator=(LongReadAligner &&) noexcept = default;
LongReadAligner::~LongReadAligner() = default;

LongReadAligner::LongReadAligner(
    std::unordered_map<std::string, std::string> genome, int k,
    int min_support, int chain_syncmer_s, int chain_syncmer_downsample,
    int build_threads, bool packed_reference)
    : impl_(std::make_unique<Impl>()) {
  impl_->a = std::make_unique<::fa::cpu::lr::LongReadEngine>(
      std::move(genome), k, min_support, chain_syncmer_s,
      chain_syncmer_downsample, build_threads, packed_reference);
  impl_->select_backend();
}

LongReadAligner LongReadAligner::from_index(
    std::unordered_map<std::string, std::string> genome,
    const std::string &index_path, int min_support,
    int chain_syncmer_downsample, int n_threads,
    bool reference_bases_needed, IndexImageSpan image, bool packed_reference) {
  LongReadAligner self;
  self.impl_ = std::make_unique<Impl>();
  self.impl_->a = ::fa::cpu::lr::LongReadEngine::from_index(
      std::move(genome), index_path, min_support,
      chain_syncmer_downsample, n_threads, reference_bases_needed,
      image.offset, image.bytes, packed_reference);
  self.impl_->select_backend();
  return self;
}

LongReadAligner LongReadAligner::from_shared_index(
    std::shared_ptr<SeedIndex> index,
    const ResolvedOptions& config) {
  LongReadAligner self;
  self.impl_ = std::make_unique<Impl>();
  self.impl_->a =
      ::fa::cpu::lr::LongReadEngine::from_shared_index(
          std::move(index), config);
  self.impl_->select_backend();
  return self;
}

IndexProbe LongReadAligner::probe_index_header(const std::string &path) {
  const ::fa::cpu::FaixProbe probe = ::fa::cpu::probe_faix_header(path);
  IndexProbe out;
  out.is_index = probe.is_index;
  if (!probe.is_index)
    return out;
  if (!probe.status) {
    out.error = ::fa::cpu::faix_load_error_message(probe.status);
    return out;
  }
  const ::fa::cpu::FaixHeader &h = probe.header;
  out.k = static_cast<int>(h.k);
  out.syncmer_s = static_cast<int>(h.syncmer_s);
  out.reference_sequences = h.contig_count;
  out.has_reference = (h.flags & ::fa::cpu::kFaixFlagHasReference) != 0;
  out.multipart = (h.flags & ::fa::cpu::kFaixFlagMultipart) != 0;
  out.preset = ::fa::cpu::faix_header_preset(h);
  return out;
}

ResolvedOptions LongReadAligner::config() const {
  return impl_->read([&] { return impl_->a->config(); });
}
void LongReadAligner::reconfigure(const ResolvedOptions& config) {
  impl_->write([&] {
    impl_->a->reconfigure(config);
    impl_->select_backend();
  });
}

void LongReadAligner::update_cigar_replay(::fa::cpu::options::CsMode cs,
                                          bool emit_md) {
  impl_->write([&] { impl_->a->update_cigar_replay(cs, emit_md); });
}

int LongReadAligner::get_index_syncmer_s() const {
  return impl_->read([&] { return impl_->a->get_index_syncmer_s(); });
}
std::uint64_t LongReadAligner::known_introns() const {
  return impl_->read([&] { return impl_->a->known_introns(); });
}
DnaReadGeometry LongReadAligner::dna_read_geometry(int read_length) const {
  return impl_->read([&] { return impl_->a->dna_read_geometry(read_length); });
}
DnaChainGeometry LongReadAligner::dna_chain_geometry() const {
  return impl_->read([&] { return impl_->a->dna_chain_geometry(); });
}
Alignment LongReadAligner::align(const std::string &read,
                                 std::uint32_t read_name_hash) const {
  return impl_->read([&] {
    return std::visit(
        [&](auto backend) {
          using Backend = decltype(backend);
          return impl_->a->template align<Backend>(read, read_name_hash);
        },
        impl_->backend);
  });
}

std::vector<Alignment>
LongReadAligner::align_batch(
    const std::vector<std::string> &reads,
    const std::vector<std::uint32_t> *read_name_hashes,
    const std::vector<int> *self_contigs,
    const std::vector<int> *name_ranks) const {
  return impl_->read([&] {
    return std::visit(
        [&](auto backend) {
          using Backend = decltype(backend);
          return impl_->a->template align_batch<Backend>(
              reads, read_name_hashes, self_contigs, name_ranks);
        },
        impl_->backend);
  });
}

// Type-erases the backend of engine/engine.h's StreamAlignSession: one virtual call per
// chunk.
struct StreamAlignSession::Impl {
  struct Arm {
    virtual ~Arm() = default;
    virtual bool wait_room() = 0;
    virtual bool short_of_input() = 0;
    virtual void submit(std::vector<std::string> reads,
                        std::vector<std::uint32_t> read_name_hashes,
                        std::vector<int> self_contigs,
                        std::vector<int> name_ranks) = 0;
    virtual void close() = 0;
    virtual std::optional<AlignedReadBatch> collect() = 0;
    virtual void release(std::uint64_t bases) = 0;
    virtual void abort() = 0;
    virtual bool try_help(int tid) = 0;
  };

  template <class Backend> struct BackendArm final : Arm {
    ::fa::cpu::lr::StreamAlignSession<Backend> session;

    BackendArm(const ::fa::cpu::lr::LongReadEngine &engine, int n_threads,
               int n_helpers, std::uint64_t max_alive)
        : session(engine, n_threads, n_helpers, max_alive) {}

    bool wait_room() override { return session.wait_room(); }
    bool short_of_input() override { return session.short_of_input(); }
    void submit(std::vector<std::string> reads,
                std::vector<std::uint32_t> read_name_hashes,
                std::vector<int> self_contigs,
                std::vector<int> name_ranks) override {
      session.submit(std::move(reads), std::move(read_name_hashes),
                     std::move(self_contigs), std::move(name_ranks));
    }
    void close() override { session.close(); }
    std::optional<AlignedReadBatch> collect() override {
      auto batch = session.collect();
      if (batch == nullptr)
        return std::nullopt;
      AlignedReadBatch out;
      out.reads = std::move(batch->reads);
      out.results = std::move(batch->results);
      return out;
    }
    void release(std::uint64_t bases) override { session.release(bases); }
    void abort() override { session.abort(); }
    bool try_help(int tid) override { return session.try_help(tid); }
  };

  std::unique_ptr<Arm> arm;
};

StreamAlignSession::StreamAlignSession(const LongReadAligner &aligner,
                                       int helper_threads,
                                       std::uint64_t max_alive)
    : impl_(std::make_unique<Impl>()) {
  const ::fa::cpu::lr::LongReadEngine &engine = *aligner.impl_->a;
  // The thread count align_batch uses; helper threads are part of it.
  const int n_threads = engine.config().common.num_threads;
  std::visit(
      [&](auto backend) {
        using Backend = decltype(backend);
        impl_->arm = std::make_unique<Impl::BackendArm<Backend>>(
            engine, n_threads, helper_threads, max_alive);
      },
      aligner.impl_->backend);
}

// Joins the session's workers.
StreamAlignSession::~StreamAlignSession() = default;

bool StreamAlignSession::wait_room() { return impl_->arm->wait_room(); }
bool StreamAlignSession::short_of_input() {
  return impl_->arm->short_of_input();
}
void StreamAlignSession::submit(std::vector<std::string> reads,
                                std::vector<std::uint32_t> read_name_hashes,
                                std::vector<int> self_contigs,
                                std::vector<int> name_ranks) {
  impl_->arm->submit(std::move(reads), std::move(read_name_hashes),
                     std::move(self_contigs), std::move(name_ranks));
}
void StreamAlignSession::close() { impl_->arm->close(); }
std::optional<AlignedReadBatch> StreamAlignSession::collect() {
  return impl_->arm->collect();
}
void StreamAlignSession::release(std::uint64_t bases) {
  impl_->arm->release(bases);
}
void StreamAlignSession::abort() { impl_->arm->abort(); }
bool StreamAlignSession::try_help(int tid) {
  return impl_->arm->try_help(tid);
}

std::unique_ptr<StreamAlignSession>
LongReadAligner::make_stream_session(int helper_threads,
                                     std::uint64_t max_alive) const {
  return std::unique_ptr<StreamAlignSession>(
      new StreamAlignSession(*this, helper_threads, max_alive));
}

std::vector<std::string> LongReadAligner::chromosome_names() const {
  return impl_->read([&] { return impl_->a->chromosome_names(); });
}
std::vector<int64_t> LongReadAligner::chromosome_lengths() const {
  return impl_->read([&] { return impl_->a->chromosome_lengths(); });
}
int LongReadAligner::contig_id(std::string_view name) const {
  return impl_->read([&] { return impl_->a->contig_id(name); });
}
int LongReadAligner::contig_dual_rank(std::string_view name,
                                      std::int64_t length) const {
  return impl_->read([&] { return impl_->a->contig_dual_rank(name, length); });
}
} // namespace api
} // namespace cpu
} // namespace fa

/**** reference_kind ****/

namespace fa {
namespace cpu {
namespace api {

namespace {

std::runtime_error refusal(const std::string &path, const std::string &why) {
  return std::runtime_error(path + ": " + why);
}

// Opens a regular file, or returns -1 for another kind of input, which cannot
// be inspected without consuming it. stat() first: opening a named pipe would
// block, and closing it could end its writer.
int open_regular(const std::string &path) {
  struct stat st;
  if (::stat(path.c_str(), &st) != 0)
    throw refusal(path, std::strerror(errno));
  if (S_ISDIR(st.st_mode))
    throw refusal(path, "is a directory");
  if (!S_ISREG(st.st_mode))
    return -1;
  const int fd = ::open(path.c_str(), O_RDONLY);
  if (fd < 0)
    throw refusal(path, std::strerror(errno));
  return fd;
}

// The first character after decompression that is not white space, 0 for an
// empty file. zlib reads plain input as is. Closes `fd`.
char first_character(const std::string &path, int fd) {
  gzFile in = gzdopen(fd, "r");
  if (in == nullptr) {
    ::close(fd);
    throw refusal(path, "cannot read the file");
  }
  char buffer[4096];
  char first = 0;
  while (first == 0) {
    const int n = gzread(in, buffer, sizeof(buffer));
    if (n < 0) {
      int code = 0;
      const std::string why = gzerror(in, &code);
      gzclose(in);
      throw refusal(path, "cannot decompress: " + why);
    }
    if (n == 0) {
      // A gzip file cut before any content: say so before the caller refuses.
      int code = Z_OK;
      (void)gzerror(in, &code);
      if (code == Z_BUF_ERROR)
        ::fa::cpu::io::warn_truncated_gzip(path);
      break;
    }
    for (int i = 0; i < n; ++i) {
      const char c = buffer[i];
      if (c != ' ' && c != '\t' && c != '\r' && c != '\n') {
        first = c;
        break;
      }
    }
  }
  gzclose(in);
  return first;
}

} // namespace

ReferenceKind reference_kind(const std::string &path) {
  const int fd = path == "-" ? -1 : open_regular(path);
  if (fd < 0)
    return ReferenceKind::Sequences;
  char magic[8] = {};
  const ssize_t got = ::pread(fd, magic, sizeof(magic), 0);
  if (got == static_cast<ssize_t>(sizeof(magic)) &&
      (std::memcmp(magic, kFaixMagic, sizeof(magic)) == 0 ||
       std::memcmp(magic, kFaixDevelopmentMagic, sizeof(magic)) == 0)) {
    ::close(fd);
    return ReferenceKind::Index;
  }
  if (got >= 4 && std::memcmp(magic, "MMI\2", 4) == 0) {
    ::close(fd);
    throw refusal(path, "an index of minimap2, which FlashAlign cannot read; give the "
                        "reference itself");
  }
  const char first = first_character(path, fd);
  if (first == 0)
    throw refusal(path, "the file is empty");
  if (first != '>' && first != '@')
    throw refusal(path, "not a FASTA or FASTQ file, nor a FlashAlign index");
  return ReferenceKind::Sequences;
}

void check_reads_file(const std::string &path) {
  const int fd = path == "-" ? -1 : open_regular(path);
  if (fd < 0)
    return;
  const char first = first_character(path, fd);
  if (first != 0 && first != '>' && first != '@')
    throw refusal(path, "not a FASTA or FASTQ file");
}

} // namespace api
} // namespace cpu
} // namespace fa
