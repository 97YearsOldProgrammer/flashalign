// The public C++ API (include/flashalign/) over the internal façade, the public FASTA/FASTQ reader and revcomp().
#include <flashalign/aligner.hpp>
#include <flashalign/config.hpp>
#include <flashalign/fastx.hpp>
#include <flashalign/sequence.hpp>

#include "api.h"
#include "../core/core.h"
#include "../index/index.h"
#include "../io/io.h"
#include "../options/options.h"
#include "../seed/seed.h"
#include "../threading/threading.h"

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <mutex>
#include <shared_mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <variant>

/**** public ****/
// The public C++ API (include/flashalign/) over the internal api::LongReadAligner.

namespace flashalign {
namespace {

namespace options = fa::cpu::options;
using options::SettingError;

[[noreturn]] void throw_errno(int err, const std::string& what, const std::string& path) {
  throw std::filesystem::filesystem_error(
      what, path, std::error_code(err, std::generic_category()));
}

void check_readable_file(const std::string& path) {
  if (path == "-") return;
  struct stat st {};
  if (::stat(path.c_str(), &st) != 0) throw_errno(errno, "cannot open", path);
  if (S_ISDIR(st.st_mode)) throw_errno(EISDIR, "cannot open", path);
  const int fd = ::open(path.c_str(), O_RDONLY);
  if (fd < 0) throw_errno(errno, "cannot open", path);
  ::close(fd);
}

// Not the overlap presets, where each read is also a reference sequence.
bool api_has_preset(std::string_view preset) {
  return options::preset_is_valid(preset) && !options::is_overlap_preset(preset);
}

void check_preset(const std::string& preset) {
  if (api_has_preset(preset)) return;
  if (options::is_overlap_preset(preset))
    throw SettingError("preset '" + preset +
                       "' finds overlaps among reads, which only the command line does: "
                       "flashalign align -x " + preset + " reads.fq reads.fq");
  std::vector<std::string_view> known;
  for (const std::string_view name : options::preset_names())
    if (api_has_preset(name)) known.push_back(name);
  throw SettingError(options::unknown_preset_text(preset, known));
}

std::string preset_of(const Config& config) {
  return config.preset.empty() ? "lr" : config.preset;
}

options::UserOverrides typed_settings(const Config& config) {
  options::UserOverrides typed;
  static_cast<Config&>(typed) = config;
  return typed;
}

// Refuses a setting that could not act: the command line takes these, some with a note.
void check_idle(const options::UserOverrides& typed, const std::string& preset) {
  if (options::is_rna_preset(preset)) {
    if (typed.zdrop_inv)
      throw SettingError("{zdrop_inv} belongs to the DNA presets, and this is preset '" + preset +
                         "'");
    if (typed.junc_bonus && !typed.junc_bed)
      throw SettingError("{junc_bonus} is the score of the junctions in {junc_bed}, "
                         "which is not given");
    if (typed.bw_long && !typed.bw)
      throw SettingError("{bw_long} only limits {bw} on the splice presets; give {bw} too, or "
                         "leave it out");
  }
  if (typed.cigar.value_or(true)) return;
  const std::vector<const options::Setting*> idle = options::typed_base_level(typed, preset);
  if (idle.empty()) return;
  std::string names;
  for (std::size_t i = 0; i < idle.size(); ++i)
    names += (i == 0 ? "" : i + 1 == idle.size() ? " and " : ", ") + ("{" + std::string(idle[i]->name) + "}");
  throw SettingError(names + (idle.size() == 1 ? " acts" : " act") +
                     " on base-level alignment, which {cigar=False} turns off; leave out one or "
                     "the other");
}

options::ResolvedOptions resolve_config(
    const Config& config, int index_k = -1, int index_s = -1) {
  options::ResolveRequest request;
  request.preset = preset_of(config);
  check_preset(request.preset);
  request.user = typed_settings(config);
  check_idle(request.user, request.preset);
  if (index_k > 0 && index_s > 0) {
    request.index.has_index = true;
    request.index.k = index_k;
    request.index.syncmer_s = index_s;
  }
  request.user.cigar = config.cigar.value_or(true);
  if (config.threads.value_or(0) == 0)
    request.user.threads = fa::cpu::threading::default_thread_count();
  options::ResolvedOptions resolved = options::resolve_options(request).resolved();
  if (config.junc_bed) check_readable_file(*config.junc_bed);
  return resolved;
}

// What an index is built by: the preset, k, s and the threads.
Config seeding_of(const Config& config) {
  Config out;
  out.preset = config.preset;
  out.k = config.k;
  out.s = config.s;
  out.threads = config.threads;
  return out;
}

// `config`, refused here rather than after a long index build.
const Config& checked(const Config& config) {
  resolve_config(config);
  return config;
}

// Refuses base-level alignment over an index without its reference.
void check_reference(const Index& index, const Config& config) {
  if (index.has_reference()) return;
  if (options::is_rna_preset(preset_of(config)))
    throw SettingError("this index holds no reference sequence (it was built with "
                       "--idx-no-seq), and the splice presets need it");
  if (config.cigar.value_or(true))
    throw SettingError("this index holds no reference sequence (it was built with "
                       "--idx-no-seq), so it can only map: pass {cigar=False}");
}

// Every setting as the aligner uses it. One that it never reads stays unset: of the other kind of
// preset, or of base-level alignment when only mapping.
Config config_in_force(const options::ResolvedOptions& source,
                       const std::string& preset, bool no_secondary) {
  const auto& mapping = source.long_read();
  const auto* rna = source.rna();
  Config config;
  config.preset = preset;
  config.k = source.index.k;
  config.s = source.index.syncmer_s;
  config.threads = source.common.num_threads;
  config.cigar = source.common.enable_full_read_cigar;

  config.max_gap = mapping.cigar_dp_max_gap;
  // On lr and lr:hq it bands the read ends' alignment alone.
  if (*config.cigar || rna || options::is_assembly_preset(preset))
    config.bw = mapping.cigar_dp_bw;
  config.bw_long = mapping.cigar_dp_bw_long;
  if (!rna) config.min_chain_score = mapping.min_chain_score;
  if (!rna)
    config.pri_ratio = mapping.pri_ratio;
  else if (*config.cigar)
    config.pri_ratio = rna->rival_pri_ratio;
  config.best_n = no_secondary ? 0 : rna ? rna->rival_realize_max : mapping.secondary_max;
  fa::cpu::lr::LongOccPolicyConfig occ;
  occ.policy = mapping.long_occ_policy;
  occ.primary_occ_cap = mapping.long_primary_occ_cap;
  occ.platform_occ_cap = mapping.long_occ_cap;
  config.max_vote_occ = fa::cpu::lr::effective_long_primary_occ_cap(occ);
  if (rna) config.max_intron_len = rna->max_intron;

  if (!*config.cigar) return config;
  // The gap fills' row, which the settings set; a splice preset has one row.
  config.match = rna ? mapping.cigar_dp_match : mapping.fill_dp_match;
  config.mismatch = rna ? mapping.cigar_dp_mismatch : mapping.fill_dp_mismatch;
  config.score_N = rna ? mapping.cigar_dp_ambi : mapping.fill_dp_ambi;
  config.gap_open = rna ? std::pair(mapping.cigar_dp_gap_open1, mapping.cigar_dp_gap_open2)
                        : std::pair(mapping.fill_dp_gap_open1, mapping.fill_dp_gap_open2);
  config.gap_extend =
      rna ? std::pair(mapping.cigar_dp_gap_extend1, mapping.cigar_dp_gap_extend2)
          : std::pair(mapping.fill_dp_gap_extend1, mapping.fill_dp_gap_extend2);
  config.zdrop = rna ? mapping.cigar_dp_tail_zdrop : mapping.fill_dp_tail_zdrop;
  if (!rna) config.zdrop_inv = mapping.fill_dp_inversion_zdrop;
  config.end_bonus = mapping.cigar_dp_tail_end_bonus;
  config.min_dp_score = mapping.cigar_dp_min_dp_max;
  if (rna) {
    config.splice_strand = std::string(1, "bfrn"[rna->strand_mode]);
    if (!rna->junction_bed.empty()) {
      config.junc_bed = rna->junction_bed;
      config.junc_bonus = rna->splice_junction_bonus;
    }
  }
  config.cs = source.common.cs;
  config.MD = source.common.emit_md;
  config.eqx = source.common.emit_eqx;
  return config;
}

void validate_paf_query_name(const std::string& name) {
  if (name.empty()) throw std::invalid_argument("a PAF record needs a read name, got ''");
  for (const unsigned char ch : name)
    if (ch <= ' ' || ch == 0x7f)
      throw std::invalid_argument("a PAF read name has no spaces or control characters, got '" +
                                  name + "'");
}

bool is_sam_text_file(const std::string& path) {
  if (path == "-") return false;
  struct stat st {};
  if (::stat(path.c_str(), &st) != 0 || !S_ISREG(st.st_mode)) return false;
  std::FILE* file = std::fopen(path.c_str(), "rb");
  if (file == nullptr) return false;
  char head[4] = {0, 0, 0, 0};
  const std::size_t got = std::fread(head, 1, sizeof(head), file);
  std::fclose(file);
  if (got != sizeof(head) || head[0] != '@' || head[3] != '\t') return false;
  const std::string_view tag(head + 1, 2);
  return tag == "HD" || tag == "SQ" || tag == "RG" || tag == "PG" || tag == "CO";
}

// The kind of alignment file `path` is, or "" for any other.
std::string alignment_file(const std::string& path) {
  if (fa::cpu::io::path_is_bam(path)) return "BAM";
  if (fa::cpu::io::path_is_cram(path)) return "CRAM";
  return is_sam_text_file(path) ? "SAM" : "";
}

}  // namespace

const std::vector<Setting>& settings() {
  static const std::vector<Setting> kPublic = [] {
    std::vector<Setting> rows;
    for (const options::Setting& row : options::setting_table()) {
      if (row.about.empty()) continue;
      rows.push_back({row.name, row.option, row.about,
                      std::visit([](auto member) -> Setting::Member {
                        // A public row is a member of Config itself.
                        using Field = std::decay_t<
                            decltype(std::declval<options::UserOverrides&>().*member)>;
                        return static_cast<Field Config::*>(member);
                      }, row.member)});
    }
    return rows;
  }();
  return kPublic;
}

std::string unknown_setting(std::string_view name) {
  return options::unknown_setting_text(name);
}

void check(const Config& config) {
  if (config.preset.empty())
    options::check_limits(typed_settings(config));
  else
    resolve_config(config);
}

std::pair<int, int> preset_seeding(const std::string& preset) {
  check_preset(preset);
  const options::PresetSeeding seeding = options::resolve_preset_seeding(preset);
  return {seeding.k, seeding.syncmer_s};
}

struct Index::Impl {
  explicit Impl(std::shared_ptr<fa::cpu::SeedIndex> value)
      : index(std::move(value)) {}
  std::shared_ptr<fa::cpu::SeedIndex> index;
  // Embedded reference for Index::sequence(), one code per base, unpacked on first use.
  std::mutex reference_mutex;
  bool reference_unpacked = false;
  std::vector<std::vector<std::uint8_t>> reference;
};

Index::Index()
    : impl_(std::make_shared<Impl>(
          std::make_shared<fa::cpu::SeedIndex>())) {}
Index::Index(std::shared_ptr<Impl> impl) : impl_(std::move(impl)) {}
Index::~Index() = default;
Index::Index(const Index&) = default;
Index& Index::operator=(const Index&) = default;
Index::Index(Index&&) noexcept = default;
Index& Index::operator=(Index&&) noexcept = default;

Index Index::load(const std::string& path) {
  check_readable_file(path);
  fa::cpu::FaixLoadStatus status;
  auto index =
      std::make_shared<fa::cpu::SeedIndex>(
          fa::cpu::load_seed_index(path, &status));
  if (index->empty()) {
    throw std::runtime_error("cannot load the index " + path + ": " +
                             fa::cpu::faix_load_error_message(status));
  }
  return Index(std::make_shared<Impl>(std::move(index)));
}

Index Index::build(
    const std::vector<std::pair<std::string, std::string>>& references,
    const Config& config) {
  const options::ResolvedOptions resolved = resolve_config(seeding_of(config));

  std::unordered_set<std::string> seen;
  seen.reserve(references.size());
  std::vector<std::size_t> order;
  order.reserve(references.size());
  for (std::size_t i = 0; i < references.size(); ++i) {
    if (references[i].second.empty()) continue;
    if (references[i].first.empty())
      throw std::invalid_argument("a reference sequence has no name");
    if (!seen.insert(references[i].first).second)
      throw std::invalid_argument("two reference sequences are named '" +
                                  references[i].first + "'");
    order.push_back(i);
  }
  if (order.empty())
    throw std::invalid_argument("the reference has no sequence");
  std::sort(order.begin(), order.end(), [&](std::size_t lhs, std::size_t rhs) {
    return references[lhs].first < references[rhs].first;
  });
  std::vector<std::string> names;
  std::vector<std::vector<std::uint8_t>> encoded;
  names.reserve(order.size());
  encoded.reserve(order.size());
  for (std::size_t i : order) {
    names.push_back(references[i].first);
    encoded.push_back(fa::cpu::encode_sequence_u8(references[i].second));
  }
  fa::cpu::FaixBuildConfig build_config;
  build_config.k = resolved.index.k;
  build_config.syncmer_s = resolved.index.syncmer_s;
  build_config.preset = preset_of(config);
  build_config.build_threads = resolved.common.num_threads;
  fa::cpu::FaixBuildStatus build_status;
  auto index = std::make_shared<fa::cpu::SeedIndex>(
      fa::cpu::build_seed_index(encoded, build_config, &build_status));
  if (index->empty()) {
    throw std::runtime_error("cannot build the index: " +
                             fa::cpu::faix_build_error_message(build_status));
  }
  if (!index->set_reference_payload(std::move(names), encoded))
    throw std::runtime_error("cannot attach the reference to the index");
  return Index(std::make_shared<Impl>(std::move(index)));
}

Index Index::build(const std::string& path, const Config& config) {
  // Refused before a large file is read.
  resolve_config(seeding_of(config));
  check_readable_file(path);
  if (fa::cpu::api::reference_kind(path) == fa::cpu::api::ReferenceKind::Index)
    throw std::runtime_error(path + " is an index already; load it");
  if (const std::string kind = alignment_file(path); !kind.empty())
    throw std::runtime_error(path + " is a " + kind + " file; a reference is FASTA");
  fa::cpu::io::FastxReader reader(path);
  fa::cpu::io::FastxRecord record;
  std::vector<std::pair<std::string, std::string>> references;
  while (reader.next(record)) {
    if (record.seq.empty()) continue;
    references.emplace_back(std::move(record.name), std::move(record.seq));
  }
  if (references.empty())
    throw std::runtime_error(path + " has no sequence");
  return build(references, config);
}

bool Index::is_index_file(const std::string& path) {
  if (path.empty() || path == "-") return false;
  return fa::cpu::api::LongReadAligner::probe_index_header(path).is_index;
}

void Index::save(const std::string& path) const {
  errno = 0;
  if (!impl_->index->save(path))
    throw_errno(errno != 0 ? errno : EIO, "cannot write the index", path);
}
int Index::k() const { return impl_->index->k(); }
int Index::s() const { return impl_->index->build_syncmer_s(); }
bool Index::has_reference() const {
  return impl_->index->has_reference_payload();
}
std::int64_t Index::total_bases() const {
  return static_cast<std::int64_t>(impl_->index->total_bp());
}
double Index::memory_megabytes() const {
  return static_cast<double>(impl_->index->memory_bytes()) / 1e6;
}
std::string Index::preset() const { return impl_->index->build_preset(); }
std::vector<std::string> Index::reference_names() const {
  return impl_->index->chromosome_names();
}

std::vector<std::int64_t> Index::reference_lengths() const {
  std::vector<std::int64_t> lengths;
  const std::uint64_t* offsets = impl_->index->chrom_offsets_data();
  const std::size_t count =
      static_cast<std::size_t>(impl_->index->chrom_count());
  if (offsets == nullptr) return lengths;
  lengths.reserve(count);
  for (std::size_t i = 0; i < count; ++i) {
    lengths.push_back(
        static_cast<std::int64_t>(offsets[i + 1] - offsets[i]));
  }
  return lengths;
}

std::string Index::sequence(
    const std::string& name, std::int64_t start, std::int64_t end) const {
  if (!impl_->index->has_reference_payload()) {
    throw std::runtime_error(
        "this index holds no reference sequence: it was built with --idx-no-seq");
  }
  const std::vector<std::string>& names = impl_->index->chromosome_names();
  const auto found = std::find(names.begin(), names.end(), name);
  if (found == names.end()) {
    throw std::out_of_range("no reference sequence is named '" + name + "'");
  }
  const std::size_t which =
      static_cast<std::size_t>(found - names.begin());
  {
    std::lock_guard<std::mutex> lock(impl_->reference_mutex);
    if (!impl_->reference_unpacked) {
      if (!impl_->index->reference_chromosomes_u8(impl_->reference, 0)) {
        throw std::runtime_error("cannot unpack the reference of the index");
      }
      impl_->reference_unpacked = true;
    }
  }
  if (which >= impl_->reference.size()) return {};
  const std::vector<std::uint8_t>& contig = impl_->reference[which];
  const std::int64_t length = static_cast<std::int64_t>(contig.size());
  const std::int64_t lo = start < 0 ? 0 : std::min(start, length);
  const std::int64_t hi = end < 0 ? length : std::min(end, length);
  if (lo >= hi) return {};
  std::string out;
  out.resize(static_cast<std::size_t>(hi - lo));
  for (std::int64_t i = lo; i < hi; ++i) {
    const std::uint8_t code = contig[static_cast<std::size_t>(i)];
    out[static_cast<std::size_t>(i - lo)] =
        code < 4 ? "ACGT"[code] : 'N';
  }
  return out;
}

namespace {

// A shared mutex that a steady stream of readers does not keep from its writers: one that waits
// holds the gate, so later readers queue behind it.
class SharedMutex {
 public:
  void lock() {
    std::lock_guard<std::mutex> gate(gate_);
    mutex_.lock();
  }
  void unlock() { mutex_.unlock(); }
  void lock_shared() {
    std::lock_guard<std::mutex> gate(gate_);
    mutex_.lock_shared();
  }
  void unlock_shared() { mutex_.unlock_shared(); }

 private:
  std::mutex gate_;
  std::shared_mutex mutex_;
};

}  // namespace

struct Aligner::Impl {
  // What config() reports; a per-call MapRequest never changes it.
  Config public_config;
  // The caller's Config. Per-call cs/MD re-resolves from it only when the need of a CIGAR flips.
  Config requested_config;
  std::string index_preset;
  int index_k = -1;
  int index_s = -1;
  bool suppress_secondary = false;
  fa::cpu::api::LongReadAligner aligner;
  std::unordered_map<std::string, std::int64_t> reference_lengths;
  mutable SharedMutex request_mutex;
  CsMode installed_cs = CsMode::None;
  bool installed_md = false;
  bool installed_cigar = true;

  struct Demand {
    CsMode cs;
    bool md;
    bool need_cigar;
  };

  Impl(Config public_view, Config requested, const Index& index,
       bool no_secondary, fa::cpu::api::LongReadAligner value)
      : public_config(std::move(public_view)),
        requested_config(std::move(requested)),
        index_preset(index.preset()),
        index_k(index.k()),
        index_s(index.s()),
        suppress_secondary(no_secondary),
        aligner(std::move(value)) {
    const auto names = aligner.chromosome_names();
    const auto lengths = aligner.chromosome_lengths();
    for (std::size_t i = 0; i < names.size() && i < lengths.size(); ++i)
      reference_lengths.emplace(names[i], lengths[i]);
    note_installed();
  }

  void note_installed() {
    installed_cs = public_config.cs.value_or(CsMode::None);
    installed_md = public_config.MD.value_or(false);
    installed_cigar = *public_config.cigar;
  }

  void annotate(Alignment& record, bool secondary, bool drop_secondaries) const {
    record.is_secondary = secondary;
    if (!record.chromosome.empty()) {
      const auto found = reference_lengths.find(record.chromosome);
      record.target_len =
          found == reference_lengths.end() ? 0 : found->second;
    }
    if (drop_secondaries) {
      record.secondary.clear();
    }
    for (Alignment& supplementary : record.supplementary)
      annotate(supplementary, secondary, drop_secondaries);
    for (Alignment& alternative : record.secondary)
      annotate(alternative, true, false);
  }

  // Whether a PAF row carries cg:Z: as asked, else when there is a CIGAR. Caller holds
  // request_mutex, shared or exclusive.
  bool paf_cigar(std::optional<bool> asked) const {
    if (asked.value_or(false) && !*public_config.cigar)
      throw SettingError("there is no CIGAR to write: this aligner was made with "
                         "{cigar=False}, which only maps");
    return asked.value_or(*public_config.cigar);
  }

  // Caller holds request_mutex, shared or exclusive.
  Demand effective(const MapRequest& request) const {
    const CsMode cs = request.cs.value_or(requested_config.cs.value_or(CsMode::None));
    const bool md = request.MD.value_or(requested_config.MD.value_or(false));
    const bool need_cigar =
        requested_config.cigar.value_or(true) || cs != CsMode::None || md;
    return {cs, md, need_cigar};
  }

  bool demand_installed(const Demand& demand) const {
    return installed_cs == demand.cs && installed_md == demand.md &&
           installed_cigar == demand.need_cigar;
  }

  // Caller holds request_mutex exclusively.
  void install_demand(const Demand& demand) {
    if (demand_installed(demand)) return;
    if (installed_cigar == demand.need_cigar) {
      // Fast O(1) toggle: does not re-parse junction BED or re-scan index occ.
      aligner.update_cigar_replay(demand.cs, demand.md);
    } else {
      Config next = requested_config;
      next.cs = demand.cs;
      next.MD = demand.md;
      next.cigar = demand.need_cigar;
      aligner.reconfigure(resolve_config(next, index_k, index_s));
    }
    installed_cs = demand.cs;
    installed_md = demand.md;
    installed_cigar = demand.need_cigar;
  }

  Alignment map(const std::string& read, const MapRequest& request,
                std::uint32_t read_name_hash) {
    Alignment result;
    bool drop_secondaries = false;
    {
      std::shared_lock<SharedMutex> lock(request_mutex);
      drop_secondaries = suppress_secondary;
      if (demand_installed(effective(request))) {
        result = aligner.align(read, read_name_hash);
      } else {
        lock.unlock();
        std::unique_lock<SharedMutex> write(request_mutex);
        drop_secondaries = suppress_secondary;
        install_demand(effective(request));
        result = aligner.align(read, read_name_hash);
      }
    }
    annotate(result, false, drop_secondaries);
    return result;
  }
};

Aligner::Aligner(Index index, Config config) {
  if (!index.impl_ || !index.impl_->index || index.impl_->index->empty())
    throw std::invalid_argument("the index is empty; load or build one");
  if (config.preset.empty()) {
    config.preset = index.preset();
    if (!config.preset.empty() && !api_has_preset(config.preset))
      throw SettingError("the index was built for preset '" + config.preset +
                         "', which is on the command line only; name another {preset}");
  }
  check_reference(index, config);
  auto aligner = fa::cpu::api::LongReadAligner::from_shared_index(
      index.impl_->index, resolve_config(config, index.k(), index.s()));
  const bool no_secondary = config.best_n.value_or(1) == 0;
  // Read back from the engine, which resolved the occurrence cap against the index.
  Config in_force = config_in_force(aligner.config(), preset_of(config), no_secondary);
  impl_ = std::make_unique<Impl>(std::move(in_force), std::move(config), index,
                                 no_secondary, std::move(aligner));
}

Aligner::Aligner(
    const std::vector<std::pair<std::string, std::string>>& references,
    Config config)
    : Aligner(Index::build(references, checked(config)), config) {}

Aligner::~Aligner() = default;
Aligner::Aligner(Aligner&&) noexcept = default;
Aligner& Aligner::operator=(Aligner&&) noexcept = default;

Alignment Aligner::map(const std::string& read) const {
  return map(read, MapRequest{});
}
std::vector<Alignment> Aligner::map_batch(
    const std::vector<std::string>& reads) const {
  return map_batch(reads, MapRequest{}, nullptr);
}

Alignment Aligner::map(
    const std::string& read, const MapRequest& request) const {
  const std::uint32_t hash =
      request.name ? fa::cpu::lr::tie_name_hash(*request.name) : 0u;
  return impl_->map(read, request, hash);
}

std::vector<Alignment> Aligner::map_batch(
    const std::vector<std::string>& reads,
    const MapRequest& request,
    const std::vector<std::string>* names) const {
  std::vector<std::uint32_t> hashes;
  if (names != nullptr) {
    if (names->size() != reads.size()) {
      throw std::invalid_argument(
          "names must hold one name per read, " + std::to_string(reads.size()) +
          " here, got " + std::to_string(names->size()));
    }
    hashes.reserve(names->size());
    for (const std::string& name : *names) {
      hashes.push_back(fa::cpu::lr::tie_name_hash(name));
    }
  }
  const std::vector<std::uint32_t>* hash_ptr =
      names != nullptr ? &hashes : nullptr;
  std::vector<Alignment> results;
  bool drop_secondaries = false;
  {
    std::shared_lock<SharedMutex> lock(impl_->request_mutex);
    drop_secondaries = impl_->suppress_secondary;
    if (impl_->demand_installed(impl_->effective(request))) {
      results = impl_->aligner.align_batch(reads, hash_ptr);
    } else {
      lock.unlock();
      std::unique_lock<SharedMutex> write(impl_->request_mutex);
      drop_secondaries = impl_->suppress_secondary;
      impl_->install_demand(impl_->effective(request));
      results = impl_->aligner.align_batch(reads, hash_ptr);
    }
  }
  for (Alignment& result : results)
    impl_->annotate(result, false, drop_secondaries);
  return results;
}

std::string Aligner::paf(
    const std::string& name, const std::string& read,
    std::optional<bool> with_cigar, bool emit_secondary) const {
  validate_paf_query_name(name);
  bool use_cigar = false;
  bool allow_secondary = false;
  Alignment result;
  {
    std::shared_lock<SharedMutex> lock(impl_->request_mutex);
    const MapRequest configured{};
    if (impl_->demand_installed(impl_->effective(configured))) {
      use_cigar = impl_->paf_cigar(with_cigar);
      allow_secondary = emit_secondary && !impl_->suppress_secondary;
      result = impl_->aligner.align(read, fa::cpu::lr::tie_name_hash(name));
    } else {
      lock.unlock();
      std::unique_lock<SharedMutex> write(impl_->request_mutex);
      use_cigar = impl_->paf_cigar(with_cigar);
      allow_secondary = emit_secondary && !impl_->suppress_secondary;
      impl_->install_demand(impl_->effective(configured));
      result = impl_->aligner.align(read, fa::cpu::lr::tie_name_hash(name));
    }
  }
  if (!result.mapped()) return {};
  fa::cpu::io::FastxRecord record;
  record.name = name;
  record.seq = read;
  std::ostringstream output;
  fa::cpu::output::write_paf_record(
      output, record, result, impl_->reference_lengths, use_cigar);
  for (const auto& supplementary : result.supplementary) {
    if (!supplementary.mapped()) continue;
    fa::cpu::output::write_paf_record(
        output, record, supplementary, impl_->reference_lengths, use_cigar,
        fa::cpu::output::EmittedRole::Supplementary);
  }
  if (allow_secondary) {
    for (const auto& secondary : result.secondary) {
      if (!secondary.mapped()) continue;
      fa::cpu::output::write_paf_record(
          output, record, secondary, impl_->reference_lengths, use_cigar,
          fa::cpu::output::EmittedRole::Secondary);
      for (const auto& supplementary : secondary.supplementary) {
        if (!supplementary.mapped()) continue;
        fa::cpu::output::write_paf_record(
            output, record, supplementary, impl_->reference_lengths, use_cigar,
            fa::cpu::output::EmittedRole::SecondarySupplementary);
      }
    }
  }
  return output.str();
}

Config Aligner::config() const {
  std::shared_lock<SharedMutex> lock(impl_->request_mutex);
  return impl_->public_config;
}

void Aligner::reconfigure(Config config) {
  std::unique_lock<SharedMutex> lock(impl_->request_mutex);
  if (config.preset.empty()) config.preset = impl_->public_config.preset;
  impl_->aligner.reconfigure(resolve_config(config, impl_->index_k, impl_->index_s));
  impl_->suppress_secondary = config.best_n.value_or(1) == 0;
  impl_->public_config = config_in_force(impl_->aligner.config(), config.preset,
                                         impl_->suppress_secondary);
  impl_->requested_config = std::move(config);
  impl_->note_installed();
}

std::vector<std::string> Aligner::notes() const {
  std::shared_lock<SharedMutex> lock(impl_->request_mutex);
  const Config& typed = impl_->requested_config;
  const std::string& preset = impl_->public_config.preset;
  std::vector<std::string> notes;
  const auto say = [&](const std::string& note) {
    if (!note.empty()) notes.push_back(options::spell(note, options::Voice::Keyword));
  };
  // An index built for this preset has the k and s its builder chose.
  if (preset != impl_->index_preset && !typed.k && !typed.s)
    say(options::seeding_note(preset, impl_->index_k, impl_->index_s));
  if (typed.junc_bed && impl_->aligner.known_introns() == 0)
    say(options::no_junction_note(*typed.junc_bed));
  return notes;
}

std::vector<std::string> Aligner::reference_names() const {
  return impl_->aligner.chromosome_names();
}
std::vector<std::int64_t> Aligner::reference_lengths() const {
  return impl_->aligner.chromosome_lengths();
}

}  // namespace flashalign

/**** fastx ****/
// The public FASTA/FASTQ reader over io::FastxReader, and revcomp().

namespace flashalign {

struct FastxReader::Impl {
  std::string path;
  mutable std::mutex mutex;
  std::unique_ptr<fa::cpu::io::FastxReader> reader;
  bool is_closed = false;

  explicit Impl(const std::string& value) : path(value) {
    check_readable_file(path);
    if (const std::string kind = alignment_file(path); !kind.empty())
      throw std::runtime_error(path + " is a " + kind +
                               " file; convert it with samtools fastq");
    fa::cpu::api::check_reads_file(path);
    reader = std::make_unique<fa::cpu::io::FastxReader>(
        path, nullptr, /*keep_comment=*/true);
  }
};

FastxReader::FastxReader(const std::string& path)
    : impl_(std::make_unique<Impl>(path)) {}
FastxReader::~FastxReader() = default;
FastxReader::FastxReader(FastxReader&&) noexcept = default;
FastxReader& FastxReader::operator=(FastxReader&&) noexcept = default;

bool FastxReader::next(FastxRecord& out) {
  if (impl_ == nullptr) return false;
  std::lock_guard<std::mutex> lock(impl_->mutex);
  if (impl_->is_closed) {
    throw std::invalid_argument("the reader of " + impl_->path + " is closed");
  }
  if (!impl_->reader) return false;
  fa::cpu::io::FastxRecord rec;
  const bool got = impl_->reader->next(rec);
  if (!got) {
    impl_->reader.reset();
    return false;
  }
  out.name = std::move(rec.name);
  out.comment = std::move(rec.comment);
  out.seq = std::move(rec.seq);
  out.qual = std::move(rec.qual);
  return true;
}

void FastxReader::close() {
  if (impl_ == nullptr) return;
  std::lock_guard<std::mutex> lock(impl_->mutex);
  impl_->reader.reset();
  impl_->is_closed = true;
}

bool FastxReader::closed() const {
  if (impl_ == nullptr) return true;
  std::lock_guard<std::mutex> lock(impl_->mutex);
  return impl_->is_closed;
}

namespace {

// IUPAC complement with case kept and U -> A, as mappy; other characters are unchanged.
constexpr char complement_of(char base) {
  switch (base) {
    case 'A': return 'T';
    case 'B': return 'V';
    case 'C': return 'G';
    case 'D': return 'H';
    case 'G': return 'C';
    case 'H': return 'D';
    case 'K': return 'M';
    case 'M': return 'K';
    case 'N': return 'N';
    case 'R': return 'Y';
    case 'S': return 'S';
    case 'T': return 'A';
    case 'U': return 'A';
    case 'V': return 'B';
    case 'W': return 'W';
    case 'Y': return 'R';
    case 'a': return 't';
    case 'b': return 'v';
    case 'c': return 'g';
    case 'd': return 'h';
    case 'g': return 'c';
    case 'h': return 'd';
    case 'k': return 'm';
    case 'm': return 'k';
    case 'n': return 'n';
    case 'r': return 'y';
    case 's': return 's';
    case 't': return 'a';
    case 'u': return 'a';
    case 'v': return 'b';
    case 'w': return 'w';
    case 'y': return 'r';
    default: return base;
  }
}

}  // namespace

std::string revcomp(std::string_view seq) {
  std::string out;
  out.resize(seq.size());
  for (std::size_t i = 0; i < seq.size(); ++i)
    out[seq.size() - 1 - i] = complement_of(seq[i]);
  return out;
}

}  // namespace flashalign
