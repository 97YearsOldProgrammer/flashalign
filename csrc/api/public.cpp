// The public C++ API (include/flashalign/) over the internal façade, the public FASTA/FASTQ reader and revcomp().
#include <flashalign/aligner.hpp>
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
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <mutex>
#include <shared_mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <unordered_map>
#include <unordered_set>
#include <utility>

/**** public ****/
// The public C++ API (include/flashalign/) over the internal api::LongReadAligner.

namespace flashalign {
namespace {

fa::cpu::options::CsMode internal_cs(CsMode mode) {
  switch (mode) {
    case CsMode::Short: return fa::cpu::options::CsMode::Short;
    case CsMode::Long: return fa::cpu::options::CsMode::Long;
    case CsMode::None: break;
  }
  return fa::cpu::options::CsMode::None;
}

CsMode public_cs(fa::cpu::options::CsMode mode) {
  switch (mode) {
    case fa::cpu::options::CsMode::Short: return CsMode::Short;
    case fa::cpu::options::CsMode::Long: return CsMode::Long;
    case fa::cpu::options::CsMode::None: break;
  }
  return CsMode::None;
}

void throw_errno(int err, const std::string& message) {
  throw std::system_error(err, std::generic_category(), message);
}

void check_readable_file(const std::string& path, const std::string& context) {
  if (path == "-") return;
  struct stat st {};
  if (::stat(path.c_str(), &st) != 0)
    throw_errno(errno, context + ": " + path);
  if (S_ISDIR(st.st_mode))
    throw_errno(EISDIR, context + ": " + path);
  const int fd = ::open(path.c_str(), O_RDONLY);
  if (fd < 0)
    throw_errno(errno, context + ": " + path);
  ::close(fd);
}

// Refuses presets the public API does not support: overlap presets (need per-read self-contig
// exclusion).
void refuse_unsupported_preset(const std::string& preset) {
  if (fa::cpu::options::is_overlap_preset(preset)) {
    throw std::invalid_argument(
        "flashalign: preset '" + preset +
        "' is refused here: it maps reads against an index of the same reads "
        "and excludes each read's own contig; run 'flashalign align -x " +
        preset + "' instead");
  }
}

void validate_public_preset(const std::string& preset) {
  if (!fa::cpu::options::preset_is_valid(preset)) {
    throw std::invalid_argument(
        "flashalign: unknown preset: " + preset);
  }
  refuse_unsupported_preset(preset);
}

int parse_rna_strand_mode(const std::string& mode) {
  if (mode == "auto" || mode == "b") return 0;
  if (mode == "forward" || mode == "f") return 1;
  if (mode == "reverse" || mode == "r") return 2;
  if (mode == "none" || mode == "n") return 3;
  throw std::invalid_argument(
      "flashalign: rna_strand_mode expects 'auto'/'b', 'forward'/'f', "
      "'reverse'/'r' or 'none'/'n' (got '" + mode + "')");
}

std::string rna_strand_mode_name(int mode) {
  switch (mode) {
    case 0: return "auto";
    case 1: return "forward";
    case 2: return "reverse";
    case 3: return "none";
    default: return "auto";
  }
}

void validate_paf_query_name(const std::string& name) {
  if (name.empty()) {
    throw std::invalid_argument("flashalign: PAF query name must be non-empty");
  }
  for (const unsigned char ch : name) {
    if (ch <= ' ' || ch == 0x7f) {
      throw std::invalid_argument(
          "flashalign: PAF query name must not contain whitespace or control characters");
    }
  }
}

void validate_index_params(int k, int syncmer_s, int threads,
                           const std::string& preset) {
  if (k < 1 || k > fa::cpu::kFaixMaxK) {
    throw std::invalid_argument(
        "flashalign: k must be within [1," +
        std::to_string(fa::cpu::kFaixMaxK) + "] (got " + std::to_string(k) + ")");
  }
  if (syncmer_s < 1 || syncmer_s > k) {
    throw std::invalid_argument(
        "flashalign: syncmer_s must be within [1,k] (k=" + std::to_string(k) +
        ", got " + std::to_string(syncmer_s) + ")");
  }
  if (threads < 0) {
    throw std::invalid_argument(
        "flashalign: threads must be >= 0 (got " + std::to_string(threads) + ")");
  }
  if (!preset.empty()) {
    validate_public_preset(preset);
  }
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

fa::cpu::options::ResolvedOptions resolve_config(
    const Config& source, int index_k = -1, int index_s = -1) {
  validate_public_preset(source.preset);
  if (source.threads < 0) {
    throw std::invalid_argument(
        "flashalign: threads must be >= 0 (got " +
        std::to_string(source.threads) + ")");
  }
  const bool rna_mode = fa::cpu::options::is_rna_preset(source.preset);

  fa::cpu::options::ResolveRequest request;
  request.preset = source.preset;
  if (index_k > 0 && index_s > 0) {
    request.index.has_index = true;
    request.index.k = index_k;
    request.index.syncmer_s = index_s;
  }
  // Always forward explicit k/syncmer_s so the resolver rejects contradictions with an index.
  if (source.k) request.user.k = *source.k;
  if (source.syncmer_s) request.user.syncmer_s = *source.syncmer_s;
  request.user.num_threads =
      source.threads > 0
          ? source.threads
          : fa::cpu::threading::default_thread_count();
  request.user.enable_full_read_cigar = source.full_read_cigar;

  // Placement
  if (source.dp_max_gap) request.user.dp_max_gap = *source.dp_max_gap;
  if (source.dp_bw) request.user.dp_bw = *source.dp_bw;
  if (source.dp_bw_long) request.user.dp_bw_long = *source.dp_bw_long;
  if (source.min_chain_score) request.user.min_chain_score = *source.min_chain_score;
  if (source.pri_ratio) request.user.pri_ratio = *source.pri_ratio;
  if (source.best_n) {
    if (*source.best_n < 0 || *source.best_n == std::numeric_limits<int>::max()) {
      throw std::invalid_argument(
          "flashalign: best_n must be >= 0 (got " +
          std::to_string(*source.best_n) + ")");
    }
    if (*source.best_n > 0) {
      if (rna_mode)
        request.user.rna_max_loci = *source.best_n + 1;
      else
        request.user.dna_secondary_max = *source.best_n;
    }
  }
  if (source.min_support) request.user.min_support = *source.min_support;
  if (source.max_vote_occ) {
    if (*source.max_vote_occ < 0) {
      throw std::invalid_argument(
          "flashalign: max_vote_occ must be >= 0 (got " +
          std::to_string(*source.max_vote_occ) + ")");
    }
    if (*source.max_vote_occ == 0) {
      request.user.occ_policy = std::string("off");
    } else {
      request.user.occ_policy = std::string("fixed");
      request.user.primary_occ_cap = *source.max_vote_occ;
    }
  }
  if (source.vote_ratio) request.user.dna_vote_admission_ratio = *source.vote_ratio;
  if (source.max_chain_occ) request.user.dna_pool_gate_occ = *source.max_chain_occ;
  if (source.q_occ_frac) request.user.query_occ_frac = *source.q_occ_frac;
  if (source.occ_dist) request.user.occ_dist = *source.occ_dist;
  if (source.max_query_seeds)
    request.user.max_query_seeds_per_strand = *source.max_query_seeds;
  if (source.query_tiles) request.user.query_tiles = *source.query_tiles;
  if (source.vote_diag_bin_width)
    request.user.vote_diag_bin_width = *source.vote_diag_bin_width;
  if (source.vote_diag_slope_den)
    request.user.vote_diag_slope_den = *source.vote_diag_slope_den;
  if (source.vote_diag_width_max)
    request.user.vote_diag_width_max = *source.vote_diag_width_max;
  if (source.max_cands) request.user.max_cands = *source.max_cands;

  // Alignment (reject negative/invalid RNA DP values before resolver clamps them for CLI compat)
  if (rna_mode) {
    if (source.dp_match && (*source.dp_match < 1 || *source.dp_match > 127))
      throw std::invalid_argument("RNA match score (-A) must be within [1,127]");
    if (source.dp_mismatch && (*source.dp_mismatch < 1 || *source.dp_mismatch > 127))
      throw std::invalid_argument("RNA mismatch penalty (-B) must be within [1,127]");
    if (source.dp_score_n && *source.dp_score_n < 0)
      throw std::invalid_argument("RNA --score-N must be >= 0");
    if (source.dp_gap_open1 && *source.dp_gap_open1 <= 0)
      throw std::invalid_argument("RNA -O1 must be > 0");
    if (source.dp_gap_extend1 && *source.dp_gap_extend1 <= 0)
      throw std::invalid_argument("RNA -E1 must be > 0");
    if (source.dp_gap_open2 && *source.dp_gap_open2 < 0)
      throw std::invalid_argument("RNA -O2 must be >= 0");
    if (source.dp_gap_extend2 && *source.dp_gap_extend2 != 0)
      throw std::invalid_argument("the splice presets require E2 to be 0");
  }
  if (source.dp_match) request.user.dp_match = *source.dp_match;
  if (source.dp_mismatch) request.user.dp_mismatch = *source.dp_mismatch;
  if (source.dp_score_n) request.user.dp_ambi = *source.dp_score_n;
  if (source.dp_gap_open1) request.user.dp_gap_open1 = *source.dp_gap_open1;
  if (source.dp_gap_extend1) request.user.dp_gap_extend1 = *source.dp_gap_extend1;
  if (source.dp_gap_open2) request.user.dp_gap_open2 = *source.dp_gap_open2;
  if (source.dp_gap_extend2) request.user.dp_gap_extend2 = *source.dp_gap_extend2;
  if (source.dp_zdrop) request.user.dp_tail_zdrop = *source.dp_zdrop;
  if (source.dp_zdrop_inv) {
    if (!source.dp_zdrop) {
      throw std::invalid_argument(
          "flashalign: dp_zdrop_inv needs dp_zdrop, as -z INT1,INT2 does");
    }
    if (*source.dp_zdrop_inv < 0) {
      throw std::invalid_argument(
          "flashalign: dp_zdrop_inv must be >= 0 (got " +
          std::to_string(*source.dp_zdrop_inv) + ")");
    }
    if (*source.dp_zdrop < *source.dp_zdrop_inv) {
      throw std::invalid_argument(
          "flashalign: dp_zdrop (" + std::to_string(*source.dp_zdrop) +
          ") is less than dp_zdrop_inv (" +
          std::to_string(*source.dp_zdrop_inv) +
          "); lower dp_zdrop_inv too, or leave it unset to follow dp_zdrop");
    }
    request.user.dp_inversion_zdrop = *source.dp_zdrop_inv;
  }
  if (source.dp_end_bonus) request.user.dp_tail_end_bonus = *source.dp_end_bonus;
  if (source.dp_min_score) request.user.dp_min_dp_max = *source.dp_min_score;

  // Splice (forwarded unconditionally so the resolver rejects splice options on DNA presets)
  if (source.rna_max_intron) request.user.rna_max_intron = *source.rna_max_intron;
  if (source.rna_strand_mode) {
    if (!rna_mode) {
      throw std::invalid_argument(
          "flashalign: rna_strand_mode (-u) is valid only with an RNA preset");
    }
    request.user.rna_strand = parse_rna_strand_mode(*source.rna_strand_mode);
  }
  if (source.rna_junction_bed && !source.rna_junction_bed->empty())
    request.user.rna_junction_bed = *source.rna_junction_bed;
  if (source.rna_junction_bonus)
    request.user.rna_junction_bonus = *source.rna_junction_bonus;
  if (source.vote_seed_spacing)
    request.user.rna_vote_seed_spacing = *source.vote_seed_spacing;

  // Output content
  request.user.cs = internal_cs(source.cs);
  request.user.emit_md = source.emit_md;
  request.user.emit_eqx = source.emit_eqx;

  fa::cpu::options::ResolvedOptions config =
      fa::cpu::options::resolve_options(request).resolved();
  if (config.is_rna() && !config.rna()->junction_bed.empty()) {
    check_readable_file(config.rna()->junction_bed,
                        "flashalign: cannot open RNA junction BED");
  }
  return config;
}

Config to_public_config(const fa::cpu::options::ResolvedOptions& source,
                        std::string preset, bool best_n_zero) {
  const auto& mapping = source.long_read();
  const auto* rna = source.rna();
  Config config;
  config.preset = std::move(preset);
  config.k = source.index.k;
  config.syncmer_s = source.index.syncmer_s;
  config.threads = source.common.num_threads;
  config.full_read_cigar = source.common.enable_full_read_cigar;

  // Placement
  config.dp_max_gap = mapping.cigar_dp_max_gap;
  // On a splice preset -G sets both -r values; leave unset where they still follow it so
  // editing rna_max_intron on a copy keeps updating both bands.
  if (!(rna && mapping.cigar_dp_bw == rna->max_intron))
    config.dp_bw = mapping.cigar_dp_bw;
  if (!(rna && mapping.cigar_dp_bw_long == rna->max_intron))
    config.dp_bw_long = mapping.cigar_dp_bw_long;
  if (!rna) config.min_chain_score = mapping.min_chain_score;
  config.pri_ratio = rna ? rna->rival_pri_ratio : mapping.pri_ratio;
  config.best_n =
      best_n_zero ? 0 : (rna ? rna->rival_realize_max : mapping.secondary_max);
  config.min_support = source.common.min_support;

  fa::cpu::lr::LongOccPolicyConfig occ_cfg;
  occ_cfg.policy = mapping.long_occ_policy;
  occ_cfg.primary_occ_cap = mapping.long_primary_occ_cap;
  occ_cfg.platform_occ_cap = mapping.long_occ_cap;
  config.max_vote_occ = fa::cpu::lr::effective_long_primary_occ_cap(occ_cfg);

  if (!rna) {
    config.vote_ratio = mapping.vote_admission_ratio;
    const int pool_occ =
        fa::cpu::lr::dna_chain_occ_thresholds(mapping).pool_gate_occ;
    config.max_chain_occ = pool_occ <= 0 ? 0 : pool_occ;
  }
  config.q_occ_frac = mapping.query_occ_frac;
  config.occ_dist = mapping.occ_dist;
  if (!rna) {
    config.max_query_seeds = source.common.max_query_seeds_per_strand;
    config.query_tiles = mapping.query_tiles;
  }
  config.vote_diag_bin_width = mapping.vote_diag_bin_width;
  if (!rna) {
    config.vote_diag_slope_den = mapping.vote_diag_slope_den;
    config.vote_diag_width_max = mapping.vote_diag_width_max;
    config.max_cands = fa::cpu::lr::dna_chain_max_candidates(mapping);
  }

  // Alignment (DNA gap-fill row; splice/asm single row)
  config.dp_match = rna ? mapping.cigar_dp_match : mapping.fill_dp_match;
  config.dp_mismatch =
      rna ? mapping.cigar_dp_mismatch : mapping.fill_dp_mismatch;
  config.dp_score_n = rna ? mapping.cigar_dp_ambi : mapping.fill_dp_ambi;
  config.dp_gap_open1 =
      rna ? mapping.cigar_dp_gap_open1 : mapping.fill_dp_gap_open1;
  config.dp_gap_extend1 =
      rna ? mapping.cigar_dp_gap_extend1 : mapping.fill_dp_gap_extend1;
  config.dp_gap_open2 =
      rna ? mapping.cigar_dp_gap_open2 : mapping.fill_dp_gap_open2;
  config.dp_gap_extend2 =
      rna ? mapping.cigar_dp_gap_extend2 : mapping.fill_dp_gap_extend2;
  config.dp_zdrop =
      rna ? mapping.cigar_dp_tail_zdrop : mapping.fill_dp_tail_zdrop;
  config.dp_zdrop_inv = rna ? rna->splice_inversion_zdrop
                            : mapping.fill_dp_inversion_zdrop;
  config.dp_end_bonus = mapping.cigar_dp_tail_end_bonus;
  config.dp_min_score = mapping.cigar_dp_min_dp_max;

  // Splice
  if (rna) {
    config.rna_max_intron = rna->max_intron;
    config.rna_strand_mode = rna_strand_mode_name(rna->strand_mode);
    if (!rna->junction_bed.empty()) config.rna_junction_bed = rna->junction_bed;
    config.rna_junction_bonus = rna->splice_junction_bonus;
    config.vote_seed_spacing = rna->vote_seed_spacing;
  }

  // Output content
  config.cs = public_cs(source.common.cs);
  config.emit_md = source.common.emit_md;
  config.emit_eqx = source.common.emit_eqx;
  return config;
}

}  // namespace

std::pair<int, int> preset_seeding(const std::string& preset) {
  validate_public_preset(preset);
  const fa::cpu::options::PresetSeeding seeding =
      fa::cpu::options::resolve_preset_seeding(preset);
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
  check_readable_file(path, "flashalign: cannot load index");
  fa::cpu::FaixLoadStatus status;
  auto index =
      std::make_shared<fa::cpu::SeedIndex>(
          fa::cpu::load_seed_index(path, &status));
  if (index->empty()) {
    throw std::runtime_error(
        "flashalign: cannot load index " + path + ": " +
        fa::cpu::faix_load_error_message(status));
  }
  return Index(std::make_shared<Impl>(std::move(index)));
}

Index Index::build(
    const std::vector<std::pair<std::string, std::string>>& references,
    int k, int syncmer_s, int threads, const std::string& preset) {
  validate_index_params(k, syncmer_s, threads, preset);

  std::unordered_set<std::string> seen;
  seen.reserve(references.size());
  std::vector<std::size_t> order;
  order.reserve(references.size());
  for (std::size_t i = 0; i < references.size(); ++i) {
    if (references[i].second.empty()) continue;
    if (references[i].first.empty()) {
      throw std::invalid_argument(
          "flashalign: reference contig name must be non-empty");
    }
    if (!seen.insert(references[i].first).second) {
      throw std::invalid_argument(
          "flashalign: duplicate reference contig name: " +
          references[i].first);
    }
    order.push_back(i);
  }
  if (order.empty()) {
    throw std::invalid_argument(
        "flashalign: reference has no non-empty sequences");
  }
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
  fa::cpu::FaixBuildConfig config;
  config.k = k;
  config.syncmer_s = syncmer_s;
  config.preset = preset;
  config.build_threads =
      threads > 0 ? threads : fa::cpu::threading::default_thread_count();
  fa::cpu::FaixBuildStatus build_status;
  auto index = std::make_shared<fa::cpu::SeedIndex>(
      fa::cpu::build_seed_index(encoded, config, &build_status));
  if (index->empty()) {
    throw std::runtime_error("flashalign: failed to build the index: " +
                             fa::cpu::faix_build_error_message(build_status));
  }
  if (!index->set_reference_payload(std::move(names), encoded)) {
    throw std::runtime_error(
        "flashalign: failed to attach the reference to the index");
  }
  return Index(std::make_shared<Impl>(std::move(index)));
}

Index Index::build_from_fasta(
    const std::string& path, int k, int syncmer_s, int threads,
    const std::string& preset) {
  validate_index_params(k, syncmer_s, threads, preset);
  check_readable_file(path, "flashalign: cannot open reference FASTA");
  if (fa::cpu::api::reference_kind(path) == fa::cpu::api::ReferenceKind::Index) {
    throw std::runtime_error(
        "flashalign: " + path + " is already a FlashAlign index; load it "
        "rather than build one from it");
  }
  if (fa::cpu::io::path_is_bam(path) || fa::cpu::io::path_is_cram(path) ||
      is_sam_text_file(path)) {
    throw std::runtime_error(
        "flashalign: reference must be FASTA/FASTQ, not BAM/CRAM/SAM: " + path);
  }
  fa::cpu::io::FastxReader reader(path);
  fa::cpu::io::FastxRecord record;
  std::vector<std::pair<std::string, std::string>> references;
  while (reader.next(record)) {
    if (record.seq.empty()) continue;
    references.emplace_back(std::move(record.name), std::move(record.seq));
  }
  if (references.empty()) {
    throw std::runtime_error(
        "flashalign: reference FASTA has no sequences: " + path);
  }
  return build(references, k, syncmer_s, threads, preset);
}

bool Index::is_index_file(const std::string& path) {
  if (path.empty() || path == "-") return false;
  return fa::cpu::api::LongReadAligner::probe_index_header(path).is_index;
}

void Index::save(const std::string& path) const {
  if (path.empty()) {
    throw std::invalid_argument("flashalign: index save path must be non-empty");
  }
  errno = 0;
  if (!impl_->index->save(path)) {
    const int err = errno != 0 ? errno : EIO;
    throw_errno(err, "flashalign: failed to save seed index: " + path);
  }
}
int Index::k() const { return impl_->index->k(); }
int Index::syncmer_s() const { return impl_->index->build_syncmer_s(); }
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
    throw std::logic_error(
        "flashalign: this index embeds no reference sequence (built with "
        "--idx-no-seq); rebuild it without --idx-no-seq to read sequence from it");
  }
  const std::vector<std::string>& names = impl_->index->chromosome_names();
  const auto found = std::find(names.begin(), names.end(), name);
  if (found == names.end()) {
    throw std::out_of_range(
        "flashalign: unknown reference name: " + name);
  }
  const std::size_t which =
      static_cast<std::size_t>(found - names.begin());
  {
    std::lock_guard<std::mutex> lock(impl_->reference_mutex);
    if (!impl_->reference_unpacked) {
      if (!impl_->index->reference_chromosomes_u8(impl_->reference, 0)) {
        throw std::logic_error(
            "flashalign: failed to unpack the index's embedded reference");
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

struct Aligner::Impl {
  // Resolved post-index configuration reported by config(), unaffected by per-call MapRequest.
  Config public_config;
  // The caller's Config. Per-call cs/MD re-resolves from it only when full_read_cigar flips.
  Config requested_config;
  int index_k = -1;
  int index_s = -1;
  bool suppress_secondary = false;
  fa::cpu::api::LongReadAligner aligner;
  std::unordered_map<std::string, std::int64_t> reference_lengths;
  mutable std::shared_mutex request_mutex;
  CsMode installed_cs = CsMode::None;
  bool installed_md = false;
  bool installed_cigar = true;

  struct Demand {
    CsMode cs;
    bool md;
    bool need_cigar;
  };

  Impl(Config public_view, Config requested, int k, int s,
       bool no_secondary, fa::cpu::api::LongReadAligner value)
      : public_config(std::move(public_view)),
        requested_config(std::move(requested)),
        index_k(k),
        index_s(s),
        suppress_secondary(no_secondary),
        aligner(std::move(value)) {
    const auto names = aligner.chromosome_names();
    const auto lengths = aligner.chromosome_lengths();
    for (std::size_t i = 0; i < names.size() && i < lengths.size(); ++i)
      reference_lengths.emplace(names[i], lengths[i]);
    installed_cs = public_config.cs;
    installed_md = public_config.emit_md;
    installed_cigar = public_config.full_read_cigar;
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

  // Caller holds request_mutex, shared or exclusive.
  Demand effective(const MapRequest& request) const {
    const CsMode cs = request.cs.value_or(requested_config.cs);
    const bool md = request.md.value_or(requested_config.emit_md);
    const bool need_cigar =
        requested_config.full_read_cigar || cs != CsMode::None || md;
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
      aligner.update_cigar_replay(internal_cs(demand.cs), demand.md);
    } else {
      Config next = requested_config;
      next.cs = demand.cs;
      next.emit_md = demand.md;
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
      std::shared_lock<std::shared_mutex> lock(request_mutex);
      drop_secondaries = suppress_secondary;
      if (demand_installed(effective(request))) {
        result = aligner.align(read, read_name_hash);
      } else {
        lock.unlock();
        std::unique_lock<std::shared_mutex> write(request_mutex);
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
    throw std::invalid_argument("flashalign: Aligner requires a non-empty index");
  const int index_k = index.impl_->index->k();
  const int index_s = index.impl_->index->build_syncmer_s();
  const bool best_n_zero = config.best_n.has_value() && *config.best_n == 0;
  auto resolved = resolve_config(config, index_k, index_s);
  auto aligner = fa::cpu::api::LongReadAligner::from_shared_index(
      index.impl_->index, resolved);
  // Read back from engine so max_vote_occ / max_chain_occ reflect post-index resolution.
  const auto post_index = aligner.config();
  impl_ = std::make_unique<Impl>(
      to_public_config(post_index, config.preset, best_n_zero),
      std::move(config), index_k, index_s, best_n_zero, std::move(aligner));
}

Aligner::Aligner(
    const std::vector<std::pair<std::string, std::string>>& references,
    Config config) {
  auto resolved = resolve_config(config);
  Index index = Index::build(references, resolved.index.k,
                             resolved.index.syncmer_s,
                             resolved.common.num_threads, config.preset);
  const int index_k = index.k();
  const int index_s = index.syncmer_s();
  const bool best_n_zero = config.best_n.has_value() && *config.best_n == 0;
  auto aligner = fa::cpu::api::LongReadAligner::from_shared_index(
      index.impl_->index, resolved);
  const auto post_index = aligner.config();
  impl_ = std::make_unique<Impl>(
      to_public_config(post_index, config.preset, best_n_zero),
      std::move(config), index_k, index_s, best_n_zero, std::move(aligner));
}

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
          "flashalign: names length (" + std::to_string(names->size()) +
          ") must match seqs length (" + std::to_string(reads.size()) + ")");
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
    std::shared_lock<std::shared_mutex> lock(impl_->request_mutex);
    drop_secondaries = impl_->suppress_secondary;
    if (impl_->demand_installed(impl_->effective(request))) {
      results = impl_->aligner.align_batch(reads, hash_ptr);
    } else {
      lock.unlock();
      std::unique_lock<std::shared_mutex> write(impl_->request_mutex);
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
    std::shared_lock<std::shared_mutex> lock(impl_->request_mutex);
    const bool configured_cigar = impl_->public_config.full_read_cigar;
    if (with_cigar.has_value() && *with_cigar != configured_cigar) {
      if (*with_cigar) {
        throw std::invalid_argument(
            "flashalign: paf(cigar=True) requires Config(full_read_cigar=True)");
      }
      throw std::invalid_argument(
          "flashalign: paf(cigar=False) requires Config(full_read_cigar=False); "
          "omit cigar= to follow Config.full_read_cigar");
    }
    use_cigar = configured_cigar;
    allow_secondary = emit_secondary && !impl_->suppress_secondary;
    const MapRequest empty_req{};
    if (impl_->demand_installed(impl_->effective(empty_req))) {
      result = impl_->aligner.align(read, fa::cpu::lr::tie_name_hash(name));
    } else {
      lock.unlock();
      std::unique_lock<std::shared_mutex> write(impl_->request_mutex);
      const bool cur_cigar = impl_->public_config.full_read_cigar;
      if (with_cigar.has_value() && *with_cigar != cur_cigar) {
        throw std::invalid_argument(
            "flashalign: paf() cigar flag does not match Config.full_read_cigar");
      }
      use_cigar = cur_cigar;
      allow_secondary = emit_secondary && !impl_->suppress_secondary;
      impl_->install_demand(impl_->effective(empty_req));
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
  std::shared_lock<std::shared_mutex> lock(impl_->request_mutex);
  return impl_->public_config;
}

void Aligner::reconfigure(Config config) {
  std::unique_lock<std::shared_mutex> lock(impl_->request_mutex);
  const int index_k = impl_->aligner.config().index.k;
  const int index_s = impl_->aligner.get_index_syncmer_s();
  const bool best_n_zero = config.best_n.has_value() && *config.best_n == 0;
  auto resolved = resolve_config(config, index_k, index_s);
  impl_->aligner.reconfigure(resolved);
  const auto post_index = impl_->aligner.config();
  impl_->requested_config = std::move(config);
  impl_->index_k = index_k;
  impl_->index_s = index_s;
  impl_->suppress_secondary = best_n_zero;
  impl_->public_config =
      to_public_config(post_index, impl_->requested_config.preset, best_n_zero);
  impl_->installed_cs = impl_->public_config.cs;
  impl_->installed_md = impl_->public_config.emit_md;
  impl_->installed_cigar = impl_->public_config.full_read_cigar;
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
    check_readable_file(path, "flashalign: failed to open FASTA/FASTQ");
    if (fa::cpu::io::path_is_bam(path)) {
      throw std::runtime_error(
          "flashalign: fastx_read does not read BAM files: " + path);
    }
    if (fa::cpu::io::path_is_cram(path)) {
      throw std::runtime_error(
          "flashalign: fastx_read does not read CRAM files: " + path);
    }
    if (is_sam_text_file(path)) {
      throw std::runtime_error(
          "flashalign: fastx_read does not read SAM text files: " + path);
    }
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
    throw std::invalid_argument("flashalign: I/O operation on closed FastxReader");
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
