#pragma once

#include "alignment.hpp"
#include "config.hpp"
#include "index.hpp"

#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace flashalign {

/**
 * Per-call options for map() and map_batch(). Unset cs/md fields keep the configured values;
 * `name` (when set on map()) seeds equal-score tie-breaking as the CLI's query name does.
 */
struct MapRequest {
  std::optional<CsMode> cs;          ///< empty: Config::cs
  std::optional<bool> md;            ///< empty: Config::emit_md
  std::optional<std::string> name;   ///< optional query name for CLI-identical tie-breaking
};

/**
 * Maps reads against one reference, in the manner of mappy's Aligner.
 *
 * Thread safety: map(), map_batch(), paf(), config(), reference_names() and
 * reference_lengths() may be called concurrently on one Aligner. reconfigure(), and a map
 * call whose cs/MD differs from the installed one, take an exclusive lock; a concurrent map
 * then runs under either configuration.
 */
class Aligner {
 public:
  /**
   * Aligner over a loaded or built index. Explicit k/syncmer_s in `config` must match the
   * index's seeding; unset fields inherit it.
   * @throws std::invalid_argument for an empty index, unknown/refused preset, or rejected Config
   * @throws std::system_error if rna_junction_bed cannot be opened
   */
  Aligner(Index index, Config config = {});
  /**
   * Builds an index over `references` ({name, sequence} pairs; empty sequences are skipped,
   * duplicate or empty names are refused) with the Config's k and s (the preset's by default),
   * then an aligner over it.
   * @throws std::invalid_argument as the constructor above
   */
  Aligner(
      const std::vector<std::pair<std::string, std::string>>& references,
      Config config = {});
  ~Aligner();
  Aligner(Aligner&&) noexcept;
  Aligner& operator=(Aligner&&) noexcept;
  Aligner(const Aligner&) = delete;
  Aligner& operator=(const Aligner&) = delete;

  /** Maps one read. Check Alignment::mapped(). */
  Alignment map(const std::string& read) const;
  /** Maps reads in parallel on Config::threads threads; one result per read, in order. */
  std::vector<Alignment> map_batch(
      const std::vector<std::string>& reads) const;
  /** map() with per-call cs/MD/name options. */
  Alignment map(const std::string& read, const MapRequest& request) const;
  /** map_batch() with one cs/MD request and optional per-read names for the whole batch. */
  std::vector<Alignment> map_batch(
      const std::vector<std::string>& reads,
      const MapRequest& request,
      const std::vector<std::string>* names = nullptr) const;
  /**
   * The PAF lines the CLI writes for one read: the primary, its supplementary segments, and
   * optionally secondary hypotheses (`emit_secondary`). `with_cigar` defaults to
   * Config::full_read_cigar and must not contradict it when specified explicitly.
   * @return newline-terminated PAF lines, or "" for an unmapped read
   */
  std::string paf(
      const std::string& name, const std::string& read,
      std::optional<bool> with_cigar = std::nullopt,
      bool emit_secondary = false) const;
  /**
   * The resolved configuration. Passed back to reconfigure() it maps identically.
   */
  Config config() const;
  /**
   * Installs a new configuration; explicit k/syncmer_s must match the index's.
   * @throws std::invalid_argument when the option resolver rejects `config`
   * @throws std::system_error if rna_junction_bed cannot be opened
   */
  void reconfigure(Config config);
  /** Reference sequence names, in index order. */
  std::vector<std::string> reference_names() const;
  /** Reference sequence lengths, in reference_names() order. */
  std::vector<std::int64_t> reference_lengths() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace flashalign
