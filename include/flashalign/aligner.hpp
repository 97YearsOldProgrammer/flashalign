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
 * What one map() or map_batch() call asks for. An unset cs or MD keeps the configured value, and
 * either one brings base-level alignment for this call. `name`, on map(), breaks ties between
 * equal scores as the command line's read name does.
 */
struct MapRequest {
  std::optional<CsMode> cs;          ///< unset: Config::cs
  std::optional<bool> MD;            ///< unset: Config::MD
  std::optional<std::string> name;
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
   * An aligner over a loaded or built index. An empty preset takes the one the index records,
   * else "lr". A k or s that is set must be the index's.
   * @throws std::invalid_argument for an empty index or a refused setting, with the reason
   * @throws std::filesystem::filesystem_error if junc_bed cannot be opened
   */
  Aligner(Index index, Config config = {});
  /** Index::build() over {name, sequence} pairs, then an aligner over it. */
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
  /** Maps reads on Config::threads threads; one result per read, in order. */
  std::vector<Alignment> map_batch(
      const std::vector<std::string>& reads) const;
  /** map() with a request for this call. */
  Alignment map(const std::string& read, const MapRequest& request) const;
  /** map_batch() with one request for the batch, whose name is not read, and a name per read. */
  std::vector<Alignment> map_batch(
      const std::vector<std::string>& reads,
      const MapRequest& request,
      const std::vector<std::string>* names = nullptr) const;
  /**
   * The PAF lines the command line writes for one read: the primary, its supplementary segments
   * and, with `emit_secondary`, the secondary ones (--secondary=yes). The cg:Z tag is written
   * when there is a CIGAR; `with_cigar` false leaves it out.
   * @return newline-terminated PAF lines, or "" for an unmapped read
   * @throws std::invalid_argument for `with_cigar` true under Config::cigar false
   */
  std::string paf(
      const std::string& name, const std::string& read,
      std::optional<bool> with_cigar = std::nullopt,
      bool emit_secondary = false) const;
  /**
   * The settings in force, each with its value; one the aligner does not read is unset. Passed
   * back to reconfigure() it maps identically.
   */
  Config config() const;
  /**
   * Replaces every setting. An empty preset keeps the one in force, and a k or s that is set must
   * be the index's.
   * @throws as the constructor; the aligner then stays as it was
   */
  void reconfigure(Config config);
  /**
   * What was asked for and does not happen, a sentence each: an index built for another preset
   * keeps its own k and s, and a junc_bed may hold no junction. The command line prints them.
   */
  std::vector<std::string> notes() const;
  /** Reference sequence names, in index order. */
  std::vector<std::string> reference_names() const;
  /** Reference sequence lengths, in reference_names() order. */
  std::vector<std::int64_t> reference_lengths() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace flashalign
