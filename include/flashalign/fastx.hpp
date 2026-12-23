#pragma once

#include <memory>
#include <string>

namespace flashalign {

/**
 * One FASTA/FASTQ record. `qual` is empty for FASTA. `comment` is the rest of the header
 * line after the name and the whitespace that follows it, as kseq.h splits it.
 */
struct FastxRecord {
  std::string name;
  std::string comment;
  std::string seq;
  std::string qual;
};

/**
 * Streaming FASTA/FASTQ reader, driving the CLI's reader. Reads plain, gzip and bgzf files
 * (multi-member gzip included) and "-" for stdin; refuses BAM, CRAM and SAM text. Sequences
 * are returned uppercased; names, comments and qualities as they are. Thread-safe.
 */
class FastxReader {
 public:
  /**
   * @throws std::filesystem::filesystem_error if the path cannot be opened
   * @throws std::runtime_error for a file that is neither FASTA nor FASTQ
   */
  explicit FastxReader(const std::string& path);
  ~FastxReader();
  FastxReader(FastxReader&&) noexcept;
  FastxReader& operator=(FastxReader&&) noexcept;
  FastxReader(const FastxReader&) = delete;
  FastxReader& operator=(const FastxReader&) = delete;

  /**
   * Reads the next record into `out`. Automatically closes the underlying handle at EOF.
   * @return true on success, false at end of file
   * @throws std::invalid_argument if called after close()
   * @throws std::runtime_error on a read error, truncated FASTQ or qual/seq length mismatch
   */
  bool next(FastxRecord& out);

  /** Closes the underlying file handle immediately (idempotent). */
  void close();

  /** Whether close() has been called. */
  bool closed() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace flashalign
