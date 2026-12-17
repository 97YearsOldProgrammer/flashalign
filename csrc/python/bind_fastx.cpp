#include "bindings.h"

#include <flashalign/fastx.hpp>

#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/string.h>

#include <filesystem>
#include <memory>
#include <string>
#include <utility>

namespace nb = nanobind;

namespace {

// The iterator fastx_read() returns; supports `with` context management and close().
struct PyFastxReader {
  std::unique_ptr<flashalign::FastxReader> reader;
  bool read_comment = false;
};

} // namespace

void bind_fastx(nb::module_& module) {
  nb::class_<PyFastxReader>(
      module, "FastxReader",
      "A thread-safe context-managed iterator over one FASTA/FASTQ file.\n"
      "\n"
      "Made by fastx_read(); yields (name, seq, qual) tuples, or\n"
      "(name, seq, qual, comment) with read_comment=True. Reads plain, gzip\n"
      "and bgzf files (multi-member gzip included) and '-' for stdin;\n"
      "refuses BAM, CRAM and SAM text. Sequences are uppercased.")
      .def(
          "__iter__", [](nb::object self) { return self; },
          nb::sig("def __iter__(self) -> FastxReader"),
          "The reader is its own iterator.")
      .def(
          "__enter__", [](nb::object self) { return self; },
          nb::sig("def __enter__(self) -> FastxReader"),
          "Enter a `with` block; closes the file on exit.")
      .def(
          "__exit__",
          [](PyFastxReader& self, nb::object, nb::object, nb::object) {
            nb::gil_scoped_release release;
            if (self.reader) self.reader->close();
          },
          nb::arg("exc_type") = nb::none(), nb::arg("exc_val") = nb::none(),
          nb::arg("exc_tb") = nb::none(),
          "Close the underlying file on exiting a `with` block.")
      .def(
          "close",
          [](PyFastxReader& self) {
            nb::gil_scoped_release release;
            if (self.reader) self.reader->close();
          },
          "Close the underlying file handle immediately (idempotent).")
      .def_prop_ro(
          "closed",
          [](const PyFastxReader& self) {
            return !self.reader || self.reader->closed();
          },
          "True once close() has been called.")
      .def(
          "__next__",
          [](PyFastxReader& self) {
            flashalign::FastxRecord record;
            bool more = false;
            {
              nb::gil_scoped_release release;
              more = self.reader && self.reader->next(record);
            }
            if (!more)
              throw nb::stop_iteration();
            nb::object qual =
                record.qual.empty() ? nb::none() : nb::cast(record.qual);
            if (!self.read_comment)
              return nb::make_tuple(record.name, record.seq, qual);
            nb::object comment =
                record.comment.empty() ? nb::none() : nb::cast(record.comment);
            return nb::make_tuple(record.name, record.seq, qual, comment);
          },
          nb::sig("def __next__(self) -> "
                  "tuple[str, str, str | None] | "
                  "tuple[str, str, str | None, str | None]"),
          "The next record, or StopIteration at end of file.\n"
          "\n"
          "The GIL is released around each read. `qual` is None for FASTA,\n"
          "and `comment` is None when the header carries none.");

  module.def(
      "fastx_read",
      [](const std::filesystem::path& path, bool read_comment) {
        PyFastxReader reader;
        reader.read_comment = read_comment;
        {
          nb::gil_scoped_release release;
          reader.reader =
              std::make_unique<flashalign::FastxReader>(path.string());
        }
        return reader;
      },
      nb::arg("path"), nb::arg("read_comment") = false,
      "Iterate one FASTA/FASTQ file: (name, seq, qual) per record.\n"
      "\n"
      "    with fa.fastx_read('reads.fq.gz') as reader:\n"
      "        for name, seq, qual in reader:\n"
      "            ...\n"
      "\n"
      "`qual` is None for FASTA. read_comment=True yields four-tuples\n"
      "(name, seq, qual, comment). Plain, gzip and bgzf are read, and\n"
      "path='-' reads stdin; BAM, CRAM and SAM text raise RuntimeError.\n"
      "Unopenable paths raise FileNotFoundError / OSError.");
}
