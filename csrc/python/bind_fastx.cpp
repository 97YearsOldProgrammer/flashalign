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
      "The records of one FASTA or FASTQ file, from fastx_read().\n"
      "\n"
      "An iterator that several threads may share, and a context manager that closes the file.")
      .def(
          "__iter__", [](nb::object self) { return self; },
          nb::sig("def __iter__(self) -> FastxReader"),
          "Itself.")
      .def(
          "__enter__", [](nb::object self) { return self; },
          nb::sig("def __enter__(self) -> FastxReader"),
          "Itself.")
      .def(
          "__exit__",
          [](PyFastxReader& self, nb::object, nb::object, nb::object) {
            nb::gil_scoped_release release;
            if (self.reader) self.reader->close();
          },
          nb::arg("exc_type") = nb::none(), nb::arg("exc_val") = nb::none(),
          nb::arg("exc_tb") = nb::none(),
          "Closes the file.")
      .def(
          "close",
          [](PyFastxReader& self) {
            nb::gil_scoped_release release;
            if (self.reader) self.reader->close();
          },
          "Closes the file. Reading on is then a ValueError.")
      .def_prop_ro(
          "closed",
          [](const PyFastxReader& self) {
            return !self.reader || self.reader->closed();
          },
          "Whether it was closed.")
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
          "The next record.");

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
      "Reads a FASTA or FASTQ file, plain or gzip'd, or '-' for stdin.\n"
      "\n"
      "    with fa.fastx_read('reads.fq.gz') as reader:\n"
      "        for name, seq, qual in reader:\n"
      "            ...\n"
      "\n"
      "qual is None for FASTA. read_comment=True adds the rest of the header line, or None, as\n"
      "a fourth value. Sequences are in upper case. A file that holds something else is refused.");
}
