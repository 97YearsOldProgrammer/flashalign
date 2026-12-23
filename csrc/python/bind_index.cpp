#include "bindings.h"

#include <flashalign/index.hpp>

#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace nb = nanobind;

std::string read_sequence(const char* where, nb::handle value) {
  if (!nb::isinstance<nb::str>(value)) {
    std::string text = std::string(where) + " takes a sequence as a str, got " + shown(value);
    if (PyBytes_Check(value.ptr()) || PyByteArray_Check(value.ptr()))
      text += "; decode it first, as seq.decode()";
    else if (!value.is_none() && nb::hasattr(value, "__len__"))
      text += "; convert it first, as str(seq)";
    throw nb::type_error(text.c_str());
  }
  // Any character that is not ASCII comes out as bytes that are no letters.
  const nb::object utf8 =
      nb::steal(PyUnicode_AsEncodedString(value.ptr(), "utf-8", "surrogatepass"));
  if (!utf8.is_valid()) throw nb::python_error();
  char* bytes = nullptr;
  Py_ssize_t size = 0;
  if (PyBytes_AsStringAndSize(utf8.ptr(), &bytes, &size) != 0) throw nb::python_error();
  const auto letter = [](unsigned char c) { return static_cast<unsigned>((c | 32) - 'a') < 26u; };
  const char* const stray = std::find_if_not(bytes, bytes + size, letter);
  if (stray != bytes + size) {
    // Before it stand letters alone, a byte each.
    const Py_ssize_t at = stray - bytes;
    const std::size_t length = nb::len(value);
    throw std::invalid_argument(
        std::string(where) + " takes the letters of one sequence, got " +
        (length <= 40 ? shown(value) : "a str of " + std::to_string(length)) + " with " +
        nb::cast<std::string>(nb::repr(value[at])) + " at position " + std::to_string(at));
  }
  return std::string(bytes, static_cast<std::size_t>(size));
}

std::vector<std::pair<std::string, std::string>> read_references(nb::handle value) {
  const auto refuse = [&](nb::handle got) {
    throw nb::type_error(("a reference is a FASTA or .faix file, an Index, {name: sequence} or "
                          "(name, sequence) pairs, got " + shown(got)).c_str());
  };
  nb::object pairs = nb::borrow(value);
  if (nb::hasattr(value, "items"))
    pairs = value.attr("items")();
  else if (nb::isinstance<nb::bytes>(value) || !nb::hasattr(value, "__iter__"))
    refuse(value);
  std::vector<std::pair<std::string, std::string>> out;
  for (nb::handle pair : pairs) {
    if ((!nb::isinstance<nb::tuple>(pair) && !nb::isinstance<nb::list>(pair)) ||
        nb::len(pair) != 2)
      refuse(pair);
    out.emplace_back(read_text("the name of a reference sequence", pair[0]),
                     read_sequence("a reference", pair[1]));
  }
  return out;
}

void bind_index(nb::module_& module) {
  nb::class_<flashalign::Index> index(
      module, "Index",
      "A seed index, with its reference in it.\n"
      "\n"
      "    idx = fa.Index.load('ref.faix')             # from flashalign index, or save()\n"
      "    idx = fa.Index.build('ref.fa', 'lr:hq')\n"
      "\n"
      "Aligner('ref.fa') builds one by itself. Building it apart is for saving it, or for\n"
      "sharing it between aligners, which costs no memory.");
  const std::string build =
      "def build(target: str | os.PathLike | collections.abc.Mapping[str, str] | "
      "collections.abc.Iterable[tuple[str, str]], preset: str | None = None, *, " +
      settings_signature(/*of_an_index=*/true) + ") -> Index";
  index
      .def_static(
          "load",
          [](const std::filesystem::path& path) {
            return flashalign::Index::load(path.string());
          },
          nb::arg("path"), nb::call_guard<nb::gil_scoped_release>(),
          "Loads a .faix file.")
      .def_static(
          "build",
          [](nb::args args, nb::kwargs keywords) {
            if (args.size() > 2 || (args.size() > 0 && keywords.contains("target")) ||
                (args.size() > 1 && keywords.contains("preset")))
              throw nb::type_error("Index.build() takes the reference and the preset by position, "
                                   "and k, s and threads by name, as Index.build('ref.fa', 'lr', "
                                   "k=15, s=5)");
            flashalign::Config config;
            for (auto [key, value] : keywords) {
              const std::string name = nb::cast<std::string>(key);
              if (name == "target") continue;
              set_setting(config, name, value);
              if (name != "preset" && name != "k" && name != "s" && name != "threads")
                throw nb::type_error(("Index.build() takes a preset, k, s and threads; " + name +
                                      " is a setting of Aligner").c_str());
            }
            if (args.size() > 1) set_setting(config, "preset", args[1]);
            const nb::object target = args.size() > 0              ? nb::object(args[0])
                                      : keywords.contains("target") ? nb::object(keywords["target"])
                                                                    : nb::none();
            if (const std::optional<std::string> path = read_path(target)) {
              nb::gil_scoped_release release;
              return flashalign::Index::build(*path, config);
            }
            const auto references = read_references(target);
            nb::gil_scoped_release release;
            return flashalign::Index::build(references, config);
          },
          nb::sig(build.c_str()),
          "Builds an index of a FASTA file, plain or gzip'd ('-' for stdin), or of sequences\n"
          "as {name: sequence} or (name, sequence) pairs.\n"
          "\n"
          "The preset, 'lr' when left out, gives k and s, and the index records it. Sequences\n"
          "are kept in the order of their names, and empty ones are skipped.")
      .def_static(
          "build_from_fasta",
          [](nb::args, nb::kwargs) {
            throw nb::attribute_error("Index.build_from_fasta is now Index.build, which takes a "
                                      "preset in place of its k and s: "
                                      "Index.build('ref.fa', 'lr:hq')");
          },
          nb::sig("def build_from_fasta(*args, **kwargs) -> typing.NoReturn"),
          "Now Index.build().")
      .def_static(
          "is_index_file",
          [](const std::filesystem::path& path) {
            return flashalign::Index::is_index_file(path.string());
          },
          nb::arg("path"), nb::call_guard<nb::gil_scoped_release>(),
          "Whether a file is a .faix index, by its content. False for one that cannot be opened.")
      .def(
          "save",
          [](const flashalign::Index& self, const std::filesystem::path& path) {
            self.save(path.string());
          },
          nb::arg("path"), nb::call_guard<nb::gil_scoped_release>(),
          "Writes the index to a .faix file, which flashalign align reads too.")
      .def(
          "seq",
          [](const flashalign::Index& self, const std::string& name, std::int64_t start,
             std::int64_t end) -> std::optional<std::string> {
            try {
              return self.sequence(name, start, end);
            } catch (const std::out_of_range&) {
              return std::nullopt;
            }
          },
          nb::arg("name"), nb::arg("start") = 0, nb::arg("end") = -1,
          nb::call_guard<nb::gil_scoped_release>(),
          "A slice of a reference sequence, or None when none has that name.\n"
          "\n"
          "In upper case, with N for every base but A, C, G and T. end=-1 is the end of the\n"
          "sequence, and a range past it is cut, as mappy's Aligner.seq() does.")
      .def_prop_ro("k", &flashalign::Index::k, "Seed length.")
      .def_prop_ro("s", &flashalign::Index::s, "Syncmer size.")
      .def_prop_ro("has_reference", &flashalign::Index::has_reference,
                   "Whether it holds the reference, which a CIGAR and the splice presets need.")
      .def_prop_ro("memory_mb", &flashalign::Index::memory_megabytes,
                   "Memory it takes, in megabytes.")
      .def_prop_ro("total_bp", &flashalign::Index::total_bases, "Bases of the reference.")
      .def_prop_ro("preset", &flashalign::Index::preset,
                   "The preset it was built for, or '' when it records none.")
      .def_prop_ro("seq_names", &flashalign::Index::reference_names,
                   "Names of the reference sequences, sorted.")
      .def_prop_ro("seq_lengths", &flashalign::Index::reference_lengths,
                   "Their lengths, in the same order.")
      .def_prop_ro(
          "n_seq",
          [](const flashalign::Index& self) {
            return self.reference_names().size();
          },
          "Number of reference sequences.")
      .def(
          "__repr__",
          [](const flashalign::Index& self) {
            std::string out = "<flashalign.Index k=" + std::to_string(self.k()) +
                              " s=" + std::to_string(self.s()) + " n_seq=" +
                              std::to_string(self.reference_names().size()) +
                              " total_bp=" + std::to_string(self.total_bases());
            const std::string preset = self.preset();
            if (!preset.empty())
              out += " preset=" + preset;
            return out + ">";
          },
          "k and s, the number of sequences, their bases and the preset.");
}
