#include "bindings.h"

#include <flashalign/aligner.hpp>
#include <flashalign/index.hpp>

#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <algorithm>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace nb = nanobind;

// The public Aligner, its Index, so Aligner.index can share it with another Aligner, and its
// settings, given and in force.
struct PyAligner {
  flashalign::Index index;
  std::unique_ptr<flashalign::Aligner> aligner;
  PyConfig config;
  // Held over `config` and through a reconfigure(). Taken without the GIL, or a thread that holds
  // it could wait for the GIL of one that waits for it.
  std::mutex mutex;
};

namespace {

constexpr const char* kTarget =
    "str | os.PathLike | Index | collections.abc.Mapping[str, str] | "
    "collections.abc.Iterable[tuple[str, str]]";

// The settings of a call: a whole Config, when one is given, and single ones to put over it.
struct Given {
  std::optional<flashalign::Config> config;
  flashalign::Config single;
  std::vector<std::string> names;  // of `single`

  flashalign::Config over(flashalign::Config start) const {
    if (config) start = *config;
    for (const std::string& name : names) copy_setting(start, name, single);
    return start;
  }
};

Given read_given(const char* where, const nb::kwargs& keywords) {
  Given given;
  for (auto [key, value] : keywords) {
    const std::string name = nb::cast<std::string>(key);
    if (name == "target") continue;
    if (name != "config") {
      set_setting(given.single, name, value);
      given.names.push_back(name);
    } else if (nb::isinstance<PyConfig>(value)) {
      const PyConfig& config = nb::cast<const PyConfig&>(value);
      given.config = config.typed;
      // An aligner's Config has a preset, also when the index gave it.
      if (config.in_force) given.config->preset = config.in_force->preset;
    } else if (!value.is_none()) {
      throw nb::type_error((std::string(where) + ": config must be a Config, got " +
                            shown(value)).c_str());
    }
  }
  return given;
}

// The settings of an aligner now. The caller has released the GIL.
PyConfig settings_of(PyAligner& self) {
  const std::lock_guard<std::mutex> lock(self.mutex);
  return self.config;
}

flashalign::Index load_or_build(nb::handle target, flashalign::Config& typed) {
  if (nb::isinstance<flashalign::Index>(target)) return nb::cast<flashalign::Index>(target);
  const std::optional<std::string> path = read_path(target);
  if (path && flashalign::Index::is_index_file(*path)) {
    flashalign::check(typed);
    nb::gil_scoped_release release;
    return flashalign::Index::load(*path);
  }
  if (typed.preset.empty()) typed.preset = "lr";
  flashalign::check(typed);
  if (path) {
    nb::gil_scoped_release release;
    return flashalign::Index::build(*path, typed);
  }
  const auto references = read_references(target);
  nb::gil_scoped_release release;
  return flashalign::Index::build(references, typed);
}

// Raises an aligner's notes as warnings on the caller's line.
void warn(const std::vector<std::string>& notes) {
  for (const std::string& note : notes)
    if (PyErr_WarnEx(PyExc_UserWarning, note.c_str(), 1) < 0) throw nb::python_error();
}

flashalign::MapRequest read_request(nb::handle cs, nb::handle md) {
  flashalign::MapRequest request;
  request.cs = read_cs(cs);
  request.MD = read_flag("MD", md);
  return request;
}

}  // namespace

void bind_aligner(nb::module_& module) {
  nb::class_<PyAligner> aligner(
      module, "Aligner",
      "Maps reads against one reference.\n"
      "\n"
      "    a = fa.Aligner('ref.fa', 'lr:hq', threads=8, best_n=10)\n"
      "    for h in a.map(read):\n"
      "        print(h.ctg, h.r_st, h.r_en, h.strand, h.mapq, h.cigar_str)\n"
      "\n"
      "The reference is a FASTA file, an index (.faix), an Index, or sequences as\n"
      "{name: sequence} or (name, sequence) pairs. A file is told apart by its content.\n"
      "\n"
      "The preset names the read type: 'lr' (Nanopore), 'lr:hq' (PacBio HiFi), 'splice' and\n"
      "'splice:hq' (RNA, noisy and accurate), 'asm5', 'asm10', 'asm20' (assemblies). Left out,\n"
      "it is the one the index was built for, else 'lr'.\n"
      "\n"
      "Every other setting is a keyword, and help(fa.Config) lists them. One that cannot act is\n"
      "refused with the reason. `config` takes a whole Config; keywords go over it. A warning\n"
      "says when an index built for another preset keeps its own k and s.\n"
      "\n"
      "map(), map_batch() and paf() may run in several threads at once and release the GIL.");

  const std::string init = std::string("def __init__(self, target: ") + kTarget +
                           ", preset: str | None = None, *, config: Config | None = None, " +
                           settings_signature() + ") -> None";
  aligner
      .def(
          "__init__",
          [](PyAligner* self, nb::args args, nb::kwargs keywords) {
            if (args.size() > 2)
              throw nb::type_error("Aligner takes the reference and the preset by position and "
                                   "every setting by name, as Aligner('ref.fa', 'lr', k=15)");
            if ((args.size() > 0 && keywords.contains("target")) ||
                (args.size() > 1 && keywords.contains("preset")))
              throw nb::type_error("Aligner got the reference or the preset twice");
            if (args.size() > 1) keywords["preset"] = args[1];
            // Here None is a setting that was not given.
            Given given = read_given("Aligner", keywords);
            given.names.erase(std::remove_if(given.names.begin(), given.names.end(),
                                             [&](const std::string& name) {
                                               return keywords[name.c_str()].is_none();
                                             }),
                              given.names.end());
            flashalign::Config typed = given.over({});
            const nb::object target = args.size() > 0              ? nb::object(args[0])
                                      : keywords.contains("target") ? nb::object(keywords["target"])
                                                                    : nb::none();
            if (target.is_none())
              throw nb::type_error("Aligner needs a reference: a FASTA or .faix file, an Index, "
                                   "or {name: sequence}");
            flashalign::Index index = load_or_build(target, typed);
            std::unique_ptr<flashalign::Aligner> made;
            std::vector<std::string> notes;
            PyConfig config;
            {
              nb::gil_scoped_release release;
              made = std::make_unique<flashalign::Aligner>(index, typed);
              config = {std::move(typed), made->config()};
              notes = made->notes();
            }
            warn(notes);
            new (self) PyAligner{std::move(index), std::move(made), std::move(config)};
          },
          nb::sig(init.c_str()))
      .def(
          "map",
          [](const PyAligner& self, nb::handle seq, nb::handle name, nb::handle cs,
             nb::handle md) {
            const std::string read = read_sequence("map()", seq);
            flashalign::MapRequest request = read_request(cs, md);
            if (!name.is_none()) request.name = read_text("name", name);
            flashalign::Alignment record;
            {
              nb::gil_scoped_release release;
              record = self.aligner->map(read, request);
            }
            return flatten_hits(std::move(record));
          },
          nb::arg("seq").none(), nb::kw_only(), nb::arg("name") = nb::none(),
          nb::arg("cs") = nb::none(), nb::arg("MD") = nb::none(),
          nb::sig("def map(self, seq: str, *, name: str | None = None, "
                  "cs: bool | str | None = None, MD: bool | None = None) -> list[Hit]"),
          "Maps one read: [primary, *supplementary], or [] when it does not map.\n"
          "\n"
          "Secondary alignments are on the primary, as Hit.secondary. cs and MD go over the\n"
          "aligner's for this call. The read's name only breaks ties between equal scores, as\n"
          "it does on the command line.")
      .def(
          "map_batch",
          [](const PyAligner& self, nb::handle seqs, nb::handle names, nb::handle cs,
             nb::handle md) {
            const flashalign::MapRequest request = read_request(cs, md);
            if (nb::isinstance<nb::str>(seqs) || !nb::hasattr(seqs, "__iter__"))
              throw nb::type_error(("map_batch() takes a list of reads, got " + shown(seqs) +
                                    "; map() takes one read").c_str());
            std::vector<std::string> reads;
            for (nb::handle seq : seqs) reads.push_back(read_sequence("map_batch()", seq));
            std::vector<std::string> given;
            if (!names.is_none())
              for (nb::handle name : names) given.push_back(read_text("names", name));
            std::vector<flashalign::Alignment> records;
            {
              nb::gil_scoped_release release;
              records = self.aligner->map_batch(reads, request,
                                                names.is_none() ? nullptr : &given);
            }
            std::vector<std::vector<Hit>> out;
            out.reserve(records.size());
            for (flashalign::Alignment& record : records)
              out.push_back(flatten_hits(std::move(record)));
            return out;
          },
          nb::arg("seqs").none(), nb::kw_only(), nb::arg("names") = nb::none(),
          nb::arg("cs") = nb::none(), nb::arg("MD") = nb::none(),
          nb::sig("def map_batch(self, seqs: collections.abc.Iterable[str], *, "
                  "names: collections.abc.Iterable[str] | None = None, "
                  "cs: bool | str | None = None, "
                  "MD: bool | None = None) -> list[list[Hit]]"),
          "Maps many reads on the aligner's threads: what map() gives, for each in turn.")
      .def(
          "paf",
          [](const PyAligner& self, nb::handle name, nb::handle seq, nb::handle cigar,
             bool secondary) {
            const std::string id = read_text("name", name);
            const std::string read = read_sequence("paf()", seq);
            const std::optional<bool> with_cigar = read_flag("cigar", cigar);
            nb::gil_scoped_release release;
            return self.aligner->paf(id, read, with_cigar, secondary);
          },
          nb::arg("name").none(), nb::arg("seq").none(), nb::kw_only(),
          nb::arg("cigar") = nb::none(), nb::arg("secondary") = false,
          nb::sig("def paf(self, name: str, seq: str, *, cigar: bool | None = None, "
                  "secondary: bool = False) -> str"),
          "The PAF lines `flashalign align` writes for one read, or '' when it does not map.\n"
          "\n"
          "They are those of `align -c`, or of plain `align` under cigar=False on the aligner.\n"
          "cigar=False here only leaves the cg:Z tag out. secondary=True adds the secondary\n"
          "alignments, as --secondary=yes.")
      .def(
          "seq",
          [](const PyAligner& self, const std::string& name, std::int64_t start,
             std::int64_t end) -> std::optional<std::string> {
            nb::gil_scoped_release release;
            try {
              return self.index.sequence(name, start, end);
            } catch (const std::out_of_range&) {
              return std::nullopt;
            }
          },
          nb::arg("name"), nb::arg("start") = 0, nb::arg("end") = -1,
          "A slice of the reference, or None when no sequence has that name.")
      .def(
          "reconfigure",
          [](PyAligner& self, nb::args args, nb::kwargs keywords) {
            if (args.size() > 1 || (args.size() == 1 && keywords.contains("config")))
              throw nb::type_error("reconfigure() takes one Config and settings by name, as "
                                   "reconfigure(best_n=10)");
            if (args.size() == 1) keywords["config"] = args[0];
            const Given given = read_given("reconfigure()", keywords);
            std::vector<std::string> news;
            {
              nb::gil_scoped_release release;
              const std::lock_guard<std::mutex> lock(self.mutex);
              flashalign::Config typed = given.over(self.config.typed);
              flashalign::Config asked = typed;
              if (asked.preset.empty()) asked.preset = self.index.preset();
              if (asked.preset.empty()) asked.preset = "lr";
              const std::vector<std::string> said = self.aligner->notes();
              self.aligner->reconfigure(std::move(asked));
              self.config = {std::move(typed), self.aligner->config()};
              for (std::string& note : self.aligner->notes())
                if (std::find(said.begin(), said.end(), note) == said.end())
                  news.push_back(std::move(note));
            }
            warn(news);
          },
          nb::sig(("def reconfigure(self, config: Config | None = None, *, preset: str | None = "
                   "None, " + settings_signature() + ") -> None").c_str()),
          "Changes settings, keeping the others: reconfigure(best_n=10).\n"
          "\n"
          "None puts a setting back to the preset's value. A Config replaces them all. When a\n"
          "setting is refused the aligner stays as it was. k and s are the index's.")
      .def_prop_ro(
          "seq_names",
          [](const PyAligner& self) { return self.aligner->reference_names(); },
          nb::call_guard<nb::gil_scoped_release>(),
          "Names of the reference sequences, in the order of the index.")
      .def_prop_ro(
          "seq_lengths",
          [](const PyAligner& self) {
            return self.aligner->reference_lengths();
          },
          nb::call_guard<nb::gil_scoped_release>(),
          "Their lengths, in the same order.")
      .def_prop_ro(
          "n_seq",
          [](const PyAligner& self) {
            return self.aligner->reference_names().size();
          },
          nb::call_guard<nb::gil_scoped_release>(),
          "Number of reference sequences.")
      .def_prop_ro(
          "k", [](const PyAligner& self) { return self.index.k(); },
          "Seed length of the index.")
      .def_prop_ro(
          "s", [](const PyAligner& self) { return self.index.s(); },
          "Syncmer size of the index.")
      .def_prop_ro(
          "preset", [](PyAligner& self) { return settings_of(self).in_force->preset; },
          nb::call_guard<nb::gil_scoped_release>(),
          "The preset in force.")
      .def_prop_ro(
          "config", &settings_of, nb::call_guard<nb::gil_scoped_release>(),
          "The settings in force. repr() shows those that were given, print() all of them.")
      .def_prop_ro(
          "index", [](const PyAligner& self) { return self.index; },
          "The Index, which another Aligner can share.")
      .def(
          "__bool__", [](const PyAligner&) { return true; },
          "Always True: an aligner that cannot be made raises.")
      .def(
          "__repr__",
          [](PyAligner& self) {
            const flashalign::Config config = *settings_of(self).in_force;
            return "<flashalign.Aligner preset=" + config.preset +
                   " k=" + std::to_string(self.index.k()) +
                   " s=" + std::to_string(self.index.s()) + " n_seq=" +
                   std::to_string(self.aligner->reference_names().size()) +
                   " threads=" + std::to_string(config.threads.value_or(0)) + ">";
          },
          nb::call_guard<nb::gil_scoped_release>(),
          "The preset, k and s, the number of sequences and of threads.");
}
