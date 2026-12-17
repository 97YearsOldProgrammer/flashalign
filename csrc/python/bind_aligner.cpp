#include "bindings.h"

#include <flashalign/aligner.hpp>
#include <flashalign/index.hpp>

#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace nb = nanobind;

// The public Aligner plus its Index, so Aligner.index can share the index with another
// Aligner.
struct PyAligner {
  flashalign::Index index;
  std::unique_ptr<flashalign::Aligner> aligner;
};

namespace {

flashalign::MapRequest make_request(const CsInput& cs,
                                    const std::optional<bool>& md,
                                    const std::optional<std::string>& name) {
  flashalign::MapRequest request;
  if (cs.has_value())
    request.cs = parse_cs_input(cs);
  if (md.has_value())
    request.md = *md;
  if (name.has_value())
    request.name = *name;
  return request;
}

bool is_path_like(nb::handle obj) {
  return nb::isinstance<nb::str>(obj) || nb::hasattr(obj, "__fspath__");
}

} // namespace

void bind_aligner(nb::module_& module) {
  nb::class_<PyAligner>(
      module, "Aligner",
      "An aligner over one reference, in the mappy manner.\n"
      "\n"
      "    a = fa.Aligner('ref.fa', preset='lr:hq')   # or 'ref.faix', Index, or {name: seq}\n"
      "    for h in a.map(read_seq):\n"
      "        print(h.ctg, h.r_st, h.r_en, h.strand, h.mapq, h.cigar_str)\n"
      "\n"
      "`target` is a path (str or os.PathLike), an Index, a {name: seq}\n"
      "mapping, or a [(name, seq), ...] sequence. A path is judged by its\n"
      "content: a .faix is loaded, anything else is indexed as FASTA using\n"
      "Config.k / Config.syncmer_s when set, else the preset's seeding.\n"
      "\n"
      "`preset` defaults to the preset the .faix records, or 'lr' when it\n"
      "records none. An explicit preset wins over the index's.\n"
      "\n"
      "`config` replaces the preset-derived configuration; a `config` and a\n"
      "`preset` that disagree raise ValueError. If `threads` is 0, FASTA or\n"
      "in-memory index building uses `config.threads`.\n"
      "\n"
      "map(), map_batch(), and paf() are thread-safe and release the GIL.")
      .def(
          "__init__",
          [](PyAligner* self, nb::object target,
             std::optional<std::string> preset, int threads,
             std::optional<flashalign::Config> config) {
            if (threads < 0) {
              throw std::invalid_argument(
                  "flashalign: threads must be >= 0 (got " +
                  std::to_string(threads) + ")");
            }
            if (preset && config && config->preset != *preset) {
              throw std::invalid_argument(
                  "flashalign: preset='" + *preset + "' and config.preset='" +
                  config->preset +
                  "' disagree; pass one or the other, not both");
            }
            const std::string build_preset = preset   ? *preset
                                             : config ? config->preset
                                                      : std::string("lr");
            const int build_threads =
                threads > 0 ? threads : (config ? config->threads : 0);

            std::optional<flashalign::Index> index;
            if (nb::isinstance<flashalign::Index>(target)) {
              index = nb::cast<flashalign::Index>(target);
            } else if (is_path_like(target)) {
              const std::filesystem::path path =
                  nb::cast<std::filesystem::path>(target);
              const std::string spelling = path.string();
              const bool is_faix = flashalign::Index::is_index_file(spelling);
              if (is_faix) {
                nb::gil_scoped_release release;
                index = flashalign::Index::load(spelling);
              } else {
                const auto seeding = flashalign::preset_seeding(build_preset);
                const int build_k =
                    (config && config->k) ? *config->k : seeding.first;
                const int build_s = (config && config->syncmer_s)
                                        ? *config->syncmer_s
                                        : seeding.second;
                nb::gil_scoped_release release;
                index = flashalign::Index::build_from_fasta(
                    spelling, build_k, build_s, build_threads, build_preset);
              }
            } else {
              std::vector<std::pair<std::string, std::string>> sequences;
              try {
                sequences = extract_named_sequences(target);
              } catch (const nb::python_error&) {
                throw nb::type_error(
                    "flashalign: target must be a path (str or os.PathLike), "
                    "an Index, a Mapping[str, str], or a "
                    "Sequence[tuple[str, str]]");
              }
              const auto seeding = flashalign::preset_seeding(build_preset);
              const int build_k =
                  (config && config->k) ? *config->k : seeding.first;
              const int build_s = (config && config->syncmer_s)
                                      ? *config->syncmer_s
                                      : seeding.second;
              nb::gil_scoped_release release;
              index = flashalign::Index::build(
                  sequences, build_k, build_s, build_threads, build_preset);
            }

            if (!config) {
              const std::string recorded = index->preset();
              flashalign::Config derived;
              derived.preset = preset            ? *preset
                               : recorded.empty() ? std::string("lr")
                                                  : recorded;
              derived.threads = threads;
              config = derived;
            }
            std::unique_ptr<flashalign::Aligner> aligner;
            {
              nb::gil_scoped_release release;
              aligner =
                  std::make_unique<flashalign::Aligner>(*index, *config);
            }
            new (self) PyAligner{std::move(*index), std::move(aligner)};
          },
          nb::arg("target"), nb::arg("preset") = nb::none(), nb::kw_only(),
          nb::arg("threads") = 0, nb::arg("config") = nb::none(),
          nb::sig("def __init__(self, target: str | os.PathLike | Index | "
                  "collections.abc.Mapping[str, str] | "
                  "collections.abc.Sequence[tuple[str, str]], "
                  "preset: str | None = None, *, threads: int = 0, "
                  "config: Config | None = None) -> None"),
          "Aligner(target, preset=None, *, threads=0, config=None)")
      .def(
          "map",
          [](const PyAligner& self, const std::string& seq,
             std::optional<std::string> name, CsInput cs,
             std::optional<bool> md) {
            const flashalign::MapRequest request = make_request(cs, md, name);
            flashalign::Alignment record;
            {
              nb::gil_scoped_release release;
              record = self.aligner->map(seq, request);
            }
            return flatten_hits(std::move(record));
          },
          nb::arg("seq"), nb::kw_only(), nb::arg("name") = nb::none(),
          nb::arg("cs").noconvert() = nb::none(),
          nb::arg("MD").noconvert() = nb::none(),
          "Align one read; returns [primary, *supplementary] or [] if unmapped.\n"
          "\n"
          "Pass `name` to seed equal-score tie-breaking identically to the CLI.\n"
          "Rival hypotheses stay on the primary's `.secondary` (unless best_n=0).\n"
          "cs and MD override Config.cs / Config.emit_md for this call.")
      .def(
          "map_batch",
          [](const PyAligner& self, const std::vector<std::string>& seqs,
             std::optional<std::vector<std::string>> names, CsInput cs,
             std::optional<bool> md) {
            const flashalign::MapRequest request =
                make_request(cs, md, std::nullopt);
            const std::vector<std::string>* names_ptr =
                names ? &*names : nullptr;
            std::vector<flashalign::Alignment> records;
            {
              nb::gil_scoped_release release;
              records = self.aligner->map_batch(seqs, request, names_ptr);
            }
            std::vector<std::vector<Hit>> out;
            out.reserve(records.size());
            for (flashalign::Alignment& record : records)
              out.push_back(flatten_hits(std::move(record)));
            return out;
          },
          nb::arg("seqs"), nb::kw_only(), nb::arg("names") = nb::none(),
          nb::arg("cs").noconvert() = nb::none(),
          nb::arg("MD").noconvert() = nb::none(),
          nb::sig("def map_batch(self, seqs: collections.abc.Sequence[str], *, "
                  "names: collections.abc.Sequence[str] | None = None, "
                  "cs: bool | str | None = None, "
                  "MD: bool | None = None) -> list[list[Hit]]"),
          "Align many reads on `threads` workers; one inner list per read.\n"
          "\n"
          "Pass `names` (same length as `seqs`) for CLI-identical tie-breaking.")
      .def(
          "paf",
          [](const PyAligner& self, const std::string& name,
             const std::string& seq, std::optional<bool> cigar,
             bool secondary) {
            nb::gil_scoped_release release;
            return self.aligner->paf(name, seq, cigar, secondary);
          },
          nb::arg("name"), nb::arg("seq"), nb::kw_only(),
          nb::arg("cigar") = nb::none(), nb::arg("secondary") = false,
          "The CLI's PAF record(s) for one read, newline-terminated ('' if unmapped).\n"
          "\n"
          "cigar=None follows Config.full_read_cigar (giving `flashalign align -c`\n"
          "output when True and plain map-only PAF when False); an explicit cigar\n"
          "that contradicts Config.full_read_cigar raises ValueError.\n"
          "secondary=True also emits secondary rows (as --secondary=yes).")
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
          "A slice of the reference, or None for an unknown contig.")
      .def(
          "reconfigure",
          [](PyAligner& self, const flashalign::Config& config) {
            nb::gil_scoped_release release;
            self.aligner->reconfigure(config);
          },
          nb::arg("config"),
          "Install a new configuration on this aligner.\n"
          "\n"
          "Explicit k or syncmer_s must match the index's; None inherits them.\n"
          "Thread-safe against concurrent map() calls.")
      .def_prop_ro(
          "seq_names",
          [](const PyAligner& self) { return self.aligner->reference_names(); },
          nb::call_guard<nb::gil_scoped_release>(),
          "Reference contig names, in index order.")
      .def_prop_ro(
          "seq_lengths",
          [](const PyAligner& self) {
            return self.aligner->reference_lengths();
          },
          nb::call_guard<nb::gil_scoped_release>(),
          "Reference contig lengths, in seq_names order.")
      .def_prop_ro(
          "n_seq",
          [](const PyAligner& self) {
            return self.aligner->reference_names().size();
          },
          nb::call_guard<nb::gil_scoped_release>(),
          "Number of reference contigs.")
      .def_prop_ro(
          "k", [](const PyAligner& self) { return self.index.k(); },
          "Seed k-mer length, which is always the index's.")
      .def_prop_ro(
          "s", [](const PyAligner& self) { return self.index.syncmer_s(); },
          "Closed-syncmer s, which is always the index's.")
      .def_prop_ro(
          "preset",
          [](const PyAligner& self) { return self.aligner->config().preset; },
          nb::call_guard<nb::gil_scoped_release>(),
          "The preset this aligner resolved its configuration from.")
      .def_prop_ro(
          "config",
          [](const PyAligner& self) { return self.aligner->config(); },
          nb::call_guard<nb::gil_scoped_release>(),
          "A copy of the resolved configuration in force.")
      .def_prop_ro(
          "index", [](const PyAligner& self) { return self.index; },
          "The reference-counted Index this aligner maps against.")
      .def(
          "__bool__", [](const PyAligner&) { return true; },
          "Always True: a failed construction raises instead of returning a "
          "falsy object.")
      .def(
          "__repr__",
          [](const PyAligner& self) {
            const flashalign::Config config = self.aligner->config();
            return "<flashalign.Aligner preset=" + config.preset +
                   " k=" + std::to_string(self.index.k()) +
                   " s=" + std::to_string(self.index.syncmer_s()) + " n_seq=" +
                   std::to_string(self.aligner->reference_names().size()) +
                   " threads=" + std::to_string(config.threads) + ">";
          },
          nb::call_guard<nb::gil_scoped_release>(),
          "The preset, seeding, contig count and thread count.");
}
