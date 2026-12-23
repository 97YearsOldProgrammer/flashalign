// Shared declarations for the nanobind module. The bindings use only the public API
// (<flashalign/*.hpp>) and only change representation: Python values become settings and
// sequences, CIGARs become mappy's (length, op) tuples and each record tree is flattened into the
// command line's record order.
#pragma once

#include <nanobind/nanobind.h>

#include <flashalign/alignment.hpp>
#include <flashalign/config.hpp>

#include <optional>
#include <string>
#include <utility>
#include <vector>

// One record as Aligner.map() returns it: a node of the Alignment tree, plus whether it is a
// supplementary segment of the record before it.
struct Hit {
  flashalign::Alignment record;
  bool supplementary = false;
};

// The primary, then its supplementary segments; empty for an unmapped read. Secondary
// hypotheses stay on the primary Hit.
std::vector<Hit> flatten_hits(flashalign::Alignment record);

// flashalign.Config: what the user set and, on an aligner, the value of every setting in force.
struct PyConfig {
  flashalign::Config typed;
  std::optional<flashalign::Config> in_force;
};

// Each reader below throws a TypeError or ValueError that names the argument, says what it takes
// and shows what it got.

// Sets the setting `name` of `config`; None unsets it.
void set_setting(flashalign::Config& config, const std::string& name, nanobind::handle value);
// Gives `config` the setting `name` of `from`, which has it.
void copy_setting(flashalign::Config& config, const std::string& name,
                  const flashalign::Config& from);
std::optional<flashalign::CsMode> read_cs(nanobind::handle value);
std::optional<bool> read_flag(const char* name, nanobind::handle value);
std::string read_text(const char* name, nanobind::handle value);
// The bases of one sequence, for the function `where`.
std::string read_sequence(const char* where, nanobind::handle value);
// The path a str or os.PathLike spells, or nullopt for any other object.
std::optional<std::string> read_path(nanobind::handle value);
// The sequences of a {name: sequence} mapping or of (name, sequence) pairs.
std::vector<std::pair<std::string, std::string>> read_references(nanobind::handle value);
// `value` as a message shows it: itself when short, else its type.
std::string shown(nanobind::handle value);

// "k: int | None = None, ..." for every setting but the preset, or for the ones an index is built by.
std::string settings_signature(bool of_an_index = false);

void bind_alignment(nanobind::module_& module);
void bind_aligner(nanobind::module_& module);
void bind_config(nanobind::module_& module);
void bind_fastx(nanobind::module_& module);
void bind_index(nanobind::module_& module);
