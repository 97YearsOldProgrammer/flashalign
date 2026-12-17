// Shared declarations for the nanobind module. The bindings use only the public API
// (<flashalign/*.hpp>) and only change representation: CIGARs become mappy's (length, op)
// tuples and each record tree is flattened into the CLI's record order.
#pragma once

#include <nanobind/nanobind.h>

#include <flashalign/alignment.hpp>
#include <flashalign/config.hpp>

#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

// One record as Aligner.map() returns it: a node of the Alignment tree, plus whether it is a
// supplementary segment of the record before it.
struct Hit {
  flashalign::Alignment record;
  bool supplementary = false;
};

// Accepted Python values for cs: False/None/'none', True/'short', 'long'.
using CsInput = std::optional<std::variant<bool, std::string>>;

// The primary, then its supplementary segments; empty for an unmapped read. Secondary
// hypotheses stay on the primary Hit.
std::vector<Hit> flatten_hits(flashalign::Alignment record);

// Converts CsInput to CsMode; throws std::invalid_argument on an unrecognized string.
flashalign::CsMode parse_cs_input(const CsInput& value);

// "none", "short" or "long".
const char* cs_mode_name(flashalign::CsMode mode);

// Extracts [(name, seq), ...] from a Mapping[str, str] or Sequence[tuple[str, str]].
std::vector<std::pair<std::string, std::string>>
extract_named_sequences(nanobind::handle obj);

void bind_alignment(nanobind::module_& module);
void bind_aligner(nanobind::module_& module);
void bind_config(nanobind::module_& module);
void bind_fastx(nanobind::module_& module);
void bind_index(nanobind::module_& module);
