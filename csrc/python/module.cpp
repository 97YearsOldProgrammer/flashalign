#include "bindings.h"

#include <flashalign/config.hpp>
#include <flashalign/sequence.hpp>
#include <flashalign/version.hpp>

#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>

#include <exception>
#include <filesystem>
#include <string>

namespace nb = nanobind;

namespace {

// A file that cannot be opened or written, as Python raises it: OSError(errno, reason, path),
// which picks FileNotFoundError, IsADirectoryError or PermissionError.
void translate_file_error(const std::exception_ptr& error, void*) {
  try {
    std::rethrow_exception(error);
  } catch (const std::filesystem::filesystem_error& e) {
    PyObject* args = Py_BuildValue("(isN)", e.code().value(), e.code().message().c_str(),
                                   PyUnicode_DecodeFSDefault(e.path1().c_str()));
    if (args == nullptr) return;
    PyErr_SetObject(PyExc_OSError, args);
    Py_DECREF(args);
  }
}

}  // namespace

NB_MODULE(_flashalign, module) {
  module.doc() =
      "FlashAlign's compiled extension. Import `flashalign` instead: the "
      "package re-exports every name defined here.";
  module.attr("__version__") = std::string(flashalign::version);
  // The classes and functions belong to the package, which is where users find them and what an
  // error names; the module takes its own name back below.
  const nb::object own_name = module.attr("__name__");
  module.attr("__name__") = "flashalign";

  bind_config(module);
  bind_alignment(module);
  bind_index(module);
  bind_aligner(module);
  bind_fastx(module);

  module.def(
      "revcomp",
      [](nb::handle seq) { return flashalign::revcomp(read_text("seq", seq)); },
      nb::arg("seq").none(), nb::sig("def revcomp(seq: str) -> str"),
      "The reverse complement of a sequence.\n"
      "\n"
      "IUPAC codes are complemented, case is kept, U becomes A, and any other character stays\n"
      "as it is, as in mappy's revcomp().");

  module.def(
      "preset_seeding",
      [](nb::handle preset) {
        return flashalign::preset_seeding(read_text("preset", preset));
      },
      nb::arg("preset").none(), nb::sig("def preset_seeding(preset: str) -> tuple[int, int]"),
      "The k and s a preset builds its index with, as (k, s).");

  module.attr("__name__") = own_name;
  nb::register_exception_translator(translate_file_error);
}
