#include "bindings.h"

#include <flashalign/index.hpp>
#include <flashalign/sequence.hpp>
#include <flashalign/version.hpp>

#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>

#include <exception>
#include <stdexcept>
#include <string>
#include <system_error>

namespace nb = nanobind;

namespace {

// Maps std::system_error errno codes to OSError subclasses (FileNotFoundError,
// IsADirectoryError, PermissionError, ...), std::out_of_range to KeyError, and
// legacy "failed to open" runtime errors to FileNotFoundError.
void translate_exception(const std::exception_ptr& error, void*) {
  try {
    std::rethrow_exception(error);
  } catch (const std::system_error& e) {
    if (e.code().category() == std::generic_category() ||
        e.code().category() == std::system_category()) {
      PyObject* args = Py_BuildValue("(is)", e.code().value(), e.what());
      if (args != nullptr) {
        PyErr_SetObject(PyExc_OSError, args);
        Py_DECREF(args);
        return;
      }
    }
    throw;
  } catch (const std::out_of_range& e) {
    PyErr_SetString(PyExc_KeyError, e.what());
  } catch (const std::runtime_error& e) {
    const std::string message = e.what();
    if (message.rfind("failed to open", 0) == 0 ||
        message.find("No such file") != std::string::npos) {
      PyErr_SetString(PyExc_FileNotFoundError, message.c_str());
      return;
    }
    throw;
  }
}

} // namespace

NB_MODULE(_flashalign, module) {
  module.doc() =
      "FlashAlign's compiled extension. Import `flashalign` instead: the "
      "package re-exports every name defined here.";
  module.attr("__version__") = std::string(flashalign::version);

  bind_config(module);
  bind_alignment(module);
  bind_index(module);
  bind_aligner(module);
  bind_fastx(module);

  module.def("revcomp", &flashalign::revcomp, nb::arg("seq"),
             "Reverse complement, as mappy's revcomp().\n"
             "\n"
             "IUPAC codes are complemented (R<->Y, K<->M, B<->V, D<->H; S, W\n"
             "and N map to themselves), case is kept, U becomes A, and any\n"
             "other character is kept as is, in reversed position.");

  module.def(
      "preset_seeding",
      [](const std::string& preset) {
        return flashalign::preset_seeding(preset);
      },
      nb::arg("preset"),
      "The (k, syncmer_s) a preset builds its index with.\n"
      "\n"
      "    fa.Index.build_from_fasta('ref.fa', *fa.preset_seeding('lr:hq'))\n"
      "\n"
      "Mapping always uses the index's own seeding, so an index built with\n"
      "Index.build_from_fasta for a preset other than 'lr' needs this pair.\n"
      "Raises ValueError for an unknown or unsupported preset.");

  nb::register_exception_translator(translate_exception);
}
