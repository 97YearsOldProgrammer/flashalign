#include "bindings.h"

#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>

#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>

namespace nb = nanobind;
using flashalign::Config;
using flashalign::CsMode;
using flashalign::Setting;

namespace {

[[noreturn]] void wrong_type(const std::string& name, const char* takes, nb::handle value) {
  throw nb::type_error((name + " must be " + takes + ", got " + shown(value)).c_str());
}

int read_int(const std::string& name, const char* takes, nb::handle value) {
  if (PyBool_Check(value.ptr()) || !PyIndex_Check(value.ptr())) wrong_type(name, takes, value);
  const nb::object number = nb::steal(PyNumber_Index(value.ptr()));
  if (!number.is_valid()) throw nb::python_error();
  int overflow = 0;
  const long long got = PyLong_AsLongLongAndOverflow(number.ptr(), &overflow);
  if (overflow != 0 || got < std::numeric_limits<int>::min() ||
      got > std::numeric_limits<int>::max())
    throw std::invalid_argument(name + " is out of range, got " + shown(value));
  return static_cast<int>(got);
}

double read_number(const std::string& name, nb::handle value) {
  if (PyBool_Check(value.ptr()) || nb::isinstance<nb::str>(value) || !PyNumber_Check(value.ptr()))
    wrong_type(name, "a number", value);
  const double got = PyFloat_AsDouble(value.ptr());
  if (got == -1.0 && PyErr_Occurred()) {
    PyErr_Clear();
    wrong_type(name, "a number", value);
  }
  return got;
}

std::pair<int, int> read_pair(const std::string& name, nb::handle value) {
  constexpr const char* kTakes = "an integer or a pair of them, such as (4, 24)";
  if (!nb::isinstance<nb::tuple>(value) && !nb::isinstance<nb::list>(value)) {
    const int both = read_int(name, kTakes, value);
    return {both, both};
  }
  if (nb::len(value) != 2) wrong_type(name, kTakes, value);
  return {read_int(name, kTakes, value[0]), read_int(name, kTakes, value[1])};
}

// How Python writes a value: 5, 0.8, True, 'f', (4, 24).
nb::object as_python(int value) { return nb::cast(value); }
nb::object as_python(double value) { return nb::cast(value); }
nb::object as_python(bool value) { return nb::bool_(value); }
// A path may hold bytes that are not UTF-8, which Python carries as os.fsdecode() does.
nb::object as_python(const std::string& value) {
  return nb::steal(PyUnicode_DecodeFSDefaultAndSize(value.data(),
                                                    static_cast<Py_ssize_t>(value.size())));
}
nb::object as_python(const std::pair<int, int>& value) { return nb::cast(value); }
nb::object as_python(CsMode value) {
  if (value == CsMode::None) return nb::bool_(false);
  return nb::cast(value == CsMode::Long ? "long" : "short");
}

nb::object value_of(const Config& config, const Setting& setting) {
  return std::visit(
      [&](auto member) -> nb::object {
        const auto& value = config.*member;
        return value ? as_python(*value) : nb::none();
      },
      setting.member);
}

const char* python_type(const Setting& setting) {
  if (setting.name == "junc_bed") return "str | os.PathLike";
  return std::visit(
      [](auto member) {
        using Value = typename std::decay_t<
            decltype(std::declval<Config&>().*member)>::value_type;
        if constexpr (std::is_same_v<Value, int>) return "int";
        if constexpr (std::is_same_v<Value, double>) return "float";
        if constexpr (std::is_same_v<Value, bool>) return "bool";
        if constexpr (std::is_same_v<Value, CsMode>) return "bool | str";
        if constexpr (std::is_same_v<Value, std::pair<int, int>>) return "int | tuple[int, int]";
        return "str";
      },
      setting.member);
}

const Setting* find_setting(std::string_view name) {
  for (const Setting& row : flashalign::settings())
    if (row.name == name) return &row;
  return nullptr;
}

std::string repr(const PyConfig& self) {
  std::string out = "Config(";
  const std::string& preset = self.in_force ? self.in_force->preset : self.typed.preset;
  std::string separator;
  if (!preset.empty()) {
    out += "preset='" + preset + "'";
    separator = ", ";
  }
  for (const Setting& row : flashalign::settings()) {
    const nb::object value = value_of(self.typed, row);
    if (value.is_none()) continue;
    out += separator + std::string(row.name) + "=" + nb::cast<std::string>(nb::repr(value));
    separator = ", ";
  }
  return out + ")";
}

// Every setting in force, a line each; "set" marks the user's own.
std::string listing(const PyConfig& self) {
  if (!self.in_force) return repr(self);
  std::ostringstream out;
  const auto line = [&](std::string_view name, const std::string& value, bool set) {
    out << name << std::string(name.size() < 17 ? 17 - name.size() : 1, ' ') << value;
    if (set) out << std::string(value.size() < 12 ? 12 - value.size() : 1, ' ') << "set";
    out << '\n';
  };
  line("preset", self.in_force->preset, !self.typed.preset.empty());
  for (const Setting& row : flashalign::settings()) {
    const nb::object value = value_of(*self.in_force, row);
    if (value.is_none()) continue;
    line(row.name, nb::cast<std::string>(nb::str(value)),
         !value_of(self.typed, row).is_none());
  }
  std::string text = out.str();
  text.pop_back();
  return text;
}

bool same(const Config& a, const Config& b) {
  if (a.preset != b.preset) return false;
  for (const Setting& row : flashalign::settings()) {
    if (!std::visit([&](auto member) { return a.*member == b.*member; }, row.member))
      return false;
  }
  return true;
}

std::string class_doc() {
  std::ostringstream out;
  out << "The settings of an Aligner.\n"
         "\n"
         "    fa.Config('lr:hq', threads=8, best_n=10)\n"
         "\n"
         "Aligner() takes each of them directly, as Aligner('ref.fa', 'lr:hq', best_n=10);\n"
         "a Config carries one set to several aligners. A setting that is None or left out\n"
         "takes the preset's value. A Config does not change once made. Aligner.config is one\n"
         "that also holds the value of every setting in force, and print() lists them.\n"
         "\n"
         "    name             option          what it sets\n"
         "    preset           -x              Read type: 'lr', 'lr:hq', 'splice', 'splice:hq',\n"
         "                                     'asm5', 'asm10' or 'asm20'. Unset, it is the one\n"
         "                                     the index was built for, else 'lr'.\n";
  constexpr std::size_t kText = 37;
  for (const Setting& row : flashalign::settings()) {
    std::string line = "    " + std::string(row.name);
    line.resize(std::max<std::size_t>(line.size() + 1, 21), ' ');
    line += row.option;
    line.resize(std::max<std::size_t>(line.size() + 1, kText), ' ');
    std::istringstream words{std::string(row.about)};
    for (std::string word; words >> word;) {
      if (line.size() > kText && line.size() + 1 + word.size() > 90) {
        out << line << '\n';
        line = std::string(kText, ' ');
      }
      if (line.size() > kText) line += ' ';
      line += word;
    }
    out << line << '\n';
  }
  return out.str();
}

}  // namespace

std::string shown(nb::handle value) {
  const std::string text = nb::cast<std::string>(nb::repr(value));
  if (text.size() <= 40) return text;
  return "a " + nb::cast<std::string>(value.type().attr("__name__"));
}

std::optional<bool> read_flag(const char* name, nb::handle value) {
  if (value.is_none()) return std::nullopt;
  if (!PyBool_Check(value.ptr())) wrong_type(name, "True or False", value);
  return value.is(Py_True);
}

std::optional<CsMode> read_cs(nb::handle value) {
  if (value.is_none()) return std::nullopt;
  if (PyBool_Check(value.ptr())) return value.is(Py_True) ? CsMode::Short : CsMode::None;
  constexpr const char* kTakes = "True, False, 'short' or 'long'";
  if (!nb::isinstance<nb::str>(value)) wrong_type("cs", kTakes, value);
  const std::string form = nb::cast<std::string>(value);
  if (form == "short") return CsMode::Short;
  if (form == "long") return CsMode::Long;
  throw std::invalid_argument(std::string("cs must be ") + kTakes + ", got " + shown(value));
}

std::string read_text(const char* name, nb::handle value) {
  if (!nb::isinstance<nb::str>(value)) wrong_type(name, "a str", value);
  Py_ssize_t size = 0;
  const char* const text = PyUnicode_AsUTF8AndSize(value.ptr(), &size);
  if (text == nullptr) {
    PyErr_Clear();
    throw std::invalid_argument(std::string(name) + " has a character that cannot be written, got " +
                                shown(value));
  }
  return std::string(text, static_cast<std::size_t>(size));
}

std::optional<std::string> read_path(nb::handle value) {
  if (!nb::isinstance<nb::str>(value) && !nb::hasattr(value, "__fspath__")) return std::nullopt;
  const nb::object path = nb::steal(PyOS_FSPath(value.ptr()));
  if (!path.is_valid()) throw nb::python_error();
  if (!nb::isinstance<nb::str>(path)) return std::nullopt;
  const nb::object bytes = nb::steal(PyUnicode_EncodeFSDefault(path.ptr()));
  char* text = nullptr;
  // A null byte inside is refused, as open() does.
  if (!bytes.is_valid() || PyBytes_AsStringAndSize(bytes.ptr(), &text, nullptr) != 0)
    throw nb::python_error();
  return std::string(text);
}

void set_setting(Config& config, const std::string& name, nb::handle value) {
  if (name == "preset") {
    config.preset = value.is_none() ? "" : read_text("preset", value);
    return;
  }
  const Setting* row = find_setting(name);
  if (row == nullptr) throw nb::type_error(flashalign::unknown_setting(name).c_str());
  std::visit(
      [&](auto member) {
        auto& field = config.*member;
        using Value = typename std::decay_t<decltype(field)>::value_type;
        if (value.is_none())
          field.reset();
        else if constexpr (std::is_same_v<Value, int>)
          field = read_int(name, "an integer", value);
        else if constexpr (std::is_same_v<Value, double>)
          field = read_number(name, value);
        else if constexpr (std::is_same_v<Value, bool>)
          field = read_flag(name.c_str(), value);
        else if constexpr (std::is_same_v<Value, CsMode>)
          field = read_cs(value);
        else if constexpr (std::is_same_v<Value, std::pair<int, int>>)
          field = read_pair(name, value);
        else if (name == "junc_bed") {
          field = read_path(value);
          if (!field) wrong_type(name, "a path", value);
        } else
          field = read_text(name.c_str(), value);
      },
      row->member);
}

void copy_setting(Config& config, const std::string& name, const Config& from) {
  if (name == "preset")
    config.preset = from.preset;
  else
    std::visit([&](auto member) { config.*member = from.*member; }, find_setting(name)->member);
}

std::string settings_signature(bool of_an_index) {
  std::string out;
  for (const Setting& row : flashalign::settings()) {
    if (of_an_index && row.name != "k" && row.name != "s" && row.name != "threads") continue;
    out += std::string(out.empty() ? "" : ", ") + std::string(row.name) + ": " +
           python_type(row) + " | None = None";
  }
  return out;
}

void bind_config(nb::module_& module) {
  const std::string doc = class_doc();
  nb::class_<PyConfig> config(module, "Config", doc.c_str());

  const std::string signature =
      "def __init__(self, preset: str | None = None, *, " + settings_signature() + ") -> None";
  config.def(
      "__init__",
      [](PyConfig* self, nb::args args, nb::kwargs settings) {
        if (args.size() > 1)
          throw nb::type_error("Config takes the preset by position and every other setting by "
                               "name, as Config('lr', k=15)");
        Config typed;
        if (args.size() == 1) set_setting(typed, "preset", args[0]);
        for (auto [name, value] : settings) {
          const std::string key = nb::cast<std::string>(name);
          if (key == "preset" && args.size() == 1)
            throw nb::type_error("Config got the preset twice");
          set_setting(typed, key, value);
        }
        flashalign::check(typed);
        new (self) PyConfig{std::move(typed), std::nullopt};
      },
      nb::sig(signature.c_str()), "A wrong value is refused here, with the reason.");

  config.def_prop_ro(
      "preset",
      [](const PyConfig& self) -> nb::object {
        const std::string& preset = self.in_force ? self.in_force->preset : self.typed.preset;
        return preset.empty() ? nb::none() : nb::cast(preset);
      },
      nb::sig("def preset(self) -> str | None"), "The read type (-x).");
  for (const Setting& row : flashalign::settings()) {
    // What reads back is one form of what may be given.
    std::string type = python_type(row);
    if (row.name == "junc_bed") type = "str";
    if (type == "int | tuple[int, int]") type = "tuple[int, int]";
    const std::string sig =
        "def " + std::string(row.name) + "(self) -> " + type + " | None";
    const std::string about =
        std::string(row.about) + " (" + std::string(row.option) + ")";
    config.def_prop_ro(
        row.name.data(),
        [&row](const PyConfig& self) {
          return value_of(self.in_force ? *self.in_force : self.typed, row);
        },
        nb::sig(sig.c_str()), about.c_str());
  }

  config.def(
      "__getattr__",
      [](const PyConfig&, const std::string& name) -> nb::object {
        const std::string text = name.rfind("_", 0) == 0
                                     ? "'Config' object has no attribute '" + name + "'"
                                     : flashalign::unknown_setting(name);
        throw nb::attribute_error(text.c_str());
      },
      nb::sig("def __getattr__(self, name: str, /) -> typing.NoReturn"),
      "Says what became of a setting that has another name now, or none.");
  config.def(
      "__setattr__",
      [](const PyConfig&, const std::string& name, nb::handle value) {
        const bool known = name == "preset" || find_setting(name) != nullptr;
        const std::string text =
            known ? "a Config does not change, so this would have no effect; call "
                    "Aligner.reconfigure(" + name + "=" + shown(value) +
                        "), or give it to a new Aligner"
                  : flashalign::unknown_setting(name);
        throw nb::attribute_error(text.c_str());
      },
      nb::arg("name"), nb::arg("value").none(),
      nb::sig("def __setattr__(self, name: str, value: object, /) -> typing.NoReturn"),
      "Refused: a Config does not change.");
  config.def(
      "__eq__",
      [](const PyConfig& self, nb::handle other) {
        if (!nb::isinstance<PyConfig>(other)) return false;
        const PyConfig& that = nb::cast<const PyConfig&>(other);
        return same(self.typed, that.typed) &&
               self.in_force.has_value() == that.in_force.has_value() &&
               (!self.in_force || same(*self.in_force, *that.in_force));
      },
      nb::arg("other").none(), nb::sig("def __eq__(self, other: object, /) -> bool"));
  config.def("__hash__", [](const PyConfig& self) { return nb::hash(nb::cast(repr(self))); });
  config.def("__repr__", &repr, "The preset and the settings that were given.");
  config.def("__str__", &listing, "Every setting in force, one a line; as repr() off an aligner.");
}
