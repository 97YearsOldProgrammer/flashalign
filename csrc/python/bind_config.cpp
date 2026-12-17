#include "bindings.h"

#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/variant.h>

#include <filesystem>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace nb = nanobind;

const char* cs_mode_name(flashalign::CsMode mode) {
  switch (mode) {
  case flashalign::CsMode::Short:
    return "short";
  case flashalign::CsMode::Long:
    return "long";
  case flashalign::CsMode::None:
    break;
  }
  return "none";
}

flashalign::CsMode parse_cs_input(const CsInput& value) {
  if (!value.has_value())
    return flashalign::CsMode::None;
  if (const bool* flag = std::get_if<bool>(&*value)) {
    return *flag ? flashalign::CsMode::Short : flashalign::CsMode::None;
  }
  const std::string& form = std::get<std::string>(*value);
  if (form == "none")
    return flashalign::CsMode::None;
  if (form == "short")
    return flashalign::CsMode::Short;
  if (form == "long")
    return flashalign::CsMode::Long;
  throw std::invalid_argument(
      "flashalign: cs expects False, True, None, 'none', 'short' or 'long' "
      "(got '" + form + "')");
}

namespace {

void append_value(std::ostringstream& out, int value) { out << value; }
void append_value(std::ostringstream& out, double value) { out << value; }
void append_value(std::ostringstream& out, bool value) {
  out << (value ? "True" : "False");
}
void append_value(std::ostringstream& out, const std::string& value) {
  out << '\'' << value << '\'';
}
template <class T>
void append_value(std::ostringstream& out, const std::optional<T>& value) {
  if (!value.has_value())
    out << "None";
  else
    append_value(out, *value);
}

template <class T>
void append_if_changed(std::ostringstream& out, const char* name,
                       const T& value, const T& base) {
  if (!(value == base)) {
    out << ", " << name << '=';
    append_value(out, value);
  }
}

std::optional<std::string> normalize_opt_path(
    const std::optional<std::filesystem::path>& path) {
  if (!path.has_value())
    return std::nullopt;
  const std::string spelling = path->string();
  if (spelling.empty())
    return std::nullopt;
  return spelling;
}

bool config_equal(const flashalign::Config& a, const flashalign::Config& b) {
  return a.preset == b.preset && a.k == b.k && a.syncmer_s == b.syncmer_s &&
         a.threads == b.threads && a.full_read_cigar == b.full_read_cigar &&
         a.dp_max_gap == b.dp_max_gap && a.dp_bw == b.dp_bw &&
         a.dp_bw_long == b.dp_bw_long &&
         a.min_chain_score == b.min_chain_score &&
         a.pri_ratio == b.pri_ratio && a.best_n == b.best_n &&
         a.min_support == b.min_support &&
         a.max_vote_occ == b.max_vote_occ && a.vote_ratio == b.vote_ratio &&
         a.max_chain_occ == b.max_chain_occ && a.q_occ_frac == b.q_occ_frac &&
         a.occ_dist == b.occ_dist && a.max_query_seeds == b.max_query_seeds &&
         a.query_tiles == b.query_tiles &&
         a.vote_diag_bin_width == b.vote_diag_bin_width &&
         a.vote_diag_slope_den == b.vote_diag_slope_den &&
         a.vote_diag_width_max == b.vote_diag_width_max &&
         a.max_cands == b.max_cands && a.dp_match == b.dp_match &&
         a.dp_mismatch == b.dp_mismatch && a.dp_score_n == b.dp_score_n &&
         a.dp_gap_open1 == b.dp_gap_open1 &&
         a.dp_gap_extend1 == b.dp_gap_extend1 &&
         a.dp_gap_open2 == b.dp_gap_open2 &&
         a.dp_gap_extend2 == b.dp_gap_extend2 && a.dp_zdrop == b.dp_zdrop &&
         a.dp_zdrop_inv == b.dp_zdrop_inv &&
         a.dp_end_bonus == b.dp_end_bonus &&
         a.dp_min_score == b.dp_min_score &&
         a.rna_max_intron == b.rna_max_intron &&
         a.rna_strand_mode == b.rna_strand_mode &&
         a.rna_junction_bed == b.rna_junction_bed &&
         a.rna_junction_bonus == b.rna_junction_bonus &&
         a.vote_seed_spacing == b.vote_seed_spacing && a.cs == b.cs &&
         a.emit_md == b.emit_md && a.emit_eqx == b.emit_eqx;
}

} // namespace

void bind_config(nb::module_& module) {
  nb::class_<flashalign::Config> config(
      module, "Config",
      "Mapping options matching `flashalign align --help` and `flashalign.1`.\n"
      "\n"
      "None means \"inherit the preset's value\"; any explicit setting is\n"
      "validated when an Aligner is built or reconfigured (ValueError on\n"
      "refusal).\n"
      "\n"
      "    fa.Config(preset='lr:hq', threads=8, best_n=5, dp_min_score=50)\n"
      "\n"
      "Aligner.config returns the resolved configuration in force, with every\n"
      "applicable field populated.");

  config.def(
      "__init__",
      [](flashalign::Config* self,
         std::string preset,
         std::optional<int> k,
         std::optional<int> syncmer_s,
         int threads,
         bool full_read_cigar,
         std::optional<int> dp_max_gap,
         std::optional<int> dp_bw,
         std::optional<int> dp_bw_long,
         std::optional<int> min_chain_score,
         std::optional<double> pri_ratio,
         std::optional<int> best_n,
         std::optional<int> min_support,
         std::optional<int> max_vote_occ,
         std::optional<double> vote_ratio,
         std::optional<int> max_chain_occ,
         std::optional<double> q_occ_frac,
         std::optional<int> occ_dist,
         std::optional<int> max_query_seeds,
         std::optional<int> query_tiles,
         std::optional<int> vote_diag_bin_width,
         std::optional<int> vote_diag_slope_den,
         std::optional<int> vote_diag_width_max,
         std::optional<int> max_cands,
         std::optional<int> dp_match,
         std::optional<int> dp_mismatch,
         std::optional<int> dp_score_n,
         std::optional<int> dp_gap_open1,
         std::optional<int> dp_gap_extend1,
         std::optional<int> dp_gap_open2,
         std::optional<int> dp_gap_extend2,
         std::optional<int> dp_zdrop,
         std::optional<int> dp_zdrop_inv,
         std::optional<int> dp_end_bonus,
         std::optional<int> dp_min_score,
         std::optional<int> rna_max_intron,
         std::optional<std::string> rna_strand_mode,
         std::optional<std::filesystem::path> rna_junction_bed,
         std::optional<int> rna_junction_bonus,
         std::optional<int> vote_seed_spacing,
         CsInput cs,
         bool emit_md,
         bool emit_eqx) {
        flashalign::Config out;
        out.preset = std::move(preset);
        out.k = k;
        out.syncmer_s = syncmer_s;
        out.threads = threads;
        out.full_read_cigar = full_read_cigar;
        out.dp_max_gap = dp_max_gap;
        out.dp_bw = dp_bw;
        out.dp_bw_long = dp_bw_long;
        out.min_chain_score = min_chain_score;
        out.pri_ratio = pri_ratio;
        out.best_n = best_n;
        out.min_support = min_support;
        out.max_vote_occ = max_vote_occ;
        out.vote_ratio = vote_ratio;
        out.max_chain_occ = max_chain_occ;
        out.q_occ_frac = q_occ_frac;
        out.occ_dist = occ_dist;
        out.max_query_seeds = max_query_seeds;
        out.query_tiles = query_tiles;
        out.vote_diag_bin_width = vote_diag_bin_width;
        out.vote_diag_slope_den = vote_diag_slope_den;
        out.vote_diag_width_max = vote_diag_width_max;
        out.max_cands = max_cands;
        out.dp_match = dp_match;
        out.dp_mismatch = dp_mismatch;
        out.dp_score_n = dp_score_n;
        out.dp_gap_open1 = dp_gap_open1;
        out.dp_gap_extend1 = dp_gap_extend1;
        out.dp_gap_open2 = dp_gap_open2;
        out.dp_gap_extend2 = dp_gap_extend2;
        out.dp_zdrop = dp_zdrop;
        out.dp_zdrop_inv = dp_zdrop_inv;
        out.dp_end_bonus = dp_end_bonus;
        out.dp_min_score = dp_min_score;
        out.rna_max_intron = rna_max_intron;
        out.rna_strand_mode = std::move(rna_strand_mode);
        out.rna_junction_bed = normalize_opt_path(rna_junction_bed);
        out.rna_junction_bonus = rna_junction_bonus;
        out.vote_seed_spacing = vote_seed_spacing;
        out.cs = parse_cs_input(cs);
        out.emit_md = emit_md;
        out.emit_eqx = emit_eqx;
        new (self) flashalign::Config(std::move(out));
      },
      nb::arg("preset") = "lr",
      nb::kw_only(),
      nb::arg("k") = nb::none(),
      nb::arg("syncmer_s") = nb::none(),
      nb::arg("threads") = 0,
      nb::arg("full_read_cigar") = true,
      nb::arg("dp_max_gap") = nb::none(),
      nb::arg("dp_bw") = nb::none(),
      nb::arg("dp_bw_long") = nb::none(),
      nb::arg("min_chain_score") = nb::none(),
      nb::arg("pri_ratio") = nb::none(),
      nb::arg("best_n") = nb::none(),
      nb::arg("min_support") = nb::none(),
      nb::arg("max_vote_occ") = nb::none(),
      nb::arg("vote_ratio") = nb::none(),
      nb::arg("max_chain_occ") = nb::none(),
      nb::arg("q_occ_frac") = nb::none(),
      nb::arg("occ_dist") = nb::none(),
      nb::arg("max_query_seeds") = nb::none(),
      nb::arg("query_tiles") = nb::none(),
      nb::arg("vote_diag_bin_width") = nb::none(),
      nb::arg("vote_diag_slope_den") = nb::none(),
      nb::arg("vote_diag_width_max") = nb::none(),
      nb::arg("max_cands") = nb::none(),
      nb::arg("dp_match") = nb::none(),
      nb::arg("dp_mismatch") = nb::none(),
      nb::arg("dp_score_n") = nb::none(),
      nb::arg("dp_gap_open1") = nb::none(),
      nb::arg("dp_gap_extend1") = nb::none(),
      nb::arg("dp_gap_open2") = nb::none(),
      nb::arg("dp_gap_extend2") = nb::none(),
      nb::arg("dp_zdrop") = nb::none(),
      nb::arg("dp_zdrop_inv") = nb::none(),
      nb::arg("dp_end_bonus") = nb::none(),
      nb::arg("dp_min_score") = nb::none(),
      nb::arg("rna_max_intron") = nb::none(),
      nb::arg("rna_strand_mode") = nb::none(),
      nb::arg("rna_junction_bed") = nb::none(),
      nb::arg("rna_junction_bonus") = nb::none(),
      nb::arg("vote_seed_spacing") = nb::none(),
      nb::arg("cs").noconvert() = std::string("none"),
      nb::arg("emit_md") = false,
      nb::arg("emit_eqx") = false,
      "Build a Config with preset defaults overridden by any non-None keyword.");

  config.def_rw(
      "preset", &flashalign::Config::preset,
      "Preset name [-x]: 'lr', 'lr:hq', 'splice', 'splice:hq', 'asm5',\n"
      "'asm10', or 'asm20'. Overlap presets ('ava-ont', 'ava-hifi') are refused.");
  config.def_rw("k", &flashalign::Config::k,
                "Seed k-mer length [-k]; None inherits preset/index.");
  config.def_rw("syncmer_s", &flashalign::Config::syncmer_s,
                "Closed-syncmer s [-s]; None inherits preset/index.");
  config.def_rw("threads", &flashalign::Config::threads,
                "Worker threads [-t]; 0 = available CPUs.");
  config.def_rw("full_read_cigar", &flashalign::Config::full_read_cigar,
                "Realize base-level CIGARs [-c]; False maps only (plain PAF).");

  // Placement
  config.def_rw("dp_max_gap", &flashalign::Config::dp_max_gap,
                "Maximum elongation/chain gap [-g]; None = preset.");
  config.def_rw(
      "dp_bw", &flashalign::Config::dp_bw,
      "First -r bandwidth: read-end extension band (DNA) or fine-chain band\n"
      "(splice); None = preset (or rna_max_intron on splice).");
  config.def_rw(
      "dp_bw_long", &flashalign::Config::dp_bw_long,
      "Second -r bandwidth: gap-fill and chain band (DNA) or bound on dp_bw\n"
      "(splice); None = preset (or rna_max_intron on splice).");
  config.def_rw("min_chain_score", &flashalign::Config::min_chain_score,
                "Minimal chaining score [-m]; DNA only; None = preset.");
  config.def_rw("pri_ratio", &flashalign::Config::pri_ratio,
                "Min secondary-to-primary score ratio [-p], in [0, 1]; None = preset.");
  config.def_rw(
      "best_n", &flashalign::Config::best_n,
      "Secondary alignments retained per read [-N]; 0 suppresses secondaries;\n"
      "None = preset.");
  config.def_rw("min_support", &flashalign::Config::min_support,
                "Minimal seeds on a vote peak [--min-support]; None = preset.");
  config.def_rw(
      "max_vote_occ", &flashalign::Config::max_vote_occ,
      "Vote seed occurrence cap [--max-vote-occ]; 0 = off, >0 = fixed cap,\n"
      "None = preset/index quantile rule.");
  config.def_rw(
      "vote_ratio", &flashalign::Config::vote_ratio,
      "Min vote-to-best-vote ratio to keep a peak [--vote-ratio], [0, 1];\n"
      "0 = admit by count; DNA only; None = preset.");
  config.def_rw(
      "max_chain_occ", &flashalign::Config::max_chain_occ,
      "Dense-chain pool occurrence gate [--max-chain-occ]; 0 = off, None =\n"
      "follow max_vote_occ; DNA only.");
  config.def_rw(
      "q_occ_frac", &flashalign::Config::q_occ_frac,
      "Within-read repeat filter fraction [--q-occ-frac], [0, 1]; 0 = off;\n"
      "None = preset.");
  config.def_rw(
      "occ_dist", &flashalign::Config::occ_dist,
      "Sample a seed over the occurrence cap every INT bp [-e]; 0 = off;\n"
      "None = preset (500 on lr/lr:hq/splice/splice:hq, 0 on asm*).");
  config.def_rw(
      "max_query_seeds", &flashalign::Config::max_query_seeds,
      "Vote seeds per strand [-v NUM1]; 0 = all; DNA only; None = preset.");
  config.def_rw(
      "query_tiles", &flashalign::Config::query_tiles,
      "Query tiles per read [-v NUM2], 1..4096; DNA only; None = preset.");
  config.def_rw(
      "vote_diag_bin_width", &flashalign::Config::vote_diag_bin_width,
      "Base vote diagonal bin width [-W NUM1]; None = preset.");
  config.def_rw(
      "vote_diag_slope_den", &flashalign::Config::vote_diag_slope_den,
      "Read-length divisor widening -W [-W NUM2]; 0 = fixed width; DNA only;\n"
      "None = preset.");
  config.def_rw(
      "vote_diag_width_max", &flashalign::Config::vote_diag_width_max,
      "Cap on adaptive vote bin width [--dw-max]; DNA only; None = preset.");
  config.def_rw(
      "max_cands", &flashalign::Config::max_cands,
      "Max placement candidates per strand [--max-cands], 1..64; DNA only;\n"
      "None = preset.");

  // Alignment
  config.def_rw("dp_match", &flashalign::Config::dp_match,
                "DP matching score [-A]; None = preset.");
  config.def_rw("dp_mismatch", &flashalign::Config::dp_mismatch,
                "DP mismatch penalty [-B]; None = preset.");
  config.def_rw("dp_score_n", &flashalign::Config::dp_score_n,
                "DP ambiguous-base penalty [--score-N]; None = preset.");
  config.def_rw("dp_gap_open1", &flashalign::Config::dp_gap_open1,
                "First gap-open penalty [-O NUM1]; None = preset.");
  config.def_rw("dp_gap_extend1", &flashalign::Config::dp_gap_extend1,
                "First gap-extension penalty [-E NUM1]; None = preset.");
  config.def_rw("dp_gap_open2", &flashalign::Config::dp_gap_open2,
                "Second gap-open penalty [-O NUM2]; None = preset.");
  config.def_rw("dp_gap_extend2", &flashalign::Config::dp_gap_extend2,
                "Second gap-extension penalty [-E NUM2]; None = preset.");
  config.def_rw("dp_zdrop", &flashalign::Config::dp_zdrop,
                "Z-drop score [-z NUM1]; None = preset.");
  config.def_rw(
      "dp_zdrop_inv", &flashalign::Config::dp_zdrop_inv,
      "Inversion Z-drop score [-z NUM2]; None follows dp_zdrop.");
  config.def_rw("dp_end_bonus", &flashalign::Config::dp_end_bonus,
                "Alignment end bonus [--end-bonus], >= -1; None = preset.");
  config.def_rw("dp_min_score", &flashalign::Config::dp_min_score,
                "Minimal peak DP alignment score [-S / --min-dp-score]; None = preset.");

  // Splice
  config.def_rw(
      "rna_max_intron", &flashalign::Config::rna_max_intron,
      "Maximum intron length [-G]; also sets dp_bw/dp_bw_long; splice only;\n"
      "None = preset.");
  config.def_rw(
      "rna_strand_mode", &flashalign::Config::rna_strand_mode,
      "Transcript strand [-u]: 'auto'/'b', 'forward'/'f', 'reverse'/'r', or\n"
      "'none'/'n'; splice only; None = preset.");
  config.def_prop_rw(
      "rna_junction_bed",
      [](const flashalign::Config& self) { return self.rna_junction_bed; },
      [](flashalign::Config& self,
         std::optional<std::filesystem::path> value) {
        self.rna_junction_bed = normalize_opt_path(value);
      },
      "Known-junction BED6/BED12 path [--junc-bed]; splice only; None = off.");
  config.def_rw(
      "rna_junction_bonus", &flashalign::Config::rna_junction_bonus,
      "Known-junction endpoint bonus [--junc-bonus], [0, 127]; splice only;\n"
      "None = preset.");
  config.def_rw(
      "vote_seed_spacing", &flashalign::Config::vote_seed_spacing,
      "One vote seed per INT query bases, >= 128 per strand [--vote-spacing];\n"
      "0 = fixed 128; splice only; None = preset.");

  // Output content
  config.def_prop_rw(
      "cs",
      [](const flashalign::Config& self) {
        return std::string(cs_mode_name(self.cs));
      },
      [](flashalign::Config& self, CsInput value) {
        self.cs = parse_cs_input(value);
      },
      nb::for_setter(nb::arg("value").noconvert()),
      "cs:Z difference string form [--cs]: 'none', 'short' or 'long'.\n"
      "Accepts None/False/True for 'none'/'none'/'short'.");
  config.def_rw("emit_md", &flashalign::Config::emit_md,
                "Emit the MD:Z difference string [--MD].");
  config.def_rw("emit_eqx", &flashalign::Config::emit_eqx,
                "Write =/X CIGAR operators instead of M [--eqx].");

  config.def("__eq__", [](const flashalign::Config& self, nb::object other) {
    if (!nb::isinstance<flashalign::Config>(other)) return false;
    return config_equal(self, nb::cast<const flashalign::Config&>(other));
  });

  config.def(
      "__repr__",
      [](const flashalign::Config& self) {
        const flashalign::Config base;
        std::ostringstream out;
        out << "flashalign.Config(preset='" << self.preset << '\'';
        append_if_changed(out, "k", self.k, base.k);
        append_if_changed(out, "syncmer_s", self.syncmer_s, base.syncmer_s);
        append_if_changed(out, "threads", self.threads, base.threads);
        append_if_changed(out, "full_read_cigar", self.full_read_cigar, base.full_read_cigar);
        append_if_changed(out, "dp_max_gap", self.dp_max_gap, base.dp_max_gap);
        append_if_changed(out, "dp_bw", self.dp_bw, base.dp_bw);
        append_if_changed(out, "dp_bw_long", self.dp_bw_long, base.dp_bw_long);
        append_if_changed(out, "min_chain_score", self.min_chain_score, base.min_chain_score);
        append_if_changed(out, "pri_ratio", self.pri_ratio, base.pri_ratio);
        append_if_changed(out, "best_n", self.best_n, base.best_n);
        append_if_changed(out, "min_support", self.min_support, base.min_support);
        append_if_changed(out, "max_vote_occ", self.max_vote_occ, base.max_vote_occ);
        append_if_changed(out, "vote_ratio", self.vote_ratio, base.vote_ratio);
        append_if_changed(out, "max_chain_occ", self.max_chain_occ, base.max_chain_occ);
        append_if_changed(out, "q_occ_frac", self.q_occ_frac, base.q_occ_frac);
        append_if_changed(out, "occ_dist", self.occ_dist, base.occ_dist);
        append_if_changed(out, "max_query_seeds", self.max_query_seeds, base.max_query_seeds);
        append_if_changed(out, "query_tiles", self.query_tiles, base.query_tiles);
        append_if_changed(out, "vote_diag_bin_width", self.vote_diag_bin_width, base.vote_diag_bin_width);
        append_if_changed(out, "vote_diag_slope_den", self.vote_diag_slope_den, base.vote_diag_slope_den);
        append_if_changed(out, "vote_diag_width_max", self.vote_diag_width_max, base.vote_diag_width_max);
        append_if_changed(out, "max_cands", self.max_cands, base.max_cands);
        append_if_changed(out, "dp_match", self.dp_match, base.dp_match);
        append_if_changed(out, "dp_mismatch", self.dp_mismatch, base.dp_mismatch);
        append_if_changed(out, "dp_score_n", self.dp_score_n, base.dp_score_n);
        append_if_changed(out, "dp_gap_open1", self.dp_gap_open1, base.dp_gap_open1);
        append_if_changed(out, "dp_gap_extend1", self.dp_gap_extend1, base.dp_gap_extend1);
        append_if_changed(out, "dp_gap_open2", self.dp_gap_open2, base.dp_gap_open2);
        append_if_changed(out, "dp_gap_extend2", self.dp_gap_extend2, base.dp_gap_extend2);
        append_if_changed(out, "dp_zdrop", self.dp_zdrop, base.dp_zdrop);
        append_if_changed(out, "dp_zdrop_inv", self.dp_zdrop_inv, base.dp_zdrop_inv);
        append_if_changed(out, "dp_end_bonus", self.dp_end_bonus, base.dp_end_bonus);
        append_if_changed(out, "dp_min_score", self.dp_min_score, base.dp_min_score);
        append_if_changed(out, "rna_max_intron", self.rna_max_intron, base.rna_max_intron);
        append_if_changed(out, "rna_strand_mode", self.rna_strand_mode, base.rna_strand_mode);
        append_if_changed(out, "rna_junction_bed", self.rna_junction_bed, base.rna_junction_bed);
        append_if_changed(out, "rna_junction_bonus", self.rna_junction_bonus, base.rna_junction_bonus);
        append_if_changed(out, "vote_seed_spacing", self.vote_seed_spacing, base.vote_seed_spacing);
        if (self.cs != base.cs) {
          out << ", cs='" << cs_mode_name(self.cs) << '\'';
        }
        append_if_changed(out, "emit_md", self.emit_md, base.emit_md);
        append_if_changed(out, "emit_eqx", self.emit_eqx, base.emit_eqx);
        out << ')';
        return out.str();
      },
      "The preset, plus every field that differs from the struct default.");
}
