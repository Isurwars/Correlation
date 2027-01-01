/**
 * @file PpMetadataRegistry.cpp
 * @brief Lightweight metadata tables and local path resolution for QE, VASP, CASTEP, and DMol3.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "decks/PpMetadataRegistry.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdlib>
#include <format>

namespace correlation::decks {

namespace {

struct SsspRow {
  std::string_view symbol;
  std::string_view eff_file;
  double eff_wfc;
  double eff_rho;
  double prec_wfc;
  double prec_rho;
};

constexpr std::array<SsspRow, 36> SSSP_TABLE = {{
    {.symbol = "H", .eff_file = "H.pbe-rrkjus_psl.1.0.0.UPF", .eff_wfc = 60.0, .eff_rho = 480.0, .prec_wfc = 80.0, .prec_rho = 640.0},
    {.symbol = "Li", .eff_file = "li_pbe_v1.4.uspp.F.UPF", .eff_wfc = 40.0, .eff_rho = 320.0, .prec_wfc = 50.0, .prec_rho = 400.0},
    {.symbol = "B", .eff_file = "b_pbe_v1.4.uspp.F.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 55.0, .prec_rho = 440.0},
    {.symbol = "C", .eff_file = "C.pbe-n-kjpaw_psl.1.0.0.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 60.0, .prec_rho = 480.0},
    {.symbol = "N", .eff_file = "N.pbe-n-radius_5.UPF", .eff_wfc = 60.0, .eff_rho = 480.0, .prec_wfc = 80.0, .prec_rho = 640.0},
    {.symbol = "O", .eff_file = "O.pbe-n-kjpaw_psl.0.1.UPF", .eff_wfc = 50.0, .eff_rho = 400.0, .prec_wfc = 75.0, .prec_rho = 600.0},
    {.symbol = "F", .eff_file = "f_pbe_v1.4.uspp.F.UPF", .eff_wfc = 55.0, .eff_rho = 440.0, .prec_wfc = 85.0, .prec_rho = 680.0},
    {.symbol = "Na", .eff_file = "na_pbe_v1.5.uspp.F.UPF", .eff_wfc = 40.0, .eff_rho = 320.0, .prec_wfc = 50.0, .prec_rho = 400.0},
    {.symbol = "Mg", .eff_file = "Mg.pbe-n-kjpaw_psl.0.3.0.UPF", .eff_wfc = 40.0, .eff_rho = 320.0, .prec_wfc = 50.0, .prec_rho = 400.0},
    {.symbol = "Al", .eff_file = "Al.pbe-n-kjpaw_psl.1.0.0.UPF", .eff_wfc = 35.0, .eff_rho = 280.0, .prec_wfc = 45.0, .prec_rho = 360.0},
    {.symbol = "Si", .eff_file = "Si.pbe-n-rrkjus_psl.1.0.0.UPF", .eff_wfc = 35.0, .eff_rho = 280.0, .prec_wfc = 45.0, .prec_rho = 360.0},
    {.symbol = "P", .eff_file = "P.pbe-n-rrkjus_psl.1.0.0.UPF", .eff_wfc = 40.0, .eff_rho = 320.0, .prec_wfc = 50.0, .prec_rho = 400.0},
    {.symbol = "S", .eff_file = "s_pbe_v1.4.uspp.F.UPF", .eff_wfc = 40.0, .eff_rho = 320.0, .prec_wfc = 50.0, .prec_rho = 400.0},
    {.symbol = "Cl", .eff_file = "cl_pbe_v1.4.uspp.F.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 55.0, .prec_rho = 440.0},
    {.symbol = "K", .eff_file = "K.pbe-spn-kjpaw_psl.1.0.0.UPF", .eff_wfc = 60.0, .eff_rho = 480.0, .prec_wfc = 75.0, .prec_rho = 600.0},
    {.symbol = "Ca", .eff_file = "Ca_pbe_v1.uspp.F.UPF", .eff_wfc = 40.0, .eff_rho = 320.0, .prec_wfc = 50.0, .prec_rho = 400.0},
    {.symbol = "Ti", .eff_file = "ti_pbe_v1.4.uspp.F.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 60.0, .prec_rho = 480.0},
    {.symbol = "V", .eff_file = "v_pbe_v1.4.uspp.F.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 60.0, .prec_rho = 480.0},
    {.symbol = "Cr", .eff_file = "cr_pbe_v1.5.uspp.F.UPF", .eff_wfc = 50.0, .eff_rho = 400.0, .prec_wfc = 65.0, .prec_rho = 520.0},
    {.symbol = "Mn", .eff_file = "mn_pbe_v1.5.uspp.F.UPF", .eff_wfc = 65.0, .eff_rho = 780.0, .prec_wfc = 90.0, .prec_rho = 1080.0},
    {.symbol = "Fe", .eff_file = "Fe.pbe-spn-kjpaw_psl.0.2.1.UPF", .eff_wfc = 90.0, .eff_rho = 1080.0, .prec_wfc = 90.0, .prec_rho = 1080.0},
    {.symbol = "Co", .eff_file = "Co_pbe_v1.2.uspp.F.UPF", .eff_wfc = 55.0, .eff_rho = 440.0, .prec_wfc = 70.0, .prec_rho = 560.0},
    {.symbol = "Ni", .eff_file = "ni_pbe_v1.4.uspp.F.UPF", .eff_wfc = 55.0, .eff_rho = 440.0, .prec_wfc = 70.0, .prec_rho = 560.0},
    {.symbol = "Cu", .eff_file = "Cu.paw.z_11.ld1.psl.v1.0.0-low.upf", .eff_wfc = 55.0, .eff_rho = 440.0, .prec_wfc = 70.0, .prec_rho = 560.0},
    {.symbol = "Zn", .eff_file = "Zn_pbe_v1.uspp.F.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 60.0, .prec_rho = 480.0},
    {.symbol = "Ga", .eff_file = "Ga.pbe-dn-kjpaw_psl.1.0.0.UPF", .eff_wfc = 70.0, .eff_rho = 560.0, .prec_wfc = 85.0, .prec_rho = 680.0},
    {.symbol = "Ge", .eff_file = "ge_pbe_v1.4.uspp.F.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 60.0, .prec_rho = 480.0},
    {.symbol = "Se", .eff_file = "Se_pbe_v1.uspp.F.UPF", .eff_wfc = 40.0, .eff_rho = 320.0, .prec_wfc = 50.0, .prec_rho = 400.0},
    {.symbol = "Zr", .eff_file = "Zr_pbe_v1.uspp.F.UPF", .eff_wfc = 40.0, .eff_rho = 320.0, .prec_wfc = 50.0, .prec_rho = 400.0},
    {.symbol = "Mo", .eff_file = "Mo_ONCV_PBE-1.0.oncvpsp.upf", .eff_wfc = 60.0, .eff_rho = 240.0, .prec_wfc = 75.0, .prec_rho = 300.0},
    {.symbol = "Pd", .eff_file = "Pd_ONCV_PBE-1.0.oncvpsp.upf", .eff_wfc = 60.0, .eff_rho = 240.0, .prec_wfc = 75.0, .prec_rho = 300.0},
    {.symbol = "Ag", .eff_file = "Ag_ONCV_PBE-1.0.oncvpsp.upf", .eff_wfc = 60.0, .eff_rho = 240.0, .prec_wfc = 75.0, .prec_rho = 300.0},
    {.symbol = "Sn", .eff_file = "Sn_pbe_v1.uspp.F.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 60.0, .prec_rho = 480.0},
    {.symbol = "Pt", .eff_file = "pt_pbe_v1.4.uspp.F.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 60.0, .prec_rho = 480.0},
    {.symbol = "Au", .eff_file = "Au_ONCV_PBE-1.0.oncvpsp.upf", .eff_wfc = 55.0, .eff_rho = 220.0, .prec_wfc = 70.0, .prec_rho = 280.0},
    {.symbol = "Bi", .eff_file = "Bi_pbe_v1.uspp.F.UPF", .eff_wfc = 45.0, .eff_rho = 360.0, .prec_wfc = 60.0, .prec_rho = 480.0},
}};

struct VaspVariantRow {
  std::string_view symbol;
  std::string_view variant;
};

constexpr std::array<VaspVariantRow, 18> VASP_VARIANTS = {{
    {.symbol = "Li", .variant = "Li_sv"},
    {.symbol = "Na", .variant = "Na_pv"},
    {.symbol = "Mg", .variant = "Mg_pv"},
    {.symbol = "K", .variant = "K_sv"},
    {.symbol = "Ca", .variant = "Ca_sv"},
    {.symbol = "Ti", .variant = "Ti_pv"},
    {.symbol = "V", .variant = "V_pv"},
    {.symbol = "Cr", .variant = "Cr_pv"},
    {.symbol = "Mn", .variant = "Mn_pv"},
    {.symbol = "Fe", .variant = "Fe_pv"},
    {.symbol = "Cu", .variant = "Cu_pv"},
    {.symbol = "Ga", .variant = "Ga_d"},
    {.symbol = "Ge", .variant = "Ge_d"},
    {.symbol = "Zr", .variant = "Zr_sv"},
    {.symbol = "Nb", .variant = "Nb_pv"},
    {.symbol = "Mo", .variant = "Mo_pv"},
    {.symbol = "Sn", .variant = "Sn_d"},
    {.symbol = "Bi", .variant = "Bi_d"},
}};

constexpr std::array<std::string_view, 18> HEAVY_ELEMENTS = {
    "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "Ba", "W",  "Pt", "Au", "Bi",
};

[[nodiscard]] std::string toLowerCopy(std::string_view input) {
  std::string out(input);
  std::ranges::transform(
      out, out.begin(), [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return out;
}

[[nodiscard]] std::optional<std::string> readEnvironmentVariable(std::string_view name) {
  if (name.empty()) {
    return std::nullopt;
  }
  const std::string key(name);
#ifdef _MSC_VER
  char *raw_buf = nullptr;
  size_t raw_len = 0;
  if (_dupenv_s(&raw_buf, &raw_len, key.c_str()) != 0 || raw_buf == nullptr) {
    return std::nullopt;
  }
  std::string value(raw_buf);
  std::free(raw_buf);
  if (value.empty()) {
    return std::nullopt;
  }
  return value;
#else
  const char *raw_val = std::getenv(key.c_str());
  if (raw_val == nullptr || raw_val[0] == '\0') {
    return std::nullopt;
  }
  return std::string(raw_val);
#endif
}

} // namespace

QePseudoEntry PpMetadataRegistry::lookupQePseudo(std::string_view symbol, QePseudoProfile profile) {
  for (const auto &row : SSSP_TABLE) {
    if (row.symbol == symbol) {
      const bool precision = (profile == QePseudoProfile::SsspPrecision);
      return QePseudoEntry{
          .symbol = std::string(row.symbol),
          .filename = std::string(row.eff_file),
          .ecutwfc_ry = precision ? row.prec_wfc : row.eff_wfc,
          .ecutrho_ry = precision ? row.prec_rho : row.eff_rho,
          .is_fallback = false,
      };
    }
  }
  const bool precision = (profile == QePseudoProfile::SsspPrecision);
  return QePseudoEntry{
      .symbol = std::string(symbol),
      .filename = std::format("{}.UPF", symbol),
      .ecutwfc_ry = precision ? 75.0 : 60.0,
      .ecutrho_ry = precision ? 600.0 : 480.0,
      .is_fallback = true,
  };
}

QeCutoffRecommendation PpMetadataRegistry::recommendQeCutoffs(const core::Cell &cell,
                                                              QePseudoProfile profile) {
  QeCutoffRecommendation rec;
  rec.ecutwfc_ry = 0.0;
  rec.ecutrho_ry = 0.0;
  for (const auto &elem : cell.elementSpan()) {
    auto entry = lookupQePseudo(elem.symbol, profile);
    rec.ecutwfc_ry = std::max(rec.ecutwfc_ry, entry.ecutwfc_ry);
    rec.ecutrho_ry = std::max(rec.ecutrho_ry, entry.ecutrho_ry);
    rec.species_entries.push_back(std::move(entry));
  }
  if (rec.species_entries.empty()) {
    rec.ecutwfc_ry = 60.0;
    rec.ecutrho_ry = 480.0;
  }
  return rec;
}

PseudoPathCheck PpMetadataRegistry::checkQePseudoFiles(const core::Cell &cell,
                                                       const std::filesystem::path &pseudo_dir,
                                                       QePseudoProfile profile) {
  PseudoPathCheck result;
  const auto resolved = resolveLocalDir(pseudo_dir, "ESPRESSO_PSEUDO");
  if (resolved.has_value()) {
    result.resolved_dir = *resolved;
  }
  const auto rec = recommendQeCutoffs(cell, profile);
  for (const auto &entry : rec.species_entries) {
    if (!result.resolved_dir.empty() &&
        std::filesystem::exists(result.resolved_dir / entry.filename)) {
      result.found_files.push_back(entry.filename);
    } else {
      result.missing_files.push_back(entry.filename);
    }
  }
  return result;
}

std::string PpMetadataRegistry::recommendedVaspVariant(std::string_view symbol) {
  for (const auto &row : VASP_VARIANTS) {
    if (row.symbol == symbol) {
      return std::string(row.variant);
    }
  }
  return std::string(symbol);
}

bool PpMetadataRegistry::isValidDmolBasis(std::string_view basis) noexcept {
  const std::string lower = toLowerCopy(basis);
  return lower == "min" || lower == "dn" || lower == "dnd" || lower == "dnp" || lower == "tnp";
}

bool PpMetadataRegistry::isValidDmolCoreTreatment(std::string_view core) noexcept {
  const std::string lower = toLowerCopy(core);
  return lower == "all" || lower == "ecp" || lower == "dspp" || lower == "vpsr";
}

std::string_view PpMetadataRegistry::recommendDmolCoreTreatment(const core::Cell &cell) {
  for (const auto &elem : cell.elementSpan()) {
    if (std::ranges::find(HEAVY_ELEMENTS, elem.symbol) != HEAVY_ELEMENTS.end()) {
      return "dspp";
    }
  }
  return "all";
}

std::optional<std::filesystem::path>
PpMetadataRegistry::resolveLocalDir(const std::filesystem::path &explicit_dir,
                                    std::string_view env_var) {
  if (!explicit_dir.empty()) {
    return explicit_dir;
  }
  const auto env_val = readEnvironmentVariable(env_var);
  if (env_val.has_value()) {
    return std::filesystem::path(*env_val);
  }
  return std::nullopt;
}

} // namespace correlation::decks
