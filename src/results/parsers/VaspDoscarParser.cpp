/**
 * @file VaspDoscarParser.cpp
 * @brief Implementation of VASP DOSCAR parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/VaspDoscarParser.hpp"

#include "results/parsers/detail/LineScanner.hpp"

#include <algorithm>
#include <cctype>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::string toUpperCopy(std::string text) {
  std::ranges::transform(text, text.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::toupper(chr)); });
  return text;
}

[[nodiscard]] std::vector<std::string> orbitalLabelsForCount(size_t count) {
  switch (count) {
  case 3U:
    return {"s", "p", "d"};
  case 4U:
    return {"s", "p", "d", "f"};
  case 9U:
    return {"s", "py", "pz", "px", "dxy", "dyz", "dz2", "dxz", "x2-y2"};
  case 16U:
    return {"s",     "py",    "pz",   "px",   "dxy", "dyz",  "dz2",  "dxz",
            "x2-y2", "fy3x2", "fxyz", "fyz2", "fz3", "fxz2", "fzx2", "fx3"};
  default: {
    std::vector<std::string> labels;
    labels.reserve(count);
    for (size_t idx = 0U; idx < count; ++idx) {
      labels.push_back("orb" + std::to_string(idx));
    }
    return labels;
  }
  }
}

struct DosHeader {
  int nedos{0};
  double efermi{0.0};
};

[[nodiscard]] std::optional<DosHeader> parseDosHeader(std::string_view line) {
  std::vector<std::string_view> toks;
  detail::splitTokens(line, toks);
  if (toks.size() < 4U) {
    return std::nullopt;
  }
  const auto nedos = detail::parseInt(toks[2]);
  const auto efermi = detail::parseDouble(toks[3]);
  if (!nedos.has_value() || *nedos <= 0 || !efermi.has_value()) {
    return std::nullopt;
  }
  return DosHeader{.nedos = *nedos, .efermi = *efermi};
}

[[nodiscard]] std::expected<void, std::string> parseTotalDosBlock(detail::LineScanner &scanner,
                                                                  int nedos, DosData &dos) {
  std::vector<std::string_view> toks;
  std::string_view line;
  for (int row = 0; row < nedos; ++row) {
    if (!scanner.nextLine(line)) {
      return std::unexpected("VaspDoscarParser: unexpected EOF in total DOS block.");
    }
    detail::splitTokens(line, toks);
    if (row == 0) {
      if (toks.size() >= 5U) {
        dos.num_spins = 2;
      } else if (toks.size() >= 3U) {
        dos.num_spins = 1;
      } else {
        return std::unexpected("VaspDoscarParser: malformed total DOS row.");
      }
      dos.energies_ev.reserve(static_cast<size_t>(nedos));
      dos.total_dos.assign(static_cast<size_t>(dos.num_spins), {});
      dos.integrated_dos.assign(static_cast<size_t>(dos.num_spins), {});
      for (int spin = 0; spin < dos.num_spins; ++spin) {
        dos.total_dos[static_cast<size_t>(spin)].reserve(static_cast<size_t>(nedos));
        dos.integrated_dos[static_cast<size_t>(spin)].reserve(static_cast<size_t>(nedos));
      }
    }
    const size_t min_cols = dos.num_spins == 2 ? 5U : 3U;
    if (toks.size() < min_cols) {
      return std::unexpected("VaspDoscarParser: truncated total DOS row.");
    }
    const auto energy = detail::parseDouble(toks[0]);
    if (!energy.has_value()) {
      return std::unexpected("VaspDoscarParser: invalid energy in total DOS.");
    }
    dos.energies_ev.push_back(*energy);
    if (dos.num_spins == 1) {
      dos.total_dos[0].push_back(detail::parseDouble(toks[1]).value_or(0.0));
      dos.integrated_dos[0].push_back(detail::parseDouble(toks[2]).value_or(0.0));
    } else {
      dos.total_dos[0].push_back(detail::parseDouble(toks[1]).value_or(0.0));
      dos.total_dos[1].push_back(detail::parseDouble(toks[2]).value_or(0.0));
      dos.integrated_dos[0].push_back(detail::parseDouble(toks[3]).value_or(0.0));
      dos.integrated_dos[1].push_back(detail::parseDouble(toks[4]).value_or(0.0));
    }
  }
  return {};
}

struct PartialLayout {
  size_t num_orbitals{0U};
  size_t stride{1U};
  bool spin_interleaved{false};
};

[[nodiscard]] PartialLayout inferPartialLayout(size_t data_cols, int num_spins) noexcept {
  if (num_spins == 2 && (data_cols % 2U == 0U)) {
    return {.num_orbitals = data_cols / 2U, .stride = 2U, .spin_interleaved = true};
  }
  if (num_spins == 1 && (data_cols == 12U || data_cols == 36U || data_cols == 64U)) {
    // Non-collinear (total, mx, my, mz) per orbital: retain total component.
    return {.num_orbitals = data_cols / 4U, .stride = 4U, .spin_interleaved = false};
  }
  return {.num_orbitals = data_cols, .stride = 1U, .spin_interleaved = false};
}

void fillPartialDosRow(const std::vector<std::string_view> &toks, int ion, int row, int nedos,
                       const PartialLayout &layout, DosData &dos) {
  const size_t data_cols = toks.size() - 1U;
  for (size_t orb = 0U; orb < layout.num_orbitals; ++orb) {
    if (layout.spin_interleaved) {
      const size_t c_up = 1U + orb * 2U;
      const size_t c_dn = c_up + 1U;
      if (c_dn > data_cols) {
        return;
      }
      const size_t idx_up = ((static_cast<size_t>(ion) * 2U + 0U) * layout.num_orbitals + orb) *
                                static_cast<size_t>(nedos) +
                            static_cast<size_t>(row);
      const size_t idx_dn = ((static_cast<size_t>(ion) * 2U + 1U) * layout.num_orbitals + orb) *
                                static_cast<size_t>(nedos) +
                            static_cast<size_t>(row);
      dos.partial_dos[idx_up] = static_cast<float>(detail::parseDouble(toks[c_up]).value_or(0.0));
      dos.partial_dos[idx_dn] = static_cast<float>(detail::parseDouble(toks[c_dn]).value_or(0.0));
    } else {
      const size_t col = 1U + orb * layout.stride;
      if (col > data_cols) {
        return;
      }
      const size_t idx =
          (static_cast<size_t>(ion) * layout.num_orbitals + orb) * static_cast<size_t>(nedos) +
          static_cast<size_t>(row);
      dos.partial_dos[idx] = static_cast<float>(detail::parseDouble(toks[col]).value_or(0.0));
    }
  }
}

void parsePartialDosBlocks(detail::LineScanner &scanner, int natoms, int nedos, DosData &dos) {
  std::string_view line;
  std::vector<std::string_view> toks;
  PartialLayout layout{};
  bool initialized = false;

  for (int ion = 0; ion < natoms; ++ion) {
    if (!scanner.nextLine(line) || !parseDosHeader(line).has_value()) {
      break;
    }
    for (int row = 0; row < nedos; ++row) {
      if (!scanner.nextLine(line)) {
        return;
      }
      detail::splitTokens(line, toks);
      if (toks.size() < 2U) {
        return;
      }
      if (!initialized) {
        layout = inferPartialLayout(toks.size() - 1U, dos.num_spins);
        if (layout.num_orbitals == 0U) {
          return;
        }
        dos.num_ions = natoms;
        dos.orbital_labels = orbitalLabelsForCount(layout.num_orbitals);
        dos.partial_dos.assign(static_cast<size_t>(natoms) * static_cast<size_t>(dos.num_spins) *
                                   layout.num_orbitals * static_cast<size_t>(nedos),
                               0.0F);
        initialized = true;
      }
      fillPartialDosRow(toks, ion, row, nedos, layout, dos);
    }
  }
}

} // namespace

bool VaspDoscarParser::canParse(const std::filesystem::path &path) const {
  const std::string upper = toUpperCopy(path.filename().string());
  return upper == "DOSCAR" || upper.ends_with(".DOSCAR") || upper.starts_with("DOSCAR.");
}

std::expected<void, std::string> VaspDoscarParser::parseInto(const std::filesystem::path &path,
                                                             CalculationResult &target) const {
  try {
    detail::LineScanner scanner(path);
    std::string_view line;
    if (!scanner.nextLine(line)) {
      return std::unexpected("VaspDoscarParser: empty DOSCAR file.");
    }
    std::vector<std::string_view> first_toks;
    detail::splitTokens(line, first_toks);
    const int natoms = first_toks.empty() ? 0 : detail::parseInt(first_toks[0]).value_or(0);

    for (int skip = 0; skip < 4; ++skip) {
      if (!scanner.nextLine(line)) {
        return std::unexpected("VaspDoscarParser: truncated DOSCAR header.");
      }
    }
    if (!scanner.nextLine(line)) {
      return std::unexpected("VaspDoscarParser: missing total DOS header line.");
    }
    const auto header = parseDosHeader(line);
    if (!header.has_value()) {
      return std::unexpected("VaspDoscarParser: malformed total DOS header line.");
    }

    DosData dos;
    dos.fermi_energy_ev = header->efermi;
    auto total_status = parseTotalDosBlock(scanner, header->nedos, dos);
    if (!total_status) {
      return total_status;
    }

    if (natoms > 0) {
      parsePartialDosBlocks(scanner, natoms, header->nedos, dos);
    }

    if (target.origin == CodeOrigin::Unknown) {
      target.origin = CodeOrigin::VASP;
    }
    if (!target.fermi_energy_ev.has_value()) {
      target.fermi_energy_ev = dos.fermi_energy_ev;
    }
    if (!target.dos.has_value()) {
      target.dos = std::move(dos);
    }
    return {};
  } catch (const std::exception &ex) {
    return std::unexpected(std::string("VaspDoscarParser: ") + ex.what());
  }
}

} // namespace correlation::results::parsers
