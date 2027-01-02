/**
 * @file DomainPresetRegistry.cpp
 * @brief Implementation of DomainPresetRegistry.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/services/DomainPresetRegistry.hpp"

#include <algorithm>
#include <initializer_list>
#include <string_view>

namespace correlation::app {
namespace {

const std::vector<DomainPresetDefinition> &buildDomainPresets() {
  static const std::vector<DomainPresetDefinition> PRESETS = {
      DomainPresetDefinition{
          .id = DomainPresetId::SilicateBorateGlasses,
          .name = "Silicate & Borate Oxide Glasses",
          .description = "Covalent network glasses with ring statistics and tetrahedral bonding.",
          .badge_text = "Oxide Glass",
          .recommended_elements = "Si, B, O, Na, Ca, Al",
          .material_type = 0,
          .r_max = AppDefaults::R_MAX,
          .r_int_max = AppDefaults::R_INT_MAX,
          .r_bin_width = AppDefaults::R_BIN_WIDTH,
          .q_max = AppDefaults::Q_MAX,
          .q_bin_width = AppDefaults::Q_BIN_WIDTH,
          .angle_bin_width = AppDefaults::ANGLE_BIN_WIDTH,
          .dihedral_bin_width = AppDefaults::ANGLE_BIN_WIDTH,
          .max_ring_size = 12,
          .smoothing = true,
          .smoothing_sigma = AppDefaults::SMOOTHING_SIGMA,
          .lef_cutoff = AppDefaults::LEF_CUTOFF,
          .enabled_calculators = {"RDF", "PAD", "RD", "CN", "S(Q)"},
      },
      DomainPresetDefinition{
          .id = DomainPresetId::AqueousMolecularLiquids,
          .name = "Aqueous & Molecular Liquids",
          .description = "Hydrogen-bonded liquids, diffusion dynamics, and vibrational spectra.",
          .badge_text = "Aqueous Liquid",
          .recommended_elements = "H, O, C, N",
          .material_type = 1,
          .r_max = static_cast<real_t>(14.0),
          .r_int_max = static_cast<real_t>(12.0),
          .r_bin_width = static_cast<real_t>(0.025),
          .q_max = AppDefaults::Q_MAX,
          .q_bin_width = AppDefaults::Q_BIN_WIDTH_LIQUID,
          .angle_bin_width = AppDefaults::ANGLE_BIN_WIDTH_LIQUID,
          .dihedral_bin_width = AppDefaults::DIHEDRAL_BIN_WIDTH_LIQUID,
          .max_ring_size = 8,
          .smoothing = true,
          .smoothing_sigma = static_cast<real_t>(0.10),
          .lef_cutoff = AppDefaults::LEF_CUTOFF_LIQUID,
          .enabled_calculators = {"RDF", "PAD", "MSD", "VACF", "VDOS", "Hydrogen Bond", "CN"},
      },
      DomainPresetDefinition{
          .id = DomainPresetId::MoltenSaltsIonicLiquids,
          .name = "Molten Salts & Ionic Liquids",
          .description = "Coulombic screening, charge alternation, and ionic transport dynamics.",
          .badge_text = "Molten Salt",
          .recommended_elements = "Li, Na, K, Cl, F, Al",
          .material_type = 1,
          .r_max = AppDefaults::R_MAX_LIQUID,
          .r_int_max = AppDefaults::R_INT_MAX_LIQUID,
          .r_bin_width = AppDefaults::R_BIN_WIDTH_LIQUID,
          .q_max = AppDefaults::Q_MAX,
          .q_bin_width = AppDefaults::Q_BIN_WIDTH_LIQUID,
          .angle_bin_width = AppDefaults::ANGLE_BIN_WIDTH_LIQUID,
          .dihedral_bin_width = AppDefaults::DIHEDRAL_BIN_WIDTH_LIQUID,
          .max_ring_size = 8,
          .smoothing = true,
          .smoothing_sigma = AppDefaults::SMOOTHING_SIGMA_LIQUID,
          .lef_cutoff = AppDefaults::LEF_CUTOFF_LIQUID,
          .enabled_calculators = {"RDF", "S(Q)", "CN", "MSD", "VACF", "VDOS"},
      },
      DomainPresetDefinition{
          .id = DomainPresetId::MetallicGlassesHEAs,
          .name = "Metallic Glasses & High-Entropy Alloys",
          .description = "Dense random packing, Voronoi polyhedra, and local entropy fingerprints.",
          .badge_text = "Metallic Glass / HEA",
          .recommended_elements = "Zr, Cu, Ni, Ti, Fe, Co, Cr",
          .material_type = 0,
          .r_max = AppDefaults::R_MAX,
          .r_int_max = AppDefaults::R_INT_MAX,
          .r_bin_width = AppDefaults::R_BIN_WIDTH,
          .q_max = static_cast<real_t>(22.0),
          .q_bin_width = AppDefaults::Q_BIN_WIDTH,
          .angle_bin_width = AppDefaults::ANGLE_BIN_WIDTH,
          .dihedral_bin_width = AppDefaults::ANGLE_BIN_WIDTH,
          .max_ring_size = 10,
          .smoothing = true,
          .smoothing_sigma = AppDefaults::SMOOTHING_SIGMA,
          .lef_cutoff = AppDefaults::LEF_CUTOFF,
          .enabled_calculators = {"RDF", "S(Q)", "CN", "CNA", "Voronoi", "Local Entropy"},
      },
      DomainPresetDefinition{
          .id = DomainPresetId::LiquidMetalsSemiconductors,
          .name = "Liquid Metals & Semiconductors",
          .description = "High-temperature melts with damped solvation shells and 2PT dynamics.",
          .badge_text = "Liquid Metal",
          .recommended_elements = "Al, Fe, Cu, Bi, Ga, Sn, Si",
          .material_type = 1,
          .r_max = AppDefaults::R_MAX_LIQUID,
          .r_int_max = AppDefaults::R_INT_MAX_LIQUID,
          .r_bin_width = AppDefaults::R_BIN_WIDTH_LIQUID,
          .q_max = AppDefaults::Q_MAX,
          .q_bin_width = AppDefaults::Q_BIN_WIDTH_LIQUID,
          .angle_bin_width = AppDefaults::ANGLE_BIN_WIDTH_LIQUID,
          .dihedral_bin_width = AppDefaults::DIHEDRAL_BIN_WIDTH_LIQUID,
          .max_ring_size = 8,
          .smoothing = true,
          .smoothing_sigma = AppDefaults::SMOOTHING_SIGMA_LIQUID,
          .lef_cutoff = AppDefaults::LEF_CUTOFF_LIQUID,
          .enabled_calculators = {"RDF", "S(Q)", "CN", "MSD", "VACF", "VDOS", "Local Entropy"},
      },
      DomainPresetDefinition{
          .id = DomainPresetId::CrystallineSolids,
          .name = "Crystalline Solids & Semiconductors",
          .description = "High-resolution Bragg peaks, crystal symmetry, and lattice order.",
          .badge_text = "Crystalline",
          .recommended_elements = "Si, Ge, C, Cu, Al, Fe, Ga, As",
          .material_type = 2,
          .r_max = AppDefaults::R_MAX,
          .r_int_max = AppDefaults::R_INT_MAX_CRYSTAL,
          .r_bin_width = AppDefaults::R_BIN_WIDTH_CRYSTAL,
          .q_max = AppDefaults::Q_MAX,
          .q_bin_width = AppDefaults::Q_BIN_WIDTH_CRYSTAL,
          .angle_bin_width = AppDefaults::ANGLE_BIN_WIDTH_CRYSTAL,
          .dihedral_bin_width = AppDefaults::ANGLE_BIN_WIDTH_CRYSTAL,
          .max_ring_size = 12,
          .smoothing = true,
          .smoothing_sigma = AppDefaults::SMOOTHING_SIGMA_CRYSTAL,
          .lef_cutoff = AppDefaults::LEF_CUTOFF,
          .enabled_calculators = {"XRD", "RDF", "S(Q)", "PAD", "CN", "CNA", "Steinhardt"},
      },
      DomainPresetDefinition{
          .id = DomainPresetId::ChalcogenideCovalentGlasses,
          .name = "Chalcogenide & Covalent Glasses",
          .description = "Phase-change and chalcogenide networks with ring and bond-order motifs.",
          .badge_text = "Chalcogenide",
          .recommended_elements = "Ge, Sb, Te, As, Se, S",
          .material_type = 0,
          .r_max = static_cast<real_t>(16.0),
          .r_int_max = AppDefaults::R_INT_MAX,
          .r_bin_width = AppDefaults::R_BIN_WIDTH,
          .q_max = AppDefaults::Q_MAX,
          .q_bin_width = AppDefaults::Q_BIN_WIDTH,
          .angle_bin_width = AppDefaults::ANGLE_BIN_WIDTH,
          .dihedral_bin_width = AppDefaults::ANGLE_BIN_WIDTH,
          .max_ring_size = 12,
          .smoothing = true,
          .smoothing_sigma = AppDefaults::SMOOTHING_SIGMA,
          .lef_cutoff = AppDefaults::LEF_CUTOFF,
          .enabled_calculators = {"RDF", "S(Q)", "PAD", "RD", "CN", "Steinhardt"},
      },
      DomainPresetDefinition{
          .id = DomainPresetId::PolymersSoftMatter,
          .name = "Polymers & Soft Matter",
          .description = "Organic chains and soft matter with dihedral torsions and diffusion.",
          .badge_text = "Polymer / Soft",
          .recommended_elements = "C, H, O, N, S",
          .material_type = 1,
          .r_max = AppDefaults::R_MAX_LIQUID,
          .r_int_max = AppDefaults::R_INT_MAX_LIQUID,
          .r_bin_width = static_cast<real_t>(0.04),
          .q_max = AppDefaults::Q_MAX,
          .q_bin_width = AppDefaults::Q_BIN_WIDTH_LIQUID,
          .angle_bin_width = AppDefaults::ANGLE_BIN_WIDTH_LIQUID,
          .dihedral_bin_width = AppDefaults::DIHEDRAL_BIN_WIDTH_LIQUID,
          .max_ring_size = 10,
          .smoothing = true,
          .smoothing_sigma = static_cast<real_t>(0.20),
          .lef_cutoff = AppDefaults::LEF_CUTOFF_LIQUID,
          .enabled_calculators = {"RDF", "PAD", "Dihedral", "Hydrogen Bond", "MSD"},
      },
  };
  return PRESETS;
}

} // namespace

auto DomainPresetRegistry::getPresets() -> const std::vector<DomainPresetDefinition> & {
  return buildDomainPresets();
}

auto DomainPresetRegistry::getPreset(DomainPresetId preset_id) -> const DomainPresetDefinition * {
  const auto &presets = buildDomainPresets();
  const auto iter = std::ranges::find_if(
      presets, [preset_id](const auto &preset) { return preset.id == preset_id; });
  if (iter != presets.end()) {
    return &(*iter);
  }
  return nullptr;
}

auto DomainPresetRegistry::applyPreset(DomainPresetId preset_id, ProgramOptions &options) -> bool {
  const auto *preset = getPreset(preset_id);
  if (preset == nullptr) {
    return false;
  }

  options.r_max = preset->r_max;
  options.r_int_max = std::min(preset->r_int_max, preset->r_max);
  options.r_bin_width = preset->r_bin_width;
  options.q_max = preset->q_max;
  options.q_bin_width = preset->q_bin_width;
  options.angle_bin_width = preset->angle_bin_width;
  options.dihedral_bin_width = preset->dihedral_bin_width;
  options.max_ring_size = preset->max_ring_size;
  options.smoothing = preset->smoothing;
  options.smoothing_sigma = preset->smoothing_sigma;
  options.lef_cutoff = preset->lef_cutoff;
  options.material_type = preset->material_type;
  options.xrd_params.bin_width = AppDefaults::forMaterialType(preset->material_type).xrd_bin_width;

  // Update calculator toggles
  options.active_calculators.clear();
  for (const auto &calc_name : preset->enabled_calculators) {
    options.active_calculators[calc_name] = true;
  }

  return true;
}

auto DomainPresetRegistry::suggestPreset(std::span<const std::string> symbols) -> DomainPresetId {
  const auto has_any = [&symbols](std::initializer_list<std::string_view> group) {
    return std::ranges::any_of(symbols, [&group](const std::string &sym) {
      return std::ranges::find(group, std::string_view(sym)) != group.end();
    });
  };
  const auto only_from = [&symbols](std::initializer_list<std::string_view> group) {
    return std::ranges::all_of(symbols, [&group](const std::string &sym) {
      return std::ranges::find(group, std::string_view(sym)) != group.end();
    });
  };

  if (symbols.empty()) {
    return DomainPresetId::Invalid;
  }
  const bool has_oxygen = has_any({"O"});
  const bool has_hydrogen = has_any({"H"});
  if (has_oxygen && has_hydrogen && only_from({"H", "O", "C", "N"})) {
    return DomainPresetId::AqueousMolecularLiquids;
  }
  if (has_any({"C"}) && has_hydrogen && !has_oxygen && only_from({"C", "H", "N", "S", "F", "Cl"})) {
    return DomainPresetId::PolymersSoftMatter;
  }
  if (has_oxygen && has_any({"Si", "B", "Ge", "P", "Al"})) {
    return DomainPresetId::SilicateBorateGlasses;
  }
  if (has_any({"F", "Cl", "Br", "I"}) &&
      has_any({"Li", "Na", "K", "Rb", "Cs", "Mg", "Ca", "Sr", "Ba"})) {
    return DomainPresetId::MoltenSaltsIonicLiquids;
  }
  if (!has_oxygen && !has_hydrogen && has_any({"S", "Se", "Te"}) &&
      only_from({"Ge", "Sb", "As", "S", "Se", "Te", "Si", "Ga", "In"})) {
    return DomainPresetId::ChalcogenideCovalentGlasses;
  }
  if (only_from({"Si", "Ge", "C"})) {
    return DomainPresetId::CrystallineSolids;
  }
  static constexpr std::initializer_list<std::string_view> NON_METALS = {
      "H",  "He", "B",  "C",  "N",  "O",  "F",  "Ne", "Si", "P", "S",
      "Cl", "Ar", "Ge", "As", "Se", "Br", "Kr", "Sb", "Te", "I", "Xe"};
  const bool has_metal = std::ranges::any_of(symbols, [](const std::string &sym) {
    return std::ranges::find(NON_METALS, std::string_view(sym)) == NON_METALS.end();
  });
  if (has_metal && !has_oxygen && !has_hydrogen) {
    return DomainPresetId::MetallicGlassesHEAs;
  }
  return DomainPresetId::Invalid;
}

} // namespace correlation::app
