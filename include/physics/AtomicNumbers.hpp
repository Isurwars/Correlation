/**
 * @file AtomicNumbers.hpp
 * @brief Lightweight bidirectional mapping between IUPAC element symbols and atomic numbers
 * (1-118).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <array>
#include <string_view>

namespace correlation::physics {

inline constexpr std::array<std::string_view, 119> K_ELEMENT_SYMBOLS = {
    "X",  "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si",
    "P",  "S",  "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu",
    "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru",
    "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr",
    "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",
    "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac",
    "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf",
    "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"};

/**
 * @brief Returns IUPAC element symbol for atomic number Z (or "X" if out of range).
 */
[[nodiscard]] constexpr std::string_view symbolFromAtomicNumber(int atomic_number) noexcept {
  if (atomic_number < 1 || atomic_number >= static_cast<int>(K_ELEMENT_SYMBOLS.size())) {
    return "X";
  }
  return K_ELEMENT_SYMBOLS[static_cast<size_t>(atomic_number)];
}

/**
 * @brief Returns atomic number Z for an IUPAC element symbol (or 0 if unrecognized).
 */
[[nodiscard]] constexpr int atomicNumberFromSymbol(std::string_view symbol) noexcept {
  for (size_t z = 1U; z < K_ELEMENT_SYMBOLS.size(); ++z) {
    if (K_ELEMENT_SYMBOLS[z] == symbol) {
      return static_cast<int>(z);
    }
  }
  return 0;
}

} // namespace correlation::physics
