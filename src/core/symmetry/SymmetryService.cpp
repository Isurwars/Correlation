/**
 * @file SymmetryService.cpp
 * @brief Implementation of SymmetryService backed by vendored spglib.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/symmetry/SymmetryService.hpp"

#include <spglib.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace correlation::core::symmetry {

namespace {

constexpr std::string_view kWyckoffLetters =
    "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ";

struct SpglibInput {
  double lattice[3][3]{};
  std::vector<std::array<double, 3>> positions;
  std::vector<int> types;
  std::vector<std::string> type_to_symbol;
};

[[nodiscard]] std::expected<SpglibInput, std::string> extractSpglibInput(const Cell &cell) {
  if (cell.isEmpty()) {
    return std::unexpected("SymmetryService: input cell contains no atoms.");
  }
  if (cell.volume() <= static_cast<real_t>(1e-9)) {
    return std::unexpected("SymmetryService: input cell has non-positive volume.");
  }

  SpglibInput input;
  const auto &lv = cell.latticeVectors();
  // spglib stores lattice vectors as columns: lattice[row][col] = lv[col][row].
  for (int col = 0; col < 3; ++col) {
    for (int row = 0; row < 3; ++row) {
      input.lattice[row][col] = static_cast<double>(lv[static_cast<size_t>(col)][static_cast<size_t>(row)]);
    }
  }

  const auto &atoms = cell.atoms();
  input.positions.reserve(atoms.size());
  input.types.reserve(atoms.size());

  std::map<std::string, int> symbol_to_type;
  for (const auto &atom : atoms) {
    const auto frac = cell.inverseLatticeVectors() * atom.position();
    input.positions.push_back({static_cast<double>(frac.x()), static_cast<double>(frac.y()),
                               static_cast<double>(frac.z())});

    const std::string &sym = atom.element().symbol;
    auto [it, inserted] = symbol_to_type.emplace(sym, static_cast<int>(input.type_to_symbol.size()) + 1);
    if (inserted) {
      input.type_to_symbol.push_back(sym);
    }
    input.types.push_back(it->second);
  }

  return input;
}

[[nodiscard]] Cell buildCellFromSpglib(const double lattice[3][3],
                                       const std::vector<std::array<double, 3>> &positions,
                                       const std::vector<int> &types, int num_atoms,
                                       const std::vector<std::string> &type_to_symbol) {
  math::Vector3<real_t> vec_a{static_cast<real_t>(lattice[0][0]),
                              static_cast<real_t>(lattice[1][0]),
                              static_cast<real_t>(lattice[2][0])};
  math::Vector3<real_t> vec_b{static_cast<real_t>(lattice[0][1]),
                              static_cast<real_t>(lattice[1][1]),
                              static_cast<real_t>(lattice[2][1])};
  math::Vector3<real_t> vec_c{static_cast<real_t>(lattice[0][2]),
                              static_cast<real_t>(lattice[1][2]),
                              static_cast<real_t>(lattice[2][2])};

  // Ensure right-handed lattice basis for Cell's positive-volume invariant.
  if (math::determinant(math::Matrix3<real_t>(vec_a, vec_b, vec_c)) < static_cast<real_t>(0.0)) {
    vec_c = -vec_c;
  }

  Cell result(vec_a, vec_b, vec_c);
  for (int i = 0; i < num_atoms; ++i) {
    const int type_id = types[static_cast<size_t>(i)];
    const std::string &sym = type_to_symbol.at(static_cast<size_t>(type_id - 1));
    const auto &f = positions[static_cast<size_t>(i)];
    const math::Vector3<real_t> frac{static_cast<real_t>(f[0]), static_cast<real_t>(f[1]),
                                     static_cast<real_t>(f[2])};
    result.addAtom(sym, result.latticeVectors() * frac);
  }
  return result;
}

[[nodiscard]] std::string spglibErrorMessage(std::string_view context) {
  const SpglibError err = spg_get_error_code();
  const char *msg = spg_get_error_message(err);
  return std::string(context) + ": " + (msg != nullptr ? std::string(msg) : "unknown spglib error");
}

[[nodiscard]] std::string wyckoffLetterFromIndex(int idx) {
  if (idx >= 0 && static_cast<size_t>(idx) < kWyckoffLetters.size()) {
    return std::string(1, kWyckoffLetters[static_cast<size_t>(idx)]);
  }
  return "?";
}

[[nodiscard]] BravaisLattice classifyOrthorhombic(char centering) noexcept {
  switch (centering) {
  case 'I':
    return BravaisLattice::OrthorhombicI;
  case 'F':
    return BravaisLattice::OrthorhombicF;
  case 'A':
  case 'B':
  case 'C':
    return BravaisLattice::OrthorhombicC;
  default:
    return BravaisLattice::OrthorhombicP;
  }
}

[[nodiscard]] BravaisLattice classifyCubic(char centering) noexcept {
  if (centering == 'I') {
    return BravaisLattice::CubicI;
  }
  if (centering == 'F') {
    return BravaisLattice::CubicF;
  }
  return BravaisLattice::CubicP;
}

} // namespace

std::expected<SymmetryDataset, std::string> SymmetryService::analyze(const Cell &cell,
                                                                     double symprec,
                                                                     double angle_tolerance) {
  auto input_res = extractSpglibInput(cell);
  if (!input_res) {
    return std::unexpected(input_res.error());
  }
  auto &input = *input_res;

  std::unique_ptr<SpglibDataset, decltype(&spg_free_dataset)> raw(
      spg_get_dataset_with_hall_number(
          input.lattice,
          reinterpret_cast<double (*)[3]>(input.positions.data()),
          input.types.data(), static_cast<int>(input.types.size()), 0, symprec),
      &spg_free_dataset);

  if (angle_tolerance > 0.0) {
    raw.reset(spgat_get_dataset(input.lattice,
                                reinterpret_cast<double (*)[3]>(input.positions.data()),
                                input.types.data(), static_cast<int>(input.types.size()), symprec,
                                angle_tolerance));
  }

  if (!raw) {
    return std::unexpected(spglibErrorMessage("SymmetryService::analyze"));
  }

  SymmetryDataset ds;
  ds.spacegroup_number = raw->spacegroup_number;
  ds.hall_number = raw->hall_number;
  ds.international_symbol = raw->international_symbol;
  ds.hall_symbol = raw->hall_symbol;
  ds.pointgroup_symbol = raw->pointgroup_symbol;
  ds.crystal_system = classifyCrystalSystem(ds.spacegroup_number);
  ds.bravais_lattice = classifyBravaisLattice(ds.spacegroup_number, ds.international_symbol);

  ds.operations.reserve(static_cast<size_t>(raw->n_operations));
  for (int i = 0; i < raw->n_operations; ++i) {
    SymmetryOperation op;
    for (int r = 0; r < 3; ++r) {
      op.translation[static_cast<size_t>(r)] = raw->translations[i][r];
      for (int c = 0; c < 3; ++c) {
        op.rotation[static_cast<size_t>(r)][static_cast<size_t>(c)] = raw->rotations[i][r][c];
      }
    }
    ds.operations.push_back(op);
  }

  ds.wyckoffs.reserve(static_cast<size_t>(raw->n_atoms));
  ds.equivalent_atoms.reserve(static_cast<size_t>(raw->n_atoms));
  for (int i = 0; i < raw->n_atoms; ++i) {
    ds.wyckoffs.push_back(wyckoffLetterFromIndex(raw->wyckoffs[i]));
    ds.equivalent_atoms.push_back(raw->equivalent_atoms[i]);
  }

  for (int r = 0; r < 3; ++r) {
    ds.origin_shift[static_cast<size_t>(r)] = raw->origin_shift[r];
    for (int c = 0; c < 3; ++c) {
      ds.transformation_matrix[static_cast<size_t>(r)][static_cast<size_t>(c)] =
          raw->transformation_matrix[r][c];
    }
  }

  return ds;
}

std::expected<Cell, std::string> SymmetryService::findPrimitive(const Cell &cell, double symprec,
                                                                double angle_tolerance) {
  return standardizeCell(cell, true, false, symprec, angle_tolerance);
}

std::expected<Cell, std::string> SymmetryService::standardizeCell(const Cell &cell,
                                                                  bool to_primitive,
                                                                  bool no_idealize, double symprec,
                                                                  double angle_tolerance) {
  auto input_res = extractSpglibInput(cell);
  if (!input_res) {
    return std::unexpected(input_res.error());
  }
  auto &input = *input_res;

  // spg_standardize_cell can expand a primitive cell up to 4x (e.g. F-centered conventional cell).
  const size_t orig_count = input.types.size();
  const size_t buffer_cap = std::max<size_t>(orig_count * 4, 16);
  input.positions.resize(buffer_cap, {0.0, 0.0, 0.0});
  input.types.resize(buffer_cap, 0);

  const int prim_flag = to_primitive ? 1 : 0;
  const int no_ideal_flag = no_idealize ? 1 : 0;
  const int num_out =
      (angle_tolerance > 0.0)
          ? spgat_standardize_cell(input.lattice,
                                   reinterpret_cast<double (*)[3]>(input.positions.data()),
                                   input.types.data(), static_cast<int>(orig_count), prim_flag,
                                   no_ideal_flag, symprec, angle_tolerance)
          : spg_standardize_cell(input.lattice,
                                 reinterpret_cast<double (*)[3]>(input.positions.data()),
                                 input.types.data(), static_cast<int>(orig_count), prim_flag,
                                 no_ideal_flag, symprec);

  if (num_out <= 0) {
    return std::unexpected(spglibErrorMessage("SymmetryService::standardizeCell"));
  }

  return buildCellFromSpglib(input.lattice, input.positions, input.types, num_out,
                             input.type_to_symbol);
}

std::expected<Cell, std::string> SymmetryService::niggliReduce(const Cell &cell, double eps) {
  auto input_res = extractSpglibInput(cell);
  if (!input_res) {
    return std::unexpected(input_res.error());
  }
  auto &input = *input_res;

  if (spg_niggli_reduce(input.lattice, eps) == 0) {
    return std::unexpected(spglibErrorMessage("SymmetryService::niggliReduce"));
  }

  math::Vector3<real_t> vec_a{static_cast<real_t>(input.lattice[0][0]),
                              static_cast<real_t>(input.lattice[1][0]),
                              static_cast<real_t>(input.lattice[2][0])};
  math::Vector3<real_t> vec_b{static_cast<real_t>(input.lattice[0][1]),
                              static_cast<real_t>(input.lattice[1][1]),
                              static_cast<real_t>(input.lattice[2][1])};
  math::Vector3<real_t> vec_c{static_cast<real_t>(input.lattice[0][2]),
                              static_cast<real_t>(input.lattice[1][2]),
                              static_cast<real_t>(input.lattice[2][2])};
  if (math::determinant(math::Matrix3<real_t>(vec_a, vec_b, vec_c)) < static_cast<real_t>(0.0)) {
    vec_c = -vec_c;
  }

  Cell reduced(vec_a, vec_b, vec_c);
  for (const auto &atom : cell.atoms()) {
    reduced.addAtom(atom.element().symbol, atom.position());
  }
  reduced.wrapPositions();
  return reduced;
}

std::expected<IrreducibleKMesh, std::string>
SymmetryService::getIrreducibleKMesh(const Cell &cell, const std::array<int, 3> &mesh,
                                     const std::array<int, 3> &is_shift, bool is_time_reversal,
                                     double symprec) {
  if (mesh[0] <= 0 || mesh[1] <= 0 || mesh[2] <= 0) {
    return std::unexpected("SymmetryService::getIrreducibleKMesh: mesh dimensions must be > 0.");
  }

  auto input_res = extractSpglibInput(cell);
  if (!input_res) {
    return std::unexpected(input_res.error());
  }
  auto &input = *input_res;

  const int total_pts = mesh[0] * mesh[1] * mesh[2];
  std::vector<std::array<int, 3>> grid_address(static_cast<size_t>(total_pts));
  std::vector<int> ir_mapping_table(static_cast<size_t>(total_pts));

  const int num_ir = spg_get_ir_reciprocal_mesh(
      reinterpret_cast<int (*)[3]>(grid_address.data()), ir_mapping_table.data(), mesh.data(),
      is_shift.data(), is_time_reversal ? 1 : 0, input.lattice,
      reinterpret_cast<double (*)[3]>(input.positions.data()), input.types.data(),
      static_cast<int>(input.types.size()), symprec);

  if (num_ir <= 0) {
    return std::unexpected(spglibErrorMessage("SymmetryService::getIrreducibleKMesh"));
  }

  std::map<int, int> counts;
  for (int mapped_idx : ir_mapping_table) {
    ++counts[mapped_idx];
  }

  IrreducibleKMesh result;
  result.mesh = mesh;
  result.is_shift = is_shift;
  result.total_grid_points = total_pts;
  result.kpoints.reserve(counts.size());
  result.weights.reserve(counts.size());
  result.multiplicities.reserve(counts.size());

  const double inv_total = 1.0 / static_cast<double>(total_pts);
  for (const auto &[grid_idx, mult] : counts) {
    const auto &addr = grid_address[static_cast<size_t>(grid_idx)];
    std::array<double, 3> kpt{};
    for (size_t d = 0; d < 3; ++d) {
      kpt[d] = (static_cast<double>(addr[d]) + 0.5 * static_cast<double>(is_shift[d])) /
               static_cast<double>(mesh[d]);
    }
    result.kpoints.push_back(kpt);
    result.multiplicities.push_back(mult);
    result.weights.push_back(static_cast<double>(mult) * inv_total);
  }

  return result;
}

CrystalSystem SymmetryService::classifyCrystalSystem(int spacegroup_number) noexcept {
  if (spacegroup_number <= 2) {
    return CrystalSystem::Triclinic;
  }
  if (spacegroup_number <= 15) {
    return CrystalSystem::Monoclinic;
  }
  if (spacegroup_number <= 74) {
    return CrystalSystem::Orthorhombic;
  }
  if (spacegroup_number <= 142) {
    return CrystalSystem::Tetragonal;
  }
  if (spacegroup_number <= 167) {
    return CrystalSystem::Trigonal;
  }
  if (spacegroup_number <= 194) {
    return CrystalSystem::Hexagonal;
  }
  return CrystalSystem::Cubic;
}

BravaisLattice SymmetryService::classifyBravaisLattice(int spacegroup_number,
                                                       std::string_view international_symbol) noexcept {
  const char centering = international_symbol.empty() ? 'P' : international_symbol.front();
  const CrystalSystem sys = classifyCrystalSystem(spacegroup_number);

  switch (sys) {
  case CrystalSystem::Triclinic:
    return BravaisLattice::TriclinicP;
  case CrystalSystem::Monoclinic:
    return (centering == 'C' || centering == 'A' || centering == 'I') ? BravaisLattice::MonoclinicC
                                                                      : BravaisLattice::MonoclinicP;
  case CrystalSystem::Orthorhombic:
    return classifyOrthorhombic(centering);
  case CrystalSystem::Tetragonal:
    return (centering == 'I') ? BravaisLattice::TetragonalI : BravaisLattice::TetragonalP;
  case CrystalSystem::Trigonal:
    return (centering == 'R') ? BravaisLattice::RhombohedralR : BravaisLattice::HexagonalP;
  case CrystalSystem::Hexagonal:
    return BravaisLattice::HexagonalP;
  case CrystalSystem::Cubic:
    return classifyCubic(centering);
  }
  return BravaisLattice::TriclinicP;
}

std::string_view SymmetryService::toString(CrystalSystem system) noexcept {
  switch (system) {
  case CrystalSystem::Triclinic:
    return "Triclinic";
  case CrystalSystem::Monoclinic:
    return "Monoclinic";
  case CrystalSystem::Orthorhombic:
    return "Orthorhombic";
  case CrystalSystem::Tetragonal:
    return "Tetragonal";
  case CrystalSystem::Trigonal:
    return "Trigonal";
  case CrystalSystem::Hexagonal:
    return "Hexagonal";
  case CrystalSystem::Cubic:
    return "Cubic";
  }
  return "Unknown";
}

std::string_view SymmetryService::toString(BravaisLattice lattice) noexcept {
  switch (lattice) {
  case BravaisLattice::TriclinicP:
    return "aP";
  case BravaisLattice::MonoclinicP:
    return "mP";
  case BravaisLattice::MonoclinicC:
    return "mS";
  case BravaisLattice::OrthorhombicP:
    return "oP";
  case BravaisLattice::OrthorhombicC:
    return "oS";
  case BravaisLattice::OrthorhombicI:
    return "oI";
  case BravaisLattice::OrthorhombicF:
    return "oF";
  case BravaisLattice::TetragonalP:
    return "tP";
  case BravaisLattice::TetragonalI:
    return "tI";
  case BravaisLattice::RhombohedralR:
    return "hR";
  case BravaisLattice::HexagonalP:
    return "hP";
  case BravaisLattice::CubicP:
    return "cP";
  case BravaisLattice::CubicI:
    return "cI";
  case BravaisLattice::CubicF:
    return "cF";
  }
  return "aP";
}

} // namespace correlation::core::symmetry
