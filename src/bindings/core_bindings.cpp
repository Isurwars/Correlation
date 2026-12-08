#include "core_bindings.hpp"
#include "core/Atom.hpp"
#include "core/Cell.hpp"
#include "core/PropertyTable.hpp"
#include "core/Trajectory.hpp"
#include "writers/structure/BaseStructureWriter.hpp"
#include "writers/structure/StructureWriterFactory.hpp"
#include <filesystem>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using correlation::real_t;
using namespace correlation::core;

namespace {

void bindElement(const py::module_ &mod) {
  py::class_<Element>(mod, "Element", "Chemical element specification.")
      .def(py::init<>(), "Construct an empty Element.")
      .def_readwrite("symbol", &Element::symbol, "Chemical symbol (e.g., 'C', 'O', 'Fe').")
      .def_property(
          "id", [](const Element &element) { return element.id.value; },
          [](Element &element, int value) { element.id.value = value; },
          "Unique integer identifier for the element type.");
}

void bindAtom(const py::module_ &mod) {
  py::class_<Atom>(mod, "Atom", "Single atomic site with Cartesian position and chemical element.")
      .def(py::init<>(), "Construct an atom at the origin.")
      .def_property(
          "position", [](const Atom &atom) { return atom.position().array(); },
          [](Atom &atom, const std::array<real_t, 3> &pos) {
            atom.setPosition(correlation::math::Vector3<real_t>(pos));
          },
          "Cartesian position [x, y, z] in Angstroms.")
      .def_property("id", &Atom::id, &Atom::setID, "Atom identifier.")
      .def_property("element", &Atom::element, &Atom::setElement, "Chemical element metadata.");
}

py::array_t<real_t> cellGetPositions(const Cell &cell) {
  const py::module_ warnings = py::module_::import("warnings");
  warnings.attr("warn")(
      "get_positions() is deprecated, use the zero-copy .positions property instead.",
      warnings.attr("DeprecationWarning"));
  const auto &atoms = cell.atoms();
  const size_t num_atoms = atoms.size();
  py::array_t<real_t> arr({static_cast<py::ssize_t>(num_atoms), static_cast<py::ssize_t>(3)});
  auto buf = arr.mutable_unchecked<2>();
  for (size_t idx = 0; idx < num_atoms; ++idx) {
    const auto &position = atoms[idx].position();
    buf(idx, 0) = position[0];
    buf(idx, 1) = position[1];
    buf(idx, 2) = position[2];
  }
  return arr;
}

py::array_t<real_t> cellPositionsZeroCopy(const py::object &obj) {
  const auto &cell = obj.cast<const Cell &>();
  const auto &atoms = cell.atoms();
  if (atoms.empty()) {
    return {};
  }

  const py::ssize_t stride_row = sizeof(Atom);
  const py::ssize_t stride_col = sizeof(real_t);
  const auto rows = static_cast<py::ssize_t>(atoms.size());
  const py::ssize_t cols = 3;

  const real_t *ptr = atoms[0].position().begin();

  return py::array_t<real_t>({rows, cols}, {stride_row, stride_col}, ptr, obj);
}

py::array_t<real_t> cellVelocitiesZeroCopy(const py::object &obj) {
  auto &cell = obj.cast<Cell &>();
  const size_t num_atoms = cell.atomCount();
  if (num_atoms == 0) {
    return {};
  }

  cell.ensureVelocities();

  const py::ssize_t stride_row = sizeof(correlation::math::Vector3<real_t>);
  const py::ssize_t stride_col = sizeof(real_t);
  const auto rows = static_cast<py::ssize_t>(num_atoms);
  const py::ssize_t cols = 3;
  const real_t *ptr = cell.velocities()[0].begin();

  return py::array_t<real_t>({rows, cols}, {stride_row, stride_col}, ptr, obj);
}

void cellFromArrays(Cell &cell,
                    const py::array_t<real_t, py::array::c_style | py::array::forcecast> &positions,
                    const std::vector<std::string> &symbols) {
  if (positions.ndim() != 2 || positions.shape(1) != 3) {
    throw std::invalid_argument("Positions array must have shape (N, 3)");
  }
  if (static_cast<size_t>(positions.shape(0)) != symbols.size()) {
    throw std::invalid_argument("Positions count does not match symbols count");
  }

  const auto count = static_cast<size_t>(positions.shape(0));
  cell.reserveAtoms(count);
  const auto buf = positions.unchecked<2>();

  for (size_t i = 0; i < count; ++i) {
    cell.addAtom(symbols[i], correlation::math::Vector3<real_t>(buf(i, 0), buf(i, 1), buf(i, 2)));
  }
}

py::array_t<int> cellGetElementIds(const Cell &cell) {
  const auto &atoms = cell.atoms();
  const size_t num_atoms = atoms.size();
  py::array_t<int> arr(static_cast<py::ssize_t>(num_atoms));
  auto buf = arr.mutable_unchecked<1>();
  for (size_t idx = 0; idx < num_atoms; ++idx) {
    buf(idx) = atoms[idx].elementId();
  }
  return arr;
}

py::array_t<real_t> cellGetLatticeParameters(const Cell &cell) {
  const auto &lattice_parameters = cell.latticeParameters();
  py::array_t<real_t> arr(6);
  auto buf = arr.mutable_unchecked<1>();
  for (int idx = 0; idx < 6; ++idx) {
    buf(idx) = lattice_parameters.at(idx);
  }
  return arr;
}

py::array_t<real_t> cellGetLatticeVectors(const Cell &cell) {
  const auto &lattice_matrix = cell.latticeVectors();
  py::array_t<real_t> arr({static_cast<py::ssize_t>(3), static_cast<py::ssize_t>(3)});
  auto buf = arr.mutable_unchecked<2>();
  for (py::ssize_t row_idx = 0; row_idx < 3; ++row_idx) {
    for (py::ssize_t col_idx = 0; col_idx < 3; ++col_idx) {
      buf(row_idx, col_idx) = lattice_matrix[row_idx][col_idx];
    }
  }
  return arr;
}

const correlation::writers::structure::BaseStructureWriter *
resolveStructureWriter(const std::string &filepath, const std::string &format) {
  const auto &factory = correlation::writers::structure::StructureWriterFactory::instance();
  const correlation::writers::structure::BaseStructureWriter *writer = nullptr;
  if (!format.empty()) {
    writer = factory.getWriterForFormat(format);
    if (writer == nullptr) {
      writer = factory.getWriterForExtension(format);
    }
  }
  if (writer == nullptr) {
    const std::filesystem::path path(filepath);
    std::string ext = path.extension().string();
    if (ext.empty()) {
      ext = path.filename().string();
    }
    writer = factory.getWriterForExtension(ext);
  }
  return writer;
}

void cellToFile(const Cell &cell, const std::string &filepath, const std::string &format,
                bool fractional) {
  const auto *const writer = resolveStructureWriter(filepath, format);
  if (writer == nullptr) {
    throw std::runtime_error("No structure writer found for filepath: " + filepath);
  }
  writer->write(filepath, cell, {.fractional = fractional});
}

template <typename T>
py::array makeZeroCopyColumnArray(std::span<T> data, std::size_t rows, std::size_t comps,
                                  const py::handle &owner) {
  if (comps == 1U) {
    return py::array_t<T>({static_cast<py::ssize_t>(rows)},
                          {static_cast<py::ssize_t>(sizeof(T))}, data.data(), owner);
  }
  return py::array_t<T>({static_cast<py::ssize_t>(rows), static_cast<py::ssize_t>(comps)},
                        {static_cast<py::ssize_t>(comps * sizeof(T)),
                         static_cast<py::ssize_t>(sizeof(T))},
                        data.data(), owner);
}

py::array propertyColumnToArray(PropertyColumn &col, const py::handle &owner) {
  const std::size_t rows = col.rowCount();
  const std::size_t comps = col.componentCount();
  switch (col.type()) {
  case PropertyType::Float32:
  case PropertyType::Vec3f:
  case PropertyType::Quat4f:
  case PropertyType::SymTensor6f:
    return makeZeroCopyColumnArray(col.asFloat32(), rows, comps, owner);
  case PropertyType::Float64:
    return makeZeroCopyColumnArray(col.asFloat64(), rows, comps, owner);
  case PropertyType::Int32:
    return makeZeroCopyColumnArray(col.asInt32(), rows, comps, owner);
  case PropertyType::UInt8:
    return makeZeroCopyColumnArray(col.asUInt8(), rows, comps, owner);
  }
  throw std::runtime_error("Unsupported PropertyType");
}

PropertyType inferPropertyType(const py::array &arr) {
  const py::ssize_t ndim = arr.ndim();
  const py::dtype dtype = arr.dtype();
  if (ndim == 1) {
    if (dtype.is(py::dtype::of<float>())) {
      return PropertyType::Float32;
    }
    if (dtype.is(py::dtype::of<double>())) {
      return PropertyType::Float64;
    }
    if (dtype.is(py::dtype::of<std::int32_t>())) {
      return PropertyType::Int32;
    }
    if (dtype.is(py::dtype::of<std::uint8_t>())) {
      return PropertyType::UInt8;
    }
    return PropertyType::Float32;
  }
  if (ndim == 2) {
    const py::ssize_t cols = arr.shape(1);
    if (cols == 3) {
      return PropertyType::Vec3f;
    }
    if (cols == 4) {
      return PropertyType::Quat4f;
    }
    if (cols == 6) {
      return PropertyType::SymTensor6f;
    }
    throw std::invalid_argument("2D property arrays must have 3, 4, or 6 columns");
  }
  throw std::invalid_argument("Property array must be 1D or 2D");
}

template <typename T>
void copyArrayIntoSpan(const py::array &src, std::span<T> dst) {
  const auto c_arr = py::array_t<T, py::array::c_style | py::array::forcecast>::ensure(src);
  if (!c_arr || static_cast<std::size_t>(c_arr.size()) != dst.size()) {
    throw std::invalid_argument("Failed to cast NumPy array to target PropertyColumn type");
  }
  std::copy_n(c_arr.data(), dst.size(), dst.data());
}

void propertyTableSetFromArray(PropertyTable &table, const std::string &name,
                               const py::array &arr, std::optional<PropertyType> explicit_type,
                               const std::string &unit) {
  const PropertyType type = explicit_type.value_or(inferPropertyType(arr));
  const auto rows = static_cast<std::size_t>(arr.shape(0));
  auto &col = table.addColumn(name, type, rows, {}, unit);
  switch (type) {
  case PropertyType::Float32:
  case PropertyType::Vec3f:
  case PropertyType::Quat4f:
  case PropertyType::SymTensor6f:
    copyArrayIntoSpan(arr, col.asFloat32());
    return;
  case PropertyType::Float64:
    copyArrayIntoSpan(arr, col.asFloat64());
    return;
  case PropertyType::Int32:
    copyArrayIntoSpan(arr, col.asInt32());
    return;
  case PropertyType::UInt8:
    copyArrayIntoSpan(arr, col.asUInt8());
    return;
  }
}

void bindPropertyTable(const py::module_ &mod) {
  py::enum_<PropertyType>(mod, "PropertyType", "Typed SoA column layouts in PropertyTable.")
      .value("Float32", PropertyType::Float32)
      .value("Float64", PropertyType::Float64)
      .value("Int32", PropertyType::Int32)
      .value("UInt8", PropertyType::UInt8)
      .value("Vec3f", PropertyType::Vec3f)
      .value("Quat4f", PropertyType::Quat4f)
      .value("SymTensor6f", PropertyType::SymTensor6f);

  py::class_<PropertyColumn>(mod, "PropertyColumn",
                             "Single named, 64-byte aligned per-atom property column.")
      .def_property_readonly("name", &PropertyColumn::name, "Column identifier.")
      .def_property_readonly("type", &PropertyColumn::type, "Column PropertyType.")
      .def_property_readonly("row_count", &PropertyColumn::rowCount, "Number of rows.")
      .def_property_readonly("component_count", &PropertyColumn::componentCount,
                             "Number of scalar components per row.")
      .def_property_readonly("component_names", &PropertyColumn::componentNames,
                             "Component labels for multi-component columns.")
      .def_property("unit", &PropertyColumn::unit, &PropertyColumn::setUnit,
                    "Physical unit string.")
      .def_property_readonly(
          "array",
          [](const py::object &obj) {
            auto &col = obj.cast<PropertyColumn &>();
            return propertyColumnToArray(col, obj);
          },
          "Zero-copy NumPy view of this column's aligned storage.");

  py::class_<PropertyTable>(mod, "PropertyTable",
                            "Dynamic Structure-of-Arrays container for per-atom properties.")
      .def(py::init<>(), "Construct an empty PropertyTable.")
      .def("__len__", &PropertyTable::columnCount, "Number of property columns.")
      .def("__contains__",
           [](const PropertyTable &table, const std::string &name) { return table.contains(name); },
           py::arg("name"), "Check whether a named property column exists.")
      .def(
          "__getitem__",
          [](const py::object &obj, const std::string &name) {
            auto &table = obj.cast<PropertyTable &>();
            if (!table.contains(name)) {
              throw py::key_error("Property column not found: " + name);
            }
            return propertyColumnToArray(table.at(name), obj);
          },
          py::arg("name"), "Zero-copy NumPy array view for the named property column.")
      .def(
          "__setitem__",
          [](PropertyTable &table, const std::string &name, const py::array &arr) {
            propertyTableSetFromArray(table, name, arr, std::nullopt, "");
          },
          py::arg("name"), py::arg("values"),
          "Create or overwrite a property column from a 1D or 2D NumPy array.")
      .def("set", &propertyTableSetFromArray, py::arg("name"), py::arg("values"),
           py::arg("type") = std::nullopt, py::arg("unit") = "",
           "Create or overwrite a property column with optional explicit PropertyType and unit.")
      .def(
          "get_column",
          [](PropertyTable &table, const std::string &name) -> PropertyColumn & {
            if (!table.contains(name)) {
              throw py::key_error("Property column not found: " + name);
            }
            return table.at(name);
          },
          py::arg("name"), py::return_value_policy::reference_internal,
          "Get metadata and array wrapper for a named PropertyColumn.")
      .def("keys", &PropertyTable::columnNames, "List column names in insertion order.")
      .def("remove",
           [](PropertyTable &table, const std::string &name) { return table.remove(name); },
           py::arg("name"), "Remove a property column by name.")
      .def("clear", &PropertyTable::clear, "Remove all property columns.");
}

void bindCell(const py::module_ &mod) {
  py::class_<Cell>(mod, "Cell",
                   "Simulation cell containing atomic coordinates and periodic box geometry.")
      .def(py::init<>(), "Construct an empty non-periodic Cell.")
      .def(py::init<const std::array<real_t, 6> &>(), py::arg("lattice_parameters"),
           "Construct a Cell from lattice parameters [a, b, c, alpha, beta, gamma].")
      .def(py::init([](const std::array<real_t, 3> &vec_a, const std::array<real_t, 3> &vec_b,
                       const std::array<real_t, 3> &vec_c) {
             return Cell(correlation::math::Vector3<real_t>(vec_a),
                         correlation::math::Vector3<real_t>(vec_b),
                         correlation::math::Vector3<real_t>(vec_c));
           }),
           py::arg("a"), py::arg("b"), py::arg("c"),
           "Construct a Cell from three lattice vectors a, b, and c.")
      .def(
          "add_atom",
          [](Cell &cell, const std::string &symbol, const std::array<real_t, 3> &pos) -> Atom & {
            return cell.addAtom(symbol, correlation::math::Vector3<real_t>(pos));
          },
          py::arg("symbol"), py::arg("position"), py::return_value_policy::reference,
          "Add an atom with given symbol and Cartesian position to the cell.")
      .def("get_volume", &Cell::volume, "Get unit cell volume in cubic Angstroms.")
      .def_property_readonly("volume", &Cell::volume, "Unit cell volume in cubic Angstroms.")
      .def_property("energy", &Cell::getEnergy, &Cell::setEnergy,
                    "Potential energy of the cell snapshot.")
      .def_property_readonly("atom_count", &Cell::atomCount, "Number of atoms in the cell.")
      .def("__len__", &Cell::atomCount, "Number of atoms in the cell.")
      .def(
          "__iter__",
          [](const Cell &cell) {
            return py::make_iterator(cell.atoms().begin(), cell.atoms().end());
          },
          py::keep_alive<0, 1>(), "Iterate over atoms in the cell.")
      .def_property_readonly(
          "atoms", [](const Cell &cell) -> const std::vector<Atom> & { return cell.atoms(); },
          py::return_value_policy::reference_internal, "List of atoms contained in this cell.")
      .def("get_positions", &cellGetPositions,
           "Deprecated: Return all atom positions as a NumPy array. Use .positions instead.")
      .def_property_readonly("positions", &cellPositionsZeroCopy,
                             "Zero-copy access to atom positions as a (N, 3) NumPy array.")
      .def_property_readonly("velocities", &cellVelocitiesZeroCopy,
                             "Zero-copy access to atom velocities as a (N, 3) NumPy array.")
      .def("from_arrays", &cellFromArrays, py::arg("positions"), py::arg("symbols"),
           "Bulk-add atoms from a (N, 3) positions array and symbols list.")
      .def("get_element_ids", &cellGetElementIds,
           "Return element type IDs for all atoms as a NumPy array of shape (N,).")
      .def("get_lattice_parameters", &cellGetLatticeParameters,
           "Return lattice parameters [a, b, c, alpha, beta, gamma] as a NumPy array.")
      .def_property_readonly(
          "lattice_vectors", &cellGetLatticeVectors,
          "Lattice vectors as a (3, 3) NumPy array where rows are vectors a, b, and c.")
      .def_property_readonly(
          "properties",
          [](Cell &cell) -> PropertyTable & { return cell.properties(); },
          py::return_value_policy::reference_internal,
          "Dynamic SoA per-atom PropertyTable attached to this cell.")
      .def_property_readonly("has_properties", &Cell::hasProperties,
                             "True if this cell has any dynamic per-atom properties.")
      .def("to_file", &cellToFile, py::arg("filepath"), py::arg("format") = "",
           py::arg("fractional") = true,
           "Serialize the cell to an atomic structure file (e.g. POSCAR, .cell, .cif, .car).");
}

void bindTrajectory(const py::module_ &mod) {
  py::class_<Trajectory>(mod, "Trajectory", "Time-series collection of Cell simulation snapshots.")
      .def(py::init<>(), "Construct an empty trajectory.")
      .def_property("time_step", &Trajectory::getTimeStep, &Trajectory::setTimeStep,
                    "Time interval between consecutive frames.")
      .def("num_frames", &Trajectory::getFrameCount, "Number of frames in the trajectory.")
      .def("__len__", &Trajectory::getFrameCount, "Number of frames in the trajectory.")
      .def(
          "__iter__",
          [](Trajectory &trajectory) {
            auto &frames = trajectory.getFrames();
            return py::make_iterator(frames.begin(), frames.end());
          },
          py::keep_alive<0, 1>(), "Iterate over frames in the trajectory.")
      .def(
          "__getitem__",
          [](const Trajectory &trajectory, int index) -> Cell {
            const int count = static_cast<int>(trajectory.getFrameCount());
            if (index < 0) {
              index += count;
            }
            if (index < 0 || index >= count) {
              throw py::index_error("Trajectory index out of range");
            }
            return trajectory.getFrame(static_cast<size_t>(index));
          },
          py::arg("index"), "Access a frame snapshot by integer index.")
      .def("add_frame", &Trajectory::addFrame, py::arg("frame"),
           "Append a Cell frame to the trajectory.")
      .def("append", &Trajectory::addFrame, py::arg("frame"),
           "Append a Cell frame to the trajectory (alias for add_frame).")
      .def_property_readonly(
          "frames",
          [](Trajectory &trajectory) -> std::vector<Cell> & { return trajectory.getFrames(); },
          py::return_value_policy::reference_internal,
          "Direct reference to the sequence of Cell frames.");
}

} // namespace

void init_core(py::module_ &mod) {
  bindElement(mod);
  bindAtom(mod);
  bindPropertyTable(mod);
  bindCell(mod);
  bindTrajectory(mod);
}
