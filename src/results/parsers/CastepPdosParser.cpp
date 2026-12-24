/**
 * @file CastepPdosParser.cpp
 * @brief Implementation of CASTEP binary `.pdos_weights` / `.pdos_bin` Fortran record parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepPdosParser.hpp"

#include <algorithm>
#include <bit>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] int32_t readI32(const char *ptr, bool big_endian) noexcept {
  uint32_t raw = 0;
  std::memcpy(&raw, ptr, sizeof(raw));
  if (big_endian != (std::endian::native == std::endian::big)) {
    raw = std::byteswap(raw);
  }
  return std::bit_cast<int32_t>(raw);
}

[[nodiscard]] double readF64(const char *ptr, bool big_endian) noexcept {
  uint64_t raw = 0;
  std::memcpy(&raw, ptr, sizeof(raw));
  if (big_endian != (std::endian::native == std::endian::big)) {
    raw = std::byteswap(raw);
  }
  return std::bit_cast<double>(raw);
}

class FortranRecordReader {
public:
  FortranRecordReader(std::ifstream &stream, bool big_endian)
      : stream_(stream), big_endian_(big_endian) {}

  [[nodiscard]] std::expected<std::vector<char>, std::string> readRawRecord() {
    char hdr[4]{};
    if (!stream_.read(hdr, 4)) {
      return std::unexpected("Unexpected EOF reading Fortran record header.");
    }
    const int32_t n_bytes = readI32(hdr, big_endian_);
    if (n_bytes < 0 || n_bytes > 512 * 1024 * 1024) {
      return std::unexpected("Invalid Fortran record length: " + std::to_string(n_bytes));
    }
    std::vector<char> buf(static_cast<size_t>(n_bytes));
    if (n_bytes > 0 && !stream_.read(buf.data(), n_bytes)) {
      return std::unexpected("Unexpected EOF reading Fortran record payload.");
    }
    char trl[4]{};
    if (!stream_.read(trl, 4)) {
      return std::unexpected("Unexpected EOF reading Fortran record trailer.");
    }
    const int32_t n_trl = readI32(trl, big_endian_);
    if (n_trl != n_bytes) {
      return std::unexpected("Fortran record length mismatch (" + std::to_string(n_bytes) +
                             " != " + std::to_string(n_trl) + ").");
    }
    return buf;
  }

  [[nodiscard]] std::expected<int32_t, std::string> readScalarInt() {
    auto rec = readRawRecord();
    if (!rec) {
      return std::unexpected(rec.error());
    }
    if (rec->size() != 4) {
      return std::unexpected("Expected 4-byte integer record, got " + std::to_string(rec->size()));
    }
    return readI32(rec->data(), big_endian_);
  }

  [[nodiscard]] std::expected<std::vector<int32_t>, std::string> readIntArray(size_t expected) {
    auto rec = readRawRecord();
    if (!rec) {
      return std::unexpected(rec.error());
    }
    if (rec->size() != expected * 4) {
      return std::unexpected("Unexpected int32 array record size.");
    }
    std::vector<int32_t> out(expected);
    for (size_t i = 0; i < expected; ++i) {
      out[i] = readI32(rec->data() + i * 4, big_endian_);
    }
    return out;
  }

  [[nodiscard]] std::expected<void, std::string> readDoubleArrayInto(double *dst, size_t expected) {
    auto rec = readRawRecord();
    if (!rec) {
      return std::unexpected(rec.error());
    }
    if (rec->size() != expected * 8) {
      return std::unexpected("Unexpected float64 array record size.");
    }
    for (size_t i = 0; i < expected; ++i) {
      dst[i] = readF64(rec->data() + i * 8, big_endian_);
    }
    return {};
  }

  [[nodiscard]] bool isBigEndian() const noexcept { return big_endian_; }

private:
  std::ifstream &stream_;
  bool big_endian_{true};
};

struct DetectedFormat {
  bool big_endian{true};
  bool has_pdos_bin_preamble{false};
};

[[nodiscard]] std::expected<DetectedFormat, std::string> detectFormat(std::ifstream &stream) {
  char hdr[4]{};
  if (!stream.read(hdr, 4)) {
    return std::unexpected("CastepPdosParser: empty or unreadable binary file.");
  }
  stream.seekg(0, std::ios::beg);

  const int32_t be_len = readI32(hdr, true);
  const int32_t le_len = readI32(hdr, false);

  if (be_len == 4) {
    return DetectedFormat{true, false};
  }
  if (be_len == 8) {
    return DetectedFormat{true, true};
  }
  if (le_len == 4) {
    return DetectedFormat{false, false};
  }
  if (le_len == 8) {
    return DetectedFormat{false, true};
  }
  return std::unexpected("CastepPdosParser: unrecognized Fortran record header.");
}

[[nodiscard]] std::vector<int> buildAtomIndices(const std::vector<int32_t> &species,
                                                const std::vector<int32_t> &ions,
                                                const CalculationResult &result) {
  const size_t n_orb = species.size();
  std::vector<int> atom_indices(n_orb, 0);

  if (result.trajectory.has_value() && result.trajectory->getFrameCount() > 0) {
    const auto &cell = result.trajectory->getFrame(0);
    std::vector<std::string> unique_species;
    std::map<std::string, std::vector<int>> species_to_atoms;
    for (size_t i = 0; i < cell.atomCount(); ++i) {
      const std::string &sym = cell.atoms()[i].element().symbol;
      if (!species_to_atoms.contains(sym)) {
        unique_species.push_back(sym);
      }
      species_to_atoms[sym].push_back(static_cast<int>(i));
    }
    for (size_t o = 0; o < n_orb; ++o) {
      const int sp = species[o] - 1;
      const int ion = ions[o] - 1;
      if (sp >= 0 && static_cast<size_t>(sp) < unique_species.size()) {
        const auto &list = species_to_atoms[unique_species[static_cast<size_t>(sp)]];
        if (ion >= 0 && static_cast<size_t>(ion) < list.size()) {
          atom_indices[o] = list[static_cast<size_t>(ion)];
        }
      }
    }
    return atom_indices;
  }

  std::map<std::pair<int32_t, int32_t>, int> pair_to_atom;
  for (size_t o = 0; o < n_orb; ++o) {
    auto [it, inserted] =
        pair_to_atom.emplace(std::make_pair(species[o], ions[o]), static_cast<int>(pair_to_atom.size()));
    atom_indices[o] = it->second;
  }
  return atom_indices;
}

[[nodiscard]] std::expected<void, std::string>
readSpinChannelWeights(FortranRecordReader &reader, PdosWeights &pdos, size_t k_slot,
                       size_t ispin) {
  if (auto sp_res = reader.readScalarInt(); !sp_res) {
    return std::unexpected(sp_res.error());
  }
  auto neig_res = reader.readScalarInt();
  if (!neig_res) {
    return std::unexpected(neig_res.error());
  }
  const auto n_k = static_cast<size_t>(pdos.num_kpoints);
  const auto n_b = static_cast<size_t>(pdos.num_bands);
  const auto n_o = static_cast<size_t>(pdos.num_orbitals);
  const auto n_eigs = static_cast<size_t>(std::max<int32_t>(0, *neig_res));

  for (size_t ib = 0; ib < n_eigs; ++ib) {
    if (ib < n_b) {
      const size_t offset = (((ispin * n_k + k_slot) * n_b) + ib) * n_o;
      if (auto status = reader.readDoubleArrayInto(pdos.weights.data() + offset, n_o); !status) {
        return std::unexpected(status.error());
      }
    } else if (auto skip = reader.readRawRecord(); !skip) {
      return std::unexpected(skip.error());
    }
  }
  return {};
}

[[nodiscard]] std::expected<void, std::string>
readKPointWeights(FortranRecordReader &reader, PdosWeights &pdos) {
  const auto n_k = static_cast<size_t>(pdos.num_kpoints);
  const auto n_s = static_cast<size_t>(pdos.num_spins);
  const auto n_b = static_cast<size_t>(pdos.num_bands);
  const auto n_o = static_cast<size_t>(pdos.num_orbitals);
  pdos.weights.assign(n_s * n_k * n_b * n_o, 0.0);

  for (size_t ik = 0; ik < n_k; ++ik) {
    auto kpt_rec = reader.readRawRecord();
    if (!kpt_rec) {
      return std::unexpected(kpt_rec.error());
    }
    size_t k_slot = ik;
    if (kpt_rec->size() >= 4) {
      const int32_t kpt_idx = readI32(kpt_rec->data(), reader.isBigEndian());
      if (kpt_idx >= 1 && static_cast<size_t>(kpt_idx) <= n_k) {
        k_slot = static_cast<size_t>(kpt_idx - 1);
      }
    }
    for (size_t ispin = 0; ispin < n_s; ++ispin) {
      if (auto status = readSpinChannelWeights(reader, pdos, k_slot, ispin); !status) {
        return std::unexpected(status.error());
      }
    }
  }
  return {};
}

} // namespace

bool CastepPdosParser::canParse(const std::filesystem::path &path) const {
  std::string ext = path.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
  return ext == ".pdos_weights" || ext == ".pdos_bin";
}

std::expected<void, std::string> CastepPdosParser::parseInto(const std::filesystem::path &path,
                                                             CalculationResult &result) const {
  std::ifstream stream(path, std::ios::binary);
  if (!stream.is_open()) {
    return std::unexpected("CastepPdosParser: cannot open file: " + path.string());
  }

  auto fmt = detectFormat(stream);
  if (!fmt) {
    return std::unexpected(fmt.error());
  }

  FortranRecordReader reader(stream, fmt->big_endian);
  if (fmt->has_pdos_bin_preamble) {
    if (auto ver = reader.readRawRecord(); !ver) {
      return std::unexpected(ver.error());
    }
    if (auto hdr = reader.readRawRecord(); !hdr) {
      return std::unexpected(hdr.error());
    }
  }

  auto nk = reader.readScalarInt();
  auto ns = reader.readScalarInt();
  auto norb = reader.readScalarInt();
  auto nb = reader.readScalarInt();
  if (!nk || !ns || !norb || !nb) {
    return std::unexpected("CastepPdosParser: failed reading PDOS header dimensions.");
  }
  if (*nk <= 0 || *ns <= 0 || *norb <= 0 || *nb <= 0) {
    return std::unexpected("CastepPdosParser: non-positive PDOS header dimensions.");
  }

  auto species = reader.readIntArray(static_cast<size_t>(*norb));
  auto ions = reader.readIntArray(static_cast<size_t>(*norb));
  auto am = reader.readIntArray(static_cast<size_t>(*norb));
  if (!species || !ions || !am) {
    return std::unexpected("CastepPdosParser: failed reading orbital metadata arrays.");
  }

  PdosWeights pdos;
  pdos.num_kpoints = *nk;
  pdos.num_spins = *ns;
  pdos.num_orbitals = *norb;
  pdos.num_bands = *nb;
  pdos.orbital_atom_index = buildAtomIndices(*species, *ions, result);
  pdos.orbital_angular_momentum.assign(am->begin(), am->end());
  pdos.orbital_magnetic_quantum.assign(static_cast<size_t>(*norb), 0);

  if (auto status = readKPointWeights(reader, pdos); !status) {
    return std::unexpected("CastepPdosParser: " + status.error());
  }

  if (result.origin == CodeOrigin::Unknown) {
    result.origin = CodeOrigin::CASTEP;
  }
  result.pdos = std::move(pdos);
  return {};
}

} // namespace correlation::results::parsers
