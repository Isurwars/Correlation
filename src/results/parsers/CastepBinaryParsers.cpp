/**
 * @file CastepBinaryParsers.cpp
 * @brief Implementation of Fortran sequential unformatted `.pdos_bin` and `.elnes_bin` parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepBinaryParsers.hpp"

#include <algorithm>
#include <bit>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::string lowerExt(const std::filesystem::path &path) {
  std::string ext = path.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return ext;
}

template <typename T> [[nodiscard]] T swapEndian(T val) noexcept {
  if constexpr (sizeof(T) == 4U) {
    const auto raw = std::bit_cast<std::uint32_t>(val);
    return std::bit_cast<T>(std::byteswap(raw));
  } else if constexpr (sizeof(T) == 8U) {
    const auto raw = std::bit_cast<std::uint64_t>(val);
    return std::bit_cast<T>(std::byteswap(raw));
  } else {
    return val;
  }
}

class FortranRecordReader {
public:
  explicit FortranRecordReader(std::vector<char> bytes) : buf_(std::move(bytes)) {
    detectEndianness();
  }

  [[nodiscard]] bool readRecord(std::vector<char> &payload) {
    if (offset_ + 4U > buf_.size()) {
      return false;
    }
    const std::uint32_t len = readU32(offset_);
    if (len > buf_.size() || offset_ + 4U + len + 4U > buf_.size()) {
      return false;
    }
    const std::uint32_t tail = readU32(offset_ + 4U + len);
    if (tail != len) {
      return false;
    }
    payload.assign(buf_.begin() + static_cast<std::ptrdiff_t>(offset_ + 4U),
                   buf_.begin() + static_cast<std::ptrdiff_t>(offset_ + 4U + len));
    offset_ += 8U + len;
    return true;
  }

  [[nodiscard]] std::int32_t unpackI32(const std::vector<char> &rec, std::size_t byte_off) const {
    std::int32_t val = 0;
    std::memcpy(&val, rec.data() + byte_off, sizeof(val));
    return swap_bytes_ ? swapEndian(val) : val;
  }

  [[nodiscard]] double unpackF64(const std::vector<char> &rec, std::size_t byte_off) const {
    double val = 0.0;
    std::memcpy(&val, rec.data() + byte_off, sizeof(val));
    return swap_bytes_ ? swapEndian(val) : val;
  }

  [[nodiscard]] std::size_t totalBytes() const noexcept { return buf_.size(); }

private:
  [[nodiscard]] std::uint32_t readU32(std::size_t pos) const noexcept {
    std::uint32_t val = 0U;
    std::memcpy(&val, buf_.data() + pos, sizeof(val));
    return swap_bytes_ ? std::byteswap(val) : val;
  }

  void detectEndianness() noexcept {
    if (buf_.size() < 8U) {
      return;
    }
    std::uint32_t native_len = 0U;
    std::memcpy(&native_len, buf_.data(), sizeof(native_len));
    if (native_len <= buf_.size() - 8U) {
      std::uint32_t native_tail = 0U;
      std::memcpy(&native_tail, buf_.data() + 4U + native_len, sizeof(native_tail));
      if (native_tail == native_len) {
        swap_bytes_ = false;
        return;
      }
    }
    const std::uint32_t swapped_len = std::byteswap(native_len);
    if (swapped_len <= buf_.size() - 8U) {
      std::uint32_t tail = 0U;
      std::memcpy(&tail, buf_.data() + 4U + swapped_len, sizeof(tail));
      if (std::byteswap(tail) == swapped_len) {
        swap_bytes_ = true;
      }
    }
  }

  std::vector<char> buf_;
  std::size_t offset_{0U};
  bool swap_bytes_{false};
};

[[nodiscard]] std::expected<std::vector<char>, std::string>
loadBinaryFile(const std::filesystem::path &path) {
  std::ifstream input(path, std::ios::binary | std::ios::ate);
  if (!input.is_open()) {
    return std::unexpected("CastepBinaryParsers: failed to open " + path.string());
  }
  const auto file_size = input.tellg();
  if (file_size <= 0) {
    return std::unexpected("CastepBinaryParsers: empty binary file " + path.string());
  }
  std::vector<char> buf(static_cast<std::size_t>(file_size));
  input.seekg(0, std::ios::beg);
  if (!input.read(buf.data(), file_size)) {
    return std::unexpected("CastepBinaryParsers: read failure on " + path.string());
  }
  return buf;
}

[[nodiscard]] bool readIntRecord(FortranRecordReader &reader, std::int32_t &out_val) {
  std::vector<char> rec;
  if (!reader.readRecord(rec) || rec.size() < 4U) {
    return false;
  }
  out_val = reader.unpackI32(rec, 0U);
  return true;
}

[[nodiscard]] bool readIntArrayRecord(FortranRecordReader &reader, std::size_t count,
                                      std::vector<int> &out_vec) {
  std::vector<char> rec;
  if (!reader.readRecord(rec) || rec.size() < count * 4U) {
    return false;
  }
  out_vec.resize(count);
  for (std::size_t idx = 0U; idx < count; ++idx) {
    out_vec[idx] = reader.unpackI32(rec, idx * 4U);
  }
  return true;
}

[[nodiscard]] std::expected<void, std::string>
readSpinBandWeights(FortranRecordReader &reader, PdosWeights &pdos, int kpt, int spin) {
  std::int32_t spin_id = 0;
  std::int32_t nbands_k = 0;
  if (!readIntRecord(reader, spin_id) || !readIntRecord(reader, nbands_k)) {
    return std::unexpected("CastepPdosBinParser: truncated spin/band count record.");
  }
  const auto n_orbs_u = static_cast<std::size_t>(pdos.num_orbitals);
  const int limit = std::min(nbands_k, pdos.num_bands);
  for (int band = 0; band < limit; ++band) {
    std::vector<char> w_rec;
    if (!reader.readRecord(w_rec) || w_rec.size() < n_orbs_u * 8U) {
      return std::unexpected("CastepPdosBinParser: truncated PDOS weight record.");
    }
    const std::size_t base =
        (((static_cast<std::size_t>(spin) * static_cast<std::size_t>(pdos.num_kpoints) +
           static_cast<std::size_t>(kpt)) *
              static_cast<std::size_t>(pdos.num_bands) +
          static_cast<std::size_t>(band)) *
         n_orbs_u);
    for (std::size_t orb = 0U; orb < n_orbs_u; ++orb) {
      pdos.weights[base + orb] = reader.unpackF64(w_rec, orb * 8U);
    }
  }
  for (int extra = limit; extra < nbands_k; ++extra) {
    std::vector<char> discard;
    if (!reader.readRecord(discard)) {
      return std::unexpected("CastepPdosBinParser: truncated excess band record.");
    }
  }
  return {};
}

[[nodiscard]] std::expected<void, std::string> readPdosWeightsLoop(FortranRecordReader &reader,
                                                                   PdosWeights &pdos) {
  for (int kpt = 0; kpt < pdos.num_kpoints; ++kpt) {
    std::vector<char> kpt_rec;
    if (!reader.readRecord(kpt_rec)) {
      return std::unexpected("CastepPdosBinParser: truncated k-point record.");
    }
    for (int spin = 0; spin < pdos.num_spins; ++spin) {
      if (const auto res = readSpinBandWeights(reader, pdos, kpt, spin); !res.has_value()) {
        return res;
      }
    }
  }
  return {};
}

[[nodiscard]] std::optional<std::size_t> checkedWeightCount(std::size_t n_spins, std::size_t n_kpts,
                                                            std::size_t n_bands, std::size_t n_orbs,
                                                            std::size_t max_doubles) noexcept {
  constexpr std::size_t MAX_SZ = std::numeric_limits<std::size_t>::max();
  if (n_spins == 0U || n_kpts == 0U || n_bands == 0U || n_orbs == 0U) {
    return std::nullopt;
  }
  if (n_spins > MAX_SZ / n_kpts) {
    return std::nullopt;
  }
  const std::size_t sk_prod = n_spins * n_kpts;
  if (sk_prod > MAX_SZ / n_bands) {
    return std::nullopt;
  }
  const std::size_t skb_prod = sk_prod * n_bands;
  if (skb_prod > MAX_SZ / n_orbs) {
    return std::nullopt;
  }
  const std::size_t total = skb_prod * n_orbs;
  if (total > max_doubles) {
    return std::nullopt;
  }
  return total;
}

} // namespace

bool CastepPdosBinParser::canParse(const std::filesystem::path &path) const {
  return lowerExt(path) == ".pdos_bin";
}

std::expected<void, std::string> CastepPdosBinParser::parseInto(const std::filesystem::path &path,
                                                                CalculationResult &target) const {
  auto bytes_res = loadBinaryFile(path);
  if (!bytes_res.has_value()) {
    return std::unexpected(bytes_res.error());
  }
  FortranRecordReader reader(std::move(bytes_res.value()));

  std::vector<char> version_rec;
  std::vector<char> header_rec;
  if (!reader.readRecord(version_rec) || !reader.readRecord(header_rec)) {
    return std::unexpected("CastepPdosBinParser: truncated header in " + path.string());
  }

  std::int32_t num_kpts = 0;
  std::int32_t num_spins = 0;
  std::int32_t num_orbs = 0;
  std::int32_t max_bands = 0;
  if (!readIntRecord(reader, num_kpts) || !readIntRecord(reader, num_spins) ||
      !readIntRecord(reader, num_orbs) || !readIntRecord(reader, max_bands)) {
    return std::unexpected("CastepPdosBinParser: failed reading dimension records.");
  }
  if (num_kpts <= 0 || num_spins <= 0 || num_orbs <= 0 || max_bands <= 0) {
    return std::unexpected("CastepPdosBinParser: invalid non-positive dimensions.");
  }

  std::vector<int> species;
  std::vector<int> ion_indices;
  std::vector<int> am_channels;
  const auto n_orbs_u = static_cast<std::size_t>(num_orbs);
  if (!readIntArrayRecord(reader, n_orbs_u, species) ||
      !readIntArrayRecord(reader, n_orbs_u, ion_indices) ||
      !readIntArrayRecord(reader, n_orbs_u, am_channels)) {
    return std::unexpected("CastepPdosBinParser: failed reading orbital metadata arrays.");
  }

  PdosWeights pdos{};
  pdos.num_kpoints = num_kpts;
  pdos.num_spins = num_spins;
  pdos.num_bands = max_bands;
  pdos.num_orbitals = num_orbs;
  pdos.orbital_atom_index.resize(n_orbs_u, 0);
  pdos.orbital_angular_momentum = am_channels;
  pdos.orbital_magnetic_quantum.assign(n_orbs_u, 0);
  for (std::size_t idx = 0U; idx < n_orbs_u; ++idx) {
    pdos.orbital_atom_index[idx] = (ion_indices[idx] > 0) ? (ion_indices[idx] - 1) : 0;
  }
  const auto total_weights =
      checkedWeightCount(static_cast<std::size_t>(num_spins), static_cast<std::size_t>(num_kpts),
                         static_cast<std::size_t>(max_bands), n_orbs_u, reader.totalBytes() / 8U);
  if (!total_weights.has_value()) {
    return std::unexpected("CastepPdosBinParser: weight matrix dimensions exceed file size.");
  }
  pdos.weights.assign(total_weights.value(), 0.0);
  if (const auto loop_res = readPdosWeightsLoop(reader, pdos); !loop_res.has_value()) {
    return std::unexpected(loop_res.error());
  }

  if (target.origin == CodeOrigin::Unknown) {
    target.origin = CodeOrigin::CASTEP;
  }
  target.pdos = std::move(pdos);
  return {};
}

bool CastepElnesBinParser::canParse(const std::filesystem::path &path) const {
  return lowerExt(path) == ".elnes_bin";
}

std::expected<void, std::string> CastepElnesBinParser::parseInto(const std::filesystem::path &path,
                                                                 CalculationResult &target) const {
  auto bytes_res = loadBinaryFile(path);
  if (!bytes_res.has_value()) {
    return std::unexpected(bytes_res.error());
  }
  FortranRecordReader reader(std::move(bytes_res.value()));

  std::vector<char> rec;
  std::size_t record_count = 0U;
  std::size_t total_doubles = 0U;
  while (reader.readRecord(rec)) {
    ++record_count;
    total_doubles += rec.size() / 8U;
  }
  if (record_count == 0U) {
    return std::unexpected("CastepElnesBinParser: no valid Fortran records in " + path.string());
  }

  if (target.origin == CodeOrigin::Unknown) {
    target.origin = CodeOrigin::CASTEP;
  }
  target.metadata["elnes_bin_records"] = std::to_string(record_count);
  target.metadata["elnes_bin_values"] = std::to_string(total_doubles);
  return {};
}

bool CastepOmeBinParser::canParse(const std::filesystem::path &path) const {
  return lowerExt(path) == ".ome_bin";
}

std::expected<void, std::string> CastepOmeBinParser::parseInto(const std::filesystem::path &path,
                                                               CalculationResult &target) const {
  auto bytes_res = loadBinaryFile(path);
  if (!bytes_res.has_value()) {
    return std::unexpected(bytes_res.error());
  }
  FortranRecordReader reader(std::move(bytes_res.value()));

  std::vector<char> rec;
  std::size_t record_count = 0U;
  std::size_t total_complex = 0U;
  double version = 0.0;
  if (reader.readRecord(rec)) {
    ++record_count;
    if (rec.size() >= 8U) {
      version = reader.unpackF64(rec, 0U);
    }
  }
  while (reader.readRecord(rec)) {
    ++record_count;
    total_complex += rec.size() / 16U;
  }
  if (record_count == 0U) {
    return std::unexpected("CastepOmeBinParser: no valid Fortran records in " + path.string());
  }

  if (target.origin == CodeOrigin::Unknown) {
    target.origin = CodeOrigin::CASTEP;
  }
  target.metadata["ome_bin_version"] = std::to_string(version);
  target.metadata["ome_bin_records"] = std::to_string(record_count);
  target.metadata["ome_bin_complex_elements"] = std::to_string(total_complex);
  return {};
}

} // namespace correlation::results::parsers
