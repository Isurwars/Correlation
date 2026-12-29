/**
 * @file ScopedTempDir.hpp
 * @brief RAII unique temporary directory helper for parallel-safe CTest execution.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <atomic>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace correlation::testing {

/**
 * @brief Creates a process/thread-unique temporary directory and removes it on destruction.
 */
class ScopedTempDir {
public:
  explicit ScopedTempDir(std::string_view prefix = "correlation_test") {
    static std::atomic<std::uint64_t> counter{0U};
    const auto stamp = static_cast<std::uint64_t>(
        std::chrono::steady_clock::now().time_since_epoch().count());
    const std::uint64_t seq = counter.fetch_add(1U, std::memory_order_relaxed);

    const std::string dir_name =
        std::string(prefix) + "_" + std::to_string(stamp) + "_" + std::to_string(seq);
    path_ = std::filesystem::temp_directory_path() / dir_name;

    std::error_code err;
    std::filesystem::create_directories(path_, err);
    if (err) {
      throw std::runtime_error("ScopedTempDir failed to create " + path_.string() + ": " +
                               err.message());
    }
  }

  ~ScopedTempDir() noexcept {
    if (!path_.empty()) {
      std::error_code err;
      std::filesystem::remove_all(path_, err);
    }
  }

  ScopedTempDir(const ScopedTempDir &) = delete;
  ScopedTempDir &operator=(const ScopedTempDir &) = delete;

  ScopedTempDir(ScopedTempDir &&other) noexcept : path_(std::move(other.path_)) {
    other.path_.clear();
  }

  ScopedTempDir &operator=(ScopedTempDir &&other) noexcept {
    if (this != &other) {
      if (!path_.empty()) {
        std::error_code err;
        std::filesystem::remove_all(path_, err);
      }
      path_ = std::move(other.path_);
      other.path_.clear();
    }
    return *this;
  }

  [[nodiscard]] const std::filesystem::path &path() const noexcept { return path_; }

  [[nodiscard]] std::filesystem::path file(const std::filesystem::path &relative_path) const {
    return path_ / relative_path;
  }

  [[nodiscard]] std::filesystem::path writeFile(const std::filesystem::path &relative_path,
                                                std::string_view content) const {
    const auto target = path_ / relative_path;
    if (target.has_parent_path()) {
      std::error_code err;
      std::filesystem::create_directories(target.parent_path(), err);
    }
    std::ofstream out(target, std::ios::binary | std::ios::trunc);
    if (!out.is_open()) {
      throw std::runtime_error("ScopedTempDir failed to write " + target.string());
    }
    out.write(content.data(), static_cast<std::streamsize>(content.size()));
    return target;
  }

private:
  std::filesystem::path path_;
};

} // namespace correlation::testing
