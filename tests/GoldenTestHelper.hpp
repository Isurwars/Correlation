// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file GoldenTestHelper.hpp
 * @brief Zero-dependency JSON golden-file reader, writer, and tolerance comparator.
 */
#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "math/Precision.hpp"

#include <cctype>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::testing {

struct GoldenHistogram {
  std::vector<double> bins;
  std::map<std::string, std::vector<double>> partials;
};

struct GoldenSnapshot {
  std::map<std::string, GoldenHistogram> histograms;
  std::map<std::string, double> scalars;
};

struct GoldenTolerance {
  double abs_tol = 5e-4;
  double rel_tol = 5e-4;
};

namespace detail {

class JsonCursor {
public:
  explicit JsonCursor(std::string_view text) noexcept : text_(text) {}

  void skipWhitespace() noexcept {
    while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_])) != 0) {
      ++pos_;
    }
  }

  [[nodiscard]] bool tryConsume(char expected) noexcept {
    skipWhitespace();
    if (pos_ < text_.size() && text_[pos_] == expected) {
      ++pos_;
      return true;
    }
    return false;
  }

  void expect(char expected) {
    if (!tryConsume(expected)) {
      throw std::runtime_error(std::string("Golden JSON parse error: expected '") + expected +
                               "' at offset " + std::to_string(pos_));
    }
  }

  std::string parseString() {
    expect('"');
    std::string out;
    while (pos_ < text_.size()) {
      const char chr = text_[pos_++];
      if (chr == '"') {
        return out;
      }
      if (chr == '\\') {
        if (pos_ >= text_.size()) {
          throw std::runtime_error("Golden JSON parse error: unterminated escape");
        }
        const char esc = text_[pos_++];
        out.push_back(esc);
      } else {
        out.push_back(chr);
      }
    }
    throw std::runtime_error("Golden JSON parse error: unterminated string");
  }

  double parseNumber() {
    skipWhitespace();
    const std::size_t start = pos_;
    while (pos_ < text_.size()) {
      const char chr = text_[pos_];
      const bool is_num_char = (std::isdigit(static_cast<unsigned char>(chr)) != 0) || chr == '-' ||
                               chr == '+' || chr == '.' || chr == 'e' || chr == 'E';
      if (!is_num_char) {
        break;
      }
      ++pos_;
    }
    if (pos_ == start) {
      throw std::runtime_error("Golden JSON parse error: expected number at offset " +
                               std::to_string(pos_));
    }
    double val = 0.0;
    const auto *begin_ptr = text_.data() + start;
    const auto *end_ptr = text_.data() + pos_;
    const auto [ptr, err] = std::from_chars(begin_ptr, end_ptr, val);
    if (err != std::errc{} || ptr != end_ptr) {
      throw std::runtime_error("Golden JSON parse error: invalid number at offset " +
                               std::to_string(start));
    }
    return val;
  }

private:
  std::string_view text_;
  std::size_t pos_ = 0;
};

inline std::vector<double> parseNumberArray(JsonCursor &cursor) {
  cursor.expect('[');
  std::vector<double> out;
  if (cursor.tryConsume(']')) {
    return out;
  }
  while (true) {
    out.push_back(cursor.parseNumber());
    if (cursor.tryConsume(']')) {
      return out;
    }
    cursor.expect(',');
  }
}

inline std::map<std::string, std::vector<double>> parsePartialsMap(JsonCursor &cursor) {
  cursor.expect('{');
  std::map<std::string, std::vector<double>> out;
  if (cursor.tryConsume('}')) {
    return out;
  }
  while (true) {
    std::string key = cursor.parseString();
    cursor.expect(':');
    out.emplace(std::move(key), parseNumberArray(cursor));
    if (cursor.tryConsume('}')) {
      return out;
    }
    cursor.expect(',');
  }
}

inline GoldenHistogram parseHistogram(JsonCursor &cursor) {
  cursor.expect('{');
  GoldenHistogram hist;
  if (cursor.tryConsume('}')) {
    return hist;
  }
  while (true) {
    const std::string field = cursor.parseString();
    cursor.expect(':');
    if (field == "bins") {
      hist.bins = parseNumberArray(cursor);
    } else if (field == "partials") {
      hist.partials = parsePartialsMap(cursor);
    } else {
      throw std::runtime_error("Golden JSON parse error: unknown histogram field " + field);
    }
    if (cursor.tryConsume('}')) {
      return hist;
    }
    cursor.expect(',');
  }
}

inline std::map<std::string, GoldenHistogram> parseHistogramsMap(JsonCursor &cursor) {
  cursor.expect('{');
  std::map<std::string, GoldenHistogram> out;
  if (cursor.tryConsume('}')) {
    return out;
  }
  while (true) {
    std::string key = cursor.parseString();
    cursor.expect(':');
    out.emplace(std::move(key), parseHistogram(cursor));
    if (cursor.tryConsume('}')) {
      return out;
    }
    cursor.expect(',');
  }
}

inline std::map<std::string, double> parseScalarsMap(JsonCursor &cursor) {
  cursor.expect('{');
  std::map<std::string, double> out;
  if (cursor.tryConsume('}')) {
    return out;
  }
  while (true) {
    std::string key = cursor.parseString();
    cursor.expect(':');
    out.emplace(std::move(key), cursor.parseNumber());
    if (cursor.tryConsume('}')) {
      return out;
    }
    cursor.expect(',');
  }
}

inline GoldenSnapshot parseGoldenSnapshot(std::string_view json_text) {
  JsonCursor cursor(json_text);
  cursor.expect('{');
  GoldenSnapshot snapshot;
  if (cursor.tryConsume('}')) {
    return snapshot;
  }
  while (true) {
    const std::string field = cursor.parseString();
    cursor.expect(':');
    if (field == "histograms") {
      snapshot.histograms = parseHistogramsMap(cursor);
    } else if (field == "scalars") {
      snapshot.scalars = parseScalarsMap(cursor);
    } else {
      throw std::runtime_error("Golden JSON parse error: unknown root field " + field);
    }
    if (cursor.tryConsume('}')) {
      return snapshot;
    }
    cursor.expect(',');
  }
}

inline std::string escapeJsonString(std::string_view raw) {
  std::string out;
  out.reserve(raw.size());
  for (const char chr : raw) {
    if (chr == '"' || chr == '\\') {
      out.push_back('\\');
    }
    out.push_back(chr);
  }
  return out;
}

inline void writeNumberArray(std::ostringstream &out, const std::vector<double> &values) {
  out << '[';
  for (std::size_t idx = 0; idx < values.size(); ++idx) {
    if (idx > 0) {
      out << ", ";
    }
    out << std::setprecision(9) << values[idx];
  }
  out << ']';
}

inline void writePartials(std::ostringstream &out,
                          const std::map<std::string, std::vector<double>> &partials) {
  out << '{';
  bool first = true;
  for (const auto &[key, values] : partials) {
    if (!first) {
      out << ',';
    }
    first = false;
    out << "\n        \"" << escapeJsonString(key) << "\": ";
    writeNumberArray(out, values);
  }
  out << "\n      }";
}

inline std::string serializeGoldenSnapshot(const GoldenSnapshot &snapshot) {
  std::ostringstream out;
  out << "{\n  \"histograms\": {";
  bool first_hist = true;
  for (const auto &[name, hist] : snapshot.histograms) {
    if (!first_hist) {
      out << ',';
    }
    first_hist = false;
    out << "\n    \"" << escapeJsonString(name) << "\": {\n      \"bins\": ";
    writeNumberArray(out, hist.bins);
    out << ",\n      \"partials\": ";
    writePartials(out, hist.partials);
    out << "\n    }";
  }
  out << "\n  },\n  \"scalars\": {";
  bool first_scalar = true;
  for (const auto &[key, val] : snapshot.scalars) {
    if (!first_scalar) {
      out << ',';
    }
    first_scalar = false;
    out << "\n    \"" << escapeJsonString(key) << "\": " << std::setprecision(9) << val;
  }
  out << "\n  }\n}\n";
  return out.str();
}

inline std::filesystem::path resolveGoldenPath(std::string_view filename) {
  const auto header_dir = std::filesystem::path(__FILE__).parent_path();
  if (!header_dir.empty() && std::filesystem::exists(header_dir / "GoldenTestHelper.hpp")) {
    return std::filesystem::absolute(header_dir / "data" / "golden" / filename);
  }
  for (const auto *prefix : {"", "../", "../../", "../../../"}) {
    const auto anchor = std::filesystem::path(prefix) / "tests" / "GoldenTestHelper.hpp";
    if (std::filesystem::exists(anchor)) {
      return std::filesystem::absolute(std::filesystem::path(prefix) / "tests" / "data" / "golden" /
                                       filename);
    }
  }
  return {};
}

inline void compareVectors(const std::vector<double> &actual, const std::vector<double> &expected,
                           std::string_view context, const GoldenTolerance &tol) {
  ASSERT_EQ(actual.size(), expected.size()) << context << ": size mismatch";
  for (std::size_t idx = 0; idx < expected.size(); ++idx) {
    ASSERT_TRUE(std::isfinite(actual[idx])) << context << " index " << idx << ": non-finite value";
    const double allowed = tol.abs_tol + tol.rel_tol * std::abs(expected[idx]);
    EXPECT_NEAR(actual[idx], expected[idx], allowed) << context << " index " << idx;
  }
}

inline void writeGoldenFile(const std::filesystem::path &golden_path,
                            const GoldenSnapshot &actual) {
  std::filesystem::create_directories(golden_path.parent_path());
  std::ofstream out(golden_path, std::ios::trunc);
  ASSERT_TRUE(out.is_open()) << "Failed to open golden file for writing: " << golden_path;
  out << serializeGoldenSnapshot(actual);
  out.close();
}

inline GoldenSnapshot loadGoldenFile(const std::filesystem::path &golden_path) {
  std::ifstream input(golden_path);
  if (!input.is_open()) {
    throw std::runtime_error("Golden file missing (run with UPDATE_GOLDEN=1): " +
                             golden_path.string());
  }
  const std::string content((std::istreambuf_iterator<char>(input)),
                            std::istreambuf_iterator<char>());
  return parseGoldenSnapshot(content);
}

inline void compareHistogram(const GoldenHistogram &actual, const GoldenHistogram &expected,
                             const std::string &context, const GoldenTolerance &tol) {
  compareVectors(actual.bins, expected.bins, context + ".bins", tol);
  ASSERT_EQ(actual.partials.size(), expected.partials.size()) << context << ": partial count";
  for (const auto &[pkey, exp_vals] : expected.partials) {
    ASSERT_TRUE(actual.partials.contains(pkey)) << context << ": missing partial " << pkey;
    std::string partial_ctx = context;
    partial_ctx += '.';
    partial_ctx += pkey;
    compareVectors(actual.partials.at(pkey), exp_vals, partial_ctx, tol);
  }
}

inline void compareHistograms(const std::map<std::string, GoldenHistogram> &actual,
                              const std::map<std::string, GoldenHistogram> &expected,
                              std::string_view filename, const GoldenTolerance &tol) {
  ASSERT_EQ(actual.size(), expected.size()) << filename << ": histogram count";
  for (const auto &[name, exp_hist] : expected) {
    ASSERT_TRUE(actual.contains(name)) << filename << ": missing histogram " << name;
    std::string context(filename);
    context += ' ';
    context += name;
    compareHistogram(actual.at(name), exp_hist, context, tol);
  }
}

inline void compareScalars(const std::map<std::string, double> &actual,
                           const std::map<std::string, double> &expected, std::string_view filename,
                           const GoldenTolerance &tol) {
  ASSERT_EQ(actual.size(), expected.size()) << filename << ": scalar count";
  for (const auto &[key, exp_val] : expected) {
    ASSERT_TRUE(actual.contains(key)) << filename << ": missing scalar " << key;
    const double act_val = actual.at(key);
    ASSERT_TRUE(std::isfinite(act_val)) << filename << " scalar " << key << ": non-finite";
    const double allowed = tol.abs_tol + tol.rel_tol * std::abs(exp_val);
    EXPECT_NEAR(act_val, exp_val, allowed) << filename << " scalar " << key;
  }
}

} // namespace detail

inline GoldenSnapshot
captureGoldenSnapshot(const correlation::analysis::DistributionFunctions &dists,
                      const std::map<std::string, double> &scalars = {}) {
  GoldenSnapshot snapshot;
  for (const auto &[name, hist] : dists.getAllHistograms()) {
    GoldenHistogram ghist;
    ghist.bins.reserve(hist.bins.size());
    for (const real_t bin_val : hist.bins) {
      ghist.bins.push_back(static_cast<double>(bin_val));
    }
    for (const auto &[partial_key, vals] : hist.partials) {
      std::vector<double> dvals;
      dvals.reserve(vals.size());
      for (const real_t val : vals) {
        dvals.push_back(static_cast<double>(val));
      }
      ghist.partials.emplace(partial_key, std::move(dvals));
    }
    snapshot.histograms.emplace(name, std::move(ghist));
  }
  snapshot.scalars = scalars;
  return snapshot;
}

inline void verifyOrUpdateGolden(std::string_view filename, const GoldenSnapshot &actual,
                                 const GoldenTolerance &tol = {}) {
  const std::filesystem::path golden_path = detail::resolveGoldenPath(filename);
  ASSERT_FALSE(golden_path.empty()) << "Unable to locate tests/data/golden/" << filename;

  if (std::getenv("UPDATE_GOLDEN") != nullptr) {
    detail::writeGoldenFile(golden_path, actual);
    return;
  }

  const GoldenSnapshot expected = detail::loadGoldenFile(golden_path);
  detail::compareHistograms(actual.histograms, expected.histograms, filename, tol);
  detail::compareScalars(actual.scalars, expected.scalars, filename, tol);
}

} // namespace correlation::testing
