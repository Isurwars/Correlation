// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "app/core/SettingsManager.hpp"
#include "utils/NumberParse.hpp"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>

namespace correlation::app {

std::filesystem::path SettingsManager::settingsFilePath() {
  const char *custom_path = std::getenv("CORRELATION_SETTINGS_PATH");
  if (custom_path != nullptr && custom_path[0] != '\0') {
    return {custom_path};
  }
#ifdef _WIN32
  const char *app_data = std::getenv("APPDATA");
  if (app_data != nullptr && app_data[0] != '\0') {
    return std::filesystem::path(app_data) / "Correlation" / "settings.json";
  }
  const char *user_profile = std::getenv("USERPROFILE");
  if (user_profile != nullptr && user_profile[0] != '\0') {
    return std::filesystem::path(user_profile) / ".correlation" / "settings.json";
  }
  return std::filesystem::current_path() / "settings.json";
#else
  const char *home = std::getenv("HOME");
  if (home != nullptr && home[0] != '\0') {
    return std::filesystem::path(home) / ".correlation" / "settings.json";
  }
  return std::filesystem::current_path() / "settings.json";
#endif
}

namespace {

std::string extractJsonValue(const std::string &line, const std::string &key) {
  const auto pos = line.find("\"" + key + "\"");
  if (pos == std::string::npos) {
    return "";
  }
  const auto colon = line.find(':', pos);
  if (colon == std::string::npos) {
    return "";
  }
  auto start = colon + 1;
  while (start < line.size() && (line[start] == ' ' || line[start] == '\t')) {
    start++;
  }
  auto end = line.find_first_of(",}\r\n", start);
  if (end == std::string::npos) {
    end = line.size();
  }
  return line.substr(start, end - start);
}

std::string unquote(const std::string &value) {
  const auto first = value.find('"');
  const auto last = value.rfind('"');
  if (first == std::string::npos || last == first) {
    return "";
  }
  return value.substr(first + 1, last - first - 1);
}

void parseRecentFiles(const std::string &line, AppSettings &settings) {
  const auto pos = line.find("\"recent_files\"");
  if (pos == std::string::npos) {
    return;
  }
  const auto start = line.find('[', pos);
  const auto end = line.find(']', start);
  if (start == std::string::npos || end == std::string::npos || end <= start + 1) {
    return;
  }
  const std::string content = line.substr(start + 1, end - start - 1);
  size_t cur = 0;
  while (cur < content.size()) {
    const auto q1 = content.find('"', cur);
    if (q1 == std::string::npos) {
      break;
    }
    const auto q2 = content.find('"', q1 + 1);
    if (q2 == std::string::npos) {
      break;
    }
    const std::string path = content.substr(q1 + 1, q2 - q1 - 1);
    if (!path.empty()) {
      settings.recent_files.push_back(path);
    }
    cur = q2 + 1;
  }
}

void parseSettingsLine(const std::string &line, AppSettings &settings) {
  if (const auto val = extractJsonValue(line, "window_width"); !val.empty()) {
    if (const auto parsed = correlation::utils::parseInt<uint32_t>(val)) {
      settings.window_width = std::max(800U, *parsed);
    }
  }
  if (const auto val = extractJsonValue(line, "window_height"); !val.empty()) {
    if (const auto parsed = correlation::utils::parseInt<uint32_t>(val)) {
      settings.window_height = std::max(600U, *parsed);
    }
  }
  if (const auto val = extractJsonValue(line, "left_col_width"); !val.empty()) {
    if (const auto parsed = correlation::utils::parseDouble(val)) {
      settings.left_col_width = std::clamp(static_cast<float>(*parsed), 220.0F, 520.0F);
    }
  }
  if (const auto val = extractJsonValue(line, "middle_col_width"); !val.empty()) {
    if (const auto parsed = correlation::utils::parseDouble(val)) {
      settings.middle_col_width = std::clamp(static_cast<float>(*parsed), 180.0F, 450.0F);
    }
  }
  if (const auto val = extractJsonValue(line, "dual_split_ratio"); !val.empty()) {
    if (const auto parsed = correlation::utils::parseDouble(val)) {
      settings.dual_split_ratio = std::clamp(static_cast<float>(*parsed), 0.15F, 0.85F);
    }
  }
  if (const auto val = extractJsonValue(line, "dark_theme"); !val.empty()) {
    settings.dark_theme = !val.contains("false");
  }
  if (const auto val = extractJsonValue(line, "check_for_updates"); !val.empty()) {
    settings.check_for_updates = !val.contains("false");
  }
  if (const auto val = extractJsonValue(line, "skipped_update_version"); !val.empty()) {
    settings.skipped_update_version = unquote(val);
  }
  if (const auto val = extractJsonValue(line, "update_remind_after"); !val.empty()) {
    if (const auto parsed = correlation::utils::parseInt<int64_t>(val)) {
      settings.update_remind_after = *parsed;
    }
  }
  parseRecentFiles(line, settings);
}

} // namespace

AppSettings SettingsManager::load() {
  AppSettings settings;
  const auto file_path = settingsFilePath();
  if (!std::filesystem::exists(file_path)) {
    return settings;
  }

  try {
    std::ifstream in_file(file_path);
    if (!in_file.is_open()) {
      return settings;
    }
    std::string line;
    while (std::getline(in_file, line)) {
      parseSettingsLine(line, settings);
    }
  } catch (const std::exception &e) {
    std::cerr << "Failed to parse settings.json: " << e.what() << "\n";
  }
  return settings;
}

[[nodiscard]] std::string escapeJsonString(std::string_view input) {
  std::string out;
  out.reserve(input.size() + 8U);
  for (const unsigned char chr : input) {
    if (chr == '"') {
      out += "\\\"";
    } else if (chr == '\\') {
      out += "\\\\";
    } else if (chr == '\n') {
      out += "\\n";
    } else if (chr == '\r') {
      out += "\\r";
    } else if (chr == '\t') {
      out += "\\t";
    } else if (chr >= 0x20U) {
      out.push_back(static_cast<char>(chr));
    }
  }
  return out;
}

bool SettingsManager::save(const AppSettings &settings) {
  try {
    const auto file_path = settingsFilePath();
    std::filesystem::create_directories(file_path.parent_path());
    auto tmp_path = file_path;
    tmp_path += ".tmp";

    {
      std::ofstream out(tmp_path, std::ios::binary | std::ios::trunc);
      if (!out.is_open()) {
        return false;
      }

      out << "{\n";
      out << "  \"window_width\": " << settings.window_width << ",\n";
      out << "  \"window_height\": " << settings.window_height << ",\n";
      out << "  \"left_col_width\": " << settings.left_col_width << ",\n";
      out << "  \"middle_col_width\": " << settings.middle_col_width << ",\n";
      out << "  \"dual_split_ratio\": " << settings.dual_split_ratio << ",\n";
      out << "  \"dark_theme\": " << (settings.dark_theme ? "true" : "false") << ",\n";
      out << "  \"check_for_updates\": " << (settings.check_for_updates ? "true" : "false")
          << ",\n";
      out << R"(  "skipped_update_version": ")"
          << escapeJsonString(settings.skipped_update_version) << "\",\n";
      out << "  \"update_remind_after\": " << settings.update_remind_after << ",\n";
      out << "  \"recent_files\": [";
      for (size_t i = 0; i < settings.recent_files.size(); ++i) {
        out << "\"" << escapeJsonString(settings.recent_files[i]) << "\"";
        if (i + 1 < settings.recent_files.size()) {
          out << ", ";
        }
      }
      out << "]\n";
      out << "}\n";
      out.flush();
      if (!out.good()) {
        return false;
      }
    }

    std::error_code rename_ec;
    std::filesystem::rename(tmp_path, file_path, rename_ec);
    if (rename_ec) {
      std::error_code rm_ec;
      std::filesystem::remove(tmp_path, rm_ec);
      return false;
    }
    return true;
  } catch (const std::exception &e) {
    std::cerr << "Failed to save settings.json: " << e.what() << "\n";
    return false;
  }
}

} // namespace correlation::app
