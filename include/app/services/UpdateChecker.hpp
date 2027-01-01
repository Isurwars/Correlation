/**
 * @file UpdateChecker.hpp
 * @brief Asynchronous GitHub release update checker for the application.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <atomic>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>

class AppWindow;

namespace correlation::app {

/**
 * @struct ReleaseInfo
 * @brief Holds metadata for a GitHub release.
 */
struct ReleaseInfo {
  std::string tag_name; ///< The release tag (e.g. "v3.9.1").
  std::string html_url; ///< Web page URL for the release download.
  std::string body;     ///< Release notes (markdown), unescaped.
};

/**
 * @struct UpdatePolicy
 * @brief User preferences that gate whether an update prompt is shown.
 */
struct UpdatePolicy {
  bool enabled{true};                 ///< false disables the network check entirely.
  std::string skipped_version;        ///< Tag the user chose to skip (e.g. "v4.15.0").
  std::int64_t remind_after_epoch{0}; ///< Suppress prompts until this Unix time.
};

/**
 * @class UpdateChecker
 * @brief Checks for new releases asynchronously on GitHub without interrupting the user.
 */
class UpdateChecker {
public:
  /**
   * @brief Spawns an asynchronous background thread to check for new releases on GitHub.
   *        If a newer version is found, safely dispatches UI updates to AppWindow.
   * @param window The Slint AppWindow instance.
   * @param current_version The current application version string (e.g. "3.9.0").
   * @param policy User preferences (opt-out, skipped version, remind-later).
   * @param alive Optional lifetime guard checked before touching `window` or the event loop.
   */
  static void checkForUpdatesAsync(AppWindow &window, const std::string &current_version,
                                   const UpdatePolicy &policy,
                                   std::shared_ptr<std::atomic<bool>> alive = {});

  /**
   * @brief Decides whether a fetched release should be surfaced to the user.
   * @param release Latest release metadata.
   * @param current_version Running version.
   * @param policy User preferences.
   * @param now_epoch Current Unix time in seconds.
   * @return true if the release is newer, not skipped, and not snoozed.
   */
  [[nodiscard]] static bool shouldNotify(const ReleaseInfo &release,
                                         const std::string &current_version,
                                         const UpdatePolicy &policy, std::int64_t now_epoch);

  /**
   * @brief Compares two semantic version strings (e.g. "v3.9.1" vs "3.9.0").
   * @param remote_ver Remote version string.
   * @param current_ver Current version string.
   * @return true if remote_ver is strictly newer than current_ver.
   */
  static bool isNewerVersion(const std::string &remote_ver, const std::string &current_ver);

  /**
   * @brief Opens a URL in the user's default system browser.
   * @param url The URL string to open.
   */
  static void openUrlInBrowser(const std::string &url);

  /**
   * @brief Queries the GitHub API for the latest release metadata.
   * @return ReleaseInfo with tag_name and html_url if successful, std::nullopt otherwise.
   */
  static std::optional<ReleaseInfo> fetchLatestRelease();

  /**
   * @brief Parses the tag_name and html_url fields from GitHub release JSON string.
   * @param json The JSON response string.
   * @return ReleaseInfo if tag_name is found, std::nullopt otherwise.
   */
  static std::optional<ReleaseInfo> parseReleaseJson(const std::string &json);
};

} // namespace correlation::app
