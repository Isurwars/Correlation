// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "app/services/UpdateChecker.hpp"

#include <gtest/gtest.h>
#include <string>

namespace {

TEST(UpdateCheckerTests, DetectsNewerVersionsCorrectly) {
  using correlation::app::UpdateChecker;

  // Newer patch version
  EXPECT_TRUE(UpdateChecker::isNewerVersion("v3.9.1", "3.9.0"));
  EXPECT_TRUE(UpdateChecker::isNewerVersion("3.9.1", "3.9.0"));

  // Newer minor version
  EXPECT_TRUE(UpdateChecker::isNewerVersion("v3.10.0", "3.9.0"));
  EXPECT_TRUE(UpdateChecker::isNewerVersion("3.10.0", "3.9.0"));

  // Newer major version
  EXPECT_TRUE(UpdateChecker::isNewerVersion("v4.0.0", "3.9.0"));
  EXPECT_TRUE(UpdateChecker::isNewerVersion("4.0.0", "3.9.0"));

  // Equal versions
  EXPECT_FALSE(UpdateChecker::isNewerVersion("v3.9.0", "3.9.0"));
  EXPECT_FALSE(UpdateChecker::isNewerVersion("3.9.0", "3.9.0"));
  EXPECT_FALSE(UpdateChecker::isNewerVersion("3.9.0", "v3.9.0"));

  // Older versions
  EXPECT_FALSE(UpdateChecker::isNewerVersion("v3.8.9", "3.9.0"));
  EXPECT_FALSE(UpdateChecker::isNewerVersion("v3.8.0", "3.9.0"));
  EXPECT_FALSE(UpdateChecker::isNewerVersion("v2.9.0", "3.9.0"));
}

TEST(UpdateCheckerTests, ParsesReleaseJsonCorrectly) {
  using correlation::app::UpdateChecker;

  const std::string mock_json = R"({
    "tag_name": "v3.9.1",
    "html_url": "https://github.com/Isurwars/Correlation/releases/tag/v3.9.1",
    "name": "Release 3.9.1"
  })";

  const auto release = UpdateChecker::parseReleaseJson(mock_json);
  if (!release) {
    FAIL() << "Release should have value";
    return;
  }
  EXPECT_EQ(release->tag_name, "v3.9.1");
  EXPECT_EQ(release->html_url, "https://github.com/Isurwars/Correlation/releases/tag/v3.9.1");
}

TEST(UpdateCheckerTests, HandlesMissingFieldsInReleaseJson) {
  using correlation::app::UpdateChecker;

  const std::string invalid_json = R"({
    "message": "Not Found",
    "documentation_url": "https://docs.github.com/rest"
  })";

  const auto release = UpdateChecker::parseReleaseJson(invalid_json);
  EXPECT_FALSE(release.has_value());
}

TEST(UpdateCheckerTests, OpenUrlEmptyStringSafelyNoops) {
  using correlation::app::UpdateChecker;
  // Should not throw or crash on empty URL
  EXPECT_NO_THROW(UpdateChecker::openUrlInBrowser(""));
}

TEST(UpdateCheckerTests, ParsesEscapedReleaseNotes) {
  using correlation::app::UpdateChecker;

  const std::string json =
      R"({"tag_name":"v4.15.0","body":"## New\r\n- \"fast\" PDF\\path","x":1})";
  const auto release = UpdateChecker::parseReleaseJson(json);
  ASSERT_TRUE(release.has_value());
  EXPECT_EQ(release->body, "## New\n- \"fast\" PDF\\path");
}

TEST(UpdateCheckerTests, NullBodyYieldsEmptyNotes) {
  using correlation::app::UpdateChecker;

  const auto release =
      UpdateChecker::parseReleaseJson(R"({"tag_name":"v4.15.0","body":null,"name":"x"})");
  ASSERT_TRUE(release.has_value());
  EXPECT_TRUE(release->body.empty());
}

TEST(UpdateCheckerTests, ShouldNotifyHonorsPolicy) {
  using correlation::app::ReleaseInfo;
  using correlation::app::UpdateChecker;
  using correlation::app::UpdatePolicy;

  const ReleaseInfo rel{.tag_name = "v4.15.0", .html_url = "", .body = ""};
  UpdatePolicy policy;
  EXPECT_TRUE(UpdateChecker::shouldNotify(rel, "4.14.0", policy, 1000));
  EXPECT_FALSE(UpdateChecker::shouldNotify(rel, "4.15.0", policy, 1000)); // not newer

  policy.remind_after_epoch = 2000; // snoozed
  EXPECT_FALSE(UpdateChecker::shouldNotify(rel, "4.14.0", policy, 1000));
  EXPECT_TRUE(UpdateChecker::shouldNotify(rel, "4.14.0", policy, 2000));

  policy = {};
  policy.skipped_version = "v4.15.0"; // skipped
  EXPECT_FALSE(UpdateChecker::shouldNotify(rel, "4.14.0", policy, 1000));
  const ReleaseInfo newer{.tag_name = "v4.16.0", .html_url = "", .body = ""};
  EXPECT_TRUE(UpdateChecker::shouldNotify(newer, "4.14.0", policy, 1000));

  policy = {};
  policy.enabled = false; // opt-out
  EXPECT_FALSE(UpdateChecker::shouldNotify(rel, "4.14.0", policy, 1000));
}

} // namespace
