/**
 * @file VideoExporter.hpp
 * @brief Cross-platform MP4 (H.264), WebM (VP9), and raw RGBA frame-sequence animation exporter
 * streaming directly to FFmpeg without intermediate disk frames.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <functional>
#include <span>
#include <string>
#include <string_view>

namespace correlation::render3d {

/**
 * @enum VideoCodec
 * @brief Output video encoding format for VideoExporter.
 */
enum class VideoCodec : std::uint8_t {
  Mp4H264 = 0,         ///< H.264 / yuv420p inside MP4 container (via FFmpeg).
  WebmVp9 = 1,         ///< VP9 / yuv420p inside WebM container (via FFmpeg).
  RawRgbaSequence = 2, ///< Direct contiguous raw RGBA8 binary stream (zero external dependencies).
};

/**
 * @struct VideoExportOptions
 * @brief Resolution, frame rate, codec, and quality parameters for video export.
 */
struct VideoExportOptions {
  std::uint32_t width{640U};
  std::uint32_t height{480U};
  std::uint32_t fps{30U};
  VideoCodec codec{VideoCodec::Mp4H264};
  int crf{20}; ///< Constant Rate Factor (lower = higher quality; 18-24 typical).
  std::string ffmpeg_executable{"ffmpeg"};
};

/**
 * @struct VideoExportReport
 * @brief Summary telemetry returned after animation export completes.
 */
struct VideoExportReport {
  std::filesystem::path output_path;
  std::size_t frames_written{0U};
  std::uint64_t bytes_written{0U};
  VideoCodec codec{VideoCodec::Mp4H264};
};

/**
 * @class VideoExporter
 * @brief Streams rendered RGBA8 animation frames to FFmpeg (MP4/WebM) or raw RGBA binary output.
 */
class VideoExporter {
public:
  using FrameProvider = std::function<std::span<const std::uint8_t>(std::size_t frame_index)>;

  /**
   * @brief Checks whether the configured FFmpeg executable is discoverable on PATH.
   */
  [[nodiscard]] static bool isFfmpegAvailable(std::string_view executable = "ffmpeg") noexcept;

  /**
   * @brief Exports frame_count RGBA8 frames supplied by provider to output_path.
   * @param[in] output_path Target .mp4, .webm, or .rgba file path.
   * @param[in] frame_count Total number of animation frames to write.
   * @param[in] provider Callback returning a contiguous width*height*4 RGBA8 span for each frame.
   * @param[in] options Codec, resolution, FPS, and quality settings.
   * @return VideoExportReport on success, or descriptive error message on failure.
   */
  [[nodiscard]] static std::expected<VideoExportReport, std::string>
  exportAnimation(const std::filesystem::path &output_path, std::size_t frame_count,
                  const FrameProvider &provider, const VideoExportOptions &options = {});
};

} // namespace correlation::render3d
