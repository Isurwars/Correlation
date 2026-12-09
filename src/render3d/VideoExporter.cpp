/**
 * @file VideoExporter.cpp
 * @brief Cross-platform MP4/WebM (via shell-free FFmpeg subprocess pipe) and raw RGBA8 animation
 * exporter.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/VideoExporter.hpp"

#include <cerrno>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#ifdef _WIN32
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace correlation::render3d {

namespace {

[[nodiscard]] std::expected<VideoExportReport, std::string>
exportRawRgba(const std::filesystem::path &output_path, std::size_t frame_count,
              const VideoExporter::FrameProvider &provider, std::size_t expected_bytes) {
  std::ofstream out(output_path, std::ios::binary | std::ios::trunc);
  if (!out) {
    return std::unexpected("Failed to open output file for raw RGBA export: " +
                           output_path.string());
  }
  std::uint64_t total_bytes = 0U;
  for (std::size_t frame = 0U; frame < frame_count; ++frame) {
    const auto pixels = provider(frame);
    if (pixels.size() != expected_bytes) {
      return std::unexpected("Frame " + std::to_string(frame) + " RGBA buffer size mismatch");
    }
    out.write(reinterpret_cast<const char *>(pixels.data()),
              static_cast<std::streamsize>(pixels.size()));
    total_bytes += static_cast<std::uint64_t>(pixels.size());
  }
  if (!out.good()) {
    return std::unexpected("I/O error while writing raw RGBA sequence: " + output_path.string());
  }
  return VideoExportReport{
      .output_path = output_path,
      .frames_written = frame_count,
      .bytes_written = total_bytes,
      .codec = VideoCodec::RawRgbaSequence,
  };
}

#ifndef _WIN32
[[nodiscard]] bool writeAllFd(int fd_out, std::span<const std::uint8_t> data) noexcept {
  std::size_t written_total = 0U;
  while (written_total < data.size()) {
    const ssize_t chunk = ::write(fd_out, data.data() + written_total, data.size() - written_total);
    if (chunk < 0) {
      if (errno == EINTR) {
        continue;
      }
      return false;
    }
    written_total += static_cast<std::size_t>(chunk);
  }
  return true;
}

[[nodiscard]] std::expected<VideoExportReport, std::string>
exportViaPosixFfmpeg(const std::filesystem::path &output_path, std::size_t frame_count,
                     const VideoExporter::FrameProvider &provider,
                     const VideoExportOptions &options, std::size_t frame_bytes) {
  std::vector<std::string> args{
      options.ffmpeg_executable,
      "-y",
      "-loglevel",
      "error",
      "-f",
      "rawvideo",
      "-vcodec",
      "rawvideo",
      "-pix_fmt",
      "rgba",
      "-s",
      std::to_string(options.width) + "x" + std::to_string(options.height),
      "-r",
      std::to_string(options.fps),
      "-i",
      "-",
  };
  if (options.codec == VideoCodec::WebmVp9) {
    args.insert(args.end(), {"-c:v", "libvpx-vp9", "-b:v", "0", "-crf",
                             std::to_string(options.crf), "-pix_fmt", "yuv420p"});
  } else {
    args.insert(args.end(), {"-c:v", "libx264", "-crf", std::to_string(options.crf), "-pix_fmt",
                             "yuv420p", "-movflags", "+faststart"});
  }
  args.push_back(output_path.string());

  std::array<int, 2> pipe_fds{-1, -1};
  if (::pipe(pipe_fds.data()) != 0) {
    return std::unexpected("Failed to create pipe for FFmpeg subprocess");
  }

  const pid_t child_pid = ::fork();
  if (child_pid < 0) {
    ::close(pipe_fds[0]);
    ::close(pipe_fds[1]);
    return std::unexpected("Failed to fork FFmpeg subprocess");
  }
  if (child_pid == 0) {
    ::dup2(pipe_fds[0], STDIN_FILENO);
    ::close(pipe_fds[0]);
    ::close(pipe_fds[1]);
    std::vector<char *> argv;
    argv.reserve(args.size() + 1U);
    for (auto &arg : args) {
      argv.push_back(arg.data());
    }
    argv.push_back(nullptr);
    ::execvp(argv[0], argv.data());
    ::_exit(127);
  }

  ::close(pipe_fds[0]);
  std::uint64_t total_bytes = 0U;
  std::string write_err;
  for (std::size_t frame = 0U; frame < frame_count; ++frame) {
    const auto pixels = provider(frame);
    if (pixels.size() != frame_bytes) {
      write_err = "Frame " + std::to_string(frame) + " RGBA buffer size mismatch";
      break;
    }
    if (!writeAllFd(pipe_fds[1], pixels)) {
      write_err = "Broken pipe while streaming frame " + std::to_string(frame) + " to FFmpeg";
      break;
    }
    total_bytes += static_cast<std::uint64_t>(pixels.size());
  }
  ::close(pipe_fds[1]);

  int status = 0;
  (void)::waitpid(child_pid, &status, 0);
  if (!write_err.empty()) {
    return std::unexpected(write_err);
  }
  if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
    return std::unexpected("FFmpeg exited with non-zero status");
  }
  return VideoExportReport{
      .output_path = output_path,
      .frames_written = frame_count,
      .bytes_written = total_bytes,
      .codec = options.codec,
  };
}
#endif

} // namespace

bool VideoExporter::isFfmpegAvailable(std::string_view executable) noexcept {
  if (executable.empty()) {
    return false;
  }
#ifdef _WIN32
  return SearchPathA(nullptr, std::string(executable).c_str(), ".exe", 0, nullptr, nullptr) != 0;
#else
  const pid_t child_pid = ::fork();
  if (child_pid < 0) {
    return false;
  }
  if (child_pid == 0) {
    ::close(STDOUT_FILENO);
    ::close(STDERR_FILENO);
    std::string exec_str(executable);
    std::string ver_flag("-version");
    std::array<char *, 3> argv{exec_str.data(), ver_flag.data(), nullptr};
    ::execvp(argv[0], argv.data());
    ::_exit(127);
  }
  int status = 0;
  if (::waitpid(child_pid, &status, 0) < 0) {
    return false;
  }
  return WIFEXITED(status) && WEXITSTATUS(status) == 0;
#endif
}

std::expected<VideoExportReport, std::string>
VideoExporter::exportAnimation(const std::filesystem::path &output_path, std::size_t frame_count,
                               const FrameProvider &provider, const VideoExportOptions &options) {
  if (!provider || frame_count == 0U || options.width == 0U || options.height == 0U ||
      options.fps == 0U) {
    return std::unexpected("Invalid video export parameters or empty frame sequence");
  }

  const std::size_t frame_bytes =
      static_cast<std::size_t>(options.width) * static_cast<std::size_t>(options.height) * 4U;
  if (options.codec == VideoCodec::RawRgbaSequence) {
    return exportRawRgba(output_path, frame_count, provider, frame_bytes);
  }

#ifdef _WIN32
  return std::unexpected(
      "FFmpeg pipe encoding on Windows requires RawRgbaSequence or external ffmpeg invocation");
#else
  if (!isFfmpegAvailable(options.ffmpeg_executable)) {
    return std::unexpected("FFmpeg executable not found: " + options.ffmpeg_executable);
  }
  return exportViaPosixFfmpeg(output_path, frame_count, provider, options, frame_bytes);
#endif
}

} // namespace correlation::render3d
