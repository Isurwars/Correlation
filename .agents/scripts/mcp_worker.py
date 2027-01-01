#!/usr/bin/env python3
"""
MCP Worker client script for Correlation agent.
Dispatches scoped prompts to the local Polystrata (OpenAI-compatible) server following the
mcp-delegation protocol.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

DEFAULT_MCP_URL = os.environ.get(
    "POLYSTRATA_URL",
    os.environ.get("MCP_SERVER_URL", "http://127.0.0.1:8080/v1/chat/completions"),
)
DEFAULT_START_CMD = os.environ.get("POLYSTRATA_START_CMD", "polystrata")


def _health_urls(chat_url: str) -> list[str]:
    parsed = urllib.parse.urlparse(chat_url)
    base = f"{parsed.scheme}://{parsed.netloc}"
    return [f"{base}/health", f"{base}/v1/models"]


def is_server_alive(chat_url: str = DEFAULT_MCP_URL, timeout: float = 2.0) -> bool:
    for probe_url in _health_urls(chat_url):
        try:
            with urllib.request.urlopen(probe_url, timeout=timeout) as resp:
                if 200 <= resp.status < 500:
                    return True
        except urllib.error.HTTPError as err:
            if 200 <= err.code < 500:
                return True
        except Exception:
            continue
    return False


def ensure_polystrata_running(
    chat_url: str = DEFAULT_MCP_URL,
    start_cmd: str = DEFAULT_START_CMD,
    wait_sec: float = 180.0,
) -> bool:
    if is_server_alive(chat_url):
        return True
    binary = start_cmd.split()[0]
    if shutil.which(binary) is None:
        print(f"MCP_ERROR: '{binary}' not found in PATH", file=sys.stderr)
        return False
    log_path = os.path.join(os.path.expanduser("~"), ".cache", "polystrata-mcp.log")
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "ab") as log_file:
        subprocess.Popen(
            start_cmd.split(),
            stdin=subprocess.DEVNULL,
            stdout=log_file,
            stderr=log_file,
            start_new_session=True,
        )
    deadline = time.monotonic() + wait_sec
    while time.monotonic() < deadline:
        if is_server_alive(chat_url, timeout=1.0):
            return True
        time.sleep(0.5)
    print(f"MCP_ERROR: '{start_cmd}' did not become ready within {wait_sec:.0f}s", file=sys.stderr)
    return False


def query_mcp(
    prompt: str,
    system_prompt: str = "You are a specialized C++23 execution worker. Output clean, optimal C++23 code only without conversational preamble.",
    timeout: float = 45.0,
    model: str = "",
    url: str = DEFAULT_MCP_URL,
    max_tokens: int = 4096,
) -> str:
    payload: dict[str, object] = {
        "messages": [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": prompt},
        ],
        "temperature": 0.2,
        "top_p": 0.95,
        "max_tokens": max_tokens,
    }
    if model:
        payload["model"] = model

    req = urllib.request.Request(
        url,
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json"},
    )

    try:
        with urllib.request.urlopen(req, timeout=timeout) as response:
            res_data = json.loads(response.read().decode("utf-8"))
            choice = res_data.get("choices", [{}])[0]
            msg = choice.get("message", {})
            content = msg.get("content", "").strip()
            if not content and "reasoning_content" in msg:
                content = msg["reasoning_content"].strip()
            return content
    except Exception as exc:
        print(f"MCP_ERROR: {exc}", file=sys.stderr)
        return ""


def main() -> None:
    parser = argparse.ArgumentParser(description="Local Polystrata MCP worker client")
    parser.add_argument("--prompt", type=str, default="", help="Prompt string")
    parser.add_argument(
        "--system",
        type=str,
        default="You are a specialized C++23 execution worker. Output clean, optimal C++23 code only without conversational preamble.",
        help="System prompt",
    )
    parser.add_argument("--file", type=str, default="", help="Path to prompt file")
    parser.add_argument("--model", type=str, default="", help="Optional Polystrata model ID")
    parser.add_argument("--url", type=str, default=DEFAULT_MCP_URL, help="Server endpoint URL")
    parser.add_argument("--timeout", type=float, default=60.0, help="Request timeout in seconds")
    parser.add_argument("--max-tokens", type=int, default=4096, help="Maximum completion tokens")
    parser.add_argument(
        "--auto-start",
        action="store_true",
        help="Start the local `polystrata` server automatically if it is not running",
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="Verify server liveness (and auto-start if --auto-start is set) without sending a prompt",
    )
    args = parser.parse_args()

    if args.auto_start:
        if not ensure_polystrata_running(args.url):
            sys.exit(1)
    elif args.check_only:
        sys.exit(0 if is_server_alive(args.url) else 1)

    if args.check_only:
        print("POLYSTRATA_ALIVE")
        sys.exit(0)

    user_prompt = args.prompt
    if args.file:
        with open(args.file, "r", encoding="utf-8") as handle:
            user_prompt = handle.read()
    elif not user_prompt and not sys.stdin.isatty():
        user_prompt = sys.stdin.read()

    if not user_prompt:
        print("Error: No prompt provided", file=sys.stderr)
        sys.exit(1)

    result = query_mcp(
        user_prompt,
        system_prompt=args.system,
        timeout=args.timeout,
        model=args.model,
        url=args.url,
        max_tokens=args.max_tokens,
    )
    if result:
        print(result)
        sys.exit(0)
    sys.exit(1)


if __name__ == "__main__":
    main()
