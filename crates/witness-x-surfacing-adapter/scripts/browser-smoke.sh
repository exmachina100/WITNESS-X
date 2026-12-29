#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
server_log=$(mktemp)
chrome_log=$(mktemp)
profile=$(mktemp -d)
port=18742
python3 -m http.server "$port" --bind 127.0.0.1 >"$server_log" 2>&1 &
pid=$!
trap 'kill "$pid" 2>/dev/null || true; rm -rf "$profile" "$server_log" "$chrome_log"' EXIT
for _ in {1..20}; do
  curl --noproxy "*" --silent --fail "http://127.0.0.1:$port/scripts/browser-smoke.html" >/dev/null && break
  sleep 0.2
done
dom=$("${CHROMIUM:-chromium}" --headless --no-sandbox --disable-gpu --no-proxy-server --disable-dev-shm-usage --user-data-dir="$profile" --virtual-time-budget=120000 --dump-dom "http://127.0.0.1:$port/scripts/browser-smoke.html" 2>"$chrome_log")
echo "$dom"
grep -q 'data-status="pass"' <<<"$dom"
