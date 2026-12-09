#!/usr/bin/env bash
# 本地一键验证：构建 C++ → C++ 自测 → 启动 Flask → 94 项网页验收。
# 依赖：g++、make、Python 3.11+、Flask（pip install -r requirements.txt）。
# 用法： tests/run_local_verify.sh [BASE_URL]   （默认自行启动 127.0.0.1:5000）
set -euo pipefail
cd "$(dirname "$0")/.."

BASE_URL="${1:-http://127.0.0.1:5000}"
STARTED_HERE=0
SERVER_PID=""

cleanup() {
  if [ -n "$SERVER_PID" ] && kill -0 "$SERVER_PID" 2>/dev/null; then
    kill "$SERVER_PID" 2>/dev/null || true
    wait "$SERVER_PID" 2>/dev/null || true
  fi
}
trap cleanup EXIT

echo "== [1/4] 构建普通 C++ 求解器 =="
make

echo "== [2/4] C++ 内置自测 =="
./cable_solver selftest | tail -3

if ! python3 -c 'import flask' >/dev/null 2>&1; then
  echo "未找到 Flask，请先执行： python3 -m pip install -r requirements.txt" >&2
  exit 3
fi

# 若目标服务已在运行则直接复用；否则本脚本启动一个
if python3 - "$BASE_URL" <<'PY'
import sys, urllib.request
url = sys.argv[1].rstrip("/") + "/healthz"
try:
    with urllib.request.urlopen(url, timeout=3) as r:
        sys.exit(0 if r.status == 200 else 1)
except Exception:
    sys.exit(1)
PY
then
  echo "== [3/4] 复用已运行服务 $BASE_URL =="
else
  echo "== [3/4] 启动 Flask（$BASE_URL） =="
  CABLE_SOLVER="$PWD/cable_solver" HOST=127.0.0.1 PORT=5000 \
    python3 app.py > /tmp/cable-flask-verify.log 2>&1 &
  SERVER_PID=$!
  STARTED_HERE=1
  for i in $(seq 1 60); do
    if python3 -c 'import urllib.request,sys; sys.exit(0 if urllib.request.urlopen("http://127.0.0.1:5000/healthz",timeout=2).status==200 else 1)' 2>/dev/null; then
      break
    fi
    sleep 0.5
  done
fi

echo "== [4/4] 网页端到端验收 =="
python3 -I tests/verify_web.py "$BASE_URL"
