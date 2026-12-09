#!/usr/bin/env bash
# ASan/UBSan 关键工况自测（在正常 Linux/ Docker 主机环境运行）。
# 本交付沙箱的 seccomp/cgroup 会让 ASan 运行时间歇性信号风暴（连 hello world
# 都偶发），如遇 `AddressSanitizer:DEADLYSIGNAL` 空报告循环，重试即可；
# 干净运行时本脚本应输出 SELFTEST_OK 且无任何 sanitizer 诊断。
set -euo pipefail
cd "$(dirname "$0")/.."

echo "== 构建 ASan+UBSan 版本 =="
make asan

echo "== 运行完整内置自测（三样品/收敛/夹点/确定性/Jacobi 交叉验证） =="
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 \
  ./cable_solver_asan selftest

echo "== 关键工况单独运行（居中重夹具细档） =="
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 \
  ./cable_solver_asan solve --a 0.5 --m 100 --n 16384 --samples 240 \
  | python3 -c 'import json,sys; d=json.load(sys.stdin); assert d["ok"];
print("ASan solve OK:", [(m["order"], round(m["freq_hz"],8)) for m in d["modes"]],
      "rss_kb=", d["peak_rss_kb"])'

echo "ASAN_CHECK_DONE"
