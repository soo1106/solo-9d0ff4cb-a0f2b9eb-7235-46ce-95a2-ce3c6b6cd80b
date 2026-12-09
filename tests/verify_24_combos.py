#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
24 组合 × 两档网格 对原版求解器的严格等价验收（仅标准库）。

夹点 a ∈ {0.05002, 0.25, 0.5, 0.50002, 0.75, 0.94998}（6 个），
夹具质量 m ∈ {0, 1, 50, 100}（4 个），共 24 种组合；
网格档位 256 与 16384 各跑一次，每次返回前三阶。

判据（任务要求）：
  * 各档逐阶频率相对差 <= 1e-7；
  * 同一阶统一正负号后，241 个振型点与夹点位移绝对差 <= 1e-3；
  * 居中 100 kg 细档第二阶仍为夹点节点，且频率与 0.9999999939 Hz 相差 <= 1e-9，
    并与第三阶分列。

用法：
  python3 -I tests/verify_24_combos.py REFERENCE_BIN [NEW_BIN]
默认 NEW_BIN 取仓库根目录的 ./cable_solver。
"""
import json
import os
import subprocess
import sys

A_LIST = [0.05002, 0.25, 0.5, 0.50002, 0.75, 0.94998]
M_LIST = [0, 1, 50, 100]
GRIDS = (256, 16384)
FREQ_TOL = 1e-7
SHAPE_TOL = 1e-3
F2_TARGET = 0.9999999939
F2_TOL = 1e-9

failures = []
checks = 0


def check(cond, name, detail=""):
    global checks
    checks += 1
    print(("  [PASS] " if cond else "  [FAIL] ") + name + (f"  {detail}" if detail else ""))
    if not cond:
        failures.append(f"{name} {detail}")


def run(binpath, a, m, n):
    proc = subprocess.run(
        [binpath, "solve", "--a", repr(a), "--m", repr(m), "--n", str(n),
         "--want", "3", "--samples", "240"],
        capture_output=True, text=True, check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"solver failed a={a} m={m} n={n}: {proc.stderr}")
    return json.loads(proc.stdout)


def sign_of(mode):
    for v in mode["shape_u"]:
        if v != 0.0:
            return 1.0 if v > 0 else -1.0
    return 1.0


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    ref_bin = sys.argv[1]
    new_bin = sys.argv[2] if len(sys.argv) > 2 else \
        os.path.join(os.path.dirname(__file__), "..", "cable_solver")
    new_bin = os.path.abspath(new_bin)

    worst_freq = 0.0
    worst_shape = 0.0
    worst_clamp = 0.0
    n_freq = n_pts = 0

    for n in GRIDS:
        print(f"\n== 网格 {n} 段，24 组合 ==")
        for a in A_LIST:
            for m in M_LIST:
                ref = run(ref_bin, a, m, n)
                new = run(new_bin, a, m, n)
                check(ref["params"]["segments"] == new["params"]["segments"] == n,
                      f"a={a} m={m} 段数回传一致")
                for j in range(3):
                    mr, mf = ref["modes"][j], new["modes"][j]
                    # 频率相对差
                    denom = abs(mr["freq_hz"]) or 1.0
                    rd = abs(mr["freq_hz"] - mf["freq_hz"]) / denom
                    worst_freq = max(worst_freq, rd)
                    n_freq += 1
                    check(rd <= FREQ_TOL,
                          f"a={a} m={m} 第{j+1}阶频率相对差<=1e-7",
                          f"rel={rd:.2e}")
                    # 统一正负号后逐点比较振型与夹点位移
                    s = sign_of(mr) * sign_of(mf)  # 同号为 +1，异号为 -1
                    check(len(mr["shape_u"]) == len(mf["shape_u"]) == 241,
                          f"a={a} m={m} 第{j+1}阶振型 241 点")
                    d_pts = [abs(x - s * y) for x, y in
                             zip(mr["shape_u"], mf["shape_u"])]
                    d_clamp = abs(mr["clamp_u"] - s * mf["clamp_u"])
                    worst_shape = max(worst_shape, max(d_pts))
                    worst_clamp = max(worst_clamp, d_clamp)
                    n_pts += len(d_pts)
                    check(max(d_pts) <= SHAPE_TOL,
                          f"a={a} m={m} 第{j+1}阶振型点绝对差<=1e-3",
                          f"max={max(d_pts):.2e}")
                    check(d_clamp <= SHAPE_TOL,
                          f"a={a} m={m} 第{j+1}阶夹点位移绝对差<=1e-3",
                          f"d={d_clamp:.2e}")
                    check(mr["shape_x"] == mf["shape_x"],
                          f"a={a} m={m} 第{j+1}阶采样横坐标一致")

    print("\n== 汇总 ==")
    print(f"  频率比较 {n_freq} 项，最大相对差 = {worst_freq:.3e}（限 1e-7）")
    print(f"  振型点比较 {n_pts} 个，最大绝对差 = {worst_shape:.3e}（限 1e-3）")
    print(f"  夹点位移最大绝对差 = {worst_clamp:.3e}（限 1e-3）")

    # 居中 100 kg 细档关键工况
    center = run(new_bin, 0.5, 100.0, 16384)
    m2, m3 = center["modes"][1], center["modes"][2]
    check(abs(m2["clamp_u"]) < 1e-5, "居中100kg 第二阶夹点节点 |u(a)|<1e-5",
          f"|u|={abs(m2['clamp_u']):.3e}")
    check(abs(m2["freq_hz"] - F2_TARGET) <= F2_TOL,
          "居中100kg 第二阶频率与 0.9999999939 相差<=1e-9 Hz",
          f"f2={m2['freq_hz']:.12f} d={abs(m2['freq_hz']-F2_TARGET):.2e}")
    check(m3["freq_hz"] > m2["freq_hz"], "第二、三阶分列（f3>f2）",
          f"f2={m2['freq_hz']:.10f} f3={m3['freq_hz']:.10f} "
          f"gap={m3['freq_hz']-m2['freq_hz']:.2e}")

    print(f"\n==== {checks - len(failures)}/{checks} 项通过 ====")
    if failures:
        print("失败项：")
        for f in failures[:20]:
            print("  -", f)
        return 1
    print("ALL_24_COMBO_CHECKS_PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
