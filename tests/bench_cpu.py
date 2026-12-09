#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
16384 段细档 24 组合首次求解的累计 CPU 时间基准（仅标准库）。

对 6 个夹点 × 4 个质量共 24 种组合各调用一次 `solve`（每次都是全新子进程，
对应网页“首次生成完整结果”），用 getrusage(RUSAGE_CHILDREN) 累计所有求解
子进程的 user+system CPU 秒数，重复若干轮取中位数，降低调度噪声。

用法：
  python3 -I tests/bench_cpu.py [BIN] [REPS]
默认 BIN=仓库根 ./cable_solver，REPS=5。
对照原版时把原版二进制路径作为第一个参数。
"""
import os
import resource
import statistics
import subprocess
import sys

A_LIST = [0.05002, 0.25, 0.5, 0.50002, 0.75, 0.94998]
M_LIST = [0, 1, 50, 100]
N = 16384


def round_cpu(binpath):
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    for a in A_LIST:
        for m in M_LIST:
            proc = subprocess.run(
                [binpath, "solve", "--a", repr(a), "--m", repr(m),
                 "--n", str(N), "--want", "3", "--samples", "240"],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(f"solve failed a={a} m={m} rc={proc.returncode}")
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    return ((after.ru_utime - before.ru_utime) +
            (after.ru_stime - before.ru_stime))


def main():
    binpath = os.path.abspath(
        sys.argv[1] if len(sys.argv) > 1
        else os.path.join(os.path.dirname(__file__), "..", "cable_solver"))
    reps = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    samples = [round_cpu(binpath) for _ in range(reps)]
    med = statistics.median(samples)
    print(f"bin={binpath}")
    print(f"24 组合细档（N={N}）首次求解累计子进程 CPU 时间（{reps} 轮）：")
    print(f"  median={med:.4f} s  min={min(samples):.4f} s  "
          f"max={max(samples):.4f} s  单次均值={med/24*1000:.3f} ms")
    print("CPU_SAMPLES=" + ",".join(f"{v:.4f}" for v in samples))
    return 0


if __name__ == "__main__":
    sys.exit(main())
