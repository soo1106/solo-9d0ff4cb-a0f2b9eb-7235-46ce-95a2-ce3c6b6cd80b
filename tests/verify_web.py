#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
网页端到端验收脚本（仅用 Python 标准库）。

用法：
    python3 -I tests/verify_web.py [BASE_URL]

它会对正在运行的 Flask 服务逐项核对任务要求：
  * 首页与静态资源、内置样例；
  * 三个内置样例前三阶频率（对解析参考）、排序、归一化、夹点标记；
  * 居中重夹具第二阶夹点 |u(a)| < 1e-5，第二/三阶频率分离且分别返回；
  * 输入越界/非数字只返回 400 中文错误；
  * 改回居中样例连跑三次细档，频率与振型逐值一致；
  * /api/convergence 中 256 vs 16384 逐阶误差，细档相对误差均 < 0.01%；
  * 细档 C++ 进程 peak RSS < 64 MiB。
退出码 0 表示全部通过。
"""

import json
import sys
import time
import urllib.error
import urllib.request

BASE = sys.argv[1].rstrip("/") if len(sys.argv) > 1 else "http://127.0.0.1:5000"
RSS_LIMIT_KB = 64 * 1024  # 64 MiB
REL_TOL = 1e-4           # 0.01%

# 解析参考频率（Hz），由分段正弦特征方程求根得到
EXPECTED = {
    "empty":            [0.5, 1.0, 1.5],
    "center-heavy":     [0.0317780341, 1.0, 1.00101218],
    "eccentric":        [0.0728886033, 0.5268422964, 1.052908101],
}
PRESET_PARAMS = {
    "empty": (0.5, 0.0),
    "center-heavy": (0.5, 100.0),
    "eccentric": (0.05002, 100.0),
}

failures = []
checks = 0


def check(cond, name, detail=""):
    global checks
    checks += 1
    if cond:
        print(f"  [PASS] {name}" + (f"  {detail}" if detail else ""))
    else:
        failures.append(f"{name} {detail}")
        print(f"  [FAIL] {name}  {detail}")


def http(method, path, body=None, raw_query=None):
    url = BASE + path
    data = None
    headers = {}
    if body is not None:
        data = json.dumps(body).encode("utf-8")
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            return r.status, json.loads(r.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        payload = e.read().decode("utf-8", "replace")
        try:
            return e.code, json.loads(payload)
        except json.JSONDecodeError:
            return e.code, {"ok": False, "error": payload[:200]}


def wait_health(timeout=30):
    t0 = time.time()
    while time.time() - t0 < timeout:
        try:
            with urllib.request.urlopen(BASE + "/healthz", timeout=5) as r:
                if r.status == 200:
                    return True
        except Exception:
            time.sleep(0.5)
    return False


def solve(a, m, n=16384):
    return http("POST", "/api/solve", {"a": a, "m": m, "segments": n})


def main():
    print(f"目标服务：{BASE}")
    if not wait_health():
        print("服务未就绪，请先启动： docker compose up --build  或  python3 app.py")
        return 2
    print("  [OK] /healthz 就绪")

    # 1) 首页与静态资源
    with urllib.request.urlopen(BASE + "/", timeout=15) as r:
        html = r.read().decode("utf-8")
    for marker in ["拉索", "夹点", "0.05", "0.95", "100", "center-heavy",
                   "eccentric", "256", "16384", "app.js", "style.css"]:
        check(marker in html, f"首页包含内容标记：{marker}")
    for asset in ["/static/app.js", "/static/style.css"]:
        with urllib.request.urlopen(BASE + asset, timeout=15) as r:
            check(r.status == 200 and len(r.read()) > 1000, f"静态资源可访问 {asset}")

    st, presets = http("GET", "/api/presets")
    check(st == 200 and presets["ok"] and len(presets["presets"]) == 3,
          "/api/presets 返回三个内置样例", f"ids={[p['id'] for p in presets.get('presets', [])]}")

    # 2) 三个样例逐阶核对
    solve_payloads = {}
    for pid, (a, m) in PRESET_PARAMS.items():
        print(f"\n-- 样例 {pid} a={a} m={m} --")
        st, d = solve(a, m, 16384)
        check(st == 200 and d.get("ok"), f"{pid} 细档求解成功", f"http={st}")
        if not d.get("ok"):
            continue
        solve_payloads[pid] = d
        modes = d["modes"]
        check(len(modes) == 3, f"{pid} 返回前三阶", f"n={len(modes)}")
        freqs = [mm["freq_hz"] for mm in modes]
        check(freqs == sorted(freqs) and len(set(round(f, 12) for f in freqs)) == 3,
              f"{pid} 频率严格升序且互不相同", f"freqs={[round(f, 8) for f in freqs]}")
        check(d["peak_rss_kb"] < RSS_LIMIT_KB,
              f"{pid} 细档 C++ RSS < 64 MiB",
              f"peak_rss={d['peak_rss_kb']} KB = {d['peak_rss_kb']/1024:.2f} MiB")
        for j, mm in enumerate(modes):
            ref = EXPECTED[pid][j]
            rel = abs(mm["freq_hz"] - ref) / ref
            check(rel < REL_TOL,
                  f"{pid} 第{j+1}阶频率对参考误差 < 0.01%",
                  f"f={mm['freq_hz']:.10f} ref={ref:.10f} rel={rel:.2e}")
            sx, su = mm["shape_x"], mm["shape_u"]
            check(len(sx) == len(su) == 241 and abs(sx[0]) < 1e-12 and abs(sx[-1] - 1) < 1e-12,
                  f"{pid} 第{j+1}阶振型采样 241 点、x∈[0,1]")
            smax = max(abs(v) for v in su)
            check(abs(smax - 1.0) < 1e-9,
                  f"{pid} 第{j+1}阶最大位移幅值归一为 1", f"max|u|={smax:.10f}")
            check(abs(mm["clamp_x"] - a) < 1e-12, f"{pid} 第{j+1}阶夹点坐标回传正确")

    # 3) 居中重夹具的关键验收点
    c = solve_payloads.get("center-heavy")
    if c:
        m2, m3 = c["modes"][1], c["modes"][2]
        check(abs(m2["clamp_u"]) < 1e-5,
              "居中重夹具第二阶夹点位移绝对值 < 1e-5",
              f"|u_clamp|={abs(m2['clamp_u']):.3e}")
        check(abs(m2["freq_hz"] - 1.0) < 1e-6, "第二阶 f ≈ 1.000000 Hz（夹点节点）",
              f"f2={m2['freq_hz']:.10f}")
        gap = m3["freq_hz"] - m2["freq_hz"]
        check(gap > 5e-4, "第二、三阶频率分离（gap > 0.0005 Hz）且分别返回",
              f"f2={m2['freq_hz']:.10f} f3={m3['freq_hz']:.10f} gap={gap:.6f}")
        check(abs(m3["freq_hz"] - 1.00101218) < 2e-6, "第三阶 f ≈ 1.001012 Hz",
              f"f3={m3['freq_hz']:.10f}")

    # 4) 输入越界：只返回错误（400 + 中文），且不影响后续合法请求
    print("\n-- 输入校验 --")
    bad_cases = [
        ("GET", "/api/solve?a=0.04&m=10", None),
        ("GET", "/api/solve?a=0.96&m=10", None),
        ("GET", "/api/solve?a=0.5&m=101", None),
        ("GET", "/api/solve?a=0.5&m=-0.01", None),
        ("GET", "/api/solve?a=abc&m=1", None),
        ("GET", "/api/solve?a=0.5&m=NaN", None),
        ("POST", "/api/solve", {"a": 0.01, "m": 5}),
        ("POST", "/api/solve", {"a": 0.5, "m": 100.5}),
    ]
    for method, path, body in bad_cases:
        st, d = http(method, path, body)
        ok = st == 400 and d.get("ok") is False and bool(d.get("error"))
        check(ok, f"越界/非法输入返回 400 中文错误：{path if body is None else body}",
              f"http={st} error={d.get('error')}")
    st, d = solve(0.5, 100, 16384)
    check(st == 200 and d.get("ok"), "越界报错后合法请求仍正常（无状态污染）")

    # 5) 改回居中样例连跑三次细档：频率与振型完全一致
    print("\n-- 居中样例连跑三次细档（重复性） --")
    # 先跑一次偏心，模拟“改回”
    st, _ = solve(0.05002, 100, 16384)
    check(st == 200, "先运行偏心样例")
    runs = []
    for i in range(3):
        st, d = solve(0.5, 100, 16384)
        check(st == 200 and d.get("ok"), f"居中细档第 {i+1} 次运行成功")
        runs.append(d)
    key_fields = []
    for d in runs:
        key_fields.append([
            [(m["order"], m["freq_hz"], m["omega"], m["clamp_u"],
              list(m["shape_x"]), list(m["shape_u"])) for m in d["modes"]]
        ])
    check(key_fields[0] == key_fields[1] == key_fields[2],
          "三次运行频率与振型逐值完全一致")
    # 与首屏/单次结果也一致
    if c:
        same = all(
            abs(runs[0]["modes"][j]["freq_hz"] - c["modes"][j]["freq_hz"]) == 0.0
            and runs[0]["modes"][j]["shape_u"] == c["modes"][j]["shape_u"]
            for j in range(3)
        )
        check(same, "三次结果与此前居中结果一致")

    # 6) 收敛对照
    print("\n-- 256/16384 收敛对照 --")
    st, conv = http("GET", "/api/convergence")
    check(st == 200 and conv.get("ok"), "/api/convergence 正常", f"http={st}")
    if conv.get("ok"):
        check(conv["worst_rel_err_fine"] < REL_TOL,
              "全部 9 项细档相对误差最大值 < 0.01%",
              f"worst={conv['worst_rel_err_fine']:.3e} ({conv['worst_rel_err_fine']*100:.3e}%)")
        check(conv["worst_rel_diff_coarse_fine"] < REL_TOL,
              "256↔16384 相对差最大值 < 0.01%",
              f"worst={conv['worst_rel_diff_coarse_fine']:.3e}")
        for rep in conv["reports"]:
            for r in rep["compare"]["orders"]:
                check(r["rel_err_fine_vs_ref"] < REL_TOL,
                      f"收敛 {rep['id']} 第{r['order']}阶 细档误差",
                      f"eFine={r['rel_err_fine_vs_ref']:.2e} dCF={r['rel_diff_256_16384']:.2e}")

    # 7) C++ 内置自测经网页可触发
    st, st_data = http("GET", "/api/selftest")
    check(st == 200 and st_data.get("ok") and "SELFTEST_OK" in st_data.get("output", ""),
          "/api/selftest 运行普通构建 C++ 断言并返回 SELFTEST_OK",
          f"rc={st_data.get('rc')}")

    print(f"\n==== 验收脚本：{checks - len(failures)}/{checks} 项通过 ====")
    if failures:
        print("失败项：")
        for f in failures:
            print("  -", f)
        return 1
    print("ALL_WEB_CHECKS_PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
