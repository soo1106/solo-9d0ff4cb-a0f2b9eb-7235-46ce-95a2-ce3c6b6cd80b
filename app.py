#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
拉索-测振夹具频率规避计算器（Flask 网页后端）

职责：
  * 提供单页界面（GET /）；
  * 校验输入：夹点距左端 a ∈ [0.05, 0.95] m，夹具质量 m ∈ [0, 100] kg；
    越界/非数字只返回错误，前端仅显示错误；
  * 以子进程调用 C++ 求解器 cable_solver（三对角有限元 + Sturm 二分），
    返回前三阶频率与归一化振型采样；
  * 提供内置样例与 256/16384 段收敛对照、C++ 内置自测接口。

物理参数固定为题设：L = 1 m，T = 1 N，mu = 1 kg/m。
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import threading
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

from flask import Flask, jsonify, render_template, request

BASE_DIR = Path(__file__).resolve().parent
DEFAULT_SOLVER = BASE_DIR / "cable_solver"
SOLVER_BIN = os.environ.get("CABLE_SOLVER", str(DEFAULT_SOLVER))

HOST = os.environ.get("HOST", "0.0.0.0")
PORT = int(os.environ.get("PORT", "5000"))
SOLVER_TIMEOUT = float(os.environ.get("SOLVER_TIMEOUT", "30"))

A_MIN, A_MAX = 0.05, 0.95
M_MIN, M_MAX = 0.0, 100.0
DEFAULT_SEGMENTS = 16384
COARSE_SEGMENTS = 256
FINE_SEGMENTS = 16384
PLOT_SAMPLES = 240
WANT_MODES = 3

# 内置样例：空弦 / 居中 100 kg 重夹具 / 0.05002 m 偏心（100 kg）
PRESETS = [
    {
        "id": "empty",
        "name": "空弦（无夹具）",
        "a": 0.5,
        "m": 0.0,
        "tag": "基准",
        "desc": "两端固定、无点质量，理论频率 f_n = n/2 Hz（n=1,2,3…）。",
    },
    {
        "id": "center-heavy",
        "name": "居中重夹具 a=0.50000 m, m=100 kg",
        "a": 0.5,
        "m": 100.0,
        "tag": "关键工况",
        "desc": "重夹具近似固定中点：第一阶为质量-弹簧低频模态；第二阶恰为 "
        "k=2π 的夹点节点模态（夹点位移≈0），第三阶紧邻第二阶（约 1.0010 Hz），须分别显示。",
    },
    {
        "id": "eccentric",
        "name": "偏心夹具 a=0.05002 m, m=100 kg",
        "a": 0.05002,
        "m": 100.0,
        "tag": "偏心",
        "desc": "夹点靠近左端且刻意不取网格整数对齐，检验夹点显式节点与变间距网格。",
    },
]
PRESET_BY_ID = {p["id"]: p for p in PRESETS}

app = Flask(__name__)

_convergence_lock = threading.Lock()
_convergence_cache: Dict[str, Dict[str, Any]] = {}


class ParamError(ValueError):
    """输入校验错误（HTTP 400）。"""


class SolverError(RuntimeError):
    """C++ 求解器执行/返回错误（HTTP 502）。"""


# ---------------------------------------------------------------------------
# 参数校验
# ---------------------------------------------------------------------------
def _as_float(value: Any, label: str, lo: float, hi: float, unit: str) -> float:
    if isinstance(value, bool):  # bool 是 int 子类，显式拒绝
        raise ParamError(f"{label}必须是数字")
    if isinstance(value, str):
        text = value.strip()
        if text == "":
            raise ParamError(f"{label}不能为空")
        try:
            v = float(text)
        except ValueError:
            raise ParamError(f"{label}“{value}”不是有效数字") from None
    elif isinstance(value, (int, float)):
        v = float(value)
    else:
        raise ParamError(f"{label}必须是数字")
    if not math.isfinite(v):
        raise ParamError(f"{label}必须是有限数字")
    if v < lo or v > hi:
        if unit == "m":
            rng = f"{lo:g}～{hi:g} 米"
        else:
            rng = f"{lo:g}～{hi:g} 千克"
        raise ParamError(f"{label}超出允许范围：必须在 {rng} 之间（当前 {v:g} {unit}）")
    return v


def validate_params(a_raw: Any, m_raw: Any) -> Tuple[float, float]:
    a = _as_float(a_raw, "夹点距左端距离 a", A_MIN, A_MAX, "m")
    m = _as_float(m_raw, "夹具质量 m", M_MIN, M_MAX, "kg")
    return a, m


def _segments(value: Any) -> int:
    if value is None or value == "":
        return DEFAULT_SEGMENTS
    try:
        n = int(str(value))
    except (TypeError, ValueError):
        raise ParamError("网格段数必须是整数（256 或 16384）") from None
    if n not in (COARSE_SEGMENTS, FINE_SEGMENTS) and not (8 <= n <= 200000):
        raise ParamError("网格段数无效（可选 256 或 16384）")
    return n


# ---------------------------------------------------------------------------
# C++ 子进程封装
# ---------------------------------------------------------------------------
def run_cpp(args: list[str], timeout: float = SOLVER_TIMEOUT) -> Dict[str, Any]:
    try:
        proc = subprocess.run(
            [SOLVER_BIN, *args],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except FileNotFoundError:
        raise SolverError(
            f"找不到 C++ 求解器：{SOLVER_BIN}（请先在项目根目录执行 make，"
            "或在 Docker 中由镜像构建）"
        ) from None
    except subprocess.TimeoutExpired:
        raise SolverError(f"C++ 求解器超时（{timeout:.0f}s）") from None

    stdout = (proc.stdout or "").strip()
    try:
        data = json.loads(stdout) if stdout else {}
    except json.JSONDecodeError:
        raise SolverError(
            f"C++ 求解器返回非 JSON（rc={proc.returncode}）："
            f"{(proc.stderr or stdout)[:300]}"
        ) from None
    if not data.get("ok", False):
        raise SolverError(str(data.get("error") or (proc.stderr or "求解器未知错误")))
    return data


def solve_cable(a: float, m: float, segments: int) -> Dict[str, Any]:
    return run_cpp(
        [
            "solve",
            "--a", format(a, ".17g"),
            "--m", format(m, ".17g"),
            "--n", str(segments),
            "--want", str(WANT_MODES),
            "--samples", str(PLOT_SAMPLES),
        ]
    )


def convergence_report(preset: Dict[str, Any], refresh: bool = False) -> Dict[str, Any]:
    pid = preset["id"]
    with _convergence_lock:
        if not refresh and pid in _convergence_cache:
            return _convergence_cache[pid]
        report = run_cpp(
            [
                "compare",
                "--a", format(preset["a"], ".17g"),
                "--m", format(preset["m"], ".17g"),
                "--coarse", str(COARSE_SEGMENTS),
                "--fine", str(FINE_SEGMENTS),
            ]
        )
        bundle = {
            "id": pid,
            "name": preset["name"],
            "tag": preset["tag"],
            "a": preset["a"],
            "m": preset["m"],
            "compare": report,
        }
        _convergence_cache[pid] = bundle
        return bundle


# ---------------------------------------------------------------------------
# 路由
# ---------------------------------------------------------------------------
@app.get("/healthz")
def healthz() -> Any:
    return jsonify(
        {
            "ok": True,
            "solver": SOLVER_BIN,
            "solver_exists": Path(SOLVER_BIN).exists(),
            "presets": [p["id"] for p in PRESETS],
        }
    )


@app.get("/api/presets")
def api_presets() -> Any:
    return jsonify({"ok": True, "presets": PRESETS,
                    "bounds": {"a_min": A_MIN, "a_max": A_MAX,
                               "m_min": M_MIN, "m_max": M_MAX,
                               "coarse": COARSE_SEGMENTS,
                               "fine": FINE_SEGMENTS}})


def _request_params() -> Tuple[Any, Any, Any]:
    """从 JSON body / 表单 / 查询串取参数。"""
    if request.method == "POST" and request.is_json:
        body = request.get_json(silent=True) or {}
        return body.get("a"), body.get("m"), body.get("segments", body.get("n"))
    if request.form:
        return request.form.get("a"), request.form.get("m"), request.form.get("segments", request.form.get("n"))
    return request.args.get("a"), request.args.get("m"), request.args.get("segments", request.args.get("n"))


@app.route("/api/solve", methods=["GET", "POST"])
@app.route("/solve", methods=["GET", "POST"])
def api_solve() -> Any:
    a_raw, m_raw, n_raw = _request_params()
    try:
        a, m = validate_params(a_raw, m_raw)
        n = _segments(n_raw)
        data = solve_cable(a, m, n)
    except ParamError as exc:
        return jsonify({"ok": False, "error": str(exc)}), 400
    except SolverError as exc:
        return jsonify({"ok": False, "error": f"求解失败：{exc}"}), 502
    return jsonify(data)


@app.get("/api/convergence")
def api_convergence() -> Any:
    refresh = request.args.get("refresh") in ("1", "true", "yes")
    try:
        reports = [convergence_report(p, refresh=refresh) for p in PRESETS]
    except SolverError as exc:
        return jsonify({"ok": False, "error": f"收敛对照计算失败：{exc}"}), 502
    # 汇总最大细档相对误差，便于页面直接判定 < 0.01%
    worst_fine = 0.0
    worst_cf = 0.0
    for bundle in reports:
        for row in bundle["compare"]["orders"]:
            worst_fine = max(worst_fine, row["rel_err_fine_vs_ref"])
            worst_cf = max(worst_cf, row["rel_diff_256_16384"])
    return jsonify(
        {
            "ok": True,
            "coarse_segments": COARSE_SEGMENTS,
            "fine_segments": FINE_SEGMENTS,
            "threshold": 1e-4,
            "worst_rel_err_fine": worst_fine,
            "worst_rel_diff_coarse_fine": worst_cf,
            "reports": reports,
        }
    )


@app.get("/api/selftest")
def api_selftest() -> Any:
    """运行普通构建 C++ 内置断言（不含 ASan；ASan 自测在交付验证中执行）。"""
    try:
        proc = subprocess.run(
            [SOLVER_BIN, "selftest"], capture_output=True, text=True,
            timeout=120, check=False,
        )
    except FileNotFoundError:
        return jsonify({"ok": False, "error": f"找不到求解器 {SOLVER_BIN}"}), 502
    except subprocess.TimeoutExpired:
        return jsonify({"ok": False, "error": "selftest 超时"}), 502
    output = (proc.stdout or "") + (proc.stderr or "")
    return jsonify({"ok": proc.returncode == 0, "rc": proc.returncode, "output": output})


@app.get("/")
def index() -> Any:
    # 首屏直接用居中重夹具样例服务端渲染一份数据，无 JS 也能看到结果
    initial: Optional[Dict[str, Any]] = None
    initial_error: Optional[str] = None
    try:
        initial = solve_cable(PRESET_BY_ID["center-heavy"]["a"],
                              PRESET_BY_ID["center-heavy"]["m"],
                              FINE_SEGMENTS)
    except SolverError as exc:
        initial_error = str(exc)
    return render_template(
        "index.html",
        presets=PRESETS,
        initial_json=json.dumps(initial, ensure_ascii=False) if initial else "null",
        initial_error=initial_error,
        bounds={"a_min": A_MIN, "a_max": A_MAX, "m_min": M_MIN, "m_max": M_MAX},
    )


if __name__ == "__main__":
    app.run(host=HOST, port=PORT, threaded=True)
