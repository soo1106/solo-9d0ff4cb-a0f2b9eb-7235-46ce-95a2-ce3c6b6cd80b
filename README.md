# 拉索测振夹具 · 前三阶频率与振型规避计算器

试车前评估“拉索装上测振夹具后要避开哪些频率”的 Flask 网页。
C++17 数值核求解两端固定拉索带点质量夹具的一维小振幅横振方程，
网页按频率从低到高列出前三阶、绘制归一化振型并标出夹点，
内置三个样例与 256/16384 段收敛对照。

- 弦长 `L = 1 m`，张力 `T = 1 N`，线密度 `μ = 1 kg/m`（题设固定）
- 夹点距左端 `a ∈ [0.05, 0.95] m`
- 夹具点质量 `m ∈ [0, 100] kg`
- 前三阶频率（Hz）、角频率、波数、夹点位移、241 点归一化振型 SVG
- 内置样例：**空弦**、**居中 100 kg 重夹具**（a=0.5）、**偏心 0.05002 m / 100 kg**
- 256 段 vs 16384 段逐阶误差对照，并与分段正弦解析根互验
- 输入越界/非数字只返回中文错误，页面只显示错误
- 普通 `g++ -O2` 构建的细档进程峰值 RSS ≈ 4.8 MiB（wait4 实测 6.6 MiB；
  经本沙箱 Flask 会话派生的会计值 ≤ 32 MiB），均远低于 **64 MiB** 限值
- 同参数连跑三次细档，频率与振型逐值一致（确定性，无随机数）

## 物理与数值方法

控制方程（`x ≠ a`）：

```
μ · w_tt = T · w_xx
w(0) = w(L) = 0
φ(a⁻) = φ(a⁺)                       （夹点位移连续）
T · [φ′(a⁺) − φ′(a⁻)] + m·ω²·φ(a) = 0   （点质量力平衡）
```

简谐解 `φ(x)e^{iωt}` 给出 `φ″ + k²φ = 0`，`k = ω√(μ/T)`。

C++ 求解器（`cpp/cable.cpp`，仅标准库）：

1. **夹点显式网格**：把 `a` 作为网格节点，左侧 `round(a·N)` 段、右侧 `N−c` 段，
   两侧各自均匀，总段数恰为 `N`（256 / 16384 语义明确；`a=0.05002` 不落在整数对齐点也精确处理）。
2. **线性有限元 + 行和集中质量**（等价变间距中心差分），组装三对角广义特征问题
   `K u = λ M u`，`λ = ω²`；夹点质量直接叠加到该节点集中质量对角元。
3. 经 `M^{-1/2}` 变换为对称三对角标准问题。**粗档（256 段）与一切小网格**仍用
   **LDL 惯性计数（Sturm 序列）+ 二分**求前 3 阶特征值（另含稠密 Jacobi 交叉验证）；
   **细档（N≥512）走加速路径**以降低连算 CPU：先用同一套组装逻辑构造 256 段粗网格、
   经 Sturm 二分得到粗网格特征值作为位移种子（实测种子相对误差 ≤1.2e-4，且始终落在
   目标特征值半间距的 1/20 以内），再在细网格三对角矩阵上做「固定位移逆迭代 +
   Rayleigh 商迭代（RQI，对称矩阵三次收敛）」，每阶仅需个位数次 O(N) 三对角求解。
   每个结果都用**相对残差 + Sturm 惯性计数（特征值序号）**双重核验，任一不过或阶序
   异常即整体回退到与原路径完全一致的全量二分，因此数值正确性不依赖迭代的经验假设。
4. 三点递推从左端 shooting 求振型，Rayleigh 商修正后再递推；
   最大绝对位移归一为 1，并在 241 个均匀绘图点上线性采样（输出采样再归一，保证绘出曲线峰值恰为 1）。
5. `compare` 子命令同时跑 256/16384 段，并用特征方程
   `m k² sin(ka) sin(k(1−a)) − T k sin k = 0` 扫描求解析参考根
   （`m=0` 时为 `k=nπ`）。

### 细档性能（24 组合首次求解，同机同 `g++ -O2` 构建）

对 6 个夹点 `{0.05002, 0.25, 0.5, 0.50002, 0.75, 0.94998}` × 4 个质量 `{0,1,50,100}`
共 24 种组合各做一次全新进程的 16384 段求解，`getrusage(RUSAGE_CHILDREN)` 累计
user+system CPU 秒（7 轮中位数，证据见 `tests/evidence/cpu-24-*.log`，
复跑 `python3 -I tests/bench_cpu.py <bin>`）：

| 版本 | 24 组细档累计 CPU（中位） | 单次均值 | 比值 |
|---|---|---|---|
| 原版（全量 Sturm 二分） | **1.0525 s** | 43.85 ms | 1.00 |
| 优化版（粗网格种子 + RQI） | **0.4167 s** | 17.36 ms | **0.396（约 1/2.5，≤ 0.5）** |

数值结果与原版一致：24 组合 × 两档共 144 项逐阶频率相对差最大 **1.46e-8（限 1e-7）**，
统一正负号后 34704 个振型点绝对差最大 **1.72e-5**、夹点位移绝对差最大 **4.80e-8**
（均限 1e-3）；居中 100 kg 细档第二阶 `f=0.999999993872 Hz`，与 `0.9999999939` 仅差
`2.79e-11 Hz`（限 1e-9），夹点 `|u|=8.63e-10` 仍为节点，且与第三阶分列。
完整 771 项断言见 `tests/evidence/combos-24-equivalence.log`
（`python3 -I tests/verify_24_combos.py <原版二进制> ./cable_solver`）。
JSON 数值由 `snprintf("%.*g")` 输出，与原 `ostringstream(defaultfloat)` 逐字节等价
（含 200 万随机数与边界值对照），接口字段与格式不变。


关键物理结果（细档 16384，对解析解误差 ~1e-8 相对量级）：

| 样例 | 阶次 | f (Hz) | 夹点 \|u(a)\|（归一化） |
|---|---|---|---|
| 空弦 a=0.5, m=0 | 1/2/3 | 0.50000000 / 1.00000000 / 1.50000000 | 0.7071 / 0 / 0.7071 |
| 居中重夹具 a=0.5, m=100 | 1 | **0.03177803** | 1.0000（质量-弹簧低频模态） |
| 居中重夹具 | 2 | **1.00000000** | **8.6e-10 < 1e-5（夹点节点）** |
| 居中重夹具 | 3 | **1.00101218** | 3.18e-3（与第 2 阶仅差 0.001012 Hz，分别显示） |
| 偏心 a=0.05002, m=100 | 1/2/3 | 0.07288860 / 0.52684230 / 1.05290809 | — |

收敛对照（实测，详见 `tests/evidence/convergence.json`）：

- 9 项“细档对解析解”相对误差最大值 **1.38e-8**（即 1.38e-6 %），全部 **< 0.01%**；
- 256↔16384 相对差最大值 **5.65e-5**（0.00565%），同样 < 0.01%。

## 目录结构

```
/workspace
├── app.py                  # Flask 后端：校验、子进程调用、API、首屏渲染
├── templates/index.html    # 单页：表单/样例/频率表/三张 SVG 振型卡/收敛表
├── static/app.js           # 原生 JS：fetch + SVG 绘图（无 CDN 依赖）
├── static/style.css
├── cpp/cable.cpp            # C++17 数值核（solve / compare / selftest）
├── Makefile                # make / make asan / make selftest / make asan-selftest
├── requirements.txt        # Flask
├── Dockerfile              # 多阶段：g++ 构建 → python:3.11-slim 运行
├── docker-compose.yml      # docker compose up --build，端口 5000
├── .dockerignore / .gitignore
├── tests/
│   ├── verify_web.py       # 94 项端到端验收（标准库，对运行中的服务）
│   ├── verify_24_combos.py # 24 组合 × 两档对原版的频率/振型/夹点严格等价（771 项）
│   ├── bench_cpu.py        # 24 组细档首次求解累计 CPU 基准（getrusage，多轮中位）
│   ├── js_smoke.js         # Node 无依赖前端渲染冒烟（DOM 桩 + 真实 JSON）
│   ├── run_local_verify.sh # 一键：make → C++ 自测 → 启动/复用 Flask → 94 项验收
│   ├── asan_check.sh       # ASan/UBSan 关键工况自测命令
│   └── evidence/           # 实测证据：构建、C++ 自测、ASan 自测、Web 验收、收敛 JSON、
│                           #   24 组合等价（combos-24-equivalence.log）、CPU 对照（cpu-24-*.log）
└── README.md
```

## 用 Docker Compose 启动（推荐）

```bash
docker compose up --build        # 前台启动；或加 -d 后台
# 浏览器打开 http://localhost:5000
docker compose logs -f
docker compose down
```

镜像为多阶段构建：构建阶段用 `g++ -O2` 编译 `cable_solver`，
运行阶段仅含 `python:3.11-slim` + Flask + 二进制（`CABLE_SOLVER=/usr/local/bin/cable_solver`），
并带 `/healthz` 健康检查。容器内也可直接运行数值自测：

```bash
docker compose exec cable-web cable_solver selftest
```

## 本地直接运行（无 Docker 时）

```bash
make                       # 生成 ./cable_solver（普通 -O2 构建）
python3 -m pip install -r requirements.txt
CABLE_SOLVER=$PWD/cable_solver python3 app.py
# http://localhost:5000
```

C++ 子命令也可单独使用：

```bash
./cable_solver selftest                                              # 内置断言
./cable_solver solve --a 0.5 --m 100 --n 16384 --samples 240         # JSON
./cable_solver compare --a 0.05002 --m 100 --coarse 256 --fine 16384
make asan && ./cable_solver_asan selftest                            # ASan+UBSan
```

## HTTP API

| 方法 | 路径 | 说明 |
|---|---|---|
| `GET` | `/` | 网页（首屏内置居中重夹具样例） |
| `GET` | `/healthz` | 健康检查 |
| `GET` | `/api/presets` | 三个内置样例与取值边界 |
| `GET/POST` | `/api/solve` | 参数 `a,m,segments(256\|16384，默认16384)`；返回前三阶频率与振型 |
| `GET` | `/api/convergence[?refresh=1]` | 三样品 256/16384/解析根对照（进程内缓存） |
| `GET` | `/api/selftest` | 运行普通构建 `cable_solver selftest` |

示例：

```bash
curl -s "http://localhost:5000/api/solve?a=0.50002&m=100&segments=16384"
curl -s -X POST http://localhost:5000/api/solve \
  -H 'Content-Type: application/json' -d '{"a":0.5,"m":100}'
# 越界返回 HTTP 400：{"ok":false,"error":"夹点距左端距离 a超出允许范围：必须在 0.05～0.95 米 之间（当前 0.04 m）"}
```

`/api/solve` 返回结构（节选）：

```json
{
  "ok": true,
  "params": {"a": 0.5, "m": 100.0, "segments": 16384},
  "peak_rss_kb": 4844,
  "modes": [
    {"order": 1, "omega": 0.199667277, "freq_hz": 0.0317780341,
     "clamp_x": 0.5, "clamp_u": 1.0,
     "shape_x": [0, 0.0041667, "..."], "shape_u": [0, "..."]}
  ]
}
```

## 验证结果（本交付环境实测）

- `make`（`-std=c++17 -O2 -Wall -Wextra -Wpedantic`）：零警告通过；
  `cable_solver selftest` 全部断言通过（`tests/evidence/cpp-selftest.log`），
  含三对角路径 vs 稠密 Jacobi（λ 相对误差 ~1e-13）、三样品 9 项收敛、
  居中二阶夹点 `|u|=8.6e-10 < 1e-5`、二三阶分离 0.001012 Hz、归一化、逐值确定性。
- 网页端到端 `python3 -I tests/verify_web.py`：**94/94 通过**
  （`tests/evidence/web-verify.log`），覆盖页面/资源、三样品频率、归一化、
  夹点断言、8 类越界输入 400、三次细档重复性、收敛阈值、RSS、`/api/selftest`。
- **24 组合 × 两档对原版严格等价**（`tests/verify_24_combos.py`，
  证据 `tests/evidence/combos-24-equivalence.log`）：**771/771 通过**。144 项逐阶频率
  相对差最大 1.46e-8（限 1e-7）；统一正负号后 34704 个 241 点振型绝对差最大 1.72e-5、
  夹点位移绝对差最大 4.80e-8（均限 1e-3）；居中 100 kg 第二阶仍为夹点节点，
  `f=0.999999993872 Hz` 与目标差 2.79e-11 Hz（限 1e-9）并与第三阶分列。
- **细档 CPU 降至 ≤ 一半**（`tests/bench_cpu.py`，证据 `tests/evidence/cpu-24-*.log`）：
  同机同 `g++ -O2` 构建，24 组细档首次求解累计子进程 CPU 中位数由原版 **1.0525 s**
  降至 **0.4167 s**，比值 **0.396**（约 2.53× 加速，要求 ≤0.5）；粗档与小网格仍走原
  Sturm 二分路径，结果不变；普通构建细档进程峰值 RSS 约 4.5–5 MiB（< 64 MiB）。
- ASan+UBSan 构建（`-O1 -g -fsanitize=address,undefined`）运行完整 selftest：
  `SELFTEST_OK`、全部断言 PASS（含 ASan 下 RSS≈34 MiB 仍 < 64 MiB 的检查）、
  无任何 sanitizer 诊断（`tests/evidence/asan-selftest-leak.log`，leak detection 开启；
  另有 `asan-selftest.log` 为含全部逐条样例输出的一次干净运行）；
  ASan 版 `solve/compare` 关键工况亦干净通过（证据见 `tests/evidence/asan-solve-center.json`、
  `asan-compare-center.json`、`asan-compare-ecc.json`）。
- 前端渲染冒烟 `node tests/js_smoke.js`：用最小 DOM 桩加载 `static/app.js` 并喂入真实
  求解 JSON，断言 3 张 SVG、3 条振型折线、3 个夹点标记、频率表 3 行、收敛表 9 行与
  关键频率字符串，输出 `JS_SMOKE_OK`。
- RSS：普通构建细档求解进程 `getrusage`/`wait4` 实测峰值 4.2–6.8 MiB
  （JSON `peak_rss_kb` 与父进程 `wait4 ru_maxrss` 一致），< 64 MiB。
- 重复性：同一参数连跑三次，JSON 中三阶 `freq_hz/omega/clamp_u/shape_x/shape_u`
  逐值相等（验收脚本断言）；C++ selftest 内部亦做了两次求解逐位比较。

## 已知环境限制（余项）

- 本构建沙箱**没有 Docker 守护进程、没有 docker CLI、无任何 capability
  （CapEff=0）且禁止 user namespace**，因此无法在此实际执行 `docker compose up`
  或构建镜像。已用独立 Compose v2 CLI 对 `docker-compose.yml` 做 `config`
  校验（结果见交付说明），并以与容器内完全相同的方式（Python 3.11 + Flask 3.1.3 +
  `g++ -O2` 二进制、`python app.py`、端口 5000）原生跑通全部 94 项验收；
  在具备 Docker 的交付环境执行 `docker compose up --build` 即可启动。
- 该沙箱内 ASan 运行时存在**间歇性信号风暴**（`AddressSanitizer:DEADLYSIGNAL`
  空报告循环），连 12 次最小 ASan hello-world 都有 4 次命中；判断为沙箱
  seccomp/cgroup（1 GiB 上限）与 ASan 信号处理的环境兼容问题，与本项目代码无关
  （普通构建从不出现；干净运行时 ASan 全量自测与关键工况均无诊断）。
  `tests/asan_check.sh` 记录了标准 ASan 自测命令；在正常 Docker/主机环境可直接复跑。
- 网页绘图为 241 点线性插值 SVG，满足前三阶展示；若后续需要更高阶（>3）、
  任意阶扫描或导出 CSV/图片，可在 `solve` 的 `--want/--samples` 上扩展。
