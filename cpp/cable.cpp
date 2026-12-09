// cable.cpp — 两端固定拉索 + 点质量夹具的一维小振幅横振求解器
//
// 物理模型（SI 单位）：
//   弦长 L = 1 m，张力 T = 1 N，线密度 mu = 1 kg/m
//   夹具为位于 x = a (0.05 <= a <= 0.95 m) 的点质量 m (0 <= m <= 100 kg)
//
// 控制方程（x != a）：
//   mu * w_tt = T * w_xx
// 简谐振型 phi(x) e^{i omega t} 满足 phi'' + k^2 phi = 0,  k = omega sqrt(mu/T)
// 边界：phi(0) = phi(L) = 0
// 夹点连续：phi(a-) = phi(a+)
// 点质量力平衡：T (phi'(a+) - phi'(a-)) + m omega^2 phi(a) = 0
//
// 数值方法：
//   1. 以夹点为显式节点构造分段均匀网格，总段数为 N（左右段数取整后之和
//      恰为 N），因此 256 / 16384 段语义明确且夹点始终在网格节点上。
//   2. 线性有限元 + 行和集中质量（等价于变间距中心差分），得到三对角广义
//      特征问题 K u = lambda M u, lambda = omega^2；夹点质量叠加到该节点
//      的集中质量对角元。
//   3. 经 M^{-1/2} 变换为对称三对角标准特征问题，用 LDL 惯性计数（Sturm）
//      + 二分求前 K 阶特征值。
//   4. 由特征值三点递推从左端 shooting 求振型，Rayleigh 商修正后再递推；
//      最大绝对位移归一为 1，再线性采样到均匀绘图网格。
//
// 子命令：
//   solve    --a A --m M [--n N] [--want K] [--samples S]
//   compare  --a A --m M [--coarse 256] [--fine 16384]
//   selftest
//
// 仅使用 C++17 标准库。

#include <sys/resource.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace cable {

constexpr double LENGTH = 1.0;   // 弦长 m
constexpr double TENSION = 1.0;  // 张力 N
constexpr double DENSITY = 1.0;  // 线密度 kg/m（本程序参数固定为题设值）
constexpr double A_MIN = 0.05;
constexpr double A_MAX = 0.95;
constexpr double M_MIN = 0.0;
constexpr double M_MAX = 100.0;

struct Mode {
    int order = 0;
    double omega = 0.0;
    double freq_hz = 0.0;
    double k = 0.0;
    double clamp_u = 0.0;  // 归一化后夹点位移（带符号）
    std::vector<double> shape_x;
    std::vector<double> shape_u;
};

struct Solution {
    double a = 0.0;
    double m = 0.0;
    int segments = 0;
    int clamp_index = 0;
    long peak_rss_kb = 0;
    std::vector<Mode> modes;
};

static long peakRssKb() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) == 0) return static_cast<long>(ru.ru_maxrss);
    return -1;
}

static std::string num(double v, int prec = 12) {
    std::ostringstream os;
    os << std::setprecision(prec) << std::defaultfloat << v;
    return os.str();
}

// ---------------------------------------------------------------------------
// 网格：节点 0..N，夹点 a 为第 c = round(a*N) 个节点，两侧各自均匀
// ---------------------------------------------------------------------------
struct Grid {
    int N = 0;
    int c = 0;
    std::vector<double> x;  // 长度 N+1
    std::vector<double> h;  // 长度 N，h[i] = x[i+1]-x[i]
};

static Grid buildGrid(double a, int N) {
    Grid g;
    g.N = N;
    int c = static_cast<int>(std::llround(a * static_cast<double>(N)));
    c = std::max(1, std::min(N - 1, c));
    g.c = c;
    const int nL = c;          // 左段段数
    const int nR = N - c;      // 右段段数
    g.x.assign(N + 1, 0.0);
    g.h.assign(N, 0.0);
    for (int i = 0; i <= nL; ++i)
        g.x[i] = a * static_cast<double>(i) / static_cast<double>(nL);
    g.x[nL] = a;  // 消除舍入
    for (int j = 1; j <= nR; ++j)
        g.x[nL + j] =
            a + (LENGTH - a) * static_cast<double>(j) / static_cast<double>(nR);
    g.x[N] = LENGTH;
    for (int i = 0; i < N; ++i) g.h[i] = g.x[i + 1] - g.x[i];
    return g;
}

// ---------------------------------------------------------------------------
// 三对角惯性计数：A 为对称三对角（对角 d，次对角 off，off 长度 n-1）。
// 返回 A - lambda I 的负 LDL 主元个数 = A 中严格小于 lambda 的特征值个数。
// LDL 主元递推 p0 = d0-lambda; pi = di-lambda - off[i-1]^2 / p_{i-1}。
// ---------------------------------------------------------------------------
static int countBelow(double lambda, const std::vector<double>& d,
                      const std::vector<double>& off) {
    const int n = static_cast<int>(d.size());
    double pivot = d[0] - lambda;
    int neg = (pivot < 0.0) ? 1 : 0;
    for (int i = 1; i < n; ++i) {
        const double b2 = off[i - 1] * off[i - 1];
        double pprev = pivot;
        if (std::fabs(pprev) < 1e-300)
            pprev = (pprev == 0.0 ? 1e-300
                                  : std::copysign(1e-300, pprev));
        pivot = (d[i] - lambda) - b2 / pprev;
        if (!std::isfinite(pivot)) pivot = d[i] - lambda;  // 兜底
        if (pivot < 0.0) ++neg;
    }
    return neg;
}

// 二分求前 want 个特征值 lambda = omega^2（升序）
static std::vector<double> firstEigenvalues(const std::vector<double>& d,
                                            const std::vector<double>& off,
                                            int want) {
    const int n = static_cast<int>(d.size());
    double gersh = 0.0;
    for (int i = 0; i < n; ++i) {
        double r = std::fabs(d[i]);
        if (i > 0) r += std::fabs(off[i - 1]);
        if (i + 1 < n) r += std::fabs(off[i]);
        gersh = std::max(gersh, r);
    }
    const double hiBound = gersh + 1.0;  // Geršgorin 上界之外
    std::vector<double> lam(want, 0.0);
    double searchLo = 0.0;  // A 正定，lambda=0 时计数为 0
    for (int j = 0; j < want; ++j) {
        double lo = searchLo;
        double hi = hiBound;
        for (int it = 0; it < 120; ++it) {
            const double mid = 0.5 * (lo + hi);
            if (mid == lo || mid == hi) break;  // 达到浮点分辨率
            if (countBelow(mid, d, off) >= j + 1)
                hi = mid;
            else
                lo = mid;
        }
        lam[j] = 0.5 * (lo + hi);
        searchLo = lo;
    }
    return lam;
}

// 三点递推 shooting：左端 u[0]=0, u[1]=1，逐节点求 u[i+1]。
// 内部节点方程：Ke[i-1] u[i-1] + (Kd[i]-lam M[i]) u[i] + Ke[i] u[i+1] = 0，
// Ke[i] = -T/h[i] 为边 i（节点 i 与 i+1）的刚度耦合。
// 返回长度 N+1 的 u；u[N] 是右端边界残差（真实边界条件要求其为 0）。
static std::vector<double> march(const Grid& g, const std::vector<double>& M,
                                 const std::vector<double>& Kd,
                                 const std::vector<double>& Ke, double lam) {
    const int N = g.N;
    std::vector<double> u(N + 1, 0.0);
    u[0] = 0.0;
    u[1] = 1.0;
    for (int i = 1; i <= N - 1; ++i) {
        const double diag = Kd[i] - lam * M[i];
        const double rhs = diag * u[i] + Ke[i - 1] * u[i - 1];
        u[i + 1] = -rhs / Ke[i];
    }
    return u;
}

static double rayleighQuotient(const Grid& g, const std::vector<double>& M,
                               const std::vector<double>& u) {
    const int N = g.N;
    double num = 0.0, den = 0.0;
    for (int i = 0; i < N; ++i) {
        const double du = u[i + 1] - u[i];
        num += (TENSION / g.h[i]) * du * du;
    }
    for (int i = 1; i <= N - 1; ++i) den += M[i] * u[i] * u[i];
    return num / den;
}

// 线性插值到均匀绘图网格；xCoords=true 时只输出横坐标
static std::vector<double> sampleUniform(const Grid& g,
                                         const std::vector<double>& u, int S,
                                         bool xCoords) {
    std::vector<double> out(S + 1, 0.0);
    int seg = 0;
    for (int q = 0; q <= S; ++q) {
        const double xp = LENGTH * static_cast<double>(q) / S;
        if (xCoords) {
            out[q] = xp;
            continue;
        }
        while (seg < g.N - 1 && g.x[seg + 1] < xp) ++seg;
        const double x0 = g.x[seg];
        const double x1 = g.x[seg + 1];
        const double t = (x1 > x0) ? (xp - x0) / (x1 - x0) : 0.0;
        out[q] = u[seg] + t * (u[seg + 1] - u[seg]);
    }
    return out;
}

// 核心求解
static Solution solveCable(double a, double m, int N, int wantModes,
                           int plotSamples) {
    Solution sol;
    sol.a = a;
    sol.m = m;
    sol.segments = N;
    Grid g = buildGrid(a, N);
    sol.clamp_index = g.c;

    const int nDOF = N - 1;  // 内部节点 1..N-1
    std::vector<double> M(N + 1, 0.0), Kd(N + 1, 0.0), Ke(N, 0.0);
    for (int i = 0; i < N; ++i) Ke[i] = -TENSION / g.h[i];
    for (int i = 1; i <= N - 1; ++i) {
        M[i] = 0.5 * (g.h[i - 1] + g.h[i]);  // 线性 FEM 行和集中质量
        if (i == g.c) M[i] += m;              // 夹具点质量
        Kd[i] = TENSION * (1.0 / g.h[i - 1] + 1.0 / g.h[i]);
    }

    // 对称三对角标准特征问题 A = M^-1/2 K M^-1/2
    std::vector<double> Ad(nDOF, 0.0), Ae(nDOF - 1, 0.0);
    for (int d = 0; d < nDOF; ++d) Ad[d] = Kd[d + 1] / M[d + 1];
    for (int d = 0; d < nDOF - 1; ++d) {
        const int i = d + 1;  // 边 (i, i+1) 对应 DOF d, d+1
        Ae[d] = Ke[i] / std::sqrt(M[i] * M[i + 1]);
    }

    std::vector<double> lambdas = firstEigenvalues(Ad, Ae, wantModes);

    const double twoPi = 2.0 * std::acos(-1.0);
    for (int j = 0; j < wantModes; ++j) {
        double lam = lambdas[j];
        std::vector<double> u = march(g, M, Kd, Ke, lam);
        // Rayleigh 商修正特征值并重新递推，两轮即可收敛到离散特征向量
        for (int ref = 0; ref < 2; ++ref) {
            u[N] = 0.0;  // 右端固定边界，march 给出的 u[N] 是残差
            const double lamRq = rayleighQuotient(g, M, u);
            if (std::isfinite(lamRq) && lamRq > 0.0) lam = lamRq;
            u = march(g, M, Kd, Ke, lam);
        }
        u[0] = 0.0;
        u[N] = 0.0;

        Mode mode;
        mode.order = j + 1;
        mode.omega = std::sqrt(lam);
        mode.k = mode.omega * std::sqrt(DENSITY / TENSION);
        mode.freq_hz = mode.omega / twoPi;

        double umax = 0.0;
        for (int i = 1; i <= N - 1; ++i) umax = std::max(umax, std::fabs(u[i]));
        if (!(umax > 0.0)) umax = 1.0;
        const double inv = 1.0 / umax;
        for (int i = 0; i <= N; ++i) u[i] *= inv;  // 最大位移幅值归一为 1
        mode.clamp_u = u[g.c];

        if (plotSamples > 0) {
            mode.shape_x = sampleUniform(g, u, plotSamples, true);
            mode.shape_u = sampleUniform(g, u, plotSamples, false);
            // 显示用振型再按采样最大值归一，保证绘出曲线的最大幅值恰为 1
            double sMax = 0.0;
            for (double v : mode.shape_u) sMax = std::max(sMax, std::fabs(v));
            if (sMax > 0.0 && std::isfinite(sMax)) {
                const double fscale = 1.0 / sMax;
                for (double& v : mode.shape_u) v *= fscale;
                mode.clamp_u *= fscale;  // 夹点标记与曲线同一归一尺度
            }
        }
        sol.modes.push_back(std::move(mode));
    }
    sol.peak_rss_kb = peakRssKb();
    return sol;
}

// ---------------------------------------------------------------------------
// 解析参考根：分段正弦特征方程
//   F(k) = m k^2 sin(k a) sin(k(1-a)) - T k sin(k) = 0
// （T=mu=1；夹点位移为 0 的模态表现为 sin(ka)=sin(k)=0 的公共零点，
//   乘开后的 F 仍带符号变化，扫描可命中。）
// m==0 时直接给出 n*pi 精确波数。
// ---------------------------------------------------------------------------
static std::vector<double> analyticRoots(double a, double m, int want,
                                         double kMax = 80.0) {
    const double pi = std::acos(-1.0);
    std::vector<double> roots;
    if (m == 0.0) {
        for (int n = 1; n <= want; ++n) roots.push_back(static_cast<double>(n) * pi);
        return roots;
    }
    auto F = [&](double k) {
        return m * k * k * std::sin(k * a) * std::sin(k * (LENGTH - a)) -
               TENSION * k * std::sin(k);
    };
    const double step = 5e-5;
    double prevK = 1e-8;
    double prevF = F(prevK);
    for (double k = prevK + step; k <= kMax; k += step) {
        const double f = F(k);
        if (std::isfinite(f) && std::isfinite(prevF) && prevF != 0.0 &&
            f != 0.0 && prevF * f < 0.0) {
            double lo = prevK, hi = k;
            double flo = prevF;
            for (int it = 0; it < 200; ++it) {
                const double mid = 0.5 * (lo + hi);
                const double fm = F(mid);
                if (flo * fm <= 0.0) {
                    hi = mid;
                } else {
                    lo = mid;
                    flo = fm;
                }
                if (hi - lo < 1e-14) break;
            }
            roots.push_back(0.5 * (lo + hi));
        }
        prevK = k;
        prevF = f;
    }
    std::sort(roots.begin(), roots.end());
    roots.erase(std::unique(roots.begin(), roots.end(),
                            [](double x, double y) { return std::fabs(x - y) < 1e-9; }),
                roots.end());
    roots.resize(std::min<int>(want, static_cast<int>(roots.size())));
    return roots;
}

// ---------------------------------------------------------------------------
// 极小稠密 Jacobi 特征值（仅 selftest 交叉验证三对角路径）
// ---------------------------------------------------------------------------
static std::vector<double> denseJacobiEigenvalues(std::vector<std::vector<double>> A,
                                                    int maxSweeps = 200) {
    const int n = static_cast<int>(A.size());
    for (int sweep = 0; sweep < maxSweeps; ++sweep) {
        double offSum = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) offSum += A[p][q] * A[p][q];
        if (offSum < 1e-24) break;
        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                if (std::fabs(A[p][q]) < 1e-18) continue;
                const double app = A[p][p], aqq = A[q][q], apq = A[p][q];
                const double tau = (aqq - app) / (2.0 * apq);
                const double t = (tau >= 0.0 ? 1.0 : -1.0) /
                                 (std::fabs(tau) + std::sqrt(1.0 + tau * tau));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;
                for (int k = 0; k < n; ++k) {
                    const double akp = A[k][p], akq = A[k][q];
                    A[k][p] = c * akp - s * akq;
                    A[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; ++k) {
                    const double apk = A[p][k], aqk = A[q][k];
                    A[p][k] = c * apk - s * aqk;
                    A[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    std::vector<double> ev(n);
    for (int i = 0; i < n; ++i) ev[i] = A[i][i];
    std::sort(ev.begin(), ev.end());
    return ev;
}

// 独立构造稠密变换矩阵（直接由物理 K/M 组装），供 Jacobi 对照
static std::vector<double> denseReferenceLambdas(double a, double m, int N, int want) {
    Grid g = buildGrid(a, N);
    const int n = N - 1;
    std::vector<double> M(N + 1, 0.0);
    for (int i = 1; i <= N - 1; ++i) {
        M[i] = 0.5 * (g.h[i - 1] + g.h[i]);
        if (i == g.c) M[i] += m;
    }
    std::vector<std::vector<double>> K(n, std::vector<double>(n, 0.0));
    for (int d = 0; d < n; ++d) {
        const int i = d + 1;
        K[d][d] = TENSION * (1.0 / g.h[i - 1] + 1.0 / g.h[i]);
        if (d + 1 < n) {
            const double kc = -TENSION / g.h[i];  // 边 (i, i+1)
            K[d][d + 1] = kc;
            K[d + 1][d] = kc;
        }
    }
    std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
    for (int d = 0; d < n; ++d)
        for (int e = 0; e < n; ++e)
            A[d][e] = K[d][e] / std::sqrt(M[d + 1] * M[e + 1]);
    std::vector<double> ev = denseJacobiEigenvalues(A);
    ev.resize(want);
    return ev;
}

// ---------------------------------------------------------------------------
// JSON 输出
// ---------------------------------------------------------------------------
static void printSolveJson(const Solution& sol, int samples) {
    std::cout << "{\n";
    std::cout << "  \"ok\": true,\n";
    std::cout << "  \"schema\": \"cable-solve/v1\",\n";
    std::cout << "  \"params\": {\"L\": " << num(LENGTH) << ", \"T\": "
              << num(TENSION) << ", \"mu\": " << num(DENSITY)
              << ", \"a\": " << num(sol.a) << ", \"m\": " << num(sol.m)
              << ", \"segments\": " << sol.segments << "},\n";
    std::cout << "  \"peak_rss_kb\": " << sol.peak_rss_kb << ",\n";
    std::cout << "  \"plot_samples\": " << samples << ",\n";
    std::cout << "  \"modes\": [\n";
    for (size_t j = 0; j < sol.modes.size(); ++j) {
        const Mode& md = sol.modes[j];
        std::cout << "    {\"order\": " << md.order
                  << ", \"omega\": " << num(md.omega, 15)
                  << ", \"freq_hz\": " << num(md.freq_hz, 15)
                  << ", \"k\": " << num(md.k, 15)
                  << ", \"clamp_x\": " << num(sol.a)
                  << ", \"clamp_u\": " << num(md.clamp_u, 12)
                  << ", \"clamp_abs\": " << num(std::fabs(md.clamp_u), 12)
                  << ", \"shape_x\": [";
        for (size_t i = 0; i < md.shape_x.size(); ++i)
            std::cout << (i ? ", " : "") << num(md.shape_x[i], 10);
        std::cout << "], \"shape_u\": [";
        for (size_t i = 0; i < md.shape_u.size(); ++i)
            std::cout << (i ? ", " : "") << num(md.shape_u[i], 10);
        std::cout << "]}";
        if (j + 1 < sol.modes.size()) std::cout << ",";
        std::cout << "\n";
    }
    std::cout << "  ]\n}\n";
}

static std::string jsonEscape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x",
                                  static_cast<unsigned char>(c));
                    out += buf;
                } else {
                    out.push_back(c);
                }
        }
    }
    return out;
}

static void printErrorJson(const std::string& msg) {
    std::cout << "{\"ok\": false, \"error\": \"" << jsonEscape(msg) << "\"}\n";
}

struct CompareRow {
    int order;
    double f_coarse;
    double f_fine;
    double f_ref;
    double rel_diff_coarse_fine;
    double rel_err_fine_ref;
};

static int cmdCompare(double a, double m, int nCoarse, int nFine) {
    const int want = 3;
    Solution sc = solveCable(a, m, nCoarse, want, 0);
    Solution sf = solveCable(a, m, nFine, want, 0);
    std::vector<double> refK = analyticRoots(a, m, want);
    const double twoPi = 2.0 * std::acos(-1.0);

    std::vector<CompareRow> rows;
    for (int j = 0; j < want; ++j) {
        CompareRow r;
        r.order = j + 1;
        r.f_coarse = sc.modes[j].freq_hz;
        r.f_fine = sf.modes[j].freq_hz;
        r.f_ref = (j < static_cast<int>(refK.size())) ? refK[j] / twoPi
                                                       : std::numeric_limits<double>::quiet_NaN();
        r.rel_diff_coarse_fine =
            std::fabs(r.f_coarse - r.f_fine) / std::fabs(r.f_fine);
        r.rel_err_fine_ref =
            std::fabs(r.f_fine - r.f_ref) / std::fabs(r.f_ref);
        rows.push_back(r);
    }

    std::cout << "{\n";
    std::cout << "  \"ok\": true,\n";
    std::cout << "  \"a\": " << num(a) << ", \"m\": " << num(m) << ",\n";
    std::cout << "  \"coarse_segments\": " << nCoarse
              << ", \"fine_segments\": " << nFine << ",\n";
    std::cout << "  \"peak_rss_kb\": " << sf.peak_rss_kb << ",\n";
    std::cout << "  \"orders\": [\n";
    for (size_t j = 0; j < rows.size(); ++j) {
        const CompareRow& r = rows[j];
        std::cout << "    {\"order\": " << r.order
                  << ", \"f_coarse_hz\": " << num(r.f_coarse, 15)
                  << ", \"f_fine_hz\": " << num(r.f_fine, 15)
                  << ", \"f_reference_hz\": " << num(r.f_ref, 15)
                  << ", \"rel_diff_256_16384\": " << num(r.rel_diff_coarse_fine, 10)
                  << ", \"rel_err_fine_vs_ref\": " << num(r.rel_err_fine_ref, 10)
                  << "}" << (j + 1 < rows.size() ? "," : "") << "\n";
    }
    std::cout << "  ]\n}\n";
    return 0;
}

// ---------------------------------------------------------------------------
// selftest：关键工况断言（ASan 构建下同样运行）
// ---------------------------------------------------------------------------
static int failures = 0;

static void check(bool cond, const std::string& name, const std::string& detail = "") {
    if (cond) {
        std::cout << "  [PASS] " << name;
        if (!detail.empty()) std::cout << "  " << detail;
        std::cout << "\n";
    } else {
        ++failures;
        std::cout << "  [FAIL] " << name;
        if (!detail.empty()) std::cout << "  " << detail;
        std::cout << "\n";
    }
}

static int cmdSelftest() {
    std::cout << "cable_solver selftest\n";
    const double twoPi = 2.0 * std::acos(-1.0);

    // 1) 三对角路径 vs 稠密 Jacobi（小网格、偏心、带质量）
    {
        const double a = 0.37, m = 5.0;
        const int N = 96;
        Solution s = solveCable(a, m, N, 3, 0);
        std::vector<double> refLam = denseReferenceLambdas(a, m, N, 3);
        for (int j = 0; j < 3; ++j) {
            const double lamGot = s.modes[j].omega * s.modes[j].omega;
            const double err = std::fabs(lamGot - refLam[j]) / std::fabs(refLam[j]);
            check(err < 1e-8, "tridiagonal-vs-dense-Jacobi order " +
                                  std::to_string(j + 1),
                  "rel_lambda_err=" + num(err, 6));
        }
    }

    // 2) 三个内置样例：细档频率对解析根的误差 < 0.01%，粗细互差也 < 0.01%
    struct Preset {
        std::string name;
        double a, m;
    };
    const std::vector<Preset> presets = {
        {"empty", 0.5, 0.0},
        {"center-heavy", 0.5, 100.0},
        {"eccentric-0.05002", 0.05002, 100.0},
    };
    for (const auto& p : presets) {
        std::cout << "  -- preset " << p.name << " (a=" << num(p.a)
                  << ", m=" << num(p.m) << ")\n";
        Solution sc = solveCable(p.a, p.m, 256, 3, 0);
        Solution sf = solveCable(p.a, p.m, 16384, 3, 0);
        std::vector<double> refK = analyticRoots(p.a, p.m, 3);
        for (int j = 0; j < 3; ++j) {
            const double fc = sc.modes[j].freq_hz;
            const double ff = sf.modes[j].freq_hz;
            const double fr = refK[j] / twoPi;
            const double eCF = std::fabs(fc - ff) / std::fabs(ff);
            const double eFine = std::fabs(ff - fr) / std::fabs(fr);
            check(eFine < 1e-4,
                  p.name + " order " + std::to_string(j + 1) + " fine rel err < 1e-4",
                  "f_fine=" + num(ff, 10) + " f_ref=" + num(fr, 10) +
                      " err=" + num(eFine, 3));
            check(eCF < 1e-4,
                  p.name + " order " + std::to_string(j + 1) + " 256-vs-16384 < 1e-4",
                  "rel_diff=" + num(eCF, 3));
        }
    }

    // 3) 居中重夹具：第二阶夹点位移 < 1e-5；第二、三阶频率分离且分别为
    //    f2 ≈ 1.0 Hz（夹点节点），f3 ≈ 1.001012 Hz
    {
        Solution s = solveCable(0.5, 100.0, 16384, 3, 240);
        const double f2 = s.modes[1].freq_hz;
        const double f3 = s.modes[2].freq_hz;
        const double c2 = std::fabs(s.modes[1].clamp_u);
        check(c2 < 1e-5, "center-heavy order2 clamp |u| < 1e-5",
              "|u_clamp|=" + num(c2, 6));
        check(std::fabs(f2 - 1.0) < 1e-6, "center-heavy order2 f ≈ 1.000000 Hz",
              "f2=" + num(f2, 12));
        check(f3 > f2 + 5e-4, "center-heavy order2/order3 separated > 5e-4 Hz",
              "f2=" + num(f2, 10) + " f3=" + num(f3, 10) +
                  " gap=" + num(f3 - f2, 6));
        check(std::fabs(f3 - 1.00101218) < 2e-6,
              "center-heavy order3 f ≈ 1.001012 Hz", "f3=" + num(f3, 12));
        // 归一化检查
        for (const auto& md : s.modes) {
            double mx = 0.0;
            for (double v : md.shape_u) mx = std::max(mx, std::fabs(v));
            check(std::fabs(mx - 1.0) < 1e-6,
                  "mode " + std::to_string(md.order) + " normalized max|u|=1",
                  "max=" + num(mx, 8));
        }
    }

    // 4) 空弦解析频率精确对照
    {
        Solution s = solveCable(0.5, 0.0, 16384, 3, 0);
        for (int j = 0; j < 3; ++j) {
            const double exact = (j + 1) * 0.5;  // n/(2L) * sqrt(T/mu)
            const double err = std::fabs(s.modes[j].freq_hz - exact) / exact;
            check(err < 1e-7, "empty string order " + std::to_string(j + 1) +
                                  " f = n/2 Hz",
                  "f=" + num(s.modes[j].freq_hz, 12) + " err=" + num(err, 3));
        }
    }

    // 5) 确定性：同参数连解两次，频率与振型逐值一致
    {
        Solution s1 = solveCable(0.5, 100.0, 16384, 3, 240);
        Solution s2 = solveCable(0.5, 100.0, 16384, 3, 240);
        bool same = true;
        for (int j = 0; j < 3; ++j) {
            if (s1.modes[j].freq_hz != s2.modes[j].freq_hz) same = false;
            if (s1.modes[j].clamp_u != s2.modes[j].clamp_u) same = false;
            for (size_t i = 0; i < s1.modes[j].shape_u.size(); ++i)
                if (s1.modes[j].shape_u[i] != s2.modes[j].shape_u[i]) same = false;
        }
        check(same, "deterministic repeated fine solve (freq + shapes bit-identical)");
    }

    // 6) 记录普通构建细档求解进程的峰值 RSS（64 MiB 限值见交付验证）
    {
        const long rss = solveCable(0.5, 100.0, 16384, 3, 240).peak_rss_kb;
        std::cout << "  [INFO] peak_rss_kb(fine solve)=" << rss
                  << " (" << num(rss / 1024.0, 2) << " MiB, limit 64 MiB)\n";
        check(rss > 0 && rss < 64 * 1024, "ordinary fine-build peak RSS < 64 MiB",
              "peak_rss_kb=" + std::to_string(rss));
    }

    if (failures == 0) {
        std::cout << "SELFTEST_OK\n";
        return 0;
    }
    std::cout << "SELFTEST_FAILED failures=" << failures << "\n";
    return 1;
}

static bool parseDouble(const std::string& s, double& out) {
    if (s.empty()) return false;
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0') return false;
    if (!std::isfinite(v)) return false;
    out = v;
    return true;
}

static bool parseInt(const std::string& s, int& out) {
    if (s.empty()) return false;
    char* end = nullptr;
    const long v = std::strtol(s.c_str(), &end, 10);
    if (end == s.c_str() || *end != '\0') return false;
    out = static_cast<int>(v);
    return true;
}

}  // namespace cable

int main(int argc, char** argv) {
    using namespace cable;
    if (argc < 2) {
        std::cerr << "usage: cable_solver <solve|compare|selftest> [options]\n";
        return 2;
    }
    const std::string cmd = argv[1];
    if (cmd == "selftest") return cmdSelftest();

    double a = -1.0, m = -1.0;
    int N = 16384, want = 3, samples = 240;
    int nCoarse = 256, nFine = 16384;
    for (int i = 2; i + 1 < argc; i += 2) {
        const std::string key = argv[i];
        const std::string val = argv[i + 1];
        double dv;
        int iv;
        if (key == "--a") {
            if (!parseDouble(val, dv)) { printErrorJson("参数 a 不是有效数字"); return 2; }
            a = dv;
        } else if (key == "--m") {
            if (!parseDouble(val, dv)) { printErrorJson("参数 m 不是有效数字"); return 2; }
            m = dv;
        } else if (key == "--n") {
            if (!parseInt(val, iv)) { printErrorJson("段数 n 不是有效整数"); return 2; }
            N = iv;
        } else if (key == "--want") {
            if (!parseInt(val, iv)) { printErrorJson("阶数不是有效整数"); return 2; }
            want = iv;
        } else if (key == "--samples") {
            if (!parseInt(val, iv)) { printErrorJson("采样数不是有效整数"); return 2; }
            samples = iv;
        } else if (key == "--coarse") {
            if (!parseInt(val, iv)) { printErrorJson("粗档段数不是有效整数"); return 2; }
            nCoarse = iv;
        } else if (key == "--fine") {
            if (!parseInt(val, iv)) { printErrorJson("细档段数不是有效整数"); return 2; }
            nFine = iv;
        } else {
            printErrorJson("未知参数: " + key);
            return 2;
        }
    }

    if (cmd == "compare") {
        if (a < A_MIN || a > A_MAX) {
            printErrorJson("夹点距左端距离 a 必须在 0.05～0.95 米之间");
            return 2;
        }
        if (m < M_MIN || m > M_MAX) {
            printErrorJson("夹具质量 m 必须在 0～100 千克之间");
            return 2;
        }
        if (nCoarse < 8 || nFine < 8 || nCoarse >= nFine) {
            printErrorJson("段数配置无效（需 8 <= coarse < fine）");
            return 2;
        }
        return cmdCompare(a, m, nCoarse, nFine);
    }

    if (cmd != "solve") {
        std::cerr << "unknown subcommand: " << cmd << "\n";
        return 2;
    }
    if (a < A_MIN || a > A_MAX) {
        printErrorJson("夹点距左端距离 a 必须在 0.05～0.95 米之间");
        return 2;
    }
    if (m < M_MIN || m > M_MAX) {
        printErrorJson("夹具质量 m 必须在 0～100 千克之间");
        return 2;
    }
    if (N < 8 || N > 200000) {
        printErrorJson("段数 n 必须在 8～200000 之间");
        return 2;
    }
    if (want < 1 || want > 12) {
        printErrorJson("求解阶数必须在 1～12 之间");
        return 2;
    }
    if (samples < 0 || samples > 2000) {
        printErrorJson("绘图采样数必须在 0～2000 之间");
        return 2;
    }
    try {
        Solution sol = solveCable(a, m, N, want, samples);
        printSolveJson(sol, samples);
        return 0;
    } catch (const std::exception& e) {
        printErrorJson(std::string("C++ 求解异常: ") + e.what());
        return 1;
    }
}
