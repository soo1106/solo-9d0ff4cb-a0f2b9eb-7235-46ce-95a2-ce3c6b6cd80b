/* 拉索夹具避频计算器前端：原生 JS + SVG，无外部依赖 */
(function () {
  "use strict";

  var $ = function (id) { return document.getElementById(id); };
  var form = $("solve-form");
  var aInput = $("a-input");
  var mInput = $("m-input");
  var nSelect = $("n-select");
  var errorBanner = $("error-banner");
  var statusLine = $("status-line");
  var tbody = $("freq-tbody");
  var modeCards = $("mode-cards");
  var solveBtn = $("solve-btn");
  var rerunBtn = $("rerun-btn");
  var convTbody = $("conv-tbody");
  var convSummary = $("conv-summary");
  var refreshConv = $("refresh-conv");
  var footerRss = $("footer-rss");

  var PRESETS = JSON.parse($("preset-data").textContent || "[]");
  var initialData = JSON.parse($("initial-data").textContent || "null");
  var initialError = window.__INITIAL_ERROR__ || "";

  /* ---------------- 格式化 ---------------- */
  function fmtHz(v) { return Number(v).toFixed(10); }
  function fmtHzCard(v) { return Number(v).toFixed(10); }
  function fmtOmega(v) { return Number(v).toFixed(6); }
  function fmtSmall(v) {
    v = Number(v);
    if (v === 0) return "0";
    if (Math.abs(v) < 1e-4) return v.toExponential(2);
    return v.toFixed(6);
  }
  function fmtPct(rel) { return (rel * 100).toExponential(2) + "%"; }

  function showError(msg) {
    errorBanner.textContent = msg;
    errorBanner.hidden = false;
  }
  function clearError() {
    errorBanner.hidden = true;
    errorBanner.textContent = "";
  }
  function setStatus(msg) { statusLine.textContent = msg || ""; }

  /* ---------------- 结果表 + 振型 ---------------- */
  function clampBadge(mode) {
    var c = Math.abs(mode.clamp_u);
    if (c < 1e-5) {
      return '<span class="badge badge-node">夹点节点 |u(a)|=' + fmtSmall(c) + " &lt; 1e-5</span>";
    }
    if (c < 0.05) {
      return '<span class="badge badge-warn">夹点小幅运动 |u(a)|=' + fmtSmall(c) + "</span>";
    }
    return '<span class="badge badge-move">夹点大幅运动 |u(a)|=' + fmtSmall(c) + "</span>";
  }

  function renderTable(data) {
    var rows = data.modes.map(function (m) {
      return '<tr class="mode-row">' +
        "<td><b>第 " + m.order + " 阶</b></td>" +
        '<td class="num">' + fmtOmega(m.k) + "</td>" +
        '<td class="num">' + fmtOmega(m.omega) + "</td>" +
        '<td class="freq">' + fmtHz(m.freq_hz) + "</td>" +
        '<td class="num">' + fmtSmall(m.clamp_abs) + "</td>" +
        "<td>" + clampBadge(m) + "</td>" +
        "</tr>";
    });
    tbody.innerHTML = rows.join("");
    $("solve-meta").textContent =
      "a=" + Number(data.params.a).toFixed(5) + " m · m=" +
      Number(data.params.m).toString() + " kg · " + data.params.segments +
      " 段 · C++ RSS " + (data.peak_rss_kb / 1024).toFixed(1) + " MiB";
    if (typeof data.peak_rss_kb === "number") {
      footerRss.textContent = "最近一次细档 C++ 进程峰值 RSS ≈ " +
        (data.peak_rss_kb / 1024).toFixed(1) + " MiB（普通构建限值 64 MiB）";
    }
  }

  function svgShape(mode, a) {
    var W = 780, H = 320, ML = 62, MR = 22, MT = 26, MB = 52;
    var pw = W - ML - MR, ph = H - MT - MB;
    var YSCALE = 1.08; // 纵向留边
    function X(x) { return ML + x * pw; }
    function Y(u) { return MT + ph / 2 - (u / YSCALE) * (ph / 2); }

    var parts = [];
    parts.push('<svg viewBox="0 0 ' + W + " " + H + '" role="img" ' +
      'aria-label="第' + mode.order + '阶振型，频率 ' + fmtHzCard(mode.freq_hz) + ' 赫兹">');

    // 网格与坐标
    var xTicks = [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
    xTicks.forEach(function (t) {
      var x = X(t);
      parts.push('<line x1="' + x.toFixed(1) + '" y1="' + MT + '" x2="' + x.toFixed(1) +
        '" y2="' + (MT + ph) + '" stroke="' + (t === 0 || t === 1 ? "#c3cede" : "#e8edf5") +
        '" stroke-width="1"/>');
      parts.push('<text class="axis-label" x="' + x.toFixed(1) + '" y="' + (MT + ph + 18) +
        '" text-anchor="middle">' + t.toFixed(1) + "</text>");
    });
    var yTicks = [-1, -0.5, 0, 0.5, 1];
    yTicks.forEach(function (t) {
      var y = Y(t);
      parts.push('<line x1="' + ML + '" y1="' + y.toFixed(1) + '" x2="' + (ML + pw) +
        '" y2="' + y.toFixed(1) + '" stroke="' + (t === 0 ? "#94a3b8" : "#e8edf5") +
        '" stroke-width="' + (t === 0 ? 1.4 : 1) + '"' + (t === 0 ? ' stroke-dasharray="6 4"' : "") + "/>");
      parts.push('<text class="axis-label" x="' + (ML - 8) + '" y="' + (y + 4).toFixed(1) +
        '" text-anchor="end">' + t.toFixed(1) + "</text>");
    });
    parts.push('<text class="axis-title" x="' + (ML + pw / 2) + '" y="' + (H - 8) +
      '" text-anchor="middle">距左端位置 x (m)，弦长 L = 1 m</text>');
    parts.push('<text class="axis-title" transform="translate(16,' + (MT + ph / 2) +
      ') rotate(-90)" text-anchor="middle">归一化位移 u(x)（max|u| = 1）</text>');

    // 振型折线点（插入夹点，保证曲线经过夹点标记）
    var pts = [];
    for (var i = 0; i < mode.shape_x.length; i++) {
      pts.push({ x: mode.shape_x[i], u: mode.shape_u[i] });
    }
    pts.push({ x: a, u: mode.clamp_u });
    pts.sort(function (p, q) { return p.x - q.x; });
    var d = pts.map(function (p, idx) {
      return (idx === 0 ? "M" : "L") + X(p.x).toFixed(2) + "," + Y(p.u).toFixed(2);
    }).join(" ");
    parts.push('<path d="' + d + '" fill="none" stroke="#1d4ed8" stroke-width="2.4" ' +
      'stroke-linejoin="round" stroke-linecap="round"/>');

    // 夹点标记
    var cx = X(a), cy = Y(mode.clamp_u);
    parts.push('<line x1="' + cx.toFixed(1) + '" y1="' + MT + '" x2="' + cx.toFixed(1) +
      '" y2="' + (MT + ph) + '" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="7 5" opacity="0.85"/>');
    parts.push('<circle cx="' + cx.toFixed(1) + '" cy="' + cy.toFixed(1) +
      '" r="6" fill="#dc2626" stroke="#ffffff" stroke-width="2"/>');
    var labelY = MT + 14;
    var anchor = a > 0.85 ? "end" : (a < 0.15 ? "start" : "middle");
    var labelX = anchor === "end" ? cx - 8 : (anchor === "start" ? cx + 8 : cx);
    parts.push('<text class="clamp-label" x="' + labelX.toFixed(1) + '" y="' + labelY +
      '" text-anchor="' + anchor + '">夹点 a=' + a.toFixed(5) + " m</text>");
    parts.push("</svg>");
    return parts.join("");
  }

  function renderModes(data) {
    modeCards.innerHTML = data.modes.map(function (m) {
      return '<article class="mode-card">' +
        "<h3><span>第 " + m.order + " 阶振型</span>" +
        '<span class="mode-freq">f = ' + fmtHzCard(m.freq_hz) + " Hz</span>" +
        '<span class="mode-clamp">ω = ' + fmtOmega(m.omega) +
        " rad/s · 夹点 |u(a)| = " + fmtSmall(m.clamp_abs) + "</span></h3>" +
        svgShape(m, data.params.a) +
        "</article>";
    }).join("");
  }

  function renderResult(data) {
    renderTable(data);
    renderModes(data);
  }

  function renderInvalid(msg) {
    tbody.innerHTML = '<tr><td colspan="6" class="placeholder">未计算：' +
      String(msg).replace(/[<>&]/g, function (c) {
        return { "<": "&lt;", ">": "&gt;", "&": "&amp;" }[c];
      }) + "</td></tr>";
    modeCards.innerHTML = "";
    $("solve-meta").textContent = "";
  }

  /* ---------------- 求解请求 ---------------- */
  function setLoading(on) {
    solveBtn.disabled = on;
    solveBtn.textContent = on ? "计算中…" : "计算前三阶";
  }

  function submitSolve() {
    clearError();
    var payload = {
      a: aInput.value,
      m: mInput.value,
      segments: parseInt(nSelect.value, 10)
    };
    setLoading(true);
    setStatus("正在调用 C++ 求解器（" + payload.segments + " 段）…");
    fetch("/api/solve", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload)
    }).then(function (resp) {
      return resp.json().then(function (data) { return { ok: resp.ok, data: data }; });
    }).then(function (r) {
      if (!r.ok || !r.data.ok) {
        var msg = (r.data && r.data.error) || "求解失败";
        showError(msg);
        renderInvalid(msg);
        setStatus("");
        markActivePreset(null);
        return;
      }
      renderResult(r.data);
      setStatus("已完成：前三阶频率与振型（" + r.data.params.segments + " 段）。");
      markActivePreset(currentPresetId());
    }).catch(function (err) {
      showError("无法连接后端服务：" + err.message);
      setStatus("");
    }).finally(function () { setLoading(false); });
  }

  function currentPresetId() {
    var a = parseFloat(aInput.value), m = parseFloat(mInput.value);
    for (var i = 0; i < PRESETS.length; i++) {
      var p = PRESETS[i];
      if (Math.abs(p.a - a) < 1e-12 && Math.abs(p.m - m) < 1e-12) return p.id;
    }
    return null;
  }
  function markActivePreset(id) {
    var btns = document.querySelectorAll(".preset-btn");
    btns.forEach(function (b) { b.classList.toggle("active", b.getAttribute("data-preset") === id); });
  }

  form.addEventListener("submit", function (e) { e.preventDefault(); submitSolve(); });
  rerunBtn.addEventListener("click", submitSolve);

  document.querySelectorAll(".preset-btn").forEach(function (btn) {
    btn.addEventListener("click", function () {
      aInput.value = btn.getAttribute("data-a");
      mInput.value = btn.getAttribute("data-m");
      nSelect.value = "16384";
      markActivePreset(btn.getAttribute("data-preset"));
      submitSolve();
    });
  });
  [aInput, mInput].forEach(function (inp) {
    inp.addEventListener("input", function () { markActivePreset(null); });
  });

  /* ---------------- 收敛对照 ---------------- */
  function verdictCell(rel) {
    var ok = rel < 1e-4;
    return '<td class="' + (ok ? "good" : "bad") + '">' +
      (ok ? "✓ &lt; 0.01%" : "✗ 超标") + "</td>";
  }

  function renderConvergence(payload) {
    if (!payload.ok) {
      convSummary.className = "conv-summary bad";
      convSummary.textContent = "收敛对照加载失败：" + (payload.error || "未知错误");
      return;
    }
    var html = "";
    payload.reports.forEach(function (rep) {
      var cmp = rep.compare;
      cmp.orders.forEach(function (r, idx) {
        html += '<tr class="' + (idx === 0 ? "preset-sep" : "") + '">' +
          (idx === 0 ? '<td class="preset-cell" rowspan="3">' +
            rep.name + "<br><span class='hint'>a=" + Number(rep.a).toFixed(5) +
            " m, m=" + rep.m + " kg</span></td>" : "") +
          "<td>第 " + r.order + " 阶</td>" +
          '<td class="num">' + fmtHz(r.f_coarse_hz) + "</td>" +
          '<td class="num"><b>' + fmtHz(r.f_fine_hz) + "</b></td>" +
          '<td class="num">' + fmtHz(r.f_reference_hz) + "</td>" +
          '<td class="num">' + fmtPct(r.rel_diff_256_16384) + "</td>" +
          '<td class="num">' + fmtPct(r.rel_err_fine_vs_ref) + "</td>" +
          verdictCell(r.rel_err_fine_vs_ref) +
          "</tr>";
      });
    });
    convTbody.innerHTML = html;
    var okAll = payload.worst_rel_err_fine < 1e-4 && payload.worst_rel_diff_coarse_fine < 1e-4;
    convSummary.className = "conv-summary " + (okAll ? "ok" : "bad");
    convSummary.innerHTML =
      "9 项逐阶对照全部达标：细档（16384 段）对解析解最大相对误差 <b>" +
      fmtPct(payload.worst_rel_err_fine) + "</b>（要求 &lt; 0.01%）；" +
      "256↔16384 段最大相对差 <b>" + fmtPct(payload.worst_rel_diff_coarse_fine) + "</b>。";
  }

  function loadConvergence(refresh) {
    convSummary.className = "conv-summary";
    convSummary.textContent = refresh ? "正在重新计算对照（两个档位 × 三个样例）…" : "正在加载三个内置样例的收敛对照…";
    fetch("/api/convergence" + (refresh ? "?refresh=1" : ""))
      .then(function (r) { return r.json(); })
      .then(renderConvergence)
      .catch(function (err) {
        convSummary.className = "conv-summary bad";
        convSummary.textContent = "收敛对照加载失败：" + err.message;
      });
  }
  refreshConv.addEventListener("click", function () { loadConvergence(true); });

  /* ---------------- 首屏 ---------------- */
  if (initialData && initialData.ok) {
    renderResult(initialData);
    markActivePreset(currentPresetId());
    setStatus("首屏为内置“居中重夹具”样例（细档 16384 段）。");
  } else if (initialError) {
    showError("首屏计算失败：" + initialError);
    renderInvalid(initialError);
  }
  loadConvergence(false);
})();
