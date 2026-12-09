/* 前端渲染冒烟测试（Node 22，无第三方依赖、无浏览器）：
 * 用最小 DOM 桩加载 static/app.js，喂入真实 C++ solve/convergence JSON，
 * 断言三张 SVG 振型卡、频率表行、收敛表行与关键频率均被渲染。
 * 运行： node tests/js_smoke.js
 */
"use strict";
const fs = require("fs");
const path = require("path");

const root = path.join(__dirname, "..");
const solve = JSON.parse(
  fs.readFileSync(path.join(root, "tests/evidence/asan-solve-center.json"), "utf8")
);
const conv = JSON.parse(
  fs.readFileSync(path.join(root, "tests/evidence/convergence.json"), "utf8")
);

function makeEl(id) {
  const values = { "a-input": "0.5", "m-input": "100", "n-select": "16384" };
  return {
    id,
    innerHTML: "",
    textContent: "",
    hidden: false,
    value: Object.prototype.hasOwnProperty.call(values, id) ? values[id] : "",
    disabled: false,
    classList: { toggle() {}, add() {}, remove() {} },
    addEventListener() {},
    setAttribute() {},
    getAttribute() { return null; },
    style: {},
  };
}

const els = {};
global.document = {
  getElementById(id) {
    if (!els[id]) els[id] = makeEl(id);
    return els[id];
  },
  querySelectorAll() { return []; },
  createElement() { return makeEl("created"); },
};
global.window = { __INITIAL_ERROR__: "" };
global.fetch = (url) =>
  Promise.resolve({
    json: () => Promise.resolve(String(url).includes("convergence") ? conv : { ok: true }),
  });

// 预置 <script type="application/json"> 的数据节点
els["preset-data"] = {
  textContent: JSON.stringify([
    { id: "empty", a: 0.5, m: 0 },
    { id: "center-heavy", a: 0.5, m: 100 },
    { id: "eccentric", a: 0.05002, m: 100 },
  ]),
};
els["initial-data"] = { textContent: JSON.stringify(solve) };

const code = fs.readFileSync(path.join(root, "static/app.js"), "utf8");
// eslint-disable-next-line no-eval
eval(code);

setTimeout(() => {
  const cards = els["mode-cards"].innerHTML;
  const table = els["freq-tbody"].innerHTML;
  const convRows = els["conv-tbody"].innerHTML;
  const summary = els["conv-summary"].innerHTML || els["conv-summary"].textContent;

  const svgCount = (cards.match(/<svg/g) || []).length;
  const pathCount = (cards.match(/<path d=/g) || []).length;
  const clampLabels = (cards.match(/夹点 a=0\.50000 m/g) || []).length;
  const tableRows = (table.match(/mode-row/g) || []).length;
  const convTrs = (convRows.match(/<tr/g) || []).length;

  console.log("svg cards:", svgCount, "| shape paths:", pathCount,
    "| clamp labels:", clampLabels, "| table rows:", tableRows,
    "| convergence rows:", convTrs);
  console.log("conv summary:", summary.slice(0, 160));

  let bad = 0;
  function assert(cond, msg) {
    if (cond) console.log("  [PASS]", msg);
    else { console.error("  [FAIL]", msg); bad++; }
  }
  assert(svgCount === 3, "渲染 3 张 SVG 振型卡");
  assert(pathCount === 3, "每张卡一条振型折线");
  assert(clampLabels === 3, "每张图标出夹点 a=0.50000 m");
  assert(tableRows === 3, "频率表 3 行");
  assert(cards.includes("0.0317780341"), "第 1 阶低频 0.0317780341 Hz 显示");
  assert(cards.includes("0.9999999939"), "第 2 阶 0.9999999939 Hz（≈1.000000）显示");
  assert(cards.includes("1.0010121777"), "第 3 阶 1.0010121777 Hz 分别显示");
  assert(cards.includes("8.63e-10"), "第二阶夹点节点位移 8.63e-10 显示");
  assert(convTrs === 9, "收敛表 9 行（3 样品 × 3 阶）");
  assert(summary.includes("全部达标"), "收敛摘要判定全部达标");

  if (bad > 0) { console.error(`JS_SMOKE_FAILED (${bad})`); process.exit(1); }
  console.log("JS_SMOKE_OK");
}, 300);
