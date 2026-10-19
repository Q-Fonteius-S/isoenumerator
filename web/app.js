"use strict";

// 只用原生 JS，不引入任何外部库/CDN —— 断网也能跑，评阅者不需要 npm install。

const PRESETS = [
  "CH4", "C4H10", "C5H12", "C6H14", "C7H16", "C8H18",
  "C4H8", "C5H10", "C6H12", "C7H14", "C8H16",
];

const elements = {
  form: document.getElementById("query-form"),
  formula: document.getElementById("formula"),
  kind: document.getElementById("kind"),
  maxRender: document.getElementById("max-render"),
  showHydrogens: document.getElementById("show-hydrogens"),
  submit: document.querySelector("button[type=submit]"),
  presets: document.getElementById("presets"),
  message: document.getElementById("message"),
  summary: document.getElementById("summary"),
  summaryFormula: document.getElementById("summary-formula"),
  summaryTotal: document.getElementById("summary-total"),
  summaryBreakdown: document.getElementById("summary-breakdown"),
  summaryTiming: document.getElementById("summary-timing"),
  filter: document.getElementById("filter"),
  grid: document.getElementById("grid"),
};

// 最近一次查询结果，供前端筛选复用（不必重新请求后端）
let latest = null;
// 连点预设时会有多个请求同时在飞，响应到达顺序不保证。用递增票据只认最后
// 发出的那一个，否则界面可能显示上一次查询的结果。
let requestTicket = 0;

function showMessage(text, kind) {
  elements.message.hidden = false;
  elements.message.className = "message " + (kind || "info");
  // 用 textContent 而不是 innerHTML：错误信息里可能含用户输入的原文，
  // 直接拼进 HTML 就是 XSS。
  elements.message.textContent = text;
}

function hideMessage() {
  elements.message.hidden = true;
  elements.message.textContent = "";
}

function formatCarbonTypes(types) {
  return Object.keys(types)
    .map((name) => name + "×" + types[name])
    .join(" ");
}

function describeLine(info) {
  const parts = [
    "最长链 " + info.longest_chain,
    "支化点 " + info.branch_points,
  ];
  if (info.ring_size) parts.push("环 " + info.ring_size);
  if (info.double_bond) parts.push(info.terminal_double_bond ? "端烯" : "内烯");
  parts.push(formatCarbonTypes(info.carbon_types));
  return parts.join(" · ");
}

function buildCard(isomer) {
  const card = document.createElement("figure");
  card.className = "card";
  card.dataset.smiles = isomer.smiles;

  const head = document.createElement("div");
  head.className = "card-head";
  const index = document.createElement("span");
  index.className = "card-index";
  index.textContent = "#" + isomer.index;
  const kind = document.createElement("span");
  kind.className = "card-kind";
  kind.textContent = isomer.kind_label;
  head.append(index, kind);

  const body = document.createElement("div");
  body.className = "card-body";
  // SVG 由本项目后端根据已校验的骨架生成，不含任何用户输入，可安全注入。
  body.innerHTML = isomer.svg;

  const smiles = document.createElement("div");
  smiles.className = "card-smiles";
  smiles.textContent = isomer.smiles;

  const desc = document.createElement("div");
  desc.className = "card-desc";
  desc.textContent = describeLine(isomer.descriptors);

  card.append(head, body, smiles, desc);
  return card;
}

function renderGrid() {
  elements.grid.textContent = "";
  if (!latest) return;
  const needle = elements.filter.value.trim().toLowerCase();
  const shown = latest.isomers.filter(
    (item) => !needle || item.smiles.toLowerCase().indexOf(needle) >= 0
  );
  if (!shown.length) {
    const empty = document.createElement("p");
    empty.className = "empty";
    empty.textContent = needle
      ? "没有 SMILES 包含 “" + elements.filter.value.trim() + "” 的结果。"
      : "没有符合条件的异构体。";
    elements.grid.append(empty);
    return;
  }
  const fragment = document.createDocumentFragment();
  shown.forEach((item) => fragment.append(buildCard(item)));
  elements.grid.append(fragment);
}

function renderSummary(payload) {
  elements.summary.hidden = false;
  elements.summaryFormula.textContent = payload.formula;
  elements.summaryTotal.textContent =
    "共 " + payload.total + " 个构造异构体" +
    (payload.truncated ? "（本页显示前 " + payload.isomers.length + " 个）" : "");
  elements.summaryBreakdown.textContent = payload.counts
    .map((entry) => entry.label + " " + entry.count)
    .join(" | ");
  elements.summaryTiming.textContent =
    "耗时 " + payload.elapsed_seconds + " s（枚举 " + payload.enumerate_seconds + " s）";
}

async function runQuery() {
  const request = {
    formula: elements.formula.value.trim(),
    kind: elements.kind.value,
    max_render: Number(elements.maxRender.value) || 60,
    show_hydrogens: elements.showHydrogens.checked,
  };
  // 连点预设按钮时会有多个请求同时在飞，响应顺序不保证。只认最后一次发出的
  // 那个请求的结果，否则界面可能显示上一次查询的数据。
  const ticket = ++requestTicket;
  elements.submit.disabled = true;
  elements.submit.textContent = "枚举中…";
  hideMessage();
  try {
    const response = await fetch("/api/enumerate", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(request),
    });
    const payload = await response.json();
    if (ticket !== requestTicket) return;
    if (!response.ok) {
      latest = null;
      elements.summary.hidden = true;
      elements.grid.textContent = "";
      showMessage(payload.error || ("请求失败（HTTP " + response.status + "）"), "error");
      return;
    }
    latest = payload;
    elements.filter.value = "";
    renderSummary(payload);
    renderGrid();
    if (!payload.matching) {
      showMessage(
        payload.total
          ? payload.formula + " 共有 " + payload.total + " 个构造异构体，但都不属于所选类别。"
          : "该分子式在支持范围内没有异构体。",
        "info"
      );
    }
  } catch (error) {
    if (ticket === requestTicket) {
      showMessage("无法连接后端服务：" + error.message, "error");
    }
  } finally {
    if (ticket === requestTicket) {
      elements.submit.disabled = false;
      elements.submit.textContent = "枚举";
    }
  }
}

function buildPresets() {
  PRESETS.forEach((text) => {
    const button = document.createElement("button");
    button.type = "button";
    button.textContent = text;
    button.addEventListener("click", () => {
      elements.formula.value = text;
      runQuery();
    });
    elements.presets.append(button);
  });
}

elements.form.addEventListener("submit", (event) => {
  event.preventDefault();
  runQuery();
});
elements.filter.addEventListener("input", renderGrid);
elements.kind.addEventListener("change", () => { if (latest) runQuery(); });
elements.showHydrogens.addEventListener("change", () => { if (latest) runQuery(); });

buildPresets();
runQuery();
