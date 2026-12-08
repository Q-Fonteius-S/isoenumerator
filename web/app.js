"use strict";

// 只用原生 JS，不引入任何外部库/CDN —— 断网也能跑，评阅者不需要 npm install。

const PRESETS = [
  "CH4", "C4H10", "C5H12", "C6H14", "C7H16", "C8H18",
  "C4H8", "C5H10", "C6H12", "C7H14", "C8H16",
];

// 配合物预设：前几个精确命中 Landolt-Börnstein 数据卡片，后几个是
// 教学常用的抽象配体排布（A/B/C 代表不同单齿配体）。
const COMPLEX_PRESETS = [
  { label: "NH3:6", geometry: "octahedral", ligands: "NH3:6", bidentate: "" },
  { label: "Cl:2,NH3:4", geometry: "octahedral", ligands: "Cl:2,NH3:4", bidentate: "" },
  { label: "Cl:1,NH3:5", geometry: "octahedral", ligands: "Cl:1,NH3:5", bidentate: "" },
  { label: "CN:6", geometry: "octahedral", ligands: "CN:6", bidentate: "" },
  { label: "en:3（双齿）", geometry: "octahedral", ligands: "", bidentate: "en:3" },
  { label: "A:2,B:2,C:2", geometry: "octahedral", ligands: "A:2,B:2,C:2", bidentate: "" },
  { label: "Cl:2,NH3:2", geometry: "square_planar", ligands: "Cl:2,NH3:2", bidentate: "" },
  { label: "I:4", geometry: "tetrahedral", ligands: "I:4", bidentate: "" },
  { label: "CO:5", geometry: "trigonal_bipyramidal", ligands: "CO:5", bidentate: "" },
  { label: "A:4", geometry: "tetrahedral", ligands: "A:4", bidentate: "" },
];

const elements = {
  form: document.querySelector("#query-form"),
  formula: document.getElementById("formula"),
  kind: document.getElementById("kind"),
  maxRender: document.getElementById("max-render"),
  showHydrogens: document.getElementById("show-hydrogens"),
  showRs: document.getElementById("show-rs"),
  showZe: document.getElementById("show-ze"),
  expandStereo: document.getElementById("expand-stereo"),
  submit: document.querySelector("#query-form button[type=submit]"),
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

const complex = {
  form: document.getElementById("complex-form"),
  geometry: document.getElementById("complex-geometry"),
  ligands: document.getElementById("complex-ligands"),
  bidentate: document.getElementById("complex-bidentate"),
  submit: document.querySelector("#complex-form button[type=submit]"),
  presets: document.getElementById("complex-presets"),
  rotateControl: document.getElementById("rotate-control"),
  rotateSlider: document.getElementById("rotate-slider"),
  rotateLabel: document.getElementById("rotate-label"),
  rotateAuto: document.getElementById("rotate-auto"),
  dataCards: document.getElementById("data-cards"),
};

// 最近一次查询结果，供前端筛选/切页复用（不必重新请求后端）
let organicLatest = null;
let complexLatest = null;
let activePanel = "panel-organic";
let complexFrame = 0;
let autoTimer = null;
// 连点预设时会有多个请求同时在飞，响应到达顺序不保证。用递增票据只认最后
// 发出的那一个，否则界面可能显示上一次查询的结果。
let organicTicket = 0;
let complexTicket = 0;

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

/* ================= 有机面板 ================= */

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

function buildCompoundData(record) {
  const details = document.createElement("details");
  details.className = "card-data";
  const summary = document.createElement("summary");
  summary.textContent = "物性与谱图 · " + record.name_zh +
    (record.name_en ? "（" + record.name_en + "）" : "");
  details.append(summary);
  const props = document.createElement("p");
  props.className = "card-properties";
  props.textContent = record.properties;
  details.append(props);
  const spectra = document.createElement("div");
  spectra.className = "card-spectra";
  ["ms", "ir"].forEach((key) => {
    if (record.spectra && record.spectra[key]) {
      const holder = document.createElement("div");
      // 谱图 SVG 由后端数据模块生成，不含任何用户输入，可安全注入。
      holder.innerHTML = record.spectra[key];
      spectra.append(holder);
    }
  });
  details.append(spectra);
  return details;
}

function buildCard(isomer) {
  const card = document.createElement("figure");
  card.className = "card";
  card.dataset.smiles = isomer.smiles;

  const head = document.createElement("div");
  head.className = "card-head";
  const index = document.createElement("span");
  index.className = "card-index";
  index.textContent = "#" + isomer.index +
    (isomer.stereo_index ? "-" + isomer.stereo_index : "");
  const kind = document.createElement("span");
  kind.className = "card-kind";
  kind.textContent = isomer.kind_label;
  head.append(index, kind);
  if (isomer.stereo_label) {
    const stereo = document.createElement("span");
    stereo.className = isomer.meso ? "achiral-badge" : "chiral-badge";
    stereo.textContent = isomer.stereo_label +
      (isomer.meso ? "（meso，与镜像相同）" : "") +
      " · 共 " + isomer.stereoisomers + " 个立体异构体";
    head.append(stereo);
  } else if (isomer.stereoisomers > 1) {
    const stereo = document.createElement("span");
    stereo.className = "achiral-badge";
    stereo.textContent = "立体异构体 " + isomer.stereoisomers + " 个";
    head.append(stereo);
  }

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

  if (isomer.notes && isomer.notes.length) {
    const note = document.createElement("p");
    note.className = "card-note";
    note.textContent = isomer.notes.join("；");
    card.append(note);
  }
  if (isomer.compound_data) {
    card.append(buildCompoundData(isomer.compound_data));
  }
  return card;
}

function renderGrid() {
  elements.grid.textContent = "";
  if (!organicLatest) return;
  const needle = elements.filter.value.trim().toLowerCase();
  const shown = organicLatest.isomers.filter(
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
    (payload.truncated ? "（仅按类别比例显示部分结构）" : "");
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
    show_rs: elements.showRs.checked,
    show_ze: elements.showZe.checked,
    expand_stereo: elements.expandStereo.checked,
  };
  const ticket = ++organicTicket;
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
    if (ticket !== organicTicket) return;
    if (!response.ok) {
      organicLatest = null;
      if (activePanel === "panel-organic") renderOrganicView();
      showMessage(payload.error || ("请求失败（HTTP " + response.status + "）"), "error");
      return;
    }
    organicLatest = payload;
    elements.filter.value = "";
    if (activePanel === "panel-organic") renderOrganicView();
    if (!payload.matching) {
      showMessage(
        payload.total
          ? payload.formula + " 共有 " + payload.total + " 个构造异构体，但都不属于所选类别。"
          : "该分子式在支持范围内没有异构体。",
        "info"
      );
    }
  } catch (error) {
    if (ticket === organicTicket) {
      showMessage("无法连接后端服务：" + error.message, "error");
    }
  } finally {
    if (ticket === organicTicket) {
      elements.submit.disabled = false;
      elements.submit.textContent = "枚举";
    }
  }
}

function renderOrganicView() {
  elements.filter.closest(".filter").hidden = false;
  complex.rotateControl.hidden = true;
  complex.dataCards.hidden = true;
  if (!organicLatest) {
    elements.summary.hidden = true;
    elements.grid.textContent = "";
    return;
  }
  renderSummary(organicLatest);
  renderGrid();
}

/* ================= 配合物面板 ================= */

function describeLigands(ligands, bidentate) {
  const parts = [];
  Object.keys(ligands || {}).sort().forEach((name) => {
    parts.push(name + "×" + ligands[name]);
  });
  Object.keys(bidentate || {}).sort().forEach((name) => {
    parts.push(name + "×" + bidentate[name] + "（双齿）");
  });
  return parts.join("、");
}

function setComplexFrame(frame) {
  if (!complexLatest) return;
  const total = complexLatest.frame_count;
  complexFrame = ((frame % total) + total) % total;
  complex.rotateSlider.value = complexFrame;
  complex.rotateLabel.textContent =
    "旋转 " + Math.round((complexFrame * 360) / total) + "°";
  const bodies = elements.grid.querySelectorAll(".complex-card .card-body");
  const isomers = complexLatest.isomers;
  bodies.forEach((body, index) => {
    if (index < isomers.length) {
      // replaceChildren 只换子节点，body 本身不动——拖动时指针捕获
      // 挂在 body 上，换帧不会打断拖动。
      body.replaceChildren(isomers[index].frameNodes[complexFrame]);
    }
  });
}

function bindComplexDrag(body) {
  // 在卡片图上按住左右拖动旋转；指针捕获挂在 body（换帧只换它的
  // 子节点，body 元素始终存在）。
  body.addEventListener("pointerdown", (event) => {
    if (!complexLatest || event.button !== 0) return;
    event.preventDefault();
    const startX = event.clientX;
    const startFrame = complexFrame;
    body.setPointerCapture(event.pointerId);
    const move = (ev) => {
      const delta = Math.round((ev.clientX - startX) / 60);
      setComplexFrame(startFrame + delta);
    };
    const up = () => {
      body.removeEventListener("pointermove", move);
      body.removeEventListener("pointerup", up);
      body.removeEventListener("pointercancel", up);
    };
    body.addEventListener("pointermove", move);
    body.addEventListener("pointerup", up);
    body.addEventListener("pointercancel", up);
  });
}

function buildComplexCard(item) {
  const card = document.createElement("figure");
  card.className = "card complex-card";

  const head = document.createElement("div");
  head.className = "card-head";
  const index = document.createElement("span");
  index.className = "card-index";
  index.textContent = "#" + item.index;
  const badge = document.createElement("span");
  badge.className = item.chiral ? "chiral-badge" : "achiral-badge";
  badge.textContent = item.chiral ? "手性（对映体对）" : "非手性";
  head.append(index, badge);

  const body = document.createElement("div");
  body.className = "card-body";
  // 16 帧预渲染图（第 0 帧与主图相同），全部解析成 DOM 节点缓存起来，
  // 旋转时只做子节点替换，不重解析字符串。
  item.frameNodes = item.frames.map((html) => {
    const template = document.createElement("template");
    template.innerHTML = html;
    return template.content.firstChild;
  });
  body.append(item.frameNodes[0]);
  bindComplexDrag(body);

  const desc = document.createElement("div");
  desc.className = "card-desc";
  desc.textContent = item.description;

  card.append(head, body, desc);
  return card;
}

function buildDataCard(card, meta) {
  const root = document.createElement("div");
  root.className = "data-card";

  const head = document.createElement("div");
  head.className = "data-card-head";
  const formula = document.createElement("strong");
  formula.textContent = card.formula;
  const name = document.createElement("span");
  name.textContent = card.name_zh +
    (card.isomer_note ? "（" + card.isomer_note + "）" : "");
  const chapter = document.createElement("span");
  chapter.textContent = "章节 " + card.chapter;
  const doi = document.createElement("a");
  doi.className = "data-card-doi";
  doi.href = "https://doi.org/" + card.doi;
  doi.target = "_blank";
  doi.rel = "noopener";
  doi.textContent = "DOI " + card.doi;
  head.append(formula, name, chapter, doi);

  const values = document.createElement("div");
  values.className = "data-card-values";
  (card.values || []).forEach((value) => {
    const line = document.createElement("div");
    let text = "实测 χm = " + value.cgs + "（cgs, " + meta.unit_cgs + "）/ " +
      value.si + "（SI, " + meta.unit_si + "）";
    if (value.condition) text += "；" + value.condition;
    const refs = value.refs || [];
    if (refs.length) text += "；文献 " + refs.join("、");
    line.textContent = text;
    values.append(line);
  });

  root.append(head, values);
  if (card.remark) {
    const remark = document.createElement("p");
    remark.className = "data-card-remark";
    remark.textContent = card.remark;
    root.append(remark);
  }
  return root;
}

function renderDataCards(payload) {
  complex.dataCards.textContent = "";
  const cards = payload.data_cards || [];
  if (!cards.length) {
    complex.dataCards.hidden = true;
    return;
  }
  complex.dataCards.hidden = false;
  const meta = payload.data_meta || {};
  const note = document.createElement("p");
  note.className = "data-cards-note";
  note.textContent = "数据卡片摘自 " + meta.source_title + "（" + meta.publisher +
    "，" + meta.year + "；materials.springer.com，访问于 " + meta.accessed +
    "）。数值照抄原表：原表以正值打印 |χm|，SI 列 = 4π × cgs 列；" +
    "仅用于本课程作业的非商业教学演示。";
  complex.dataCards.append(note);
  cards.forEach((card) => complex.dataCards.append(buildDataCard(card, meta)));
}

function renderComplexView() {
  const payload = complexLatest;
  if (!payload) {
    elements.summary.hidden = true;
    elements.grid.textContent = "";
    complex.rotateControl.hidden = true;
    complex.dataCards.hidden = true;
    return;
  }
  elements.summary.hidden = false;
  elements.summaryFormula.textContent = payload.geometry_zh;
  elements.summaryTotal.textContent =
    "共 " + payload.geometric_isomers + " 个几何异构体；对映体 " +
    payload.chiral_pairs + " 对（按教材口径计化学异构体 " +
    payload.chemical_isomers + " 个）";
  const ligandText = describeLigands(payload.ligands, payload.bidentate);
  elements.summaryBreakdown.textContent =
    "配位数 " + payload.coordination + (ligandText ? "；" + ligandText : "");
  elements.summaryTiming.textContent = "";
  elements.filter.closest(".filter").hidden = true;

  elements.grid.textContent = "";
  const fragment = document.createDocumentFragment();
  payload.isomers.forEach((item) => fragment.append(buildComplexCard(item)));
  elements.grid.append(fragment);

  complex.rotateControl.hidden = payload.frame_count <= 1;
  renderDataCards(payload);
  setComplexFrame(complexFrame);
}

async function runComplexQuery() {
  const request = {
    geometry: complex.geometry.value,
    ligands: complex.ligands.value.trim(),
    bidentate: complex.bidentate.value.trim(),
  };
  const ticket = ++complexTicket;
  complex.submit.disabled = true;
  complex.submit.textContent = "枚举中…";
  hideMessage();
  try {
    const response = await fetch("/api/complex", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(request),
    });
    const payload = await response.json();
    if (ticket !== complexTicket) return;
    if (!response.ok) {
      complexLatest = null;
      if (activePanel === "panel-complex") renderComplexView();
      showMessage(payload.error || ("请求失败（HTTP " + response.status + "）"), "error");
      return;
    }
    complexLatest = payload;
    complexFrame = 0;
    complex.rotateSlider.max = payload.frame_count - 1;
    complex.rotateSlider.value = 0;
    complex.rotateLabel.textContent = "旋转 0°";
    if (autoTimer) {
      clearInterval(autoTimer);
      autoTimer = null;
    }
    complex.rotateAuto.checked = false;
    if (activePanel === "panel-complex") renderComplexView();
  } catch (error) {
    if (ticket === complexTicket) {
      showMessage("无法连接后端服务：" + error.message, "error");
    }
  } finally {
    if (ticket === complexTicket) {
      complex.submit.disabled = false;
      complex.submit.textContent = "枚举";
    }
  }
}

/* ================= 标签页切换 ================= */

function switchPanel(name) {
  activePanel = name;
  document.querySelectorAll("#tabs .tab").forEach((tab) => {
    tab.classList.toggle("active", tab.dataset.panel === name);
  });
  document.getElementById("panel-organic").hidden = name !== "panel-organic";
  document.getElementById("panel-complex").hidden = name !== "panel-complex";
  hideMessage();
  if (autoTimer) {
    clearInterval(autoTimer);
    autoTimer = null;
  }
  complex.rotateAuto.checked = false;
  if (name === "panel-organic") {
    renderOrganicView();
  } else if (complexLatest) {
    renderComplexView();
  } else {
    // 第一次打开配合物面板时还没有任何结果，直接跑一次默认查询
    runComplexQuery();
  }
}

document.querySelectorAll("#tabs .tab").forEach((tab) => {
  tab.addEventListener("click", () => switchPanel(tab.dataset.panel));
});

/* ================= 事件绑定 ================= */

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

function buildComplexPresets() {
  COMPLEX_PRESETS.forEach((preset) => {
    const button = document.createElement("button");
    button.type = "button";
    button.textContent = preset.label;
    button.addEventListener("click", () => {
      complex.geometry.value = preset.geometry;
      complex.ligands.value = preset.ligands;
      complex.bidentate.value = preset.bidentate;
      runComplexQuery();
    });
    complex.presets.append(button);
  });
}

elements.form.addEventListener("submit", (event) => {
  event.preventDefault();
  runQuery();
});
elements.filter.addEventListener("input", renderGrid);
elements.kind.addEventListener("change", () => { if (organicLatest) runQuery(); });
elements.showHydrogens.addEventListener("change", () => { if (organicLatest) runQuery(); });
elements.showRs.addEventListener("change", () => { if (organicLatest) runQuery(); });
elements.showZe.addEventListener("change", () => { if (organicLatest) runQuery(); });
elements.expandStereo.addEventListener("change", () => { if (organicLatest) runQuery(); });

complex.form.addEventListener("submit", (event) => {
  event.preventDefault();
  runComplexQuery();
});
complex.rotateSlider.addEventListener("input", () => {
  setComplexFrame(Number(complex.rotateSlider.value));
});
complex.rotateAuto.addEventListener("change", () => {
  if (autoTimer) {
    clearInterval(autoTimer);
    autoTimer = null;
  }
  if (complex.rotateAuto.checked && complexLatest) {
    autoTimer = setInterval(() => setComplexFrame(complexFrame + 1), 120);
  }
});

buildPresets();
buildComplexPresets();
runQuery();
