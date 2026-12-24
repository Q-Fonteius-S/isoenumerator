"""本地网页服务：只用标准库 ``http.server``，不引入 Flask/Django。

选标准库的理由：评阅者克隆仓库后 ``py run.py serve`` 就能用，不需要
``pip install`` 任何东西，也不需要联网拉前端库。代价是要自己写路由，
但本项目只有 1 个 POST 接口和 3 个静态文件，成本很低。

安全考虑：

* 静态文件走**白名单**，不做路径拼接，从根上排除目录穿越；
* 请求体有大小上限，JSON 解析失败返回 400 而不是让线程崩掉；
* 默认只监听 ``127.0.0.1``，不对外暴露。
"""

from __future__ import annotations

import json
import os
import sys
import threading
import time
from html import escape
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from . import complex_data
from . import data as data_module
from . import svg as svg_module
from .complex_svg import (
    FRAME_COUNT as COMPLEX_FRAME_COUNT,
    render_isomer_frames_all as render_complex_frames,
    render_isomers as render_complex_isomers,
)
from .complexes import (
    GEOMETRIES,
    GEOMETRY_ORDER,
    ComplexError,
    enumerate_complexes,
    parse_ligand_counts,
)
from .descriptors import describe
from .enumerate import (
    ALKANE,
    ALKENE,
    ALKYNE,
    BICYCLIC,
    CYCLOALKANE,
    CYCLOALKENE,
    DIENE,
    KIND_LABEL,
    enumerate_isomers,
)
from .formula import FormulaError
from .graph import GraphError
from .smiles import to_smiles
from .stereo import stereoisomer_count, stereoisomer_draws

WEB_ROOT = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "web"
)

#: 静态文件白名单：URL → (文件名, Content-Type)。不做任何路径拼接。
STATIC_FILES = {
    "/": ("index.html", "text/html; charset=utf-8"),
    "/index.html": ("index.html", "text/html; charset=utf-8"),
    "/style.css": ("style.css", "text/css; charset=utf-8"),
    "/app.js": ("app.js", "application/javascript; charset=utf-8"),
}

MAX_REQUEST_BYTES = 8192
DEFAULT_MAX_RENDER = 60
HARD_MAX_RENDER = 400
VALID_KINDS = (
    "all", ALKANE, ALKENE, ALKYNE, DIENE,
    CYCLOALKANE, CYCLOALKENE, BICYCLIC,
)

#: 网页端的碳数上限。比 CLI 的 14 更低：C12H24 已有 5513 个异构体、
#: 约 3.5 秒，再大浏览器渲染卡片也会卡，交互式界面没必要硬扛。
WEB_MAX_CARBONS = 12


class _Cache(object):
    """按 (分子式, 上限) 缓存枚举结果。

    枚举是纯函数且开销不小（C12 要几秒），加锁的字典缓存能让反复切换
    "类别 / 渲染数量"时不必重算。只缓存骨架，SVG 仍按需渲染。
    """

    def __init__(self):
        self._lock = threading.Lock()
        self._store = {}

    def get(self, formula, limit):
        key = (str(formula), limit)
        with self._lock:
            cached = self._store.get(key)
        if cached is None:
            cached = enumerate_isomers(formula, limit=limit)
            with self._lock:
                self._store[key] = cached
        return cached


_CACHE = _Cache()


def build_payload(formula, kind="all", max_render=DEFAULT_MAX_RENDER,
                  show_hydrogens=False, show_rs=False, show_ze=False, limit=None,
                  expand_stereo=False):
    """枚举并组装成前端要的 JSON 结构（可直接 :func:`json.dumps`）。

    ``expand_stereo=True`` 时每个立体异构体单独成条：各自带
    ``stereo_index``/``stereo_label``（如 ``(R,S)``、``(Z)``）、
    ``meso`` 标记，SVG 用 :func:`isomer.stereo.stereo_draw` 的实现
    （Z/E 靠反射一侧取代基、R/S 靠楔形/散列键）。
    """
    if limit is None:
        limit = WEB_MAX_CARBONS
    if kind not in VALID_KINDS:
        raise FormulaError("类别必须是 {} 之一，收到 {!r}".format("/".join(VALID_KINDS), kind))
    try:
        max_render = max(1, min(int(max_render), HARD_MAX_RENDER))
    except (TypeError, ValueError, OverflowError):
        raise FormulaError("max_render 必须是整数，收到 {!r}".format(max_render))

    started = time.time()
    isomer_set = _CACHE.get(formula, limit)
    elapsed_enumerate = time.time() - started

    chosen = isomer_set.all() if kind == "all" else isomer_set.by_kind(kind)
    if kind == "all":
        # 按各类别数量比例分配渲染预算，保证每类都有代表：
        # 否则总数超过 max_render 时排在最末的双环烷烃整类不可见。
        groups = [(k, isomers) for k, isomers in isomer_set.groups if isomers]
        total = sum(len(isomers) for _, isomers in groups)
        takes = [min(len(isomers), max(1, max_render * len(isomers) // total))
                 for _, isomers in groups]
        while sum(takes) > max_render:
            takes[max(range(len(groups)), key=lambda j: takes[j])] -= 1
        rendered = []
        for (_, isomers), take in zip(groups, takes):
            rendered.extend(isomers[:take])
    else:
        rendered = chosen[:max_render]

    started = time.time()
    items = []

    def compound_data_for(smiles):
        record = data_module.lookup(smiles)
        if not record:
            return None
        return {
            "name_zh": record.get("name_zh"),
            "name_en": record.get("name_en"),
            "properties": data_module.property_text(record),
            "spectra": data_module.spectra_svg(record),
        }

    def fallback_svg(smiles):
        """布局失败时的占位图：标出 SMILES 与失败原因，保持响应契约。"""
        return (
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 240 64" '
            'width="240" height="64" role="img">'
            '<text x="120" y="26" text-anchor="middle" font-family='
            '"-apple-system,Segoe UI,Helvetica,Arial,sans-serif" '
            'font-size="11" fill="#64748b">骨架布局失败</text>'
            '<text x="120" y="48" text-anchor="middle" font-family="monospace" '
            'font-size="13" fill="#0f172a">{}</text></svg>'
        ).format(escape(smiles))

    for index, isomer in enumerate(rendered, 1):
        info = describe(isomer.skeleton)
        info.pop("longest_chain_vertices", None)
        smiles = to_smiles(isomer.skeleton)
        compound_data = compound_data_for(smiles)
        base = {
            "index": index,
            "kind": isomer.kind,
            "kind_label": KIND_LABEL[isomer.kind],
            "smiles": smiles,
            "descriptors": info,
            "stereoisomers": stereoisomer_count(isomer.skeleton),
        }
        draws = []
        if expand_stereo and base["stereoisomers"] > 1:
            try:
                draws = stereoisomer_draws(isomer.skeleton)
            except GraphError:
                draws = []
        if len(draws) <= 1:
            item = dict(base)
            try:
                item["svg"] = svg_module.render(isomer.skeleton, show_hydrogens,
                                                show_rs, show_ze)
            except GraphError:
                item["svg"] = fallback_svg(smiles)
                item["layout_failed"] = True
            if compound_data:
                item["compound_data"] = compound_data
            items.append(item)
            continue
        for stereo_index, (_, draw, label, meso) in enumerate(draws, 1):
            item = dict(base)
            item.update({
                "stereo_index": stereo_index,
                "stereo_label": label,
                "meso": meso,
                "notes": draw["notes"],
            })
            try:
                item["svg"] = svg_module.render(isomer.skeleton, show_hydrogens,
                                                show_rs, show_ze, draw)
            except GraphError:
                item["svg"] = fallback_svg(smiles)
                item["layout_failed"] = True
            if compound_data:
                item["compound_data"] = compound_data
            items.append(item)
    elapsed_render = time.time() - started

    return {
        "formula": str(isomer_set.formula),
        "unsaturation": isomer_set.formula.unsaturation,
        "total": len(isomer_set),
        "matching": len(chosen),
        "counts": [
            {"kind": k, "label": KIND_LABEL[k], "count": c}
            for k, c in isomer_set.counts()
        ],
        "truncated": len(chosen) > len(rendered),
        "elapsed_seconds": round(elapsed_enumerate + elapsed_render, 3),
        "enumerate_seconds": round(elapsed_enumerate, 3),
        "isomers": items,
    }


def build_complex_payload(geometry, ligands_text, bidentate_text):
    """配合物枚举 + SVG，组装成前端要的 JSON 结构。"""
    if geometry not in GEOMETRY_ORDER:
        raise ComplexError("未知构型 {}，可选：{}".format(
            geometry, "、".join(GEOMETRY_ORDER)))
    ligands = parse_ligand_counts(ligands_text or "")
    bidentate = parse_ligand_counts(bidentate_text) if bidentate_text else {}
    result = enumerate_complexes(geometry, ligands, bidentate)
    result["coordination"] = GEOMETRIES[geometry]["n"]
    svgs = render_complex_isomers(result)
    for item, svg_text in zip(result["isomers"], svgs):
        item["svg"] = svg_text
    for item, item_frames in zip(result["isomers"],
                                 render_complex_frames(result)):
        item["frames"] = item_frames
    result["frame_count"] = COMPLEX_FRAME_COUNT
    result["data_cards"] = complex_data.match_cards(geometry, ligands, bidentate)
    meta = complex_data.load().get("meta", {})
    result["data_meta"] = {
        "source_title": meta.get("source_title", ""),
        "publisher": meta.get("publisher", ""),
        "year": meta.get("year", ""),
        "website": meta.get("website", ""),
        "accessed": meta.get("accessed", ""),
        "copyright": meta.get("copyright", ""),
        "unit_cgs": meta.get("quantity", {}).get("unit_cgs", ""),
        "unit_si": meta.get("quantity", {}).get("unit_si", ""),
        "notes": meta.get("notes", []),
    }
    return result


def _make_handler(limit):
    class Handler(BaseHTTPRequestHandler):
        server_version = "IsomerEnumerator/0.1"
        protocol_version = "HTTP/1.1"

        # ---------- 基础工具 ----------

        def _send(self, status, body, content_type):
            if isinstance(body, str):
                body = body.encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            if self.command != "HEAD":
                self.wfile.write(body)

        def _send_json(self, status, payload):
            self._send(
                status,
                json.dumps(payload, ensure_ascii=False),
                "application/json; charset=utf-8",
            )

        def log_message(self, fmt, *args):
            sys.stderr.write("[web] " + (fmt % args) + "\n")

        # ---------- 路由 ----------

        def do_GET(self):
            path = self.path.split("?", 1)[0]
            entry = STATIC_FILES.get(path)
            if entry is None:
                self._send_json(404, {"error": "没有这个资源：{}".format(path)})
                return
            filename, content_type = entry
            full = os.path.join(WEB_ROOT, filename)
            if not os.path.isfile(full):
                self._send_json(500, {"error": "缺少前端文件 {}".format(filename)})
                return
            with open(full, "rb") as handle:
                self._send(200, handle.read(), content_type)

        do_HEAD = do_GET

        def do_POST(self):
            path = self.path.split("?", 1)[0]
            if path not in ("/api/enumerate", "/api/complex"):
                # 请求体没被读走，HTTP/1.1 长连接会把残留字节当成下一个请求
                # 来解析，必须主动断开。下面超长的分支同理。
                self.close_connection = True
                self._send_json(404, {"error": "没有这个接口：{}".format(path)})
                return
            try:
                length = int(self.headers.get("Content-Length") or 0)
            except ValueError:
                length = 0
            if length <= 0 or length > MAX_REQUEST_BYTES:
                self.close_connection = True  # 同上：请求体未被读取
                self._send_json(400, {"error": "请求体为空或超过 {} 字节".format(MAX_REQUEST_BYTES)})
                return
            try:
                payload = json.loads(self.rfile.read(length).decode("utf-8"))
            except (UnicodeDecodeError, ValueError):
                self._send_json(400, {"error": "请求体不是合法 JSON"})
                return
            if not isinstance(payload, dict):
                self._send_json(400, {"error": "请求体必须是 JSON 对象"})
                return
            try:
                if path == "/api/complex":
                    self._send_json(
                        200,
                        build_complex_payload(
                            str(payload.get("geometry", "")).strip(),
                            str(payload.get("ligands", "")),
                            str(payload.get("bidentate", "") or ""),
                        ),
                    )
                else:
                    self._send_json(
                        200,
                        build_payload(
                            str(payload.get("formula", "")).strip(),
                            kind=payload.get("kind", "all"),
                            max_render=payload.get("max_render", DEFAULT_MAX_RENDER),
                            show_hydrogens=bool(payload.get("show_hydrogens", False)),
                            show_rs=bool(payload.get("show_rs", False)),
                            show_ze=bool(payload.get("show_ze", False)),
                            limit=limit,
                            expand_stereo=bool(payload.get("expand_stereo", True)),
                        ),
                    )
            except (FormulaError, ComplexError) as error:
                self._send_json(400, {"error": str(error)})
            except Exception as error:  # noqa: BLE001 —— 服务不能因为一个请求崩掉
                self._send_json(500, {"error": "服务内部错误：{}".format(error)})

    return Handler


def serve(host="127.0.0.1", port=8000, limit=None):
    """启动本地服务并阻塞。返回进程退出码。"""
    if limit is None:
        limit = WEB_MAX_CARBONS
    try:
        httpd = ThreadingHTTPServer((host, port), _make_handler(limit))
    except OSError as error:
        print("无法在 {}:{} 启动服务：{}".format(host, port, error), file=sys.stderr)
        return 1
    url = "http://{}:{}/".format(host, port)
    print("IsomerEnumerator 网页界面已启动：{}".format(url))
    print("网页端碳数上限 {}，按 Ctrl+C 停止".format(limit))
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\n正在停止…")
    finally:
        httpd.server_close()
    return 0
