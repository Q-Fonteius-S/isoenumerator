"""网页后端测试：既测 :func:`build_payload` 的数据结构，也起一个真实的
``ThreadingHTTPServer`` 跑完整的 HTTP 往返。

起真服务而不是 mock 的理由：路由、白名单、Content-Length、状态码这些东西
只有真跑一遍才算验证过。端口用 0 让操作系统分配，避免和评阅者机器上的
8000 端口冲突。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import json
import threading
import unittest
from http.server import ThreadingHTTPServer
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from isomer.formula import FormulaError
import isomer.data as data_module
from isomer.server import (
    HARD_MAX_RENDER,
    MAX_REQUEST_BYTES,
    WEB_MAX_CARBONS,
    _make_handler,
    build_payload,
)


class TestBuildPayload(unittest.TestCase):
    def test_structure(self):
        payload = build_payload("C5H12")
        self.assertEqual(payload["formula"], "C5H12")
        self.assertEqual(payload["unsaturation"], 0)
        self.assertEqual(payload["total"], 3)
        self.assertEqual(payload["matching"], 3)
        self.assertFalse(payload["truncated"])
        self.assertEqual(len(payload["isomers"]), 3)
        for key in ("elapsed_seconds", "enumerate_seconds"):
            self.assertGreaterEqual(payload[key], 0.0)

    def test_is_json_serialisable(self):
        payload = build_payload("C6H12", kind="cycloalkane", max_render=5)
        text = json.dumps(payload, ensure_ascii=False)
        self.assertEqual(json.loads(text)["matching"], 12)

    def test_each_item_has_what_the_frontend_needs(self):
        payload = build_payload("C4H8")
        for item in payload["isomers"]:
            self.assertIn(item["kind"], ("alkene", "cycloalkane"))
            self.assertTrue(item["kind_label"])
            self.assertTrue(item["smiles"])
            self.assertTrue(item["svg"].startswith("<svg"))
            self.assertIn("longest_chain", item["descriptors"])
            self.assertIn("carbon_types", item["descriptors"])
            self.assertGreaterEqual(item["stereoisomers"], 1)
            # 前端不用顶点坐标，留着只会白白增大响应体
            self.assertNotIn("longest_chain_vertices", item["descriptors"])

    def test_show_rs_ze_toggles_stereo_labels(self):
        """R/S 与 Z/E 标注可独立开关；关闭时任何 SVG 都不含标签。"""
        default = build_payload("C7H16")
        with_rs = build_payload("C7H16", show_rs=True)
        with_ze = build_payload("C5H10", kind="alkene", show_ze=True)

        def has_label(items, texts):
            return any(
                any(text in item["svg"] for text in texts) for item in items
            )

        rs_texts = (">R</text>", ">S</text>")
        ze_texts = (">Z</text>", ">E</text>")
        self.assertFalse(has_label(default["isomers"], rs_texts))
        self.assertFalse(has_label(default["isomers"], ze_texts))
        # 3-甲基己烷有 1 个手性中心；C7H16 里必带 R/S 标签
        self.assertTrue(has_label(with_rs["isomers"], rs_texts))
        # 2-戊烯是顺反立体源；C5H10 单烯烃里必带 Z/E 标签
        self.assertTrue(has_label(with_ze["isomers"], ze_texts))
        # 立体异构体计数：3-甲基己烷与 2,3-二甲基戊烷各 2 个
        # （2,3-二甲基戊烷的 C2 上两个甲基 CIP 相同，只有一个手性中心）
        counts = {item["smiles"]: item["stereoisomers"] for item in default["isomers"]}
        self.assertEqual(sorted(counts.values()).count(2), 2)

    def test_kind_filter_does_not_change_total(self):
        whole = build_payload("C6H12")
        rings = build_payload("C6H12", kind="cycloalkane")
        alkenes = build_payload("C6H12", kind="alkene")
        self.assertEqual(whole["total"], 25)
        self.assertEqual(rings["total"], 25)
        self.assertEqual(rings["matching"] + alkenes["matching"], whole["matching"])
        self.assertEqual(rings["matching"], 12)
        self.assertEqual(alkenes["matching"], 13)

    def test_max_render_truncates_and_flags(self):
        payload = build_payload("C8H18", max_render=4)
        self.assertEqual(payload["matching"], 18)
        self.assertEqual(len(payload["isomers"]), 4)
        self.assertTrue(payload["truncated"])

    def test_kind_all_gives_every_kind_a_share(self):
        """"全部"按类别比例分配渲染预算：预算再小每类也至少出现一次。"""
        payload = build_payload("C8H14", kind="all", max_render=24)
        kinds = {item["kind"] for item in payload["isomers"]}
        self.assertEqual(
            kinds, {"alkyne", "diene", "cycloalkene", "bicyclic"})
        self.assertTrue(payload["truncated"])
        self.assertLessEqual(len(payload["isomers"]), 24)

    def test_kind_all_full_when_budget_covers_total(self):
        payload = build_payload("C7H12", kind="all", max_render=10 ** 6)
        self.assertFalse(payload["truncated"])
        self.assertEqual(len(payload["isomers"]), payload["matching"])
        kinds = {item["kind"] for item in payload["isomers"]}
        self.assertEqual(
            kinds, {"alkyne", "diene", "cycloalkene", "bicyclic"})

    def test_max_render_is_clamped(self):
        tiny = build_payload("C5H12", max_render=0)
        self.assertEqual(len(tiny["isomers"]), 1)
        huge = build_payload("C4H10", max_render=10 ** 6)
        self.assertEqual(len(huge["isomers"]), 2)
        self.assertLessEqual(len(huge["isomers"]), HARD_MAX_RENDER)

    def test_show_hydrogens_toggles_text_nodes(self):
        default = build_payload("C4H10", max_render=1)
        with_h = build_payload("C4H10", max_render=1, show_hydrogens=True)
        self.assertNotIn("<text", default["isomers"][0]["svg"])
        self.assertIn("<text", with_h["isomers"][0]["svg"])

    def test_counts_only_lists_non_empty_families(self):
        alkane = build_payload("C6H14")["counts"]
        self.assertEqual([entry["kind"] for entry in alkane], ["alkane"])
        mono = build_payload("C6H12")["counts"]
        self.assertEqual([entry["kind"] for entry in mono], ["alkene", "cycloalkane"])
        for entry in mono:
            self.assertTrue(entry["label"])
            self.assertGreater(entry["count"], 0)

    def test_compound_data_attached_when_available(self):
        payload = build_payload("C4H10")
        by_smiles = {item["smiles"]: item for item in payload["isomers"]}
        for smiles in ("CCCC", "CC(C)C"):
            self.assertIn("compound_data", by_smiles[smiles], smiles)
            data = by_smiles[smiles]["compound_data"]
            self.assertIn("沸点", data["properties"])
            self.assertIn("ms", data["spectra"])
            self.assertIn("ir", data["spectra"])
            self.assertIn("<svg", data["spectra"]["ms"])
        # 与数据库做闭环对照：在库的挂数据，不在库的不挂
        # C4–C7 已被数据库全覆盖，这里用 C8H18（仅正辛烷在库）
        payload = build_payload("C8H18")
        known = data_module.available_smiles()
        hits = misses = 0
        for item in payload["isomers"]:
            if item["smiles"] in known:
                hits += 1
                self.assertIn("compound_data", item, item["smiles"])
            else:
                misses += 1
                self.assertNotIn("compound_data", item, item["smiles"])
        self.assertGreater(hits, 0)
        self.assertGreater(misses, 0)

    def test_rejects_bad_kind(self):
        with self.assertRaises(FormulaError):
            build_payload("C5H12", kind="not-a-kind")

    def test_rejects_bad_formula(self):
        with self.assertRaises(FormulaError):
            build_payload("C6H8")

    def test_web_carbon_limit_is_enforced(self):
        over = "C{}H{}".format(WEB_MAX_CARBONS + 1, 2 * (WEB_MAX_CARBONS + 1) + 2)
        with self.assertRaises(FormulaError):
            build_payload(over)
        # 显式放开上限后就能算（这里只验证不再抛异常，不校验耗时）
        build_payload(over, limit=WEB_MAX_CARBONS + 1)


class _QuietServer(ThreadingHTTPServer):
    daemon_threads = True


def _quiet_handler(limit):
    handler = _make_handler(limit)

    class Quiet(handler):
        def log_message(self, fmt, *args):  # noqa: A003 —— 别把测试输出淹了
            pass

    return Quiet


class TestHttpRoundTrip(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.httpd = _QuietServer(("127.0.0.1", 0), _quiet_handler(8))
        cls.base = "http://127.0.0.1:{}".format(cls.httpd.server_address[1])
        cls.thread = threading.Thread(target=cls.httpd.serve_forever, daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()
        cls.httpd.server_close()
        cls.thread.join(timeout=5)

    def get(self, path, method="GET"):
        request = Request(self.base + path, method=method)
        try:
            with urlopen(request, timeout=20) as response:
                return response.status, response.headers.get("Content-Type"), response.read()
        except HTTPError as error:
            return error.code, error.headers.get("Content-Type"), error.read()

    def post(self, path, body, raw=False, headers=None):
        data = body if raw else json.dumps(body).encode("utf-8")
        request = Request(self.base + path, data=data, method="POST")
        request.add_header("Content-Type", "application/json")
        for key, value in (headers or {}).items():
            request.add_header(key, value)
        try:
            with urlopen(request, timeout=30) as response:
                return response.status, json.loads(response.read().decode("utf-8"))
        except HTTPError as error:
            return error.code, json.loads(error.read().decode("utf-8"))

    # ---------- 静态文件 ----------

    def test_index_page(self):
        status, content_type, body = self.get("/")
        self.assertEqual(status, 200)
        self.assertIn("text/html", content_type)
        text = body.decode("utf-8")
        self.assertIn("<!DOCTYPE html>", text)
        self.assertIn('/app.js', text)
        self.assertIn('/style.css', text)

    def test_assets(self):
        for path, expected in (("/style.css", "text/css"), ("/app.js", "javascript")):
            with self.subTest(path=path):
                status, content_type, body = self.get(path)
                self.assertEqual(status, 200)
                self.assertIn(expected, content_type)
                self.assertTrue(body)

    def test_unknown_path_is_404(self):
        status, _, body = self.get("/nope")
        self.assertEqual(status, 404)
        self.assertIn("error", json.loads(body.decode("utf-8")))

    def test_static_files_are_whitelisted_not_path_joined(self):
        """目录穿越的几种写法都必须落到 404，而不是读到仓库里的源码。"""
        for path in ("/../run.py", "/../../run.py", "/%2e%2e/run.py",
                     "/src/isomer/server.py", "/index.html/../../run.py"):
            with self.subTest(path=path):
                status, _, body = self.get(path)
                self.assertEqual(status, 404)
                self.assertNotIn(b"IsomerEnumerator", body)

    def test_head_returns_headers_without_body(self):
        status, _, body = self.get("/", method="HEAD")
        self.assertEqual(status, 200)
        self.assertEqual(body, b"")

    # ---------- API ----------

    def test_enumerate_ok(self):
        status, payload = self.post("/api/enumerate", {"formula": "C5H12"})
        self.assertEqual(status, 200)
        self.assertEqual(payload["formula"], "C5H12")
        self.assertEqual(payload["total"], 3)
        self.assertEqual(len(payload["isomers"]), 3)
        # 默认键线式：不带氢数标签
        self.assertNotIn("<text", payload["isomers"][0]["svg"])

    def test_enumerate_passes_options_through(self):
        status, payload = self.post(
            "/api/enumerate",
            {"formula": "C6H12", "kind": "cycloalkane", "max_render": 4,
             "show_hydrogens": False},
        )
        self.assertEqual(status, 200)
        self.assertEqual(payload["matching"], 12)
        # max_render 截断在"构造异构体"层面：立体异构体展开后条目可能更多
        self.assertEqual(len({item["index"] for item in payload["isomers"]}), 4)
        self.assertTrue(payload["truncated"])
        self.assertNotIn("<text", payload["isomers"][0]["svg"])

    def test_enumerate_passes_stereo_flags_through(self):
        status, payload = self.post(
            "/api/enumerate",
            {"formula": "C7H16", "show_rs": True, "show_ze": True},
        )
        self.assertEqual(status, 200)
        labelled = [item["svg"] for item in payload["isomers"]]
        self.assertTrue(any((">R</text>" in svg) or (">S</text>" in svg)
                            for svg in labelled))
        # 全部渲染项的 stereoisomers 字段都在
        self.assertTrue(all(item["stereoisomers"] >= 1
                            for item in payload["isomers"]))

    def test_enumerate_bad_formula_is_400(self):
        for formula in ("", "H2O", "C6H8", "not a formula"):
            with self.subTest(formula=formula):
                status, payload = self.post("/api/enumerate", {"formula": formula})
                self.assertEqual(status, 400)
                self.assertTrue(payload["error"])

    def test_enumerate_over_web_limit_is_400(self):
        status, payload = self.post("/api/enumerate", {"formula": "C20H42"})
        self.assertEqual(status, 400)
        self.assertIn("上限", payload["error"])

    def test_enumerate_bad_kind_is_400(self):
        status, payload = self.post("/api/enumerate",
                                    {"formula": "C5H12", "kind": "not-a-kind"})
        self.assertEqual(status, 400)
        self.assertIn("类别必须是", payload["error"])

    def test_malformed_json_is_400(self):
        status, payload = self.post("/api/enumerate", b"{not json", raw=True)
        self.assertEqual(status, 400)
        self.assertIn("JSON", payload["error"])

    def test_json_array_body_is_400(self):
        status, payload = self.post("/api/enumerate", [1, 2, 3])
        self.assertEqual(status, 400)
        self.assertIn("JSON 对象", payload["error"])

    def test_non_integer_max_render_is_400(self):
        for value in ("abc", None, [1]):
            with self.subTest(value=value):
                status, payload = self.post(
                    "/api/enumerate", {"formula": "C5H12", "max_render": value})
                self.assertEqual(status, 400)
                self.assertIn("max_render", payload["error"])

    def test_empty_body_is_400(self):
        status, payload = self.post("/api/enumerate", b"", raw=True)
        self.assertEqual(status, 400)
        self.assertIn("请求体", payload["error"])

    def test_oversized_body_is_400(self):
        blob = json.dumps({"formula": "C" + "0" * MAX_REQUEST_BYTES}).encode("utf-8")
        self.assertGreater(len(blob), MAX_REQUEST_BYTES)
        status, payload = self.post("/api/enumerate", blob, raw=True,
                                    headers={"Connection": "close"})
        self.assertEqual(status, 400)
        self.assertIn("字节", payload["error"])

    def test_unknown_api_path_is_404(self):
        status, payload = self.post("/api/nope", {"formula": "C5H12"},
                                    headers={"Connection": "close"})
        self.assertEqual(status, 404)
        self.assertIn("没有这个接口", payload["error"])

    def test_server_survives_a_bad_request(self):
        """一次非法请求之后服务还得能正常应答。"""
        self.post("/api/enumerate", b"garbage", raw=True)
        status, payload = self.post("/api/enumerate", {"formula": "C4H10"})
        self.assertEqual(status, 200)
        self.assertEqual(payload["total"], 2)

    def test_query_string_is_ignored_for_static_routes(self):
        status, _, body = self.get("/?formula=C5H12")
        self.assertEqual(status, 200)
        self.assertIn(b"<!DOCTYPE html>", body)


if __name__ == "__main__":
    unittest.main()
