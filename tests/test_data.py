"""内置化合物数据库（物性 + 谱图）的测试。

验证三件事:
* ``data/compounds.json`` 的每个 SMILES 键都能被本项目枚举器产出
  （即"枚举结果 → 数据库"的匹配是闭环的），且字段齐全;
* 物性文本与谱图 SVG 能从峰值数据正确生成;
* CLI 的 ``data`` 子命令与 ``list`` 的物性标注。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import json
import os
import tempfile
import unittest
import xml.etree.ElementTree as ET
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO

import isomer.data as data_module
from isomer.cli import main
from isomer.enumerate import enumerate_isomers
from isomer.smiles import to_smiles

DATA_PATH = data_module.default_path()

# NIST 页面上有红外谱但无下载链接（第三方授权限制）的条目，见 compounds.json 的 meta
NO_IR_KEYS = {
    "C1C(C)C1(C)(C)", "C1CC(C)C1(C)", "C1CC1(C(C(C(C))))", "C1CC1(C(C(C)))",
    "C1CC1(C)", "C1CC1(C)(C(C))", "C1CCC1", "C1CCCC1(C(C))",
    "C1CCCC1(C)(C)", "CC(C)(C)CC=C", "CC(C)C(C)=CC", "CC(C)CCC=C",
    "CC(C)CCCC", "CCC(=C)CCC", "CCC(C)=CCC", "CCCC=CC", "CCCCC=CC",
    "CCCCCCCC",
}


def run_cli(argv):
    out, err = StringIO(), StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = main(argv)
    return code, out.getvalue(), err.getvalue()


def load_db():
    return json.load(open(DATA_PATH, encoding="utf-8"))


@unittest.skipUnless(os.path.isfile(DATA_PATH), "缺少 data/compounds.json")
class TestDataFile(unittest.TestCase):
    def test_keys_match_enumeration(self):
        """数据库的 SMILES 键必须出自本项目枚举器——匹配才可能命中。"""
        db = load_db()
        for smiles, record in db["compounds"].items():
            keys = {
                to_smiles(iso.skeleton)
                for iso in enumerate_isomers(record["formula"]).all()
            }
            self.assertIn(smiles, keys, "{} 不是 {} 的枚举结果".format(smiles, record["formula"]))

    def test_keys_unique_and_required_fields(self):
        db = load_db()
        compounds = db["compounds"]
        self.assertEqual(len(compounds), len(set(compounds)))
        for smiles, record in compounds.items():
            for field in ("name_zh", "name_en", "formula"):
                self.assertIn(field, record, "{} 缺字段 {}".format(smiles, field))
            if "nist_id" in record:
                # NIST 条目至少要有一种数据（物性或谱图）；极个别条目两谱均无下载链接
                nist_fields = ("boiling_point", "melting_point", "critical_temperature",
                               "critical_pressure", "vaporization_enthalpy", "ms", "ir", "cas")
                self.assertTrue(any(record.get(field) for field in nist_fields),
                                "{} NIST 条目无任何数据".format(smiles))
                if smiles in NO_IR_KEYS:
                    self.assertNotIn("ir", record, "{} 应无红外（许可限制）".format(smiles))
                elif "ir" in record:
                    self.assertGreaterEqual(len(record["ir"]["points"]), 4)
            else:
                # 仅 PubChem 条目至少要解析出 CID
                self.assertIn("pubchem_cid", record, "{} 无 NIST 也无 PubChem".format(smiles))

    def test_meta_records_sources(self):
        db = load_db()
        meta = db["meta"]
        self.assertIn("NIST Chemistry WebBook", meta["sources"])
        self.assertIn("PubChem", meta["sources"])
        self.assertEqual(meta["generated_by"], "tools/fetch_compound_data.py")

    def test_c4_c7_full_coverage(self):
        """C4–C7 不饱和度为 0/1 的分子式，枚举结果应被数据库全覆盖。"""
        db = load_db()
        for formula in ("C4H8", "C4H10", "C5H10", "C5H12",
                        "C6H12", "C6H14", "C7H14", "C7H16"):
            keys = {to_smiles(iso.skeleton)
                    for iso in enumerate_isomers(formula).all()}
            self.assertTrue(
                keys.issubset(db["compounds"]),
                "{} 未被数据库全覆盖：缺 {}".format(
                    formula, sorted(keys - set(db["compounds"]))))

    def test_lookup_hit_and_miss(self):
        self.assertIsNotNone(data_module.lookup("CCCC"))      # 正丁烷
        self.assertIsNotNone(data_module.lookup("CC(C)C"))    # 异丁烷
        self.assertIsNone(data_module.lookup("C1CCCCC1C1"))   # 不在库里

    def test_property_text(self):
        record = data_module.lookup("CCCC")
        text = data_module.property_text(record)
        self.assertIn("沸点", text)
        self.assertIn("熔点", text)
        self.assertIn("CAS", text)

    def test_boiling_point_plausible(self):
        record = data_module.lookup("CCCC")
        value = record["boiling_point"]["value_K"]
        self.assertGreater(value, 100)   # 正丁烷沸点约 273 K
        self.assertLess(value, 400)

    def test_extended_fields_present(self):
        record = data_module.lookup("CCCC")
        for field in ("critical_temperature", "critical_pressure",
                      "vaporization_enthalpy", "xlogp", "exact_mass",
                      "iupac_name", "pubchem_cid"):
            self.assertIn(field, record, "缺字段 {}".format(field))
        self.assertAlmostEqual(record["critical_temperature"]["value_K"], 425.1, delta=1.0)
        self.assertEqual(record["critical_pressure"]["unit"], "MPa")
        self.assertGreater(record["critical_pressure"]["value_mpa"], 0)
        text = data_module.property_text(record)
        self.assertIn("临界温度", text)
        self.assertIn("临界压力", text)
        self.assertIn("汽化焓", text)
        self.assertIn("XLogP", text)
        self.assertIn("IUPAC 名", text)

    def test_property_summary_is_concise(self):
        record = data_module.lookup("CCCC")
        summary = data_module.property_summary(record)
        self.assertIn("沸点", summary)
        self.assertIn("熔点", summary)
        self.assertNotIn("临界", summary)
        self.assertNotIn("XLogP", summary)


@unittest.skipUnless(os.path.isfile(DATA_PATH), "缺少 data/compounds.json")
class TestSpectraSvg(unittest.TestCase):
    def _parse(self, text):
        return ET.fromstring(text)

    def test_ms_svg_wellformed_and_matches_peaks(self):
        record = data_module.lookup("CCCC")
        peaks = record["ms"]["peaks"]
        root = self._parse(data_module.ms_spectrum_svg(record))
        ns = "{http://www.w3.org/2000/svg}"
        sticks = [
            el for el in root.iter(ns + "line")
            if el.get("stroke-width") == "1.6" and el.get("stroke") == "#0f172a"
        ]
        self.assertEqual(len(sticks), len(peaks))
        # 最高峰归一到满高度（MS_H - 上边距 - 下边距 = 180 - 12 - 24）
        heights = {
            float(el.get("y2")) - float(el.get("y1")) for el in sticks
        }
        self.assertAlmostEqual(min(heights), -144.0, delta=0.01)
        labels = "".join(t.text or "" for t in root.iter(ns + "text"))
        self.assertIn("m/z", labels)

    def test_ir_svg_wellformed_and_reversed_x(self):
        record = data_module.lookup("CCCC")
        points = record["ir"]["points"]
        root = self._parse(data_module.ir_spectrum_svg(record))
        ns = "{http://www.w3.org/2000/svg}"
        polyline = next(root.iter(ns + "polyline"))
        coords = [tuple(map(float, p.split(","))) for p in polyline.get("points").split()]
        self.assertEqual(len(coords), len(points))
        # 红外横轴按习惯从高波数到低波数（左高右低）
        self.assertGreater(coords[0][0], coords[-1][0])
        # 纵轴在 viewBox 内
        self.assertTrue(all(12.0 <= y <= 160.0 for _, y in coords))

    def test_spectra_svg_skips_missing(self):
        empty = {"ms": None, "ir": None}
        self.assertEqual(data_module.spectra_svg(empty), {})
        only_ms = {"ms": {"peaks": [[1, 10], [2, 100]]}}
        out = data_module.spectra_svg(only_ms)
        self.assertIn("ms", out)
        self.assertNotIn("ir", out)


@unittest.skipUnless(os.path.isfile(DATA_PATH), "缺少 data/compounds.json")
class TestCliData(unittest.TestCase):
    def test_data_lists_all(self):
        code, out, err = run_cli(["data"])
        self.assertEqual(code, 0, err)
        self.assertIn("内置化合物数据库", out)
        self.assertIn("正丁烷", out)
        self.assertIn("环己烷", out)

    def test_data_filter_by_formula(self):
        code, out, _ = run_cli(["data", "--formula", "C4H10"])
        self.assertEqual(code, 0)
        self.assertIn("正丁烷", out)
        self.assertIn("异丁烷", out)
        self.assertNotIn("甲烷", out)

    def test_data_smiles_detail(self):
        code, out, _ = run_cli(["data", "--smiles", "CC"])
        self.assertEqual(code, 0)
        self.assertIn("乙烷", out)
        self.assertIn("沸点", out)
        self.assertIn("质谱", out)
        self.assertIn("红外", out)

    def test_data_unknown_smiles(self):
        code, out, _ = run_cli(["data", "--smiles", "C1CCCCC1C1"])
        self.assertEqual(code, 1)
        self.assertIn("没有", out)

    def test_data_svg_writes_spectra(self):
        with tempfile.TemporaryDirectory() as directory:
            code, out, _ = run_cli(["data", "--formula", "C4H10", "--svg", directory])
            self.assertEqual(code, 0)
            files = sorted(os.listdir(directory))
            self.assertIn("butane_ms.svg", files)
            self.assertIn("butane_ir.svg", files)
            self.assertIn("isobutane_ms.svg", files)
            for name in files:
                ET.fromstring(open(os.path.join(directory, name), encoding="utf-8").read())

    def test_list_annotates_properties(self):
        code, out, _ = run_cli(["list", "C4H10"])
        self.assertEqual(code, 0)
        self.assertIn("已收录物性数据", out)
        self.assertIn("CCCC", out)
        self.assertIn("CC(C)C", out)

    def test_list_json_includes_properties(self):
        code, out, _ = run_cli(["list", "C4H10", "--json"])
        self.assertEqual(code, 0)
        payload = json.loads(out)
        by_smiles = {item["smiles"]: item for item in payload["isomers"]}
        self.assertIn("properties", by_smiles["CCCC"])
        self.assertIn("properties", by_smiles["CC(C)C"])
        self.assertIn("沸点", by_smiles["CCCC"]["properties"])


if __name__ == "__main__":
    unittest.main()
