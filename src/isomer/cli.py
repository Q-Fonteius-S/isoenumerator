"""命令行入口。

用法示例::

    py -m isomer list C6H14
    py -m isomer list C6H12 --kind cycloalkane
    py -m isomer count C10H22
    py -m isomer svg C6H14 --gallery examples/gallery.html
    py -m isomer data
    py -m isomer data --formula C4H10 --svg examples/spectra
    py -m isomer complex
    py -m isomer complex octahedral A:4,B:2
    py -m isomer complex octahedral B:2 --bidentate en:2 --svg examples/complex
    py -m isomer complex --data
    py -m isomer serve --port 8000
    py -m isomer bench --max 12
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import unicodedata

from . import __version__
from . import complex_data
from . import data as data_module
from . import svg as svg_module
from .complex_svg import render_isomers as render_complex_isomers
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
    SUPPORTED_MAX_CARBONS,
    enumerate_isomers,
)
from .formula import FormulaError
from .graph import GraphError
from .server import WEB_MAX_CARBONS, serve
from .smiles import to_smiles
from .stereo import stereoisomer_count, stereoisomer_draws


def _use_utf8_stdout():
    """Windows 控制台默认代码页常是 GBK，输出中文和 SMILES 前先切到 UTF-8。"""
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is not None:
            try:
                reconfigure(encoding="utf-8")
            except (ValueError, OSError):
                pass


def display_width(text):
    """字符串在等宽终端下的显示宽度：东亚宽字符算 2 列。"""
    return sum(2 if unicodedata.east_asian_width(ch) in "WF" else 1 for ch in text)


def pad(text, width):
    """按显示宽度右侧补空格，保证中英混排也能对齐。"""
    return text + " " * max(0, width - display_width(text))


def _select(isomer_set, kind):
    if kind == "all":
        return isomer_set.all()
    return isomer_set.by_kind(kind)


def _table_title(isomer_set, kind):
    """表头那句话：把"总共多少"和"筛选出多少"都讲清楚。

    只报筛选后的数字会让人误以为分子式总共就这么多个异构体，所以两个数都写。
    """
    total = len(isomer_set)
    if kind == "all":
        return "{}  共 {} 个构造异构体".format(isomer_set.formula, total)
    return "{}  共 {} 个构造异构体，其中{} {} 个".format(
        isomer_set.formula, total, KIND_LABEL[kind], len(isomer_set.by_kind(kind))
    )


def _row_for(isomer, index_text, stereo_text):
    info = describe(isomer.skeleton)
    types = " ".join(
        "{}×{}".format(name, value) for name, value in info["carbon_types"].items()
    )
    return (
        index_text,
        to_smiles(isomer.skeleton),
        str(info["longest_chain"]),
        str(info["branch_points"]),
        str(info["ring_size"]) if info["ring_size"] else "-",
        ("端烯" if info["terminal_double_bond"] else "内烯")
        if info["double_bond"]
        else "-",
        types,
        stereo_text,
    )


def _print_table(isomers, title, stereo=False):
    if not isomers:
        print(title)
        print("没有符合条件的异构体。")
        return
    headers = ("#", "SMILES", "最长链", "支化点", "环", "双键", "碳类型", "立体")
    rows = []
    for index, isomer in enumerate(isomers, 1):
        count = stereoisomer_count(isomer.skeleton)
        draws = []
        if stereo and count > 1:
            try:
                draws = stereoisomer_draws(isomer.skeleton)
            except GraphError:
                draws = []
        if len(draws) <= 1:
            rows.append(_row_for(isomer, str(index), str(count)))
            continue
        for j, (_, _draw, label, meso) in enumerate(draws, 1):
            rows.append(_row_for(
                isomer, "{}-{}".format(index, j),
                label + ("（meso）" if meso else ""),
            ))
    widths = [
        max(display_width(headers[c]), *(display_width(row[c]) for row in rows))
        for c in range(len(headers))
    ]
    line = "  ".join(pad(headers[c], widths[c]) for c in range(len(headers))).rstrip()
    print(title)
    print(line)
    print("-" * display_width(line))
    for row in rows:
        print("  ".join(pad(row[c], widths[c]) for c in range(len(row))).rstrip())


def command_list(args):
    isomer_set = enumerate_isomers(args.formula, limit=args.limit)
    chosen = _select(isomer_set, args.kind)
    if args.json:
        payload = [
            dict(
                index=index,
                kind=iso.kind,
                smiles=to_smiles(iso.skeleton),
                canonical=iso.canonical_form,
                stereoisomers=stereoisomer_count(iso.skeleton),
                **describe(iso.skeleton)
            )
            for index, iso in enumerate(chosen, 1)
        ]
        for item in payload:
            record = data_module.lookup(item["smiles"])
            if record:
                item["properties"] = data_module.property_text(record)
        if args.stereo:
            for index, iso in enumerate(chosen):
                if payload[index]["stereoisomers"] > 1:
                    try:
                        draws = stereoisomer_draws(iso.skeleton)
                    except GraphError:
                        draws = []
                    payload[index]["stereo_isomers"] = [
                        {"label": label, "meso": meso, "notes": draw["notes"]}
                        for _, draw, label, meso in draws
                    ]
        print(json.dumps({"formula": str(isomer_set.formula), "isomers": payload},
                         ensure_ascii=False, indent=2))
        return 0
    title = _table_title(isomer_set, args.kind)
    shown = chosen[: args.max_render]
    _print_table(shown, title, stereo=args.stereo)
    if len(chosen) > args.max_render:
        print(
            "\n（仅显示前 {} 个，共 {} 个；用 --max-render 调整或 --json 导出全部）".format(
                args.max_render, len(chosen)
            )
        )
    matched = [
        (to_smiles(iso.skeleton), data_module.lookup(to_smiles(iso.skeleton)))
        for iso in shown
    ]
    matched = [(smi, rec) for smi, rec in matched if rec]
    if matched:
        print("\n已收录物性数据的异构体（数据来源：NIST WebBook / PubChem）：")
        for smi, rec in matched:
            print("  {}  {}（{}）".format(
                pad(smi, 14), data_module.property_summary(rec), rec["name_zh"]))
    return 0


def command_count(args):
    isomer_set = enumerate_isomers(args.formula, limit=args.limit)
    total = len(isomer_set)
    unique = isomer_set.canonical_forms()
    print("{} 的不饱和度 = {}".format(isomer_set.formula, isomer_set.formula.unsaturation))
    for kind, count in isomer_set.counts():
        print("  {} {}".format(pad(KIND_LABEL[kind], 34), count))
    print("  {} {}".format(pad("合计", 34), total))
    print("  规范形去重后唯一值 = {}（应与合计相等）".format(len(unique)))
    return 0 if len(unique) == total else 1


def command_svg(args):
    isomer_set = enumerate_isomers(args.formula, limit=args.limit)
    chosen = _select(isomer_set, args.kind)[: args.max_render]
    if not chosen:
        print("{}：没有可渲染的异构体".format(isomer_set.formula))
        return 1
    show_hydrogens = args.show_hydrogens
    show_rs = args.show_rs
    show_ze = args.show_ze

    def render(skeleton):
        return svg_module.render(skeleton, show_hydrogens, show_rs, show_ze)

    if args.gallery:
        path = os.path.abspath(args.gallery)
        directory = os.path.dirname(path)
        if directory and not os.path.isdir(directory):
            os.makedirs(directory)
        cards = []
        for index, isomer in enumerate(chosen, 1):
            info = describe(isomer.skeleton)
            cards.append(
                '<figure><figcaption><b>{}</b> · {}<br><code>{}</code><br>'
                '<span>最长链 {} · 支化点 {} · 环 {}</span></figcaption>{}</figure>'.format(
                    index,
                    KIND_LABEL[isomer.kind],
                    to_smiles(isomer.skeleton),
                    info["longest_chain"],
                    info["branch_points"],
                    info["ring_size"] or "-",
                    render(isomer.skeleton),
                )
            )
        html = GALLERY_TEMPLATE.format(
            title=str(isomer_set.formula),
            count=len(chosen),
            total=len(isomer_set),
            cards="\n".join(cards),
        )
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(html)
        print("已写出画廊：{}（{} 张）".format(path, len(chosen)))
        return 0

    if args.out:
        directory = os.path.abspath(args.out)
        if not os.path.isdir(directory):
            os.makedirs(directory)
        for index, isomer in enumerate(chosen, 1):
            name = "{}_{:03d}_{}.svg".format(
                isomer_set.formula, index, isomer.kind
            )
            with open(os.path.join(directory, name), "w", encoding="utf-8") as handle:
                handle.write(render(isomer.skeleton))
        print("已写出 {} 个 SVG 到 {}".format(len(chosen), directory))
        return 0

    for index, isomer in enumerate(chosen, 1):
        print("--- #{} {} ---".format(index, to_smiles(isomer.skeleton)))
        print(render(isomer.skeleton))
    return 0


def command_data(args):
    db = data_module.load()
    records = db.get("compounds", {})
    if not records:
        print("缺少数据文件 data/compounds.json（可用 tools/fetch_compound_data.py 生成）")
        return 1
    if args.smiles:
        record = records.get(args.smiles)
        if not record:
            print("数据库中没有 SMILES 为 {} 的化合物。".format(args.smiles))
            return 1
        _print_data_detail(args.smiles, record)
        return 0
    items = sorted(
        ((smi, rec) for smi, rec in records.items()
         if not args.formula or rec.get("formula") == args.formula),
        key=lambda pair: (pair[1].get("formula", ""), pair[1].get("name_zh", "")),
    )
    if args.svg:
        directory = os.path.abspath(args.svg)
        os.makedirs(directory, exist_ok=True)
        written = 0
        for smiles, record in items:
            for kind, svg_text in data_module.spectra_svg(record).items():
                name = "{}_{}.svg".format(
                    record["name_en"].replace(" ", "-"), kind
                )
                with open(os.path.join(directory, name), "w", encoding="utf-8") as handle:
                    handle.write(svg_text)
                written += 1
        print("已写出 {} 张谱图到 {}".format(written, directory))
        return 0
    if not items:
        print("没有符合条件的化合物。" + ("（分子式 {}）".format(args.formula) if args.formula else ""))
        return 0
    headers = ("中文名", "英文名", "分子式", "SMILES", "沸点(K)", "熔点(K)", "质谱峰", "红外点")
    rows = []
    for smiles, rec in items:
        bp = rec.get("boiling_point")
        mp = rec.get("melting_point")
        rows.append((
            rec.get("name_zh", ""),
            rec.get("name_en", ""),
            rec.get("formula", ""),
            smiles,
            "{:.1f}".format(bp["value_K"]) if bp else "-",
            "{:.1f}".format(mp["value_K"]) if mp else "-",
            str(len(rec.get("ms", {}).get("peaks", []))),
            str(len(rec.get("ir", {}).get("points", []))),
        ))
    widths = [
        max(display_width(headers[c]), *(display_width(row[c]) for row in rows))
        for c in range(len(headers))
    ]
    line = "  ".join(pad(headers[c], widths[c]) for c in range(len(headers))).rstrip()
    print("内置化合物数据库（共 {} 个；来源见 data/compounds.json 的 meta）".format(len(items)))
    print(line)
    print("-" * display_width(line))
    for row in rows:
        print("  ".join(pad(row[c], widths[c]) for c in range(len(row))).rstrip())
    return 0


def _print_data_detail(smiles, record):
    print("{}（{}）".format(record.get("name_zh", ""), record.get("name_en", "")))
    print("  SMILES {}".format(smiles))
    for line in data_module._property_lines(record):
        print("  " + line)
    ms = record.get("ms")
    if ms:
        print("  质谱：{} 个峰（{}）".format(len(ms.get("peaks", [])), ms.get("source", "")))
    ir = record.get("ir")
    if ir:
        print("  红外：{} 个点，{}（{}）".format(
            len(ir.get("points", [])), ir.get("title", ""), ir.get("source", "")))
    if record.get("nist_id"):
        print("  NIST 编号 {}".format(record["nist_id"]))
    elif record.get("pubchem_cid"):
        print("  数据来源：PubChem（CID {}，无 NIST 条目）".format(record["pubchem_cid"]))


def _print_all_complex_cards():
    meta = complex_data.load().get("meta", {})
    print("配合物数据卡片（共 {} 张）".format(meta.get("card_count", 0)))
    print("来源：{}（{}，{}；访问日期 {}）".format(
        meta.get("source_title", ""), meta.get("publisher", ""),
        meta.get("year", ""), meta.get("accessed", "")))
    print("注：原表以正值打印 |χm|（抗磁性物质的 χm 为负）；SI 列 = 4π × cgs 列。")
    print()
    for card in complex_data.all_cards():
        for line in complex_data.format_card(card):
            print(line)
        print()
    return 0


def _print_matched_complex_cards(geometry, ligands, bidentate):
    cards = complex_data.match_cards(geometry, ligands, bidentate)
    if not cards:
        return
    print()
    print("数据卡片（Landolt-Börnstein II/27A，Springer 2007；"
          "原表以正值打印 |χm|，SI 列 = 4π × cgs 列）")
    for card in cards:
        for line in complex_data.format_card(card):
            print(line)


def command_complex(args):
    if args.data:
        return _print_all_complex_cards()
    if not args.geometry:
        print("支持的配位构型：")
        print("  旋转群 R 用于去重（旋转等价 = 同一几何异构体），")
        print("  全对称群 F 用于手性判定（排布与镜像旋转等价则非手性）。")
        headers = ("构型", "配位数", "旋转群", "全对称群", "可螯合位置对")
        rows = []
        for key in GEOMETRY_ORDER:
            geo = GEOMETRIES[key]
            rows.append((geo["name_zh"], str(geo["n"]),
                         "{} 阶".format(len(geo["rotations"])),
                         "{} 阶".format(len(geo["full"])),
                         str(len(geo["chelate_pairs"]))))
        widths = [max(display_width(headers[c]), *(display_width(r[c]) for r in rows))
                  for c in range(len(headers))]
        line = "  ".join(pad(headers[c], widths[c]) for c in range(len(headers))).rstrip()
        print(line)
        print("-" * display_width(line))
        for row in rows:
            print("  ".join(pad(row[c], widths[c]) for c in range(len(row))).rstrip())
        print("\n用法示例：")
        print("  py -m isomer complex octahedral A:4,B:2")
        print("  py -m isomer complex octahedral B:2 --bidentate en:2")
        print("  py -m isomer complex octahedral A:4,B:2 --svg examples/complex")
        print("  py -m isomer complex --data  （列出全部配合物数据卡片）")
        print("  （双齿配体占两个相邻配位点，画成螯合弧线；手性异构体输出镜像对；")
        print("   配体组成与数据卡片一致时自动附上磁化率数据）")
        return 0

    ligands = parse_ligand_counts(args.ligands)
    bidentate = parse_ligand_counts(args.bidentate) if args.bidentate else {}
    result = enumerate_complexes(args.geometry, ligands, bidentate)

    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return 0

    geo = GEOMETRIES[args.geometry]
    print("{}（配位数 {}；旋转群 {} 阶，全对称群 {} 阶）".format(
        geo["name_zh"], geo["n"],
        len(geo["rotations"]), len(geo["full"])))
    if args.svg:
        directory = os.path.abspath(args.svg)
        os.makedirs(directory, exist_ok=True)
        for item, svg_text in zip(result["isomers"], render_complex_isomers(result)):
            name = "isomer_{:02d}.svg".format(item["index"])
            with open(os.path.join(directory, name), "w", encoding="utf-8") as handle:
                handle.write(svg_text)
        print("已写出 {} 张图到 {}（手性异构体为镜像对并排图）".format(
            len(result["isomers"]), directory))

    print("几何异构体 {} 个；对映体 {} 对（按教材口径计化学异构体 {} 个）".format(
        result["geometric_isomers"], result["chiral_pairs"],
        result["chemical_isomers"]))
    for item in result["isomers"]:
        tag = "手性" if item["chiral"] else "非手性"
        note = ""
        if item["chiral"]:
            note = "  （与 #{} 互为对映体）".format(item["enantiomer_index"])
        print("  {:2d}. [{}] {}{}".format(item["index"], tag, item["description"], note))
    _print_matched_complex_cards(args.geometry, ligands, bidentate)
    return 0


def command_serve(args):
    return serve(host=args.host, port=args.port, limit=args.limit)


def command_bench(args):
    import time

    from .rings import cycloalkanes
    from .trees import alkanes, alkenes

    columns = ("烷烃", "单烯烃", "环烷烃")
    header = pad("碳数", 6) + "".join(
        pad(name, 10) + pad("耗时", 9) for name in columns
    )
    print(header)
    print("-" * display_width(header))
    for n in range(args.start, args.max + 1):
        row = pad("C{}".format(n), 6)
        for function in (alkanes, alkenes, cycloalkanes):
            started = time.time()
            count = len(function(n))
            elapsed = "{:.2f}s".format(time.time() - started)
            row += pad(str(count), 10) + pad(elapsed, 9)
        print(row)
    return 0


GALLERY_TEMPLATE = """<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<title>{title} 的构造异构体</title>
<style>
  body {{ margin: 0; padding: 28px; background: #f8fafc; color: #0f172a;
         font-family: -apple-system, "Segoe UI", "Microsoft YaHei", Helvetica, Arial, sans-serif; }}
  h1 {{ font-size: 20px; margin: 0 0 4px; }}
  p.lead {{ margin: 0 0 22px; color: #475569; font-size: 14px; }}
  .grid {{ display: grid; gap: 14px;
           grid-template-columns: repeat(auto-fill, minmax(230px, 1fr)); }}
  figure {{ margin: 0; padding: 12px; background: #fff; border: 1px solid #e2e8f0;
            border-radius: 10px; text-align: center; }}
  figure svg {{ max-width: 100%; height: auto; }}
  figcaption {{ font-size: 12px; line-height: 1.7; color: #334155; margin-bottom: 8px;
                min-height: 62px; text-align: left; }}
  figcaption code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 4px; }}
  figcaption span {{ color: #64748b; }}
</style>
</head>
<body>
<h1>{title} 的构造异构体</h1>
<p class="lead">本页展示 {count} 个（总计 {total} 个）。图形为键线式碳骨架：
碳原子隐含在键端，键落在 60° 晶格上，键角是 60° 的整数倍。</p>
<div class="grid">
{cards}
</div>
</body>
</html>
"""


def _int_between(low, high=None):
    """argparse 的 ``type``：限定范围的整数，越界时给出中文说明。"""
    def convert(text):
        try:
            value = int(text)
        except ValueError:
            raise argparse.ArgumentTypeError("应为整数，收到 {!r}".format(text))
        if value < low or (high is not None and value > high):
            raise argparse.ArgumentTypeError(
                "应不小于 {}".format(low) if high is None
                else "应在 {} 到 {} 之间".format(low, high))
        return value
    return convert


def build_parser():
    parser = argparse.ArgumentParser(
        prog="isomer",
        description="有机构造异构体枚举器（烷烃 / 单烯烃 / 环烷烃 / 炔烃 / 二烯烃 / 环烯烃 / 双环烷烃，含 R/S 与 Z/E 立体化学）",
    )
    parser.add_argument("--version", action="version", version="isomer " + __version__)
    sub = parser.add_subparsers(dest="command")

    def add_common(sp):
        sp.add_argument("formula", help="分子式，例如 C6H14、C6H12")
        sp.add_argument(
            "--kind",
            choices=(
                "all", ALKANE, ALKENE, ALKYNE, DIENE,
                CYCLOALKANE, CYCLOALKENE, BICYCLIC,
            ),
            default="all",
            help="只看某一类（默认 all）",
        )
        sp.add_argument(
            "--limit",
            type=int,
            default=SUPPORTED_MAX_CARBONS,
            help="允许的最大碳原子数（默认 {}）".format(SUPPORTED_MAX_CARBONS),
        )
        sp.add_argument(
            "--max-render",
            type=_int_between(1),
            default=60,
            help="最多显示/渲染多少个（默认 60，计数不受影响）",
        )

    sp = sub.add_parser("list", help="列出异构体（表格或 JSON）")
    add_common(sp)
    sp.add_argument("--json", action="store_true", help="以 JSON 输出全部结果")
    sp.add_argument(
        "--stereo", action="store_true",
        help="把每个立体异构体分别列出（Z/E 反射画法、R/S 楔形/散列键）",
    )
    sp.set_defaults(func=command_list)

    sp = sub.add_parser("count", help="只统计各类异构体数量")
    add_common(sp)
    sp.set_defaults(func=command_count)

    sp = sub.add_parser("svg", help="渲染成 SVG 文件或 HTML 画廊")
    add_common(sp)
    sp.add_argument("--out", metavar="DIR", help="把每个异构体写成单独的 .svg")
    sp.add_argument("--gallery", metavar="FILE", help="写成一个 HTML 画廊页面")
    sp.add_argument(
        "--show-hydrogens", action="store_true", help="在碳上标出氢数标签（默认键线式）"
    )
    sp.add_argument(
        "--show-rs", action="store_true",
        help="在手性中心旁标注 R/S（低优先配体按骨架式约定视为朝向纸面后方）",
    )
    sp.add_argument(
        "--show-ze", action="store_true",
        help="在顺反双键旁标注 Z/E（两端高优先取代基同侧为 Z）",
    )
    sp.set_defaults(func=command_svg)

    sp = sub.add_parser("data", help="查看内置化合物物性与谱图数据")
    sp.add_argument("--formula", metavar="F", help="只看某个分子式")
    sp.add_argument("--smiles", metavar="S", help="查看某一个化合物详情")
    sp.add_argument("--svg", metavar="DIR", help="把谱图 SVG 写进目录")
    sp.set_defaults(func=command_data)

    sp = sub.add_parser(
        "complex", help="配合物立体异构体枚举（几何异构 + 光学异构）")
    sp.add_argument(
        "geometry", nargs="?",
        choices=GEOMETRY_ORDER, metavar="构型",
        help="配位几何构型，省略时列出全部构型")
    sp.add_argument(
        "ligands", nargs="?",
        help='单齿配体，形如 "NH3:4,Cl:2"（逗号分隔 名称:个数，省略个数按 1）')
    sp.add_argument(
        "--bidentate", metavar="LIST",
        help='双齿螯合配体（占两个相邻配位点），形如 "en:2"')
    sp.add_argument("--json", action="store_true", help="以 JSON 输出全部结果")
    sp.add_argument("--svg", metavar="DIR", help="把每个异构体画成 SVG 写进目录")
    sp.add_argument(
        "--data", action="store_true",
        help="列出全部配合物数据卡片（Landolt-Börnstein II/27A 摘录，含章节号与 DOI）")
    sp.set_defaults(func=command_complex)

    sp = sub.add_parser("serve", help="启动本地网页界面")
    sp.add_argument("--host", default="127.0.0.1")
    sp.add_argument("--port", type=_int_between(0, 65535), default=8000)
    sp.add_argument(
        "--limit",
        type=int,
        default=WEB_MAX_CARBONS,
        help="网页端最大碳原子数（默认 {}；C12H24 已有 5513 个异构体，"
        "再大浏览器渲染会卡）".format(WEB_MAX_CARBONS),
    )
    sp.set_defaults(func=command_serve)

    sp = sub.add_parser("bench", help="输出各碳数的枚举耗时基准")
    sp.add_argument("--start", type=int, default=1)
    sp.add_argument("--max", type=int, default=12)
    sp.set_defaults(func=command_bench)
    return parser


def main(argv=None):
    _use_utf8_stdout()
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "command", None):
        parser.print_help()
        return 0
    try:
        return args.func(args)
    except FormulaError as error:
        print("输入有误：{}".format(error), file=sys.stderr)
        return 2
    except ComplexError as error:
        print("配合物输入有误：{}".format(error), file=sys.stderr)
        return 2
    except OSError as error:
        print("文件读写失败：{}".format(error), file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("\n已中断", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
