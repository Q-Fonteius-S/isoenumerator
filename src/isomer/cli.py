"""命令行入口。

用法示例::

    py -m isomer list C6H14
    py -m isomer list C6H12 --kind cycloalkane
    py -m isomer count C10H22
    py -m isomer svg C6H14 --gallery examples/gallery.html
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
from . import svg as svg_module
from .descriptors import describe
from .enumerate import (
    ALKANE,
    ALKENE,
    CYCLOALKANE,
    KIND_LABEL,
    SUPPORTED_MAX_CARBONS,
    enumerate_isomers,
)
from .formula import FormulaError
from .server import WEB_MAX_CARBONS, serve
from .smiles import to_smiles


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


def _print_table(isomers, title):
    if not isomers:
        print(title)
        print("没有符合条件的异构体。")
        return
    headers = ("#", "SMILES", "最长链", "支化点", "环", "双键", "碳类型")
    rows = []
    for index, isomer in enumerate(isomers, 1):
        info = describe(isomer.skeleton)
        types = " ".join(
            "{}×{}".format(name, value) for name, value in info["carbon_types"].items()
        )
        rows.append(
            (
                str(index),
                to_smiles(isomer.skeleton),
                str(info["longest_chain"]),
                str(info["branch_points"]),
                str(info["ring_size"]) if info["ring_size"] else "-",
                ("端烯" if info["terminal_double_bond"] else "内烯")
                if info["double_bond"]
                else "-",
                types,
            )
        )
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
                **describe(iso.skeleton)
            )
            for index, iso in enumerate(chosen, 1)
        ]
        print(json.dumps({"formula": str(isomer_set.formula), "isomers": payload},
                         ensure_ascii=False, indent=2))
        return 0
    title = _table_title(isomer_set, args.kind)
    if len(chosen) > args.max_render:
        _print_table(chosen[: args.max_render], title)
        print(
            "\n（仅显示前 {} 个，共 {} 个；用 --max-render 调整或 --json 导出全部）".format(
                args.max_render, len(chosen)
            )
        )
        return 0
    _print_table(chosen, title)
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
    show_hydrogens = not args.no_hydrogens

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
                    svg_module.render(isomer.skeleton, show_hydrogens),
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
                handle.write(svg_module.render(isomer.skeleton, show_hydrogens))
        print("已写出 {} 个 SVG 到 {}".format(len(chosen), directory))
        return 0

    for index, isomer in enumerate(chosen, 1):
        print("--- #{} {} ---".format(index, to_smiles(isomer.skeleton)))
        print(svg_module.render(isomer.skeleton, show_hydrogens))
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
<p class="lead">本页展示 {count} 个（总计 {total} 个）。图形为碳骨架拓扑图，
标出的 H 数由碳的四价规则推出。</p>
<div class="grid">
{cards}
</div>
</body>
</html>
"""


def build_parser():
    parser = argparse.ArgumentParser(
        prog="isomer",
        description="有机构造异构体枚举器（烷烃 / 单烯烃 / 环烷烃）",
    )
    parser.add_argument("--version", action="version", version="isomer " + __version__)
    sub = parser.add_subparsers(dest="command")

    def add_common(sp):
        sp.add_argument("formula", help="分子式，例如 C6H14、C6H12")
        sp.add_argument(
            "--kind",
            choices=("all", ALKANE, ALKENE, CYCLOALKANE),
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
            type=int,
            default=60,
            help="最多显示/渲染多少个（默认 60，计数不受影响）",
        )

    sp = sub.add_parser("list", help="列出异构体（表格或 JSON）")
    add_common(sp)
    sp.add_argument("--json", action="store_true", help="以 JSON 输出全部结果")
    sp.set_defaults(func=command_list)

    sp = sub.add_parser("count", help="只统计各类异构体数量")
    add_common(sp)
    sp.set_defaults(func=command_count)

    sp = sub.add_parser("svg", help="渲染成 SVG 文件或 HTML 画廊")
    add_common(sp)
    sp.add_argument("--out", metavar="DIR", help="把每个异构体写成单独的 .svg")
    sp.add_argument("--gallery", metavar="FILE", help="写成一个 HTML 画廊页面")
    sp.add_argument("--no-hydrogens", action="store_true", help="只画碳原子圆点，不标氢")
    sp.set_defaults(func=command_svg)

    sp = sub.add_parser("serve", help="启动本地网页界面")
    sp.add_argument("--host", default="127.0.0.1")
    sp.add_argument("--port", type=int, default=8000)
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
    except KeyboardInterrupt:
        print("\n已中断", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
