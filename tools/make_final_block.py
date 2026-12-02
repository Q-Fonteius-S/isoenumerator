"""最终块：块文件 + (2,2,3) 七基座方案 + (2,3,3) 日志基座合并 + (3,4,4) 补搜。

规则：
* 以 star_bases_block.txt 为底（原始完整运行，attach 语义正确）；
* (2,2,3) 用中期块的七基座方案（含 3 个 v_x 基座）；
* (2,3,3) 用原始日志 5 基座 + run3A2 的 3 个 VX√3 基座；
* (3,4,4) 用块内基座 + search_344_out.txt 里的补搜基座；
* 对"有真实失败骨架"的模式做贪心去重：每个基座必须覆盖 ≥1 个骨架，
  零覆盖的种子基座剔除（休眠模式除外——它们根本没有失败骨架，基座
  按文档保留）。
* 输出前对每个非休眠模式做全量覆盖验收（真实 _attach_pendants）。
"""
import ast
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import star_search
from star_search import (
    attach_with_base,
    _coords_from_base,
    _format_base,
    _log_state,
)

HERE = Path(__file__).resolve().parent
KEY_223 = (2, 2, 3)
KEY_233 = (2, 3, 3)
KEY_344 = (3, 4, 4)


def parse_block(path):
    raw = Path(path).read_text(encoding="utf-8").strip()
    return ast.literal_eval("{" + raw + "}")


def bases_of(value):
    if (
        isinstance(value, tuple)
        and len(value) in (3, 4)
        and isinstance(value[0], tuple)
        and all(
            isinstance(p, tuple) and len(p) == 2
            and isinstance(p[0], (int, float))
            for p in value[0]
        )
    ):
        return (value,)
    return tuple(value)


SQ3_2 = math.sqrt(3.0) / 2.0
VX_EXACT = {1.0: 1.0, 2.0: 2.0}


def _nearest_vx(vx):
    candidates = {
        1.0: 1.0,
        math.sqrt(3.0): math.sqrt(3.0),
        2.0: 2.0,
        math.sqrt(7.0): math.sqrt(7.0),
    }
    return min(candidates, key=lambda c: abs(c - vx))


def _exact_lattice(p):
    """把（可能被 3 位小数舍入过的）晶格点反推回精确晶格坐标。"""
    x, y = p
    b = round(y / SQ3_2)
    a = round(x - b / 2.0)
    return (a + b / 2.0, b * SQ3_2)


def _exact_base(base):
    """基座三边用精确晶格点；可选第 4 元 v 用精确桥头距（√3/2/√7）。"""
    sides = tuple(tuple(_exact_lattice(p) for p in side) for side in base[:3])
    if len(base) == 4:
        vx = _nearest_vx(base[3][0])
        sides += ((vx, 0.0),)
    return sides


def parse_344_out():
    """从 search_344_out.txt 里提取补搜出的基座。"""
    path = HERE / "search_344_out.txt"
    if not path.exists():
        return []
    found = []
    in_base = False
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip().startswith("SOLVED by "):
            in_base = True
            continue
        if line.strip().startswith("!!!") or line.strip().startswith("try "):
            in_base = False
            continue
        if in_base and line.strip().startswith("base: "):
            raw = line.split("base: ", 1)[1]
            found.append(ast.literal_eval(raw))
    return found


def greedy_cover(key, cases, candidates):
    """贪心：按顺序保留覆盖 ≥1 个剩余骨架的基座，返回 (保留, 剩余)。"""
    kept = []
    remaining = list(cases)
    for base in candidates:
        coords = _coords_from_base(key, base)
        hits = [c for c in remaining if attach_with_base(c, coords)]
        if hits:
            kept.append(base)
            hit_ids = {id(c) for c in hits}
            remaining = [c for c in remaining if id(c) not in hit_ids]
    return kept, remaining


def main():
    block = parse_block(HERE / "star_bases_block.txt")
    interim = parse_block(HERE / "star_bases_block_interim.txt")
    cases = star_search.collect_star_needed()
    log1 = _log_state(HERE / "star_search_new_out.txt")
    log2 = _log_state(HERE / "star_search_run3A2.txt")

    merged = {
        key: tuple(_exact_base(b) for b in bases_of(value))
        for key, value in block.items()
    }
    merged[KEY_223] = tuple(_exact_base(b) for b in bases_of(interim[KEY_223]))

    # (2,3,3)：原始日志 5 基座 + A2 三个 VX√3 基座（含去重）
    cand233 = []
    for coords in log1[KEY_233]["bases"] + log2[KEY_233]["bases"]:
        base = _exact_base(_format_base(KEY_233, coords))
        if base not in cand233:
            cand233.append(base)
    kept233, rem233 = greedy_cover(KEY_233, cases[KEY_233], cand233)
    if rem233:
        print("!!! (2,3,3) 仍有", len(rem233), "个骨架未覆盖", flush=True)
    merged[KEY_233] = tuple(kept233)

    # (3,4,4)：块内基座 + 补搜基座
    cand344 = [
        _exact_base(b) for b in bases_of(block[KEY_344])
    ] + [_exact_base(b) for b in parse_344_out()]
    kept344, rem344 = greedy_cover(KEY_344, cases[KEY_344], cand344)
    if rem344:
        print("!!! (3,4,4) 仍有", len(rem344), "个骨架未覆盖", flush=True)
    merged[KEY_344] = tuple(kept344)

    # 其余模式：块内基座贪心去重（有失败骨架的才去重；休眠模式保留原样）
    for key in sorted(block):
        if key in (KEY_223, KEY_233, KEY_344):
            continue
        if key not in cases or not cases[key]:
            continue
        kept, rem = greedy_cover(
            key, cases[key], [_exact_base(b) for b in bases_of(block[key])],
        )
        if rem:
            print("!!! {} 仍有 {} 个骨架未覆盖".format(key, len(rem)), flush=True)
        merged[key] = tuple(kept)

    # 全量覆盖验收
    print("final coverage check:")
    ok = True
    for key in sorted(cases):
        if not cases[key]:
            continue
        cov = sum(
            1 for c in cases[key]
            if any(attach_with_base(c, _coords_from_base(key, b))
                   for b in merged[key])
        )
        print("  {} {}/{} bases={}".format(key, cov, len(cases[key]), len(merged[key])))
        if cov != len(cases[key]):
            ok = False
    print("all covered:", ok)

    def _round_pair(p):
        return (round(p[0], 12), round(p[1], 12))

    lines = []
    for key in sorted(merged):
        lines.append("    {}: (".format(key))
        for base in merged[key]:
            sides = [
                repr(tuple(_round_pair(p) for p in side))
                for side in base[:3]
            ]
            if len(base) == 4:
                sides.append(repr(_round_pair(base[3])))
            lines.append("        ({}),".format(", ".join(sides)))
        lines.append("    ),")
    out = HERE / "star_bases_block_final.txt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    total = sum(len(v) for v in merged.values())
    print("wrote {} ({} patterns, {} bases)".format(out.name, len(merged), total))


if __name__ == "__main__":
    main()
