"""中期块：现有 star_bases_block.txt + (2,2,3) 的完整六基座方案。

(2,2,3) = 块内 SB 基座 + out.txt 的 3 个基座 + run3A2 的 3 个 v_x 基座。
(2,3,3) 仍是旧的 6 基座（等 A2 完成后由部分块覆盖）。输出
star_bases_block_interim.txt，粘贴进 layout.py 用于提前跑测试。
"""
import ast
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import star_search

HERE = Path(__file__).resolve().parent
KEY = (2, 2, 3)


def parse_block(path):
    raw = Path(path).read_text(encoding="utf-8").strip()
    return ast.literal_eval("{" + raw + "}")


def format_entry(coords_list):
    bases = tuple(star_search._format_base(KEY, c) for c in coords_list)
    lines = ["    {}: (".format(KEY)]
    for base in bases:
        sides = [repr(tuple(tuple(p) for p in side)) for side in base[:3]]
        if len(base) == 4:
            sides.append(repr(base[3]))
        lines.append("        ({}),".format(", ".join(sides)))
    lines.append("    ),")
    return lines


def main():
    merged = parse_block(HERE / "star_bases_block.txt")
    coords = []
    coords.extend(
        star_search._coords_from_base(KEY, b) for b in merged[KEY]
    )
    coords.extend(
        star_search._log_state(HERE / "star_search_new_out.txt")[KEY]["bases"]
    )
    coords.extend(
        star_search._log_state(HERE / "star_search_run3A2.txt")[KEY]["bases"]
    )
    lines = []
    for key in sorted(merged):
        if key == KEY:
            lines.extend(format_entry(coords))
            continue
        lines.append("    {}: (".format(key))
        for base in merged[key]:
            sides = [repr(tuple(tuple(p) for p in side)) for side in base[:3]]
            if len(base) == 4:
                sides.append(repr(base[3]))
            lines.append("        ({}),".format(", ".join(sides)))
        lines.append("    ),")
    out = HERE / "star_bases_block_interim.txt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote {} ({} patterns, {} bases for (2,2,3))".format(
        out.name, len(merged), len(coords)))


if __name__ == "__main__":
    main()
