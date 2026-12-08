"""把部分基座块合并进 tools/star_bases_block.txt（以现有块为底）。

现有块由原始完整运行生成（除 (2,2,3)/(2,3,3) 外的全部模式已解决）。
部分块由 star_search.py --out xxx.txt "(p1,p2,p3)" ... 生成，覆盖对应模式。
输出可直接粘贴进 layout.py 的 _STAR_BASES。
"""
import ast
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def parse_block(path):
    raw = Path(path).read_text(encoding="utf-8").strip()
    if not raw:
        return {}
    return ast.literal_eval("{" + raw + "}")


def bases_of(value):
    """兼容单基座与多基座两种登记格式，返回基座元组。"""
    if (
        isinstance(value, tuple)
        and value
        and isinstance(value[0], tuple)
        and len(value[0]) in (3, 4)
        and all(isinstance(s, tuple) for s in value[0][:3])
        and (len(value[0]) == 3
             or (isinstance(value[0][3], tuple) and len(value[0][3]) == 2))
    ):
        return value
    return (value,)


def main():
    merged = parse_block(HERE / "star_bases_block.txt")
    for part in sys.argv[1:]:
        data = parse_block(part)
        for key, value in data.items():
            merged[key] = bases_of(value)
    lines = []
    for key in sorted(merged):
        bases = bases_of(merged[key])
        if not bases:
            raise SystemExit("模式 {} 没有任何基座，拒绝生成空条目".format(key))
        lines.append("    {}: (".format(key))
        for base in bases:
            sides = [repr(tuple(tuple(p) for p in side)) for side in base[:3]]
            if len(base) == 4:
                sides.append(repr(base[3]))
            lines.append("        ({}),".format(", ".join(sides)))
        lines.append("    ),")
    out = HERE / "star_bases_block.txt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote {} with {} patterns".format(out, len(merged)))


if __name__ == "__main__":
    main()
