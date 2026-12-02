"""定向搜索 (3,4,4) 剩余骨架的星形基座（严格净空，策略链与 main 一致）。"""
import ast
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import star_search
from star_search import (
    attach_with_base,
    _coords_from_base,
    _format_base,
    solve_combo,
)

HERE = Path(__file__).resolve().parent
KEY = (3, 4, 4)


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


def main():
    block = parse_block(HERE / "star_bases_block.txt")
    existing = bases_of(block[KEY])
    cases = star_search.collect_star_needed()[KEY]
    remaining = [
        c for c in cases
        if not any(attach_with_base(c, _coords_from_base(KEY, b)) for b in existing)
    ]
    print("(3,4,4) cases:", len(cases), "remaining:", len(remaining), flush=True)
    strategies = [
        ("STANDARD", {}),
        ("VX sqrt3", dict(v_x=math.sqrt(3.0))),
        ("VX 2", dict(v_x=2.0)),
        ("VX sqrt7", dict(v_x=math.sqrt(7.0))),
    ]
    solved = False
    for label, kwargs in strategies:
        print("try", label, flush=True)
        result, msg, partial = solve_combo(
            KEY, remaining, budget=10_000_000, **kwargs
        )
        if result is not None:
            print("SOLVED by", label, flush=True)
            for coords in result:
                print("    base:", _format_base(KEY, coords), flush=True)
            solved = True
            break
        print("  partial:", len(partial or []), "|", msg, flush=True)
        if partial:
            remaining = [
                c for c in remaining
                if not any(attach_with_base(c, x) for x in partial)
            ]
    if not solved:
        print("!!! (3,4,4) still has", len(remaining), "uncovered", flush=True)


if __name__ == "__main__":
    main()
