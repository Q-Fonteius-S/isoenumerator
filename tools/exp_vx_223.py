"""实验：把 (2,2,3) 的桥头间距 v_x 从 1d 放宽到晶格长度 {√3, 2, √7}d，
看能否覆盖剩下的 6 个硬骨架（三挂链点：left0+roof0+v 或 left0+roof0+right1）。

净空用放宽值 0.32 + 加宽池（与主搜索 RELAXED retry 一致）。每个 v_x 先试
默认顶脊 (0.5, 0.866)，失败再试替代顶脊（apex 实验证明在 v=1 下它们能
覆盖 22 个中的 16 个）。
"""
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import star_search
from isomer.layout import _STAR_BASES as SB
from isomer.smiles import to_smiles

KEY = (2, 2, 3)
ALT_ROOFS = {
    2: [
        [(0.5, star_search.SQ3_2)],
        [(1.5, star_search.SQ3_2)],
        [(1.0, 2 * star_search.SQ3_2)],
        [(0.5, 2 * star_search.SQ3_2)],
    ],
}


def existing_bases():
    bases = [star_search._coords_from_base(KEY, SB[KEY])]
    for log_name in ("star_search_new_out.txt", "star_search_new_out2.txt"):
        entry = star_search._log_state(Path(__file__).parent / log_name).get(KEY)
        if entry:
            bases.extend(entry["bases"])
    return bases


def main():
    print("collecting (2,2,3) cases...", flush=True)
    cases = star_search.collect_star_needed()[KEY]
    bases = existing_bases()
    remaining = [
        c for c in cases
        if not any(star_search.attach_with_base(c, b) for b in bases)
    ]
    print("existing bases:", len(bases), " hard skeletons:", len(remaining), flush=True)
    for skel, core, alive, paths, _, _ in remaining:
        roles = star_search.pendant_roles_of((skel, core, alive, paths, None, None))
        print("  ", to_smiles(skel), "| needs:", sorted(roles), flush=True)

    for vx in (math.sqrt(3.0), 2.0, math.sqrt(7.0)):
        for roof in ALT_ROOFS[2]:
            print(
                "=== v_x = {:.3f}  roof = {}".format(vx, roof), flush=True,
            )
            start = time.time()
            result, msg, partial = star_search.solve_combo(
                KEY, remaining, budget=10_000_000,
                clearance=star_search.RELAX_CLEARANCE, pool=star_search.WIDE_POOL,
                roof=roof, v_x=vx,
            )
            print(
                "    {}  {:.1f}s  {}".format("OK" if result else "FAIL",
                                             time.time() - start, msg),
                flush=True,
            )
            if result:
                for coords in result:
                    print("    base:", star_search._format_base(KEY, coords), flush=True)
                print("!!! SOLUTION FOUND for v_x = {:.3f}".format(vx), flush=True)
                return
    print("no solution across all v_x/roof combos", flush=True)


if __name__ == "__main__":
    main()
