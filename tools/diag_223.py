"""诊断 (2,2,3) 模式剩余 22 个弦式失败骨架：SMILES + 挂链角色需求。"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import star_search
from isomer.layout import _STAR_BASES as SB
from isomer.smiles import to_smiles

cases = star_search.collect_star_needed()[(2, 2, 3)]

bases = [star_search._coords_from_base((2, 2, 3), SB[(2, 2, 3)])]
entry = star_search._log_state(Path(__file__).parent / "star_search_new_out.txt").get(
    (2, 2, 3), {"bases": []}
)
bases.extend(entry["bases"])

remaining = [
    c for c in cases
    if not any(star_search.attach_with_base(c, b) for b in bases)
]
print("remaining:", len(remaining))
for skel, core, alive, paths, _, _ in remaining:
    roles = star_search.pendant_roles_of((skel, core, alive, paths, None, None))
    print(to_smiles(skel), "| needs:", sorted(roles))
