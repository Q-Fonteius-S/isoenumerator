# -*- coding: utf-8 -*-
"""配合物立体异构体枚举：几何异构 + 光学异构（手性）。

课程知识落点：把配体排布建模为"在配位多面体顶点上的染色 + 双齿螯合对
（domino）"。多面体的**正当旋转群 R** 用于去重——旋转等价的两个排布是
同一个几何异构体；一个排布若与其镜像在旋转下不等价，就是**手性**的
（一对对映体）。判定用**全对称群 F**（含非正当操作）：若存在 g ∈ F\\R
使 g·排布 与 排布 旋转等价，则非手性；否则手性。R 是 F 的指数 2 正规
子群，所以"手性"对整个旋转轨道是良定义的。

各构型（顶点置换形式）：
  四面体 Td：R = A4(12) / F = S4(24)
  平面正方形 D4h：R = D4(8) / F = D4(8)——分子平面镜面在顶点上是恒等
    置换，故任何排布都与其镜像重合，永不手性（与教材结论一致）
  三角双锥 D3h：R = D3(6) / F = D3×C2(12)（轴向交换 = σh）
  四方锥 C4v：R = C4(4) / F = C4v(8)
  八面体 Oh：R = O(24) / F = Oh(48)
  三棱柱 D3h：R = D3(6) / F = D3×C2(12)（上下三角交换 = σh）

双齿螯合配体占两个**可螯合位置对**（各构型自定，见 CHELATE_PAIRS），
旋转/对称操作保持该位置对集合不变（构造时断言）。
"""

from itertools import permutations

GEOMETRY_ORDER = (
    "tetrahedral",
    "square_planar",
    "trigonal_bipyramidal",
    "square_pyramidal",
    "octahedral",
    "trigonal_prismatic",
)


def _compose(p, q):
    """置换复合 p∘q：先 q 后 p。"""
    return tuple(p[q[i]] for i in range(len(p)))


def _inverse(p):
    inv = [0] * len(p)
    for i, j in enumerate(p):
        inv[j] = i
    return tuple(inv)


def _closure(generators, n):
    """由生成元作闭包得到整个群（生成元数量小，BFS 复合即可）。"""
    identity = tuple(range(n))
    seen = {identity}
    frontier = [identity]
    for g in frontier:
        for h in generators:
            c = _compose(h, g)
            if c not in seen:
                seen.add(c)
                frontier.append(c)
    return tuple(sorted(frontier))


# ---- 各构型定义 ----------------------------------------------------------
#
# 顶点编号约定（与渲染模块一致）：
#   三角双锥: 0/1 轴向, 2/3/4 赤道
#   四方锥:   0 顶点(轴向), 1/2/3/4 底面正方形
#   八面体:   0/1 = ±x, 2/3 = ±y, 4/5 = ±z
#   三棱柱:   0/1/2 上三角, 3/4/5 下三角（3 在 0 正下方）
#   四面体:   0/1/2/3 任意四个顶点
#   平面正方形: 0/1/2/3 依边序

def _build(name_zh, n, rot_gens, extra_gens, chelate_pairs, position_names):
    rot = _closure(rot_gens, n)
    full = _closure(rot_gens + extra_gens, n)
    rot_set = set(rot)
    assert len(full) >= len(rot) and rot_set.issubset(full), name_zh
    pair_set = {frozenset(p) for p in chelate_pairs}
    assert len(pair_set) == len(chelate_pairs), name_zh + " 螯合对重复"
    for g in full:
        for p in chelate_pairs:
            assert frozenset(g[i] for i in p) in pair_set, (
                name_zh + " 对称群不保持螯合位置对")
    improper = tuple(g for g in full if g not in rot_set)
    return {
        "name_zh": name_zh,
        "n": n,
        "rotations": rot,
        "full": full,
        "improper": improper,
        "chelate_pairs": tuple(frozenset(p) for p in chelate_pairs),
        "position_names": tuple(position_names),
    }


GEOMETRIES = {
    "tetrahedral": _build(
        "四面体", 4,
        [(1, 2, 0, 3), (1, 0, 3, 2)],      # 3-循环生成 A4
        [(1, 0, 2, 3)],                    # 一个镜面 → S4 = Td
        [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
        ("顶点1", "顶点2", "顶点3", "顶点4")),
    "square_planar": _build(
        "平面正方形", 4,
        [(1, 2, 3, 0), (0, 3, 2, 1)],      # C4 + 对角镜面(顶点上) → D4
        [],                                # 分子平面镜面在顶点上是恒等
        [(0, 1), (1, 2), (2, 3), (3, 0)],
        ("位置1", "位置2", "位置3", "位置4")),
    "trigonal_bipyramidal": _build(
        "三角双锥", 5,
        [(0, 1, 3, 4, 2), (1, 0, 2, 4, 3)],  # C3 + C2' → D3
        [(1, 0, 2, 3, 4)],                   # σh（轴向互换）→ D3h
        [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)],
        ("上方(轴向)", "下方(轴向)", "赤道1", "赤道2", "赤道3")),
    "square_pyramidal": _build(
        "四方锥", 5,
        [(0, 2, 3, 4, 1)],                   # 底面 C4
        [(0, 1, 4, 3, 2)],                   # σv → C4v
        [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1)],
        ("顶点(轴向)", "底面1", "底面2", "底面3", "底面4")),
    "octahedral": _build(
        "八面体", 6,
        [(2, 3, 1, 0, 4, 5),               # C4z
         (0, 1, 4, 5, 3, 2),               # C4x
         (2, 3, 4, 5, 0, 1)],              # C3(体对角线) → 三者生成 O
        [(1, 0, 3, 2, 5, 4)],              # 反演中心 → Oh
        [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3),
         (1, 4), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5)],
        ("前", "后", "左", "右", "上", "下")),   # 0/1=±x, 2/3=±y, 4/5=±z
    "trigonal_prismatic": _build(
        "三棱柱", 6,
        [(1, 2, 0, 4, 5, 3),               # C3
         (4, 3, 5, 1, 0, 2)],              # C2' → D3
        [(3, 4, 5, 0, 1, 2)],              # σh（上下三角互换）→ D3h
        [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
         (0, 3), (1, 4), (2, 5)],
        ("上三角1", "上三角2", "上三角3", "下三角1", "下三角2", "下三角3")),
}

assert len(GEOMETRIES["tetrahedral"]["rotations"]) == 12
assert len(GEOMETRIES["tetrahedral"]["full"]) == 24
assert len(GEOMETRIES["square_planar"]["rotations"]) == 8
assert len(GEOMETRIES["square_planar"]["full"]) == 8
assert len(GEOMETRIES["trigonal_bipyramidal"]["rotations"]) == 6
assert len(GEOMETRIES["trigonal_bipyramidal"]["full"]) == 12
assert len(GEOMETRIES["square_pyramidal"]["rotations"]) == 4
assert len(GEOMETRIES["square_pyramidal"]["full"]) == 8
assert len(GEOMETRIES["octahedral"]["rotations"]) == 24
assert len(GEOMETRIES["octahedral"]["full"]) == 48
assert len(GEOMETRIES["trigonal_prismatic"]["rotations"]) == 6
assert len(GEOMETRIES["trigonal_prismatic"]["full"]) == 12


class ComplexError(ValueError):
    """配合物输入不合法（化学上给出解释）。"""


def parse_ligand_counts(text):
    """把 "NH3:4,Cl:2" 解析成 {名称: 个数}，省略个数时按 1 计；空输入得空表。"""
    if not text:
        return {}
    result = {}
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if ":" in part:
            name, count = part.rsplit(":", 1)
        else:
            name, count = part, "1"
        name = name.strip()
        if not name:
            raise ComplexError("配体名称不能为空：{}".format(part))
        try:
            count = int(count)
        except ValueError:
            raise ComplexError("配体数量应为整数：{}".format(part))
        if count < 1:
            raise ComplexError("配体数量应为正整数：{}".format(part))
        result[name] = result.get(name, 0) + count
    return result


def check_occupancy(geometry, ligands, bidentate=None):
    """校验配体占据的顶点数是否等于配位数，返回 (总顶点, 占据数)。"""
    geo = GEOMETRIES[geometry]
    bidentate = bidentate or {}
    if not ligands and not bidentate:
        raise ComplexError("至少要给出一种配体")
    for label, count in {**ligands, **bidentate}.items():
        if not label or not isinstance(label, str):
            raise ComplexError("配体名不能为空")
        if not isinstance(count, int) or count < 1:
            raise ComplexError("配体 %s 的数目必须是正整数" % label)
    if any(l in bidentate for l in ligands):
        raise ComplexError("同一配体不能既是单齿又是双齿")
    occupied = sum(ligands.values()) + 2 * sum(bidentate.values())
    if occupied != geo["n"]:
        raise ComplexError(
            "配体共占 %d 个配位点，但%s有 %d 个顶点（双齿配体占 2 个）"
            % (occupied, geo["name_zh"], geo["n"]))
    return geo["n"], occupied


# ---- 候选排布生成 --------------------------------------------------------
#
# 排布 = (sorted((frozenset(螯合对), 类型)), 单齿颜色元组)。单齿颜色元组
# 按顶点编号 0..n-1 排列。

def _matchings(pairs, k):
    """从可螯合位置对中选 k 个两两不交的位置对（回溯）。"""
    if k == 0:
        yield []
        return
    for i, p in enumerate(pairs):
        rest = [q for q in pairs[i + 1:] if not (q & p)]
        for m in _matchings(rest, k - 1):
            yield [p] + m


def _distinct_tuples(multiset):
    """多重集的全部不同排列（去重靠 set；排序保证跨进程确定性——
    set 的迭代顺序依赖哈希随机化，直接遍历会让"首个代表排布"每次
    进程都不同，进而输出顺序漂移）。"""
    return sorted(set(permutations(multiset)))


def _candidates(geometry, ligands, bidentate):
    geo = GEOMETRIES[geometry]
    n = geo["n"]
    bi_list = [label for label, count in bidentate.items() for _ in range(count)]
    k = len(bi_list)
    if k > 0 and k > n // 2:
        raise ComplexError(
            "%d 个双齿配体需要 %d 个顶点，但%s只有 %d 个"
            % (k, 2 * k, geo["name_zh"], n))
    mono_list = [label for label, count in ligands.items() for _ in range(count)]
    for matching in _matchings(geo["chelate_pairs"], k):
        used = set().union(*matching) if matching else set()
        free = [v for v in range(n) if v not in used]
        for bi_types in _distinct_tuples(bi_list):
            pairs_part = tuple(sorted(
                (tuple(sorted(p)), t) for p, t in zip(matching, bi_types)))
            for mono_colors in _distinct_tuples(mono_list):
                # 单齿颜色元组固定长度 n：被螯合占用的顶点放占位符（旋转保持
                # 占用顶点集合不变，占位符位置始终对齐）
                full_mono = [""] * n
                for v, label in zip(free, mono_colors):
                    full_mono[v] = label
                yield pairs_part, tuple(full_mono)


def _apply(rot, rot_inv, arr):
    pairs, mono = arr
    new_pairs = tuple(sorted(
        (tuple(sorted(rot[i] for i in p)), t) for p, t in pairs))
    new_mono = tuple(mono[rot_inv[v]] for v in range(len(mono)))
    return new_pairs, new_mono


def _canonical(geometry, arr):
    geo = GEOMETRIES[geometry]
    best = None
    for r in geo["rotations"]:
        inv = _inverse(r)
        cand = _apply(r, inv, arr)
        if best is None or cand < best:
            best = cand
    return best


def enumerate_complexes(geometry, ligands, bidentate=None):
    """枚举几何异构体并判定手性。

    ligands: {label: count} 单齿配体；bidentate: {label: count} 双齿配体。
    返回 {"geometry", "geometry_zh", "isomers": [{arrangement, chiral,
    description, enantiomer_index}]}；arrangement 为 (螯合对元组, 单齿颜色
    元组)。chiral_pairs 为对映体对数；chemical_isomers 把每个对映体对计为
    一个异构体（与教材计数口径一致）。
    """
    if geometry not in GEOMETRIES:
        raise ComplexError("未知构型 %s，可选：%s" % (
            geometry, "、".join(GEOMETRY_ORDER)))
    bidentate = bidentate or {}
    check_occupancy(geometry, ligands, bidentate)
    geo = GEOMETRIES[geometry]
    isomers = []
    seen = {}
    mirrors = {}
    for arr in _candidates(geometry, ligands, bidentate):
        can = _canonical(geometry, arr)
        if can in seen:
            continue
        # 手性：不存在非正当操作 g 使 g·排布 与排布旋转等价。
        # 注意 improper 为空（如平面正方形，F=R）时任何排布都非手性。
        improper = geo["improper"]
        chiral = bool(improper) and all(
            _canonical(geometry, _apply(g, _inverse(g), arr)) != can
            for g in improper)
        item = {"arrangement": arr, "canonical": can, "chiral": chiral,
                "description": describe(geometry, arr)}
        isomers.append(item)
        seen[can] = item
        # R 是 F 的指数 2 子群，任意非正当操作给出的镜像轨道相同
        if improper:
            g0 = improper[0]
            mirrors[can] = _canonical(
                geometry, _apply(g0, _inverse(g0), arr))
    isomers.sort(key=lambda item: (not item["chiral"], item["description"]))
    for index, item in enumerate(isomers, 1):
        item["index"] = index
    for item in isomers:
        if item["chiral"]:
            partner = seen.get(mirrors[item["canonical"]])
            item["enantiomer_index"] = partner["index"]
        else:
            item["enantiomer_index"] = None
    chiral_count = sum(1 for item in isomers if item["chiral"])
    chiral_pairs = chiral_count // 2
    return {
        "geometry": geometry,
        "geometry_zh": geo["name_zh"],
        "ligands": dict(ligands),
        "bidentate": dict(bidentate),
        "isomers": isomers,
        "geometric_isomers": len(isomers),
        "chiral_pairs": chiral_pairs,
        "chemical_isomers": len(isomers) - chiral_pairs,
    }


def describe(geometry, arr):
    """把排布写成"配体：位置列表"的中文描述。"""
    geo = GEOMETRIES[geometry]
    names = geo["position_names"]
    pairs, mono = arr
    by_type = {}
    for v, label in enumerate(mono):
        if label:
            by_type.setdefault(label, []).append(names[v])
    for (a, b), t in pairs:
        by_type.setdefault(t, []).append(
            "%s–%s（螯合）" % (names[a], names[b]))
    return "；".join(
        "%s：%s" % (t, "、".join(by_type[t])) for t in sorted(by_type))
