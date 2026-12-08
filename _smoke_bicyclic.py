import random
import sys

sys.path.insert(0, "src")
from isomer.graph import Skeleton
from isomer.canonical import canonical


def B(edges):
    return [(u, v, 1) for u, v in edges]


def relabel(skel, perm):
    return Skeleton(skel.n, [(perm[u], perm[v], o) for u, v, o in skel.bonds])


def check(name, bonds, n):
    s = Skeleton(n, bonds)
    key = canonical(s)
    print("{} -> {:.70}{}".format(name, key, "..." if len(key) > 70 else ""))
    for _ in range(20):
        perm = list(range(n))
        random.shuffle(perm)
        assert canonical(relabel(s, perm)) == key, (name, perm)
    print("   relabel OK")
    return key


keys = {}
keys["bicyclo[1.1.0]butane"] = check(
    "bicyclo[1.1.0]butane", B([(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]), 4)
keys["spiro[3.3]heptane"] = check(
    "spiro[3.3]heptane",
    B([(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (4, 5), (5, 6), (6, 0)]), 7)
keys["bicyclo[2.2.1]heptane"] = check(
    "bicyclo[2.2.1]heptane",
    B([(0, 2), (2, 3), (3, 1), (0, 4), (4, 5), (5, 1), (0, 6), (6, 1)]), 7)
keys["dumbbell 4+4"] = check(
    "dumbbell 4+4",
    B([(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
       (0, 4)]), 8)
keys["decalin"] = check(
    "decalin C10",
    B([(0, 2), (2, 3), (3, 4), (4, 5), (5, 1),
       (0, 6), (6, 7), (7, 8), (8, 9), (9, 1), (0, 1)]), 10)
keys["bicyclo[2.2.2]octane"] = check(
    "bicyclo[2.2.2]octane",
    B([(0, 2), (2, 3), (3, 1), (0, 4), (4, 5), (5, 1), (0, 6), (6, 7),
       (7, 1)]), 8)

assert len(set(keys.values())) == len(keys), "distinct structures must differ"
print("all six structures pairwise distinct OK")

# 环烯烃：双键位置不同必须区分（旧格式会误判同构）
a = Skeleton(5, [(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 0, 1), (1, 4, 1)])
b = Skeleton(5, [(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 0, 1), (2, 4, 1)])
ka, kb = canonical(a), canonical(b)
print("A (methyl on =C):", ka)
print("B (methyl on -C):", kb)
assert ka != kb
print("ring double bond position OK")

# 8 字形：甲基挂哪个环无差别（Z2 交换两环）
s = Skeleton(8, B([(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (4, 5), (5, 6),
                   (6, 0), (1, 7)]))
t = Skeleton(8, B([(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (4, 5), (5, 6),
                   (6, 0), (4, 7)]))
assert canonical(s) == canonical(t)
print("spiro ring-swap OK")

# 哑铃型：两环大小不同 + 桥反转 + 环互换
u = Skeleton(7, B([(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 6), (6, 3),
                   (0, 3)]))
v = Skeleton(7, B([(3, 4), (4, 5), (5, 6), (6, 3), (0, 1), (1, 2), (2, 0),
                   (3, 0)]))
assert canonical(u) == canonical(v)
print("dumbbell swap OK")

# 哑铃型 L=1：两个三元环 + 单碳桥（1,1'-联环丙烷），换根 + 两环互换都不变
u = Skeleton(7, B([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 5), (5, 6),
                  (6, 4)]))
ukey = canonical(u)
v = Skeleton(7, B([(4, 5), (5, 6), (6, 4), (3, 4), (0, 3), (0, 1), (1, 2),
                  (2, 0)]))
assert canonical(v) == ukey
for _ in range(10):
    perm = list(range(7))
    random.shuffle(perm)
    assert canonical(relabel(u, perm)) == ukey
print("dumbbell L=1 swap+relabel OK")

# 哑铃型 L=2：三元环 + 四元环 + 双碳桥
u = Skeleton(8, B([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 5), (5, 6),
                  (6, 7), (7, 5)]))
ukey = canonical(u)
for _ in range(10):
    perm = list(range(8))
    random.shuffle(perm)
    assert canonical(relabel(u, perm)) == ukey
print("dumbbell L=2 relabel OK")

# 桥接位置必须区分：四元环 + 桥 + 三元环，甲基在附着点邻位 vs 间位
def methyl_at(pos):
    return Skeleton(8, B([(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (4, 5),
                          (5, 6), (6, 4), (pos, 7)]))
assert canonical(methyl_at(1)) != canonical(methyl_at(2))
print("dumbbell bridge-position (ortho vs meta) OK")

# 穿附着点翻转：甲基在 v1 与 v3 同构（镜像位置）
assert canonical(methyl_at(1)) == canonical(methyl_at(3))
print("dumbbell reflection symmetry OK")

# θ 图：三条路径不对称（bicyclo[3.2.1]octane，路径长度 4、3、2）
w = Skeleton(8, B([(0, 2), (2, 3), (3, 4), (4, 1), (0, 5), (5, 6), (6, 1),
                   (0, 7), (7, 1)]))
wkey = canonical(w)
for _ in range(10):
    perm = list(range(8))
    random.shuffle(perm)
    assert canonical(relabel(w, perm)) == wkey
print("theta asymmetric relabel OK")

# 含三键的树
y = Skeleton(3, [(0, 1, 3), (1, 2, 1)])
print("propyne:", canonical(y))

print("ALL SMOKE TESTS PASSED")
