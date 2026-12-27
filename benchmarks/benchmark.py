"""Exact benchmark tables for cspideal-lab (standard library only)."""

import random
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cspideal.model import (  # noqa: E402
    EQ, IMP, NAND, OR, XOR, certificate_degree, forbidden_generator,
    graph_edges, graph_solutions, hilbert, identity_dim, le_points,
    min_identity_degree, monomials, pconst, pmul, polymorphism_count,
    psub, pvar, relation_from_mask, schaefer_classes, solutions,
    unary_points, vanishes_on,
)


def table1_binary_census():
    print("== 1. Census 16 quan he nhi phan: |R| -> bac dong nhat thuc toi thieu")
    cnt = Counter()
    for mask in range(16):
        rel = sorted(relation_from_mask(mask, 2))
        cnt[(len(rel), min_identity_degree(rel, 2))] += 1
    for k in sorted(cnt):
        print(f"   |R|={k[0]} mindeg={k[1]}: {cnt[k]} quan he")
    print("   moi quan he nhi phan deu bijunctive:",
          all("bij" in schaefer_classes(relation_from_mask(m, 2))
              for m in range(16)))


def table2_ternary_census():
    print("== 2. Census 256 quan he tam phan: Schaefer vs bac toi thieu")
    cross = Counter()
    classcnt = Counter()
    for mask in range(256):
        rel = relation_from_mask(mask, 3)
        cls = schaefer_classes(rel)
        for c in cls:
            classcnt[c] += 1
        cross[(bool(cls), min_identity_degree(sorted(rel), 3))] += 1
    print("   so quan he theo lop:", dict(sorted(classcnt.items())))
    for k in sorted(cross, key=str):
        print(f"   tractable={k[0]} mindeg={k[1]}: {cross[k]}")
    hard = sum(v for (t, _), v in cross.items() if not t)
    print(f"   tong kho (khong lop nao): {hard}/256")


def table3_threshold():
    print("== 3. Ho nguong a<=b tren {0..m}^2 (0<=0 dung) va unary {0..m}")
    for m in range(1, 8):
        pts = le_points(m)
        hs = [hilbert(pts, 2, d) for d in range(m + 2)]
        print(f"   m={m} diem={len(pts)} H(d)={hs} "
              f"mindeg={min_identity_degree(pts, 2, m + 2)} "
              f"unary mindeg={min_identity_degree(unary_points(m), 1, m + 2)}")


def table4_graph_hilbert():
    print("== 4. Hilbert bao hoa: (|S|, bac bao hoa) n=3..8, don thuc multilinear")
    for kind in ("path", "cycle", "star", "complete"):
        for name, rel in (("EQ", EQ), ("XOR", XOR), ("OR", OR),
                          ("IMP", IMP), ("NAND", NAND)):
            row = []
            for n in range(3, 9):
                sols = graph_solutions(kind, n, rel)
                if not sols:
                    row.append("(0,-)")
                else:
                    sat = next(d for d in range(n + 1)
                               if hilbert(sols, n, d, True) == len(sols))
                    row.append(f"({len(sols)},{sat})")
            print(f"   {kind:8s} {name:4s} {' '.join(row)}")


def table5_certificates():
    print("== 5. Bac chung chi (generator cam-tuple) vs bac dong nhat thuc")
    for n in (3, 5, 7):
        gens = [forbidden_generator(n, e, XOR)
                for e in graph_edges("cycle", n)]
        print(f"   XOR cycle le n={n}: vo nghiem, f=1 bac 0, "
              f"chung chi bac {certificate_degree(n, gens, pconst(n, 1), 6)}")
    for n in range(2, 9):
        f = psub(pvar(n, 0), pvar(n, n - 1))
        gens = [forbidden_generator(n, e, EQ)
                for e in graph_edges("path", n)]
        direct = [psub(pvar(n, i), pvar(n, i + 1)) for i in range(n - 1)]
        print(f"   EQ path n={n}: f=x1-xn bac 1, chung chi cam-tuple "
              f"{certificate_degree(n, gens, f, 6)}, truc tiep "
              f"{certificate_degree(n, direct, f, 6)}")
    for n in range(2, 8):
        f = pconst(n, 1)
        for i in range(n):
            f = pmul(f, psub(pconst(n, 1), pvar(n, i)))
        gens = [forbidden_generator(n, e, OR)
                for e in graph_edges("path", n)]
        print(f"   OR path n={n}: f=prod(1-xi) bac {n}, chung chi "
              f"{certificate_degree(n, gens, f, 8)}")
    for n in range(2, 9):
        f = pmul(pvar(n, 0), psub(pconst(n, 1), pvar(n, n - 1)))
        gens = [forbidden_generator(n, e, IMP)
                for e in graph_edges("path", n)]
        print(f"   IMP path n={n}: f=x1(1-xn) bac 2, chung chi "
              f"{certificate_degree(n, gens, f, 8)}")


def table6_polymorphisms():
    print("== 6. Polymorphism: so phep toan bao toan quan he")
    nae = frozenset(t for t in product([0, 1], repeat=3)
                    if t not in [(0, 0, 0), (1, 1, 1)])
    one = frozenset(t for t in product([0, 1], repeat=3) if sum(t) == 1)
    for name, rel in (("EQ", EQ), ("XOR", XOR), ("OR", OR),
                      ("NAND", NAND), ("IMP", IMP), ("NAE", nae),
                      ("1-in-3", one)):
        print(f"   {name:6s} lop={sorted(schaefer_classes(rel))} "
              f"poly2={polymorphism_count(rel, 2)}/16 "
              f"poly3={polymorphism_count(rel, 3)}/256")


def table7_pairs():
    print("== 7. Cap ngon ngu nhi phan: lop Schaefer chung cua 120 cap")
    rels = [relation_from_mask(m, 2) for m in range(16)]
    shared = Counter()
    for i in range(16):
        for j in range(i + 1, 16):
            shared[tuple(sorted(schaefer_classes(rels[i])
                                 & schaefer_classes(rels[j])))] += 1
    for k, v in shared.most_common():
        print(f"   {k}: {v} cap")


def table8_random_csp():
    print("== 8. CSP ngau nhien seed: nghiem, H(2), chieu dong nhat thuc bac<=2")
    rng = random.Random(7)
    for n, m, size in [(8, 10, 7), (8, 20, 7), (8, 30, 7),
                       (10, 20, 6), (10, 30, 6), (12, 24, 6)]:
        tot_s = tot_h = tot_i = unsat = 0
        trials = 80
        for _ in range(trials):
            cons = []
            for _ in range(m):
                vs = tuple(rng.sample(range(n), 3))
                rel = frozenset(rng.sample(
                    list(product([0, 1], repeat=3)), size))
                cons.append((vs, rel))
            sols = solutions(n, cons)
            tot_s += len(sols)
            unsat += 1 if not sols else 0
            tot_h += hilbert(sols, n, 2, True)
            tot_i += identity_dim(sols, n, 2, True)
        print(f"   n={n} m={m} |R|={size}: nghiem TB {tot_s/trials:.2f} "
              f"vo nghiem {unsat}/{trials} H(2) TB {tot_h/trials:.2f} "
              f"iddim2 TB {tot_i/trials:.2f}")


def table9_membership_cost():
    print("== 9. Chi phi membership: liet ke 2^n vs ma tran danh gia bac<=2")
    for n in range(4, 13):
        sols = graph_solutions("path", n, OR)
        mons = len(monomials(n, 2, True))
        print(f"   n={n}: liet ke {2**n} gan, |S|={len(sols)}, "
              f"don thuc bac<=2 multilinear {mons}, "
              f"H(2)={hilbert(sols, n, 2, True)}, "
              f"iddim2={identity_dim(sols, n, 2, True)}")


def table10_query_vanishing():
    print("== 10. Truy van membership ngau nhien bac<=2 tren OR path")
    rng = random.Random(11)
    for n in (4, 6, 8):
        sols = graph_solutions("path", n, OR)
        mons = monomials(n, 2, True)
        cnt = 0
        trials = 400
        for _ in range(trials):
            f = {m: Fraction(rng.randint(-2, 2)) for m in mons}
            f = {k: v for k, v in f.items() if v}
            if vanishes_on(f, sols):
                cnt += 1
        print(f"   n={n}: {cnt}/{trials} da thuc ngau nhien triet tieu; "
              f"chieu khong gian dong nhat thuc bac<=2 "
              f"{identity_dim(sols, n, 2, True)}/{len(mons)}")


if __name__ == "__main__":
    t0 = time.time()
    for fn in (table1_binary_census, table2_ternary_census,
               table3_threshold, table4_graph_hilbert,
               table5_certificates, table6_polymorphisms, table7_pairs,
               table8_random_csp, table9_membership_cost,
               table10_query_vanishing):
        fn()
    print(f"tong thoi gian: {time.time() - t0:.1f} giay")
