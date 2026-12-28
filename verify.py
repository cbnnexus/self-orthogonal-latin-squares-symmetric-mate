#!/usr/bin/env python3
"""Independent check of the compact certificates in this repository, written from the definitions of a difference matrix and of
holey orthogonal Latin squares.  It uses check_2solssom.py, the definition-level checker.

  python -I verify.py            (or: python -I -S verify.py)

v = 33   (certificate_33.json):   calls check_33.py, which develops the three-row
  sign-twisted translation certificate into 1,089 7-tuples forming a swap-closed
  OA(1089, 7, 33, 2), checks all 21 projections and swap closure, verifies the raw
  squares and diagonal permutations, applies diagonal relabeling to obtain an idempotent
  2-SOLSSOM(33), compares with squares_33.json and checks the five squares from the
  definition; the file is then also given to check_2solssom.check.
v = 39   (certificate_39.json):   calls check_39.py, which checks the five stored squares
  from the definition, rebuilds the 1,521 7-tuples from the three layers of tables
  (T, R, S, A) over F_3 x F_13, checks all 21 pairs of positions and the closure under
  exchanging positions 0-1, 2-3, 4-5, relabels each square by its diagonal, compares
  with squares_39.json, and refuses damaged squares and every single-entry change of
  the certificate; the file is then also given to check_2solssom.check.
v = 135  (certificate_135.json):  builds the 7 x 135 array D over G = Z_5 x Z_3^3 that the
  claim describes (the zero column, 7 seed columns and their row-swapped images, each
  translated by the 9 vectors (L_r w)_r, w in Z_3^2) and checks
    * (135,7;1) difference matrix: for every pair of rows r < s the 135 differences
      D[r][c] - D[s][c] are the 135 elements of G, each once;
    * the row permutation `swap` (an involution fixing row 6 and pairing the other six)
      maps the set of columns to itself;
    * the nine matrices A, B, C, A+-B, A+-C, B+-C have rank 2 and 9 different images;
    * the five squares developed from D pass check_2solssom.check and equal the
      squares in squares_135.json.
v = 65  (certificate_65.json):  builds the 56 columns (4 seeds, swap, powers of T) over
  Z_4^3 and checks
    * T^7 = I mod 4 and T has 8 orbits of length 7 on Z_4^3 minus H, H = 2 Z_4^3;
    * holey difference matrix: for every pair of rows the 56 differences are the 56
      elements outside H, each once; swap maps the column set to itself;
    * the developed partial squares on the 64 points are 5 holey MOLS of type 8^8
      (holes = cosets of H), checked from the definition, in the pattern A, A^T, B, B^T, S;
    * squares_65.json agrees with them on every cell outside the holes, and each
      coset of H together with the point 64 carries a subsquare of order 9 in all five
      squares (so the order-65 squares are that frame with 2-SOLSSOM(9)s filled in);
    * the full file passes check_2solssom.check.
v = 87   (certificate_87.json):   calls check_87.py, which develops the eleven seed tuples
  into a 2-HSOLSSOM of type 6^13 8^1 (checked both as 7-tuples and as five partial 86x86
  holey squares), fills the holes over F_7 and F_9 with point 86, compares with
  squares_87.json and checks the five squares from the definition; the file is then
  also given to check_2solssom.check.
v = 123  (certificate_123.json):  calls check_123.py, which develops the eight seed tuples
  into a 2-HSOLSSOM of type 8^13 18^1 in orthogonal-array form, checks it from the
  definition, fills the holes, compares with squares_123.json and checks the five
  squares from the definition; the file is then also given to check_2solssom.check.
Exit code 0 only if everything holds.
"""
import itertools
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_2solssom import check as check_2solssom

HERE = os.path.dirname(os.path.abspath(__file__))
FAILS = []


def need(cond, text):
    print(("  ok   " if cond else "  FAIL ") + text)
    if not cond:
        FAILS.append(text)


def load(name):
    with open(os.path.join(HERE, name), "r", encoding="utf-8") as fh:
        return json.load(fh)


# ------------------------------------------------------------------ v = 33
def check_33():
    print("v = 33")
    import check_33 as c33
    sq = os.path.join(HERE, "squares_33.json")
    ce = os.path.join(HERE, "certificate_33.json")
    need(c33.selftest(sq, ce), "self-test of check_33 (positive controls, 12 square controls, 132 digit & 4 param mutations refused)")
    need(c33.run(sq, ce), "order 33: sign-twisted OA(1089, 7, 33, 2) from 3-row certificate, diagonal relabeling, "
                          "comparison with squares_33.json, and the check from the definition")
    filed = load("squares_33.json")
    okf, msg = check_2solssom(filed, 33)
    need(okf, "squares_33.json: " + msg)


# ------------------------------------------------------------------ v = 39
def check_39():
    print("v = 39")
    import check_39 as c39
    sq = os.path.join(HERE, "squares_39.json")
    ce = os.path.join(HERE, "certificate_39.json")
    need(c39.main(["check_39.py", sq, ce]) == 0,
         "order 39: the five squares from the definition, the OA(1521, 7, 39, 2) rebuilt from the three-layer "
         "certificate, diagonal relabeling, comparison with squares_39.json, and all controls of check_39")
    filed = load("squares_39.json")
    okf, msg = check_2solssom(filed, 39)
    need(okf, "squares_39.json: " + msg)
    need(all(filed[n + "T"] == [list(col) for col in zip(*filed[n])] for n in ("A1", "A2")),
         "squares_39.json: the stored A1T and A2T are the transposes of A1 and A2")


# ------------------------------------------------------------------ v = 135
def rank_and_image_f3(M):
    """M: 3x2 matrix over F_3. Return (rank, frozenset of image vectors)."""
    img = set()
    for u0 in range(3):
        for u1 in range(3):
            img.add(tuple((M[i][0] * u0 + M[i][1] * u1) % 3 for i in range(3)))
    rank = {1: 0, 3: 1, 9: 2}[len(img)]
    return rank, frozenset(img)


def check_135():
    print("v = 135")
    cert = load("certificate_135.json")
    swap = cert["swap"]
    L = cert["L_mats"]
    E = cert["E2_Z5"]
    X = cert["X_Z3_3"]
    need(sorted(swap) == list(range(7)) and all(swap[swap[r]] == r for r in range(7))
         and [r for r in range(7) if swap[r] == r] == [6],
         "swap is an involution on the 7 rows fixing only row 6: %s" % swap)
    mods = (5, 3, 3, 3)
    G = list(itertools.product(range(5), range(3), range(3), range(3)))

    def sub(x, y):
        return tuple((a - b) % m for a, b, m in zip(x, y, mods))

    def add(x, y):
        return tuple((a + b) % m for a, b, m in zip(x, y, mods))

    seeds = [tuple((0, 0, 0, 0) for _ in range(7))]
    base = [tuple((E[r][c],) + tuple(X[r][c]) for r in range(7)) for c in range(7)]
    seeds += base
    seeds += [tuple(col[swap[r]] for r in range(7)) for col in base]
    W = []
    for u0 in range(3):
        for u1 in range(3):
            W.append(tuple((0,) + tuple((L[r][i][0] * u0 + L[r][i][1] * u1) % 3 for i in range(3))
                           for r in range(7)))
    cols = [tuple(add(s[r], w[r]) for r in range(7)) for s in seeds for w in W]
    need(len(cols) == 135 and len(set(cols)) == 135, "135 different columns")
    ok = True
    for r in range(7):
        for s in range(r + 1, 7):
            d = [sub(c[r], c[s]) for c in cols]
            if len(set(d)) != 135 or set(d) != set(G):
                ok = False
    need(ok, "(135,7;1) difference matrix over Z_5 x Z_3^3: all 21 row pairs give every element once")
    need(all(c[6] == (0, 0, 0, 0) for c in cols), "row 6 is zero in every column")
    colset = set(cols)
    need(all(tuple(c[swap[r]] for r in range(7)) in colset for c in cols),
         "the row swap maps the column set to itself")
    # structure of the translation matrices
    need(all(all(L[swap[r]][i][j] == (-L[r][i][j]) % 3 for i in range(3) for j in range(2))
             for r in range(7)), "L_swap(r) = -L_r (so row 6 has L = 0)")
    A, B, C = L[0], L[1], L[2]

    def comb(P, Q, sgn):
        return [[(P[i][j] + sgn * Q[i][j]) % 3 for j in range(2)] for i in range(3)]

    nine = [A, B, C, comb(A, B, 1), comb(A, B, -1), comb(A, C, 1), comb(A, C, -1),
            comb(B, C, 1), comb(B, C, -1)]
    ri = [rank_and_image_f3(M) for M in nine]
    need(all(r == 2 for r, _ in ri) and len({im for _, im in ri}) == 9,
         "A, B, C, A+-B, A+-C, B+-C all have rank 2 and nine different images (planes)")
    # develop: rows 0 and swap(0)=5 index the cells; rows 1,4 / 2,3 / 6 give the squares
    idx = {g: i for i, g in enumerate(G)}  # lexicographic = mixed radix (5,3,3,3)
    sq = {r: [[None] * 135 for _ in range(135)] for r in (1, 4, 2, 3, 6)}
    clash = False
    for c in cols:
        for g in G:
            t = [idx[add(x, g)] for x in c]
            for r in sq:
                if sq[r][t[0]][t[5]] is not None:
                    clash = True
                sq[r][t[0]][t[5]] = t[r]
    need(not clash, "development fills every cell once")
    mine = {"v": 135, "A1": sq[1], "A1T": sq[4], "A2": sq[2], "A2T": sq[3], "S": sq[6]}
    okm, msg = check_2solssom(mine, 135)
    need(okm, "squares developed here from the certificate: " + msg)
    filed = load("squares_135.json")
    okf, msg = check_2solssom(filed, 135)
    need(okf, "squares_135.json: " + msg)
    need(all(filed[k] == mine[k] for k in ("A1", "A2", "S")),
         "the squares developed here are identical to the filed ones")


# ------------------------------------------------------------------- v = 65
def check_65():
    print("v = 65")
    cert = load("certificate_65.json")
    T = cert["T_mat"]
    swap = cert["swap"]
    seeds = cert["seed_cols_4_z4_3"]  # [row][seed] -> vector of Z_4^3
    need(sorted(swap) == list(range(7)) and all(swap[swap[r]] == r for r in range(7))
         and [r for r in range(7) if swap[r] == r] == [6],
         "swap is an involution on the 7 rows fixing only row 6: %s" % swap)
    G = list(itertools.product(range(4), repeat=3))

    def sub(x, y):
        return tuple((a - b) % 4 for a, b in zip(x, y))

    def add(x, y):
        return tuple((a + b) % 4 for a, b in zip(x, y))

    def act(x):
        return tuple(sum(T[i][j] * x[j] for j in range(3)) % 4 for i in range(3))

    def hole(x):
        return all(a % 2 == 0 for a in x)

    # T^7 = I, orbits
    e = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    img = list(e)
    for _ in range(7):
        img = [act(x) for x in img]
    need(img == e, "T^7 = I (mod 4)")
    nonhole = [g for g in G if not hole(g)]
    orbits = set()
    for g in nonhole:
        o, x = [], g
        for _ in range(7):
            o.append(x)
            x = act(x)
        orbits.add(frozenset(o))
    need(len(nonhole) == 56 and len(orbits) == 8 and all(len(o) == 7 for o in orbits),
         "T has 8 orbits of length 7 on the 56 elements outside H = 2 Z_4^3")
    need(all(hole(act(g)) == hole(g) for g in G), "T maps H to H")
    cols = []
    for s in range(4):
        base = [tuple(seeds[r][s]) for r in range(7)]
        sw = [base[swap[r]] for r in range(7)]
        for c0 in (base, sw):
            cur = list(c0)
            for _ in range(7):
                cols.append(tuple(cur))
                cur = [act(x) for x in cur]
    need(len(cols) == 56 and len(set(cols)) == 56, "56 different columns")
    ok = True
    for r in range(7):
        for s in range(r + 1, 7):
            d = [sub(c[r], c[s]) for c in cols]
            if sorted(d) != sorted(nonhole):
                ok = False
    need(ok, "holey difference matrix: all 21 row pairs give each element outside H exactly once")
    colset = set(cols)
    need(all(tuple(c[swap[r]] for r in range(7)) in colset for c in cols),
         "the row swap maps the column set to itself")
    need(all(c[6] == (0, 0, 0) for c in cols), "row 6 is zero in every column")
    # develop to partial squares on 64 points; point number = 16a + 4b + c
    num = {g: 16 * g[0] + 4 * g[1] + g[2] for g in G}
    rows_used = (2, 3, 4, 5, 6)
    P = {r: [[None] * 64 for _ in range(64)] for r in rows_used}
    clash = False
    for c in cols:
        for g in G:
            t = [num[add(x, g)] for x in c]
            for r in rows_used:
                if P[r][t[0]][t[1]] is not None:
                    clash = True
                P[r][t[0]][t[1]] = t[r]
    need(not clash, "development fills no cell twice")
    cos = {}
    for g in G:
        cos.setdefault(tuple(a % 2 for a in g), []).append(num[g])
    part = {p: k for k, pts in enumerate(cos.values()) for p in pts}
    need(len(cos) == 8 and all(len(p) == 8 for p in cos.values()), "8 holes of size 8 (cosets of H)")
    # holey Latin squares of type 8^8, from the definition
    ok = True
    for r in rows_used:
        M = P[r]
        for i in range(64):
            for j in range(64):
                if (M[i][j] is None) != (part[i] == part[j]):
                    ok = False
        for i in range(64):
            want = sorted(p for p in range(64) if part[p] != part[i])
            if sorted(x for x in M[i] if x is not None) != want:
                ok = False
            if sorted(M[k][i] for k in range(64) if M[k][i] is not None) != want:
                ok = False
    need(ok, "five holey Latin squares: empty exactly on the holes; row/column i holds every point outside the hole of i once")
    ok = True
    wantpairs = 64 * 64 - 8 * 64
    for a, b in itertools.combinations(rows_used, 2):
        seen = set()
        for i in range(64):
            for j in range(64):
                if P[a][i][j] is not None:
                    seen.add((P[a][i][j], P[b][i][j]))
        if len(seen) != wantpairs or any(part[x] == part[y] for x, y in seen):
            ok = False
    need(ok, "all 10 pairs holey-orthogonal: every ordered pair of points from different holes exactly once")
    ok = all(P[3][i][j] == P[2][j][i] and P[5][i][j] == P[4][j][i] and P[6][i][j] == P[6][j][i]
             for i in range(64) for j in range(64))
    need(ok, "pattern A, A^T, B, B^T, S with S symmetric: a 2-HSOLSSOM(8^8)")
    filed = load("squares_65.json")
    okf, msg = check_2solssom(filed, 65)
    need(okf, "squares_65.json: " + msg)
    names = {2: "A1", 3: "A1T", 4: "A2", 5: "A2T", 6: "S"}
    filed = dict(filed)  # the transposes are built here, whatever the file carries
    filed["A1T"] = [[filed["A1"][j][i] for j in range(65)] for i in range(65)]
    filed["A2T"] = [[filed["A2"][j][i] for j in range(65)] for i in range(65)]
    ok = all(filed[names[r]][i][j] == P[r][i][j]
             for r in rows_used for i in range(64) for j in range(64) if P[r][i][j] is not None)
    need(ok, "the filed squares agree with the developed frame on every cell outside the holes")
    ok = True
    for pts in cos.values():
        sub9 = set(pts) | {64}
        for r in rows_used:
            M = filed[names[r]]
            for i in sub9:
                if sorted(M[i][j] for j in sub9) != sorted(sub9):
                    ok = False
    need(ok, "each hole plus the point 64 is a subsquare of order 9 in all five filed squares")


# ------------------------------------------------------------------ v = 87
def check_87():
    print("v = 87")
    import check_87 as c87
    sq = os.path.join(HERE, "squares_87.json")
    ce = os.path.join(HERE, "certificate_87.json")
    need(c87.selftest(sq, ce), "self-test of check_87 (14 damaged square/frame controls refused)")
    need(c87.run(sq, ce), "order 87: frame of type 6^13 8^1 from the eleven seeds, filling, comparison with "
                          "squares_87.json, and the check from the definition")
    filed = load("squares_87.json")
    okf, msg = check_2solssom(filed, 87)
    need(okf, "squares_87.json: " + msg)


# ------------------------------------------------------------------ v = 123
def check_123():
    print("v = 123")
    import check_123 as c123
    sq = os.path.join(HERE, "squares_123.json")
    ce = os.path.join(HERE, "certificate_123.json")
    need(c123.selftest(sq, ce), "self-test of check_123 (true examples accepted, damaged squares and seeds refused)")
    need(c123.run(sq, ce), "order 123: frame of type 8^13 18^1 from the eight seeds, filling, comparison with "
                           "squares_123.json, and the check from the definition")
    filed = load("squares_123.json")
    okf, msg = check_2solssom(filed, 123)
    need(okf, "squares_123.json: " + msg)


if __name__ == "__main__":
    from check_2solssom import selftest
    if not selftest():
        FAILS.append("self-test of check_2solssom")
    check_33()
    check_39()
    check_135()
    check_65()
    check_87()
    check_123()
    print("ALL CHECKS PASSED" if not FAILS else "FAILED: %d check(s)" % len(FAILS))
    sys.exit(0 if not FAILS else 1)
