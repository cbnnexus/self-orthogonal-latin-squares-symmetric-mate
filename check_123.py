#!/usr/bin/env python3
"""Check of the idempotent 2-SOLSSOM(123) in this repository, built from a
frame of type 8^13 18^1.  Written from the definition and from the rule
in the README, independently of the program that found the squares.

Definition (Miller, Valkov, Abel, Symmetry 18(2) 269 (2026), just above
Theorem 5): "If S is a symmetric v x v matrix, then five MOLS(v) of the form
A1, A1^T, A2, A2^T and S are called a 2-SOLSSOM(v)."

PART 1  (the claim itself, from the squares file only)
  squares_123.json holds A1, A1T, A2, A2T, S (if a file holds A1, A2, S
  only, the two transposes are built here).  Checked:
   - each is a 123 x 123 array of plain integers 0..122;
   - each is a Latin square (every row and every column is a permutation);
   - A1T[i][j] == A1[j][i], A2T[i][j] == A2[j][i], S[i][j] == S[j][i];
   - for each of the 10 pairs X, Y of the five squares, the 123*123 ordered
     pairs (X[i][j], Y[i][j]) are all different;
   - idempotent: X[i][i] == i for all five.

PART 2  (the stated construction, from the 8 seeds in certificate_123.json)
  Points 0..103 are 8*q + x (q in Z_13, x in F_2^3 as 3 bits), groups q;
  points 104..121 form the group H of size 18.  Tuples have 7 positions
  (R, C, A1, A1T, A2, A2T, S).  The seeds are developed as follows
  (see the README: rotation r of the three position pairs, swap t inside the pairs,
  multiplier 3^j on Z_13, translations z in Z_13 and b in F_2^3).  Checked:
   - exactly 13,728 different tuples;
   - FRAME: for each of the 21 pairs of positions, the pairs (t[a], t[b])
     are in different groups and no ordered pair repeats; since
     122^2 - 13*8^2 - 18^2 = 13,728, every ordered pair of points from
     different groups occurs exactly once in every pair of positions;
   - closed under exchanging positions 0<->1, 2<->3, 4<->5 together.
    That is a 2-HSOLSSOM of type 8^13 18^1 in orthogonal-array form.
  Then each group plus the point 122 is filled with the linear 2-SOLSSOM
  over F_9 or F_19 (tuples u + c*v, c = 1,-1, i,-i, 1+i,-(1+i), 0 in F_9;
  c = 1,-1,2,-2,3,-3,0 in F_19); the filling is checked to be a 7-position
  orthogonal array on its 9 or 19 points by itself.  The 123*123 tuples are
  written into five squares, which must equal the file entry by entry and
  pass PART 1 again.

Usage:  python -I check_123.py [squares.json [frame.json]]
        python -I check_123.py --selftest
Standard library only.  Exit code 0 = PASS, 1 = FAIL.
"""
import json
import sys

V = 123
NAMES = ("A1", "A1T", "A2", "A2T", "S")


# ------------------------------------------------------------------ PART 1
def check_definition(obj, v=V):
    """Return (ok, message) for a dict with the five squares."""
    if type(obj) is not dict:
        return False, "not a JSON object"
    if "v" in obj and (type(obj["v"]) is not int or obj["v"] != v):
        return False, "stated v is %r, not %d" % (obj.get("v"), v)
    sq = {}
    for name in NAMES:
        M = obj.get(name)
        if type(M) is not list or len(M) != v:
            return False, "%s is not a list of %d rows" % (name, v)
        for i in range(v):
            row = M[i]
            if type(row) is not list or len(row) != v:
                return False, "%s row %d has wrong length" % (name, i)
            for x in row:
                if type(x) is not int or not (0 <= x < v):
                    return False, "%s row %d holds %r" % (name, i, x)
        sq[name] = M
    full = list(range(v))
    for name in NAMES:
        M = sq[name]
        for i in range(v):
            if sorted(M[i]) != full:
                return False, "%s row %d is not a permutation" % (name, i)
        for j in range(v):
            if sorted(M[i][j] for i in range(v)) != full:
                return False, "%s column %d is not a permutation" % (name, j)
    for i in range(v):
        for j in range(v):
            if sq["A1T"][i][j] != sq["A1"][j][i]:
                return False, "A1T is not the transpose of A1 at (%d,%d)" % (i, j)
            if sq["A2T"][i][j] != sq["A2"][j][i]:
                return False, "A2T is not the transpose of A2 at (%d,%d)" % (i, j)
            if sq["S"][i][j] != sq["S"][j][i]:
                return False, "S is not symmetric at (%d,%d)" % (i, j)
    done = 0
    for a in range(5):
        for b in range(a + 1, 5):
            X, Y = sq[NAMES[a]], sq[NAMES[b]]
            seen = set()
            for i in range(v):
                Xi, Yi = X[i], Y[i]
                for j in range(v):
                    seen.add((Xi[j], Yi[j]))
            if len(seen) != v * v:
                return False, "%s and %s are not orthogonal (%d of %d pairs)" % (
                    NAMES[a], NAMES[b], len(seen), v * v)
            done += 1
    if done != 10:
        return False, "internal: %d pairs" % done
    idem = all(sq[n][i][i] == i for n in NAMES for i in range(v))
    return True, "five Latin squares of order %d, transposes exact, S symmetric, 10 pairs orthogonal, idempotent=%s" % (v, idem)


# ------------------------------------------------------------------ PART 2
def group_of(p):
    return p // 8 if p < 104 else 13


def develop_frame(cert):
    """The 13,728 tuples from the eight seeds, by the rule in the README."""
    binary, mod13 = cert["binary"], cert["mod13"]
    if len(binary) != 8 or len(mod13) != 8:
        raise ValueError("expected eight seeds")
    tuples = []
    for k in range(8):
        xs, qs = binary[k], mod13[k]
        if len(xs) != 7 or len(qs) != 7:
            raise ValueError("seed %d does not have seven positions" % k)
        for a in range(7):
            if (xs[a] == -1) != (qs[a] == -1):
                raise ValueError("seed %d position %d: -1 in one coordinate only" % (k, a))
            if xs[a] != -1 and not (type(xs[a]) is int and 0 <= xs[a] < 8
                                    and type(qs[a]) is int and 0 <= qs[a] < 13):
                raise ValueError("seed %d position %d out of range" % (k, a))
        for r in (range(1) if k == 0 else range(3)):
            for j in range(3):
                mult = pow(3, j, 13)
                for t in range(2):
                    for b in range(8):
                        for z in range(13):
                            out = [None] * 7
                            for a in range(7):
                                pos = a if a == 6 else ((a + 2 * r) % 6) ^ t
                                if xs[a] == -1:
                                    if k == 1:
                                        g, e = r, 0
                                    else:
                                        g, e = (k - 2) // 2, k % 2
                                    bit = (b & 1) if g < 2 else ((b >> 1) & 1)
                                    val = 104 + 6 * g + 2 * j + (e ^ bit)
                                else:
                                    val = 8 * ((mult * qs[a] + z) % 13) + (xs[a] ^ b)
                                out[pos] = val
                            tuples.append(tuple(out))
    return tuples


def check_frame(tuples):
    """Return (ok, message): 2-HSOLSSOM of type 8^13 18^1 in array form."""
    n = 122
    want = n * n - 13 * 64 - 18 * 18
    if len(tuples) != want:
        return False, "%d tuples, expected %d" % (len(tuples), want)
    tset = set(tuples)
    if len(tset) != want:
        return False, "repeated tuples"
    for tup in tuples:
        for x in tup:
            if not (0 <= x < n):
                return False, "point %r out of range" % (x,)
    grp = [group_of(p) for p in range(n)]
    for a in range(7):
        for b in range(a + 1, 7):
            seen = bytearray(n * n)
            for tup in tuples:
                x, y = tup[a], tup[b]
                if grp[x] == grp[y]:
                    return False, "positions %d,%d: pair (%d,%d) inside a group" % (a, b, x, y)
                key = x * n + y
                if seen[key]:
                    return False, "positions %d,%d: pair (%d,%d) twice" % (a, b, x, y)
                seen[key] = 1
            if sum(seen) != want:
                return False, "positions %d,%d: wrong count" % (a, b)
    for tup in tuples:
        if (tup[1], tup[0], tup[3], tup[2], tup[5], tup[4], tup[6]) not in tset:
            return False, "not closed under the swap at %r" % (tup,)
    return True, "13,728 tuples; all 21 position pairs cover every ordered pair of points from different groups exactly once; closed under the swap"


def f9_mul(a, b):
    a0, a1, b0, b1 = a % 3, a // 3, b % 3, b // 3      # a0 + a1*i, i*i = -1
    return (a0 * b0 - a1 * b1) % 3 + 3 * ((a0 * b1 + a1 * b0) % 3)


def f9_add(a, b):
    return (a % 3 + b % 3) % 3 + 3 * ((a // 3 + b // 3) % 3)


def filling(points):
    """Linear 2-SOLSSOM on the listed points (9 or 19 of them): tuples
    (u + c*v) over the field, checked here to be an orthogonal array with
    the swap symmetry.  Returns the list of tuples on the given points."""
    m = len(points)
    if m == 9:
        coef = (1, 2, 3, 6, 4, 8, 0)
        add, mul = f9_add, f9_mul
    elif m == 19:
        coef = (1, 18, 2, 17, 3, 16, 0)
        add = lambda a, b: (a + b) % 19
        mul = lambda a, b: (a * b) % 19
    else:
        raise ValueError("no filling for %d points" % m)
    rows = [tuple(add(u, mul(c, w)) for c in coef) for u in range(m) for w in range(m)]
    for a in range(7):
        for b in range(a + 1, 7):
            if len({(t[a], t[b]) for t in rows}) != m * m:
                raise ValueError("filling of size %d is not an orthogonal array" % m)
    rs = set(rows)
    for t in rows:
        if (t[1], t[0], t[3], t[2], t[5], t[4], t[6]) not in rs:
            raise ValueError("filling of size %d is not closed under the swap" % m)
    return [tuple(points[x] for x in t) for t in rows]


def squares_from_certificate(cert):
    tuples = develop_frame(cert)
    ok, msg = check_frame(tuples)
    if not ok:
        return None, "frame: " + msg
    allt = set(tuples)
    groups = [list(range(8 * q, 8 * q + 8)) for q in range(13)] + [list(range(104, 122))]
    extra = 0
    for g in groups:
        for t in filling(sorted(g + [122])):
            if t in allt:
                if t != (122,) * 7:
                    return None, "a filling tuple repeats: %r" % (t,)
            else:
                allt.add(t)
                extra += 1
    if len(allt) != V * V:
        return None, "%d tuples after filling, expected %d" % (len(allt), V * V)
    sq = {n: [[None] * V for _ in range(V)] for n in NAMES}
    for t in allt:
        r, c = t[0], t[1]
        for idx, n in enumerate(NAMES):
            if sq[n][r][c] is not None:
                return None, "cell (%d,%d) filled twice" % (r, c)
            sq[n][r][c] = t[2 + idx]
    sq["v"] = V
    return sq, "frame: " + msg + "; filled with orders 9 and 19 (%d more tuples)" % extra


def with_transposes(obj):
    """A file may carry A1, A2, S only: A1T and A2T are then built here."""
    if type(obj) is dict:
        for n in ("A1", "A2"):
            M = obj.get(n)
            if n + "T" not in obj and type(M) is list and all(
                    type(r) is list and len(r) == len(M) for r in M):
                obj[n + "T"] = [[M[j][i] for j in range(len(M))] for i in range(len(M))]
    return obj


def run(squares_path, frame_path):
    with open(squares_path, "r", encoding="utf-8") as fh:
        obj = with_transposes(json.load(fh))
    ok, msg = check_definition(obj)
    print("PART 1 (%s): %s" % (squares_path, ("PASS: " if ok else "FAIL: ") + msg))
    if not ok:
        return False
    with open(frame_path, "r", encoding="utf-8") as fh:
        cert = json.load(fh)
    try:
        sq, msg = squares_from_certificate(cert)
    except ValueError as exc:
        sq, msg = None, str(exc)
    if sq is None:
        print("PART 2 (%s): FAIL: %s" % (frame_path, msg))
        return False
    print("PART 2 (%s): %s" % (frame_path, msg))
    same = all(sq[n] == obj[n] for n in NAMES)
    print("PART 2: rebuilt squares equal the file entry by entry: %s" % same)
    ok2, msg2 = check_definition(sq)
    print("PART 2: rebuilt squares, definition check: %s" % (("PASS: " if ok2 else "FAIL: ") + msg2))
    return same and ok2


# ---------------------------------------------------------------- self-test
def selftest(squares_path, frame_path):
    import copy
    good = True

    def expect(label, got, want):
        nonlocal good
        good = good and (got == want)
        print("%s %-52s -> %s" % ("ok  " if got == want else "BAD ", label, got))

    # a small true example: Z_13 linear squares (slopes 2,-1,3,-2,1/2)
    p = 13
    lin = lambda s: [[(s * i + (1 - s) * j) % p for j in range(p)] for i in range(p)]
    base = {"v": p, "A1": lin(2), "A1T": lin(p - 1), "A2": lin(3), "A2T": lin(p - 2), "S": lin(7)}
    expect("Z_13 linear example", check_definition(base, p)[0], True)
    b = copy.deepcopy(base); b["A2"] = lin(4); b["A2T"] = lin(p - 3)
    expect("Z_13 with A2 of slope 4 (still valid)", check_definition(b, p)[0], True)
    b = copy.deepcopy(base); b["A2T"] = lin(4)
    expect("A2T not the transpose of A2", check_definition(b, p)[0], False)
    b = copy.deepcopy(base); b["S"] = lin(5)
    expect("S not symmetric", check_definition(b, p)[0], False)
    b = copy.deepcopy(base); b["A2"] = lin(2); b["A2T"] = lin(p - 1)
    expect("A2 = A1", check_definition(b, p)[0], False)
    b = copy.deepcopy(base); b["A1"][2][3], b["A1"][2][4] = b["A1"][2][4], b["A1"][2][3]
    expect("two entries exchanged in a row of A1", check_definition(b, p)[0], False)
    b = copy.deepcopy(base); b["A1"][0][0] = True
    expect("bool entry", check_definition(b, p)[0], False)
    b = copy.deepcopy(base)
    for n in NAMES:        # same permutation of rows in all five: MOLS kept, transposes broken
        b[n] = [b[n][1], b[n][0]] + b[n][2:]
    expect("rows 0,1 exchanged in all five squares", check_definition(b, p)[0], False)

    with open(squares_path, "r", encoding="utf-8") as fh:
        obj = with_transposes(json.load(fh))
    expect("the order-123 file", check_definition(obj)[0], True)
    b = copy.deepcopy(obj)             # exchange symbols 5 and 6 in A2 only
    sw = {5: 6, 6: 5}
    b["A2"] = [[sw.get(x, x) for x in row] for row in b["A2"]]
    expect("123: symbols 5,6 exchanged in A2 only", check_definition(b)[0], False)
    b = copy.deepcopy(obj)             # exchange them in A2 and A2T: all five stay MOLS with
    b["A2"] = [[sw.get(x, x) for x in row] for row in b["A2"]]      # exact transposes: valid,
    b["A2T"] = [[sw.get(x, x) for x in row] for row in b["A2T"]]    # only idempotency goes
    ok, msg = check_definition(b)
    expect("123: symbols 5,6 exchanged in A2 and A2T (valid)", ok and msg.endswith("idempotent=False"), True)
    b = copy.deepcopy(obj); b["S"][7][9], b["S"][9][7] = 0, 0
    expect("123: one symmetric pair of cells of S changed", check_definition(b)[0], False)

    with open(frame_path, "r", encoding="utf-8") as fh:
        cert = json.load(fh)
    tuples = develop_frame(cert)
    expect("the frame from the eight seeds", check_frame(tuples)[0], True)
    for (k, a, coord, label) in ((3, 2, "mod13", "one mod-13 entry of seed 3 raised by 1"),
                                 (5, 4, "binary", "one binary entry of seed 5 flipped in bit 2"),
                                 (0, 1, "mod13", "one mod-13 entry of seed 0 raised by 1")):
        c2 = copy.deepcopy(cert)
        if coord == "mod13":
            c2[coord][k][a] = (c2[coord][k][a] + 1) % 13
        else:
            c2[coord][k][a] ^= 4
        expect("frame with " + label, check_frame(develop_frame(c2))[0], False)
    t2 = list(tuples); x = list(t2[100]); x[6] = (x[6] + 8) % 104; t2[100] = tuple(x)
    expect("frame with one S entry moved to the next group", check_frame(t2)[0], False)
    print("SELFTEST", "PASSED" if good else "FAILED")
    return good


if __name__ == "__main__":
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sp = args[0] if len(args) > 0 else os.path.join(here, "squares_123.json")
    fp = args[1] if len(args) > 1 else os.path.join(here, "certificate_123.json")
    if "--selftest" in sys.argv[1:]:
        sys.exit(0 if selftest(sp, fp) else 1)
    ok = run(sp, fp)
    print("RESULT:", "PASS: idempotent 2-SOLSSOM(123), and the eight seeds give it through a frame of type 8^13 18^1"
          if ok else "FAIL")
    sys.exit(0 if ok else 1)
