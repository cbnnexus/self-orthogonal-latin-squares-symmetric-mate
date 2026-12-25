#!/usr/bin/env python3
"""Independent check of a 2-SOLSSOM(v), written from the definition only.

Definition (Miller, Valkov, Abel, Symmetry 18(2) 269 (2026), just above
Theorem 5): "If S is a symmetric v x v matrix, then five MOLS(v) of the
form A1, A1^T, A2, A2^T and S are called a 2-SOLSSOM(v)."

So a 2-SOLSSOM(v) is a triple (A1, A2, S) of v x v arrays such that
  (L) each of A1, A2, S is a Latin square on the symbols 0..v-1
      (every symbol exactly once in every row and in every column);
  (S) S[i][j] == S[j][i] for all i, j;
  (O) the five squares A1, A1^T, A2, A2^T, S are pairwise orthogonal:
      for each of the 10 unordered pairs (X, Y) the v*v ordered pairs
      (X[i][j], Y[i][j]) are all different.
Here X^T[i][j] = X[j][i], built by this program, never read from a file.
If the file also carries A1T / A2T, they are compared with those
transposes entry by entry, and S against its own transpose.

Usage:  python -I check_2solssom.py FILE.json [expected_v]
        python -I check_2solssom.py --selftest
The file is a JSON object with keys A1, A2, S (and optionally v, A1T, A2T).
Standard library only.  Exit code 0 = PASS, 1 = FAIL.
"""
import json
import sys


def is_plain_int(x):
    return type(x) is int  # refuses bool, float, str


def shape_and_symbols(name, M, v):
    if type(M) is not list or len(M) != v:
        return "%s: not a list of %d rows" % (name, v)
    for i, row in enumerate(M):
        if type(row) is not list or len(row) != v:
            return "%s: row %d is not a list of %d entries" % (name, i, v)
        for j, x in enumerate(row):
            if not is_plain_int(x) or x < 0 or x >= v:
                return "%s[%d][%d] = %r is not an integer in 0..%d" % (name, i, j, x, v - 1)
    return None


def latin(name, M, v):
    for i in range(v):
        seen = [False] * v
        for j in range(v):
            x = M[i][j]
            if seen[x]:
                return "%s: symbol %d twice in row %d" % (name, x, i)
            seen[x] = True
    for j in range(v):
        seen = [False] * v
        for i in range(v):
            x = M[i][j]
            if seen[x]:
                return "%s: symbol %d twice in column %d" % (name, x, j)
            seen[x] = True
    return None


def transpose(M, v):
    return [[M[j][i] for j in range(v)] for i in range(v)]


def orthogonal(nx, X, ny, Y, v):
    seen = bytearray(v * v)
    for i in range(v):
        Xi = X[i]
        Yi = Y[i]
        for j in range(v):
            key = Xi[j] * v + Yi[j]
            if seen[key]:
                return "%s and %s are not orthogonal: pair (%d,%d) repeats at cell (%d,%d)" % (
                    nx, ny, Xi[j], Yi[j], i, j)
            seen[key] = 1
    # v*v cells, v*v possible pairs, none repeated => every pair exactly once
    return None


def check(obj, expected_v=None):
    """Return (ok, message)."""
    if type(obj) is not dict:
        return False, "top level is not a JSON object"
    for k in ("A1", "A2", "S"):
        if k not in obj:
            return False, "missing key %s" % k
    A1, A2, S = obj["A1"], obj["A2"], obj["S"]
    if type(A1) is not list or len(A1) == 0:
        return False, "A1 is not a non-empty list"
    v = len(A1)
    if "v" in obj and (not is_plain_int(obj["v"]) or obj["v"] != v):
        return False, "stated v = %r but A1 has %d rows" % (obj["v"], v)
    if expected_v is not None and v != expected_v:
        return False, "order is %d, expected %d" % (v, expected_v)
    for name, M in (("A1", A1), ("A2", A2), ("S", S)):
        e = shape_and_symbols(name, M, v)
        if e:
            return False, e
        e = latin(name, M, v)
        if e:
            return False, e
    for i in range(v):
        for j in range(i):
            if S[i][j] != S[j][i]:
                return False, "S is not symmetric at (%d,%d)" % (i, j)
    A1T = transpose(A1, v)
    A2T = transpose(A2, v)
    for name, T in (("A1T", A1T), ("A2T", A2T)):
        if name in obj:
            e = shape_and_symbols(name, obj[name], v)
            if e:
                return False, e
            if obj[name] != T:
                return False, "%s in the file is not the transpose of %s" % (name, name[:2])
    five = [("A1", A1), ("A1^T", A1T), ("A2", A2), ("A2^T", A2T), ("S", S)]
    for name, M in five:  # transposes of Latin squares are Latin; checked anyway
        e = latin(name, M, v)
        if e:
            return False, e
    npairs = 0
    for a in range(5):
        for b in range(a + 1, 5):
            e = orthogonal(five[a][0], five[a][1], five[b][0], five[b][1], v)
            if e:
                return False, e
            npairs += 1
    assert npairs == 10
    idem = all(A1[i][i] == i and A2[i][i] == i and S[i][i] == i for i in range(v))
    return True, ("PASS: 2-SOLSSOM(%d): A1, A2, S Latin, S symmetric, all 10 pairs among "
                  "A1, A1^T, A2, A2^T, S orthogonal; idempotent: %s" % (v, idem))


# ----------------------------------------------------------------- self-test
def _field_example(p):
    """Over Z_p, p prime >= 7: A1 = 2i - j, A2 = 3i - 2j, S = (i + j)/2 * ... .
    L_a(i,j) = a*i + (1-a)*j with a in {2, -1, 3, -2} and S = (i+j)/2 (a = 1/2):
    L_a^T = L_{1-a}; five distinct slopes a in Z_p \\ {0,1} give 5 MOLS."""
    inv2 = pow(2, -1, p)
    A1 = [[(2 * i - j) % p for j in range(p)] for i in range(p)]
    A2 = [[(3 * i - 2 * j) % p for j in range(p)] for i in range(p)]
    S = [[((i + j) * inv2) % p for j in range(p)] for i in range(p)]
    return {"v": p, "A1": A1, "A2": A2, "S": S}


def selftest():
    import copy
    ok_all = True

    def expect(label, obj, want, ev=None):
        nonlocal ok_all
        ok, msg = check(obj, ev)
        good = (ok == want)
        ok_all = ok_all and good
        print("%s %-34s -> %s" % ("ok  " if good else "BAD ", label, msg[:110]))

    for p in (7, 11, 13):
        expect("Z_%d linear example" % p, _field_example(p), True, p)
    # p = 5: slopes 2,-1,3,-2,1/2 = 2,4,3,3,3 collide -> must fail
    expect("Z_5 linear (slopes collide)", _field_example(5), False)
    base = _field_example(11)
    b = copy.deepcopy(base); b["A1"][0][0], b["A1"][0][1] = b["A1"][0][1], b["A1"][0][0]
    expect("swap two entries in a row of A1", b, False)
    # (rotating all columns of this S keeps it symmetric: (i+j+1)/2, a true PASS)
    b = copy.deepcopy(base); b["S"] = [r[1:] + r[:1] for r in b["S"]]
    expect("S columns rotated (still symmetric)", b, True)
    b = copy.deepcopy(base); b["S"] = [[r[1], r[0]] + r[2:] for r in b["S"]]
    expect("S columns 0,1 exchanged", b, False)
    b = copy.deepcopy(base); b["A2"] = copy.deepcopy(b["A1"])
    expect("A2 = A1", b, False)
    b = copy.deepcopy(base); b["A2"] = [[(j + i) % 11 for j in range(11)] for i in range(11)]
    expect("A2 symmetric (A2 = A2^T)", b, False)
    b = copy.deepcopy(base); b["A1"][3][4] = True
    expect("bool entry", b, False)
    b = copy.deepcopy(base); b["A1"][3][4] = 11
    expect("symbol out of range", b, False)
    b = copy.deepcopy(base); b["A1T"] = copy.deepcopy(b["A2"])
    expect("wrong A1T in the file", b, False)
    b = copy.deepcopy(base); b["A1T"] = transpose(b["A1"], 11); b["A2T"] = transpose(b["A2"], 11)
    expect("right A1T, A2T in the file", b, True)
    b = copy.deepcopy(base)
    # a row permutation keeps Latin + mutual orthogonality of A1, A2, S but breaks
    # symmetry of S and orthogonality with the transposes
    perm = [1, 0] + list(range(2, 11))
    for k in ("A1", "A2", "S"):
        b[k] = [b[k][perm[i]] for i in range(11)]
    expect("rows 0,1 exchanged in all three", b, False)
    b = copy.deepcopy(base); b["v"] = 12
    expect("stated v wrong", b, False)
    expect("expected order wrong", base, False, 13)
    print("SELFTEST", "PASSED" if ok_all else "FAILED")
    return ok_all


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "--selftest":
        sys.exit(0 if selftest() else 1)
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    with open(sys.argv[1], "r", encoding="utf-8") as fh:
        data = json.load(fh)
    ev = int(sys.argv[2]) if len(sys.argv) >= 3 else None
    ok, msg = check(data, ev)
    print(msg if ok else "FAIL: " + msg)
    sys.exit(0 if ok else 1)
