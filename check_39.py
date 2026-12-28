#!/usr/bin/env python3
"""Independent check of a claimed idempotent 2-SOLSSOM(39).

Written from the definition printed just before Theorem 5 of A. Miller, I. Valkov
and R. J. R. Abel, "Combinatorial Solutions to the Social Golfer Problem and the
Social Golfer Problem with Adjacent Group Sizes", Symmetry 18(2), 269 (2026):

    "If S is a symmetric v x v matrix, then five MOLS(v) of the form
     A1, A1^T, A2, A2^T, and S are called a 2-SOLSSOM(v)."

Theorem 5 of that paper lists v = 39 among the odd orders for which existence
was not known.  This program was written by a different model family (Claude)
from the one that found the squares (GPT), and shares no code with the finder's
programs.  Python 3 standard library only.

    python -I -S claude_check_39.py [squares_39.json] [certificate_39.json]

Part 1  The claim itself, cell by cell, on the five stored grids:
        * each grid is 39 x 39 with integer entries 0..38 (bool refused), and
          every row and every column contains each symbol exactly once;
        * A1T is exactly the transpose of A1 and A2T of A2; S equals its transpose;
        * all 10 pairs of grids are orthogonal: superimposed, every ordered pair
          of symbols occurs exactly once;
        * (stronger than the definition, also claimed) entry (i, i) is i in all five.
Part 2  The compact certificate: rebuild 1521 rows of seven symbols from three
        layers of four short tables, check directly that every two of the seven
        positions show each ordered pair of symbols exactly once, read positions
        2..6 as five squares indexed by positions 0 and 1, rename the symbols of
        each square so its diagonal reads 0..38, and compare with the stored grids.
Part 3  The identities and the three short lists that the method note says are
        enough (reported for the reader; Parts 1 and 2 do not rely on them).
Part 4  Controls.  Known 2-SOLSSOMs must pass (order 7 from the field, relabelled
        and transposed copies of the order-39 squares); damaged grids and every
        single-entry change of the certificate must be refused.

Exit code 0 only if everything is as expected.
"""
import copy
import hashlib
import itertools
import json
import os
import random
import sys

NAMES = ("A1", "A1T", "A2", "A2T", "S")


# ----------------------------------------------------------------------------
# Part 1: the definition
# ----------------------------------------------------------------------------
def check_2solssom(data, v, idempotent=True):
    """Return (True, "ok") or (False, reason).  Nothing is assumed about data."""
    if type(data) is not dict:
        return False, "top level is not an object"
    if set(data.keys()) != set(NAMES) | {"v"}:
        return False, "unexpected or missing keys"
    if type(data["v"]) is not int or data["v"] != v:
        return False, "stored order is not %d" % v
    for name in NAMES:
        M = data[name]
        if type(M) is not list or len(M) != v:
            return False, "%s: not %d rows" % (name, v)
        for i, row in enumerate(M):
            if type(row) is not list or len(row) != v:
                return False, "%s: row %d has wrong length" % (name, i)
            for x in row:
                if type(x) is not int or x < 0 or x >= v:
                    return False, "%s: row %d has a bad entry %r" % (name, i, x)
        for i in range(v):
            if len(set(M[i])) != v:
                return False, "%s: row %d repeats a symbol" % (name, i)
            if len({M[r][i] for r in range(v)}) != v:
                return False, "%s: column %d repeats a symbol" % (name, i)
    for name, tname in (("A1", "A1T"), ("A2", "A2T"), ("S", "S")):
        M, N = data[name], data[tname]
        for i in range(v):
            for j in range(v):
                if N[i][j] != M[j][i]:
                    what = "is not symmetric" if name == "S" else "is not the transpose of " + name
                    return False, "%s %s at (%d,%d)" % (tname, what, i, j)
    for X, Y in itertools.combinations(NAMES, 2):
        seen = bytearray(v * v)
        MX, MY = data[X], data[Y]
        for i in range(v):
            for j in range(v):
                k = MX[i][j] * v + MY[i][j]
                if seen[k]:
                    return False, "%s and %s are not orthogonal: pair (%d,%d) repeats" % (
                        X, Y, MX[i][j], MY[i][j])
                seen[k] = 1
        if sum(seen) != v * v:
            return False, "%s and %s: not all pairs occur" % (X, Y)
    if idempotent:
        for name in NAMES:
            M = data[name]
            for i in range(v):
                if M[i][i] != i:
                    return False, "%s is not idempotent at %d" % (name, i)
    return True, "ok"


# ----------------------------------------------------------------------------
# Part 2: the certificate
# ----------------------------------------------------------------------------
def certificate_shape_ok(cert):
    if type(cert) is not dict or set(cert.keys()) != {"q", "m", "layers"}:
        return False
    if type(cert["q"]) is not int or cert["q"] != 13:
        return False
    if type(cert["m"]) is not int or cert["m"] != 3:
        return False
    L = cert["layers"]
    if type(L) is not list or len(L) != 3:
        return False
    for layer in L:
        if type(layer) is not dict or set(layer.keys()) != {"T", "R", "S", "A"}:
            return False
        for key, bound in (("T", 13), ("R", 13), ("S", 3), ("A", 3)):
            arr = layer[key]
            if type(arr) is not list or len(arr) != 13:
                return False
            for x in arr:
                if type(x) is not int or x < 0 or x >= bound:
                    return False
    return True


def rows_from_certificate(cert):
    """The 3 * 3 * 13 * 13 = 1521 rows of seven symbols; symbol (digit, field) = 13*digit + field."""
    q, m = cert["q"], cert["m"]
    rows = []
    for t in range(3):
        layer = cert["layers"][t]
        T, R, S, A = layer["T"], layer["R"], layer["S"], layer["A"]
        for a in range(3):
            for p in range(q):
                for b in range(q):
                    x, y = p, a
                    row = []
                    mk = 1
                    for _ in range(3):
                        row.append(q * y + (b + mk * x) % q)
                        row.append(q * ((S[x] - y) % 3) + (b + mk * T[x]) % q)
                        x, y = R[x], (y + A[x]) % 3      # both from the old x
                        mk = mk * m % q
                    row.append(q * t + b)
                    rows.append(row)
    return rows


def rows_are_orthogonal_array(rows, v):
    """Every two of the seven positions show every ordered pair of symbols exactly once."""
    if len(rows) != v * v:
        return False, "wrong number of rows"
    for c1 in range(7):
        for c2 in range(c1 + 1, 7):
            seen = bytearray(v * v)
            for r in rows:
                k = r[c1] * v + r[c2]
                if seen[k]:
                    return False, "positions %d,%d repeat a pair" % (c1, c2)
                seen[k] = 1
    return True, "ok"


def squares_from_rows(rows, v):
    """Positions 0,1 index the cell; positions 2..6 fill A1, A1T, A2, A2T, S.  Then rename
    the symbols of each square so that its diagonal reads 0..v-1.  None if impossible."""
    out = {"v": v}
    for c, name in enumerate(NAMES):
        M = [[None] * v for _ in range(v)]
        for r in rows:
            if M[r[0]][r[1]] is not None:
                return None
            M[r[0]][r[1]] = r[2 + c]
        ren = [None] * v
        for i in range(v):
            s = M[i][i]
            if s is None or ren[s] is not None:
                return None
            ren[s] = i
        if any(x is None for row in M for x in row):
            return None
        out[name] = [[ren[x] for x in row] for row in M]
    return out


# ----------------------------------------------------------------------------
# Part 3: the short tests of the method note
# ----------------------------------------------------------------------------
def short_tests(cert):
    q, m = cert["q"], cert["m"]
    msgs = []
    lists = [set(), set(), set()]
    for t, layer in enumerate(cert["layers"]):
        T, R, S, A = layer["T"], layer["R"], layer["S"], layer["A"]
        ok = (sorted(T) == list(range(q)) and sorted(R) == list(range(q))
              and all(T[T[x]] == x for x in range(q))
              and all(R[R[R[x]]] == x for x in range(q))
              and all(R[T[x]] == T[R[x]] for x in range(q))
              and all(S[T[x]] == S[x] for x in range(q))
              and all((A[x] + A[T[x]] - S[R[x]] + S[x]) % 3 == 0 for x in range(q))
              and all((A[x] + A[R[x]] + A[R[R[x]]]) % 3 == 0 for x in range(q)))
        if not ok:
            msgs.append("layer %d: an identity fails" % t)
        for p in range(q):
            lists[0].add(((T[p] - p) % q, S[p]))
            lists[1].add(((m * R[p] - p) % q, A[p]))
            lists[2].add(((m * R[T[p]] - p) % q, (S[R[p]] - A[p]) % 3))
    for i, L in enumerate(lists):
        if len(L) != 3 * q:
            msgs.append("list %d is not a bijection onto F13 x F3" % (i + 1))
    return (not msgs), msgs


# ----------------------------------------------------------------------------
# Part 4: controls
# ----------------------------------------------------------------------------
def field7():
    """The linear 2-SOLSSOM(7): a*i + (1-a)*j over F7 with a = 2, 6, 3, 5 and 4 (= 1/2)."""
    def sq(a):
        return [[(a * i + (1 - a) * j) % 7 for j in range(7)] for i in range(7)]
    return {"v": 7, "A1": sq(2), "A1T": sq(6), "A2": sq(3), "A2T": sq(5), "S": sq(4)}


def conjugate(data, v, perm):
    """Rename points: rows, columns and symbols together.  Still an idempotent 2-SOLSSOM."""
    out = {"v": v}
    for name in NAMES:
        M = data[name]
        N = [[None] * v for _ in range(v)]
        for i in range(v):
            for j in range(v):
                N[perm[i]][perm[j]] = perm[M[i][j]]
        out[name] = N
    return out


def grid_controls(data, v, rng):
    """Yield (label, damaged copy, must_pass_with_idempotent, must_pass_without)."""
    # valid variants
    perm = list(range(v)); rng.shuffle(perm)
    yield "points renamed (valid)", conjugate(data, v, perm), True, True
    d = copy.deepcopy(data); d["A1"], d["A1T"] = d["A1T"], d["A1"]
    yield "A1 and A1T exchanged (valid)", d, True, True
    d = copy.deepcopy(data); d["A1"], d["A1T"], d["A2"], d["A2T"] = d["A2"], d["A2T"], d["A1"], d["A1T"]
    yield "the two pairs exchanged (valid)", d, True, True
    # symbols of S renamed: still Latin, symmetric, orthogonal; no longer idempotent
    d = copy.deepcopy(data)
    d["S"] = [[{0: 1, 1: 0}.get(x, x) for x in row] for row in d["S"]]
    yield "two symbols of S exchanged", d, False, True
    # symbols of both members of a pair renamed alike: definition holds, idempotence lost
    d = copy.deepcopy(data)
    for n in ("A2", "A2T"):
        d[n] = [[{5: 9, 9: 5}.get(x, x) for x in row] for row in d[n]]
    yield "two symbols of A2 and A2T exchanged", d, False, True
    # damaged
    for name in NAMES:
        for _ in range(8):
            d = copy.deepcopy(data)
            i, j = rng.randrange(v), rng.randrange(v)
            d[name][i][j] = (d[name][i][j] + 1 + rng.randrange(v - 1)) % v
            yield "one cell of %s changed" % name, d, False, False
        for _ in range(4):
            d = copy.deepcopy(data)
            i = rng.randrange(v); j, k = rng.sample(range(v), 2)
            d[name][i][j], d[name][i][k] = d[name][i][k], d[name][i][j]
            yield "two cells in a row of %s exchanged" % name, d, False, False
        for _ in range(4):
            d = copy.deepcopy(data)
            j, k = rng.sample(range(v), 2)
            d[name][j], d[name][k] = d[name][k], d[name][j]
            yield "two rows of %s exchanged" % name, d, False, False
    for name in ("A1", "A1T", "A2", "A2T"):
        # symbols of one member of a transpose pair renamed: Latin and orthogonal, not the transpose
        d = copy.deepcopy(data)
        d[name] = [[{2: 3, 3: 2}.get(x, x) for x in row] for row in d[name]]
        yield "two symbols of %s alone exchanged" % name, d, False, False
    # same row permutation on all five: still five MOLS, transposes and symmetry lost
    rp = list(range(v)); rng.shuffle(rp)
    d = {"v": v}
    for name in NAMES:
        d[name] = [list(data[name][rp[i]]) for i in range(v)]
    yield "rows of all five permuted alike", d, False, False
    # a symmetric idempotent Latin square that is not a mate
    d = copy.deepcopy(data)
    half = (v + 1) // 2
    d["S"] = [[(i + j) * half % v for j in range(v)] for i in range(v)]
    yield "S replaced by (i+j)/2", d, False, False
    d = copy.deepcopy(data); d["A2"], d["A2T"] = copy.deepcopy(d["A1"]), copy.deepcopy(d["A1T"])
    yield "second pair replaced by the first", d, False, False
    d = copy.deepcopy(data); d["S"] = copy.deepcopy(d["A1"])
    yield "S replaced by A1", d, False, False
    d = copy.deepcopy(data); d["A1T"] = copy.deepcopy(d["A1"])
    yield "A1T replaced by A1", d, False, False
    # malformed
    d = copy.deepcopy(data); d["A1"][1][d["A1"][1].index(1)] = True
    yield "a bool entry", d, False, False
    d = copy.deepcopy(data); d["S"][0][0] = float(d["S"][0][0])
    yield "a float entry", d, False, False
    d = copy.deepcopy(data); d["v"] = v + 1
    yield "wrong stored order", d, False, False
    d = copy.deepcopy(data); del d["A2T"]
    yield "a square missing", d, False, False
    d = copy.deepcopy(data); d["S"].append(list(range(v)))
    yield "an extra row", d, False, False
    d = copy.deepcopy(data); d["A2"][7] = d["A2"][7][:-1]
    yield "a short row", d, False, False


def certificate_controls(cert, stored, v):
    """Every single-entry change of the certificate (to another value in range) must not
    give an array in which every two positions are orthogonal."""
    total = bad_array = differs = 0
    for t in range(3):
        for key, bound in (("T", 13), ("R", 13), ("S", 3), ("A", 3)):
            for i in range(13):
                old = cert["layers"][t][key][i]
                for new in range(bound):
                    if new == old:
                        continue
                    c = copy.deepcopy(cert)
                    c["layers"][t][key][i] = new
                    total += 1
                    rows = rows_from_certificate(c)
                    ok, _ = rows_are_orthogonal_array(rows, v)
                    if not ok:
                        bad_array += 1
                        differs += 1
                    else:
                        sq = squares_from_rows(rows, v)
                        if sq is None or any(sq[n] != stored[n] for n in NAMES):
                            differs += 1
    return total, bad_array, differs


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main(argv):
    here = os.path.dirname(os.path.abspath(__file__))
    squares_path = argv[1] if len(argv) > 1 else os.path.join(here, "squares_39.json")
    cert_path = argv[2] if len(argv) > 2 else os.path.join(here, "certificate_39.json")
    v = 39
    failures = []

    with open(squares_path, "r", encoding="utf-8") as f:
        stored = json.load(f)
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    print("squares     %s  sha256 %s" % (os.path.basename(squares_path), sha256(squares_path)))
    print("certificate %s  sha256 %s" % (os.path.basename(cert_path), sha256(cert_path)))

    # Part 1
    ok, why = check_2solssom(stored, v, idempotent=False)
    print("Part 1  definition (5 Latin squares, 2 exact transposes, S symmetric, 10 orthogonal pairs): %s"
          % ("PASS" if ok else "FAIL: " + why))
    if not ok:
        failures.append("definition: " + why)
    ok, why = check_2solssom(stored, v, idempotent=True)
    print("Part 1  the same and all five idempotent: %s" % ("PASS" if ok else "FAIL: " + why))
    if not ok:
        failures.append("idempotent: " + why)
    distinct = len({json.dumps(stored[n]) for n in NAMES}) if type(stored) is dict else 0
    print("Part 1  distinct squares among the five: %d" % distinct)
    if distinct != 5:
        failures.append("the five squares are not distinct")

    # Part 2
    if not certificate_shape_ok(cert):
        failures.append("certificate has the wrong shape")
        print("Part 2  certificate shape: FAIL")
    else:
        rows = rows_from_certificate(cert)
        ok, why = rows_are_orthogonal_array(rows, v)
        print("Part 2  rebuilt %d rows; all 21 pairs of positions: %s" % (len(rows), "PASS" if ok else "FAIL: " + why))
        if not ok:
            failures.append("rebuilt array: " + why)
        swap = {tuple(r) for r in rows}
        closed = all((r[1], r[0], r[3], r[2], r[5], r[4], r[6]) in swap for r in rows)
        print("Part 2  rows closed under exchanging positions 0-1, 2-3, 4-5: %s" % ("PASS" if closed else "FAIL"))
        if not closed:
            failures.append("rebuilt array is not closed under the exchange")
        built = squares_from_rows(rows, v)
        same = built is not None and all(built[n] == stored[n] for n in NAMES) and built["v"] == stored["v"]
        print("Part 2  rebuilt squares equal the stored grids in all %d cells: %s"
              % (5 * v * v, "PASS" if same else "FAIL"))
        if not same:
            failures.append("rebuilt squares differ from the stored grids")
        if built is not None:
            ok, why = check_2solssom(built, v, idempotent=True)
            print("Part 2  rebuilt squares against the definition: %s" % ("PASS" if ok else "FAIL: " + why))
            if not ok:
                failures.append("rebuilt squares: " + why)

        # Part 3
        ok, msgs = short_tests(cert)
        print("Part 3  identities and three short lists of the method note: %s"
              % ("PASS" if ok else "FAIL: " + "; ".join(msgs)))
        if not ok:
            failures.append("short tests: " + "; ".join(msgs))

    # Part 4
    ok, why = check_2solssom(field7(), 7, idempotent=True)
    print("Part 4  linear 2-SOLSSOM(7) over F7 accepted: %s" % ("PASS" if ok else "FAIL: " + why))
    if not ok:
        failures.append("order-7 control refused: " + why)
    ok, why = check_2solssom(field7(), 39, idempotent=True)
    if ok:
        failures.append("order-7 squares accepted as order 39")
    rng = random.Random(39697)
    n_valid = n_refused = n_idem_only = 0
    for label, d, want_idem, want_plain in grid_controls(stored, v, rng):
        got_idem, why_idem = check_2solssom(d, v, idempotent=True)
        got_plain, _ = check_2solssom(d, v, idempotent=False)
        if got_idem != want_idem or got_plain != want_plain:
            failures.append("control '%s': expected %s/%s, got %s/%s"
                            % (label, want_idem, want_plain, got_idem, got_plain))
        elif want_idem:
            n_valid += 1
        elif want_plain:
            n_idem_only += 1
        else:
            n_refused += 1
    print("Part 4  grid controls: %d valid variants accepted, %d refused only for idempotence, %d damaged refused"
          % (n_valid, n_idem_only, n_refused))
    if certificate_shape_ok(cert):
        total, bad_array, differs = certificate_controls(cert, stored, v)
        print("Part 4  certificate controls: %d single-entry changes, %d give a non-orthogonal array, %d fail to give the stored grids"
              % (total, bad_array, differs))
        if differs != total:
            failures.append("a changed certificate still gives the stored grids")

    if failures:
        print("RESULT: FAIL")
        for f in failures:
            print("  - " + f)
        return 1
    print("RESULT: PASS  (idempotent 2-SOLSSOM(39): A1, A1^T, A2, A2^T, S, with S symmetric)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
