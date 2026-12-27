#!/usr/bin/env python3
"""
Standalone exact verifier for the order-33 idempotent 2-SOLSSOM certificate
(`certificate_33.json`) and explicit squares (`squares_33.json`).

Written directly from the definition immediately above Theorem 5 of
A. Miller, I. Valkov and R. J. R. Abel, "Combinatorial Solutions to the Social
Golfer Problem and the Social Golfer Problem with Adjacent Group Sizes",
Symmetry 18(2), 269 (2026).

Usage (Python 3.8+, standard library only):
    python -I -S check_33.py
"""

import json
import os
import sys


def _is_strict_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def verify_2solssom_squares(squares, expected_v=None, require_idempotent=True):
    """
    Verify directly from the definition that `squares` is a 5-tuple/list
    (A1, A1_T, A2, A2_T, S) of v x v arrays forming a 2-SOLSSOM(v):
      1. Five v x v matrices with strict integer entries in {0, ..., v - 1}.
      2. Each of the five matrices is a Latin square of order v.
      3. Exact transpose identities: A1_T == A1^T and A2_T == A2^T.
      4. Exact symmetry: S == S^T.
      5. Mutual orthogonality across all C(5, 2) = 10 pairs of matrices.
      6. If require_idempotent: every matrix satisfies M[i][i] == i for all i.
    """
    if not isinstance(squares, (list, tuple)) or len(squares) != 5:
        return False, "expected 5 squares"

    names = ("A1", "A1^T", "A2", "A2^T", "S")
    v = None
    for idx, M in enumerate(squares):
        if not isinstance(M, (list, tuple)) or len(M) == 0:
            return False, f"{names[idx]} is not a non-empty list of rows"
        if v is None:
            v = len(M)
            if expected_v is not None and v != expected_v:
                return False, f"order mismatch: got {v}, expected {expected_v}"
        elif len(M) != v:
            return False, f"{names[idx]} has {len(M)} rows, expected {v}"
        for r, row in enumerate(M):
            if not isinstance(row, (list, tuple)) or len(row) != v:
                return False, f"{names[idx]} row {r} has invalid length"
            for c, val in enumerate(row):
                if not _is_strict_int(val):
                    return False, f"{names[idx]}[{r}][{c}] is not a strict int"
                if val < 0 or val >= v:
                    return False, f"{names[idx]}[{r}][{c}] = {val} out of range"

    A1, A1T, A2, A2T, S = squares

    for idx, M in enumerate(squares):
        for r in range(v):
            seen = [False] * v
            row = M[r]
            for c in range(v):
                x = row[c]
                if seen[x]:
                    return False, f"{names[idx]} row {r} repeats {x}"
                seen[x] = True
        for c in range(v):
            seen = [False] * v
            for r in range(v):
                x = M[r][c]
                if seen[x]:
                    return False, f"{names[idx]} col {c} repeats {x}"
                seen[x] = True

    for r in range(v):
        for c in range(v):
            if A1T[r][c] != A1[c][r]:
                return False, f"transpose mismatch A1^T[{r}][{c}] != A1[{c}][{r}]"
            if A2T[r][c] != A2[c][r]:
                return False, f"transpose mismatch A2^T[{r}][{c}] != A2[{c}][{r}]"
            if S[r][c] != S[c][r]:
                return False, f"symmetry mismatch S[{r}][{c}] != S[{c}][{r}]"

    vv = v * v
    for i in range(5):
        Mi = squares[i]
        for j in range(i + 1, 5):
            Mj = squares[j]
            seen = bytearray(vv)
            for r in range(v):
                ri = Mi[r]
                rj = Mj[r]
                for c in range(v):
                    code = ri[c] * v + rj[c]
                    if seen[code]:
                        return False, f"pair ({names[i]}, {names[j]}) repeats ({ri[c]}, {rj[c]})"
                    seen[code] = 1

    if require_idempotent:
        for idx, M in enumerate(squares):
            for i in range(v):
                if M[i][i] != i:
                    return False, f"{names[idx]} not idempotent at ({i}, {i})"

    return True, f"valid {'idempotent ' if require_idempotent else ''}2-SOLSSOM({v})"


def develop_cert_33(cert_data):
    """Develop certificate_33.json into 1,089 7-tuples over {0, ..., 32}."""
    q = cert_data["q"]
    pairs = cert_data["pairs"]
    if q != 11 or len(pairs) != 3:
        raise ValueError("expected q=11 and 3 pairs")
    parsed = []
    for p in pairs:
        u_str = p["U"]
        l_str = p["L"]
        if len(u_str) != q or len(l_str) != q:
            raise ValueError("bad U/L string length")
        U = [int(ch) for ch in u_str]
        L = [int(ch) for ch in l_str]
        if any(x not in (0, 1, 2) for x in U) or any(x not in (0, 1, 2) for x in L):
            raise ValueError("non-ternary digit")
        parsed.append((p["k"] % q, p["d"] % q, U, L))

    rows = []
    for t in (0, 1, -1):
        t_mod3 = t % 3
        for z in range(q):
            for b in range(q):
                for a in range(3):
                    tup = []
                    for k, d, U, L in parsed:
                        for e in (1, -1):
                            u = (e * z) % q
                            if t == 0:
                                layer = (e * a + U[u]) % 3
                            else:
                                layer = (e * a + t * L[(t * u) % q]) % 3
                            field = (b + k * u + d * t) % q
                            tup.append(q * layer + field)
                    tup.append(q * t_mod3 + b)
                    rows.append(tuple(tup))
    return rows


def verify_oa_and_build_squares(rows, v=33):
    """Verify OA(v^2, 7, v, 2) + swap closure, assemble raw and idempotent squares."""
    vv = v * v
    if len(rows) != vv:
        return False, f"expected {vv} tuples, got {len(rows)}", None, None

    row_set = set(rows)
    if len(row_set) != vv:
        return False, "duplicate tuples", None, None

    for tup in rows:
        swapped = (tup[1], tup[0], tup[3], tup[2], tup[5], tup[4], tup[6])
        if swapped not in row_set:
            return False, "not swap-closed", None, None

    for i in range(7):
        for j in range(i + 1, 7):
            seen = bytearray(vv)
            for tup in rows:
                a, b = tup[i], tup[j]
                if not (_is_strict_int(a) and _is_strict_int(b) and 0 <= a < v and 0 <= b < v):
                    return False, "invalid entry in tuple", None, None
                code = a * v + b
                if seen[code]:
                    return False, f"OA projection ({i}, {j}) repeats ({a}, {b})", None, None
                seen[code] = 1

    raw = [[[-1] * v for _ in range(v)] for _ in range(5)]
    for tup in rows:
        r, c = tup[0], tup[1]
        for m in range(5):
            raw[m][r][c] = tup[2 + m]

    ok_raw, msg_raw = verify_2solssom_squares(raw, expected_v=v, require_idempotent=False)
    if not ok_raw:
        return False, f"raw squares failed: {msg_raw}", None, None

    diags = [[M[i][i] for i in range(v)] for M in raw]
    for m, dg in enumerate(diags):
        if len(set(dg)) != v:
            return False, f"raw square {m} diagonal not a permutation", None, None
    if diags[0] != diags[1] or diags[2] != diags[3]:
        return False, "paired raw squares have differing diagonals", None, None

    idem = []
    for m, M in enumerate(raw):
        inv = [0] * v
        for i, val in enumerate(diags[m]):
            inv[val] = i
        idem.append([[inv[M[r][c]] for c in range(v)] for r in range(v)])

    ok_idem, msg_idem = verify_2solssom_squares(idem, expected_v=v, require_idempotent=True)
    if not ok_idem:
        return False, f"idempotent squares failed: {msg_idem}", None, None

    return True, "OA(1089, 7, 33, 2) + swap closure + raw & idempotent 2-SOLSSOM(33) valid", raw, idem


def _load_squares(path):
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    if "squares" in data:
        return data["squares"], data.get("v")
    A1 = data["A1"]
    A2 = data["A2"]
    S = data["S"]
    v = len(A1)
    A1T = [[A1[c][r] for c in range(v)] for r in range(v)]
    A2T = [[A2[c][r] for c in range(v)] for r in range(v)]
    return [A1, A1T, A2, A2T, S], data.get("v", v)


def _linear_field_2solssom(p, slopes):
    inv2 = (p + 1) // 2
    out = []
    for k in slopes:
        cr = ((1 + k) * inv2) % p
        cc = ((1 - k) * inv2) % p
        out.append([[(cr * r + cc * c) % p for c in range(p)] for r in range(p)])
    return out


def _copy_sq(sq):
    return [[list(row) for row in M] for M in sq]


def selftest(sq_path=None, cert_path=None):
    """Run positive and negative controls (12 damaged square cases + 132 single-digit cert mutations)."""
    here = os.path.dirname(os.path.abspath(__file__))
    if sq_path is None:
        sq_path = os.path.join(here, "squares_33.json")
    if cert_path is None:
        cert_path = os.path.join(here, "certificate_33.json")

    # Positive controls
    ok, _ = verify_2solssom_squares(_linear_field_2solssom(7, (2, -2, 3, -3, 0)), 7, True)
    if not ok:
        return False
    ok, _ = verify_2solssom_squares(_linear_field_2solssom(11, (2, -2, 3, -3, 0)), 11, True)
    if not ok:
        return False

    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    rows = develop_cert_33(cert)
    ok, _, _, idem33 = verify_oa_and_build_squares(rows, 33)
    if not ok:
        return False

    # Relabeling invariance
    perm = [(7 * i + 5) % 33 for i in range(33)]
    inv = [0] * 33
    for i, p_i in enumerate(perm):
        inv[p_i] = i
    relab = [[[perm[M[inv[r]][inv[c]]] for c in range(33)] for r in range(33)] for M in idem33]
    ok, _ = verify_2solssom_squares(relab, 33, True)
    if not ok:
        return False

    # Non-idempotent shift accepted with require_idempotent=False, rejected with True
    shifted = _copy_sq(idem33)
    shifted[4] = [[(x + 1) % 33 for x in row] for row in shifted[4]]
    ok_f, _ = verify_2solssom_squares(shifted, 33, False)
    ok_t, _ = verify_2solssom_squares(shifted, 33, True)
    if not ok_f or ok_t:
        return False

    # 12 negative controls on squares
    negs = [
        (_linear_field_2solssom(11, (2, -2, 3, -3, 4)), 11, True),   # broken symmetry only
        (_linear_field_2solssom(11, (2, 4, 3, -3, 0)), 11, True),    # broken transpose only
    ]
    m = _copy_sq(idem33); m[1], m[3] = m[3], m[1]; negs.append((m, 33, True))
    m = _copy_sq(idem33); m[2], m[3] = _copy_sq([m[0], m[1]]); negs.append((m, 33, True))
    m = _copy_sq(idem33); m[0][0][1] = (m[0][0][1] + 1) % 33; negs.append((m, 33, True))
    m = _copy_sq(idem33)
    m[4][0][1], m[4][0][2] = m[4][0][2], m[4][0][1]
    m[4][1][0], m[4][2][0] = m[4][2][0], m[4][1][0]
    negs.append((m, 33, True))
    m = _copy_sq(idem33); m[0][1][1] = True; negs.append((m, 33, True))
    m = _copy_sq(idem33); m[4][0][0] = 0.0; negs.append((m, 33, True))
    m = _copy_sq(idem33); m[2][3][4] = 33; negs.append((m, 33, True))
    m = _copy_sq(idem33); m[0] = m[0][:-1]; negs.append((m, 33, True))
    negs.append((_copy_sq(idem33)[:4], 33, True))
    m = _copy_sq(idem33)
    m[0] = [[(x + 1) % 33 for x in row] for row in m[0]]
    m[1] = [[(x + 1) % 33 for x in row] for row in m[1]]
    negs.append((m, 33, True))

    for sq, ev, req in negs:
        ok, _ = verify_2solssom_squares(sq, ev, req)
        if ok:
            return False

    # All 132 single-digit mutations of U and L must be rejected
    for p_idx in range(3):
        for key in ("U", "L"):
            orig = cert["pairs"][p_idx][key]
            for pos in range(11):
                d0 = int(orig[pos])
                for delta in (1, 2):
                    mut = json.loads(json.dumps(cert))
                    mut["pairs"][p_idx][key] = orig[:pos] + str((d0 + delta) % 3) + orig[pos + 1:]
                    ok_m, _, _, _ = verify_oa_and_build_squares(develop_cert_33(mut), 33)
                    if ok_m:
                        return False

    # 4 parameter mutations on (k, d)
    for p_idx, key, val in ((1, "k", 2), (1, "d", 2), (2, "k", 4), (2, "d", 2)):
        mut = json.loads(json.dumps(cert))
        mut["pairs"][p_idx][key] = val
        ok_m, _, _, _ = verify_oa_and_build_squares(develop_cert_33(mut), 33)
        if ok_m:
            return False

    return True


def run(sq_path=None, cert_path=None):
    """Develop certificate_33.json, verify OA + squares, and compare with squares_33.json."""
    here = os.path.dirname(os.path.abspath(__file__))
    if sq_path is None:
        sq_path = os.path.join(here, "squares_33.json")
    if cert_path is None:
        cert_path = os.path.join(here, "certificate_33.json")

    filed_sq, filed_v = _load_squares(sq_path)
    if filed_v != 33:
        return False
    ok_f, _ = verify_2solssom_squares(filed_sq, 33, True)
    if not ok_f:
        return False

    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    rows = develop_cert_33(cert)
    ok_oa, _, _, rebuilt = verify_oa_and_build_squares(rows, 33)
    if not ok_oa:
        return False

    return rebuilt == filed_sq


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    sq_path = os.path.join(here, "squares_33.json")
    cert_path = os.path.join(here, "certificate_33.json")
    ok_st = selftest(sq_path, cert_path)
    print(f"[1] Self-test (positive controls + 12 square controls + 132 digit & 4 param mutations): {'PASS' if ok_st else 'FAIL'}")
    if not ok_st:
        return 1
    ok_run = run(sq_path, cert_path)
    print(f"[2] Order 33 OA(1089, 7, 33, 2) + diagonal relabeling + exact match with squares_33.json: {'PASS' if ok_run else 'FAIL'}")
    if not ok_run:
        return 1
    print("ALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
