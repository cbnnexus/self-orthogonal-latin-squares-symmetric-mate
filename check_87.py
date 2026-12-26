#!/usr/bin/env python3
"""
Check of the idempotent 2-SOLSSOM(87) in this repository, built from a
frame of type 6^13 8^1.  Written from the definition in Miller, Valkov
and Abel (2026) and from the rule in the README, independently of the
program that found the squares.
"""

from __future__ import annotations

import copy
import json
import sys
from pathlib import Path


def _is_strict_int(x: object) -> bool:
    return type(x) is int


def verify_2solssom_squares(
    data: dict, expected_v: int = 87, require_idempotent: bool = True
) -> tuple[bool, str]:
    """Verify a 5-square (or compact 3-square A1, A2, S) JSON object from the definition of 2-SOLSSOM(v)."""
    if not isinstance(data, dict):
        return False, "top-level JSON must be an object"
    v = data.get("v")
    if not _is_strict_int(v) or v != expected_v:
        return False, f"expected strict int v={expected_v}, got {v!r}"

    def _validate_matrix(name: str, sq: object) -> tuple[bool, str]:
        if not isinstance(sq, list) or len(sq) != v:
            return False, f"{name} is not a list of length {v}"
        for r, row in enumerate(sq):
            if not isinstance(row, list) or len(row) != v:
                return False, f"{name}[{r}] is not a list of length {v}"
            for c, val in enumerate(row):
                if not _is_strict_int(val) or not (0 <= val < v):
                    return False, f"{name}[{r}][{c}]={val!r} is not a strict int in 0..{v - 1}"
        return True, ""

    for req_name in ("A1", "A2", "S"):
        if req_name not in data:
            return False, f"missing key {req_name!r}"
        ok_m, err_m = _validate_matrix(req_name, data[req_name])
        if not ok_m:
            return False, err_m

    A1 = data["A1"]
    A2 = data["A2"]
    S = data["S"]

    if "A1T" in data:
        ok_m, err_m = _validate_matrix("A1T", data["A1T"])
        if not ok_m:
            return False, err_m
        A1T = data["A1T"]
    else:
        A1T = [[A1[r][c] for r in range(v)] for c in range(v)]

    if "A2T" in data:
        ok_m, err_m = _validate_matrix("A2T", data["A2T"])
        if not ok_m:
            return False, err_m
        A2T = data["A2T"]
    else:
        A2T = [[A2[r][c] for r in range(v)] for c in range(v)]

    names = ("A1", "A1T", "A2", "A2T", "S")
    squares = [A1, A1T, A2, A2T, S]
    full_set = set(range(v))

    # 1. Latin square axiom: every row and every column is a permutation of 0..v-1.
    for name, sq in zip(names, squares):
        for r in range(v):
            if set(sq[r]) != full_set:
                return False, f"{name} row {r} is not a permutation of 0..{v - 1}"
        for c in range(v):
            col = {sq[r][c] for r in range(v)}
            if col != full_set:
                return False, f"{name} col {c} is not a permutation of 0..{v - 1}"

    # 2. Transpose identities: A1T == A1^T and A2T == A2^T.
    for r in range(v):
        for c in range(v):
            if A1T[r][c] != A1[c][r]:
                return False, f"transpose mismatch A1T[{r}][{c}]={A1T[r][c]} != A1[{c}][{r}]={A1[c][r]}"
            if A2T[r][c] != A2[c][r]:
                return False, f"transpose mismatch A2T[{r}][{c}]={A2T[r][c]} != A2[{c}][{r}]={A2[c][r]}"

    # 3. Symmetry of S: S == S^T.
    for r in range(v):
        for c in range(r + 1, v):
            if S[r][c] != S[c][r]:
                return False, f"symmetry mismatch S[{r}][{c}]={S[r][c]} != S[{c}][{r}]={S[c][r]}"

    # 4. Mutual orthogonality: all C(5,2) = 10 unordered pairs of squares.
    expected_pairs = v * v
    for i in range(5):
        for j in range(i + 1, 5):
            M1, M2 = squares[i], squares[j]
            seen = bytearray(expected_pairs)
            for r in range(v):
                row1 = M1[r]
                row2 = M2[r]
                for c in range(v):
                    code = row1[c] * v + row2[c]
                    if seen[code]:
                        return (
                            False,
                            f"orthogonality failure between {names[i]} and {names[j]}: "
                            f"duplicate pair ({row1[c]}, {row2[c]}) at ({r}, {c})",
                        )
                    seen[code] = 1

    # 5. Idempotency: M[i][i] == i for all 5 squares.
    if require_idempotent:
        for name, sq in zip(names, squares):
            for i in range(v):
                if sq[i][i] != i:
                    return False, f"idempotency failure: {name}[{i}][{i}]={sq[i][i]} != {i}"

    return True, f"PASS: valid {'idempotent ' if require_idempotent else ''}2-SOLSSOM({v})"


def _point_group(pt: int) -> int:
    """Group index in 0..13 for points 0..85 under type 6^13 8^1."""
    if not (0 <= pt < 86):
        raise ValueError(f"point out of frame range 0..85: {pt}")
    return pt // 6 if pt < 78 else 13


def develop_frame_87(frame_data: dict) -> list[tuple[int, int, int, int, int, int, int]]:
    """Develop the 11 seeds of certificate_87.json using the rule in the README."""
    if not isinstance(frame_data, dict):
        raise ValueError("frame JSON must be an object")
    if not _is_strict_int(frame_data.get("v")) or frame_data["v"] != 87:
        raise ValueError(f"expected v=87, got {frame_data.get('v')!r}")
    seeds = frame_data.get("seeds")
    if not isinstance(seeds, list) or len(seeds) != 11:
        raise ValueError("expected exactly 11 seeds")

    tuples_out: list[tuple[int, int, int, int, int, int, int]] = []
    pow5 = [pow(5, j, 13) for j in range(4)]
    pow3 = [pow(3, r, 13) for r in range(3)]

    for k, seed in enumerate(seeds):
        if not isinstance(seed, dict):
            raise ValueError(f"seed {k} is not an object")
        L = seed.get("layer")
        y = seed.get("label")
        q = seed.get("field")
        if not isinstance(L, str) or len(L) != 7:
            raise ValueError(f"seed {k} layer must be a 7-char string")
        if not isinstance(y, str) or len(y) != 7:
            raise ValueError(f"seed {k} label must be a 7-char string")
        if not isinstance(q, list) or len(q) != 7:
            raise ValueError(f"seed {k} field must be a 7-element list")

        r_range = (0,) if 3 <= k <= 6 else (0, 1, 2)
        t_range = (0,) if k in (0, 1) else (0, 1)

        for r in r_range:
            p3 = pow3[r]
            for t in t_range:
                pos_map = [(((a + 2 * r) % 6) ^ t) for a in range(6)] + [6]
                for j in range(4):
                    p5 = pow5[j]
                    for b in range(3):
                        for z in range(13):
                            row = [-1] * 7
                            for a in range(7):
                                ch = L[a]
                                if ch in ("0", "1"):
                                    if y[a] not in ("0", "1", "2"):
                                        raise ValueError(f"seed {k} slot {a} bad label {y[a]!r}")
                                    qa = q[a]
                                    if not _is_strict_int(qa):
                                        raise ValueError(f"seed {k} slot {a} non-int field {qa!r}")
                                    x = (p5 * p3 * qa + z) % 13
                                    pt = 6 * x + 3 * int(ch) + ((int(y[a]) + b) % 3)
                                elif ch == "*":
                                    if k in (5, 7, 8):
                                        g = 0
                                    elif k in (6, 9, 10):
                                        g = 1
                                    else:
                                        raise ValueError(f"unexpected '*' in seed {k} slot {a}")
                                    pt = 78 + 4 * g + j
                                else:
                                    raise ValueError(f"seed {k} slot {a} invalid layer char {ch!r}")
                                row[pos_map[a]] = pt
                            tuples_out.append(tuple(row))  # type: ignore[arg-type]

    return tuples_out


def verify_frame_87(
    tuples_list: list[tuple[int, int, int, int, int, int, int]]
) -> tuple[bool, str]:
    """
    Verify directly that the developed 7-tuples form a 2-HSOLSSOM of type 6^13 8^1:
      - 6,864 distinct 7-tuples on {0..85}
      - all 7 coordinates of every tuple lie in 7 distinct groups
      - all C(7,2) = 21 position pairs cover every cross-group ordered pair once
      - exact closure under simultaneous swap (0<->1, 2<->3, 4<->5, 6->6)
      - explicit holey-square check on the 5 partial 86x86 squares (A1, A1T, A2, A2T, S)
    """
    expected_count = 86 * 86 - 13 * 36 - 64  # 6864
    if len(tuples_list) != expected_count:
        return False, f"expected {expected_count} tuples, got {len(tuples_list)}"

    tuple_set = set(tuples_list)
    if len(tuple_set) != expected_count:
        return False, f"duplicate tuples: {len(tuple_set)} unique out of {expected_count}"

    groups_of = [_point_group(pt) for pt in range(86)]
    group_sets = [set(range(6 * x, 6 * x + 6)) for x in range(13)] + [set(range(78, 86))]

    # Check entries in 0..85, distinct groups per tuple, and swap closure.
    for tup in tuples_list:
        if len(tup) != 7:
            return False, f"tuple length != 7: {tup}"
        g_seen = set()
        for pt in tup:
            if not _is_strict_int(pt) or not (0 <= pt < 86):
                return False, f"point out of range 0..85: {pt!r}"
            g = groups_of[pt]
            if g in g_seen:
                return False, f"tuple {tup} repeats group {g}"
            g_seen.add(g)
        swapped = (tup[1], tup[0], tup[3], tup[2], tup[5], tup[4], tup[6])
        if swapped not in tuple_set:
            return False, f"not closed under swap: {tup} -> {swapped} missing"

    # Check all 21 position pairs cover every cross-group ordered pair exactly once.
    for p in range(7):
        for q in range(p + 1, 7):
            seen = bytearray(86 * 86)
            count = 0
            for tup in tuples_list:
                u, w = tup[p], tup[q]
                if groups_of[u] == groups_of[w]:
                    return False, f"intra-group pair ({u}, {w}) at positions ({p}, {q})"
                code = u * 86 + w
                if seen[code]:
                    return False, f"duplicate pair ({u}, {w}) at positions ({p}, {q})"
                seen[code] = 1
                count += 1
            if count != expected_count:
                return False, f"pair count {count} != {expected_count} at ({p}, {q})"

    # Explicit 2-HSOLSSOM matrix check on 86x86 partial squares with holes 6^13 8^1.
    partial = [[[-1] * 86 for _ in range(86)] for _ in range(5)]
    for tup in tuples_list:
        r, c = tup[0], tup[1]
        for s_idx in range(5):
            if partial[s_idx][r][c] != -1:
                return False, f"cell ({r}, {c}) filled twice"
            partial[s_idx][r][c] = tup[s_idx + 2]

    # Check hole pattern, holey Latin rows/cols, transpose, symmetry, orthogonality.
    for r in range(86):
        gr = groups_of[r]
        for c in range(86):
            same_grp = gr == groups_of[c]
            val0 = partial[0][r][c]
            if same_grp and val0 != -1:
                return False, f"hole cell ({r}, {c}) unexpectedly filled"
            if not same_grp and val0 == -1:
                return False, f"non-hole cell ({r}, {c}) unexpectedly empty"

    all86 = set(range(86))
    for s_idx, sq in enumerate(partial):
        for r in range(86):
            row_vals = {sq[r][c] for c in range(86) if sq[r][c] != -1}
            if row_vals != all86 - group_sets[groups_of[r]]:
                return False, f"partial square {s_idx} row {r} fails holey Latin condition"
        for c in range(86):
            col_vals = {sq[r][c] for r in range(86) if sq[r][c] != -1}
            if col_vals != all86 - group_sets[groups_of[c]]:
                return False, f"partial square {s_idx} col {c} fails holey Latin condition"

    pA1, pA1T, pA2, pA2T, pS = partial
    for r in range(86):
        for c in range(86):
            if pA1T[r][c] != pA1[c][r] or pA2T[r][c] != pA2[c][r] or pS[r][c] != pS[c][r]:
                return False, f"partial square transpose/symmetry mismatch at ({r}, {c})"

    for i in range(5):
        for j in range(i + 1, 5):
            seen = bytearray(86 * 86)
            cnt = 0
            for r in range(86):
                for c in range(86):
                    if groups_of[r] == groups_of[c]:
                        continue
                    u, w = partial[i][r][c], partial[j][r][c]
                    if groups_of[u] == groups_of[w]:
                        return False, f"holey orthogonality intra-group pair ({u},{w})"
                    code = u * 86 + w
                    if seen[code]:
                        return False, f"holey orthogonality duplicate pair ({u},{w})"
                    seen[code] = 1
                    cnt += 1
            if cnt != expected_count:
                return False, f"holey orthogonality count {cnt} != {expected_count}"

    return True, "PASS: valid 2-HSOLSSOM of type 6^13 8^1 (6864 tuples, 21 projections, swap-closed, holey squares exact)"


def _f9_add(x: int, y: int) -> int:
    a, b = x % 3, x // 3
    c, d = y % 3, y // 3
    return ((a + c) % 3) + 3 * ((b + d) % 3)


def _f9_mul(x: int, y: int) -> int:
    # (a + b*i)(c + d*i) with i^2 = -1 = 2 (mod 3): (ac - bd) + (ad + bc)*i
    a, b = x % 3, x // 3
    c, d = y % 3, y // 3
    return ((a * c - b * d) % 3) + 3 * ((a * d + b * c) % 3)


def fill_frame_87(
    frame_tuples: list[tuple[int, int, int, int, int, int, int]],
    c7: tuple[int, ...] = (1, 6, 2, 5, 3, 4, 0),
    c9: tuple[int, ...] = (1, 2, 3, 6, 4, 8, 0),
) -> dict:
    """
    Fill the 14 groups of type 6^13 8^1 with common point 86 using F_7 and F_9
    exactly as stated in the README, returning {v, A1, A1T, A2, A2T, S}.
    """
    # Independently sanity-check F_9 field axioms and coefficient pairing.
    if len(set(c7)) != 7 or len(set(c9)) != 7:
        raise ValueError("filling coefficients must be distinct")

    all_tuples: list[tuple[int, int, int, int, int, int, int]] = list(frame_tuples)

    # 13 groups of size 6 + point 86 -> F_7
    for x in range(13):
        pts = list(range(6 * x, 6 * x + 6)) + [86]
        for u in range(7):
            for v in range(7):
                if u == 6 and v == 0:
                    continue  # (86, ..., 86) added once overall
                all_tuples.append(tuple(pts[(u + c * v) % 7] for c in c7))  # type: ignore[arg-type]

    # 1 group H of size 8 + point 86 -> F_9
    pts_h = list(range(78, 86)) + [86]
    for u in range(9):
        for v in range(9):
            if u == 8 and v == 0:
                continue  # (86, ..., 86) added once overall
            all_tuples.append(
                tuple(pts_h[_f9_add(u, _f9_mul(c, v))] for c in c9)  # type: ignore[arg-type]
            )

    # Constant tuple (86, ..., 86) once overall.
    all_tuples.append((86, 86, 86, 86, 86, 86, 86))

    if len(all_tuples) != 87 * 87:
        raise ValueError(f"expected 7569 filled tuples, got {len(all_tuples)}")

    squares = [[[-1] * 87 for _ in range(87)] for _ in range(5)]
    for tup in all_tuples:
        r, c = tup[0], tup[1]
        for s_idx in range(5):
            if squares[s_idx][r][c] != -1:
                raise ValueError(f"filled cell ({r}, {c}) covered twice")
            squares[s_idx][r][c] = tup[s_idx + 2]

    return {
        "v": 87,
        "A1": squares[0],
        "A1T": squares[1],
        "A2": squares[2],
        "A2T": squares[3],
        "S": squares[4],
    }


def run_negative_controls(squares_data: dict, frame_data: dict) -> list[tuple[str, bool, str]]:
    """Run 14 targeted mutations to verify the checker rejects every kind of defect."""
    results: list[tuple[str, bool, str]] = []

    def expect_reject_squares(label: str, mut: dict, require_idem: bool = True) -> None:
        ok, msg = verify_2solssom_squares(mut, 87, require_idempotent=require_idem)
        results.append((label, not ok, msg))

    # 1. Single entry corrupted in A1
    m = copy.deepcopy(squares_data)
    m["A1"][0][1] = (m["A1"][0][1] + 1) % 87
    expect_reject_squares("1_single_entry_A1", m)

    # 2. Swap A1 <-> A2 without swapping A1T <-> A2T (all 5 squares still valid MOLS & idempotent!)
    m = copy.deepcopy(squares_data)
    m["A1"], m["A2"] = m["A2"], m["A1"]
    expect_reject_squares("2_swap_A1_A2_breaks_transpose_only", m)

    # 3. Swap two rows of S (S stays Latin, breaks symmetry & idempotency)
    m = copy.deepcopy(squares_data)
    m["S"][0], m["S"][1] = m["S"][1], m["S"][0]
    expect_reject_squares("3_swap_rows_S_breaks_symmetry", m, require_idem=False)

    # 4. Replace A2 with A1 and A2T with A1T: ALL Latin, transpose, symmetry, idempotency hold; ONLY orthogonality fails!
    m = copy.deepcopy(squares_data)
    m["A2"] = copy.deepcopy(m["A1"])
    m["A2T"] = copy.deepcopy(m["A1T"])
    expect_reject_squares("4_A2_equals_A1_breaks_orthogonality_only", m)

    # 5. Apply symbol permutation (0 <-> 1) to all 5 squares: valid 2-SOLSSOM, ONLY breaks idempotency
    m = copy.deepcopy(squares_data)
    perm = list(range(87))
    perm[0], perm[1] = 1, 0
    for k in ("A1", "A1T", "A2", "A2T", "S"):
        m[k] = [[perm[x] for x in row] for row in m[k]]
    ok_nonidem, msg_nonidem = verify_2solssom_squares(m, 87, require_idempotent=False)
    ok_idem, msg_idem = verify_2solssom_squares(m, 87, require_idempotent=True)
    results.append(("5_relabeled_symbols_breaks_idempotency_only", ok_nonidem and (not ok_idem), msg_idem))

    # 6. Replace int 0 with bool False in A1
    m = copy.deepcopy(squares_data)
    m["A1"][0][0] = False  # type: ignore[assignment]
    expect_reject_squares("6_bool_entry", m)

    # 7. Replace int with float
    m = copy.deepcopy(squares_data)
    m["S"][0][0] = 0.0  # type: ignore[assignment]
    expect_reject_squares("7_float_entry", m)

    # 8. Out-of-range value 87
    m = copy.deepcopy(squares_data)
    m["A2"][5][6] = 87
    expect_reject_squares("8_out_of_range", m)

    # 9. Wrong transpose only on one off-diagonal pair of A2T (also breaks Latin)
    m = copy.deepcopy(squares_data)
    m["A2T"][1][2] = m["A2T"][2][1]
    expect_reject_squares("9_broken_A2T_entry", m)

    # 10. Frame mutation: flip one layer bit in seed 2
    f = copy.deepcopy(frame_data)
    s2 = f["seeds"][2]["layer"]
    f["seeds"][2]["layer"] = ("1" if s2[0] == "0" else "0") + s2[1:]
    ok, msg = verify_frame_87(develop_frame_87(f))
    results.append(("10_frame_layer_bit_flip", not ok, msg))

    # 11. Frame mutation: shift one ternary label in seed 2
    f = copy.deepcopy(frame_data)
    l2 = f["seeds"][2]["label"]
    f["seeds"][2]["label"] = l2[0] + str((int(l2[1]) + 1) % 3) + l2[2:]
    ok, msg = verify_frame_87(develop_frame_87(f))
    results.append(("11_frame_ternary_label_shift", not ok, msg))

    # 12. Frame mutation: change one field value in seed 2
    f = copy.deepcopy(frame_data)
    f["seeds"][2]["field"][0] = (f["seeds"][2]["field"][0] + 1) % 13
    ok, msg = verify_frame_87(develop_frame_87(f))
    results.append(("12_frame_field_entry_shift", not ok, msg))

    # 13. Frame mutation: drop one tuple (breaks count/swap)
    tups = develop_frame_87(frame_data)
    ok, msg = verify_frame_87(tups[:-1])
    results.append(("13_frame_dropped_tuple", not ok, msg))

    # 14. Frame mutation: swap two non-mate coordinates in one tuple (breaks swap closure / pairs)
    tups2 = list(tups)
    t0 = tups2[0]
    tups2[0] = (t0[0], t0[1], t0[2], t0[4], t0[3], t0[5], t0[6])
    ok, msg = verify_frame_87(tups2)
    results.append(("14_frame_swapped_nonmate_coords", not ok, msg))

    return results


def _expand_compact(data: dict) -> dict:
    """Return a dict with A1, A1T, A2, A2T, S populated (computing transposes if omitted)."""
    out = dict(data)
    v = out["v"]
    if "A1T" not in out:
        A1 = out["A1"]
        out["A1T"] = [[A1[r][c] for r in range(v)] for c in range(v)]
    if "A2T" not in out:
        A2 = out["A2"]
        out["A2T"] = [[A2[r][c] for r in range(v)] for c in range(v)]
    return out


def selftest(sq_path: str | Path, fr_path: str | Path) -> bool:
    """Verify that the checker accepts valid data and rejects all 14 negative controls."""
    squares_data = _expand_compact(json.loads(Path(sq_path).read_text(encoding="utf-8")))
    frame_data = json.loads(Path(fr_path).read_text(encoding="utf-8"))
    neg = run_negative_controls(squares_data, frame_data)
    return all(rejected for _, rejected, _ in neg)


def run(sq_path: str | Path, fr_path: str | Path) -> bool:
    """Run full definition, frame, filling, and exact-comparison checks on the given paths."""
    squares_data = json.loads(Path(sq_path).read_text(encoding="utf-8"))
    frame_data = json.loads(Path(fr_path).read_text(encoding="utf-8"))
    ok_sq, _ = verify_2solssom_squares(squares_data, expected_v=87, require_idempotent=True)
    if not ok_sq:
        return False
    frame_tuples = develop_frame_87(frame_data)
    ok_fr, _ = verify_frame_87(frame_tuples)
    if not ok_fr:
        return False
    rebuilt = fill_frame_87(frame_tuples)
    ok_rb, _ = verify_2solssom_squares(rebuilt, expected_v=87, require_idempotent=True)
    if not ok_rb:
        return False
    keys_to_match = [k for k in ("v", "A1", "A1T", "A2", "A2T", "S") if k in squares_data]
    return all(rebuilt[k] == squares_data[k] for k in keys_to_match)


def main() -> int:
    base = Path(__file__).resolve().parent
    sq_path = base / "squares_87.json"
    fr_path = base / "certificate_87.json"

    print(f"Loading {sq_path.name} and {fr_path.name}...")
    squares_data = json.loads(sq_path.read_text(encoding="utf-8"))
    frame_data = json.loads(fr_path.read_text(encoding="utf-8"))

    # Step 1: Direct definition check on squares_87.json
    ok_sq, msg_sq = verify_2solssom_squares(squares_data, expected_v=87, require_idempotent=True)
    print("[1] Direct 2-SOLSSOM(87) check:", msg_sq)
    if not ok_sq:
        return 1

    # Step 2: Develop and verify the 2-HSOLSSOM(6^13 8^1) from certificate_87.json
    frame_tuples = develop_frame_87(frame_data)
    ok_fr, msg_fr = verify_frame_87(frame_tuples)
    print("[2] Frame 2-HSOLSSOM(6^13 8^1) check:", msg_fr)
    if not ok_fr:
        return 1

    # Step 3: Fill with point 86 over F_7 and F_9, verify definition AND exact equality to filed squares
    rebuilt = fill_frame_87(frame_tuples)
    ok_rb, msg_rb = verify_2solssom_squares(rebuilt, expected_v=87, require_idempotent=True)
    print("[3] Rebuilt filled 2-SOLSSOM(87) check:", msg_rb)
    if not ok_rb:
        return 1

    keys_to_match = [k for k in ("v", "A1", "A1T", "A2", "A2T", "S") if k in squares_data]
    exact_match = all(rebuilt[k] == squares_data[k] for k in keys_to_match)
    print(f"[4] Exact equality rebuilt == {sq_path.name}: {exact_match}")
    if not exact_match:
        return 1

    # Step 4: Verify F_9 field axioms explicitly (associativity, distributivity, multiplicative inverses)
    for a in range(9):
        for b in range(9):
            assert _f9_add(a, b) == _f9_add(b, a)
            assert _f9_mul(a, b) == _f9_mul(b, a)
            for c in range(9):
                assert _f9_add(_f9_add(a, b), c) == _f9_add(a, _f9_add(b, c))
                assert _f9_mul(_f9_mul(a, b), c) == _f9_mul(a, _f9_mul(b, c))
                assert _f9_mul(a, _f9_add(b, c)) == _f9_add(_f9_mul(a, b), _f9_mul(a, c))
    for a in range(1, 9):
        assert sum(1 for b in range(1, 9) if _f9_mul(a, b) == 1) == 1
    c9 = (1, 2, 3, 6, 4, 8, 0)
    assert _f9_add(c9[0], c9[1]) == 0 and _f9_add(c9[2], c9[3]) == 0 and _f9_add(c9[4], c9[5]) == 0
    print("[5] F_9 field axioms and negation-paired coefficients: PASS")

    # Step 5: Negative controls
    neg = run_negative_controls(_expand_compact(squares_data), frame_data)
    all_neg_ok = True
    for label, rejected, msg in neg:
        status = "REJECTED (OK)" if rejected else "UNEXPECTED PASS (FAIL)"
        print(f"    neg {label}: {status} -- {msg}")
        if not rejected:
            all_neg_ok = False
    print(f"[6] Negative controls: {sum(r for _, r, _ in neg)}/{len(neg)} passed")
    if not all_neg_ok:
        return 1

    print("ALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
