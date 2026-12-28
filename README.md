# Two self-orthogonal Latin squares with a symmetric orthogonal mate, of orders 33, 39, 65, 87, 123 and 135

Christopher Nelson · Multitude Observatory - Multipass AI LLC · [ORCID](https://orcid.org/0009-0008-1359-2574)

A 2-SOLSSOM(v) is a set of five mutually orthogonal Latin squares of order v of the form A1, A1^T, A2, A2^T, S in which S is symmetric: two self-orthogonal Latin squares, their transposes, and a symmetric orthogonal mate. Theorem 5 of [A. Miller, I. Valkov and R. J. R. Abel, Combinatorial Solutions to the Social Golfer Problem and the Social Golfer Problem with Adjacent Group Sizes, Symmetry 18(2) (2026), 269](https://www.mdpi.com/2073-8994/18/2/269) states that a 2-SOLSSOM(v) exists for every odd v except v = 3 and 5, and possibly except v in {15, 21, 33, 39, 45, 51, 65, 87, 123, 135}.

This repository gives an explicit 2-SOLSSOM(33), an explicit 2-SOLSSOM(39), an explicit 2-SOLSSOM(65), an explicit 2-SOLSSOM(87), an explicit 2-SOLSSOM(123) and an explicit 2-SOLSSOM(135). We have not found any of them in the literature we could reach, and we make no claim of priority.

| v | Squares | Built from | Seeds | Idempotent |
|---:|---|---|---:|---|
| 33 | `squares_33.json` | sign-twisted translation action of Z_3 x F_11 giving a swap-closed OA(1089, 7, 33, 2), followed by per-square diagonal relabeling | 3 rows | yes |
| 39 | `squares_39.json` | sign-twisted translation action of Z_3 x F_13 on three layers, with a rotation of the three pairs of positions, giving a swap-closed OA(1521, 7, 39, 2), followed by per-square diagonal relabeling | 3 layers of four tables | yes |
| 65 | `squares_65.json` | a holey difference matrix over Z_4^3 with hole 2 Z_4^3 (five holey squares of type 8^8), one more point, and a 2-SOLSSOM(9) on each hole with that point | 4 | yes |
| 87 | `squares_87.json` | five holey squares of type 6^13 8^1 on (F_13 x {0,1} x Z_3) and 8 further points, one more point, and a 2-SOLSSOM(7) or 2-SOLSSOM(9) on each hole with that point | 11 | yes |
| 123 | `squares_123.json` | five holey squares of type 8^13 18^1 on (Z_13 x F_2^3) and 18 further points, one more point, and a 2-SOLSSOM(9) or 2-SOLSSOM(19) on each hole with that point | 8 | yes |
| 135 | `squares_135.json` | a (135, 7; 1) difference matrix over Z_5 x Z_3^3 | 7 | yes |

For 65 and 135, an involution of the seven rows of the difference matrix fixes one row and exchanges the other six in pairs, and maps the set of columns to itself. That is the method recalled just above Theorem 5 in the paper cited: for odd v, a (v, 7; 1) difference matrix with such an involution gives a 2-SOLSSOM(v). The fixed row gives S, and each exchanged pair of rows gives a square and its transpose. Order 65 uses the same idea with a hole. Orders 87 and 123 use the same involution on a set of 7-tuples that is not a difference matrix over one group, because their extra points are moved in another way. Order 33 uses a sign-twisted translation action of Z_3 x F_11 in which Z_3 shifts `(row, A1, A2)` by `+1`, `(col, A1^T, A2^T)` by `-1`, and fixes `S`, avoiding the ordinary mod-3 difference-matrix obstruction. Order 39 uses the same kind of sign-twisted action of Z_3 x F_13, on three layers, together with a rotation of the three pairs of positions that multiplies the field part by 3.

## Reproduction

Run `python -I -S verify.py` with Python 3.8 or later. It uses only the standard library, takes under a minute and ends with `ALL CHECKS PASSED`.

`check_2solssom.py` is the check from the definition. For a file with the arrays A1, A2 and S it checks that each is a v x v array of integers from 0 to v - 1 with every symbol once in every row and every column, that S equals its transpose, builds A1^T and A2^T itself, and checks for each of the 10 pairs among A1, A1^T, A2, A2^T, S that the v^2 ordered pairs of entries are all different. `python -I -S check_2solssom.py squares_65.json 65` runs it on one file, and `--selftest` runs it on small known examples and on damaged copies, which it refuses.

`verify.py` runs that self-test and then, for each order,

1. rebuilds the difference matrix (for v = 87 and v = 123: the set of 7-tuples) from the certificate file and checks from the definition that every pair of rows gives every group element (for v = 65: every element outside the hole) exactly once as a difference, or for v = 87 and 123 that every pair of positions holds every ordered pair of points from different holes exactly once, and that the involution maps the set to itself;
2. develops it into squares and compares them with the squares file;
3. runs the check from the definition on the squares file.

For order 33 these steps are in `check_33.py`, for order 39 in `check_39.py`, for order 87 in `check_87.py`, and for order 123 in `check_123.py`; each has its own separately written check from the definition and its own self-test (`python -I -S check_33.py`, `python -I -S check_39.py`, `python -I -S check_87.py` or `python -I -S check_123.py` runs it alone).

## Order 33

The points 0, ..., 32 encode `(layer, field)` in Z_3 x F_11 as `11 * (layer mod 3) + (field mod 11)`. `certificate_33.json` gives three rows corresponding to the paired coordinates `(row, col)`, `(A1, A1^T)` and `(A2, A2^T)`: each specifies integers `(k, d)` modulo 11 and two length-11 ternary strings `U` and `L` indexed by 0, ..., 10 modulo 11.

For all `3 * 11 * 11 * 3 = 1,089` choices of `t in {0, 1, -1}`, `z, b in F_11`, and `a in Z_3`, each pair `(k, d, U, L)` produces its left entry (`e = +1`) and right entry (`e = -1`) with `u = e * z (mod 11)` as

* `layer = (e * a + U[u]) mod 3` when `t = 0`, or `(e * a + t * L[(t * u) mod 11]) mod 3` when `t != 0`,
* `field = (b + k * u + d * t) mod 11`,

and the seventh entry (for `S`) is `(t mod 3, b)`. Negating `(a, z)` simultaneously exchanges every pair and fixes `S`. The 1,089 resulting 7-tuples form a swap-closed OA(1089, 7, 33, 2): every one of the 21 ordered coordinate pairs covers `{0, ..., 32}^2` bijectively. Reading the first two entries as `(row, col)` and the remaining five as `(A1, A1^T, A2, A2^T, S)` gives a 2-SOLSSOM(33) in which every square's main diagonal is a permutation (with identical diagonals on paired squares). Replacing each raw diagonal symbol `M[i][i]` by `i` throughout each square separately preserves all 2-SOLSSOM axioms and makes all five squares idempotent, matching `squares_33.json` identically.

## Order 39

The points 0, ..., 38 encode `(digit, field)` in F_3 x F_13 as `13 * digit + field`. `certificate_39.json` gives three layers, numbered t = 0, 1, 2. Each layer has four tables indexed by x in F_13: `T` and `R` with values in F_13, and `S` and `A` with values in F_3. (The table `S` holds digits; it is not the symmetric square S.)

For each layer t, each a in F_3 and each p, b in F_13, start from the state (x, y) = (p, a) and do the following three times, for k = 0, 1, 2: write the two points

    (y, b + 3^k x)    and    (S[x] - y, b + 3^k T[x])

and then replace (x, y) by (R[x], y + A[x]), both computed from the old x. Finally write the point (t, b). This gives 3 * 3 * 13 * 13 = 1,521 7-tuples. They form an OA(1521, 7, 39, 2): each of the 21 pairs of positions holds every ordered pair of points exactly once. The set is mapped to itself by simultaneously exchanging positions (0, 1), (2, 3) and (4, 5) while fixing position 6. Reading a tuple as (row, column, A1, A1^T, A2, A2^T, S) therefore gives a 2-SOLSSOM(39), and each of its five squares has every symbol once on its main diagonal. Replacing each diagonal symbol `M[i][i]` by `i` throughout each square separately keeps all of this and makes the five squares idempotent; the result is `squares_39.json`.

In every layer T is an involution, R has order dividing 3 and commutes with T, and the digits satisfy S[T x] = S[x], A[x] + A[T x] = S[R x] - S[x] and A[x] + A[R x] + A[R^2 x] = 0. So the step (x, y) -> (R x, y + A x) has order dividing 3 and commutes with (x, y) -> (T x, S x - y); starting from the latter state exchanges the two points of every pair, which is the exchange above. The set of tuples is also mapped to itself by rotating the three pairs of positions while multiplying every field part by 9 = 1/3 (3^3 = 1 modulo 13). T fixes one x in each layer (0, 1 and 4), and R fixes 7, 1 and 1. `check_39.py` tests these identities, but does not rely on them: it counts all 21 pairs of positions directly.

## Order 135

The group is G = Z_5 x Z_3^3, and the element (a, b0, b1, b2) is the point 27a + 9 b0 + 3 b1 + b2. The row involution is r -> 5 - r on rows 0, ..., 5, and row 6 is fixed. `certificate_135.json` gives

* seven seed columns: the entry of seed c in row r is (`E2_Z5[r][c]`, `X_Z3_3[r][c]`), and row 6 is zero;
* seven 3 x 2 matrices `L_mats[r]` over the field of three elements, with L_(5-r) = -L_r and L_6 = 0.

Take the zero column, the seven seed columns and their seven images under the row involution. To each of these 15 columns add, for each w in Z_3^2, the column whose entry in row r is (0, L_r w). The resulting 135 columns form a (135, 7; 1) difference matrix. The nine matrices L_0, L_1, L_2 and L_i ± L_j (i < j ≤ 2) have rank 2 and nine different images, which `verify.py` also checks.

For each column c and each g in G, the cell (c[0] + g, c[5] + g) holds c[1] + g in A1, c[4] + g in A1^T, c[2] + g in A2, c[3] + g in A2^T and c[6] + g = g in S.

A (v, 7; 1) difference matrix also gives six mutually orthogonal Latin squares of order v. We make no statement about whether that is new for v = 135.

## Order 65

The group is Z_4^3 with H = 2 Z_4^3, the eight elements with all coordinates even, and (a, b, c) is the point 16a + 4b + c. The point 64 is one further point. `certificate_65.json` gives

* the matrix T = [[0, 0, 1], [1, 0, 3], [0, 1, 2]], which satisfies T^7 = I modulo 4 and has eight orbits of length 7 on the 56 elements outside H;
* four seed columns `seed_cols_4_z4_3[r][c]` with seven rows, row 6 being zero;
* the row involution, which exchanges rows 0 and 1, 2 and 3, 4 and 5, and fixes row 6.

The four seed columns, their images under the row involution, and the images of these eight columns under the powers of T (applied to every entry) are 56 columns. For every pair of rows, the 56 differences are the 56 elements outside H, each once. For each column c and each g in Z_4^3, the cell (c[0] + g, c[1] + g) holds c[2] + g in A1, c[3] + g in A1^T, c[4] + g in A2, c[5] + g in A2^T and c[6] + g = g in S. This fills every cell (x, y) with x - y outside H, and gives five mutually orthogonal holey Latin squares whose holes are the eight cosets of H, of the form A, A^T, B, B^T, S with S symmetric (a 2-HSOLSSOM of type 8^8).

Each coset of H together with the point 64 is then filled with a 2-SOLSSOM(9), the same point 64 serving all eight. `verify.py` checks that the squares file agrees with the developed squares on every cell outside the holes, and that each coset with the point 64 carries a subsquare of order 9 in all five squares.

## Order 87

The points 0, ..., 77 are 6x + 3L + y with x in F_13, layer L in {0, 1} and ternary label y in Z_3. They form 13 groups of 6 points, one for each x. The points 78, ..., 85 form a 14th group H of 8 points, and 86 is one further point. A tuple has seven positions: row, column, A1, A1^T, A2, A2^T, S, numbered 0 to 6.

`certificate_87.json` gives eleven seed tuples, numbered k = 0, ..., 10. Each seed has a 7-character layer string `layer` (digits `'0'`, `'1'`, or `'*'` marking a point of H), a 7-character ternary label string `label`, and a 7-entry integer vector `field` over F_13 (`-1` where `layer` is `'*'`).

Each seed k is developed with all independent choices of:

* r in {0, 1, 2}, except r = 0 only for seeds k in {3, 4, 5, 6};
* t in {0, 1}, except t = 0 only for seeds k in {0, 1};
* j in {0, 1, 2, 3}, b in {0, 1, 2}, z in {0, ..., 12}.

For each slot a in {0, ..., 6}, place the image at output position (((a + 2r) mod 6) XOR t) if a < 6, and keep position 6 fixed:

* if `layer[a]` is `'0'` or `'1'`, set x = (5^j 3^r `field[a]` + z) mod 13 and output 6x + 3 int(`layer[a]`) + ((int(`label[a]`) + b) mod 3);
* if `layer[a]` is `'*'`, ignore `label[a]` and `field[a]` and output 78 + 4g + j, where g = 0 for k in {5, 7, 8} and g = 1 for k in {6, 9, 10}.

This gives 44 · 156 = 6,864 = 86^2 - 13 · 6^2 - 8^2 different tuples. For each of the 21 pairs of positions, the tuples hold every ordered pair of points from different groups exactly once, and no pair from the same group. The set is mapped to itself by simultaneously exchanging positions (0, 1), (2, 3) and (4, 5) while fixing position 6. So the tuples form five mutually orthogonal holey Latin squares of the form A, A^T, B, B^T, S with S symmetric, whose holes are the 14 groups (a 2-HSOLSSOM of type 6^13 8^1).

Each group together with the point 86 is then filled with a 2-SOLSSOM(7) or a 2-SOLSSOM(9), the same point 86 serving all 14. Number the points of the group in increasing order 0, 1, ..., followed by 86, and read the numbers as elements of the field: modulo 7 for the groups of size 6, and a + 3b as a + b i in F_9 = F_3[i], i^2 = -1, for H. The tuples are (u + c v) for all u and v in the field, with c = (1, -1, 2, -2, 3, -3, 0) over F_7 and c = (1, 2, 3, 6, 4, 8, 0) in the F_9 numbering. The constant tuple (86, ..., 86) is taken once overall. That makes 6,864 + 13 · 48 + 80 + 1 = 87^2 tuples, and the tuple (row, column, a, a', b, b', s) puts a in A1, a' in A1^T, b in A2, b' in A2^T and s in S at that cell.

## Order 123

The points 0, ..., 103 are 8q + x with q in Z_13 and x in F_2^3, written as a number of three bits. They form 13 groups of 8 points, one for each q. The points 104, ..., 121 form a 14th group H of 18 points, and 122 is one further point. A tuple has seven positions: row, column, A1, A1^T, A2, A2^T, S, numbered 0 to 6.

`certificate_123.json` gives eight seed tuples, numbered k = 0, ..., 7. Position a of seed k is the point 8 `mod13[k][a]` + `binary[k][a]`, or a point of H where both entries are -1 (position 6 of seed 1, and position 0 of seeds 2 to 7).

Each seed is developed with r in {0, 1, 2}, j in {0, 1, 2}, t in {0, 1}, b in F_2^3 and z in Z_13, all independent, except that seed 0 takes r = 0 only:

* the entry of position a < 6 goes to position ((a + 2r) mod 6) XOR t, and position 6 stays. So r rotates the three pairs of positions (0,1), (2,3), (4,5), and t exchanges the two positions inside every pair;
* a point 8q + x becomes 8((3^j q + z) mod 13) + (x XOR b);
* the point of H becomes 104 + 6g + 2j + (e XOR β), where g = r and e = 0 for seed 1, g = floor((k - 2)/2) and e = k mod 2 for seeds k ≥ 2, and β is the lowest bit of b when g is 0 or 1 and the middle bit of b when g = 2.

This gives 624 + 7 · 1872 = 13,728 = 122^2 - 13 · 8^2 - 18^2 different tuples. For each of the 21 pairs of positions, the tuples hold every ordered pair of points from different groups exactly once, and no pair from the same group. The set is mapped to itself by t. So the tuples are five mutually orthogonal holey Latin squares of the form A, A^T, B, B^T, S with S symmetric, whose holes are the 14 groups (a 2-HSOLSSOM of type 8^13 18^1).

Each group together with the point 122 is then filled with a 2-SOLSSOM(9) or a 2-SOLSSOM(19), the same point 122 serving all 14. Number the points of the group in increasing order 0, 1, ..., followed by 122, and read the numbers as elements of the field: modulo 19 for H, and a + 3b as a + b i in F_9 = F_3[i], i^2 = -1, for the others. The tuples are (u + c v) for all u and v in the field, with c = 1, -1, i, -i, 1 + i, -1 - i, 0 in the seven positions over F_9 and c = 1, -1, 2, -2, 3, -3, 0 over F_19. The tuple with 122 in every position is taken once. That makes 13,728 + 13 · 80 + 360 + 1 = 123^2 tuples, and the tuple (row, column, a, a', b, b', s) puts a in A1, a' in A1^T, b in A2, b' in A2^T and s in S at that cell.

## Files

* `squares_33.json`, `squares_39.json`, `squares_65.json`, `squares_87.json`, `squares_123.json`, `squares_135.json`: the arrays `A1`, `A2` and `S`, each a list of rows; A1^T and A2^T are their transposes. `squares_39.json` also stores them, as `A1T` and `A2T`.
* `certificate_33.json`: the three-row sign-twisted translation recipe over Z_3 x F_11. `certificate_39.json`: the three layers of tables T, R, S, A over F_13. `certificate_65.json`, `certificate_135.json`: the seed columns and the maps that generate the difference matrices. `certificate_87.json`: the eleven seed tuples. `certificate_123.json`: the eight seed tuples.
* `check_2solssom.py`: the check from the definition.
* `check_33.py`: the check of order 33 (the 1,089 7-tuples from the three-row recipe, the OA(1089, 7, 33, 2) and swap-closure checks, diagonal relabeling, and the squares from the definition).
* `check_39.py`: the check of order 39 (the five squares from the definition, the 1,521 7-tuples from the three layers, the OA(1521, 7, 39, 2) and swap-closure checks, diagonal relabeling, and controls: damaged squares and every single-entry change of the certificate are refused).
* `check_87.py`: the check of order 87 (the tuples from the seeds, the holey squares, the filling, and the squares from the definition).
* `check_123.py`: the check of order 123 (the tuples from the seeds, the filling, and the squares from the definition).
* `verify.py`: the full check described above.

## Scope

These are finite existence certificates for the orders 33, 39, 65, 87, 123 and 135 only. Nothing here concerns the other orders in the list of Theorem 5, nor any general construction for orders `3q`. The verification in this repository is an exhaustive count in Python, with no formal proof in a proof assistant here. That the six orders were undecided rests on the paper cited above, as read on 25–28 December 2026. We make no statement about whether the holey squares of types 8^8, 6^13 8^1 and 8^13 18^1 or the sign-twisted translation mechanisms of orders 33 and 39 are new, nor about lower bounds for ordinary mutually orthogonal Latin squares.

**Project credit** - [Christopher Nelson](https://orcid.org/0009-0008-1359-2574), Multitude Observatory - Multipass AI LLC. The constructions, code, documentation and computational checks were produced by AI sessions using Gemini, GPT and Claude. The squares of orders 65 and 135 were found by a Gemini session, and those of orders 33, 39, 87 and 123 by GPT sessions. Claude sessions wrote their own checkers from the definition (`check_2solssom.py`, `verify.py`, `check_39.py`, `check_123.py`) and checked orders 39, 65, 123 and 135 directly; Gemini sessions wrote their own checkers from the definition (`check_33.py`, `check_87.py`) and checked orders 33 and 87 directly. This repository is a public collection of certificates without external peer review.
