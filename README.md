# Two self-orthogonal Latin squares with a symmetric orthogonal mate, of orders 65 and 135

Christopher Nelson · Multitude Observatory - Multipass AI LLC · [ORCID](https://orcid.org/0009-0008-1359-2574)

A 2-SOLSSOM(v) is a set of five mutually orthogonal Latin squares of order v of the form A1, A1^T, A2, A2^T, S in which S is symmetric: two self-orthogonal Latin squares, their transposes, and a symmetric orthogonal mate. Theorem 5 of [A. Miller, I. Valkov and R. J. R. Abel, Combinatorial Solutions to the Social Golfer Problem and the Social Golfer Problem with Adjacent Group Sizes, Symmetry 18(2) (2026), 269](https://www.mdpi.com/2073-8994/18/2/269) states that a 2-SOLSSOM(v) exists for every odd v except v = 3 and 5, and possibly except v in {15, 21, 33, 39, 45, 51, 65, 87, 123, 135}.

This repository gives an explicit 2-SOLSSOM(65) and an explicit 2-SOLSSOM(135). We have not found either in the literature we could reach, and we make no claim of priority.

| v | Squares | Built from | Seed columns | Idempotent |
|---:|---|---|---:|---|
| 65 | `squares_65.json` | a holey difference matrix over Z_4^3 with hole 2 Z_4^3 (five holey squares of type 8^8), one more point, and a 2-SOLSSOM(9) on each hole with that point | 4 | yes |
| 135 | `squares_135.json` | a (135, 7; 1) difference matrix over Z_5 x Z_3^3 | 7 | yes |

In both, an involution of the seven rows of the difference matrix fixes one row and exchanges the other six in pairs, and maps the set of columns to itself. That is the method recalled just above Theorem 5 in the paper cited: for odd v, a (v, 7; 1) difference matrix with such an involution gives a 2-SOLSSOM(v). The fixed row gives S, and each exchanged pair of rows gives a square and its transpose. Order 65 uses the same idea with a hole.

## Reproduction

Run `python -I -S verify.py` with Python 3.8 or later. It uses only the standard library, takes under a minute and ends with `ALL CHECKS PASSED`.

`check_2solssom.py` is the check from the definition. For a file with the arrays A1, A2 and S it checks that each is a v x v array of integers from 0 to v - 1 with every symbol once in every row and every column, that S equals its transpose, builds A1^T and A2^T itself, and checks for each of the 10 pairs among A1, A1^T, A2, A2^T, S that the v^2 ordered pairs of entries are all different. `python -I -S check_2solssom.py squares_65.json 65` runs it on one file, and `--selftest` runs it on small known examples and on damaged copies, which it refuses.

`verify.py` runs that self-test and then, for each order,

1. rebuilds the difference matrix from the certificate file and checks from the definition that every pair of rows gives every group element (for v = 65: every element outside the hole) exactly once as a difference, and that the row involution maps the set of columns to itself;
2. develops it into squares and compares them with the squares file;
3. runs the check from the definition on the squares file.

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

## Files

* `squares_65.json`, `squares_135.json`: the arrays `A1`, `A2` and `S`, each a list of rows; A1^T and A2^T are their transposes.
* `certificate_65.json`, `certificate_135.json`: the seed columns and the maps that generate the difference matrices.
* `check_2solssom.py`: the check from the definition.
* `verify.py`: the full check described above.

## Scope

These are finite existence certificates for the orders 65 and 135 only. Nothing here concerns the other orders in the list of Theorem 5. The verification is an exhaustive count in Python, with no formal proof in a proof assistant. That the two orders were undecided rests on the paper cited above, as read on 25 December 2026.

**Project credit** - [Christopher Nelson](https://orcid.org/0009-0008-1359-2574), Multitude Observatory - Multipass AI LLC. The constructions, code, documentation and computational checks were produced by AI sessions using Gemini and Claude. Both sets of squares were found by a Gemini session. A Claude session then wrote its own checker from the definition, `check_2solssom.py` and `verify.py`, and checked both directly. This repository is a public collection of certificates without external peer review.
