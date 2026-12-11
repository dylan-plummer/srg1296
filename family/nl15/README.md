# Graphs X.1 and X.2: NL15(36) = srg(1296, 555, 234, 240) (Construction 3.8)

X.1 and X.2 form a dual pair of non-isomorphic Cayley graphs of Z2⁴ × Z3⁴. They are invariant under π = (A2, A3) of
order 3 and under −1, and |Aut| = 7776 = 1296 · 6. The binary part of π fixes the plane {0, 0001, 0010, 0011}. The
connection sets are `connsets/srg1296_555_234_240_class1.txt` and `class2.txt`. The row was open in Brouwer's table on
11 December 2026.

## The construction, as run

| file | content |
|---|---|
| `seeds.py`, `seed_indices.txt`, `dual_indices.txt` | the seeds, as hexadecimal masks over the 40 projective points in lexicographic order |
| `build.py` | rebuilds both sets and their graph6 files and checks every pair (standard library only); log in `verify.log`, `verification.json` |
| `audit.py` | separate graph6 audit with nauty; output in `audit.json` |
| `to_gap.g` | exports both sets as 0-based indices into GAP's `Elements(SmallGroup(1296,3609))` and recounts differences; output in `abelian_pds.csv`, `gap_check.log` |

## Independent checks

| file | what it checks | output |
|---|---|---|
| `table15.py` | that D is invariant under π in the paper's coordinates, and that Table 7 rebuilds D exactly (writes `nl15_table.json`) | printed |
| `check15.py` | Rebuilds both sets with its own field arithmetic. Checks the A² identity and \|Aut\| = 7776 (bliss), that the graph6 files are isomorphic, and that X.1 ≇ X.2. Checks that D* (trace pairing) of X.1 is X.2. Reports the ring types (L3/L4/L7 and L4/L5/L6/L7), the T0 character sums −12, −3, 6, and \|Stab_mult\| = 2. | `check15.out` |
| `extra15.py` | U0 is a plane minus 0 and S1 is the complement of a plane (trace pairing). The GAP-indexed sets give PDSs isomorphic to X.1 and X.2. ω = 18 and 12. Needs `mult_3609.txt` from `../nl14/census/tables.g`. | `extra15.out` |

Construction 3.8 as printed is also checked by `paper/check_constructions.py`, and both connection sets by
`build_from_logs.py`.
