# The complete ⟨σ, τ⟩ model for NL14(36): graphs IX.1–IX.80 (Proposition 4.5)

This directory supports Proposition 4.5. Completing the order-12 model of Construction 3.7 gives 34,560 invariant PDSs
with parameters (1296, 518, 202, 210). They fall into 80 orbits under the normalizer, which has order 5184 and acts with
orbits of size 432. The 80 Cayley graphs IX.1–IX.80 are pairwise non-isomorphic. Each has |Aut| = 15552, and the graphs
form 40 dual pairs. Each graph is also a Cayley graph of SmallGroup(1296, n) with the following numbers of connection
sets (1,040 sets in total). SmallGroup(1296, 3608) is the generalized dihedral group of an index-2 subgroup of G, so every Cayley graph of G is also a Cayley graph of it (paper, Remark 4.7); the other groups are specific.

| SmallGroup(1296, n) | structure | sets per graph |
|---|---|---|
| 3609 | C6⁴ | 1 |
| 3608 | C2³ × (C3⁴ ⋊ C2) | 4 |
| 3321 | C3⁴ ⋊ ((C4 × C2) ⋊ C2) | 6 |
| 3061 | C3 × (C2⁴ ⋊ (C3² ⋊ C3)) | 2 |

The 78 new connection sets are `connsets/srg1296_518_202_210_class3.txt` to `class80.txt`. Their numbering follows
`graph_manifest.csv`. Classes 1 and 2 of the census are isomorphic to IX.1 and IX.2. The repository keeps our own
connection sets for those two.

## The census, as run

The scripts below are kept exactly as they were run in the working directory. They import each other and read the
source data of graph IX (`../D.txt`, `../coords.txt`, `../stab_mats.txt`) through paths relative to that layout, so they
do not run from here without adjusting `fourier.py`.

| file | role | log or output |
|---|---|---|
| `long_catalogue.py` | the 365,080 thirteen-point sets for the 27-rings | |
| `short_join.py` | the 2,180 admissible 36-ring seeds | |
| `full_join.py`, `mixed_join.py`, `fourier.py` | exact join of character columns, 3,840 completions per T0 | `census.log` |
| `normalizer.py`, `export_census.py`, `check_census.py` | normalizer of order 5184, 80 orbits of size 432, dual pairs, matching counts | `census_check.log`, `graph_manifest.csv`, `triangle_histograms.csv` |
| `carriers.py`, `switches.py` | regular subgroups of Aut(Γ) = G ⋊ K via crossed homomorphisms: 60 in 13 classes | `carriers.log`, `carriers_*.json` |
| `export_all_pds.py` | the 1,040 PDSs, in GAP `Elements(SmallGroup(1296,n))` order, 0-based | `all_verified_pds.csv.gz`, `all_pds.log` |
| `audit_exports.py` | the census's own audit: graph6 against connection sets, all pairs, nauty certificates | `independent_audit.log`, `graph_export.log` |

## Independent checks

These programs share no code with the census.

| file | what it checks | result |
|---|---|---|
| `check80.py` | Rebuilds each of the 80 connection sets with its own field arithmetic. Checks the identity A² = kI + λA + μ(J − I − A), and that the census graph6 file is isomorphic. Computes bliss canonical forms (80 distinct) and \|Aut\| (15552 for every graph). Computes D* by the trace pairing and matches dual pairs with the manifest. Also checks the binary data (U0 is the complement of a grid, S1 is a grid), the ring types, T0 (an LS4(9) set made of four planes) and \|Stab_mult\| = 2. | `check80.log`, `check80.json` |
| `tables.g`, `check1040.py` | For every one of the 1,040 sets, takes the x·y⁻¹ table exported from GAP for SmallGroup(1296, n). Checks D = D⁻¹, 1 ∉ D, and A² for Cay(G, D). Checks with bliss canonical forms that Cay(G, D) is isomorphic to the stated graph IX.i. | `check1040.log` |
| `cliques80.py` | the clique number of each graph, as 2 + max ω(Γ(0) ∩ Γ(x)) over the neighbors x of 0 | `cliques.log` |

The classification itself was computed by one implementation. The checks above confirm every graph-level claim
independently, but not the completeness of the census or of the list of regular subgroups.
