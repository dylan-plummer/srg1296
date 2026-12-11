# Claims and their evidence

Each claim of the paper (numbering of `paper/srg1296.tex`, draft of 16 November 2026) is listed with the program that
checks it and the stored output. `verify_all.sh` reruns everything.

Unless noted, programs are plain Python 3. Those marked † need numpy, igraph, pynauty or ortools
(`~/.conda/envs/srg`).

## The graphs (Theorems 1.1–1.3, 4.7; Table 6)

| claim | program | output |
|---|---|---|
| the 35 connection sets in `connsets/` are PDSs with the stated parameters (all 839,160 pairs) | `build_from_logs.py` | `family/verification_new_graphs.log` (new graphs); the 18 original graphs as in the October release |
| Constructions 4.1–4.6 as printed give these PDSs | `paper/check_constructions.py` | `paper/check_constructions.out` |
| independent check of all graph6 files | Kovaľ's `verify_srg.py` (not in this repository) | `family/verification_new_graphs.log` |
| \|Aut\|, pairwise non-isomorphism, the duality pairings of Proposition 2.5 | `family/nauty_check.py` † | `family/nauty_check.out` |
| the same with bliss; ring and column graphs; divisibility of Lemma 2.3 on every graph | `family/family_structure.py` † | `family/family_structure.out` |
| \|Stab(D)\| (Table 6) | `paper/checks/known_constructions.py` † | `paper/checks/known_constructions.out` |
| clique numbers (Section 6.1) | `paper/checks/clique_numbers.py` † | `paper/checks/clique_numbers.out` |
| free subgroups, spreads and the Bush-type matrices (Propositions 6.2, 6.3) | `paper/checks/spread_lattice.py` † | `paper/checks/spread_lattice.out`, `.json` |
| IV.1, V.1, VI.1, VII.1, VIII.1 equal the sets found in (Z/6)⁴; independent checks there | `family/import_c5.py`, `family/import_c3.py`; `fibre_join_as_run/k420/indep420.py`, `k385/indep385.py` | `fibre_join_as_run/*/` logs |
| VII.2, VII.3 = D(VIII.1) ∪ U*, D(VIII.2) ∪ U*; not isomorphic to VII.1 or each other | `family/spread_link.py` † | `family/spread_link.out` |
| VII.2, VII.3 are not OA graphs although ω = 36 (edges in no 36-clique) | `family/oa_test.py` † | `family/oa_test.out` |

## Structure (Section 2.3, Theorems 1.4, 1.5, Section 5)

| claim | program | output |
|---|---|---|
| Table 7 (skeleton), Table 8 (the nine local types L1–L9, with geometric identification of L1, L6, L8), zero-ring spectra, \|S_ψ\| vs \|U_b\|, cospectral zero rings of dual pairs | `family/shared_structure.py` | `family/shared_structure.out` |
| subgroups of order 36 inside / disjoint from every D (Section 5.4, Proposition 6.2) | `family/spread_inside.py` | `family/spread_inside.out` |
| Lemma 5.1 (Σc, Σc²); Lemma 5.2 (adding a free subgroup gives a PDS); Lemma 5.3 (spreads commute with duality) | proofs; consistent with `shared_structure.out`, `spread_link.out` | |
| Theorem 2.8 / Table 1: the binary fiber data of every LS_m(36) PDS, m ≤ 18 (enumeration of all 2¹⁵ sets, geometric identification) | `family/fibre_data.py` | `family/fibre_data.out` |
| Proposition 5.4: trace identities in the ρ-model; Gauss periods of index 8; NL_g(9) unions; ring sizes | `family/family_theory.py` | `family/family_theory.out` |
| Theorem 5.5, m = 5, 6: ρ-invariant PDSs exist | `family/rho_cpsat.py` †, `family/low_range/exhaustive_low.py` † | `family/low_range/*.txt` (verified by `build_from_logs.py`) |
| Theorem 5.5, m = 7: none exists (exhaustive) | `family/low_range/exhaustive_low.py 7 0,4 0` † | `family/low_range/exhaustive_m7.out` |
| … and by CP-SAT, two normalizations | `family/rho_cpsat.py 245 64 42 … 0,4 0 18` and `… 1,5 2 18` † | `family/low_range/solver_logs/rho_245*.log` (INFEASIBLE in 849 s and 125 s) |
| Section 5.6: LS_11 / LS_12 searches in the diag(F₄*, F₄*) models | `family/search_m11_m12/lsdiag.py` † | `family/search_m11_m12/*.jsonl` |

## Searches (Section 3)

| claim | where |
|---|---|
| CP-SAT field-model search and its coverage | `search/`, `SEARCH.md` |
| fiber-join constructions of IV.1, V.1, VI.1, VII.1, VIII.1, as run | `family/fibre_join_as_run/` |
| Section 7: σ-model attempts for LS_8, LS_9, LS_10 (CP-SAT UNKNOWN after 30 min each) | `family/sigma_cpsat.py` †; logs in `family/low_range/solver_logs/` |
| Section 3.3 / 5.5: CP-SAT timings quoted in the text | `family/low_range/solver_logs/` (see its README) |

## Not covered here

- The "Relation to known constructions" arguments of Section 6.4 are from the literature, apart from the cyclotomy
  check in `known_constructions.py`. The product-construction bullet relies on Tables 1.1 and 1.2 of Jedwab–Li,
  Combinatorial Theory 1 (2021) #18.
- The duality statement of Proposition 2.5 is cited (Delsarte), and is checked on every graph by difference counting.

## Graph IX, NL14(36) (added 11 December 2026)

| claim | program | output |
|---|---|---|
| D_IX as found is a (1296,518,202,210) PDS in SmallGroup(1296,3609) (GAP difference count; independent coordinate rebuild) | `family/nl14/v.g`, `family/nl14/chk.py` † | printed; `family/nl14/README.md` |
| Construction 3.7 as printed gives this PDS and is τ-invariant | `paper/check_constructions.py` | `paper/check_constructions.out` |
| IX.1, IX.2 connection sets: all 839,160 pairs | `build_from_logs.py` | `family/verification_new_graphs.log` |
| IX.1, IX.2 graph6: Kovaľ's `verify_srg.py` | (not in this repository) | `family/verification_new_graphs.log` |
| Stab_Aut(G)(D_IX) = ⟨σ, τ⟩ ≅ C3 ⋊ C4, order 12; τ² = −1, τστ⁻¹ = σ⁻¹ | `family/nl14/stab.g`, `stab2.g`, `dual_and_checks.py` † | `family/nl14/stab_mats.txt`, `dual_and_checks.out` |
| Table 6 data = the stabilizer-conjugated set | `family/nl14/sigma_coords.py` † | `family/nl14/nl14_sigma.json` |
| \|Aut\| = 15552 for IX.1 and IX.2; IX.1 ≇ IX.2 (nauty and bliss); ω = 12 for both | `family/nl14/dual_and_checks.py` † | `family/nl14/dual_and_checks.out` |
| \|Stab_mult(D)\| = 2; FKM cyclotomy gives no set of size 518 | `paper/checks/known_constructions.py` † | `paper/checks/known_constructions.out` |
| U0 = complement of a grid, S1 = grid (trace pairing), ring sizes 32, 27⁶, 36⁹; ring types L4/L7 (IX.1), L3/L7 (IX.2); T0 is an LS4(9) set, union of four planes meeting in 0 | `family/nl14/trace_checks.py` (plain), `family/nl14/invariants.py` † | `family/nl14/trace_checks.out`, `family/nl14/invariants.out` |

## Graphs IX.3–IX.80: the complete ⟨σ, τ⟩ model (Proposition 4.5, added 11 December 2026)

| claim | program | output |
|---|---|---|
| 34,560 invariant PDSs, 80 normalizer orbits of size 432, normalizer of order 5184 (one implementation) | `family/nl14/census/full_join.py`, `normalizer.py`, `check_census.py` † | `family/nl14/census/census.log`, `census_check.log` |
| all 80 are srg, pairwise non-isomorphic (bliss), \|Aut\| = 15552, 40 dual pairs (none self-dual), binary data, ring types (L3/L4, L6/L7), T0 = four planes, \|Stab_mult\| = 2 | `family/nl14/census/check80.py` † (independent) | `family/nl14/census/check80.log`, `check80.json` |
| connection sets IX.3–IX.80: all 839,160 pairs; graph6 files | `build_from_logs.py`; Kovaľ's `verify_srg.py` | `family/verification_new_graphs.log` |
| 1,040 PDSs in SmallGroup(1296, 3609/3608/3321/3061); each Cayley graph is the stated IX.i | `family/nl14/census/tables.g`, `check1040.py` † (independent) | `family/nl14/census/check1040.log` |
| regular subgroups: 60 in 13 conjugacy classes, so no other groups (one implementation) | `family/nl14/census/carriers.py` † | `family/nl14/census/carriers.log` |
| clique numbers | `family/nl14/census/cliques80.py` † | `family/nl14/census/cliques.log` |
| the 80 graphs are separated by the triangle counts (t80, t81) | `family/nl14/census/export_census.py` † | `family/nl14/census/graph_manifest.csv` |

## Graphs X.1, X.2: NL15(36) (Construction 3.8, added 11 December 2026)

| claim | program | output |
|---|---|---|
| Construction 3.8 as printed gives a (1296,555,234,240) PDS invariant under π | `paper/check_constructions.py` | `paper/check_constructions.out` |
| Table 7 = the set found; π-invariance in the paper's coordinates | `family/nl15/table15.py` † | `family/nl15/nl15_table.json` |
| X.1, X.2: srg, \|Aut\| = 7776, non-isomorphic, dual pair (trace pairing), ring types, T0 sums, \|Stab_mult\| = 2 | `family/nl15/check15.py` † | `family/nl15/check15.out` |
| U0 is a plane minus 0, S1 is the complement of a plane; GAP-indexed sets in SmallGroup(1296,3609); ω = 18, 12 | `family/nl15/extra15.py` † | `family/nl15/extra15.out` |
| connection sets (all pairs); graph6 files | `build_from_logs.py`; Kovaľ's `verify_srg.py` | `family/verification_new_graphs.log` |
| construction as run: seeds, standard-library rebuild, nauty audit, GAP difference count | `family/nl15/build.py`, `audit.py`, `to_gap.g` | `family/nl15/verify.log`, `audit.json`, `gap_check.log` |

## Graphs X.3–X.14 and cospectral local graphs (added 11 December 2026)

| claim | program | output |
|---|---|---|
| X.1–X.14: srg, \|Aut\| = 7776, 14 canonical forms, 7 dual pairs, ring types L3–L7, T0 sums, \|Stab_mult\| = 2 | `family/nl15/fourteen/check14.py` † | `family/nl15/fourteen/check14.log` |
| U0 plane minus 0, S1 complement of a plane, \|T0\| = 42 for all 14 (trace pairing) | inline check, same code as `family/nl15/extra15.py` | `family/nl15/fourteen/README.md` |
| connection sets X.3–X.14 (all pairs); graph6 | `build_from_logs.py`; Kovaľ's `verify_srg.py` | `family/verification_new_graphs.log` |
| 168 PDSs in SmallGroup(1296, 3609/3608/1881/3050), each Cayley graph isomorphic to the stated X.i | `family/nl15/fourteen/check168.py` † | `family/nl15/fourteen/check168.log` |
| Proposition 2.6 (local graphs of D, D* cospectral) on all 47 pairs; local graphs non-isomorphic | `family/nl15/fourteen/local_cospec.py`, `local_iso.py` † | `family/nl15/fourteen/cospec14.log`, `cospec15.log`, `localiso14.log`, `localiso15.log` |
| clique numbers of X.3–X.14 | `family/nl15/fourteen/cliques14.py` † | `family/nl15/fourteen/cliques.log` |

## Graphs X.15–X.50 and the coset-replacement graphs (added 11 December 2026)

| claim | program | output |
|---|---|---|
| the 105 graphs of the release are srg, have 105 distinct canonical forms (91 new), with \|Aut\| and vertex orbits as stated (36 vertex-transitive at 555; 55 hybrids with ≥ 2 orbits) | `family/nl15/fifty/verify105.py` † | `family/nl15/fifty/verify105.log` |
| X.1–X.50: field connection sets, 25 dual pairs, 600 PDSs in four groups | `family/nl15/fifty/stage2.py` † | `family/nl15/fifty/stage2.log` |
| ring types of X.1–X.50 within L3–L7 | `family/nl15/fifty/rings50.py` | printed |
| Proposition 2.6 on the 18 new pairs, local non-isomorphism | `family/nl15/fifty/local_iso.py` † | `family/nl15/fifty/localiso50.log`, `cospec50.log` |
| connection sets X.15–X.50 (all pairs), graph6, Kovaľ's verifier | `build_from_logs.py`, `verify_srg.py` | `family/verification_new_graphs.log` |
| hybrids: all pairs from graph6 | `hybrids/aligned_hybrids/verify.py`, `hybrids/minimal518/verify.py` | `hybrids/*/audit.log`, `family/verification_new_graphs.log` |
| clique numbers of X.15–X.50 | `family/nl15/fourteen/cliques14.py` (same code) † | `family/nl15/fifty/cliques.log` |

## Fiber switches of IX, X and of the coset-replacement graphs (added 11 December 2026)

| claim | program | output |
|---|---|---|
| 42 switches of IX/X (37 at 518, 5 at 555): U A U rebuilt from the repo donors equals each graph6 file, srg identity, donor is the stated IX.n/X.n, \|Aut\| and orbits, distinct from each other and from the 225 graphs of degrees 518/555/592 already here (incl. the 33 switched 592 graphs) | `switching/nl14_nl15/independent_check.py` † | `switching/nl14_nl15/independent_check.log` |
| IX.18: all 512 unions of cosets of B admissible, exactly 14 classes | `switching/nl14_nl15/plane512.py` † | `switching/nl14_nl15/plane512.log` |
| 42 switches: all pairs from graph6, 4-clique counts | `switching/nl14_nl15/verify_archive.py` | `switching/nl14_nl15/verify_archive.log` |
| 10 switched coset-replacement graphs: rebuilt from `hybrids/`, srg identity, \|Aut\| and orbits, distinct from all 267 other graphs | `hybrids/switched_hybrids/independent_check.py` † | `hybrids/switched_hybrids/independent_check.log` |
| 10 switched coset-replacement graphs: all pairs from graph6 | `hybrids/switched_hybrids/verify.py` | `hybrids/switched_hybrids/verify.log` |
| Kovaľ's verifier on all 107 non-vertex-transitive graphs at 518/555/592 (55 + 42 + 10) | `switching/nl14_nl15/koval_check.py` | `switching/nl14_nl15/koval_verification.jsonl` |
| the two NL16 coset-replacement graphs are not among the 33 switched 592 graphs | `switching/nl14_nl15/independent_check.py` † | `switching/nl14_nl15/independent_check.log` ("known graphs 225 distinct 225") |
| clique sizes through each vertex orbit of the 12 coset-replacement graphs with differing values (Section 3.4) | `hybrids/orbit_cliques.py` † | `hybrids/orbit_cliques.log` |
| Golubyatnikov's NL11/NL12 graphs are layered blow-ups (3 layers, cells of size 3, perfect matchings across layers; Section "Open questions") | `family/layered/golubyatnikov_layers.py` † (run on his files `000001.g6`) | `family/layered/golubyatnikov_layers.log` |
