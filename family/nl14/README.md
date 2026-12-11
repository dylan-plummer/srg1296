# Graph IX: NL14(36) = srg(1296, 518, 202, 210)

Found 10 December 2026 by an exact CP-SAT solve of the orbit model of a subgroup K ≅ C3 ⋊ C4 of Aut(G) in
SmallGroup(1296, 3609) = Z2^4 × Z3^4 (112 orbits, 84 s). `D.txt` is the set as found: 0-based indices into GAP's
`Elements(SmallGroup(1296,3609))`.

| file | what it does | output |
|---|---|---|
| `v.g` | GAP: D = −D, 0 ∉ D, counts all differences (202 on D, 210 off D) | printed |
| `coords.g` → `coords.txt` | GAP: exponent coordinates in Z2^4 × Z3^4 for each element of `Elements(G)` | `coords.txt` |
| `chk.py` | independent rebuild from coordinates: A² identity, spectrum, \|Aut\| (bliss) | printed |
| `s.g`, `ring.py` | ring decomposition over Z2^4 | printed |
| `stab.g`, `stab2.g` | GAP: stabilizer of D in GL4(F2) × GL4(F3) (order 12, C3 ⋊ C4); generators σ', τ' | `stab_mats.txt` |
| `sigma_coords.py` | conjugates σ' to σ = (M2, M3) of Construction 3.5 and τ' to the simplest τ; prints Table 6 | `nl14_sigma.json` |
| `to_connset.py` | writes `connsets/srg1296_518_202_210_class1.txt` (discrete logs) | |
| `invariants.py` | rebuilds D from the printed data; dual D*; non-isomorphism (bliss); U0, S1, ring types, zero ring; ω | `invariants.out` |
| `trace_checks.py` | Table 6 parsed from `srg1296.tex` = `nl14_sigma.json`; U0, S1 by the trace pairing; ring types and zero ring of IX.1 and IX.2 | `trace_checks.out` |
| `dual_and_checks.py` | D* by the trace pairing → `class2.txt`; nauty and bliss; ω of IX.1, IX.2; τστ⁻¹ = σ⁻¹ | `dual_and_checks.out` |

Note: `invariants.py` computes S1 with the coordinate dot product; the paper uses the trace pairing, checked by
`trace_checks.py` (plain Python 3), which also parses Table 6 from the LaTeX source and checks the ring types of IX.2.
Python scripts need numpy and python-igraph (`dual_and_checks.py` also pynauty); GAP scripts need GAP 4.
