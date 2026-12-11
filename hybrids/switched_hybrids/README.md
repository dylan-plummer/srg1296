# Fiber switches of coset-replacement graphs (paper, Section 3.4)

10 pairwise non-isomorphic strongly regular graphs that are not vertex-transitive:
6 with parameters (1296, 518, 202, 210) and 4 with (1296, 555, 234, 240).

Each is U A U, where A is one of the coset-replacement graphs in `../aligned_hybrids` or `../minimal518`
(`donor` in `manifest.json`), vertex `81*x + t` as in those directories, and U is Q = H diag(e) H / 16 on the
fibers {81x + t : x} with `axis` · t = 0 mod 3 and the identity elsewhere (e = -1 on `negative`). Since A is not a
Cayley graph, the blocks inside the switched fibers may change too. U is orthogonal and fixes the all-ones vector,
so U A U satisfies the same quadratic equation as A; it is checked to be a 0/1 matrix with zero diagonal.

The search (`as_run/construct.py`) tried every ternary hyperplane and admissible sign pattern on all 55
coset-replacement graphs and kept new graphs with at least three vertex orbits, so these are lower bounds.

| graphs | donors | \|Aut\| | orbits |
|---|---|---|---|
| mixed_518_001, 002 | k518_004 | 432 | 216, 216, 432, 432 |
| mixed_518_003 ... 006 | quarter_007, quarter_008 | 648 | 108, 216, 324, 648 |
| mixed_555_001 ... 004 | k555_013 ... k555_016 | 864 | 144, 288, 288, 288, 288 |

GAP identifications of the full groups are in `groups.json`.

## Checks

- `verify.py` (supplied; standard library, Python 3.10+): every vertex pair, the orbit permutations, and 4-clique
  counts, which distinguish the ten. Log: `verify.log`.
- `independent_check.py` (ours): rebuilds U A U from the graph6 files in `../aligned_hybrids` and `../minimal518`,
  checks that it equals the graph6 file, the srg identity for donor and result, |Aut| and orbits (nauty), and bliss
  canonical forms against all 267 other graphs of degrees 518, 555 and 592 in this repository, including
  `../../switching/nl14_nl15`. Log: `independent_check.log`.
- A. Kovaľ's `verify_srg.py`: `koval_verification.jsonl`.
