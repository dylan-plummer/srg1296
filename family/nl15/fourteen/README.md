# Graphs X.1–X.14: fourteen NL15(36) graphs (paper, Section 3.2 "Matched triples")

The matched-triple search of Construction 3.8 was completed for 81 of the 72,900 compatible assignments at one pair of
zero rings. This gave 14 pairwise non-isomorphic graphs X.1–X.14 in 7 dual pairs (2k−1, 2k). All have |Aut| = 7776
with point stabilizer ⟨π, −1⟩. Fourteen is a lower bound.

The connection sets are `connsets/srg1296_555_234_240_class1.txt` to `class14.txt`. X.1 and X.2 are identical to
Construction 3.8 and its dual.

Each graph is also a Cayley graph of non-abelian groups. SmallGroup(1296, 3608) is the generalized dihedral group of an index-2 subgroup of G, so every Cayley graph of G is also a Cayley graph of it (paper, Remark 4.7); the other groups are specific. Counting connection sets up to automorphisms of the group, each
graph has: 1 in SmallGroup(1296, 3609) = C6⁴, 7 in SmallGroup(1296, 3608), 3 in SmallGroup(1296, 1881) and 1 in
SmallGroup(1296, 3050). That is 168 sets in total, listed in `pds.csv` as 0-based indices into GAP's
`Elements(SmallGroup(1296, gid))`.

## As supplied

| file | content |
|---|---|
| `short_seeds.json`, `seven_pairs.py` | 50 seed masks that rebuild all 14 sets |
| `manifest.json` | the matched-triple index of each class |
| `verify_release.py` | standard-library check of all pairs and dualities; log in `replay.log` |
| `export.py`, `verified.json` | canonization and group orders |
| `verify_pds.py` | GAP check of `pds.csv`; log in `verify_pds.log` |
| `local_groups.py` | the local graphs have automorphism group C6; log in `local_groups.log` |
| `cliques.json` | one maximum clique per graph |

## Independent checks (ours)

| file | what it checks | output |
|---|---|---|
| `check14.py` | Rebuilds all 14 sets with its own field arithmetic. Checks the A² identity, \|Aut\| = 7776 (bliss), that the graph6 files are isomorphic, and that there are 14 distinct canonical forms. Checks the 7 dual pairs (trace pairing), the ring types (L3 to L7), the T0 character sums and \|Stab_mult\| = 2. | `check14.log` |
| `check168.py` | For all 168 sets, checks the difference counts via x·y⁻¹ tables, and that each Cayley graph is isomorphic to the stated X.i | `check168.log` |
| `local_cospec.py`, `local_iso.py` | Proposition 2.6: the local graphs at 0 of D and D* are cospectral. Checked for all 7 X pairs and all 40 IX pairs; in every pair the two local graphs are non-isomorphic (bliss). | `cospec*.log`, `localiso*.log` |
| `cliques14.py` | clique numbers | `cliques.log` |
