# Graphs X.1–X.50: the complete matched-triple census for NL15(36) (paper, Proposition 4.6)

The matched-triple search uses fixed axes (model 19, dual zero slice with projective mask 0x9e53b1d6a4) and the action
⟨π, −1⟩. It leaves 72,900 compatible assignments, which fall into 676 orbits under the symmetries preserving the axes.
Completing one assignment per orbit gives 2,700 labeled connection sets. These form 25 isomorphism classes, and with
their duals 50 graphs X.1–X.50 in 25 dual pairs (2k−1, 2k). Every graph has |Aut| = 7776. This count is exact for the
fixed axes and action; other zero rings or actions may give further graphs.

The connection sets are `connsets/srg1296_555_234_240_class1.txt` to `class50.txt`. Classes 1–14 are those of
`../fourteen/`. Each graph is also a Cayley graph of SmallGroup(1296, n): 1 set for n = 3609, 7 for 3608 (generalized
dihedral), 3 for 1881 and 1 for 3050. All 600 sets are in `pds.csv`.

| file | content |
|---|---|
| `pin_orbits.py`, `pin_orbits.log`, `enumerate_pins.py`, `multi_join.cpp`, `census555.py`, `census555.log` | the census as run (the paths refer to the working directory) |
| `export555.py`, `carriers555.py`, `audit555.py` and logs, `verified.json`, `seeds.json`, `pds.csv` | export, regular subgroups, standard-library audit |
| `verify105.py`, `verify105.log` (ours) | Covers all 105 graphs of the release: srg identity, bliss canonical forms (105 distinct, 91 new to this repository), \|Aut\| and vertex orbits. |
| `stage2.py`, `stage2.log` (ours) | Rebuilds the 50 sets in field coordinates, checks the dual pairs (trace pairing), and checks all 600 group-indexed PDSs (differences, plus isomorphism with the class graph). |
| `rings50.py` (ours) | ring types of all 50: only L3–L7 |
| `local_iso.py`, `localiso50.log`, `cospec50.log` (ours) | Proposition 2.6 on the 18 new dual pairs; the local graphs are non-isomorphic |
