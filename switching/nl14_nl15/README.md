# Fiber switches of the graphs IX and X (paper, Section 3.4)

42 pairwise non-isomorphic strongly regular graphs that are not vertex-transitive:
37 with parameters (1296, 518, 202, 210) = NL14(36) and 5 with (1296, 555, 234, 240) = NL15(36).
They are not isomorphic to each other, to any Cayley graph in `../../graphs`, to the coset-replacement graphs in
`../../hybrids`, or to the 33 switched graphs of degree 592 in `../non_cayley_68.zip` (bliss canonical forms).

## Coordinates and the switch

Vertex `81*x + t`: x in F2^4 as an integer 0..15, with bits a·(8,4,2,1) of the binary coordinate vector a;
t = 27 t1 + 9 t2 + 3 t3 + t4 for the ternary vector (t1,...,t4) in F3^4. The fiber of t is {81x + t : x}.
(This differs from `../README.md`, which uses 16i + x.) The binary and ternary coordinate vectors are those of
`../../family/fields.py`, read from the files in `../../connsets` by the donor reader below.

Q = H diag(e) H / 16, where H_ab = (-1)^popcount(a & b) and e = -1 exactly on the frequencies `negative`.
U is Q on the fibers of a set S of ternary sites and the identity elsewhere; the new graph is U A U.

- `switch_518_001` ... `switch_518_026`, `switch_555_027` ... `switch_555_031`: S = {t : normal · t != 0 mod 3},
  the fibers off the hyperplane with normal vector `normal`. |Aut| = 2592, orbits 432 + 864.
- `plane_518_01` ... `plane_518_13` (11 graphs): donor IX.18, the subgroup B of order 9 of F3^4 spanned by the
  listed `subgroup` points; number the 9 cosets of B in order of their first element t = 0, 1, ...; S is the union
  of the cosets whose bit is set in `mask`. |Aut| = 432, 864 or 1728, with 9, 5 or 3 orbits.

Donors (`source` in `manifest.json`): `srg1296_518_202_210_classN` is IX.N; `class_00N` at degree 555 is X.N
(X.9, X.10, X.17, X.35, X.36). Their labelled connection sets in the coordinates above are the files
`degree555/class_NNN.txt` of the degree-555 release (campaign workspace); `independent_check.py` reads them from
there, and checks by canonical form that each gives the stated graph X.N.

## Checks

- `verify_archive.py` (supplied with the graphs; standard library, Python 3.10+): every graph6 bit, degree and
  every unordered vertex pair (35,244,720 pairs), the binary and ternary translations used for the orbit
  multiplicities, and 4-clique counts on orbit representatives, which distinguish all 42. Log: `verify_archive.log`.
- `independent_check.py` (ours; numpy, python-igraph, pynauty): rebuilds each donor from `../../connsets`, forms
  U A U with explicit 1296 x 1296 matrices, checks that it is a 0/1 matrix equal byte for byte to the graph6 file,
  checks A^2 = kI + λA + μ(J - I - A), checks by bliss that the donor is the stated IX/X graph, and compares
  canonical forms with all 225 graphs of degrees 518, 555 and 592 already in this repository.
  |Aut| and orbits from nauty. Log: `independent_check.log`.
- `plane512.log`: all 512 unions of cosets of B for IX.18 are admissible; they give exactly 14 isomorphism classes
  (IX.18, two of the hyperplane switches, and the 11 `plane_518_*` graphs). Script `plane512.py`.
- `koval_check.py`: A. Kovaľ's unmodified `verify_srg.py` on every graph; reports in `koval_verification.jsonl`.

`as_run/` contains the construction scripts and logs as run in the campaign workspace (they import modules
from that workspace and are given for the record).
