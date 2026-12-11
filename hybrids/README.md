# Coset-replacement graphs (paper, Lemma 3.11, Corollary 3.12 and Section 3.4)

These graphs were found by GPT 6.2 Astra (OpenAI).

The lemma: if two regular PDSs D1, D2 with the same parameters agree outside a subgroup H, then choosing D1 or D2
independently inside each coset of H (and keeping the common edges between cosets) gives a strongly regular graph with
the same parameters.

- `aligned_hybrids/`: 10 graphs with parameters (1296,518,202,210), 23 with (1296,555,234,240) and 2 with
  (1296,592,268,272). The donors agree outside a subgroup of index 2 or 3, or of index 4 at degree 518.
- `minimal518/`: 20 further graphs with parameters (1296,518,202,210), from index-4 subgroups.

Each `manifest.json` gives both donor connection sets in a common labeling and the coset choices. Each `verify.py`
(standard library only, run from this directory) checks every graph6 bit and every vertex pair.

None of the 55 graphs is vertex-transitive. Their automorphism groups (orders 2592, 3888 and 10368, computed with
nauty and bliss) have at least two orbits. Our independent check is `../family/nl15/fifty/verify105.py`: srg identity,
canonical forms and automorphism orbits.

- `switched_hybrids/`: 10 further graphs (6 at degree 518, 4 at degree 555), obtained from these by switching binary
  fibers (paper, Section 3.4); see its README.
