# The dimension of the isospectral locus for flat tori

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25654754.svg)](https://doi.org/10.5281/zenodo.25654754)

**bigjokker · Version 1.0.0 · 26 December 2026**

[Article](paper.pdf) · [TeX](paper.tex) · [Companion note](example-165.pdf) · [Verification](VERIFY.md) · [Explicit Grams](examples/finite5.json) · [Sources](SOURCES.md) · [Citation](CITATION.cff) · [Licenses](LICENSE.md)

A flat torus can share its entire sequence of eigenvalues with a different flat torus. How large is the set where this happens?

In dimension **n ≥ 5**, the locus with a nonisometric partner has codimension **3n − 7**. The article gives the largest family, proves its uniqueness up to changes of basis, and describes the arithmetic of its two members. In dimension five, for example, the Gram matrix has 15 entries on and above the diagonal. The largest exceptional family has seven parameters including scale.

The number of classes can jump. For six-dimensional tori the exceptional locus has dimension ten. The locus with at least three classes has dimension nine, and so does the locus with at least four. The paper gives an explicit nine-dimensional family with four classes. For a suitable rational polytope it also shows that the exponent in the count of marked integral examples with three or more classes cannot be lowered.

## Read the example first

[Page 3](paper.pdf#page=3) describes the two lattices with three congruences. A sign rule pairs their vectors at every length. No fixed sign takes one whole lattice to the other. The spectrum varies along this family. At any one positive metric the number of isometry classes with its spectrum is finite.

| Question | Where to start |
|---|---|
| Why does an upper bound exist? | [The local equality graph and inversion](paper.pdf#page=4) |
| What can I tell from one real form? | [The closure](paper.pdf#page=6) and [the binary test](paper.pdf#page=16) |
| Why is the picture local and finite? | [Keeping every partner in view](paper.pdf#page=19) and [two facts about maximal graphs](paper.pdf#page=20) |
| How do the two classes differ arithmetically? | [The parity calculation](paper.pdf#page=23) |
| How often is the partner integral? | [Counting in a marked compact window](paper.pdf#page=24) |
| Can two largest families meet? | [A crossing in every dimension under consideration](paper.pdf#page=26) |
| Where do four classes occur? | [A nine-dimensional family in rank six](paper.pdf#page=27) |
| How much of one spectrum identifies a pair? | [The companion note on the determinant-165 pair](example-165.pdf) |
| Can finite lists suffice in general? | [Appendix A, a separate construction for arbitrary free blocks](paper.pdf#page=32) |

## Three kinds of statement

- **Parameter counts.** Theorems 1–3 concern families and loci: dimensions, normal forms and asymptotic counts in a compact window. They say nothing about how many eigenvalues a given torus needs.
- **An exact test for one real form.** `rigidity.py` decides between one and two classes for a Gram matrix given by rational coefficient matrices with real multipliers that the user asserts to be independent over the rationals. Below the dimension threshold it can return **inconclusive**, which is not a negative answer.
- **Finite recognition of explicit examples.** The [companion note](example-165.pdf) treats one integral pair in rank five, the pair of determinant 165 on [page 23](paper.pdf#page=23), and finds how many eigenvalues identify it among all real competitors: 79 with the volume given, and without it 95 for finitely many classes and 133 for the pair alone. [Appendix A](paper.pdf#page=32) gives a sufficient, very large finite cutoff for other explicit examples by a separate argument. Neither result is used in the proofs of Theorems 1–3.

## Try the checks

Use Python 3.11 or later. There are no dependencies beyond the standard library.

```text
python -I -B audit.py
python -I -B examples.py
python -I -B rigidity.py examples/two.json
python -I -B finite.py
python -I -B four.py
python -I -B det165.py
```

The third command reads three rational coefficient matrices. Use them with multipliers 1, √2, √3. The entry rank is three, the closure has dimension seven, and there are exactly two classes. The output includes a column and row giving the partner. The fourth command constructs two rank-five examples with explicit finite cutoffs and checks shifts by decoding squared lengths. The fifth checks the crossing and the four lattices using residue classes modulo four. The last repeats the finite calculation of the companion note in a few seconds; `python -I -B det165.py --no-reduction` repeats it without the speedup in about a minute. The [verification guide](VERIFY.md) lists every expected output.

The general test for an individual form takes no approximate eigenvalues. The finite construction of Appendix A uses different hypotheses and gives a sufficient cutoff, not an optimal one. All the mathematical results are proved in the article and the note. The programs are optional checks.

For the arithmetic counts the Gram matrix is marked, the window stays away from degeneracy and integral means integer inner products. If the leading count is positive, requiring a second integral class halves its leading term. The conclusion need not describe unmarked counts. Nothing here bounds all possible fibre sizes below the dimension threshold.

## The companion note in brief

- It concerns the frequency Grams: the eigenvalues of the torus are 4π² times the values of the Gram on integer vectors, and the note divides by 4π². The first Gram is Q* of [page 23](paper.pdf#page=23), of determinant 165. The two Grams are those of the lattices L+ and L− in the basis of the article, with n = 5.
- Its tables and `det165.py` list **twice** these Grams (determinant 32 · 165 = 5280), so all matrix entries are integers. A bound M for the doubled Gram in the program means squared length M/2.
- The counts in the note include both signs of each nonzero vector; its tables list one vector of each antipodal pair. At 79 entries the shell of squared length 9 is only partly observed.
- The note names the last coordinate z where the article writes w.

## Credits

The author used AI assistance in the research, proof writing, programming and testing. Review has been internal and AI-assisted. There has been no independent human referee report.
