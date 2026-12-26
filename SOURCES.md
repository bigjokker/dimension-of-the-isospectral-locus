# Sources and scope

The [article](paper.pdf) and the [companion note](example-165.pdf) contain the proofs. These notes indicate which parts to compare with the references. No bibliography item is needed to run the checks.

## Background

- S. A. Wolpert, [The eigenvalue spectrum as moduli for flat tori](https://doi.org/10.1090/S0002-9947-1978-0514879-9), 1978. This is the starting point for the generic uniqueness question.
- E. Nilsson, J. Rowlett and F. Rydell, [The isospectral problem for flat tori from three perspectives](https://doi.org/10.1090/bull/1770), 2023. See also [Proposition 6.5 in the preprint](https://arxiv.org/pdf/2110.09457#page=37). The qualitative statement that the exceptional set is locally a finite union of rational linear spaces is credited there and to Wolpert. The dimension calculation here uses a local equality graph and an algebra of symmetric matrices.
- G. Mårdby, J. Rowlett and F. Rydell, [Three’s company in six dimensions](https://doi.org/10.1090/proc/17579), 2026. Larger collections with one spectrum can occur. The two-class conclusion here has a dimension hypothesis on the coefficient algebra.
- bigjokker, [Prescribing the number of lattices with a common theta series](https://doi.org/10.5281/zenodo.25651575), preprint, version 1.0.0, 2026, Section 2. A related construction separates coordinate squares. [Theorem A.1](paper.pdf#page=32) here treats arbitrary block sizes and recovers products within each block. Its proof is included in full in Appendix A.

## How the parts depend on each other

- Theorems 1–3 are proved on pages 3–25 and in the examples that follow. No computer calculation is used.
- [Appendix A](paper.pdf#page=32) is logically independent of the main text: its theorem and proof use none of the results of the main text, and the main text does not use it. Only its final application on page 35 uses the main text: the model and its sign rule on page 3, the example on page 23 and the count of sign classes on pages 12–13.
- The [companion note](example-165.pdf) is independent of the classification in the article. It treats one integral pair, Q* of [page 23](paper.pdf#page=23), and proves its own spectrum comparison.

## Programs

| File | Role |
|---|---|
| [rigidity.py](rigidity.py) | Rational row reduction, Jordan closure, common block projections and the binary criterion |
| [examples.py](examples.py) | Sign classes, the integral parity example and changes of basis |
| [finite.py](finite.py) | Explicit Gram matrices of Appendix A and a bounded test of the decoding step |
| [four.py](four.py) | Check of the crossing and the higher multiplicity example on [pages 26–27](paper.pdf#page=26) |
| [det165.py](det165.py) | The finite calculation of the companion note, with all changes of basis |
| [audit.py](audit.py) | Package checksums |

The four lattices on [page 27](paper.pdf#page=27) also appear in separate work of the author on three orthogonal blocks. Here they are used solely to establish sharpness of the geometric and counting bounds. Their construction and the proof of those bounds are self-contained.

The programs, TeX sources and JSON data are supplied with this edition. The [examples](VERIFY.md) come from the constructions in the text. No external database, lattice package or solver is used. Every length in these programs and data files is a squared length. The arithmetic conventions, domain of each test and expected outputs are in the [verification guide](VERIFY.md).

The author used AI assistance. Internal mathematical and software checks do not amount to outside human review. There has been no independent human referee report. The manuscript makes no claim of priority.
