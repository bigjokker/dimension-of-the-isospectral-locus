# Verification guide

[Article](paper.pdf) · [Companion note](example-165.pdf) · [Main instructions](README.md) · [Programs and sources](SOURCES.md)

Use Python 3.11 or later in the folder containing `paper.pdf`. The commands are offline and use only the standard library. They do not write results into the folder. An exception or nonzero status signals a problem. Save the command, Python version and full diagnostic if reporting an issue.

## 1. Files and examples

```text
python -I -B audit.py
python -I -B examples.py
```

The first prints `PASS 22 file hashes`. It checks every required entry against [SHA256SUMS](SHA256SUMS). Extra local files are ignored. To authenticate a distribution, compare the archive digest with a trusted external record as well.

The second prints

```text
Residues in the two directions 32 32
Parity example, diagonal x and both bc entries 5 2 -5/2
Integral second matrices in paired sample 128 of 256
Rank 5 two classes at 7 one at 7 and 15
Rank 6 two classes at 10 one at 10 and 21
Rank 7 two classes at 14 one at 14 and 28
Rank 8 two classes at 19 one at 19 and 36
PASS
```

This checks the sign switch on the actual residues modulo four, the parity example and a constructed sample with both parities. It also checks that the partner returned in each dimension matches the displayed second lattice after a whole-block sign and an integer change of basis. The sample count 128 illustrates an index-two condition. The proof of the asymptotic statement is on [pages 23–25](paper.pdf#page=23).

### Crossings and three or more classes

```text
python -I -B four.py
```

```text
Crossing [32, 32] normalized exchanges 0
Residues 4096 per member 64
Sign counts and frequencies [(0, 3888), (2, 192), (8, 16)]
Different sign classes 4 stabilizer sizes [2, 2, 2, 2]
PASS
```

The first line tests the two coordinate changes on [page 26](paper.pdf#page=26) and rules out all eight exchanges by signs after fixing the last sign positive. Extra coordinates are free. The other lines test the four lattices on [page 27](paper.pdf#page=27) in rank six. For each of the 4,096 labelled residue vectors the program compares the number of signs giving membership. Exactly 192 vectors admit two signs and 16 admit all eight, giving 512 occurrences per lattice as required. No sign carries one lattice onto another. The argument about positive boxes in the article converts that calculation into statements about isometry classes for varying metrics.

## 2. A Gram matrix with real entries

```text
python -I -B rigidity.py examples/two.json
python -I -B rigidity.py examples/one.json
python -I -B rigidity.py examples/rational.json
```

Each file is a nonempty JSON array of symmetric matrices of the same order n ≥ 5. The first is positive definite. Use integers or quoted fractions such as `"-7/12"` with positive denominator. The matrices are the coefficients of one Gram in a lattice basis. For instance, if they are A, B and C in that order, [the example](examples/two.json) represents A + √2 B + √3 C.

The conclusions hold for any positive definite combination whose real multipliers are independent over the rationals. The user supplies those hypotheses. If multipliers satisfy rational relations, collect the coefficients in a rational basis of the actual numbers first. To put a positive definite coefficient first one may choose a positive rational linear combination and complete it to a new rational basis of the same span. The programs use exact arithmetic throughout. Floating point approximations cannot establish the hypothesis.

For example, to use A + √2 B + √2 C instead of A + √2 B + √3 C with the matrices of `two.json`, submit just two matrices, A and B+C. This input has entry rank two and closure dimension five. The test returns `inconclusive`. Sending three matrices would ask a different question.

| File | Entry rank | Closure dimension | Bound | Status |
|---|---:|---:|---:|---|
| [two](examples/two.json) | 3 | 7 | 7 | two |
| [one](examples/one.json) | 3 | 15 | 7 | one |
| [rational](examples/rational.json) | 1 | 1 | 7 | inconclusive |

For `two`, inspect the certificate. Its `U` and `V` are four times the line and plane projections. The column u is (2,0,0,−1,0) transposed and the row v is (0,−1,−1,0,0). Set S = I + uv/2. Applying Sᵀ A S, Sᵀ B S and Sᵀ C S gives an explicit Gram for the other class with the same three multipliers. [Proposition 6](paper.pdf#page=16) explains why this works. In order five either plane may be used and different permitted rows and columns can give different bases of an equivalent partner.

The `rational` example really has a nonisometric partner, by the parity check. The closure test alone gives no count for it. Do not treat `inconclusive` as a negative answer.

## 3. Exact witnesses without a search through the whole spectrum

```text
python -I -B finite.py
python -I -B finite.py --json
```

The first prints

```text
Rank 5 parity 0 p 37 base 10373734400 shifts 3904
Rank 5 parity 1 p 37 base 10373734400 shifts 3904
Sufficient squared length 70504310304317745854649430453744773086951259733353175528805118624399360000000000000000
PASS
```

The second prints [the two records](examples/finite5.json), including `ambient`, `first` and `second`. The two marked Grams are obtained by the bases for the congruences on page 3. Each first Gram has integral inner products. Exactly the record with parity 1 has a second Gram with a nonintegral inner product. All its squared lengths are still integers.

For each record the program tests 32 cosets in each member and 61 shifts per coset. It recovers every within-block product on the tested vectors by signed digit extraction from the scalar length. These 3,904 decodes exercise only the coset-step vectors of the two given lattices. They do not prove the separation condition, the agreement of the length lists through H or anything about other competitors. Those are proved in [Theorem A.1](paper.pdf#page=32) of Appendix A: even an arbitrary real competitor of the same rank with the stated lengths through H has to come from the block signs. The proof uses the square lemma and does not require enumerating the extremely long length list through H. No optimality of H is claimed.

Try `python -I -B finite.py --dimension 6` for a larger example. At higher ranks the check uses the same shifts but samples the extra coordinates at one fixed value. The witnesses grow rapidly. Very large inputs may be slow.

## 4. The companion note: one pair from its spectrum

```text
python -I -B det165.py
```

prints

```text
Rank, proposed, tested, retained
2 5 3 2
3 50 15 10
4 1750 628 22
5 31150 31150 172
Fractional-row checks 5
Group sizes and frequencies [(1, 92), (2, 4), (3, 24)]
Integral rows and classes 172 12
Intervals by final minimum [(7, 4), (8, 24)]
PASS
```

in a few seconds. The optional unpruned run

```text
python -I -B det165.py --no-reduction
```

takes about a minute and prints

```text
Rank, proposed, tested, retained
2 5 5 3
3 75 75 51
4 8925 8925 296
5 429800 429800 1600
Fractional-row checks 48
Group sizes and frequencies [(1, 896), (2, 64), (3, 192)]
Integral rows and classes 1600 12
Intervals by final minimum [(7, 64), (8, 192)]
PASS
```

Both runs reach the same twelve classes and the same two intervals. `python -I -B det165.py --json` prints one JSON object with the keys `stages`, `exceptional`, `group_sizes`, `classes`, `integral` and `intervals`. Each `integral` record has `gram2`, `reference` and `matrix`: with P the matrix and R the named reference, Pᵀ R P equals `gram2`. Each `intervals` record has `d`, `start`, `stop` and `matrix`; the reference is A or B on page 7 of the note, and the same matrix works at both endpoints, which are listed in increasing parameter order.

Conventions:

- The program checks fixed data. It is a demonstration of one finite calculation, not a verifier for user input; `rigidity.py` and `audit.py` are the programs that read files.
- All matrices in the note and the program are **twice** the frequency Grams. The first frequency Gram is Q* on [page 23](paper.pdf#page=23) of the article, with determinant 165, so the doubled Grams have determinant 5280. A bound M for a doubled Gram means squared length M/2.
- Counts include both signs of every nonzero vector. The tables list one vector of each antipodal pair.
- At 79 observations the shell of squared length 9 is only partly observed. The lengths below 9 are then known with exact multiplicity.
- The coordinate called z in the note is called w in the article.

The proof in [the note](example-165.pdf) explains why these finite data cover all real competitors. It does not depend on the classification of the article.

## 5. Inputs that are refused

Each of the following stops with exit status 2 and a one-line message beginning with the program name.

| Command | Message after `error:` |
|---|---|
| `python -I -B rigidity.py` | the following arguments are required: coefficients |
| `python -I -B rigidity.py F` with a nonsymmetric matrix in F | asymmetric matrix |
| … with a decimal entry such as `2.5` | use integer entries or quoted fractions with positive denominators |
| … with a first matrix that is not positive definite | the first matrix must be positive definite |
| … with matrices of order four | expected a nonempty list of matrices of order at least five |
| `python -I -B finite.py --dimension 4` | the dimension must be at least five |
| `python -I -B det165.py --bogus` | unrecognized arguments: --bogus |

To see the integrity check refuse a changed file, copy the folder, add one byte to `README.md` in the copy and run `python -I -B audit.py` there. It stops with `ValueError: Changed file README.md` and exit status 1.

## 6. Build the articles

Copy [paper.tex](paper.tex) and [example-165.tex](example-165.tex) to fresh directories. With Tectonic 0.17.0 run `tectonic paper.tex` and `tectonic example-165.tex`. For the reference build use UTC, `SOURCE_DATE_EPOCH=1798243200` and `tectonic --only-cached paper.tex`, likewise for the note, with the TeX files already cached. Other font versions, engines or build dates may give different PDF bytes. Reading the papers and running the checks require no TeX installation.
