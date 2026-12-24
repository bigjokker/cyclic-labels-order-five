# Reading and testing the proof

[Paper](paper.pdf) · [Setup](README.md) · [Expected output](EXPECTED.txt) · [Program entry point](check.py)

There are three different checks. `integrity.py` checks the copy, `check.py` regenerates the finite cases, and the mathematical proof explains why those cases suffice. A matching digest alone establishes only that the listed files match the supplied manifest.

## Where to look

| Pages | Computation | What to check on paper |
|---|---|---|
| 1–2 | [check.py](check.py), `examples` | How does an interval of weights recover the label counts? Why are the five multipliers restricted? |
| 3 | [charts.py](charts.py) | Verify the integral changes of coordinates, the cited perfect cones and the height bound on their boundaries. |
| 4 | [cones.py](cones.py) | Why do intersections of contacts include tied minima and generators of level zero? |
| 5–6 | [prime.py](prime.py) | Why can the zero patterns be generated at 31? Can the complementary five lines complete an orbit selection? |
| 7 | Argument using parity | Why does a cycle of maximum edge weights force a shift isometry on the original labels? |
| 8–10 | [small.py](small.py) | Why must one row survive all shells? Why do the oriented sums give the desired map at 11? |
| 11–12 | Worked calculations and setup | Reconstruct the positive cycle and check why choosing a fresh lift on each shell fails. |

Throughout, a norm is a squared length. A visible shell consists of vectors of one norm with nonzero label modulo the detecting prime. Counts in the main tables are for antipodal lines. Each such line represents the pair of vectors *v* and −*v*.

## 1. Small examples

```sh
python -I -B check.py --group examples
```

**31.** On the five vertices of a pentagon, use labels 1, 2, 4, 8, 16 and weight the sides 2 and the diagonals 3. Rotation doubles the labels and preserves the weights. Page 11 recovers this shift from the short vectors. Next, use the perturbed weights on page 2. All first-shell counts at norm 8 still match. At norm 10 only the two lines labelled 3 and 12 up to sign occur. Doubling 3 would require a line labelled 6 up to sign.

**25.** In chart A, fix the last potential at zero. In the order 01, 02, 03, 04, 12, 13, 14, 23, 24, 34 use the weights

```text
10  4  3  3  4  3  3  6  6  8
```

Use the row (5, 1, 21, 9, 14) modulo 25. It sums to zero modulo 25. Discard labels divisible by 5. The printed **tag** is the smaller of the two residues of a label and its negative, reduced to the range 0 through 24.

At norm 20 each of 1, 4, 6, 9 and 11 occurs twice among the vectors, including both signs. Multiplication by 6 cycles the tags. At norm 24 only two vectors occur, with residues 2 and −2. Both have tag 2. Tag 12 is absent, so balance fails. Checking the box from −4 to 4 suffices through norm 24. Any coordinate outside has difference at least 5 from the fixed vertex, and even the lightest edge has weight 3.

The last line of this command is `PASS examples`. Each other group below also runs these controls.

## 2. Large primes

```sh
python -I -B check.py --group prime
```

For Finite check 4 the printed tuples give, in order, the maximum absolute basis minor, zero patterns, symmetry representatives, sets of five, sets of ten, five-subset incidences, passing incidences without zero rays, passing incidences with zero rays and surviving whole sets. The D minor bound 8 uses the integral basis on page 3. Computing in four ambient coordinates instead multiplies these determinants by 8.

A five-subset is counted once per contact set containing it. For example, A has 975 sets of five and 20 of ten, giving 975 + 20 × 252 = 6,015 incidences. A passing subset still needs the geometric contact conditions and a compatible completion if the set has ten lines.

**Why a common root matters.** In one D complement the two relation polynomials for a particular signed assignment are

```text
2 − X + X² + 2X³
X − X² − 2X⁴
```

Both products over the primitive fifth roots are 41. Among the primitive fifth roots modulo 41 the first polynomial vanishes only at 18 and the second only at 10. No single root works. This small calculation reproduces the distinction made by `possible` in [prime.py](prime.py).

```python
roots = [x for x in range(2, 41) if pow(x, 5, 41) == 1]
assert [x for x in roots if (2-x+x**2+2*x**3) % 41 == 0] == [18]
assert [x for x in roots if (x-x**2-2*x**4) % 41 == 0] == [10]
```

The full program checks every signed assignment. All 48 exceptional D incidences with a zero ray fail the complementary selection test.

## 3. Eleven and powers of five

```sh
python -I -B check.py --group small
```

For Finite check 5 read each tuple as row orbits, first sets, first label incidences, second sets, second label incidences, maps, third-shell exclusions, leaf cases, split cases and shear cases. The last three entries add up to the **Lines** column of the paper.

The word `higher` covers exponents at least three. The order-five action on primitive labels then reduces to the identity modulo 25. The five labels of each orbit reduce to the same class, so its count must be divisible by five. The test for exponent two instead checks the actual permutation by 6. The normalized lift selected at the first shell must still work at the next one. Page 11 shows two lifts that pass different shells.

At every contact calculation the **first** generator entry is the new shell level. Only the remaining entries are metric weights. For positive definiteness, [cones.py](cones.py) tests the support of those weights. Earlier conditions can be weakened during recursion. This is safe for an exclusion because it enlarges the set being checked. The map and line arguments must also hold throughout the corresponding regions.

## 4. Full run and failure tests

Run `python -I -B check.py` and compare the complete output with [EXPECTED.txt](EXPECTED.txt). Expect `PASS all` and exit status zero. The program has fixed reference counts in its source and never reads the transcript. It asserts intermediate identities as well as comparing counts.

* In a disposable copy, change 5838 to 5837 in the expected D counts in `check.py`. Run the prime group. The count comparison should raise `AssertionError` and return a nonzero status. The integrity check should also reject the changed file.
* With an unmodified copy, `python -I -B -O check.py` should exit early with “Assertions must be enabled”. Optimization would suppress checks needed for this proof.
* Use a fresh unmodified extraction for any comparison you intend to report.

## 5. Rebuilding the document

[paper.pdf](paper.pdf) is supplied. To typeset it, place [paper.tex](paper.tex) alone in an empty directory and run `tectonic paper.tex`. We used Tectonic 0.17.0. The first build may need a TeX package download. A cached installation can use `tectonic --only-cached paper.tex`. Check the twelve pages, formulas, links and tables. Fonts, TeX versions and timestamps can change the PDF bytes.

To verify the distributed files run `python -I -B integrity.py` before making changes. The manifest omits itself. Extra local files are ignored. If a listed file differs, preserve the report and test a fresh download.
