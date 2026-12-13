# Symmetrizing binary matrices at multiplicities three and four

Reproduction software for the paper by Yuta Kawakami, University of Tsukuba. The mathematical proofs are in the paper. The programs test the constructions on finite instances and reproduce the application to orders 22 and 23.

## Guide

The four-point construction is in `construction.py`, its odd signed variant in `signed.py`, and the small-width algorithm in `width.py`. The group and walk tests are in `extremal.py` and `walks.py`. A second, direct census is in `crosscheck.py`. No computation of the unrestricted order-23 maximum is part of this repository.

## Replay

Use Python 3.12 without optimization. If needed, install the full Python dependencies in a clean virtual environment with `python3 -m pip install -r requirements.txt`. Run from the directory containing this file. All checks are local. The core checks require only the standard library.

```sh
python3 -B verify.py
```

A complete run also needs python-flint, python-sat (Minisat22), NumPy, nauty labelg, Lean with Std, and the external [designs_r2.txt](https://github.com/aliuyar1234/verified-math-bounds/blob/7bdce586f74c07e5524e6fa5fb6d8196cdc5a15c/179-hadamard-maximal-det-23/designs_r2.txt) of Ali Uyar. Supply an absolute executable path or a command on PATH. Replace the data path by the local file.

```sh
python3 -B verify.py --full --labelg labelg --designs /path/to/designs_r2.txt --lean lean
```

Versions used here were Python 3.12.16, python-flint 0.9.0, python-sat 1.9.dev25, NumPy 2.5.5, nauty (local build header 2.9.1) and Lean 4.32.2. The design file must have SHA-256 `2dfa4724ecf2aaa9b90141de3a2c02668a7e07ec19b36393302bd37ef43ad289`. No archive of the previous order-23 search is needed. The verifier checks SHA256SUMS before any test, compares each selected run with the captured output and reports the fraction of the nine logs actually checked. The Lean log may vary across Lean versions.

## Second census

With NumPy, labelg and the same external input, run the independent census and compare its output.

```sh
python3 -B crosscheck.py /path/to/designs_r2.txt /path/to/labelg > direct.out
diff -u crosscheck.log direct.out
```

This separate check canonically labels all 7,406 rooted matrices and their transposes, searches column bijections directly by enforcing symmetry on assigned pairs, and encodes diagonal entries using a distinguished vertex. It does not import the main verification modules. Expected counts are 1,258 independent classes, 90 transpose-fixed classes, and 140 simultaneous types for the binary matrices. For the normalized sign matrices the corresponding counts are 14, 6 and 12.

## Data provenance

The public [report, sections 9.3 and 9.4](https://github.com/aliuyar1234/verified-math-bounds/blob/7bdce586f74c07e5524e6fa5fb6d8196cdc5a15c/179-hadamard-maximal-det-23/R2_REPORT.md#L1671-L1705) accompanying [Ali Uyar's preprint](https://doi.org/10.5281/zenodo.25122096) supplies the prior optimality and completeness claim, including the 14, 6, 1,258 and 90 counts. The input itself is external and remains subject to its original terms. The tests in this distribution classify symmetrizations of those data. They do not establish external completeness.

The four negative examples in extremal.log use one-based representative numbers and zero-based row and column numbers in the normalized input. The four factors in each test are in the order of the displayed determinant product in the paper.

## Scope of the nine checks

| Log | What is tested |
|---|---|
| minimal | Two-active-cell patterns and the order-12 negative example. The paper proof also works without this enumeration. |
| small | Width-three algorithms versus brute force up to order five. Test once per row multiset and weight by the number of row orders, representing 33,459,610 labeled matrices within the width bound. Two order-seven cases also test opposite triangle signs. |
| extremal | Derive rooted classes from Uyar's fourteen matrices, compare polarity conjugacy with the linear tests, and verify the four negative certificates. Conditional on the external input for extremality and completeness. |
| walks | Check ranks of detected signature coordinates on the 90 transposable binary classes. Compare odd cycles of square invertible blocks with length-one and length-three walks involving rectangular blocks. |
| sat | Eight positive or negative formulas each in binary and sign variants. Solve the symmetric column map directly from entries after shuffling the sides and, for signs, random flips and normalization. Exact determinants by FLINT up to matrix order 800 only. Larger examples rely on the determinant proof. |
| counts | Enumerate polarities and the side-preserving group by SAT on four ordinary inputs and count simultaneous classes using nauty with the diagonal encoded by a marked vertex. The final input is symmetric. |
| signs | Check all signed transformations relevant to both count identities at order three. On three reduction instances check the isolated padding factors entrywise, fix them, enumerate the remaining permutations, then multiply by the analytic factors. This avoids explicit enumeration of trillions of permutations. |
| quadratic | Compare the interpolation and character-sum step on 500 seeded random binary quadratic systems with brute force. Also test actual duality squares on five small constructed instances with known parametrization. No general-purpose Sylow implementation is claimed. |
| lean | Verify eight finite identities in Square.lean, including the square action, commutator, exact-one condition and local injectivity. These support the reduction and counting arguments in Sections 3 and 4 of the paper. The full theorems have mathematical proofs, without a complete Lean formalization. |

Code to read first is width.py for the tractable side, construction.py for the binary reduction, and signed.py for the sign variant. The checks provide independent challenges to the formulas. None of the asymptotic theorems is inferred from the experiments.
