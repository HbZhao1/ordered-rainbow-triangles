# Verification for *An Erdős–Hajnal conjecture on ordered rainbow triangles and its applications*

The programs check the finite inequalities and the coverage of the orders used in the paper. Their inputs are included here. The mathematical reductions and the justification of the bounds appear in the article and the accompanying [verification supplement](../verification-supplement.pdf).

## Full run

Use Bash, Python 3.10 or later (standard library), and GNU g++ with C++17 and signed 128-bit integer support. The reference run used Linux x86-64, g++ 14.2.0, Python 3.12.16. Keep assertions enabled. Run both commands from `verification/`. The paths in `SHA256SUMS` are relative to this directory.

```bash
sha256sum -c SHA256SUMS
JOBS=8 bash reproduce.sh
```

The script writes to `rerun/` and exits on the first failed comparison or assertion. Set JOBS to the desired number of simultaneous single-order tests. The default is one. The last line of a successful run is `Full recomputation passed.` The script recompiles all C++ programs. It compares the small-order and class-size logs and the generated interval file byte for byte. It checks the interval certificate independently, runs the rational checks, recomputes the worked example and reruns the local tests. The final pass compares every field on all 339 lines with `boxes.log`.

The script `python3 check_constants.py` provides a short preliminary check of constants, order coverage and the format of the saved logs. It does not rerun the finite searches.

## Reading the computations

| Paper | Code and data | Acceptance criterion |
| --- | --- | --- |
| Section 2 | Lemma 2.4 and `check_constants.py` | Lemma 2.4 covers orders 1–9. The finite set S has size 100. |
| Section 5.1, Lemma 5.2 | principal.py, principal.log | The endpoint bounds hold. The minima of the two quadratic forms exceed 0.00385 and 0.00009, respectively. |
| Sections 5.2–5.3 and Appendix C.1 | classes.cpp, class_intervals.csv, class_sizes.log | Every required integer K is covered and the final line reports misses=0. |
| Appendix C.1 | verify_intervals.py, verify_intervals.log | The independently checked intervals partition the required sets. Every class-size triple satisfies the desired estimate or is excluded. |
| Appendix C.2 | verifyclasses.py, classes.log | Positive margins for the three cut bounds, the preliminary bound and the bound on the total mass of wrong pairs. |
| Section 5.4, Lemma 5.6 | star.py, star.log, check_constants.py | The minimum over the three endpoints is 0.007586, greater than 0.0075. |
| Appendix A, Lemma A.1 | unified.cpp, unified.log | Of 4,168,199 candidate tuples, 17 require the refined linear test. All are excluded. |
| Appendix B, Lemma 2.5 | boxes.cpp, replay.py, boxes.log | All 339 orders reproduce exactly. The terminal failure count on every grouped line is zero. |
| Appendix B example | example391.py, example391.log | An independent enumeration at order 391 reproduces both price minima and the claimed bound. |
| Entire paper | check_constants.py, constants.log | The two finite sets partition orders 10 through 448, and the class tests also cover all 551 orders from 449 through 999. |

## Reading Appendix A

The integer score cost and the loads on directed paths are computed in unified.cpp. The first pass maximises the term L(h) over the full interval and allows the full budget. A tuple counts once toward the total even if several choices of W are tried. The second pass retains each h and uses the joint constraint on a high count and the charges. All 17 refined tuples are excluded by the same linear test. The proof of the test is in Appendix A. The program does not enumerate colourings.

## Independent check of the class-size certificate

```bash
python3 verify_intervals.py
```

This uses only the Python standard library and `class_intervals.csv`. The CSV contains parameters, not numerical conclusions. It gives n, K0, K1, a million times theta, twice m, q and H0. The verifier reconstructs g, the loss budget, the admissible orders, the integer K ranges and every bound. It uses arbitrary-precision integers, with a different scaling and method of grouping than the C++ search. In `class_sizes.log`, B8 is eight times the loss budget. To regenerate the file without the other tests, run

```bash
mkdir -p rerun
g++ -std=c++17 -O3 classes.cpp -o rerun/classes
./rerun/classes >rerun/class_sizes.log 2>rerun/class_intervals.csv
cmp class_intervals.csv rerun/class_intervals.csv
```

## Local tests and resuming a run

To repeat an individual order assigned to Appendix B, for instance 391, or resume that part after an interruption, run

```bash
mkdir -p rerun
g++ -std=c++17 -O3 -march=native boxes.cpp -o rerun/boxes
python3 replay.py --exe ./rerun/boxes --output rerun/checked --orders 391
python3 replay.py --exe ./rerun/boxes --output rerun/checked --resume -j 8
```

The 35 direct lines in `boxes.log` use the tournament or deletion bound. Each remaining line begins with seven inputs. These are the refinement parameter for the central bad-cycle count, the grouping parameter for the edge bad-cycle count, the two widths of the principal neighbourhoods, the initial grouping coefficient for the central bad-cycle count, the percentage for the uniform part of the allowance, and the order. For each of the 304 orders requiring the local bound, the sixth input is `100λ` in [0, 100]. The value of λ in (23) is fixed across all centres of that order. The price vector in (25) may vary from case to case. The field `nfails` counts coarse tests requiring refinement. The terminal field `failures` decides acceptance. The script `replay.py` uses the seven inputs to recompute the other fields. A full run uses no cached outputs. The reference totals are 1,373,839 initial groups, 24,041 groups requiring refinement and 1,871,963 trials including the retries.

The arguments retain a superset of possible local configurations. An inconclusive test would give no counterexample. The C++ square-root estimates are corrected by integer comparisons. The numerical comparisons in principal.py and star.py use exact rational numbers.

## Optional cross-checks in this revision

The following three tests are separate from reproduce.sh. Run them in this directory after unpacking the archive.

* Run `python3 audit_paths.py` to replace the jumps through j in Appendix A by direct tests of each j. The temporary build must reproduce unified.log. It shares the remaining tests with unified.cpp.
* Run `python3 audit_ranges.py` to replace the class-size pruning in Appendix B by direct scans over a,b,P,Q on orders 10 through 50. This uses the grouped profiles, candidate lists and prices of boxes.cpp.
* Run `python3 audit_overlap.py` to check algebraic identities and endpoint calculations in the proof of the overlap bound (Lemma 5.6). Only this optional script needs SymPy. Its assertions use exact arithmetic, although the console prints selected values as decimals.

The optional tests check specific steps of the mathematical argument and implementation. The estimates that pass from an arbitrary extremal colouring to these numerical conditions remain part of the proof in the article.
