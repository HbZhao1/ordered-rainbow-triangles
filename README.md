# Ordered rainbow triangles

Computational supporting material for *An Erdős–Hajnal conjecture on ordered rainbow triangles*.

The programs verify the finite inequalities used to prove the extremal count and the structural result. The paper supplies the mathematical reductions. The [verification supplement (PDF)](verification-supplement.pdf) explains the local tests and the class-size certificate in Appendices B and C. All inputs and reference outputs are included.

## Quick check

From the repository root on Linux or in a Linux shell under WSL, run

```bash
cd verification
sha256sum -c SHA256SUMS
python3 check_constants.py
```

Each file in the manifest should report `OK`. The last line of the Python output should read `Uncovered orders: 0.` This checks constants, coverage and the format of the recorded results. The finite searches are run separately below.

## Reproduce the computations

In the same `verification/` directory, run

```bash
JOBS=4 bash reproduce.sh
```

Use Bash, Python 3.10 or later with assertions enabled, GNU g++ with C++17 and signed 128-bit integers, and the standard Linux comparison utilities. No third-party Python package is needed for the main run. Set `JOBS` to the number of parallel local tests to run. Generated files go to `verification/rerun/`. The last two lines of a successful run are

```text
All 339 assigned orders matched boxes.log.
Full recomputation passed.
```

## Check individual parts of the argument

| Part of the paper | What to inspect |
| --- | --- |
| Sections 3–6 | [Principal roles](verification/principal.py), [class sizes](verification/classes.cpp), [cut estimates](verification/verifyclasses.py) and [overlap bounds](verification/star.py) |
| Appendix A | [Integer path count](verification/unified.cpp) and [reference output](verification/unified.log) |
| Appendix B | [Local tests](verification/boxes.cpp), [input parameters and outputs](verification/boxes.log), [replay script](verification/replay.py) and [the example for order 391](verification/example391.py) |
| Appendix C | [Interval certificate](verification/class_intervals.csv) and [independent verifier](verification/verify_intervals.py) |

See the [detailed instructions](verification/README.md) for the checks associated with each result, how to resume an interrupted run and three optional cross-checks. Only the optional algebra check uses SymPy.

Keep the original file names and LF line endings. The checksum and output comparisons are byte-sensitive. If a Git client converts line endings, download the source ZIP for the relevant release and extract it in the Linux environment.
