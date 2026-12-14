# PC-170 | First downward zero of the effective quartic

For every point in the specified five-coupling rounding box at 173.35 GeV, the first downward zero lies in

$$
10.771163744774821 < \log_{10}(h/\mathrm{GeV}) < 10.792436988565184.
$$

The common enclosure has width **0.021273243790363 dex**, a **95.7453512419274%** reduction from the registered 0.5 dex benchmark. The official verdict is **Grade A, L3**, the highest milestone in this checker.

`submission/bracket.json` is the entire submission. `Proof.md` derives the certificate. The calculation uses the fixed real one-loop large-field prescription with two-loop running in Landau gauge. The rounding box is not an experimental confidence region; the zero does not determine a tunneling lifetime.

## Reproduce

Run from this directory. The first check uses only Python 3's standard library and recomputes the enclosure with integer arithmetic.

```sh
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 LEAN_NUM_THREADS=3
python3 -B verify.py
python3 -BO verify.py
python3 -BOO verify.py
shasum -a 256 -c SHA256SUMS
```

For the official check and optional endpoint search, set `VERIFIER` to the task's `tests/verifier` directory and use Python with `mpmath` installed.

```sh
python3 -B "$VERIFIER/check.py" submission
python3 -B trace/search.py "$VERIFIER"
```

`check_output.txt` and `trace/checker_verdict.json` hold the same single-line official output. `log.md` records the search and numerical checks.
