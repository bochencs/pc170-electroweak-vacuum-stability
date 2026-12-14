# PC-170 computation log

2026-12-14. The local record was 0.5 dex, minimized. The checker assigns L3 for strict improvement, L2 for equality and L1 for wider valid brackets.

1. Used `mpmath` 1.3.0 with interval precision 35 decimal digits. `trace/search.py` applies secant iteration to the lower endpoint of the propagated F interval, starting at 19.54. It rounds the resulting time down to the 15-place grid and recomputes the state there.
2. Starting from that entire state, solved for the upper endpoint of F starting at 19.68. Rounded this time up and the two field bounds outward. The search estimates before time rounding were 19.584577288281466274 and 19.633495028677092045.
3. Checked the adjacent inward time ticks separately using the official propagation routines. Increasing the left time by 1e-15 gave a lower F bound near -9.31327e-21. Decreasing the right time by 1e-15 with the submitted left time gave an upper F bound near +5.71549e-22. Both lose the required sign. Each submitted field bound is also less than one tick outside the corresponding computed extremum. These are local grid diagnostics, not a proof of global optimality.
4. Ran the unmodified `check.py` on the final submission. The verdict was valid, Grade A, L3, record improvement, objective 0.021273243790363. Captured stdout in both verdict files.
5. Recomputed all 158 steps using only standard-library integer and rational arithmetic. The `-B`, `-BO` and `-BOO` runs produced identical output with SHA-256 `0d5680d470d42f0600b5bbbee849f2b9008301136697868bf2c9769c85537b38`.
