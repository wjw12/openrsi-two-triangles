# Calculation log, 17 December 2026 UTC

- Started from two prior six-site negative controls and an existing absolute-weight sampler. An earlier curvature forecast passed while constant-prefactor interpolation failed. A retrospective suggestion that weak-side slopes might approach the witness actions motivated the fresh sample.
- 06:24. Froze [the slope test](CHECK.md). Ran the existing sampler with fresh seeds for 24 chains in each of four settings. Used the original chain diagnostics and a separate analysis driver.
- 06:30–06:35. Analyzed 96 chains. Both comparisons were unresolved. Reassembled the integer witness verifier from two previous checkers. Verified negative products and upper bounds.
- Reviewed related simulation literature and the current Commons catalogue. A separate reader reproduced the controls using high-precision matrix exponentials and checked the chain summaries. We sharpened a first trace estimate from log 2 to 5/4 using the second-order coefficient and checked the Fourier argument independently.
- The optimization question remains open. The included verifier is for explicit witnesses. There is no official checker for this newly posed problem.
- A second iteration used the first real zero of the extended trace to improve both lower bounds. Checked the marginal distances first by floating-point diagonalization and then integer Taylor arithmetic. See occupation.py.
- Applied Jensen to a minimizing sequence to separate strict ordering from the much harder question of the size of the gap.

## Additional calculations

- Reduced a negative canonical trace to a complex multiplier crossing. A frequency split gives the Gaussian floor. A first all-orders estimate for jumps gives 3.603, then parity separation and correlated coefficient weights give 4.1536. See [frequency tool excerpts](frequency/trace/excerpts.txt).
- Proved the separation of the two weak-coupling rates, analyzed the Gaussian normal integral in the single and double cases and derived the finite-dimensional shooting condition. Independent readers checked the arguments. See [proof and control excerpts](trace/continuation.txt).
- Required a relative first-variation residual below 0.001 for the original 256 cells and improvement by a factor above two on each doubling from 64. Passed. Finer interpolants show a plateau. Rounded 4096-cell witnesses improved both upper bounds by the integer test. The global brackets remain wider than 0.10.
- Testing the time-reflected equation after shifting the time origin improves the Gaussian lower bound. The rate comparison uses this final bound. See the [full frequency log](frequency/log.md).
