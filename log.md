# Work record for PC-91326

## Baseline

[The question](https://github.com/OpenRSI-Foundation/physics-commons/issues/12053) specifies the detuning, speed bound, curve formulation and the scalar equation for the benchmark pulse. [Zeng and Barnes](https://arxiv.org/abs/1802.10241) give the one-axis construction. [Cao et al.](https://arxiv.org/abs/2309.05360) provide numerical context for robust phase control. [Huai-Ming Yu's submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13405) reports global single-axis optimality, strict local optimality and a global lower bound of $3\pi$ with phase control. We used the geometric split and directional estimate in Section 3 of the [pinned proof](https://github.com/hmyuuu/OP/blob/c6e304094c3147fdc125dcf23d9c73c092212980/problems/pc-091326-detuning-robust-not-gate/proof.md). The new bounds do not rely on the optimality theorems.

## Development

* The radial approach evolves distance, radial velocity times radius, and projected area density. Bounding the matrix of their joint motion by a contraction leads to piecewise quadratic test functions. Linear optimization with supporting inequalities supplied the radial tests. They work even without the NOT tangent condition.
* A separate approach keeps both arcs in a common frame with a reflection on one arc. Their endpoints allow the initial state terms to cancel. A search over quadratic potentials with positive semidefinite and second-order cone constraints produced a certificate at 10.5. We discarded an early search with an incorrect determinant sign. The identity in Section 3 fixes both signs directly.
* Splitting the possible midpoint positions on the longer arc and adding two one-sided jumps in the potential raised the bound to 11. The search used NumPy, SciPy and Clarabel. Unknowns were the potential coefficients, the two nonnegative midpoint multipliers, the majorants and a common lower bound on all endpoint margins in each box. The search subdivided difficult boxes. For some boxes we capped the objective to seek feasibility alone. Rounding used the scales in Section 5 with exact enforcement of the initial identities and small positive allowances in the nonnegative multipliers and diagonal terms. The final integers can be checked directly.
* Selected tests with larger times left negative margins. Such failures in a family of test functions do not imply the existence of shorter pulses. The equality asked for in the question remains open.

## Checks

The coupled verifier checks the quadratic inequalities and endpoint margins exactly. A separate numerical implementation reconstructed each matrix from scalar polynomial evaluations on basis vectors and their sums, with the time coefficients recovered from the two ends and middle of each interval. For all 14,568 forms the smallest eigenvalue observed was about $3.01\cdot10^{-5}$. The minimum endpoint margin was about $0.01570663$. A separate rational evaluation of the radial tests reproduced the lower bound of 2681 millionths.

We also tried deleting a box, disturbing the initial cancellation, changing a cone sign, forcing a negative pivot, reversing a jump multiplier and discarding the radial domain by the length test. All six changes were rejected. A numerical evaluation of the cited five-interval pulse reproduced $T_*$ and closure and zero area to within $10^{-12}$. The checks of continuous-time inequalities do not use that numerical example.

[Selected tool inputs and outputs](trace/steps.json) record the benchmark, constants, replays, negative controls and hashes. The material was developed with AI assistance as described in the [guide](README.md).
