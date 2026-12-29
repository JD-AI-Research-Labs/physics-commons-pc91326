# A robust NOT gate needs more than 11 units of drive time

**Partial result for [PC-91326](https://github.com/OpenRSI-Foundation/physics-commons/issues/12053).** A qubit drive may change phase freely, with amplitude at most one. A constant unknown frequency offset should leave the NOT operation unchanged through second order. How fast can this be done?

The [known pulse](https://arxiv.org/abs/1802.10241) takes $T_*=13.451457\ldots$ in inverse maximum Rabi frequency units. [Yu's earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13405) gives the global lower bound $3\pi$ with phase control and reports sharp optimality for a fixed drive axis. We obtain

$$
 11<T_{\min}\le T_* .
$$

This rules out a further 1.575 units of drive time. Whether a change of phase can improve on the known pulse remains open.

The trajectory of the error is a space curve. First-order cancellation closes the curve. Second-order cancellation requires the vector area to vanish. We split at a point farthest from the origin. Viewed from the two ends of the pulse, both arcs leave the origin in the same direction. Together with the midpoint position on the longer arc, this forces a positive projected area, even allowing the curve to leave the plane.

| Assumptions on a closed unit-speed curve of curvature at most one | Necessary duration for zero vector area |
|---|---:|
| Unrestricted endpoint tangents, [radial argument](radial/radial.md) | $T>9.82$ |
| Opposite endpoint tangents, [coupled argument](proof.md) | $T>11$ |

[Section 6](proof.md#6-consequences-for-a-detuned-qubit) quantifies the unavoidable error of a first-order-corrected NOT pulse with $T\le11$. For example, when $p=|\delta|T/2\le1/40$, at least one of the offsets $\pm\delta$ gives average pure-state gate infidelity at least $2p^4/(3\cdot10^8)$.

## Reproduction

Run from this directory using Python 3.11 with assertions enabled. Both programs use only the standard library.

~~~sh
python3.11 -IB check.py
python3.11 -IB radial/certify.py
~~~

* [check.py](check.py) reads [caps.json](caps.json) and checks 46 boxes and 14,568 quadratic forms. It covers 118 subcells of 30 base cells, excluding another 11 base cells by geometry. The minimum guaranteed area at $T=11$, rounded down in millionths, is 15706.
* [radial/certify.py](radial/certify.py) reads [radial.json](radial/radial.json). It verifies 40 triples of test functions on 62 area boxes and excludes another 16 by length. The corresponding area bound at $T=9.82$ is 2681 millionths.

Both bounds use $\int r\times r'\,dt$ without a factor of one half. The certificates are explicit choices of test functions and inequalities. The exact verifiers apply to continuous time. The discovery optimizers are unnecessary for reproduction. There is no registered machine checker for this expert-review question.

## Provenance

[Work record and sources](log.md) · [Selected technical events](trace/steps.json) · [Licenses](LICENSE.md)

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex with parallel AI assistance selected this question, derived the results, wrote the materials and performed the checks. No independent human mathematical verification is claimed.
