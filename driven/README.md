# When magnetic flux cancels a time-step error

**Zeel Patel · 26 December 2026 · Unreviewed supplement to The first missing path**

On a six-site ring, two three-hop paths contribute to the leading numerical error. At half a flux quantum their coefficients cancel. In a four-electron test the **uncorrected** step changed from second to fourth order in time. This concerns the accuracy of the integration method. It does not predict that the current disappears.

[Derivation and assumptions](DERIVATION.md) · [Ring measurements](ring.csv) · [Driven ladder](drive.csv) · [Two-dimensional tests](surfaces.csv)

## Reproduce from this folder

Use Python 3.10 or a compatible interpreter with NumPy and SciPy. The runs here used CPython 3.10.11, NumPy 2.2.6 and SciPy 1.15.3 on an Apple M1 Pro. In a scratch copy, the following recomputes all outputs. The last command also works on the bundled archive without recomputation.

~~~sh
python3 -m pip install numpy==2.2.6 scipy==1.15.3
python3 -B ring.py
python3 -B surfaces.py
python3 -B drive.py
python3 -B audit.py
~~~

Each script requests one CPU thread. The three calculations together took about 21 seconds here, with peak resident memory below 170 MB per process. The code reads no external dataset. CPU timings and roundoff can vary. Keep the scripts together because they share the basic matrix operations. The reported propagator error is the Frobenius norm of the difference divided by the square root of the number of columns. It equals the root mean square of the Euclidean errors across all occupation inputs. No global phase is fitted.

## The ring

[ring.py](ring.py) uses two up and two down electrons, so the full spin sector contains 225 basis states. Both three-edge arms have hopping magnitude 1. A phase on the last edge of one arm sets the enclosed flux. Site j has repulsion 2 + sin(j) and scalar potential 0.25 cos(j). The test checks the entire many-body double commutator against the lifted one-particle expression and compares one numerical step with the full matrix exponential.

| Enclosed phase | Uncorrected exponent | Repaired exponent |
|---|---:|---:|
| 0 | 2.9993 | 4.9985 |
| π/2 | 2.9993 | 4.9985 |
| π | **4.9990** | **4.9990** |

Exponents use the base-2 logarithm of the error ratio between step sizes 0.05 and 0.025. These are **local** exponents. Five indicates a fourth-order time integrator. The other two step sizes, 0.2 and 0.1, are included in [ring.csv](ring.csv). The derivation predicts the cancellation for all fillings under the stated assumptions. Only the sector above is tested numerically.

## A driven two-leg ladder

[drive.py](drive.py) applies a time-dependent electric field to a finite lattice via hopping phases. The two legs have four sites each. The calculation includes all 64 inputs with one up and one down electron. Units set ℏ and longitudinal hopping magnitude to 1. The rung hopping is −0.8, U = 6, and each plaquette has flux phase 0.7π. On leg ℓ the forward horizontal matrix element is −exp(i[a(t) + (−1)^ℓ 0.35π]), where

~~~text
a(t) = 0.65 sin(2.1 t) + 0.18 sin(4.3 t).
~~~

A second implementation removes a(t) from the bonds and adds its time derivative times the total longitudinal position to the on-site potential. The two full adaptive references, computed by SciPy DOP853 at relative tolerance 2e−13 and absolute tolerance 2e−15, agree after the gauge transformation to 1.63e−13. Applying the endpoint gauge change to identical numerical segments leaves a 3.70e−16 residual. Independent subsolves in the two gauges have finite error.

Each non-frozen segment uses the [two-exponential fourth-order commutator-free Magnus formula, Eqs. 24–25](https://personales.upv.es/serblaza/2021_CompMathMethods.pdf#page=6). It samples at normalized times 1/2 ± √3/6, including for the two reverse intervals. The ladder partitions leftmost horizontal edges into X, rightmost edges into Y, and all other terms into C.

| Method at time 2 | Vector-gauge error | Worst site-density error | Order | CPU s |
|---|---:|---:|---:|---:|
| Uncorrected overlap | 1.04e−5 | 3.02e−6 | 2.000 | 1.62 |
| Repair with phases stripped | 2.08e−5 | 5.81e−6 | 2.000 | 1.92 |
| Field frozen at the midpoint | 7.25e−5 | 3.77e−5 | 2.000 | 0.65 |
| Endpoint repair | 3.47e−9 | 1.20e−9 | **4.002** | 1.91 |
| Unsplit fourth-order Magnus | **3.15e−9** | 1.33e−9 | **4.004** | **0.29** |

Errors use 128 steps. Orders are measured at fixed final time by doubling 64 steps to 128. CPU seconds include both gauges in one run and exclude reference generation. Density is the sum of up and down occupations, maximized in absolute error over sites and input states. For the probability that the two electrons finish together, the largest error across the 64 inputs was 1.96e−9 for the endpoint method and 2.17e−9 for unsplit Magnus. Neither observable was used to choose an angle.

**The unsplit Magnus method was cheaper and had lower propagator error on this small ladder.** The repaired product evaluates five subintervals plus two rotations. This dense reference code does not exploit block sparsity. Its purpose is to test the formula. The CSV includes all five step counts and both gauges. [drive.npz](drive.npz) contains the two reference matrices under keys vector and scalar plus one trial matrix per method, gauge and step count, named e.g. repair_vector_128. The row and column basis index is 8 times the up site plus the down site. [audit.py](audit.py) recomputes all archived norms and density errors.

## What breaks on a square lattice?

[surfaces.py](surfaces.py) compares one step with dense full-Hamiltonian exponential action. On an open 4 × 4 lattice with one electron of each spin, U = 4.5, horizontal hopping −1, and vertical hopping −0.8 exp(iπx/3), it checks every column of the 256-dimensional propagator. The final two step sizes are 0.03 and 0.015.

| Test | Measured local exponent |
|---|---:|
| Simultaneous horizontal and vertical cuts sharing vertices | 2.9993 |
| Recursive cuts with only the outer correction | 2.9996 |
| Recursive cuts with both corrections | **4.9990** |
| Intersite interaction on a separate four-site plaquette, hopping-only repair | 2.9993 |
| Same plaquette, full double commutator | **4.9987** |

The plaquette uses on-site U = 3 and an additional interaction between an up electron on site 0 and a down electron on site 2. A separate one-electron square test gives a quartic probability coefficient of −0.08331 at the smallest hopping scale. The predicted value is −1/12. This refutes a blanket transfer of the chain's six-hop cancellation to loops.

These are finite, exploratory tests of a numerical construction. The adaptive references are floating-point estimates. No real-material optical response, electron-phonon relaxation, universal performance advantage or priority claim follows. The two-dimensional calculation uses a static field. The time-dependent example is the ladder. No experimental data were fit.
