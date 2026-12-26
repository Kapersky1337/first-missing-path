# The first missing path

**Zeel Patel · 26 December 2026 · Unreviewed computational study**

[Four-page technical note](path.pdf) · [Full comparison](long.csv) · [Same two-site count](errors.csv) · [One-step checks](orders.py)

A product of overlapping four-site evolutions undercounts the leading amplitude for an electron to cross three bonds by one quarter. A rotation of the two endpoints repairs that coefficient. The rotation angle for uniform hopping is independent of the on-site interaction. The corrected step has fourth-order accuracy in time. The note derives the coefficient for arbitrary even cut spacing and gives a local observable error bound for the uncorrected formula.

## Extension to a magnetic field

[When magnetic flux cancels a time-step error](driven/README.md) gives the general double commutator, a six-site ring test, a driven ladder in two gauges and a recursive construction for a square lattice. The full-sector ring calculation and its limits are separate from the chain benchmark.

## Measurements

At step 0.1 the corrected blocks lowered maximum imbalance error at **every one of the 21 integer interaction strengths** compared with all four alternatives in [the sweep](long.csv). Each maximum uses 501 observations from time 0 to 50. The median reduction relative to the stronger dimer Suzuki control was **9.28-fold** across couplings. At U = 15 the change was **21.31-fold**, with 17.7% more stored sparse entries applied. The width increases from two sites to four.

| U = 15, h = 0.1 | Worst imbalance error | Worst covariance error | Sparse entries applied |
|---|---:|---:|---:|
| Three-term Suzuki 4 | 0.010308 | 0.004444 | 2,314,822,500 |
| Dimer Suzuki 4 | 0.00003628 | 0.00002096 | 1,626,322,500 |
| Uncorrected symmetric blocks | 0.00005203 | 0.00004732 | 1,689,007,500 |
| Corrected blocks | **0.000001703** | **0.000004343** | 1,913,683,500 |

Across 10,521 samples, both the corrected formula and dimer Suzuki had zero imbalance sign disagreements with the direct reference. The conventional three-term fourth-order control had 53. The closest reference sample to zero had magnitude 0.00002127. The result applies to this sampling grid. It establishes no continuous-time sign guarantee.

On the benchmark machine the independent whole-layer check matched one corrected step on a complex random input to 1.51 × 10⁻¹⁵ in Euclidean norm. The [additional fourth-order comparisons](controls.csv) and [shorter run at two step sizes](cost.csv) separate method choice from step size.

## Check one point, or the entire sweep

In an environment with Python 3.10 and the packages in [requirements.txt](requirements.txt), run from this directory.

~~~sh
python3 -B orders.py
python3 -B verify.py
python3 -B study.py quick
~~~

The first command builds independent small dense chains with site-dependent interactions, potentials and complex hopping. It tests halving rates for one-step amplitude errors and fixed-step-count transition probabilities. The second constructs the 11-site whole-layer exponentials independently of the local gates on a complex random vector, then checks archived metrics against archived traces. The third recomputes the 11-site incidence-weighted and dimer results at U/J = 15 against the bundled reference.

For a full numerical rebuild, copy this directory first. These commands replace the corresponding data and timing files. Timing columns and floating-point roundoff will vary. Each calculation requests one CPU thread. The full rebuild took minutes on an M1 Pro.

~~~sh
python3 -B study.py reference
python3 -B study.py sweep
python3 -B stress.py
python3 -B cost.py
python3 -B longrun.py
python3 -B controls.py
python3 -B verify.py
~~~

To typeset the note, run `python3 figures.py` with ReportLab installed, then `tectonic path.tex` with Georgia and Arial available. Typesetting is optional for all scientific checks.

## Model and definitions

The open 11-site chain has 8 up and 8 down electrons, 27,225 occupation configurations, hopping −1, on-site repulsion U, and ℏ = 1. Sites 2, 5 and 8 start empty using zero-based indices. Each other site starts doubly occupied. At every tenth of a time unit through 50 the code records two quantities.

- **I** is the difference in mean total density per site, initially occupied group minus initially empty group.
- **C** is the sum over sites of the same-site up and down occupation covariance. It is not divided by chain length.

Every maximum in the main comparison is over the 501 sampled times, including time zero. A sign mismatch means the product of two computed imbalances is strictly negative. A first negative grid sample is not a continuous-time zero. The modeled system follows [Schroedter, Bonitz and Joost, Fig. 2, v1](https://arxiv.org/abs/2606.10773v1). No article figure or digitized point is included.

## Files and controls

| File | Contents |
|---|---|
| [reference.npz](reference.npz) | `traces[U,time_index,observable]` in I, C order. [independent.py](independent.py) applies the full Hamiltonian exponential in the particle-hole basis using SciPy, with a scalar phase removed. |
| [curves.npz](curves.npz) | Same layout, one key per method and number of substeps per 0.1. [gates.py](gates.py) uses the electron basis and sparse lifted two-site exponentials. [study.py](study.py) builds [errors.csv](errors.csv). |
| [long.npz](long.npz) | Same layout, one key per method at h = 0.1. [longrun.py](longrun.py) builds [long.csv](long.csv). |
| [cost.csv](cost.csv) | Separate run through time 10 at U = 15, h = 0.1 and 0.05. [cost.py](cost.py) implements both the two-site controls and the four-site products. |
| [chain.csv](chain.csv), [ladder.csv](ladder.csv) | Dense six-site stress tests built by [stress.py](stress.py). The two names refer to an open chain and a 2 × 3 ladder. Each NPZ has one array `method_U[time_index,state_index]` per condition, plus `states` and `times`. State masks place up in the low six bits. |
| [verify.py](verify.py) | Recalculates errors from the included traces, checks an entire corrected step against direct exponential action, and reports full-state comparisons. |

### The four second-order controls

All use even hopping E and odd hopping O, classified by left endpoint. D denotes all on-site terms. The outer layer is E, with a half step on each side.

- **weighted** divides the interaction at each site by its number of incident bonds.
- **uniform** assigns D/2 to each layer, including uncovered sites.
- **separate** surrounds the hopping split by half steps of D.
- **dimer** gives each active layer the full D. Inverse half steps of D around the central layer fold into its two-site gates. An uncovered site of the outer layer still needs a phase. This is the r = 1 construction in the note with the two cut sets exchanged.

For three matchings on a ladder, weighted and uniform extend by incidence count and matching count. The dimer product is recursive. Start from the final matching plus D. For each earlier matching, surround the current step by inverse half steps of D, then half steps of the new matching plus D. When only one matching is active all other factors telescope.

### Fourth-order and overlap comparisons

The `three` control uses E/2, O/2, D, O/2, E/2. `Suzuki4` and `dimer4` apply the same five-stage fourth-order Suzuki composition to `three` and `dimer`, respectively. For r = 2 the `overlap` baseline is B(h) C(−h) A(h). The `symmetric` and `corrected` methods are the products on page 1 of the note. The reported entry counts sum the number of stored entries in each sparse matrix applied to the state. Adjacent identical layers merge within each 0.1 interval. Observations break this merging. CPU times exclude setup. These are implementation costs, with no assumption about tensor truncation or hardware compilation.

### Additional fourth-order controls

[controls.py](controls.py) checks every word coefficient through order four for the composition schedules. [controls.csv](controls.csv) reports a separate 501-time comparison at U = 15, with traces in [controls.npz](controls.npz), one array per method. The primary sweep uses one ordering fixed by the literature. The added controls are exploratory.

- For E, O and D the script tests Suzuki and [AK 11-4](https://doi.org/10.1007/s10543-016-0626-9) with [coefficients in Table 4.3](https://repositum.tuwien.at/bitstream/20.500.12708/1886/2/Haberlik%20Daniel%20-%202018%20-%20Numerische%20Integration%20nichtlinearer...pdf#page=44). The three orderings put D at each possible position. Interchanging E and O gives a reflection-equivalent case for this chain, source and observables.
- [Blanes and Moan, Table 2, S6](https://personales.upv.es/serblaza/2002JCAM.pdf#page=6) directly splits the weighted two-term Hamiltonian. A further variant uses the same coefficients as a first-order map and its adjoint. Alternating the three factors E+D, −D, O+D with their reversed order gives a dimer-based implementation. The code expands all three-generator words to verify the order of this variant.
- [McLachlan, five-stage SS](https://www.massey.ac.nz/~rmclachl/sisc95.pdf#page=14) composes dimer steps with a different fourth-order set of coefficients. The dimer Suzuki check includes a more expensive run at h = 0.05 in addition to the standard h = 0.1.

At U = 15 the smallest maximum imbalance error among those additional h = 0.1 controls came from the composed Blanes–Moan variant. It was 0.00002698 with 2.166 billion sparse entries. The endpoint repair reduced that error by a factor of 15.84. The h = 0.05 dimer Suzuki run used 3.099 billion entries and gave a larger maximum imbalance error (0.000002416) but a smaller maximum covariance error (0.000001383) than the h = 0.1 repair.

### Cases where the smaller change loses

The six-site stress test uses all 400 input states with 3 up and 3 down electrons. At each of 6 times it computes one minus squared normalized state overlap, using a residual to avoid subtraction near one. Differences within 1e−10 count as ties. At U = 15 and time 50, dimer improves all 400 inputs versus each of weighted, uniform and separate on each graph. Across all five nonzero couplings and six times on the chain, weighted beats dimer on 330 of 12,000 comparisons. The dimer scheme also leaves five sign mismatches in the 11-site sweep at h = 0.05. Comparisons across times share the same initial states.

## Scope and precedence

The overlap method descends from [Haah et al., Lemma 6](https://arxiv.org/abs/1801.03922). The symmetric step can also be obtained by [Huyghebaert and De Raedt](https://doi.org/10.1088/0305-4470/23/24/019) time-dependent splitting in the interaction picture of the overlap Hamiltonian, see [Cao et al., Sec. V A](https://arxiv.org/abs/2411.03180). The conventional Suzuki control follows [Schubert and Mendl, Eqs. 40–41](https://arxiv.org/abs/2306.10603). The contribution under test is the closed-form shortest-path coefficient, the commuting endpoint repair and the numerical comparison. No claim of priority is made.

This is method development on a known quench. It uses no state truncation, no fitted correction angles and no external validation by the source authors. The tests do not assess real materials, a laser drive, a many-body approximation, or a quantum processor. Larger blocks grow expensive. The worst-case bound can be uninformative at long times. The example does not establish a universal gain.

This work extends [The sign at 5.8](https://github.com/Kapersky1337/the-sign-at-5-8). The spin-mask implementation and independent reference reuse that project's [MIT-licensed code](LICENSE). The numerical reference is floating point. The earlier sign certificate is separate.

## Independent arithmetic check

[Open the interactive comparison](https://kapersky1337.github.io/first-missing-path/). Run `python3 -I -B rational_check.py` in this directory with no external packages. It enumerates the shortest path coefficient with exact fractions for both starting cuts, in both directions, at spacings 1 through 8. It also reconstructs the sparse operation counts without importing the simulation code. The benchmark and derivation were developed with AI assistance. Independent arithmetic checks are internal checks, not peer review.
