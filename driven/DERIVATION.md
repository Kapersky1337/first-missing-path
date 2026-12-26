# Where loops enter the error

Zeel Patel · Supplement to *The first missing path* · 26 December 2026 · Unreviewed

## A time-dependent overlap formula

Work in a finite fermion space with $\hbar=1$. Let $H(t)=C(t)+X(t)+Y(t)$ be smooth and Hermitian on a compact time interval. Assume $[X(s),Y(t)]=0$ at all pairs of times. Vertex-disjoint exclusive hopping sets suffice. Write $U_L(b,a)$ for the exact propagator of $L$ from $a$ to $b$, including backwards propagation. Put $A=C+X$, $B=C+Y$, $b=a+h$ and $m=(a+b)/2$.

$$
S(b,a) =
U_A(b,m) U_C(m,b) U_B(b,a) U_C(a,m) U_A(m,a).
$$

This is the time-dependent symmetric split in the interaction picture of $C$. It uses the midpoint intervals of [Huyghebaert and De Raedt](https://doi.org/10.1088/0305-4470/23/24/019), also displayed in [Cao, Jin and Liu, section V A](https://arxiv.org/abs/2411.03180). The spatial decomposition is related to [Haah et al., Lemma 6](https://arxiv.org/abs/1801.03922).

Define

$$
G(t)=[[X(t),C(t)],Y(t)], \qquad R_h(t)=\exp(i h^3 G(t)/48).
$$

**Claim.** The step $R_h(b) S(b,a) R_h(a)$ has local error $O(h^5)$ and fixed-time order at least four. $G$ is Hermitian. The conclusion holds if each of the five propagators has local error $O(h^5)$ on its own interval.

**Proof.**

1. If either exclusive term vanishes, adjacent propagators cancel by the composition law. If $C=0$, all $X$ propagators commute with all $Y$ propagators and the step is again exact. Multiply the three terms by independent scalar parameters and expand in time-ordered integrals. All surviving error terms must contain each term at least once. Through degree three in $h$ we only need the three undifferentiated matrices at $m$. Replacing any one by its difference from the midpoint value adds at least one power of $h$.

2. Remove the factor $(-ih)^3$. In the word $XCY$ the earliest letter, $Y$, is in the middle full interval at $s$ in normalized units $[0,1]$. The latest letter, $X$, is in the final half interval at $u$ in $[1/2,1]$. The intervening signed duration of $C$ is $(1-s)-1/2+(u-1/2)=u-s$. Its coefficient in the product is

$$
\int_{1/2}^1 du\int_0^1 ds\,(u-s)=1/8,
$$

   compared with $1/6$ in the exact evolution. The reversed word has the same deficit $1/24$ by the palindrome of the frozen factors. Since $XY=YX$, only two other word classes remain, $CXY$ and $XYC$. Reversal gives them equal coefficients. Commuting all three letters makes the product exact, so the deficit of each remaining class is $-1/24$.

3. Reintroducing $(-i)^3=i$ gives

$$
U_H(b,a)-S(b,a)=
\frac{ih^3}{24}(XCY+YCX-CXY-XYC)_m +O(h^4)
=\frac{ih^3}{24}G(m)+O(h^4).
$$

   The two endpoint factors supply this cubic term. At fixed midpoint, reversing the signed step inverts both the repaired product and the exact evolution. Their logarithms near the identity are odd in $h$. Agreement through degree three therefore implies agreement through degree four. Unitarity and telescoping give order four on a fixed time interval. Replacing any factor by a fourth-order local solver changes the step by $O(h^5)$, which leaves the order intact. The proof gives no uniform long-time constant.

## What can be implemented with single-particle rotations?

Write $d\Gamma(x)=\sum_{jk} x_{jk}c^\dagger_j c_k$ including spin in the mode indices. Suppose $X=d\Gamma(x)$ and $Y=d\Gamma(y)$ have disjoint site supports, $C=D+d\Gamma(z)$, and $D$ is a sum of even site-local terms. Then $[[X,D],Y]=0$ by disjointness. Quadratic commutators lift from the one-particle matrices by the canonical anticommutation relations. Since $xy=yx=0$,

$$
G=d\Gamma(xzy+yzx).
$$

The contributions of different three-hop paths add as **complex amplitudes**. For real hopping $-J$ on a single line, a shortest path gives $-J^3$ and the half angle has the sign of the original chain formula. On a general graph endpoint pairs can share modes. The full exponential is valid, and a product of individual rotations made in opposite orders at the two ends also suffices for fourth order, since their commutator error starts at $h^6$.

An intersite interaction that touches both exclusive sets can make $[[X,D],Y]$ nonzero. The double commutator formula survives in that case, but may be a many-body operator. Our plaquette example adds $2n_{0,\uparrow}n_{2,\downarrow}$ and exhibits this failure.

## Two paths can remove the correction entirely

Take the six-cycle with arms $0,1,3,5$ and $0,2,4,5$. The two edges incident on 0 form $x$, the two incident on 5 form $y$, and the middle edges form $z$. All hopping amplitudes have magnitude 1 and negative sign, with a relative phase $\Phi$ on the second arm. The only nonzero candidate pair is $0,5$, with coefficient $-(1+e^{i\Phi})$ in the forward direction and its conjugate on return.

At $\Phi=\pi$ this vanishes for the entire Fock space. The uncorrected symmetric step already has order at least four for any site-local interactions. This is cancellation of a leading **numerical error** by ordinary path interference. It says nothing about vanishing current or exact transport. The cancellation requires equal arm products in magnitude and opposite phase. For context, [Aharonov–Bohm interference in molecular rings](https://pmc.ncbi.nlm.nih.gov/articles/PMC11795298/) is well established.

## Gauge changes and light driving

A local change of gauge $W(t)=\exp(i\sum_j\theta_j(t)n_j)$ transforms states by $W(t)$ and the Hamiltonian by $H'=WHW^\dagger+i\dot W W^\dagger$. Assign the added local term to $C'$. Every exact subpropagator transforms with $W$ at its two endpoints, so the internal factors telescope. The extra local term contributes zero to the double commutator by disjointness. Thus $G'=WGW^\dagger$. Using the half rotations at their respective endpoints gives exact covariance of the ideal product.

With numerical block solvers applied independently in two gauges the cancellation is only accurate up to solver errors. A separate check transforms each computed segment with its own endpoint phases, which isolates the exact algebra from solver error. For a driven-lattice application of the Peierls substitution see [Electron-light interaction in nonequilibrium](https://pmc.ncbi.nlm.nih.gov/articles/PMC7677296/). We make no claim of new light-matter physics.

## Two dimensions and a limit on the chain argument

For a nearest-neighbor open square grid, group horizontal edges whose left coordinate is 0 modulo 4 into $X$, those at 2 modulo 4 into $Y$, and all remaining terms into $C$. The two sets have disjoint vertex supports. Each block comprises strips at most four columns wide. Within each of the five propagators apply the same method in the vertical direction, with its own signed interval, and keep the full outer endpoint corrections. The innermost blocks span at most four columns and four rows. The local replacement argument proves fourth order. This is a construction, not a claim that exponentiating 16 interacting sites is inexpensive.

Removing both orientations in one partition can create intersections between the exclusive sets. The commuting hypothesis then fails. The separate four-edge square also shows why the open-chain parity count cannot be applied wholesale. Let $X$ be edge 01, $Y$ edge 23 and $C$ edges 12 and 30. At unit time and hopping $-\lambda$ the amplitude for $0\to3$ starts at $i\lambda$. The exact-minus-base amplitude contains $-i\lambda^3/24$. Hence the corresponding probability difference starts at $-\lambda^4/12$. Closing a path around a loop does not require crossing each edge twice.
