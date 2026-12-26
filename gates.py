"""Two-site bond gates for an open 11-site Fermi-Hubbard quench.

Spin masks and observables use Zeel Patel's convention in the-sign-at-5-8,
site/bonds.py (MIT). Site indices start at zero. Set J and hbar equal to 1.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from functools import lru_cache
from itertools import combinations, product

import numpy as np
from scipy import linalg, sparse

L = 11
EMPTY = (2, 5, 8)
MASK = np.array([sum(1 << i for i in c) for c in combinations(range(L), 8)])
INDEX = {m: i for i, m in enumerate(MASK)}
N = len(MASK)
SITES = (MASK[:, None] >> np.arange(L)) & 1
PAIR = SITES @ SITES.T
WEIGHTS = np.array([-1/3 if j in EMPTY else 1/8 for j in range(L)])
INITIAL = INDEX[(1 << L) - 1 - sum(1 << i for i in EMPTY)]
METHODS = ("weighted", "uniform", "separate", "dimer")


def local_gate(u, j, dt, method):
    """Return one 16x16 gate. Each spin occupies two bits, up first."""
    if method == "weighted":
        left, right = 1 if j == 0 else .5, 1 if j == L - 2 else .5
    elif method == "uniform":
        left = right = .5
    elif method == "separate":
        left = right = 0
    elif method == "dimer":
        left = right = 1
    else:
        raise ValueError(method)
    hamiltonian = np.zeros((16, 16))
    for i in range(16):
        a, b = i % 4, i // 4
        hamiltonian[i, i] = u * (left * (a & b & 1) + right * ((a & b & 2) >> 1))
        if a in (1, 2):
            hamiltonian[i, i ^ 3] = -1
        if b in (1, 2):
            hamiltonian[i, i ^ 12] = -1
    gate = linalg.expm(-1j * dt * hamiltonian)
    if method == "dimer" and j % 2:
        # Fold both inverse one-site factors into the odd layer at setup.
        z = np.exp(.5j * dt * hamiltonian.diagonal())
        gate = z[:, None] * gate * z[None, :]
    return gate


@lru_cache(maxsize=L)
def coordinates(j):
    """Enumerate the possible input and output states for one bond."""
    code = (MASK >> j) & 3
    ix = np.arange(N)
    swapped = np.array([INDEX[m ^ (3 << j)] if c in (1, 2) else i
                        for i, (m, c) in enumerate(zip(MASK, code))])
    source = (code[:, None] + 4 * code[None, :]).ravel()
    rows, cols, terms = [], [], []
    for sx, sy in product((False, True), repeat=2):
        up, down = swapped if sx else ix, swapped if sy else ix
        possible = ((up != ix) | (not sx))[:, None] & ((down != ix) | (not sy))[None, :]
        dest = (code[up, None] + 4 * code[None, down]).ravel()
        r = np.flatnonzero(possible)
        rows.append(r)
        cols.append((N * up[:, None] + down[None, :])[possible])
        terms.append(16 * source[r] + dest[r])
    return tuple(np.concatenate(x) for x in (rows, cols, terms))


def lift(gate, j):
    row, col, terms = coordinates(j)
    return sparse.csr_matrix((gate.ravel()[terms], (row, col)), shape=(N*N, N*N))


def phase(angle, j):
    paired = np.outer(SITES[:, j], SITES[:, j]).ravel()
    return sparse.diags(np.exp(-1j * angle * paired), format="csr")


def circuit(u, method, sub):
    """Gates for a 0.1 reporting interval, merging adjacent half-layers."""
    h = .1 / sub
    even = [lift(local_gate(u, j, h/2, method), j) for j in range(0, L-1, 2)]
    odd = [lift(local_gate(u, j, h, method), j) for j in range(1, L-1, 2)]
    # One uncovered site in each matching. The odd dimer phases there cancel.
    if method == "dimer":
        even[-1] = phase(h*u/2, L-1) @ even[-1]
    if method == "uniform":
        even[-1] = phase(h*u/4, L-1) @ even[-1]
        odd[0] = phase(h*u/2, 0) @ odd[0]
    if method == "separate":
        z = sparse.diags(np.exp(-.5j*h*u*PAIR.ravel()), format="csr")
        return ([z] + even + odd + even + [z]) * sub
    middle = [g @ g for g in even]
    return even + odd + (middle + odd) * (sub-1) + even


def observe(wave):
    prob = abs(wave.reshape(N, N))**2
    up, down = prob.sum(axis=1) @ SITES, prob.sum(axis=0) @ SITES
    return ((up + down) @ WEIGHTS, (prob * PAIR).sum() - up @ down)


def run(u, method, sub=2, samples=501):
    gates = circuit(u, method, sub)
    wave = np.zeros(N*N, complex)
    wave[N*INITIAL + INITIAL] = 1
    out = [observe(wave)]
    for _ in range(samples-1):
        for gate in gates:
            wave = gate @ wave
        out.append(observe(wave))
    assert abs(np.vdot(wave, wave) - 1) < 1e-10
    return np.array(out)
