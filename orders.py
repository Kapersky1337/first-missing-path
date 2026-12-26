"""Convergence in time and hopping on small chains with nonuniform coefficients.

Each hopping is directed left to right with its Hermitian conjugate included.
The implementation is independent of the sparse 11-site gates.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import combinations, product
from math import factorial

import numpy as np
from scipy.linalg import expm


def system(r):
    length = max(5, r + 3)
    up, down = (2, 2) if length < 6 else (1, 1)
    masks = lambda n: [sum(1 << j for j in c) for c in combinations(range(length), n)]
    states = np.array([a + (b << length) for a, b in product(masks(up), masks(down))])
    ix = {s: j for j, s in enumerate(states)}
    dims = (len(ix), len(ix))

    def hop(j, span, weight):
        out = np.zeros(dims, dtype=complex)
        for off in (0, length):
            a, b = off + j, off + j + span
            for col, state in enumerate(states):
                if (state >> a & 1) and not (state >> b & 1):
                    dest = state ^ (1 << a) ^ (1 << b)
                    mid = int(state) & ((1 << b) - (1 << (a+1)))
                    out[ix[dest], col] = weight * (-1)**mid.bit_count()
        return out + out.conj().T

    j = np.arange(length)
    nup = states[:, None] >> j & 1
    ndn = states[:, None] >> (j + length) & 1
    d = np.diag(((nup + ndn) @ np.cos(j) + (nup * ndn) @ (3 + np.sin(j))))
    t = -(1 + .2*np.cos(j[:-1])) * np.exp(.4j * j[:-1])
    links = [hop(i, 1, v) for i, v in enumerate(t)]
    m = r+1
    defect = sum(hop(i, m, t[i:i+m].prod()) for i in range(0, length-m, r))
    correction = (-1j)**m * 2**(1-m) / factorial(m) * defect if m % 2 else 0*defect
    return d, links, correction


def errors(r, h, scale=1, steps=1):
    onsite, edges, correction = system(r)
    a, b, c = (onsite + scale*sum((e for i, e in enumerate(edges) if i % (2*r) not in cut),
                                  np.zeros_like(onsite, dtype=complex))
               for cut in ((0,), (r,), (0, r)))
    left = expm(-.5j*h*a)
    middle = expm(.5j*h*c)
    right = expm(-1j*h*b)
    truth = expm(-1j*h*steps*(onsite + scale * sum(edges)))
    base = left @ middle @ right @ middle @ left
    fix = expm(.5*(scale*h)**(r+1) * correction)
    corrected = np.linalg.matrix_power(fix @ base @ fix, steps)
    base = np.linalg.matrix_power(base, steps)
    amplitude = np.max(abs(truth - base))
    corrected_amplitude = np.max(abs(truth - corrected))
    probability = np.max(abs(abs(truth)**2 - abs(base)**2))
    return np.array([amplitude, corrected_amplitude, probability])


def rates(values):
    return np.log2(np.array(values[:-1]) / np.array(values[1:]))


if __name__ == "__main__":
    np.set_printoptions(precision=4)
    for r in (1, 2, 3, 4, 6):
        start = {1: .04, 2: .08, 3: .12, 4: .24, 6: .5}[r]
        values = [errors(r, start / 2**k) for k in range(3)]
        print(f"r={r}  h={start}, {start/2}, {start/4}")
        print("uncorrected, corrected, probability errors")
        print(np.array(values))
        print("step exponents", rates(values)[:, :2])
        expected = 2*((r+1)//2) + 1
        assert abs(rates(values)[-1, 0] - expected) < .35
        assert abs(rates(values)[-1, 1] - (expected + 2*(r%2 == 0))) < .35
    for r in (1, 2, 3):
        values = [errors(r, .2, scale=.5/2**k, steps=3) for k in range(3)]
        print(f"r={r}, h=.2, n=3, hopping scales .5, .25, .125")
        print("probability errors", np.array(values)[:, 2])
        print("hopping exponents", rates(values)[:, 2])
        assert abs(rates(values)[-1, 2] - (2*r + 2)) < .4
