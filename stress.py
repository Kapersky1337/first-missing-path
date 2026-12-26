"""Exhaust the half-filled, spin-balanced six-site occupation basis.

Dense diagonalization of entire layers, independent of the 11-site gate code.
The 2x3 ladder is an exploratory third-matching extension.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import csv
from itertools import combinations, product

import numpy as np
from scipy.linalg import eigh

TIMES = (.5, 2, 5, 10, 25, 50)
U_VALUES = (0, 1, 5, 10, 15, 20)
H = .05
CHAINS = (((0, 1), (2, 3), (4, 5)), ((1, 2), (3, 4)))
LADDER = (((0, 1), (3, 4)), ((1, 2), (4, 5)), ((0, 3), (1, 4), (2, 5)))
MASKS = [sum(1 << j for j in x) for x in combinations(range(6), 3)]
BASIS = [a + (b << 6) for a, b in product(MASKS, repeat=2)]
INDEX = {s: i for i, s in enumerate(BASIS)}
SIZE = len(BASIS)
DOUBLE = np.array([[(s >> j) & (s >> (6+j)) & 1 for j in range(6)] for s in BASIS])
PAIRED = DOUBLE.sum(axis=1) == 3


def hopping(edges):
    matrix = np.zeros((SIZE, SIZE))
    for row, state in enumerate(BASIS):
        for l, r in edges:
            for offset in (0, 6):
                a, b = l + offset, r + offset
                if (state >> a ^ state >> b) & 1:
                    col = INDEX[state ^ (1 << a) ^ (1 << b)]
                    between = state & ((1 << b) - (1 << (a+1)))
                    matrix[row, col] = -(-1)**between.bit_count()
    assert np.array_equal(matrix, matrix.T)
    return matrix


def phases(ham):
    vals, vecs = eigh(ham, driver="evd")
    return lambda t: (vecs * np.exp(-1j*t*vals)) @ vecs.T


def step(layers, incident, onsite, method):
    d = onsite.sum(axis=1)
    weights = {
        "weighted": incident / incident.sum(axis=0),
        "uniform": np.full(incident.shape, 1/len(layers)),
        "separate": np.zeros_like(incident),
        "dimer": np.ones_like(incident),
    }[method]
    pieces = [k + np.diag(onsite @ w) for k, w in zip(layers, weights)]
    result = phases(pieces[-1])(H)
    for ham in reversed(pieces[:-1]):
        g = phases(ham)(H/2)
        if method == "dimer":
            z = np.exp(.5j*H*d)
            result = z[:, None] * result * z[None, :]
        result = g @ result @ g
    if method == "separate":
        z = np.exp(-.5j*H*d)
        result = z[:, None] * result * z[None, :]
    assert np.max(abs(result.conj().T @ result - np.eye(SIZE))) < 5e-12
    return result


def losses(unitary, exact):
    """One minus squared normalized overlap. Orthogonal projection avoids cancellation."""
    data = []
    for t, target in zip(TIMES, exact):
        trial = np.linalg.matrix_power(unitary, round(t/H))
        norms = np.sum(abs(trial)**2, axis=0)
        assert np.max(abs(norms - 1)) < 2e-10
        projection = np.sum(target.conj() * trial, axis=0) / np.sum(abs(target)**2, axis=0)
        data.append(np.sum(abs(trial - projection * target)**2, axis=0) / norms)
    return np.array(data)


def study(name, graph):
    layers = [hopping(edges) for edges in graph]
    incident = np.array([[int(any(j in edge for edge in edges)) for j in range(6)]
                         for edges in graph])
    data, rows = {}, []
    for u in U_VALUES:
        onsite = u * DOUBLE
        truth = phases(sum(layers) + np.diag(onsite.sum(axis=1)))
        exact = [truth(t) for t in TIMES]
        loss = {method: losses(step(layers, incident, onsite, method), exact)
                for method in ("weighted", "uniform", "separate", "dimer")}
        for method, samples in loss.items():
            data[f"{method}_{u}"] = samples
            for t, trial, fixed in zip(TIMES, samples, loss["dimer"]):
                rows.append({
                    "U": u, "time": t, "method": method, "mean": trial.mean(),
                    "median": np.median(trial), "max": trial.max(),
                    "mean_paired": trial[PAIRED].mean(),
                    "dimer_better": int((fixed < trial - 1e-10).sum()),
                    "dimer_worse": int((fixed > trial + 1e-10).sum()),
                    "max_excess_dimer_loss": max(fixed - trial),
                })
        print(name, u, "mean final loss", {k: float(v[-1].mean()) for k, v in loss.items()},
              flush=True)
    with open(f"{name}.csv", "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    np.savez_compressed(f"{name}.npz", **data, states=BASIS, times=TIMES)


if __name__ == "__main__":
    study("chain", CHAINS)
    study("ladder", LADDER)
