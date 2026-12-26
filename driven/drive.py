"""A driven 2 x 4 flux ladder with one electron per spin. All 64 input columns."""
import os
for name in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
             "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import csv
from math import pi, sin, cos, sqrt
from time import process_time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

L = 8
U = 6.
FLUX = .7*pi
STOP = 2.
EYE = np.eye(L**2, dtype=complex)
X = np.arange(L) % 4
POSITION = (X[:, None] + X[None, :]).ravel()
D = U * np.eye(L).ravel()
DENSITY = np.repeat(np.eye(L), L, axis=0) + np.tile(np.eye(L), (L, 1))


def potential(t):
    return .65 * sin(2.1*t) + .18 * sin(4.3*t)


def derivative(t):
    return .65*2.1*cos(2.1*t) + .18*4.3*cos(4.3*t)


def phase(t):
    return np.exp(1j * potential(t) * POSITION)


def lift(matrix):
    return np.kron(matrix, np.eye(L)) + np.kron(np.eye(L), matrix)


def edges(t, gauge):
    """Forward matrix elements carry the phase of the Peierls substitution."""
    a = potential(t) if gauge == "vector" else 0.
    x, y, z = np.zeros((3, L, L), dtype=complex)
    for leg in (0, 1):
        theta = a + FLUX/2*(-1)**leg
        for j, group in enumerate((x, z, y)):
            first = 4*leg + j
            group[first+1, first] = -np.exp(1j*theta)
    for j in range(4):
        z[j+4, j] = -.8
    return tuple(matrix + matrix.conj().T for matrix in (x, y, z))


def blocks(t, gauge):
    x, y, z = edges(t, gauge)
    d = D if gauge == "vector" else D + derivative(t)*POSITION
    c = np.diag(d) + lift(z)
    return c+lift(x), c, c+lift(y)


def total(t, gauge):
    x, y, z = edges(t, gauge)
    d = D if gauge == "vector" else D + derivative(t)*POSITION
    return np.diag(d) + lift(x+y+z)


def reference(gauge):
    def rhs(t, state):
        return (-1j*total(t, gauge) @ state.reshape(EYE.shape)).ravel()
    sol = solve_ivp(rhs, (0., STOP), EYE.ravel(), method="DOP853", t_eval=[STOP],
                    rtol=2e-13, atol=2e-15)
    assert sol.success
    return sol.y[:, -1].reshape(EYE.shape)


def rotation(t, h, gauge, bare=False):
    x, y, z = edges(t, gauge)
    g = x @ z @ y + y @ z @ x
    if bare:
        g = -abs(g)
    return expm(1j * h**3 / 48 * lift(g))


def cf4(fun, left, right):
    """Two-exponential fourth-order commutator-free Magnus step, either direction."""
    h = right-left
    midpoint, offset = (left+right)/2, h*sqrt(3)/6
    earlier, later = fun(midpoint-offset), fun(midpoint+offset)
    a, b = (3-2*sqrt(3))/12, (3+2*sqrt(3))/12
    return expm(-1j*h*(a*earlier + b*later)) @ expm(-1j*h*(b*earlier + a*later))


def circuit(t, h, gauge, mode):
    mid = t + h/2
    if mode == "full":
        return cf4(lambda time: total(time, gauge), t, t+h)
    if mode == "frozen":
        a, c, b = blocks(mid, gauge)
        half = expm(-.5j*h*a)
        minus = expm(.5j*h*c)
        base = half @ minus @ expm(-1j*h*b) @ minus @ half
        r = rotation(mid, h, gauge)
        return r @ base @ r
    def unit(layer, left, right):
        return cf4(lambda time: blocks(time, gauge)[layer], left, right)
    base = (unit(0, mid, t+h) @ unit(1, t+h, mid) @ unit(2, t, t+h)
            @ unit(1, mid, t) @ unit(0, t, mid))
    if mode == "base":
        return base
    start = rotation(t, h, gauge, mode == "bare")
    end = rotation(t+h, h, gauge, mode == "bare")
    return end @ base @ start


def run(steps, gauge, mode):
    h = STOP/steps
    out = EYE
    for i in range(steps):
        out = circuit(i*h, h, gauge, mode) @ out
    return out


def rms(a):
    return np.linalg.norm(a) / sqrt(a.shape[1])


def gauge_transform(mat, left=0., right=STOP):
    return phase(right)[:, None] * mat * phase(left).conj()[None, :]


def exact_block_gauge_test():
    """A pure change of gauge applied to all five approximate segments."""
    t, h = .18, .15
    mid = t+h/2
    a = EYE
    b = EYE
    for index, left, right in ((0, t, mid), (1, mid, t), (2, t, t+h),
                               (1, t+h, mid), (0, mid, t+h)):
        layer = cf4(lambda s: blocks(s, "scalar")[index], left, right)
        a = layer @ a
        b = gauge_transform(layer, left, right) @ b
    end = rotation(t+h, h, "scalar") @ a @ rotation(t, h, "scalar")
    alt = rotation(t+h, h, "vector") @ b @ rotation(t, h, "vector")
    shift = rms(alt - gauge_transform(end, t, t+h))
    print("Paired-gauge algebra residual", shift)
    assert shift < 5e-13


def main():
    exact_block_gauge_test()
    truth = {g: reference(g) for g in ("vector", "scalar")}
    discrepancy = rms(truth["vector"] - gauge_transform(truth["scalar"]))
    print("Reference gauge residual", discrepancy, flush=True)
    assert discrepancy < 2e-11
    raw = dict(truth)
    rows = []
    for mode in ("base", "bare", "frozen", "repair", "full"):
        for n in (8, 16, 32, 64, 128):
            prior = {}
            start = process_time()
            for gauge in ("vector", "scalar"):
                trial = run(n, gauge, mode)
                assert rms(trial.conj().T @ trial-EYE) < 2e-11
                diff = trial-truth[gauge]
                raw[f"{mode}_{gauge}_{n}"] = trial
                density = (abs(trial)**2 - abs(truth[gauge])**2).T @ DENSITY
                prior[gauge] = (trial, rms(diff), np.max(abs(density)))
            cost = process_time() - start
            rv, rs = prior["vector"], prior["scalar"]
            row = {"method": mode, "steps": n, "h": STOP/n, "vector_rms": rv[1],
                   "scalar_rms": rs[1], "density_vector": rv[2], "density_scalar": rs[2],
                   "gauge_rms": rms(rv[0]-gauge_transform(rs[0])), "cpu_seconds_both": cost}
            print(mode, n, rv[1], rs[1], row["gauge_rms"], cost, flush=True)
            rows.append(row)
        expected = 4 if mode in ("repair", "full") else 2
        measured = np.log2(rows[-2]["vector_rms"] / rows[-1]["vector_rms"])
        print("order", mode, measured, flush=True)
        assert abs(measured-expected) < .15
    with open("drive.csv", "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    np.savez_compressed("drive.npz", **raw)


if __name__ == "__main__":
    main()
