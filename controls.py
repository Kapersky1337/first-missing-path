"""Extra fourth-order comparisons for U/J = 15. See README for citations."""
import csv
from itertools import product
from math import factorial
from time import process_time

from cost import INITIAL, L, N, PAIR, SUZUKI, lift, local_gate, np, observe, phase, schedule, sparse
from study import metrics


def palindrome(first, center):
    return first + [center] + first[::-1]


def strang(stages):
    raw = []
    for p in stages:
        raw.extend(palindrome([("a", p/2), ("b", p/2)], ("c", p)))
    return raw


# Auzinger and Ketcheson's 21-factor AK 11-4. Table 4.3 in Haberlik (2018).
ak = palindrome(list(zip("abcabcabca", (
    .257069044488538534, .296061717549380091, .592448417648034871,
    .432582164538475621, .704720077493718759, .819259857623654322,
    -.031637836548173035, -.046163676369010239, -.911708275271689193,
    -.158013372478841120))), ("b", -.909236237348177222))
# Blanes and Moan S6 for a genuine two-way split.
x = (.0792036964311957, .353172906049774, -.0420650803577195)
y = (.209515106613362, -.143851773179818)
bm = palindrome([term for pair in zip(x, y+(.5-sum(y),))
                 for term in zip("ab", pair)], ("a", 1-2*sum(x)))
# McLachlan's five-stage symmetric composition of a symmetric second-order method.
w = [.28, .62546642846767004501]
mc = palindrome(w, 1-2*sum(w))


def word_check(factors):
    """Compute every noncommutative Taylor coefficient through degree four."""
    poly = {"": 1.}
    for key, value in factors:
        new = {}
        for word, coefficient in poly.items():
            for power in range(5-len(word)):
                new_word = word + key*power
                new[new_word] = new.get(new_word, 0.) + coefficient * value**power / factorial(power)
        poly = new
    for k in range(5):
        for letters in product(sorted(set(a for a, _ in factors)), repeat=k):
            assert abs(poly.get("".join(letters), 0) - 1/factorial(k)) < 1e-13


def composed_bm():
    """Lift the S6 two-way formula to alternating ABC and CBA stages."""
    coeff = [0.]
    for _, t in bm:
        coeff.append(t - coeff[-1])
    assert abs(coeff[-1]) < 1e-14
    return [(letter, t) for i, t in enumerate(coeff[1:-1])
            for letter in ("abc" if i%2 == 0 else "cba")]


def circuit(factors, split, method, u=15, h=.1):
    layers = []
    for letter, t in factors:
        key = split[ord(letter)-ord("a")]
        if layers and layers[-1][0] == key:
            t += layers.pop()[1]
        if abs(t) > 1e-14:
            layers.append((key, t))
    gates, cache = [], {}
    for key, t in layers:
        dt = t*h
        if (key, t) not in cache:
            if key == "D" or key == "Z":
                dt *= -1 if key == "Z" else 1
                items = [sparse.diags(np.exp(-1j*dt*u*PAIR.ravel()), format="csr")]
            else:
                kind = "dimer" if method == "whole" else method
                items = [lift(local_gate(u, 0 if method == "whole" else j, dt, kind), j) for j in range(int(key=="O"), L-1, 2)]
                if method == "whole":
                    items.append(phase(dt*u, L-1 if key == "E" else 0))
                if method == "dimer" and key == "E":
                    items.append(phase(dt*u, L-1))
            cache[key, t] = items
        gates.extend(cache[key, t])
    return gates


def jobs():
    for name, factors in (("Suzuki4", strang(SUZUKI)), ("AK11-4", ak)):
        for split in ("EOD", "EDO", "DEO"):
            yield f"{name}-{split}", circuit(factors, split, "separate")
    yield "Blanes-Moan-weighted", circuit(bm, "EO", "weighted")
    yield "McLachlan-dimer", circuit([(a, t) for a, t in strang(mc) if a != "b"],
                                    "EOO", "dimer")
    yield "Suzuki4-dimer", schedule("dimer4", 1, 15)
    yield "Blanes-Moan-composed", circuit(composed_bm(), "EZO", "whole")
    yield "Suzuki4-dimer-half", schedule("dimer4", 2, 15)
    yield "corrected", schedule("corrected", 1, 15)


if __name__ == "__main__":
    for factors in (ak, bm, composed_bm(), strang(mc), strang(SUZUKI)):
        word_check(factors)
    exact = np.load("reference.npz")["traces"][15]
    previous = np.load("long.npz")
    duplicates = {"Suzuki4-EOD": "Suzuki4", "Suzuki4-dimer": "dimer4", "corrected": "corrected"}
    curves = {}
    with open("controls.csv", "w", newline="") as out:
        for i, (name, gates) in enumerate(jobs()):
            wave = np.zeros(N*N, complex)
            wave[INITIAL*(N+1)] = 1
            series = [observe(wave)]
            start = process_time()
            for _ in range(500):
                for g in gates:
                    wave = g @ wave
                series.append(observe(wave))
            elapsed = process_time() - start
            assert abs(np.vdot(wave, wave) - 1) < 1e-9
            series = np.array(series)
            curves[name] = series
            if name in duplicates:
                assert np.max(abs(series - previous[duplicates[name]][15])) < 1e-10
            row = metrics(15, name, 2 if name.endswith("-half") else 1, series, exact)
            row.update(run_cpu_s=elapsed, matvecs=500*len(gates),
                       stored_entries_applied=500*sum(g.nnz for g in gates))
            if i == 0:
                writer = csv.DictWriter(out, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            print(name, row["max_I"], elapsed, flush=True)
    np.savez_compressed("controls.npz", **curves)
