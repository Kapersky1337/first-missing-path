"""Destructive path interference in an interacting six-site, four-electron ring."""
from itertools import combinations
from surfaces import commutator, csv, edge, expm, np, paths, pi, rms, spin_lift, transform

PAIRS = list(combinations(range(6), 2))
OCC = np.array([[int(j in pair) for j in range(6)] for pair in PAIRS])
SITES = np.arange(6)
ONSITE = np.diag(((OCC*(2 + np.sin(SITES))) @ OCC.T).ravel())
FIELD = np.diag(OCC @ (.25*np.cos(SITES)))
ONSITE += spin_lift(FIELD)


def quantize(matrix):
    """Lift the one-body matrix into the sector with two fermions per spin."""
    out = np.zeros((len(PAIRS), len(PAIRS)), complex)
    for col, state in enumerate(PAIRS):
        for i, start in enumerate(state):
            for end in range(6):
                if end == state[1-i]:
                    continue
                after = tuple(sorted((state[1-i], end)))
                parity = (-1)**(i + after.index(end))
                out[PAIRS.index(after), col] += parity*matrix[end, start]
    assert np.max(abs(out-out.conj().T)) < 1e-14
    return spin_lift(out)


def run(flux):
    x = edge(6, 0, 1) + edge(6, 0, 2)
    y = edge(6, 3, 5) + edge(6, 4, 5, -np.exp(1j*flux))
    z = edge(6, 1, 3) + edge(6, 2, 4)
    g = quantize(paths(x, y, z))
    a, b, c = quantize(x), quantize(y), quantize(z)+ONSITE
    assert rms(commutator(commutator(a, c), b)-g) < 1e-13
    values = []
    for h in (.2, .1, .05, .025):
        exact = expm(-1j*h*(a+b+c))
        base = transform(a, b, c, g, h, False)
        repaired = transform(a, b, c, g, h, True)
        values.append([flux/pi, h, rms(exact-base), rms(exact-repaired)])
    exponents = np.log2(np.array(values[-2][2:])/np.array(values[-1][2:]))
    print("flux in pi units", flux/pi, "local exponents", exponents, flush=True)
    assert abs(exponents[0] - (5 if flux == pi else 3)) < .1
    assert abs(exponents[1] - 5) < .1
    return values


if __name__ == "__main__":
    with open("ring.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["flux_over_pi", "h", "base", "repair"])
        for phi in (0., pi/2, pi):
            writer.writerows(run(phi))
