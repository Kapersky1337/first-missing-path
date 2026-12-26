"""Two-axis recursion, a plaquette counterexample and destructive interference."""
from drive import csv, expm, np, pi, rms


def edge(length, j, k, value=-1.):
    a = np.zeros((length, length), complex)
    a[k, j] = value
    a[j, k] = np.conj(value)
    return a


def spin_lift(a):
    eye = np.eye(len(a))
    return np.kron(a, eye) + np.kron(eye, a)


def onsite(length, u):
    return np.diag(u*np.eye(length).ravel())


def positive(g, h):
    return expm(1j*h**3/48*g)


def transform(x, y, c, g, h, repair=True):
    a = expm(-.5j*h*(x+c))
    b = expm(-1j*h*(y+c))
    d = expm(.5j*h*c)
    step = a @ d @ b @ d @ a
    if repair:
        z = positive(g, h)
        step = z @ step @ z
    return step


def paths(x, y, z):
    return x @ z @ y + y @ z @ x


def flux_ring(phi):
    x = edge(6, 0, 1) + edge(6, 0, 2)
    y = edge(6, 3, 5) + edge(6, 4, 5, -np.exp(1j*phi))
    z = edge(6, 1, 3) + edge(6, 2, 4)
    g = paths(x, y, z)
    assert abs(g[5, 0] + 1 + np.exp(1j*phi)) < 1e-14
    return g[5, 0]


def square(scale):
    x = scale*edge(4, 0, 1)
    y = scale*edge(4, 2, 3)
    z = scale*(edge(4, 1, 2) + edge(4, 3, 0))
    step = transform(x, y, z, None, 1., False)
    exact = expm(-1j*(x+y+z))
    return abs(exact[3, 0])**2 - abs(step[3, 0])**2


def commutator(x, y):
    return x @ y - y @ x


def interactions(h):
    x, y = map(spin_lift, (edge(4, 0, 1), edge(4, 2, 3)))
    z = spin_lift(edge(4, 1, 2) + edge(4, 3, 0))
    c = z + onsite(4, 3)
    # A density interaction bridging the two exclusive supports.
    c[2, 2] += 2.
    g = commutator(commutator(x, z), y)
    g_full = commutator(commutator(x, c), y)
    assert np.linalg.norm(g_full-g) > .1
    exact = expm(-1j*h*(x+y+c))
    return [rms(transform(x, y, c, correction, h)-exact) for correction in (g, g_full)]


def surface(h):
    # 4 x 4 open lattice. Landau gauge with pi/3 plaquette flux.
    horizontal = [sum(edge(16, 4*j+i, 4*j+i+1) for j in range(4)) for i in range(3)]
    vertical = [sum(edge(16, 4*j+i, 4*j+i+4, -.8*np.exp(1j*pi*i/3))
                    for i in range(4)) for j in range(3)]
    x, z, y = horizontal
    p, s, q = vertical
    d = onsite(16, 4.5)
    exact = expm(-1j*h*(spin_lift(x+y+z+p+q+s)+d))
    # A single simultaneous cut is inadmissible. Both colors touch the same sites.
    broken = transform(spin_lift(x+p), spin_lift(y+q), spin_lift(z+s)+d,
                       spin_lift(paths(x+p, y+q, z+s)), h)
    gx = spin_lift(paths(x, y, z+p+q+s))

    def strips(outer_fix, inner_fix):
        def layer(t, horizontal_part):
            return transform(spin_lift(p), spin_lift(q), spin_lift(s+horizontal_part)+d,
                             spin_lift(paths(p, q, s+horizontal_part)), t, inner_fix)
        left = layer(h/2, x+z)
        minus = layer(-h/2, z)
        right = layer(h, y+z)
        step = left @ minus @ right @ minus @ left
        if outer_fix:
            correction = positive(gx, h)
            step = correction @ step @ correction
        return rms(step-exact)

    return rms(broken-exact), strips(True, False), strips(True, True)


def main():
    for phi in (0., pi/2, pi):
        print("Coherent amplitude", phi, flux_ring(phi), flush=True)
    scales = [.1, .05, .025, .0125]
    probabilities = np.array([square(scale) for scale in scales])
    coefficient = probabilities/np.array(scales)**4
    print("Square probability differences", probabilities)
    print("Final quartic coefficient", coefficient[-1])
    assert abs(coefficient[-1]+1/12) < 1e-4
    steps = (.12, .06, .03, .015)
    results = []
    for h in steps:
        values = [*interactions(h), *surface(h)]
        print(h, values, flush=True)
        results.append(values)
    exponents = np.log2(np.array(results[-2])/np.array(results[-1]))
    print("Local exponents", exponents, flush=True)
    assert np.max(abs(exponents - [3, 5, 3, 3, 5])) < .12
    with open("surfaces.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["h", "interaction_naive", "interaction_full", "cuts_simultaneous",
                         "cuts_outer_only", "cuts_recursive"])
        for h, values in zip(steps, results):
            writer.writerow([h, *values])


if __name__ == "__main__":
    main()
