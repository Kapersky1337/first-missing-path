"""Compare 11-site methods through t=10. One thread, same sparse statevector backend.

The four-site block construction is independent of orders.py. Local orbitals
are grouped by spin. A length-three hopping therefore carries the parity
of the two interior sites of that spin.
"""
import csv
from time import process_time, perf_counter

from gates import INDEX, INITIAL, L, MASK, N, PAIR, lift, linalg, local_gate, np, observe, phase, sparse

P = 1 / (4 - 4**(1/3))
SUZUKI = (P, P, 1-4*P, P, P)
METHODS = ("weighted", "dimer", "three", "Suzuki4", "dimer4", "overlap", "symmetric", "corrected")


def grouping(start, width):
    """Map local spin masks and exterior configurations onto the full sector."""
    inside = ((1 << width) - 1) << start
    groups = []
    for count in range(width+1):
        options = [m for m in range(1 << width) if m.bit_count() == count]
        outside = sorted({int(b) & ~inside for b in MASK if (int(b) & inside).bit_count() == count})
        if not outside:
            continue
        addresses = np.array([[INDEX[b | m << start] for b in outside] for m in options])
        hop = np.zeros((len(options), len(options)))
        for i, s in enumerate(options):
            for j in range(width - 1):
                if (s >> j ^ s >> (j+1)) & 1:
                    hop[i, options.index(s ^ (3 << j))] = -1
        groups.append((np.array(options), addresses, hop))
    return groups


def block(start, stop, dt, u):
    """A direct sum of local Hamiltonians indexed by the two particle numbers."""
    width = stop - start
    if width == 1:
        return phase(dt*u, start)
    if width == 2:
        return lift(local_gate(u, 0, dt, "dimer"), start)
    groups = grouping(start, width)
    rows, cols, values = [], [], []
    for a, x, k in groups:
        for b, y, l in groups:
            ia = (a[:, None] >> np.arange(width)) & 1
            ib = (b[:, None] >> np.arange(width)) & 1
            ham = np.kron(k, np.eye(len(b))) + np.kron(np.eye(len(a)), l)
            ham += np.diag(u * (ia @ ib.T).ravel())
            local = linalg.expm(-1j * dt * ham)
            idx = (N*x[:, None, :, None] + y[None, :, None, :]).reshape(len(a)*len(b), -1)
            i, j = np.nonzero(local)
            rows.append(idx[i].ravel())
            cols.append(idx[j].ravel())
            values.append(np.repeat(local[i, j], idx.shape[1]))
    return sparse.csr_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
                             shape=(N*N, N*N))


def endpoint(start, angle):
    """Both spins of exp(-i angle (c†_j c_{j+3}+h.c.))."""
    rotation = np.eye(N, dtype=complex)
    for i, state in enumerate(MASK):
        s = int(state >> start)
        if (s ^ (s >> 3)) & 1:
            col = INDEX[state ^ (9 << start)]
            sign = (-1)**(s & 6).bit_count()
            rotation[i, i] = np.cos(angle)
            rotation[i, col] = -1j * sign * np.sin(angle)
    op = sparse.csr_matrix(rotation)
    return sparse.kron(op, op, format="csr")


def schedule(method, sub, u):
    """Return sparse gates in application order, merging adjacent identical layers."""
    h = .1/sub
    layers = []
    def add(name, duration):
        if layers and layers[-1][0] == name:
            duration += layers.pop()[1]
        if duration != 0:
            layers.append((name, duration))
    for _ in range(sub):
        if method in ("overlap", "symmetric", "corrected"):
            if method == "corrected":
                add("K", h**3/48)
            for name, dt in (("A", h/2), ("C", -h/2), ("B", h), ("C", -h/2), ("A", h/2)):
                if method != "overlap":
                    add(name, dt)
            if method == "overlap":
                add("A", h)
                add("C", -h)
                add("B", h)
            if method == "corrected":
                add("K", h**3/48)
        else:
            for coefficient in SUZUKI if method.endswith("4") else (1,):
                t = coefficient*h
                add("E", t/2)
                if method in ("three", "Suzuki4"):
                    add("O", t/2)
                    add("D", t)
                    add("O", t/2)
                else:
                    add("O", t)
                add("E", t/2)

    def build(name, dt):
        if name == "D":
            return [sparse.diags(np.exp(-1j*dt*u*PAIR.ravel()), format="csr")]
        if name == "K":
            return [endpoint(j, dt) for j in range(0, L-3, 2)]
        if name in ("A", "B", "C"):
            omitted = {"A": (0,), "B": (2,), "C": (0, 2)}[name]
            ends = [0] + [j+1 for j in range(L-1) if j % 4 in omitted] + [L]
            return [block(i, j, dt, u) for i, j in zip(ends, ends[1:])]
        kind = "dimer" if method.startswith("dimer") else "weighted" if method == "weighted" else "separate"
        out = [lift(local_gate(u, j, dt, kind), j) for j in range(int(name == "O"), L-1, 2)]
        if name == "E" and kind == "dimer":
            out.append(phase(dt*u, L-1))
        return out

    cache, order = {}, []
    for key in layers:
        if key not in cache:
            cache[key] = build(*key)
        order.extend(cache[key])
    return order


def test(method, sub, ref, u=15):
    start = process_time()
    gates = schedule(method, sub, u)
    elapsed = process_time() - start
    wave = np.zeros(N*N, complex)
    wave[N*INITIAL+INITIAL] = 1
    traces = [observe(wave)]
    wall = perf_counter()
    start = process_time()
    for _ in range(100):
        for g in gates:
            wave = g @ wave
        traces.append(observe(wave))
    cpu = process_time() - start
    wall = perf_counter() - wall
    assert abs(np.vdot(wave, wave) - 1) < 1e-10
    diff = np.array(traces) - ref[u, :101]
    return {"U": u, "method": method, "h": .1/sub, "max_I": abs(diff[:, 0]).max(),
            "max_C": abs(diff[:, 1]).max(), "I_5.8": traces[58][0], "setup_cpu_s": elapsed,
            "run_cpu_s": cpu, "run_wall_s": wall, "matvecs": len(gates)*100,
            "stored_entries_applied": 100*sum(g.nnz for g in gates)}


if __name__ == "__main__":
    ref = np.load("reference.npz")["traces"]
    with open("cost.csv", "w", newline="") as out:
        for i, method in enumerate(METHODS):
            for sub in (1, 2):
                row = test(method, sub, ref)
                if i == 0 and sub == 1:
                    writer = csv.DictWriter(out, fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                out.flush()
                print(method, sub, row["max_I"], row["run_cpu_s"], flush=True)
