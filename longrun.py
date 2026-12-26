"""Full 11-site comparison at h=.1 with 501 observations per interaction."""
import csv
from time import process_time

from cost import INITIAL, N, np, observe, schedule
from study import metrics

METHODS = ("Suzuki4", "dimer4", "overlap", "symmetric", "corrected")


def evaluate(u, method, exact):
    start = process_time()
    gates = schedule(method, 1, u)
    setup = process_time() - start
    wave = np.zeros(N*N, complex)
    wave[N*INITIAL+INITIAL] = 1
    traces = [observe(wave)]
    start = process_time()
    for _ in range(500):
        for gate in gates:
            wave = gate @ wave
        traces.append(observe(wave))
    cpu = process_time() - start
    norm_drift = abs(np.vdot(wave, wave) - 1)
    assert norm_drift < 1e-9
    series = np.array(traces)
    row = metrics(u, method, 1, series, exact)
    row.update(setup_cpu_s=setup, run_cpu_s=cpu, final_norm2_drift=norm_drift,
               matvecs=500*len(gates), stored_entries_applied=500*sum(g.nnz for g in gates))
    return row, series


if __name__ == "__main__":
    ref = np.load("reference.npz")["traces"]
    curves = {m: np.empty_like(ref) for m in METHODS}
    with open("long.csv", "w", newline="") as out:
        couplings = (15, 20, 0, 1, 5, 10) + tuple(u for u in range(21) if u not in (15, 20, 0, 1, 5, 10))
        for u in couplings:
            for method in METHODS:
                row, curves[method][u] = evaluate(u, method, ref[u])
                if u == couplings[0] and method == METHODS[0]:
                    writer = csv.DictWriter(out, fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                out.flush()
                print(u, method, row["max_I"], row["run_cpu_s"], flush=True)
    np.savez_compressed("long.npz", **curves)
