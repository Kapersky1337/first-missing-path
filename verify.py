"""Independent 11-site whole-layer gate check and audit of archived results."""
import csv

from cost import INDEX, L, MASK, N, PAIR, np, schedule, sparse
from scipy.sparse.linalg import expm_multiply
from study import metrics


def direct_layer(edges, span=1):
    """Second-quantize a real positive hopping with explicit fermionic signs."""
    ans = np.zeros((N, N))
    for i, state in enumerate(MASK):
        occ = [s for s in range(L) if state & (1 << s)]
        for j in edges:
            if j in occ and j+span not in occ:
                dest = occ.copy()
                a = dest.index(j)
                dest[a] += span
                dest.sort()
                b = dest.index(j+span)
                col = INDEX[sum(1 << s for s in dest)]
                ans[i, col] = ans[col, i] = (-1)**(a-b)
    mat = sparse.csr_matrix(ans)
    return sparse.kronsum(mat, mat, format="csr")


def validate_step(u=15, h=.1):
    onsite = sparse.diags(u*PAIR.ravel(), format="csr")
    a, b, c = [onsite - direct_layer([j for j in range(L-1) if j % 4 not in cut])
               for cut in ((0,), (2,), (0, 2))]
    k = direct_layer(range(0, L-3, 2), 3)
    rng = np.random.default_rng(580)
    wave = rng.normal(size=N*N) + 1j*rng.normal(size=N*N)
    wave /= np.linalg.norm(wave)
    trial = wave
    for g in schedule("corrected", 1, u):
        trial = g @ trial
    truth = wave
    for t, layer in ((h**3/48, k), (h/2, a), (-h/2, c), (h, b),
                     (-h/2, c), (h/2, a), (h**3/48, k)):
        truth = expm_multiply(-1j*t*layer, truth)
    error = np.linalg.norm(trial - truth)
    print("Whole-layer discrepancy, 2-norm", error)
    assert error < 1e-11


def verify_metrics(path, filename):
    ref = np.load("reference.npz")["traces"]
    curves = np.load(filename)
    with open(path) as src:
        rows = list(csv.DictReader(src))
    assert len(rows) == len(curves.files) * len(ref)
    totals = {}
    for row in rows:
        u, method, sub = int(row["U"]), row["method"], round(.1 / float(row["h"]))
        key = method if path == "long.csv" else f"{method}_{sub}"
        values = metrics(u, method, sub, curves[key][u], ref[u])
        for field, value in values.items():
            if type(value) == str:
                assert row[field] == value
            else:
                assert abs(float(row[field]) - value) < 1e-12
        totals.setdefault(key, []).append(values)
    for key, records in totals.items():
        assert sorted(r["U"] for r in records) == list(range(21))
        print(key, "max I error", max(r["max_I"] for r in records),
              "sign mismatches", sum(r["sign_mismatches"] for r in records))
    return {key: {u: next(r for r in data if r["U"] == u) for u in range(21)}
            for key, data in totals.items()}


def extra_controls():
    ref = np.load("reference.npz")["traces"][15]
    traces = np.load("controls.npz")
    with open("controls.csv") as src:
        rows = list(csv.DictReader(src))
    assert len(rows) == len(traces.files) == 12
    values = {}
    for row in rows:
        method = row["method"]
        sub = round(.1 / float(row["h"]))
        rec = metrics(15, method, sub, traces[method], ref)
        for statistic in ("max_I", "max_C", "rms_I", "rms_C"):
            assert abs(rec[statistic] - float(row[statistic])) < 1e-12
        values[method] = rec["max_I"]
    trial = values.pop("corrected")
    half = values.pop("Suzuki4-dimer-half")
    print("Strongest extra control, same step", min(values, key=values.get), min(values.values())/trial)
    print("Half-step dimer4 imbalance ratio", half/trial)


def dense_results(name):
    data = np.load(f"{name}.npz")
    assert len(np.unique(data["states"])) == 400
    for method in ("weighted", "uniform", "separate"):
        differences = []
        for u in (0, 1, 5, 10, 15, 20):
            diff = data[f"{method}_{u}"] - data[f"dimer_{u}"]
            assert diff.shape == (6, 400) and np.all(np.isfinite(diff))
            if u == 0:
                assert max(abs(diff).ravel()) < 1e-10
            else:
                differences.append(diff)
            if u == 15:
                assert (diff[-1] > 1e-10).all()
        diff = np.array(differences)
        print(name, method, "improved / worse", (diff > 1e-10).sum(), (diff < -1e-10).sum())


if __name__ == "__main__":
    validate_step()
    extra_controls()
    verify_metrics("errors.csv", "curves.npz")
    results = verify_metrics("long.csv", "long.npz")
    for baseline in ("Suzuki4", "dimer4", "symmetric", "overlap"):
        for stat in ("max_I", "max_C", "rms_I", "rms_C"):
            ratios = np.array([results[baseline][u][stat] / results["corrected"][u][stat]
                               for u in range(21)])
            print(baseline, stat, "better on", int((ratios > 1).sum()),
                  "median", np.median(ratios), "ratio at 15", ratios[15])
    for graph in ("chain", "ladder"):
        dense_results(graph)
