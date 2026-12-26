"""Run an 11-site comparison. See README.md for the grids and definitions."""
import argparse
import csv
from pathlib import Path

from gates import METHODS, np, run
from independent import simulate

GRID = [(m, 2) for m in METHODS] + [(m, s) for m in ("weighted", "dimer") for s in (1, 4)]
REF = Path("reference.npz")
RAW = Path("curves.npz")


def first_negative(x):
    hits = np.flatnonzero(x < 0)
    return hits[0] / 10 if hits.size else ""


def metrics(u, method, sub, trial, exact):
    err = trial - exact
    i = trial[:, 0]
    j = exact[:, 0]
    return {
        "U": u, "method": method, "h": .1/sub, "I_5.8": i[58],
        "first_negative_grid": first_negative(i), "reference_first_negative_grid": first_negative(j),
        "sign_mismatches": int(((i * j) < 0).sum()),
        "max_I": abs(err[:, 0]).max(), "rms_I": np.mean(err[:, 0]**2)**.5,
        "max_C": abs(err[:, 1]).max(), "rms_C": np.mean(err[:, 1]**2)**.5,
    }


def quick():
    ref = np.load(REF)["traces"][15]
    print("method      step         I(5.8)      max |I error|")
    print(f"reference            {ref[58,0]:+.9f}")
    for method, sub in (("weighted", 2), ("weighted", 4), ("dimer", 2)):
        row = metrics(15, method, sub, run(15, method, sub), ref)
        print(f"{method:10s}  {.1/sub:5.3f}    {row['I_5.8']:+.9f}       {row['max_I']:.9f}")


def reference():
    output = []
    for u in range(21):
        output.append(simulate(u))
        print(f"Full Hamiltonian U={u}", flush=True)
    np.savez_compressed(REF, traces=output)


def sweep():
    traces = {}
    for method, sub in GRID:
        key = f"{method}_{sub}"
        traces[key] = np.array([run(u, method, sub) for u in range(21)])
        print(f"Finished {key}", flush=True)
    np.savez_compressed(RAW, **traces)
    report()


def report():
    ref = np.load(REF)["traces"]
    curves = np.load(RAW)
    assert ref.shape == (21, 501, 2) and np.isfinite(ref).all()
    rows = []
    for method, sub in GRID:
        series = curves[f"{method}_{sub}"]
        assert series.shape == ref.shape and np.isfinite(series).all()
        rows.extend(metrics(u, method, sub, trial, base)
                    for u, (trial, base) in enumerate(zip(series, ref)))
    with open("errors.csv", "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for method, sub in GRID:
        matched = [r for r in rows if r["method"] == method and r["h"] == .1/sub]
        print(f"{method:10s}  {.1/sub:5.3f}  "
              f"max I error {max(r['max_I'] for r in matched):.7f}  "
              f"max C error {max(r['max_C'] for r in matched):.7f}  "
              f"sign misses {sum(r['sign_mismatches'] for r in matched)}")


if __name__ == "__main__":
    actions = {"quick": quick, "reference": reference, "sweep": sweep, "report": report}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=actions)
    actions[parser.parse_args().command]()
