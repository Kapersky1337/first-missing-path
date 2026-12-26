"""Check archived column errors, observable errors and gauge consistency offline."""
from drive import DENSITY, EYE, L, csv, gauge_transform, np, rms


def main():
    data = np.load("drive.npz")
    assert len(data.files) == 52
    residual = rms(data["vector"]-gauge_transform(data["scalar"]))
    print("Reference gauge residual", residual)
    assert residual < 2e-11
    with open("drive.csv") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 25
    pairs = np.arange(L)*(L+1)
    def doublon(matrix):
        return (abs(matrix[pairs])**2).sum(axis=0)
    baseline = doublon(data["vector"])
    print("Mean final pair probability for eight initially paired states", baseline[pairs].mean())
    for row in rows:
        name, steps = row["method"], int(row["steps"])
        trial = {g: data[f"{name}_{g}_{steps}"] for g in ("vector", "scalar")}
        for gauge, matrix in trial.items():
            assert rms(matrix.conj().T @ matrix - EYE) < 2e-11
            error = rms(matrix-data[gauge])
            assert abs(error - float(row[f"{gauge}_rms"])) < 1e-12
            density = (abs(matrix)**2 - abs(data[gauge])**2).T @ DENSITY
            assert abs(abs(density).max() - float(row[f"density_{gauge}"])) < 1e-12
        gap = rms(trial["vector"] - gauge_transform(trial["scalar"]))
        assert abs(gap - float(row["gauge_rms"])) < 1e-12
        if steps == 128:
            print(name, "max pair error across 64 inputs", max(abs(doublon(trial["vector"])-baseline)))
    print("Checked", len(rows), "pairs of driven propagators")


if __name__ == "__main__":
    main()
