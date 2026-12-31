"""Run cell-level and donor-level tests on simulated nested data where the
truth is known. Writes figures/demo.png and results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pseudoreplication import (simulate_nested, cell_level_test,
                               donor_level_test, donor_means,
                               variance_components, effective_sample_size)

SEED = 21
N_SIM = 400
CELL_COUNTS = [10, 50, 100, 500, 2000]
DONOR_SDS = [0.0, 0.25, 0.5, 1.0, 2.0]
N_DONORS = 3


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows = []
    for n_cells in CELL_COUNTS:
        cell_p, donor_p = [], []
        for _ in range(N_SIM):
            data = simulate_nested(rng, N_DONORS, n_cells, effect=0.0)
            cell_p.append(cell_level_test(data))
            donor_p.append(donor_level_test(data))
        rows.append(dict(table="cells", n_cells=n_cells,
                         cell_level_fpr=float(np.mean(np.array(cell_p) < 0.05)),
                         donor_level_fpr=float(np.mean(np.array(donor_p) < 0.05))))
    by_cells = pd.DataFrame(rows)

    rows = []
    for donor_sd in DONOR_SDS:
        cell_p, donor_p, iccs = [], [], []
        for _ in range(N_SIM):
            data = simulate_nested(rng, N_DONORS, 200, effect=0.0, donor_sd=donor_sd)
            cell_p.append(cell_level_test(data))
            donor_p.append(donor_level_test(data))
            iccs.append(variance_components(data)["icc"])
        rows.append(dict(table="icc", donor_sd=donor_sd,
                         mean_icc=float(np.mean(iccs)),
                         cell_level_fpr=float(np.mean(np.array(cell_p) < 0.05)),
                         donor_level_fpr=float(np.mean(np.array(donor_p) < 0.05)),
                         effective_n=effective_sample_size(200, 2 * N_DONORS,
                                                           float(np.mean(iccs)))))
    by_icc = pd.DataFrame(rows)

    pd.concat([by_cells, by_icc], ignore_index=True).to_csv(
        "results/summary.csv", index=False)

    example = simulate_nested(rng, N_DONORS, 200, effect=0.0, donor_sd=1.0)
    means, groups = donor_means(example)
    vc = variance_components(example)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    ax = axes[0]
    for donor in np.unique(example["donor"]):
        vals = example["value"][example["donor"] == donor]
        g = example["group"][example["donor"] == donor][0]
        x = donor + rng.normal(0, 0.06, size=len(vals))
        ax.scatter(x, vals, s=3, alpha=0.25,
                   color="#4C72B0" if g == 0 else "#C44E52")
        ax.plot([donor - 0.3, donor + 0.3], [vals.mean()] * 2, "k-", lw=2)
    ax.axhline(means[groups == 0].mean(), color="#4C72B0", ls="--", lw=1)
    ax.axhline(means[groups == 1].mean(), color="#C44E52", ls="--", lw=1)
    ax.set_xlabel("Donor (blue = control, red = case)")
    ax.set_ylabel("Measured value")
    ax.set_title(f"No real effect. Cell-level p = {cell_level_test(example):.1e},\n"
                 f"donor-level p = {donor_level_test(example):.2f}")
    ax.grid(alpha=0.3)

    ax = axes[1]
    ax.semilogx(by_cells.n_cells, by_cells.cell_level_fpr * 100, "o-",
                color="#C44E52", label="t-test on cells")
    ax.semilogx(by_cells.n_cells, by_cells.donor_level_fpr * 100, "s-",
                color="#4C72B0", label="t-test on donor means")
    ax.axhline(5, color="k", ls="--", lw=1, label="nominal 5%")
    ax.set_xlabel("Cells measured per donor")
    ax.set_ylabel("False positives (%)")
    ax.set_title(f"{N_DONORS} donors per group, no real difference")
    ax.set_ylim(-3, 103)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[2]
    ax.plot(by_icc.mean_icc, by_icc.cell_level_fpr * 100, "o-", color="#C44E52",
            label="t-test on cells")
    ax.plot(by_icc.mean_icc, by_icc.donor_level_fpr * 100, "s-", color="#4C72B0",
            label="t-test on donor means")
    ax.axhline(5, color="k", ls="--", lw=1)
    for _, r in by_icc.iterrows():
        ax.annotate(f"n_eff={r.effective_n:.0f}", (r.mean_icc, r.cell_level_fpr * 100),
                    fontsize=7, xytext=(4, -10), textcoords="offset points")
    ax.set_xlabel("Intraclass correlation (share of variance between donors)")
    ax.set_ylabel("False positives (%)")
    ax.set_title("1,200 cells, and what they are worth")
    ax.set_ylim(-3, 103)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    fig.suptitle("Pseudoreplication: your n is the number of donors", fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(by_cells.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print()
    print(by_icc.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"\nexample dataset: ICC {vc['icc']:.3f}, "
          f"between-donor variance {vc['var_between']:.3f}, "
          f"within-donor {vc['var_within']:.3f}")


if __name__ == "__main__":
    main()
