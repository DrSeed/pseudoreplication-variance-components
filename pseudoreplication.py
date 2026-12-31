"""Pseudoreplication: counting cells when you sampled donors.

Measure 5,000 cells from 3 patients and 5,000 from 3 controls, run a t-test on
10,000 cells, and you will find something. The sample size for a statement
about patients is 3, not 5,000, and nothing about the cells changes that.
"""
import numpy as np
from scipy import stats


def simulate_nested(rng, n_donors=3, n_cells=200, effect=0.0,
                    donor_sd=1.0, cell_sd=1.0):
    """Two groups of donors; many cells measured per donor.

    Every cell of a donor shares that donor's offset, which is what makes cells
    non-independent. Returns a dict of flat arrays: value, donor, group.
    """
    values, donors, groups = [], [], []
    donor_id = 0
    for group in (0, 1):
        for _ in range(n_donors):
            offset = rng.normal(0, donor_sd) + (effect if group == 1 else 0.0)
            cells = rng.normal(offset, cell_sd, size=n_cells)
            values.append(cells)
            donors.append(np.full(n_cells, donor_id))
            groups.append(np.full(n_cells, group))
            donor_id += 1
    return dict(value=np.concatenate(values), donor=np.concatenate(donors),
                group=np.concatenate(groups))


def cell_level_test(data):
    """The wrong test: every cell treated as an independent observation."""
    a = data["value"][data["group"] == 0]
    b = data["value"][data["group"] == 1]
    return float(stats.ttest_ind(a, b).pvalue)


def donor_level_test(data):
    """The right test for a statement about donors: collapse to one number per
    donor, then compare those."""
    means, groups = donor_means(data)
    return float(stats.ttest_ind(means[groups == 0], means[groups == 1]).pvalue)


def donor_means(data):
    donors = np.unique(data["donor"])
    means = np.array([data["value"][data["donor"] == d].mean() for d in donors])
    groups = np.array([data["group"][data["donor"] == d][0] for d in donors])
    return means, groups


def variance_components(data):
    """One-way random-effects ANOVA: split the variance into a between-donor
    and a within-donor part, and report the intraclass correlation.

    ICC is the share of variance that lives between donors. It is also the
    number that decides how badly pseudoreplication misleads.
    """
    donors = np.unique(data["donor"])
    k = len(donors)
    groups = [data["value"][data["donor"] == d] for d in donors]
    n = np.array([len(g) for g in groups])
    grand = data["value"].mean()
    ss_between = float(sum(len(g) * (g.mean() - grand) ** 2 for g in groups))
    ss_within = float(sum(((g - g.mean()) ** 2).sum() for g in groups))
    ms_between = ss_between / (k - 1)
    ms_within = ss_within / (len(data["value"]) - k)
    n0 = (n.sum() - (n ** 2).sum() / n.sum()) / (k - 1)
    var_between = max((ms_between - ms_within) / n0, 0.0)
    icc = var_between / (var_between + ms_within) if var_between + ms_within > 0 else 0.0
    return dict(var_between=var_between, var_within=ms_within, icc=float(icc))


def effective_sample_size(n_cells, n_donors, icc):
    """Design effect: correlated observations are worth fewer independent ones.

    n_eff = n_total / (1 + (n_cells - 1) * ICC)
    """
    total = n_cells * n_donors
    return total / (1 + (n_cells - 1) * icc)
