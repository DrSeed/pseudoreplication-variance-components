# Pseudoreplication and Variance Components

> Three patients, three controls, 2,000 cells each. The cell-level t-test finds a difference 95% of the time. There is no difference.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated nested data by `demo.py`: one dataset with no real effect, the false positive rate as cells per donor grows, and how both depend on the intraclass correlation.

## Why This Exists

Single-cell and imaging experiments produce enormous numbers of measurements from a small number of biological units. Cells from one donor share that donor's genotype, batch, dissociation and day; they are not independent samples of anything. Running a test over cells answers a question about cells in those six people. If the claim is about patients versus controls, the sample size is six. This repo makes the consequence measurable.

## How It Works

| Function | What it does |
|----------|--------------|
| `simulate_nested` | Donors get a random offset; cells vary around their donor. No group effect unless you ask for one |
| `cell_level_test` | t-test over all cells — the wrong test |
| `donor_level_test` | Collapse to one mean per donor, then test those — the right one for a claim about donors |
| `variance_components` | One-way random-effects ANOVA: between-donor variance, within-donor variance, and the ICC |
| `effective_sample_size` | n / (1 + (cells-1)·ICC) — what the measurements are actually worth |

## Results

3 donors per group, no real difference, 400 simulations per setting:

| Cells per donor | cell-level false positives | donor-level false positives |
|-----------------|----------------------------|-----------------------------|
| 10    | 44.3% | 4.3% |
| 50    | 73.0% | 3.5% |
| 100   | 78.5% | 6.5% |
| 500   | 92.7% | 5.5% |
| 2,000 | 94.8% | 4.5% |

The donor-level test holds its nominal 5% whatever the cell count, because it is testing the thing that was actually replicated. The cell-level test gets *worse* with more cells — more measurements mean a tighter estimate of each donor's mean, and the donor-to-donor differences that remain are then overwhelmingly "significant".

Holding cells fixed at 200 per donor (1,200 cells in total) and varying how much donors differ:

| Donor SD | ICC | cell-level FPR | donor-level FPR | effective n |
|----------|-----|----------------|-----------------|-------------|
| 0.00 | 0.00 | 4.3%  | 3.7% | 965 |
| 0.25 | 0.05 | 57.5% | 5.5% | 104 |
| 0.50 | 0.19 | 76.0% | 2.8% | 30  |
| 1.00 | 0.44 | 87.0% | 5.8% | 14  |
| 2.00 | 0.74 | 91.5% | 6.0% | 8   |

An ICC of 0.05 — donors explaining five percent of the variance, which no one would describe as a batch problem — already takes the false positive rate from 5% to 57%, and turns 1,200 cells into 104 independent observations. At the ICC of 0.44 in the example dataset, those 1,200 cells are worth 14.

The left panel shows a single run: cell-level p = 0.0019, donor-level p = 0.83, same data, no effect simulated. The cell-level test is reading donor 3 against donors 4 and 5.

## When NOT to Use This

- **When the claim really is about cells.** "Cells with high X also have high Y" within a sample is a cell-level claim. Testing it over cells is correct.
- **Instead of a mixed model.** Donor means throw away within-donor information, and weight donors equally regardless of how many cells each contributed. A mixed model (`lme4`, `statsmodels.MixedLM`) or a pseudobulk design does better. Both of those also fix the problem; the point here is the size of the problem.
- **With very few donors.** Collapsing to 3 vs 3 leaves almost no power. The answer is more donors, not more cells — and if that is impossible, say so rather than testing cells.
- **For count data.** This simulates a continuous measure. Pseudobulk differential expression (sum counts per donor, then DESeq2 or edgeR) is the standard route for single-cell RNA-seq.

## The Uncomfortable Truth

Pseudoreplication is not a small bias to be noted in a limitations section. At a realistic ICC it turns a 5% error rate into an 87% one, and it is invisible in every diagnostic you would normally look at: the cells look fine, the p-value looks excellent, the effect size looks modest and plausible. The only clue is the design, and the design is usually described in one sentence of the methods.

## Further Reading

- Hurlbert S. H. "Pseudoreplication and the design of ecological field experiments." Ecological Monographs (1984).
- Lazic S. E. "The problem of pseudoreplication in neuroscientific studies: is it affecting your analysis?" BMC Neuroscience (2010).
- Aarts E., Verhage M., Veenvliet J. V., Dolan C. V. & van der Sluis S. "A solution to dependency: using multilevel analysis to accommodate nested data." Nature Neuroscience (2014).
- Squair J. W. et al. "Confronting false discoveries in single-cell differential expression." Nature Communications (2021).
- Zimmerman K. D., Espeland M. A. & Langefeld C. D. "A practical solution to pseudoreplication bias in single-cell studies." Nature Communications (2021).
