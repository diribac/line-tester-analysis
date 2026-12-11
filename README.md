# Line × Tester Analysis for Sorghum Hybrid Breeding (R)

[![Run line x tester analysis](https://github.com/diribac/line-tester-analysis/actions/workflows/run-analysis.yml/badge.svg)](https://github.com/diribac/line-tester-analysis/actions/workflows/run-analysis.yml)

A complete **line × tester** (Kempthorne 1957) workflow for hybrid breeding. It estimates **general and specific combining ability (GCA/SCA)**, gene action, **heterosis**, and **heterotic groups**: the analyses used to choose seed parents and restorers and to decide which hybrids to advance. Every formula is written out in base R, with lme4 for the variance components.

> **Note:** the data are **simulated** to resemble a sorghum A-line × R-line testcross trial. The true heterotic groups are known, so the analysis can be checked. No real breeding-program data are used.

---

## 🌾 The trial

| | |
|---|---|
| Female lines (A/B-lines) | 12 (L01–L12) |
| Male testers (restorer R-lines) | 4 (T1–T4; T1–T2 in heterotic group I, T3–T4 in group II) |
| Entries | 48 hybrids + 16 parents + 2 commercial check hybrids = 66 |
| Design | RCBD, 3 reps × 3 Kansas locations (Manhattan, Hays, Garden City) = 594 plots |
| Traits | Grain yield (t/ha), days to flowering, plant height (cm) |

## 🔬 Analyses

1. **ANOVA with the line × tester partition.** Entries are split into parents, crosses and parents vs crosses. Crosses are split into lines, testers and lines × testers, each with its interaction with environments. Lines and testers are tested against the line × tester mean square (Kempthorne), and the proportional contribution of each to the crosses is reported.
2. **GCA effects** of every line and tester and **SCA effects** of every hybrid, with standard errors and t-tests.
3. **Gene action** from a mixed model: σ²GCA, σ²SCA, additive (σ²A = 2σ²GCA for inbred parents) and dominance (σ²D = σ²SCA) variance, **Baker's ratio**, degree of dominance, and narrow-sense heritability.
4. **Heterosis**: mid-parent (MPH), better-parent (BPH) and **standard heterosis** against the best commercial check, with t-tests.
5. **Heterotic grouping**: each line is assigned to a group from its SCA with testers of known groups.
6. **Predicting hybrids**: GCA sum vs mid-parent per se performance.

## 📊 Key results (grain yield)

**ANOVA:** lines (p < 0.05), testers (p < 0.001) and lines × testers (p < 0.001) are all significant. Lines contribute 28.7% of the variation among crosses, testers 39.5% and lines × testers 31.9%.

**Gene action**

| Trait | σ²A | σ²D | Baker's ratio | Interpretation |
|---|---|---|---|---|
| Grain yield | 0.243 | 0.142 | 0.63 | Additive **and** non-additive effects both matter, so selecting parents by GCA and testing specific crosses are both needed |
| Days to flowering | 6.16 | 1.53 | 0.80 | Mostly additive |
| Plant height | 206.3 | 17.0 | 0.92 | Almost entirely additive, so per se selection of parents works |

**Best parents (GCA for yield):** L05 (+0.37 t/ha), **T3** (+0.36), L12 (+0.30), L06 (+0.29), T4 (+0.29), all p < 0.001. L05 has one of the *lowest* per se yields (4.18 t/ha) but the *highest* GCA among the lines, a classic reason to evaluate parents in hybrid combination.

**Top hybrids**

| Hybrid | Yield (t/ha) | SCA | Mid-parent heterosis | Better-parent heterosis | Standard heterosis vs best check |
|---|---|---|---|---|---|
| **L04 × T3** | 7.54 | +0.62 | 59.0% | 54.5% | **+10.1%** (p < 0.001) |
| L04 × T4 | 7.27 | +0.42 | 55.7% | 48.9% | +6.1% (p < 0.05) |
| L02 × T3 | 7.26 | +0.30 | 51.9% | 46.4% | +6.1% (p < 0.05) |

Average heterosis across the 48 hybrids: yield +48.7% (mid-parent) and +41.6% (better-parent); flowering −9.0% (earlier); plant height +10.6%.

**Heterotic groups:** using SCA with testers of known group, **all 12 lines were assigned to their correct heterotic group**. Lines show negative SCA with testers from their own group and positive SCA with the opposite group, and the top 3 hybrids are all group I × group II crosses.

**GCA predicts hybrids better than the parents' own performance**

| Trait | r (hybrid, GCA sum) | r (hybrid, mid-parent) |
|---|---|---|
| Grain yield | **0.83** | 0.71 |
| Days to flowering | **0.91** | 0.68 |
| Plant height | **0.96** | 0.84 |

![GCA effects](figures/gca_effects.png)
![SCA heatmap](figures/sca_heatmap_grain_yield.png)
![Heterosis](figures/heterosis.png)
![Hybrid prediction](figures/hybrid_prediction.png)

## ▶️ How to run

```r
install.packages(c("ggplot2", "lme4"))   # one time only
```
```bash
Rscript R/simulate_line_tester_data.R   # creates data/ (already included in this repository)
Rscript R/line_tester_analysis.R        # writes results/ and figures/
```

To analyse your own trial, use the layout of `data/line_tester_trial.csv`: one row per plot, with `entry`, `type` (line / tester / cross / check), and `line` and `tester` filled in for crosses. In `R/line_tester_analysis.R`, set which traits are "higher is better" and the known groups of your testers. The script assumes a balanced RCBD in every environment.

### ⚙️ Automated with GitHub Actions

Every change to the code triggers [`.github/workflows/run-analysis.yml`](.github/workflows/run-analysis.yml). On GitHub's servers it simulates the trial, runs the analysis, and commits the updated `data/`, `results/` and `figures/` back to the repository.

## 📁 Repository structure

```
line-tester-analysis/
├── .github/workflows/run-analysis.yml
├── R/
│   ├── simulate_line_tester_data.R   # how the trial was simulated
│   └── line_tester_analysis.R        # all analyses
├── data/                             # plot data + true heterotic groups
├── results/                          # ANOVA, GCA, SCA, variance components, heterosis, groups
└── figures/
```

## 🧠 Notes for learners

- **GCA vs SCA:** GCA is a parent's average performance in hybrid combination, driven by additive effects. SCA is how much a particular cross deviates from what the two GCAs predict, driven by dominance and epistasis.
- **Baker's ratio** = 2σ²GCA / (2σ²GCA + σ²SCA). Close to 1 means hybrid performance is predictable from GCA alone. Lower values mean specific combinations must be tested.
- **Better-parent and standard heterosis are what matter commercially.** A hybrid can show large mid-parent heterosis and still lose to the check hybrid farmers already grow.
- **For flowering, "better" means earlier**, so better-parent heterosis uses the earlier parent and negative values are desirable.
- **Heterotic groups** are the backbone of hybrid programs. Crossing between groups maximizes heterosis, which is why sorghum programs keep separate A-line (seed parent) and R-line (restorer) pools.

## 🔗 Related projects

- [gxe-stability-analysis](https://github.com/diribac/gxe-stability-analysis): where the best hybrids should be grown
- [genomic-selection-toolkit](https://github.com/diribac/genomic-selection-toolkit) · [gwas-pipeline](https://github.com/diribac/gwas-pipeline) · [sorghum-breeding-data-analysis](https://github.com/diribac/sorghum-breeding-data-analysis)

## 👤 Author

**Diriba Chere**, Plant Breeder & Quantitative Geneticist, Kansas State University
[GitHub profile](https://github.com/diribac) · [Google Scholar](https://scholar.google.com/citations?user=E4BavlcAAAAJ&hl=en) · [ORCID](https://orcid.org/0000-0002-3040-284X)
