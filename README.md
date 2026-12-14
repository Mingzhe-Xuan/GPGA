<h1 align="center">GPGA</h1>

<p align="center">
  Official implementation of <strong>Gene Program-Guided Adaptation for Multi-Reference RNA Deconvolution</strong>
</p>

<p align="center">
  <a href="#method">Method</a> ·
  <a href="#main-results">Main results</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="reproduction/README.md">Experiment guide</a>
</p>

GPGA estimates how much RNA each cell type contributes to a bulk sample. The same cell type can express genes differently across donors or conditions, so an increase in a gene's bulk count can reflect either a larger contribution from that type or a change in its expression. GPGA uses variation across reference samples to learn which genes can share an expression adjustment.

## Method

![GPGA learns gene programs from reference counts across donors, transfers the programs and reference profiles to each bulk sample, then uses within-program expression to estimate cell-type RNA contributions.](assets/gpga-workflow.png)

1. **Learn gene programs from reference counts.** Within each cell type, GPGA compares how each gene's counts are distributed across reference sources. Genes with similar patterns form a program. The reference profiles and the learned gene groups carry forward to each bulk sample.
2. **Estimate contributions in a new sample.** Each program can scale up or down by a sample-specific factor shared across cell types. Conditioning on the program's total count cancels that factor, so relative counts among its genes inform the mixture fit. GPGA then recovers the factors from the observed totals and computes each cell type's share of the RNA on the measured gene panel.

## Main results

Across three held-out benchmarks, GPGA achieved the lowest average RMSE (**2.49%**), followed by RNA-Sieve (**3.46%**). GPGA had the lowest error on Mixtures and Pancreas. On PBMC, RNA-Sieve ranked first at 3.57% and GPGA ranked second at 3.73%.

**Absolute RMSE (%)** across all 13 methods. Lower is better. **Bold** marks the best result in each column and <ins>underline</ins> marks the second best. Avg. gives equal weight to each dataset and is computed before rounding.

| Method | Mixtures | Pancreas | PBMC | Avg. |
|:---|---:|---:|---:|---:|
| GPGA | **1.62** | **2.12** | <ins>3.73</ins> | **2.49** |
| EMixed-RNA | 2.00 | 2.92 | 6.17 | 3.70 |
| DWLS pooled | 3.90 | 3.64 | 4.65 | 4.06 |
| DWLS mean CPM | 3.89 | 3.81 | 5.04 | 4.24 |
| RNA-Sieve | 2.58 | 4.21 | **3.57** | <ins>3.46</ins> |
| BLEND default | 5.79 | 2.58 | 7.31 | 5.23 |
| BLEND EM-MAP | 2.73 | <ins>2.57</ins> | 7.31 | 4.20 |
| BayesPrism | <ins>1.73</ins> | 4.76 | 5.50 | 4.00 |
| MuSiC | 6.81 | 3.72 | 4.52 | 5.02 |
| MuSiC2 | 7.59 | 3.78 | 4.77 | 5.38 |
| State 600M frozen | 2.80 | 14.90 | 14.93 | 10.88 |
| Geneformer cancer frozen | 2.85 | 11.55 | 10.83 | 8.41 |
| DSSC | 1.77 | 3.78 | 6.22 | 3.92 |

Mixtures evaluates cell-number fractions in physical mixtures, using the training mixtures to calibrate RNA yield. Pancreas and PBMC evaluate RNA contributions on the selected genes in held-out donors. The [benchmark guide](reproduction/README.md#refit-the-three-benchmarks) gives the accessions and split for each dataset.

## Quick start

Clone the repository and create a Python environment. Python 3.12 works with the numerical library versions used in the experiments.

```sh
git clone https://github.com/Mingzhe-Xuan/GPGA.git
cd GPGA
python -m venv .venv
```

Activate the environment with `source .venv/bin/activate` on Linux or macOS, or `.\.venv\Scripts\Activate.ps1` in Windows PowerShell. Install the dependencies and run the self-contained demo.

```sh
python -m pip install -c configs/requirements-cpu.txt -e ".[test]"
python reproduce.py demo --out outputs/demo
```

The demo fits two synthetic bulk samples with three cell types and four gene programs. In `outputs/demo/fit.npz`, each row of `rna_contributions` gives the three estimated RNA shares for one sample. The `program` array records the program assigned to each gene.

```python
import numpy as np

with np.load("outputs/demo/fit.npz") as fit:
    print(fit["rna_contributions"].round(3))
```

## Reproduce the experiments

| To run | Start here |
|:---|:---|
| Fit GPGA to your own reference and bulk counts | [Input format and fit command](reproduction/README.md#apply-gpga-to-another-panel) |
| Refit GPGA on Mixtures, Pancreas and PBMC | [Data downloads, held-out folds and commands](reproduction/README.md#refit-the-three-benchmarks) |
| Reproduce the islet and blood analyses | [Cohort inputs and clinical endpoints](reproduction/README.md#clinical-applications) |
| Run comparison methods, ablations and sensitivity analyses | [Experiment drivers and baseline environments](reproduction/README.md#experiment-drivers) |
