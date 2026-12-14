# GPGA reproducibility repository

GPGA learns gene programs from variation across reference samples and estimates cell-type RNA contributions in bulk expression. This folder is a standalone source checkout. Its commands resolve code and protocols inside the folder. The public datasets, supplementary evidence and optional third-party model weights are file inputs.

## Install and run

Use Python 3.10 or later. From this directory, create a virtual environment, activate it and install the checkout. The paper's numerical library versions are in [the CPU constraints](configs/requirements-cpu.txt).

```sh
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows PowerShell: .\.venv\Scripts\Activate.ps1
python -m pip install -c configs/requirements-cpu.txt -e ".[test]"
python reproduce.py demo --out outputs/demo
python reproduce.py replay --figures --out outputs/paper
python -m pytest -q
```

The demo fits a source partition and two bulk samples. Replay reads the manuscript's `inputs/source-data.zip` and writes Table 1 as TSV and LaTeX, the 20 empirical figures as PDF/SVG, and the numerical source tables. Figures 1 and 2 are conceptual artwork. Reference learning, uncertainty analyses and cohort applications use the implementations listed below.

The supplied local package includes the evidence archive and `inputs/dssc-table1-folds.tsv`. For a code-only checkout, copy the accompanying paper source-data archive into `inputs/` or pass `--archive PATH`. Its SHA-256 is `7052a33df7d05d2aacc4a7f2d37ca0ab9a54327ca3373d3011c396790f360f4d`. Keep the two inputs together when distributing a reproduction bundle. The public-data refits and demo run independently of the archive.

## Refit the three benchmarks

`fetch` obtains the original public files and verifies their SHA-256 values. `benchmark` fits the reference programs and each held-out query, writes sample-level predictions and prints the absolute RMSE. Kang raw export requires base R with `Rscript` on PATH. Use a compute allocation for full benchmark and cohort runs.

```sh
python reproduce.py fetch baron --out inputs/baron
python reproduce.py benchmark baron --input inputs/baron/GSE84133_RAW.tar --out outputs/benchmarks
python reproduce.py fetch kang --out inputs/kang
python reproduce.py benchmark kang --input inputs/kang/Kang18_8vs8.Rda --out outputs/benchmarks
python reproduce.py fetch gse220605 --out inputs/gse220605
python reproduce.py benchmark gse220605 --input inputs/gse220605 --out outputs/benchmarks
```

| Dataset | Held-out units and target | Table 1 GPGA RMSE |
|---|---|---:|
| GSE220605 | Six physical mixture compositions, three libraries per composition. The other five compositions calibrate the RNA-to-cell-number conversion. | 1.62% |
| Baron, GSE84133 | Four held-out human donors. The target is each type's share of observed RNA on that fold's selected panel. | 2.12% |
| Kang, GSE96583 / EH2259 | Eight held-out donors, each evaluated in control and stimulated conditions. Both conditions from the held-out donor are excluded from reference learning. | 3.73% |

Source accessions, resource URLs and transfer checksums are used by [the downloader](reproduction/fetch.py). For pre-exported counts, Baron also accepts the original audit folder containing `counts-cells-by-genes.npz` and `metadata.csv.gz`. Kang also accepts the directory produced by the [R exporter](scripts/deconvolution_program_inputs/export_kang.R).

## Apply GPGA to another panel

```sh
python reproduce.py fit --counts my-panel.npz --identity my-reference --out outputs/my-fit.npz
```

Supply `source_0`, `source_1`, … as gene-by-source matrices of nonnegative integer counts, one matrix per cell type. Each column represents a reference measurement for that type. `queries` is a nonempty samples-by-genes count matrix. All arrays share the same gene order. The example input is `outputs/demo/counts.npz`. Output `rna_contributions` is samples by type, in source order, and `program` gives each input gene's fitted program. The identity string controls the deterministic source initialization. The four-program model uses [the published fit settings](configs/deconvolution-count-supported-programs-v1.json).

## Clinical applications

The two primary analyses use the 1,000-gene panel. Base R exports the original public matrices. The islet analysis uses the six prespecified pancreatic types and complete HbA1c measurements. Blood uses six donor-disjoint folds to predict the eight measured immunophenotypes. The published blood intervals in Figure 4 refer to subject bootstrap resampling of the fixed out-of-fold predictions. The paired readout-refit bootstrap is a separate appendix analysis.

```sh
python reproduce.py fetch islet --out inputs/islet
python reproduce.py clinical islet --input inputs/islet --out outputs/clinical
python reproduce.py fetch blood --out inputs/blood
python reproduce.py clinical blood --input inputs/blood --out outputs/clinical
```

Full study source, including alternate panel sizes and reference scopes, is in [the application drivers](scripts/downstream_applications) and [statistical routines](src/emfm/evaluation/downstream_applications).

## Paper-to-code map

| Result | Code | Numerical evidence in the supplement |
|---|---|---|
| Source learning and conditional inference | [Count-supported programs](src/emfm/models/count_supported_programs), [conditional profile](src/emfm/models/program_profile), [fitting protocol](src/emfm/evaluation/count_supported_programs) | `main-results.tsv`, `prediction-scatter.tsv` |
| Table 1 and per-type error | [Benchmark folds](reproduction/benchmarks.py), [metric replay](reproduction/replay.py), [paired analysis](scripts/paired_analysis) | `dataset-protocol.tsv`, `main-metric-replay.tsv`, `per-type-errors.tsv`, `music-diagnostic-replay.json` |
| Classical and foundation baselines | [Author method drivers](scripts/external_baselines), [MuSiC](scripts/music_major), [DSSC](scripts/dssc_major), [frozen encoders](scripts/biological_fm) | `main-display-selection.json`, `DSSC-main-summary.json`, `music-main-results.json` |
| Program construction, capacity and size-matched controls | [Capacity](scripts/program_capacity), [program budgets](scripts/program_budget), [random partitions](scripts/program_random_controls) | `grouping-controls.tsv`, `capacity.tsv`, `random-points.json` |
| Functional enrichment and source response | [Enrichment](scripts/program_evidence), [source response](scripts/response_evidence) | `enrichment_all.tsv`, `term-recurrence.tsv`, `source_response.tsv` |
| Measured state mixtures and reference deletion | [State mixtures](scripts/state_mixture), [reference deletion](scripts/reference_uncertainty) | `state-comparison-curves.json`, `state-comparison-donor-curves.json`, `reference-comparison-errors.tsv` |
| Runtime and memory | [Timing](scripts/efficiency), [matched timings](scripts/music_major/matched_efficiency.py) | `music-efficiency.json`, `efficiency-original-ledger.tsv` |
| Islet and blood | [Primary refits](reproduction/clinical.py), [readout uncertainty](src/emfm/evaluation/downstream_applications/refit_uncertainty.py) | `islet-primary-scatter.tsv`, `clinical-comparisons.json`, `blood-refit-bootstrap.json` |

The source archive comes from scientific build 4807, revision `7d78065dda9ef90696ec520b73e3a8cecbc555a9`. Table 1 averages the three dataset errors before rounding. The replay recomputes 36 entries from the recorded predictions and original sample weights. For DSSC the table uses initialization 1, while the per-type and scatter panels use initialization 0. The companion file supplies the 26 fold losses for initialization 1. With the archive alone, replay uses the corresponding three full-precision DSSC run metrics. The image renderer reconstructs panels from numerical evidence, so fonts and file bytes can vary across Matplotlib versions.

The original cluster drivers in `scripts/` retain their producer manifests, Slurm checks and historical storage paths. Exact author-baseline reruns through those drivers require their upstream inputs, R packages or GPU environments. The [author revisions](configs/external-baseline-author-sources-v1.json), [MuSiC source](configs/music2-baseline-v1.json), [DSSC protocol](configs/dssc-major-v1.json), [Geneformer dependencies](configs/requirements-geneformer-runtime.txt) and [State dependencies](configs/requirements-state-embedding.txt) record these separately. The portable commands above use the copied estimator and data routines directly.

## Verification

The isolated checkout passed 121 tests. The reconstructed Table 1 matched the manuscript's LaTeX table, including ranking and rounding. The islet scatter data reproduced the Spearman correlation (77 donors, ρ = −0.463626). A fresh fit for Baron's held-out human1 donor agreed with all six archived predictions within 1e-8 in RNA fraction. The release check covers the source-data replay and this real donor fit. It did not rerun the complete benchmark matrix or the full clinical refits.
