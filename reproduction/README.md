# Reproducing the GPGA experiments

Follow the [quick start](../README.md#quick-start) to install GPGA with the [numerical library versions used in the paper](../configs/requirements-cpu.txt). Run all commands below from the repository root. To check the installation, run `python -m pytest -q`.

## Refit the three benchmarks

`fetch` obtains the original public files and verifies their SHA-256 values. `benchmark` fits the reference programs and each held-out query, writes sample-level predictions and prints the absolute RMSE. Kang raw export requires base R with `Rscript` on PATH.

```sh
python reproduce.py fetch baron --out inputs/baron
python reproduce.py benchmark baron --input inputs/baron/GSE84133_RAW.tar --out outputs/benchmarks
python reproduce.py fetch kang --out inputs/kang
python reproduce.py benchmark kang --input inputs/kang/Kang18_8vs8.Rda --out outputs/benchmarks
python reproduce.py fetch gse220605 --out inputs/gse220605
python reproduce.py benchmark gse220605 --input inputs/gse220605 --out outputs/benchmarks
```

| Dataset | Held-out units and target | GPGA RMSE (%) |
|---|---|---:|
| Mixtures (GSE220605) | Six physical mixture compositions, three libraries per composition. The other five compositions calibrate the RNA-to-cell-number conversion. | 1.62 |
| Pancreas (Baron, GSE84133) | Four held-out human donors. The target is each type's share of observed RNA on that fold's selected panel. | 2.12 |
| PBMC (Kang, GSE96583 / EH2259) | Eight held-out donors, each evaluated in control and stimulated conditions. Both conditions from the held-out donor are excluded from reference learning. | 3.73 |

Source accessions, resource URLs and transfer checksums are used by [the downloader](fetch.py). For pre-exported counts, Baron also accepts the original audit folder containing `counts-cells-by-genes.npz` and `metadata.csv.gz`. Kang also accepts the directory produced by the [R exporter](../scripts/deconvolution_program_inputs/export_kang.R).

## Apply GPGA to another panel

```sh
python reproduce.py fit --counts my-panel.npz --identity my-reference --out outputs/my-fit.npz
```

Supply `source_0`, `source_1`, … as gene-by-source matrices of nonnegative integer counts, one matrix per cell type. Each column represents a reference measurement for that type. `queries` is a nonempty samples-by-genes count matrix. All arrays share the same gene order. The example input is `outputs/demo/counts.npz`. Output `rna_contributions` is samples by type, in source order, and `program` gives each input gene's fitted program. The identity string controls the deterministic source initialization. The four-program model uses [the published fit settings](../configs/deconvolution-count-supported-programs-v1.json).

## Clinical applications

The two primary analyses use the 1,000-gene panel. Base R exports the original public matrices. The islet analysis uses the six prespecified pancreatic types and complete HbA1c measurements. Blood uses six donor-disjoint folds to predict the eight measured immunophenotypes. The blood analysis uses subject bootstrap resampling for the fixed out-of-fold predictions. A separate paired bootstrap refits the readout within each resample.

```sh
python reproduce.py fetch islet --out inputs/islet
python reproduce.py clinical islet --input inputs/islet --out outputs/clinical
python reproduce.py fetch blood --out inputs/blood
python reproduce.py clinical blood --input inputs/blood --out outputs/clinical
```

Full study source, including alternate panel sizes and reference scopes, is in [the application drivers](../scripts/downstream_applications) and [statistical routines](../src/emfm/evaluation/downstream_applications).

## Experiment drivers

| Experiment | Implementation |
|---|---|
| Source learning and conditional inference | [Count-supported programs](../src/emfm/models/count_supported_programs), [conditional profile](../src/emfm/models/program_profile), [fitting protocol](../src/emfm/evaluation/count_supported_programs) |
| Benchmark error and paired comparisons | [Benchmark folds](benchmarks.py), [paired error analysis](../scripts/paired_analysis) |
| Classical and foundation baselines | [Author method drivers](../scripts/external_baselines), [MuSiC](../scripts/music_major), [DSSC](../scripts/dssc_major), [frozen encoders](../scripts/biological_fm) |
| Program capacity and size-matched controls | [Capacity](../scripts/program_capacity), [program budgets](../scripts/program_budget), [random partitions](../scripts/program_random_controls) |
| Functional enrichment and source response | [Enrichment](../scripts/program_evidence), [source response](../scripts/response_evidence) |
| State mixtures and reference deletion | [State mixtures](../scripts/state_mixture), [reference deletion](../scripts/reference_uncertainty) |
| Runtime and memory | [Timing](../scripts/efficiency), [matched timings](../scripts/music_major/matched_efficiency.py) |
| Islet and blood | [Primary analyses](clinical.py), [readout uncertainty](../src/emfm/evaluation/downstream_applications/refit_uncertainty.py) |

Average RMSE is the unweighted mean of the three dataset RMSEs before rounding. The primary DSSC comparison uses initialization 1, and the primary MuSiC and MuSiC2 runs use seed 20261214.

The original cluster drivers in `scripts/` retain their producer manifests, Slurm checks and historical storage paths. Exact author-baseline reruns through those drivers require their upstream inputs, R packages or GPU environments. The [author revisions](../configs/external-baseline-author-sources-v1.json), [MuSiC source](../configs/music2-baseline-v1.json), [DSSC protocol](../configs/dssc-major-v1.json), [Geneformer dependencies](../configs/requirements-geneformer-runtime.txt) and [State dependencies](../configs/requirements-state-embedding.txt) record these separately. The portable commands above use the copied estimator and data routines directly.

## Portable entry points

Run [reproduce.py](../reproduce.py) from the checkout. The command resolves the model implementation and frozen configuration relative to its own location. Input and output arguments can point anywhere.

| Module | Input | Output |
|---|---|---|
| [fetch.py](fetch.py) | Dataset name and public resource metadata | Checksum-verified original files |
| [benchmarks.py](benchmarks.py) | Public counts and study annotations | One prediction per fold, held-out sample and cell type |
| [clinical.py](clinical.py) | Original islet expression and donor metadata, or blood expression and matched flow measurements | Prespecified primary clinical endpoints |
| [fitting.py](fitting.py) | Per-type gene-by-source counts and samples-by-genes bulk counts | Learned gene programs and post-response RNA contributions |
