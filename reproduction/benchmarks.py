"""Prepare the three main datasets and refit GPGA without producer job directories."""
import csv
import hashlib
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from emfm.data.baron_pancreas import audit_baron_archive
from emfm.data.baron_pancreas.benchmark import training_reference
from emfm.data.immune_program import load_kang_export
from emfm.data.independent_mixture import cell_number_truth, independent_sample_axes, read_expression_csv, read_published_xlsx
from emfm.data.independent_task import logratio_source_yields
from emfm.data.program_benchmark import choose_genes, observed_pool, paired_training_counts
from emfm.evaluation.coherent_reference_cone.inputs import complete_group_profiles
from emfm.evaluation.count_supported_programs.inputs import native_source_counts
from emfm.models.count_mixture import rna_fractions_from_read_weights

from .fitting import ROOT, fit_panel, protocol


def kang_cells(path):
    plan = protocol("deconvolution-program-source-v1")
    if path.is_dir():
        matrix, metadata, _, _ = load_kang_export(path, plan)
    else:
        if hashlib.sha256(path.read_bytes()).hexdigest() != plan["asset"]["sha256"]:
            raise ValueError("Expected the original muscData EH2259 asset")
        with tempfile.TemporaryDirectory() as work:
            subprocess.run(["Rscript", "--vanilla", "scripts/deconvolution_program_inputs/export_kang.R",
                            str(path.resolve()), work], cwd=ROOT, check=True)
            matrix, metadata, _, _ = load_kang_export(work, plan)
    study = protocol("deconvolution-program-screen-labeled-v2")
    fields = study["metadata_fields"]
    keep = metadata[fields["type"]].notna().to_numpy()
    if int((~keep).sum()) != study["missing_type_policy"]["expected_excluded_cells"]:
        raise ValueError("Kang cell annotation count differs from the frozen protocol")
    donors, conditions, labels = [metadata.loc[keep, fields[k]].astype(str).to_numpy() for k in ("donor", "condition", "type")]
    support = pd.crosstab([donors, conditions], labels)
    types = support.columns[support.min(axis=0) >= study["minimum_source_cells"]].tolist()
    return matrix[keep], donors, conditions, labels, types, study


def biological_folds(dataset, path):
    if dataset == "baron":
        if path.is_dir():
            matrix = sparse.load_npz(path / "counts-cells-by-genes.npz")
            metadata = pd.read_csv(path / "metadata.csv.gz")
        else:
            matrix, metadata, _, _ = audit_baron_archive(path, protocol("deconvolution-baron-audit-v1"))
        study = protocol("deconvolution-baron-context-validation-v1")
        donors, conditions, labels = [metadata[k].astype(str).to_numpy() for k in ("donor", "condition", "cell_type")]
        types = study["types"]
        if sorted(set(donors)) != study["donors"] or set(conditions) != {"unpaired_baseline"}:
            raise ValueError("Baron donor or condition axis differs from the frozen protocol")
    else:
        matrix, donors, conditions, labels, types, study = kang_cells(path)
    for donor in sorted(set(donors)):
        if dataset == "baron":
            _, genes, _ = training_reference(matrix, donors, labels, held_out=donor, types=types,
                                             pseudocount=study["reference_pseudocount"], **study["gene_selection"])
        else:
            training, _ = paired_training_counts(matrix, donors, conditions, labels, held_out=donor,
                                                  condition_order=study["condition_order"], type_order=types)
            genes, _ = choose_genes(training, **study["gene_selection"])
        for condition in study.get("condition_order", ["unpaired_baseline"]):
            def cells(who, label):
                return np.flatnonzero((donors == who) & (conditions == condition) & (labels == label))
            others = sorted(set(donors) - {donor})
            source = [np.column_stack([np.asarray(matrix[cells(other, label)][:, genes].sum(axis=0)).ravel()
                                       for other in others]) for label in types]
            counts, truth = observed_pool(matrix, [cells(donor, label) for label in types], genes)
            fold = f"{donor}|{condition}"
            shares, _ = fit_panel(source, [counts], f"{dataset}|{fold}")
            yield fold, [fold], types, shares, [truth["UMI_source_proportions"]]


def physical_folds(path):
    plan = protocol("independent-cellmix-v1")
    expression = path / "GSE220605_DataMatrix_Mixture_CellLines_Bulk_RNA-seq.csv.gz"
    table = path / "13059_2023_3016_MOESM2_ESM.xlsx"
    _, ids, values = read_expression_csv(expression.read_bytes())
    truth = cell_number_truth(read_published_xlsx(table.read_bytes()))
    axes = independent_sample_axes(ids, truth)
    first = next(iter(axes["folds"].values()))
    task = dict(counts=sparse.csr_matrix(values), ids=ids, labels=axes["labels"], pure=axes["pure_components"],
                calibration=first["training_mixture"], evaluation=first["evaluation"], reference=first["reference"])
    ref, _, _, common, audit = complete_group_profiles(task, axes["repeats"].astype(str), plan["reference_pseudocount"])
    source, _ = native_source_counts(task, audit)
    # All folds share the same pure libraries. Each mixture receives its own query fit.
    mixed = np.flatnonzero(axes["pure_components"] < 0)
    estimates = np.empty_like(axes["labels"])
    estimates[mixed], _ = fit_panel(source, values[mixed], "geometry0", reference=ref, common=common, fractional=True)
    for fold, roles in axes["folds"].items():
        train, test = roles["training_mixture"], roles["evaluation"]
        gains = logratio_source_yields(estimates[train], axes["labels"][train], axes["groups"][train],
                                     plan["calibration"]["minimum_share"])
        pred = rna_fractions_from_read_weights(estimates[test], gains["relative_source_yields"])
        yield fold, ids[test], plan["component_order"], pred, axes["labels"][test]


def benchmark(dataset, path, out):
    folds = physical_folds(path) if dataset == "gse220605" else biological_folds(dataset, path)
    records, losses = [], []
    for fold, samples, types, predicted, truth in folds:
        losses.append(np.mean(np.square(np.asarray(predicted) - truth)))
        for sample, pred, target in zip(samples, predicted, truth):
            records.extend((fold, sample, label, y, p) for label, y, p in zip(types, target, pred))
    if len(losses) != {"baron": 4, "kang": 16, "gse220605": 6}[dataset]:
        raise ValueError(f"Incomplete benchmark: {len(losses)} folds")
    out.mkdir(parents=True, exist_ok=True)
    with (out / f"{dataset}-predictions.tsv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["fold", "sample_id", "type", "truth", "prediction"])
        writer.writerows(records)
    print(f"{dataset}: {len(losses)} folds, RMSE {100 * np.sqrt(np.mean(losses)):.6f}%")
