"""Recompute the reported comparisons using the paper's frozen evaluation units."""
import csv
import hashlib
import io
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean
import sys
from zipfile import ZipFile

from scipy.stats import spearmanr

from .fitting import ROOT

ARCHIVE_SHA = "7052a33df7d05d2aacc4a7f2d37ca0ab9a54327ca3373d3011c396790f360f4d"
FOLDS_SHA = "00b4a3a0375b7c718646f7c74c2ffb39157f7f220d6ba5fb1069b1bbf54d6548"
DATASETS = ("gse220605", "baron", "kang")
METHODS = {
    "shared_count4": "GPGA", "emixed-rna": "EMixed-RNA", "dwls-author-python": "DWLS pooled",
    "dwls-mean-cpm": "DWLS mean CPM", "rna-sieve": "RNA-Sieve", "blend-default-full-rna": "BLEND default",
    "blend-emmap-full-rna": "BLEND EM-MAP", "bayesprism-full-rna": "BayesPrism", "music": "MuSiC",
    "music2-t": "MuSiC2", "state-se600m-frozen": "State 600M frozen",
    "geneformer-cancer-frozen": "Geneformer cancer frozen", "DSSC-paper-pcc": "DSSC",
}


def tsv(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))


def table_scores(data, companion):
    groups = defaultdict(lambda: defaultdict(list))
    for r in tsv(data["prediction-scatter.tsv"]):
        key = METHODS[r["method"]], r["dataset"]
        weight = float(r["original_macro_weight"])
        error = float(r["truth"]) - float(r["prediction"])
        groups[key][r["type"]].append((weight, error * error))
    scores = {}
    for key, components in groups.items():
        if any(abs(sum(w for w, _ in pairs) - 1) > 1e-12 for pairs in components.values()):
            raise ValueError(f"Incomplete evaluation weights for {key}")
        scores[key] = math.sqrt(mean(sum(w * e for w, e in pairs) for pairs in components.values()))
    selection = json.loads(data["main-display-selection.json"])
    summary = json.loads(data["DSSC-main-summary.json"])["metrics"]
    dssc = defaultdict(dict)
    if companion.is_file():
        raw = companion.read_bytes()
        if hashlib.sha256(raw).hexdigest() != FOLDS_SHA:
            raise ValueError("DSSC fold file checksum differs from the publication copy")
        for row in tsv(raw):
            dssc[row["dataset"]][row["fold"]] = float(row["MSE"])
    for dataset in DATASETS:
        record = next(r for r in summary if r["dataset"] == dataset and r["selector"] == selection["selector"])
        run = next(r for r in record["initializations"] if r["initialization"] == selection["initialization"])
        if run["qualified_folds"] != record["folds"] or run["RMSE"] != selection["RMSE"][dataset]:
            raise ValueError(f"Incomplete or inconsistent DSSC main run for {dataset}")
        if companion.is_file() and len(dssc[dataset]) != record["folds"]:
            raise ValueError(f"Missing DSSC folds for {dataset}")
        scores["DSSC", dataset] = math.sqrt(mean(dssc[dataset].values())) if dssc else run["RMSE"]
    expected = {(r["method"], r["dataset"]): float(r["RMSE"]) for r in tsv(data["main-results.tsv"])}
    if scores.keys() != expected.keys() or len(scores) != 39:
        raise ValueError("Expected 13 methods across three datasets")
    # Early display exports kept fewer significant digits than the metric replay.
    detailed = {(METHODS[r["method"]], r["dataset"]): float(r["RMSE"])
                for r in tsv(data["main-metric-replay.tsv"]) if r["complete"] == "True"}
    for r in json.loads(data["music-diagnostic-replay.json"]):
        detailed[METHODS[r["method"]], r["dataset"]] = r["RMSE"]
    detailed.update({("DSSC", dataset): selection["RMSE"][dataset] for dataset in DATASETS})
    if detailed.keys() != scores.keys():
        raise ValueError("Missing full-precision metric records")
    for key, value in scores.items():
        if abs(value - detailed[key]) > 1e-10 or f"{100*value:.2f}" != f"{100*expected[key]:.2f}":
            raise ValueError(f"RMSE replay mismatch for {key}: {value} vs {detailed[key]}")
    return scores


def render_application(data, output, rho):
    import matplotlib.pyplot as plt
    points = tsv(data["islet-primary-scatter.tsv"])
    blood = json.loads(data["applications-primary.json"])["primary"]["blood"]
    fig, axes = plt.subplots(1, 3, figsize=(5.5, 2.5), gridspec_kw={"width_ratios": [1., 1.15, .9]})
    axes[0].scatter([float(r["HbA1c"]) for r in points], [float(r["beta_RNA"]) for r in points],
                    color="#007f86", s=8, alpha=.65, lw=0)
    axes[0].set(xlabel="HbA1c (%)", ylabel="β-cell RNA contribution", title="a  Islet association", ylim=(0, 1),
                xticks=[6, 8, 10])
    rho_label = f"{rho:.3f}".replace("-", "−")
    axes[0].text(.98, .98, f"ρ = {rho_label}\nn = {len(points)}", fontsize=7, ha="right", va="top", transform=axes[0].transAxes)
    for j, row in enumerate(blood):
        for ax, field, offset, color, label in [
            (axes[1], "measured_flow_age", -.17, "#8b919a", "Measured flow"),
            (axes[1], "OOF_flow_age", .17, "#007f86", "GPGA readout"),
            (axes[2], "independent_flow_concordance", 0, "#007f86", None),
        ]:
            stat = row[field]
            value, (lo, hi) = stat["r"], stat["interval"]
            ax.barh(j + offset, value, .28 if offset else .5, color=color, label=label if j == 0 else None)
            ax.errorbar(value, j + offset, xerr=[[value-lo], [hi-value]], fmt="none", color="#333333", lw=.6, capsize=2)
    for ax in axes[1:]:
        endpoint_labels = {"NK cells": "NK", "T cells": "Total T", "T cells CD8": "CD8 T"}
        ax.set_yticks(range(len(blood)), [endpoint_labels[r["endpoint"]] for r in blood])
        ax.invert_yaxis()
        ax.axvline(0, color=".6", ls=":", lw=.6)
    axes[1].set(title="b  Age associations", xlabel="Correlation", xlim=(-.65, .65))
    axes[2].set(title="c  Flow concordance", xlabel="Correlation", xlim=(0, .8))
    axes[1].legend(frameon=False, loc="upper center", bbox_to_anchor=(.5, -.24), ncol=2, fontsize=6)
    fig.tight_layout(rect=[0, .07, 1, 1], pad=.4, w_pad=.6)
    for ext in ("pdf", "svg"):
        fig.savefig(output / ("applications." + ext), bbox_inches="tight", pad_inches=.04)
    plt.close(fig)


def replay_results(archive, out, *, figures):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA:
        raise ValueError("Expected the source-data.zip from the current paper")
    sys.path.insert(0, str(ROOT / "scripts/paper_drafts"))
    from music_revision.data import encode_tsv, main_export
    with ZipFile(archive) as z:
        data = {name: z.read(name) for name in z.namelist()}
        scores = table_scores(data, archive.with_name("dssc-table1-folds.tsv"))
        points = tsv(data["islet-primary-scatter.tsv"])
        result = spearmanr([float(p["HbA1c"]) for p in points], [float(p["beta_RNA"]) for p in points])
        clinical = json.loads(data["clinical-comparisons.json"])
        islet = next(row for row in clinical["islet"] if row["method"] == "GPGA")
        if abs(result.statistic - islet["spearman"]["r"]) > 1e-12:
            raise ValueError("Islet Spearman correlation differs from the frozen analysis")
        tables = out / "tables"
        tables.mkdir(parents=True, exist_ok=True)
        with (tables / "table1-percent.tsv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["Method", *DATASETS, "Avg."])
            for method in METHODS.values():
                errors = [100 * scores[method, dataset] for dataset in DATASETS]
                writer.writerow([method, *errors, mean(errors)])
        # The original TeX renderer adds the two MuSiC rows from their locked seed.
        legacy = [r for r in tsv(data["main-results.tsv"]) if r["method"] not in ("MuSiC", "MuSiC2")]
        main_export({"main-results.tsv": encode_tsv(legacy, list(legacy[0]))},
                    {"main-results": json.loads(data["music-main-results.json"])}, out)
        evidence = out / "source-data"
        evidence.mkdir(exist_ok=True)
        for name, raw in data.items():
            (evidence / name).write_bytes(raw)
        if figures:
            from revise_iclr import render as learning_figures
            from music_revision.figures import render as comparison_figures
            directory = out / "figures"
            directory.mkdir(exist_ok=True)
            learning_figures(z, directory, names={"gse220605": "Mixtures", "baron": "Pancreas", "kang": "PBMC"})
            collection = {key: json.loads(data[f"music-{key}.json"]) for key in
                          ("efficiency", "state-results", "reference-effects")}
            comparison_figures(data, collection, directory)
            render_application(data, directory, result.statistic)
    print(f"39 RMSEs verified. GPGA average {mean(100*scores['GPGA', d] for d in DATASETS):.2f}%. "
          f"Islet n={len(points)}, rho={result.statistic:.6f}, p={result.pvalue:.4g}.")
