"""Primary 1,000-gene GPGA fits with the paper's clinical sample and outcome definitions."""
import csv
import io
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy import sparse
from emfm.data.clinical_flow import audit_original_flow_link
from emfm.data.clinical_flow_inputs import assemble_clinical_inputs, read_count_export
from emfm.evaluation.downstream_applications.design import literal_join
from emfm.evaluation.downstream_applications.fitting import source_pools, reference_panel, prepare_geometry, fit_query
from emfm.evaluation.downstream_applications.statistics import correlation, oof_flow, partial_correlation

from .fitting import ROOT, protocol


def export_r(script, *args):
    return subprocess.run(["Rscript", "--vanilla", str(ROOT / "scripts" / script), *map(str, args)],
                          check=True, stdout=subprocess.PIPE, text=True, encoding="utf-8").stdout


def contributions(rna, ref, genes, refgenes, refids, labels, donors, case):
    common = sorted(set(genes) & set(refgenes))
    xi, ri = {k: i for i, k in enumerate(genes)}, {k: i for i, k in enumerate(refgenes)}
    reference = ref[:, [ri[g] for g in common]].toarray()
    blocks, types, _ = source_pools(reference, refids, labels, donors)
    panel, _ = reference_panel(blocks, common, 1000)
    plan = protocol("deconvolution-count-supported-programs-v1")
    geometry, pooled, partitions, _, _ = prepare_geometry([b[panel] for b in blocks], plan, case + "|1000")
    indices = [xi[common[i]] for i in panel]
    estimates = []
    for i, row in enumerate(rna[:, indices].toarray()):
        fit = fit_query(row, geometry, pooled, partitions, plan)["GPGA"]
        if not fit["converged"]:
            raise ValueError(f"{case} bulk query {i}: {fit['status']}")
        estimates.append(fit["weights"])
    return np.stack(estimates), types


def islet(path, work):
    data = {}
    for resource in protocol("downstream-applications-v1")["pancreas"]["resources"]:
        role = resource["role"]
        export_r("downstream_applications/export_eset.R", path / resource["name"], role, work)
        counts = pd.read_csv(work / (role + "-counts.tsv.gz"), sep="\t", index_col=0)
        meta = pd.read_csv(work / (role + "-metadata.tsv"), sep="\t", dtype=str, keep_default_na=False)
        if meta["sample_id"].tolist() != list(counts.columns) or not counts.index.is_unique:
            raise ValueError(f"ExpressionSet axis mismatch for {role}")
        data[role] = sparse.csr_matrix(counts.to_numpy(dtype=float).T), counts.index.tolist(), meta
    x, genes, meta = data["bulk"]
    ref, refgenes, labels = data["reference"]
    keep = labels["cellType"].isin(["acinar", "alpha", "beta", "delta", "ductal", "gamma"]).to_numpy()
    kept = labels.loc[keep]
    estimates, types = contributions(x, ref[keep], genes, refgenes, kept["sample_id"].to_numpy(),
                                     kept["cellType"].to_numpy(), kept["SubjectName"].to_numpy(), "pancreas")
    meta = pd.DataFrame(literal_join(meta["sample_id"], meta.to_dict("records"), sample_key="sample_id", subject_key="SubjectName"))
    hba = pd.to_numeric(meta["hba1c"], errors="coerce").to_numpy(dtype=float)
    cov = np.column_stack([pd.to_numeric(meta[k], errors="coerce") for k in ["age", "bmi"]]
                          + [meta["gender"].map({"Female": 0., "Male": 1.})])
    valid = np.isfinite(hba)
    eligible = valid & np.isfinite(cov).all(axis=1)
    beta = estimates[:, types.index("beta")]
    return {"spearman": correlation(beta[valid], hba[valid], rank=True),
            "adjusted": partial_correlation(beta[eligible], hba[eligible], cov[eligible], rank=True)}


def blood(path, work):
    plan = protocol("clinical-flow-observables-v1")
    meta = pd.read_csv(path / "morandini_meta.tsv", sep="\t", dtype=str, keep_default_na=False).to_dict("records")
    raw = export_r("export_clinical_flow.R", path / "morandini_facs.rds")
    flow = pd.read_csv(io.StringIO(raw), sep="\t", index_col=0)
    audit, _ = audit_original_flow_link(flow.index.tolist(), flow.columns.tolist(), flow.to_numpy(), meta, plan)
    if not audit["original_percent_link_verified"]:
        raise ValueError("Unverified RNA/flow subject identities or units")
    export_r("export_clinical_inputs.R", path, work)
    with (work / "reference-labels.tsv").open(encoding="utf-8", newline="") as f:
        labels = list(csv.DictReader(f, delimiter="\t"))
    x, ref, axes, _, roles = assemble_clinical_inputs(read_count_export(work / "morandini_counts.rds.tsv"),
        read_count_export(work / "linsley_purified_counts.rds.tsv"), labels, meta, plan, signature_floor=1e-12)
    estimates, _ = contributions(x, ref, axes["gene_ids"], axes["reference_gene_ids"], axes["reference_sample_ids"],
                                 axes["component_names"][axes["reference_components"]], None, "blood")
    ids = axes["sample_ids"]
    ordered = literal_join(ids, meta, sample_key="GSM_rna", subject_key="Subject")
    age = np.array([float(r["Age"]) for r in ordered])
    assignment = {name: i for i, role in enumerate(roles) for name in role["query"]}
    observed = axes["observed_flow"]
    predicted, _ = oof_flow(estimates, observed, [assignment[s] for s in ids])
    summary = {"subjects": len(ids), "flow_RMSE": float(np.sqrt(np.mean((predicted-observed)**2))), "endpoints": {}}
    for field in ("NK cells", "T cells", "T cells CD8"):
        k = axes["target_names"].tolist().index(field)
        summary["endpoints"][field] = {"OOF_flow_age": correlation(predicted[:, k], age),
                                       "independent_flow_concordance": correlation(predicted[:, k], observed[:, k]),
                                       "measured_flow_age": correlation(observed[:, k], age)}
    return summary


def clinical_study(cohort, path, out):
    with tempfile.TemporaryDirectory() as temporary:
        summary = (blood if cohort == "blood" else islet)(path.resolve(), Path(temporary))
    out.mkdir(parents=True, exist_ok=True)
    target = out / (cohort + "-primary.json")
    target.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(target)
