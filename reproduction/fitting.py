"""Share the original source partition across individually fitted bulk queries."""
import json
from pathlib import Path

import numpy as np
from emfm.evaluation.count_supported_programs.fitting import fit_case, prepare_count_programs
from emfm.evaluation.count_supported_programs.inputs import source_reference
from emfm.models.shared_program_deconvolution import ProgramFitSettings
from emfm.models.template_gene_context import TemplateGeneContext
from emfm.models.template_gene_context.ecme import fit_strict_free

ROOT = Path(__file__).resolve().parents[1]


def protocol(name):
    return json.loads((ROOT / "configs" / (name + ".json")).read_text(encoding="utf-8"))


def fit_panel(source, queries, identity, *, smoothing=None, reference=None, common=None, fractional=False):
    plan = protocol("deconvolution-count-supported-programs-v1")
    if reference is None:
        reference, common = source_reference(source, [0.5] * len(source) if smoothing is None else smoothing)
    parts, _, learned = prepare_count_programs(reference, source, plan, identity,
                                              common_reference=common, allow_fractional_counts=fractional)
    if not learned["converged"]:
        raise ValueError(f"Reference {identity}: {learned['status']}")
    settings = ProgramFitSettings(**plan["fit_settings"])
    shares = []
    for index, query in enumerate(queries):
        seed_model = TemplateGeneContext(query, reference, np.empty((len(query), 0)))
        seed = fit_strict_free(seed_model, settings=settings)
        result = fit_case(query, reference, "shared_count4", parts, plan,
                          raw_joint=seed["joint_weights"], allow_fractional_counts=fractional)
        if not result["converged"]:
            raise ValueError(f"Query {identity}/{index}: {result['status']}")
        shares.append(result["weights"])
    return np.stack(shares), parts["count"]


def fit_file(path, out, identity):
    if out.suffix.lower() != ".npz":
        raise ValueError("Choose an output filename ending in .npz")
    with np.load(path, allow_pickle=False) as arrays:
        queries = arrays["queries"]
        if queries.ndim != 2 or not queries.shape[0]:
            raise ValueError("queries must be a nonempty samples-by-genes matrix")
        names = [name for name in arrays.files if name.startswith("source_")]
        if len(names) < 2 or set(names) != {f"source_{k}" for k in range(len(names))}:
            raise ValueError("Provide source_0, source_1, ... for at least two cell types")
        source = [arrays[f"source_{k}"] for k in range(len(names))]
        if any(s.ndim != 2 or s.shape[0] != queries.shape[1] for s in source):
            raise ValueError("Each source must have the same gene axis as the queries")
    estimates, labels = fit_panel(source, queries, identity)
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, rna_contributions=estimates, program=labels)
    print(f"{len(estimates)} queries, {len(source)} types, {len(labels)} genes -> {out}")


def demo_counts(path):
    rng = np.random.default_rng(42)
    genes, types, donors = 96, 3, 3
    groups = np.arange(genes) % 4
    response = rng.lognormal(0, .45, (4, types, donors))
    source = [rng.poisson(100 * rng.lognormal(0, 1, (genes, 1)) * response[groups, k]) for k in range(types)]
    reference, _ = source_reference(source, [0.5] * types)
    profiles = reference.mean(axis=2)
    queries = [rng.multinomial(200000, profiles @ fraction) for fraction in [[.6, .3, .1], [.15, .25, .6]]]
    np.savez_compressed(path, queries=queries, **{f"source_{k}": x for k, x in enumerate(source)})
