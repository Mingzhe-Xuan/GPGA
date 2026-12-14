"""Run the paper's statistical workflows from this checkout."""
import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    replay = commands.add_parser("replay", help="recompute Table 1 and the empirical figures from the source data")
    replay.add_argument("--archive", type=Path, default=ROOT / "inputs/source-data.zip")
    replay.add_argument("--out", type=Path, required=True)
    replay.add_argument("--figures", action="store_true")
    fit = commands.add_parser("fit", help="fit GPGA to prepared source and bulk counts")
    fit.add_argument("--counts", type=Path, required=True)
    fit.add_argument("--out", type=Path, required=True)
    fit.add_argument("--identity", default="user-panel")
    demo = commands.add_parser("demo", help="generate a deterministic example and fit it")
    demo.add_argument("--out", type=Path, required=True)
    bench = commands.add_parser("benchmark", help="refit GPGA on the original held-out folds")
    bench.add_argument("dataset", choices=["baron", "kang", "gse220605"])
    bench.add_argument("--input", type=Path, required=True)
    bench.add_argument("--out", type=Path, required=True)
    acquire = commands.add_parser("fetch", help="download checksum-verified public benchmark inputs")
    acquire.add_argument("dataset", choices=["baron", "kang", "gse220605", "islet", "blood"])
    acquire.add_argument("--out", type=Path, required=True)
    clinical = commands.add_parser("clinical", help="refit the two primary GPGA application analyses")
    clinical.add_argument("cohort", choices=["islet", "blood"])
    clinical.add_argument("--input", type=Path, required=True)
    clinical.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    if options.command == "replay":
        from reproduction.replay import replay_results
        replay_results(options.archive, options.out, figures=options.figures)
    elif options.command == "benchmark":
        from reproduction.benchmarks import benchmark
        benchmark(options.dataset, options.input, options.out)
    elif options.command == "fetch":
        from reproduction.fetch import fetch
        fetch(options.dataset, options.out)
    elif options.command == "clinical":
        from reproduction.clinical import clinical_study
        clinical_study(options.cohort, options.input, options.out)
    else:
        from reproduction.fitting import demo_counts, fit_file
        if options.command == "demo":
            options.out.mkdir(parents=True, exist_ok=True)
            example = options.out / "counts.npz"
            demo_counts(example)
            fit_file(example, options.out / "fit.npz", "example")
        else:
            fit_file(options.counts, options.out, options.identity)


if __name__ == "__main__":
    main()
