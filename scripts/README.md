# Original study drivers

These directories contain the experiment drivers and R adapters copied from the research workspace. Their individual READMEs describe the original producer workflows. The [experiment index](../reproduction/README.md#experiment-drivers) identifies the drivers used for each result.

Use the [portable entry point](../reproduce.py) for fits and numerical evaluations from public counts. Historical cluster runs also validate specific parent job manifests and storage locations. The portable workflows call the modeling routines directly. The public-data R exporters can run without a Slurm environment variable.
