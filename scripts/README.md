# Original study drivers

These directories contain the experiment drivers, R adapters and presentation code copied from the research workspace. Their individual READMEs describe the original producer workflows. The [paper-to-code map](../README.md#paper-to-code-map) identifies the drivers used for each result.

Use the [portable entry point](../reproduce.py) for direct fits from public counts and for offline manuscript replay. Historical cluster runs also validate specific parent job manifests and storage locations. The portable workflows call the modeling routines directly. The public-data R exporters and the figure renderer in this copy can run without a Slurm environment variable.
