# Portable entry points

Run [reproduce.py](../reproduce.py) from the checkout. The command resolves the model implementation and frozen configuration relative to its own location. Input and output arguments can point anywhere.

| Module | Input | Output |
|---|---|---|
| [fetch.py](fetch.py) | Dataset name and public resource metadata | Checksum-verified original files |
| [benchmarks.py](benchmarks.py) | Public counts and study annotations | One prediction per fold, held-out sample and cell type |
| [clinical.py](clinical.py) | Original islet expression and donor metadata, or blood expression and matched flow measurements | Prespecified primary clinical endpoints |
| [fitting.py](fitting.py) | Per-type gene-by-source counts and samples-by-genes bulk counts | Learned gene programs and post-response RNA contributions |
| [replay.py](replay.py) | Paper source-data archive and, when available, the DSSC fold file | Recomputed Table 1, clinical correlation, empirical plots and numeric source files |
