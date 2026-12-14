# Study protocols

The JSON files preserve the settings read by the original experiment drivers, including dataset accessions, fold rules, seeds, priors and solver tolerances. The portable benchmark reads the same files. Dataset identifiers in these protocols are `gse220605`, `baron` and `kang`; their current display names are Mixtures, Pancreas and PBMC.

Start with [GPGA](deconvolution-count-supported-programs-v1.json) for model settings, [the clinical protocol](downstream-applications-v1.json) for endpoints and [the author method sources](external-baseline-author-sources-v1.json) for baseline revisions. Source paths and job hashes in the other protocols identify historical pipeline inputs. CPU, State and Geneformer requirements refer to separate environments.
