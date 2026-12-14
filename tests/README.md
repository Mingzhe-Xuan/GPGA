# Verification

Run `python -m pytest -q` from the repository root after installing the test extra. The numerical tests cover source likelihoods, partition fitting, conditional readouts and study protocols. [Portable workflow tests](test_portable_workflows.py) execute the public command from a separate directory, repeat a fit and check the paper's primary comparison when its source-data archive is available.
