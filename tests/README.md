# Verification

Run `python -m pytest -q` from the repository root after installing the test extra. The numerical tests cover source likelihoods, partition fitting, conditional readouts and study protocols. [Portable workflow tests](test_portable_workflows.py) fit two artificial bulk samples from a separate directory and verify the learned partition and RNA contributions on a repeat run.
