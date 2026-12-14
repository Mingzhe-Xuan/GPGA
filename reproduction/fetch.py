"""Acquire the original public benchmark inputs and verify their frozen bytes."""
import hashlib
import os
from pathlib import Path
import tempfile
from urllib.request import urlopen

from .fitting import protocol

EXPRESSION = "GSE220605_DataMatrix_Mixture_CellLines_Bulk_RNA-seq.csv.gz"
TABLE = "13059_2023_3016_MOESM2_ESM.xlsx"


def resources(dataset):
    if dataset == "islet":
        checksums = {"bulk": "f69d2da109da630e0654b736bbe5ddaa1bb834288901d087ffedf9b3165c2db3",
                     "reference": "4e4b0e86f6e5baa3faf430e041760c07f989b918af349f994fa8b44853640468"}
        return [(a["name"], a["url"], checksums[a["role"]])
                for a in protocol("downstream-applications-v1")["pancreas"]["resources"]]
    if dataset == "blood":
        required = protocol("clinical-flow-observables-v1")["resources"]
        files = [(a["filename"], a["url"], a["sha256"]) for a in protocol("clinical-blood-source-v1")["assets"]
                 if a["filename"] in required]
        meta = protocol("morandini-original-source-v1")
        original = next(a for a in meta["files"] if a["path"] == "data/meta.tsv")
        files.append(("morandini_meta.tsv",
                      f"https://raw.githubusercontent.com/{meta['repository']}/{meta['revision']}/{original['path']}",
                      original["sha256"]))
        return files
    if dataset == "kang":
        asset = protocol("deconvolution-program-source-v1")["asset"]
        return [(asset["name"], asset["url"], asset["sha256"])]
    if dataset == "baron":
        return [("GSE84133_RAW.tar", protocol("deconvolution-baron-audit-v1")["source_url"],
                 "aed2d208d47a36658aa0e63629afe5d4144ef465a8e3d9a0f377422b1f1073dc")]
    return [(EXPRESSION, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE220nnn/GSE220605/suppl/" + EXPRESSION,
             "a5335bef999f6136c0aad5ae00682fc0fa439450a2bbbd90a56ddf4ea4f578ab"),
            (TABLE, "https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-023-03016-6/MediaObjects/" + TABLE,
             "e00455cbec86204ebe6e1b18f29f3140daac2ee6b811ee11f6264e11b9742459")]


def fetch(dataset, directory):
    directory.mkdir(parents=True, exist_ok=True)
    for name, url, checksum in resources(dataset):
        target = directory / name
        if target.exists():
            if hashlib.sha256(target.read_bytes()).hexdigest() != checksum:
                raise ValueError(f"Existing input differs from the original: {target}")
        else:
            tmp = None
            try:
                with tempfile.NamedTemporaryFile(dir=directory, delete=False) as f:
                    tmp = Path(f.name)
                    digest = hashlib.sha256()
                    with urlopen(url, timeout=120) as response:
                        while chunk := response.read(1 << 20):
                            f.write(chunk)
                            digest.update(chunk)
                if digest.hexdigest() != checksum:
                    raise ValueError(f"Downloaded input differs from the original: {url}")
                os.replace(tmp, target)
            finally:
                if tmp is not None:
                    tmp.unlink(missing_ok=True)
        print(target)
