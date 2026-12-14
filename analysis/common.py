"""Shared helpers for the manuscript analysis scripts.

All randomness (null-variant sampling, dinucleotide shuffling seeds, bootstrap
resampling, permutation tests, reproducibility subset) flows from SEED, and every
script records the seed in its run_meta.json.
"""

from __future__ import annotations

import hashlib
import json
import platform
import sys
import time
from importlib import metadata
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pipeline.scoring import centered_window, variant_type, is_length_changing  # noqa: E402,F401

SEED = 42
N_BOOTSTRAP = 10_000
N_PERMUTATIONS = 10_000
FDR_ALPHA = 0.05
HIGH_IMPACT_PERCENTILE = 75
PRIMARY_HALF_WINDOW = 1024
GRCH37_REST = "https://grch37.rest.ensembl.org"

VARIANT_COLUMNS = [
    "variant_id", "chrom", "pos", "ref", "alt", "source", "gene", "region",
    "window_id", "window_center", "vaf", "variant_type", "length_changing",
]


def make_rng(seed: int = SEED) -> np.random.Generator:
    return np.random.default_rng(seed)


def _sha256(path: Path) -> str | None:
    p = Path(path)
    if not p.is_file():
        return None
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_run_meta(out_dir: Path, script: str, inputs: dict, extra: dict | None = None) -> None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    versions = {}
    for pkg in ("numpy", "pandas", "scipy", "statsmodels", "requests"):
        try:
            versions[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            versions[pkg] = None
    meta = {
        "script": script,
        "argv": sys.argv,
        "seed": SEED,
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "python": platform.python_version(),
        "packages": versions,
        "inputs": {k: {"path": str(v), "sha256": _sha256(v)} for k, v in inputs.items() if v},
        **(extra or {}),
    }
    (out_dir / f"run_meta_{Path(script).stem}.json").write_text(json.dumps(meta, indent=2))


def normalize_chrom(c) -> str:
    return str(c).strip().replace("chr", "").replace("CHR", "")


def read_variants(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype={"chrom": str, "ref": str, "alt": str, "gene": str},
                     keep_default_na=False, na_values={"vaf": [""], "window_center": [""]})
    if "length_changing" in df:
        df["length_changing"] = df["length_changing"].astype(str).str.lower().eq("true")
    return df


def fetch_region(chrom: str, start: int, end: int, cache_dir: Path, server: str = GRCH37_REST) -> str:
    """+ strand GRCh37 sequence for 1-based inclusive [start, end], cached on disk."""
    import requests

    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    f = cache_dir / f"{chrom}_{start}_{end}.txt"
    if f.exists():
        return f.read_text().strip()
    r = requests.get(f"{server}/sequence/region/homo_sapiens/{chrom}:{start}..{end}:1",
                     headers={"Content-Type": "text/plain"}, timeout=30)
    r.raise_for_status()
    seq = r.text.strip().upper()
    if len(seq) != end - start + 1:
        raise ValueError(f"Ensembl returned {len(seq)} bp for {chrom}:{start}-{end}")
    f.write_text(seq)
    time.sleep(0.07)  # stay under Ensembl's 15 requests/s limit
    return seq


def read_fasta_dict(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs
