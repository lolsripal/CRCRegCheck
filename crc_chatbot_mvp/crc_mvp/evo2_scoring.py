"""Thin wrapper over the repository's single Evo2 scoring implementation (pipeline/scoring.py).

score_sequence returns f(S), the mean per-token natural-log probability (manuscript Eq 1).
"""

import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from pipeline.scoring import (  # noqa: E402
    Evo2Client,
    RefMismatch,
    apply_variant,
    delta_score,
    is_length_changing,
    variant_type,
)

__all__ = ["score_sequence", "Evo2Client", "RefMismatch", "apply_variant",
           "delta_score", "is_length_changing", "variant_type"]


def score_sequence(seq, evo2_base_url, api_key_env, log_dir=None):
    client = Evo2Client(base_url=evo2_base_url, api_key_env=api_key_env,
                        log_dir=Path(log_dir) if log_dir else None)
    return client.score(seq)
