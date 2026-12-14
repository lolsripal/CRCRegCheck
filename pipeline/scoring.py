"""Evo2 sequence scoring, as defined in the manuscript (Methods, Eq 1 and Eq 2).

    f(S)     = (1/L) * sum_i ln p(s_i | s_<i)      mean per-token natural-log probability
    Delta(v) = f(S_ref) - f(S_alt)                  > 0 means ALT lowers the sequence likelihood

Per-token conditional log-probabilities are obtained by teacher forcing: the
submitted sequence is passed through Evo2-40B once (the API "forward" endpoint)
and the output logits are read at every position. No tokens are generated.

This module is the single implementation used by the pipeline (step 8), the
analysis scripts (analysis/) and the Streamlit app (crc_chatbot_mvp/).

IMPORTANT - verify before bulk use. The archived run (runs/RUN_20260105_190148)
used the /generate endpoint, which scores newly generated tokens and is NOT the
quantity defined above. The request/response format for the forward endpoint is
isolated in `build_forward_request` and `parse_forward_response`; confirm both
against one real API call (and the NVIDIA documentation) before scoring the full
variant set. The first real request/response pair is written to the log directory.
"""

from __future__ import annotations

import base64
import hashlib
import io
import json
import os
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

DEFAULT_EVO2_BASE_URL = "https://health.api.nvidia.com/v1/biology/arc/evo2-40b"
FORWARD_PATH = "/forward"
LOGITS_LAYER = "unembed"

# Promoter window: 2,048 bp centred on the TSS (+/-1,024 bp).
PROMOTER_HALF_WINDOW = 1024


# --------------------------------------------------------------------------
# Windows and variants
# --------------------------------------------------------------------------

def centered_window(center: int, half_window: int = PROMOTER_HALF_WINDOW) -> tuple[int, int]:
    """1-based inclusive [start, end] of a window of exactly 2*half_window bp.

    The centre base sits at 0-based offset `half_window` within the window,
    i.e. half_window bp upstream and half_window - 1 bp downstream of it
    (an even-length window cannot be perfectly symmetric about one base).
    """
    if half_window <= 0:
        raise ValueError("half_window must be positive")
    start = center - half_window
    end = center + half_window - 1
    if start < 1:
        raise ValueError(f"Window starting at {start} runs off the chromosome start")
    return start, end


def variant_type(ref: str, alt: str) -> str:
    ref, alt = ref.upper(), alt.upper()
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    if len(ref) == len(alt):
        return "MNV"
    if len(alt) > len(ref):
        return "insertion"
    return "deletion"


def is_length_changing(ref: str, alt: str) -> bool:
    """True for indels: L_ref != L_alt, so f(S_ref) and f(S_alt) are means over
    different numbers of tokens and Delta is not comparable to SNV deltas."""
    return len(ref) != len(alt)


_PURINES = {"A", "G"}
_PYRIMIDINES = {"C", "T"}


def is_transition(ref: str, alt: str) -> bool:
    """A<->G or C<->T. Only defined for SNVs."""
    ref, alt = ref.upper(), alt.upper()
    if variant_type(ref, alt) != "SNV":
        raise ValueError("Transition/transversion is only defined for SNVs")
    return ({ref, alt} <= _PURINES) or ({ref, alt} <= _PYRIMIDINES)


class RefMismatch(ValueError):
    pass


def apply_variant(seq: str, offset: int, ref: str, alt: str) -> str:
    """Return the ALT sequence: replace len(ref) bases at 0-based `offset` with `alt`.

    The full REF allele must match the reference sequence; otherwise RefMismatch
    is raised (the variant is then excluded, complete-case). VCF-style anchored
    indels (e.g. REF=AT, ALT=A) are handled naturally.
    """
    if offset < 0 or offset + len(ref) > len(seq):
        raise ValueError("Variant does not lie fully inside the window")
    observed = seq[offset:offset + len(ref)]
    if observed.upper() != ref.upper():
        raise RefMismatch(f"REF {ref} does not match sequence {observed} at offset {offset}")
    return seq[:offset] + alt.upper() + seq[offset + len(ref):]


# --------------------------------------------------------------------------
# Scores (Eq 1 and Eq 2)
# --------------------------------------------------------------------------

def log_softmax(logits: np.ndarray) -> np.ndarray:
    logits = np.asarray(logits, dtype=np.float64)
    m = logits.max(axis=-1, keepdims=True)
    return logits - m - np.log(np.exp(logits - m).sum(axis=-1, keepdims=True))


def token_logprobs_from_logits(logits: np.ndarray, seq: str) -> np.ndarray:
    """ln p(s_i | s_<i) for each token of `seq`, by teacher forcing.

    `logits` has shape (L, V): row j is the model's prediction for token j+1
    given tokens 0..j. Evo2 uses byte-level tokens (token id = ASCII code).
    Token 0 has no preceding context (no BOS token is prepended), so L - 1
    conditional log-probabilities are returned.
    """
    logits = np.asarray(logits)
    if logits.ndim == 3 and logits.shape[0] == 1:
        logits = logits[0]
    if logits.ndim != 2:
        raise ValueError(f"Expected logits of shape (L, V); got {logits.shape}")
    L = len(seq)
    if logits.shape[0] != L:
        raise ValueError(f"Logits cover {logits.shape[0]} positions; sequence has {L}")
    token_ids = np.frombuffer(seq.upper().encode("ascii"), dtype=np.uint8).astype(np.int64)
    if token_ids.max() >= logits.shape[1]:
        raise ValueError("Token id outside vocabulary")
    lp = log_softmax(logits[:-1])
    return lp[np.arange(L - 1), token_ids[1:]]


def sequence_score(token_logprobs: np.ndarray) -> float:
    """f(S): mean per-token natural-log probability (Eq 1)."""
    arr = np.asarray(token_logprobs, dtype=np.float64)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        raise ValueError("Incomplete or non-finite per-token log-probability vector")
    return float(arr.mean())


def delta_score(f_ref: float, f_alt: float) -> float:
    """Delta(v) = f(S_ref) - f(S_alt) (Eq 2)."""
    return float(f_ref) - float(f_alt)


def summary_metrics(token_logprobs: np.ndarray) -> dict:
    """Per-sequence summaries named in Methods: mean, minimum and log-mean token probability.

    log_mean_token_prob is the mean of ln p over tokens, i.e. f(S) of Eq 1.
    """
    lp = np.asarray(token_logprobs, dtype=np.float64)
    p = np.exp(lp)
    return {
        "mean_token_prob": float(p.mean()),
        "min_token_prob": float(p.min()),
        "log_mean_token_prob": sequence_score(lp),
        "n_tokens_scored": int(lp.size),
    }


# --------------------------------------------------------------------------
# NVIDIA API (isolated; verify against one real call before bulk use)
# --------------------------------------------------------------------------

def build_forward_request(seq: str, layer: str = LOGITS_LAYER) -> dict:
    return {"sequence": seq.upper(), "output_layers": [layer]}


def parse_forward_response(resp_json: dict, layer: str = LOGITS_LAYER) -> np.ndarray:
    """Extract the (L, V) logits array from a forward-endpoint response.

    Expected format: {"data": <base64-encoded .npz>, ...} where the npz holds
    an array named "<layer>.output" of shape (1, L, V).
    """
    if "data" not in resp_json:
        raise ValueError(f"Response has no 'data' field; keys: {sorted(resp_json)}")
    raw = base64.b64decode(resp_json["data"])
    with np.load(io.BytesIO(raw)) as npz:
        keys = list(npz.keys())
        key = next((k for k in keys if k == f"{layer}.output"), None)
        if key is None:
            key = next((k for k in keys if k.startswith(layer)), None)
        if key is None:
            raise ValueError(f"Layer {layer!r} not in response arrays {keys}")
        return np.asarray(npz[key])


class IncompleteResponse(RuntimeError):
    pass


@dataclass
class Evo2Client:
    """Scores sequences through the NVIDIA-hosted Evo2-40B API and logs every exchange.

    For each call, writes <log_dir>/<tag>.request.json and, if log_raw_responses,
    <log_dir>/<tag>.response.json (raw text; large, about 5 MB per 2 kb sequence),
    plus <log_dir>/<tag>.logprobs.npz with the per-token log-probabilities and
    the SHA-256 of the raw response.
    """

    base_url: str = DEFAULT_EVO2_BASE_URL
    api_key_env: str = "NVIDIA_API_KEY"
    log_dir: Path | None = None
    log_raw_responses: bool = True
    timeout: int = 300
    max_retries: int = 0

    def _headers(self) -> dict:
        key = os.environ.get(self.api_key_env)
        if not key:
            raise RuntimeError(f"Missing API key env var: {self.api_key_env}")
        return {"Authorization": f"Bearer {key}", "Content-Type": "application/json"}

    def token_logprobs(self, seq: str, tag: str | None = None) -> np.ndarray:
        import requests  # imported lazily so pure functions work without network deps

        seq = seq.upper()
        payload = build_forward_request(seq)
        url = self.base_url.rstrip("/") + FORWARD_PATH
        tag = tag or hashlib.sha1(seq.encode()).hexdigest()
        if self.log_dir is not None:
            self.log_dir.mkdir(parents=True, exist_ok=True)
            (self.log_dir / f"{tag}.request.json").write_text(json.dumps(payload))

        last_err: Exception | None = None
        for attempt in range(self.max_retries + 1):
            try:
                r = requests.post(url, headers=self._headers(), json=payload, timeout=self.timeout)
                break
            except requests.ConnectionError as e:  # transient; nothing logged as a response
                last_err = e
                time.sleep(2 ** attempt)
        else:
            raise IncompleteResponse(f"Connection failed: {last_err}")

        if self.log_dir is not None and self.log_raw_responses:
            (self.log_dir / f"{tag}.response.json").write_text(r.text)
        if not r.ok:
            raise IncompleteResponse(f"HTTP {r.status_code}")

        logits = parse_forward_response(r.json())
        lp = token_logprobs_from_logits(logits, seq)
        if lp.size != len(seq) - 1 or not np.all(np.isfinite(lp)):
            raise IncompleteResponse("Per-token log-probability vector is incomplete")
        if self.log_dir is not None:
            np.savez_compressed(
                self.log_dir / f"{tag}.logprobs.npz",
                token_logprobs=lp.astype(np.float32),
                response_sha256=hashlib.sha256(r.content).hexdigest(),
            )
        return lp

    def score(self, seq: str, tag: str | None = None) -> float:
        return sequence_score(self.token_logprobs(seq, tag))


def read_fasta_sequence(path: Path) -> str:
    lines = [l.strip() for l in Path(path).read_text().splitlines() if l.strip() and not l.startswith(">")]
    return "".join(lines).upper()
