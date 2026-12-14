"""Scoring definitions (manuscript Eq 1-2), windows and variant application. Synthetic data only."""
import base64
import io
import json

import numpy as np
import pytest

from pipeline import scoring as sc


def test_uniform_logits_give_minus_log_vocab():
    seq = "ACGTAC"
    lp = sc.token_logprobs_from_logits(np.zeros((len(seq), 512)), seq)
    assert lp.shape == (len(seq) - 1,)
    np.testing.assert_allclose(lp, -np.log(512))
    assert sc.sequence_score(lp) == pytest.approx(-np.log(512))


def test_next_token_alignment():
    seq = "ACGT"
    logits = np.zeros((4, 512))
    for j in range(3):  # row j predicts token j+1
        logits[j, ord(seq[j + 1])] = 50.0
    lp = sc.token_logprobs_from_logits(logits, seq)
    assert np.all(lp > -1e-10)
    wrong = np.zeros((4, 512))
    for j in range(3):  # predicting the *current* token must not score highly
        wrong[j, ord(seq[j])] = 50.0
    assert np.all(sc.token_logprobs_from_logits(wrong, seq) < -40)


def test_delta_sign_ref_minus_alt():
    # ALT less plausible (lower mean log-prob) => positive delta
    assert sc.delta_score(-1.20, -1.25) == pytest.approx(0.05)
    assert sc.delta_score(-1.25, -1.20) == pytest.approx(-0.05)


def test_sequence_score_rejects_incomplete():
    with pytest.raises(ValueError):
        sc.sequence_score(np.array([-1.0, np.nan]))
    with pytest.raises(ValueError):
        sc.sequence_score(np.array([]))


def test_summary_metrics_log_mean_is_f():
    lp = np.log(np.array([0.5, 0.25, 0.125]))
    m = sc.summary_metrics(lp)
    assert m["log_mean_token_prob"] == pytest.approx(lp.mean())
    assert m["min_token_prob"] == pytest.approx(0.125)
    assert m["mean_token_prob"] == pytest.approx(0.875 / 3)


def test_window_is_2048_with_tss_at_offset_1024():
    start, end = sc.centered_window(10_000, 1024)
    assert end - start + 1 == 2048
    assert 10_000 - start == 1024
    with pytest.raises(ValueError):
        sc.centered_window(1000, 1024)


def test_apply_variant_snv_insertion_deletion():
    seq = "AACGTT"
    assert sc.apply_variant(seq, 2, "C", "G") == "AAGGTT"
    assert sc.apply_variant(seq, 2, "", "TT") == "AATTCGTT"          # insertion before offset 2
    assert sc.apply_variant(seq, 2, "CG", "") == "AATT"              # deletion
    assert sc.apply_variant(seq, 1, "AC", "A") == "AAGTT"            # VCF-style anchored deletion
    with pytest.raises(sc.RefMismatch):
        sc.apply_variant(seq, 2, "CA", "")
    assert sc.is_length_changing("CG", "") and not sc.is_length_changing("C", "G")


def test_variant_types_and_transitions():
    assert sc.variant_type("A", "G") == "SNV"
    assert sc.variant_type("", "T") == "insertion"
    assert sc.variant_type("AT", "") == "deletion"
    assert sc.is_transition("A", "G") and sc.is_transition("C", "T")
    assert not sc.is_transition("A", "C")


def _fake_forward_response(logits):
    buf = io.BytesIO()
    np.savez(buf, **{"unembed.output": logits[None]})
    return {"data": base64.b64encode(buf.getvalue()).decode()}


def test_parse_forward_response_roundtrip():
    logits = np.random.default_rng(0).normal(size=(5, 512)).astype(np.float32)
    np.testing.assert_array_equal(sc.parse_forward_response(_fake_forward_response(logits)), logits[None])


def test_client_uses_forward_endpoint_and_logs(monkeypatch, tmp_path):
    seq = "ACGTACGT"
    calls = []

    class Resp:
        ok, status_code = True, 200

        def __init__(self, payload):
            self._p = payload
            self.text = json.dumps(payload)
            self.content = self.text.encode()

        def json(self):
            return self._p

    def fake_post(url, headers, json, timeout):
        calls.append((url, json))
        return Resp(_fake_forward_response(np.zeros((len(seq), 512), np.float32)))

    import requests
    monkeypatch.setattr(requests, "post", fake_post)
    monkeypatch.setenv("TEST_KEY", "x")
    client = sc.Evo2Client(base_url="https://example.invalid/evo2", api_key_env="TEST_KEY", log_dir=tmp_path)
    f = client.score(seq, tag="t1")
    assert calls[0][0].endswith("/forward")
    assert "num_tokens" not in calls[0][1]  # nothing is generated
    assert f == pytest.approx(-np.log(512))
    assert (tmp_path / "t1.request.json").exists() and (tmp_path / "t1.response.json").exists()
    assert np.load(tmp_path / "t1.logprobs.npz")["token_logprobs"].size == len(seq) - 1
