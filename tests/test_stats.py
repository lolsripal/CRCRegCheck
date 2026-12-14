"""Statistical procedures and pipeline helpers. Synthetic data only."""
import itertools
import stat

import numpy as np
import pandas as pd
import pytest
from scipy.special import polygamma

from analysis import stats as st
from pipeline.step05_de import fit_f_dist, trigamma_inverse
from pipeline.step06_signatures import select_signature


def test_rank_biserial_extremes():
    assert st.rank_biserial([5, 6, 7], [1, 2, 3]) == pytest.approx(1.0)
    assert st.rank_biserial([1, 2, 3], [5, 6, 7]) == pytest.approx(-1.0)
    assert st.rank_biserial([1, 2, 3], [1, 2, 3]) == pytest.approx(0.0)


def test_hodges_lehmann_exact_and_large_path_agree():
    rng = np.random.default_rng(1)
    x, y = rng.normal(0.5, 1, 301), rng.normal(0, 1, 200)
    exact = float(np.median(np.subtract.outer(x, y)))
    assert st.hodges_lehmann(x, y) == pytest.approx(exact)
    assert st.hodges_lehmann(x, y, max_pairs_in_memory=0) == pytest.approx(exact, abs=1e-12)
    x2 = rng.normal(size=300)  # even number of pairs
    assert st.hodges_lehmann(x2, y, max_pairs_in_memory=0) == pytest.approx(
        float(np.median(np.subtract.outer(x2, y))), abs=1e-12)


def test_bh_matches_hand_calculation():
    q = st.bh([0.01, 0.04, 0.03, 0.2])
    np.testing.assert_allclose(q, [0.04, 0.16 / 3, 0.16 / 3, 0.2])


def test_block_permutation_preserves_blocks():
    sizes_x, sizes_y = [1, 2, 4, 8], [16, 32]
    genes, groups, values = [], [], []
    for i, n in enumerate(sizes_x):
        genes += [f"gx{i}"] * n; groups += ["a"] * n; values += [10.0 + i] * n
    for i, n in enumerate(sizes_y):
        genes += [f"gy{i}"] * n; groups += ["b"] * n; values += [float(i)] * n
    allowed = {sum(c) for c in itertools.combinations(sizes_x + sizes_y, 4)}
    seen = []

    def stat_fn(x, y):
        seen.append(len(x))
        return st.rank_biserial(x, y)

    obs, p = st.gene_block_permutation(values, groups, genes, np.random.default_rng(42), n_perm=200,
                                       statistic=stat_fn)
    assert obs == pytest.approx(1.0)
    assert set(seen) <= allowed and 0 <= p <= 1


def test_compare_groups_runs_and_reports_conservative_p():
    rng = np.random.default_rng(42)
    x, y = rng.normal(0.02, 0.01, 60), rng.normal(0.0, 0.01, 50)
    res = st.compare_groups("t", x, y, [f"g{i % 10}" for i in range(60)], [f"h{i % 8}" for i in range(50)],
                            np.random.default_rng(42), n_boot=200, n_perm=200)
    assert res["p_reported"] == max(res["p_wilcoxon"], res["p_block_permutation"])
    assert res["r_rb_ci_low"] <= res["r_rb"] <= res["r_rb_ci_high"]
    assert res["W_rank_sum_x"] == pytest.approx(res["U"] + 60 * 61 / 2)


def test_hypergeom_enrichment():
    bg = {f"g{i}" for i in range(100)}
    r = st.hypergeom_enrichment({f"g{i}" for i in range(10)}, bg, {f"g{i}" for i in range(20)})
    assert r["overlap"] == 10 and r["fold_enrichment"] == pytest.approx(5.0) and r["p"] < 1e-5


def test_trigamma_inverse_and_fit_f_dist_recover_prior():
    for x in (0.01, 0.5, 3.0, 50.0):
        assert polygamma(1, trigamma_inverse(x)) == pytest.approx(x, rel=1e-6)
    rng = np.random.default_rng(42)
    d0, s0_2, d = 4.0, 0.5, 10
    sigma2 = d0 * s0_2 / rng.chisquare(d0, 200_000)
    s2 = sigma2 * rng.chisquare(d, sigma2.size) / d
    d0_hat, s0_hat = fit_f_dist(s2, d)
    assert d0_hat == pytest.approx(d0, rel=0.1)
    assert s0_hat == pytest.approx(s0_2, rel=0.05)


def test_signature_requires_fdr_and_direction():
    de = pd.DataFrame({"gene": list("ABCDEF"), "logFC": [3, 2, -4, -1, 5, -6], "qval": [0.01, 0.2, 0.01, 0.01, 0.5, 0.04]})
    up, down = select_signature(de, n_up=5, n_down=1)
    assert list(up.gene) == ["A"] and list(down.gene) == ["F"]


def test_dinucleotide_counts():
    assert st.dinucleotide_counts("ACGA") == {"AC": 1, "CG": 1, "GA": 1}


def test_ushuffle_wrapper_validates_output(tmp_path, load_script):
    nc = load_script("03_null_controls")
    good = tmp_path / "good"
    good.write_text("#!/bin/sh\necho \"$2\"\n")  # identity: trivially preserves dinucleotides
    bad = tmp_path / "bad"
    bad.write_text("#!/bin/sh\necho AAAAAAAA\n")
    for f in (good, bad):
        f.chmod(f.stat().st_mode | stat.S_IEXEC)
    assert nc.ushuffle(str(good), "ACGTACGT", 2, 1) == "ACGTACGT"
    with pytest.raises(RuntimeError):
        nc.ushuffle(str(bad), "ACGTACGT", 2, 1)


def test_bed_and_af_matching(load_script):
    nc = load_script("03_null_controls")
    bed = {"1": (np.array([10, 100]), np.array([20, 200]))}  # 0-based half-open
    np.testing.assert_array_equal(nc.in_bed("1", np.array([10, 11, 20, 21, 150]), bed),
                                  [False, True, True, False, True])
    rng = np.random.default_rng(42)
    pool = pd.DataFrame({"af": rng.uniform(0, 1, 5000)})
    obs = rng.uniform(0, 0.5, 400)
    s = nc.af_matched_sample(pool, obs, 100, rng)
    assert len(s) == 100 and s["af"].max() <= obs.max()


def test_trim_alleles(load_script):
    bv = load_script("01_build_variants")
    assert bv.trim_alleles(100, "-", "TT") == (101, "", "TT")   # MAF insertion
    assert bv.trim_alleles(100, "AT", "-") == (100, "AT", "")   # MAF deletion
    assert bv.trim_alleles(100, "A", "AT") == (101, "", "T")    # VCF insertion
    assert bv.trim_alleles(100, "AT", "A") == (101, "T", "")    # VCF deletion
    assert bv.trim_alleles(100, "C", "G") == (100, "C", "G")


def test_score_variants_dry_run_makes_no_calls(tmp_path, monkeypatch, load_script, capsys):
    import requests

    def boom(*a, **k):
        raise AssertionError("network call in dry run")
    monkeypatch.setattr(requests, "post", boom)
    monkeypatch.setattr(requests, "get", boom)
    v = pd.DataFrame([
        {"variant_id": "v1", "chrom": "1", "pos": 5000, "ref": "A", "alt": "G", "source": "t", "gene": "G1",
         "region": "promoter", "window_id": "prom_G1", "window_center": 5000, "vaf": 0.3, "variant_type": "SNV",
         "length_changing": False},
        {"variant_id": "v2", "chrom": "1", "pos": 5003, "ref": "C", "alt": "", "source": "t", "gene": "G1",
         "region": "promoter", "window_id": "prom_G1", "window_center": 5000, "vaf": 0.2,
         "variant_type": "deletion", "length_changing": True},
    ])
    v.to_csv(tmp_path / "variants.tsv", sep="\t", index=False)
    sv = load_script("02_score_variants")
    monkeypatch.setattr("sys.argv", ["x", "--variants", str(tmp_path / "variants.tsv"), "--out_dir",
                                     str(tmp_path / "o"), "--repeat", "3"])
    sv.main()
    out = capsys.readouterr().out
    assert "API calls required: 9" in out and "Dry run" in out  # (1 window + 2 variants) x 3
    assert not (tmp_path / "o").exists()
