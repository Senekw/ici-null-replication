"""Checks on the recovered as-published specification.

These need no cohort data. The library-size test additionally needs the IOBR
export (``Rscript R/00b_export_iobr.R``) and is skipped without it.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from icinull.aspublished import _auroc_rows, _partial_out, build_library, load_spec  # noqa: E402
from icinull.scoring import auroc  # noqa: E402


def test_spec_shape():
    spec = load_spec()
    lib = spec["library"]
    assert len(lib["canonical"]) == 12
    assert len(lib["iobr_groups"]) == 12
    assert "NK" not in lib["iobr_groups"]
    assert len(lib["negative_direction"]) == len(set(lib["negative_direction"])) == 15
    assert spec["axis"]["reference_signature"] == "T_cell_inflamed_GEP_Ayers_et_al"
    assert spec["null_model"]["flip_random_sets_for_negative_signatures"] is False


def test_canonical_lists_have_no_duplicates_and_expected_sizes():
    canon = load_spec()["library"]["canonical"]
    sizes = {n: len(e["genes"]) for n, e in canon.items()}
    for n, e in canon.items():
        assert len(set(e["genes"])) == len(e["genes"]), n
    assert sizes["TIS_18gene_Ayers_GEP"] == 18
    assert sizes["IFNG_6gene_Ayers"] == 6
    assert sizes["Chemokine12_Messina"] == 12
    assert sizes["TLS_Cabrita"] == 7
    assert sizes["TLS_9gene_Cabrita"] == 9
    assert sizes["PDCD1"] == sizes["CTLA4"] == sizes["PDL1_CD274"] == 1
    # the two TLS lists are distinct gene sets
    assert not set(canon["TLS_Cabrita"]["genes"]) & set(canon["TLS_9gene_Cabrita"]["genes"])


def test_library_is_102_when_iobr_export_present():
    if not (ROOT / "signatures" / ".cache" / "iobr_sig_group.json").exists():
        pytest.skip("IOBR export not present")
    lib = build_library()
    assert len(lib) == 102
    assert sum(e["collection"] == "iobr" for e in lib.values()) == 90
    assert sum(e["direction"] < 0 for e in lib.values()) == 15
    for name in ("T_cell_inflamed_GEP_Ayers_et_al", "Cytolytic_Activity_Rooney_et_al", "EMT3"):
        assert name in lib
    for name in ("NK_cells_Danaher_et_al", "NK_CD56dim_cells_Danaher_et_al"):
        assert name not in lib


def test_vectorized_auroc_matches_scalar():
    rng = np.random.default_rng(0)
    y = np.array([1] * 7 + [0] * 13)
    S = rng.normal(size=(25, 20))
    S[3, :5] = S[3, 5:10]                      # ties
    got = _auroc_rows(S, y)
    want = np.array([auroc(s, y) for s in S])
    assert np.allclose(got, want, atol=1e-12)


def test_partial_out_removes_linear_dependence():
    rng = np.random.default_rng(1)
    x = rng.normal(size=200)
    v = 2.5 * x + rng.normal(scale=0.1, size=200)
    resid = _partial_out(v, x)
    assert abs(np.corrcoef(resid, x)[0, 1]) < 1e-10
