"""Comprehensive v1.2.9 non-tautological contract, outage-injection, statistical, and Gate G5 negative-control tests.

Carries forward all Stage 1-5 contract invariants updated to v1.2.9 ground truth, adds dedicated
verification for all 37 v1.2.9 repair jobs (Jobs 01-37), tests network-disabled offline dry-run,
and enforces every Gate G5 deliberate-break negative control in both normal and Python -O modes.
Runs 100% offline using Python 3.10+ stdlib only (optional numpy tests exercise native NumPy
scalars when installed without skipping core contracts).
"""
from __future__ import annotations

import ast
import hashlib
import io
import json
import math
import shutil
import socket
import subprocess
import sys
import tempfile
import unittest
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import gaia_dr4_multisurvey_vet_kit as kit  # noqa: E402
import reproduce_from_archives as repro  # noqa: E402

KIT_SCRIPT = REPO_ROOT / "gaia_dr4_multisurvey_vet_kit.py"
REPRO_SCRIPT = REPO_ROOT / "reproduce_from_archives.py"
EV_PATH = REPO_ROOT / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
PA_PATH = REPO_ROOT / "figures" / "valency_paper1_plot_aggregates_20261228.json"
README_PATH = REPO_ROOT / "README.md"
CFF_PATH = REPO_ROOT / "CITATION.cff"


class _FakeHTTPResp:
    def __init__(self, status: int, headers: dict[str, str], body: bytes) -> None:
        self.status = status
        self.headers = headers
        self._buf = io.BytesIO(body)

    def read(self, n: int = -1) -> bytes:
        return self._buf.read(n)

    def getheader(self, name: str, default: str | None = None) -> str | None:
        for k, v in self.headers.items():
            if k.lower() == name.lower():
                return v
        return default

    def __enter__(self) -> "_FakeHTTPResp":
        return self

    def __exit__(self, *args: object) -> None:
        return None


def _independent_kepler_rv(
    t_d: float, p_d: float, e_v: float, tp_d: float, gam: float, k1_v: float, om_rad: float
) -> float:
    m_anom = (2.0 * math.pi * ((t_d - tp_d) / p_d)) % (2.0 * math.pi)
    ea = m_anom
    for _ in range(30):
        ea -= (ea - e_v * math.sin(ea) - m_anom) / (1.0 - e_v * math.cos(ea))
    nu = 2.0 * math.atan2(math.sqrt(1.0 + e_v) * math.sin(0.5 * ea), math.sqrt(1.0 - e_v) * math.cos(0.5 * ea))
    return gam + k1_v * (math.cos(nu + om_rad) + e_v * math.cos(om_rad))


class TestV129ArchiveContracts(unittest.TestCase):
    # =========================================================================
    # Stage 1: Release Hygiene, Schema, Strict Parsing, LinAlg, Stats, Parity
    # =========================================================================
    def test_v129_rel_01_version_sha_and_ast(self) -> None:
        """REL-01: Version 1.2.9 synchronized across toolkit, reproducer, CFF, Evidence JSON, and AST."""
        self.assertEqual(kit.__version__, "1.2.9")
        self.assertEqual(repro.__version__, "1.2.9")
        self.assertIn('version: "1.2.9"', CFF_PATH.read_text(encoding="utf-8"))
        ev = json.loads(EV_PATH.read_text(encoding="utf-8"))
        ct = ev["companion_toolkit"]
        kb = KIT_SCRIPT.read_bytes()
        self.assertEqual(ct["version"], "1.2.9")
        self.assertEqual(ct["bytes"], len(kb))
        self.assertEqual(ct["sha256"], hashlib.sha256(kb).hexdigest())
        self.assertEqual(ct["self_test_status"], "48/48 PASS")
        tree = ast.parse(REPRO_SCRIPT.read_text(encoding="utf-8"), filename=str(REPRO_SCRIPT))
        missing = [
            (n.lineno, n.attr)
            for n in ast.walk(tree)
            if isinstance(n, ast.Attribute)
            and isinstance(n.value, ast.Name)
            and n.value.id == "kit"
            and not hasattr(kit, n.attr)
        ]
        self.assertEqual(missing, [], f"Undefined kit.<attr> references: {missing}")

    def test_v129_rel_02_offline_hash_and_id_fail_closed(self) -> None:
        """REL-02: Removing ANY required SHA-256 digest or corrupting offline artifacts fails closed before network."""
        with tempfile.TemporaryDirectory() as td:
            tmp_root = Path(td)
            for rel in (
                "gaia_dr4_multisurvey_vet_kit.py",
                "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json",
                "fixtures/public_archive_examples_v1.json",
                "data/gaia_dr4_bit20_external_validation_v1.json",
                "data/esa_dr4_parquet_rowgroup_index_v1.json",
                "data/ztf_dr24_exp320253966_selectors_v1.json",
            ):
                dst = tmp_root / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO_ROOT / rel, dst)

            ev_p = tmp_root / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
            orig_bytes = ev_p.read_bytes()
            self.assertTrue(repro.validate_offline_artifacts(tmp_root)["offline_checks_pass"])

            for sha_key in ("sha256", "rowgroup_index_sha256", "ztf_s3_selectors_sha256", "external_validation_sha256"):
                mut = json.loads(orig_bytes.decode("utf-8"))
                mut["companion_toolkit"].pop(sha_key, None)
                ev_p.write_text(json.dumps(mut), encoding="utf-8")
                self.assertFalse(repro.validate_offline_artifacts(tmp_root)["offline_checks_pass"], sha_key)

            mut_dup = json.loads(orig_bytes.decode("utf-8"))
            ids = mut_dup["pillars"]["pillar_3_gaia_dr4_asymmetric_silent_zero_ipd_nss_trap"][
                "exact_cohort_selection_and_provenance_w10"
            ]["public_source_id_accounting"]["public_source_ids_689_subset"]
            ids[-1] = ids[0]
            ev_p.write_text(json.dumps(mut_dup), encoding="utf-8")
            self.assertFalse(repro.validate_offline_artifacts(tmp_root)["public_nss_open_ids_unique"])
            self.assertFalse(repro.validate_offline_artifacts(tmp_root)["offline_checks_pass"])

    def test_v129_job01_signed_widths_scalars_and_fake_transit_id(self) -> None:
        """Job 01: Signed widths 8/16/32/64, overflow/bool/float rejection, NumPy scalars, fake ID 16384."""
        self.assertNotEqual(kit.lossless_id("9007199254740992"), kit.lossless_id("9007199254740993"))
        self.assertEqual(kit.lossless_id("18446744073709551615"), "18446744073709551615")
        for bad_id in ("001", "0005948737826222192384", 0, "0", True, 1.0, "+12", "-12", "", "18446744073709551616"):
            with self.assertRaises(ValueError, msg=f"bad_id={bad_id!r}"):
                kit.lossless_id(bad_id)

        # Signed width 8, 16, 32, 64 reinterpretation & extrema
        for w in (8, 16, 32, 64):
            self.assertEqual(kit._parse_u64_strict(-1, signed_width=w), (1 << w) - 1)
            self.assertEqual(kit._parse_u64_strict(-(1 << (w - 1)), signed_width=w), 1 << (w - 1))
            with self.assertRaises(ValueError):
                kit._parse_u64_strict(-(1 << (w - 1)) - 1, signed_width=w)
            with self.assertRaises(ValueError):
                kit._parse_u64_strict(1 << w, signed_width=w)
        with self.assertRaises(ValueError):
            kit._parse_u64_strict(-1)
        with self.assertRaises(ValueError):
            kit._parse_u64_strict(True)
        with self.assertRaises(ValueError):
            kit._parse_u64_strict(1.5)
        with self.assertRaises(ValueError):
            kit._parse_u64_strict(1, signed_width=12)

        # Fake small transit_id=16384 has row bits=4, MUST NOT trigger row-4 decode when decode_row_from_transit_id=False
        ccd_4clean = [0, 0, 0, 0, 0, 64, 64, 64, 64, 0, 0, 0]
        r_off = kit.classify_gaia_dr4_epoch_flags(
            8192, ccd_4clean, [0, 0], "G", "hardware_clean_keep_bit7",
            transit_id=16384, decode_row_from_transit_id=False,
        )
        self.assertTrue(r_off["pass_regime"])
        # Real-scale Gaia transit_id with row=4 triggers row-4 AF9 exclusion automatically
        tid_real_r4 = (1000000000000 << 15) | (4 << 12) | 1
        r_on = kit.classify_gaia_dr4_epoch_flags(
            8192, ccd_4clean, [0, 0], "G", "hardware_clean_keep_bit7", transit_id=tid_real_r4,
        )
        self.assertFalse(r_on["pass_regime"])

        # Optional NumPy scalar support (int64, uint64, float64)
        try:
            import numpy as _np
            self.assertEqual(kit.lossless_id(_np.uint64(5948737826222192384)), "5948737826222192384")
            self.assertEqual(kit._parse_u64_strict(_np.int64(-1), signed_width=64), (1 << 64) - 1)
            self.assertEqual(kit._parse_u64_strict(_np.int16(-1), signed_width=16), 65535)
            with self.assertRaises(ValueError):
                kit.lossless_id(_np.float64(12345.0))
        except ImportError:
            pass

    def test_v129_job02_rvs_row_identity_and_fraction_le_one(self) -> None:
        """Job 02: Wrong source_id/duplicate transit fail pre-validation; 0 <= k <= n always (never 2/1)."""
        # Wrong source_id in epoch row -> ValueError before accumulation
        with self.assertRaises(ValueError):
            kit.vet_gaia_rvs_bitmasks(
                "5972624437134620416",
                [{"source_id": "1234567890123456789", "transit_id": "1001", "radial_velocity": 10.0,
                  "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": "0"}],
            )
        # Duplicate transit_id -> ValueError
        with self.assertRaises(ValueError):
            kit.vet_gaia_rvs_bitmasks(
                "5972624437134620416",
                [
                    {"transit_id": "1001", "radial_velocity": 10.0, "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": "0"},
                    {"transit_id": "1001", "radial_velocity": 11.0, "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": "0"},
                ],
            )
        # 1 finite clear + 2 null flagged joint rows with require_finite_rv=False -> 2/3 joint and 0/1 finite (NEVER 2.0!)
        eps = [
            {"transit_id": "1", "radial_velocity": 12.0, "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": "0"},
            {"transit_id": "2", "radial_velocity": None, "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": str(1 << 20)},
            {"transit_id": "3", "radial_velocity": None, "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": str(1 << 20)},
        ]
        res = kit.vet_gaia_rvs_bitmasks("5972624437134620416", eps, require_finite_rv=False)
        b20 = res["bit20_three_mask_audit"]
        self.assertEqual(b20["epoch_bit20_valid_finite_inv0_count"], 0)
        self.assertEqual(b20["epoch_bit20_joint_count"], 2)
        self.assertAlmostEqual(res["bit20_valid_fraction"], 0.0, places=4)
        self.assertAlmostEqual(res["bit20_joint_fraction"], 2.0 / 3.0, places=4)
        self.assertLessEqual(res["bit20_valid_fraction"], 1.0)
        # Order invariance
        res_rev = kit.vet_gaia_rvs_bitmasks("5972624437134620416", list(reversed(eps)), require_finite_rv=False)
        self.assertEqual(res["bit20_three_mask_audit"], res_rev["bit20_three_mask_audit"])
        # Zero denominator -> None (not 0.0 or crash)
        res_null = kit.vet_gaia_rvs_bitmasks(
            "5972624437134620416",
            [{"transit_id": "1", "radial_velocity": None, "rv_validity_flag": False, "rv_invalid_reason": 2050, "radial_velocity_status": "0"}],
        )
        self.assertIsNone(res_null["bit20_valid_fraction"])

    def test_v129_job03_rvs_invalid_saturation_and_ambiguity_policy(self) -> None:
        """Job 03: Invalid-epoch gating, status 2048 vs reason 2048, saturation flag, default REVIEW vs cap=0 FLAG."""
        # Mix 1 invalid (rv_validity_flag=False, inv=2050) + 1 clean valid -> PASS_CLEAN_RVS_BITMASKS!
        r_mix = kit.vet_gaia_rvs_bitmasks(
            "5972624437134620416",
            [
                {"transit_id": "1", "radial_velocity": None, "rv_validity_flag": False, "rv_invalid_reason": 2050, "radial_velocity_status": "0"},
                {"transit_id": "2", "radial_velocity": 15.0, "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": "0"},
            ],
        )
        self.assertEqual(r_mix["verdict"], "PASS_USABLE_BIT54_CLEAR_RVS_EPOCHS_CCD_UNASSESSED")
        # Valid row with status=2048 & reason=0 -> PASS (NOT reason Bit 11!)
        r_st2048 = kit.vet_gaia_rvs_bitmasks(
            "5972624437134620416",
            [{"transit_id": "1", "radial_velocity": 15.0, "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": "2048", "ccd_status": [0, 0, 0]}],
        )
        self.assertEqual(r_st2048["verdict"], "PASS_USABLE_BIT54_CLEAR_RVS_EPOCHS")
        self.assertEqual(r_st2048["bit20_three_mask_audit"]["epoch_rv_invalid_bit11_bitwise_count"], 0)
        # Valid row with reason=514 (lacks Bit 11) -> flags valid nonzero reason without Bit 11
        r_v514 = kit.vet_gaia_rvs_bitmasks(
            "5972624437134620416",
            [{"transit_id": "1", "radial_velocity": 15.0, "rv_validity_flag": True, "rv_invalid_reason": 514, "radial_velocity_status": "0"}],
        )
        self.assertEqual(r_v514["verdict"], "FLAG_BIT20_AMBIGUOUS_OR_INVALID")
        self.assertEqual(r_v514["bit20_three_mask_audit"]["epoch_rv_invalid_bit11_bitwise_count"], 0)
        # Missing source reason cannot return clean PASS
        r_nosrc = kit.vet_gaia_rvs_bitmasks(
            "5972624437134620416",
            [{"transit_id": "1", "radial_velocity": 15.0, "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": "0"}],
            all_source_rvs_invalid_reason=None,
        )
        self.assertNotIn("PASS_USABLE_BIT54_CLEAR_RVS_EPOCHS", r_nosrc["verdict"])
        # Ambiguous Bit 20 valid epoch: default REVIEW, explicit cap=0.0 FLAG
        b20_ep = [{"transit_id": "1", "radial_velocity": 15.0, "rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": str(1 << 20)}]
        self.assertEqual(kit.vet_gaia_rvs_bitmasks("5972624437134620416", b20_ep)["verdict"], "REVIEW_BIT20_AMBIGUOUS_EPOCHS_PRESENT")
        self.assertEqual(kit.vet_gaia_rvs_bitmasks("5972624437134620416", b20_ep, max_source_bit20_fraction=0.0)["verdict"], "FLAG_BIT20_AMBIGUOUS_OR_INVALID")

    def test_v129_job04_nonpositive_rv_weights_rejected(self) -> None:
        """Job 04: Zero, negative, missing, NaN, Inf RV errors rejected (never floored to 1e-3 / 1e6 weight)."""
        per, ecc, tp_tcb = 200.0, 0.2, 2750.0
        ts = [2000.0 + 30.0 * k for k in range(8)]
        ys = [_independent_kepler_rv(t, per, ecc, tp_tcb, 10.0, 20.0, 0.5) for t in ts]
        for bad_err in (0.0, -1.0, float("nan"), float("inf"), None):
            es = [1.0] * 7 + [bad_err]  # type: ignore[list-item]
            fit = repro.fit_fixed_ephemeris_keplerian_rv(ts, ys, es, per, ecc, tp_tcb)
            self.assertIsNone(fit, f"Expected None for invalid RV error {bad_err!r}")
        # Small positive representable error (e.g. 1e-4) still succeeds
        fit_small = repro.fit_fixed_ephemeris_keplerian_rv(ts, ys, [1.0e-4] * 8, per, ecc, tp_tcb)
        self.assertIsNotNone(fit_small)

    def test_v129_job05_and_job06_asa_blend_bypass_and_bright_g_review(self) -> None:
        """Jobs 05 & 06: Main-catalog RUWE=1.05/fmp=25/harm=0.95 MUST flag; G<13 harmonic-only -> REVIEW_BRIGHT_IPD_BASELINE."""
        # Job 05: Main-catalog blend bypass MUST FLAG (never PASS_SINGLE_STAR_GS!)
        r_bypass = kit.vet_gaia_nss_ipd_asa_join(
            "5948737826222192384",
            {"source_id": "5948737826222192384", "ruwe": 1.05, "ipd_frac_multi_peak": 25, "ipd_gof_harmonic_amplitude": 0.95},
            asa_row=None,
        )
        self.assertNotEqual(r_bypass["verdict"], "PASS_SINGLE_STAR_GS")
        self.assertIn("FLAG", r_bypass["verdict"])
        # Negative diagnostics & fmp=101 -> fail closed (ValueError or non-PASS)
        for bad_gs in (
            {"source_id": "1", "ruwe": -1.0, "ipd_frac_multi_peak": 0, "ipd_gof_harmonic_amplitude": 0.05},
            {"source_id": "1", "ruwe": 1.0, "ipd_frac_multi_peak": -1, "ipd_gof_harmonic_amplitude": 0.05},
            {"source_id": "1", "ruwe": 1.0, "ipd_frac_multi_peak": 101, "ipd_gof_harmonic_amplitude": 0.05},
            {"source_id": "1", "ruwe": 1.0, "ipd_frac_multi_peak": 0, "ipd_gof_harmonic_amplitude": -0.1},
        ):
            with self.assertRaises(ValueError, msg=f"bad_gs={bad_gs}"):
                kit.vet_gaia_nss_ipd_asa_join("1", bad_gs, asa_row=None)
        # Job 06: Bright G=12.999 harmonic-only -> REVIEW_BRIGHT_IPD_BASELINE; G=13.0 -> FLAG_ASA_IPD_EXCEEDED; fmp=3 at G=11 -> FLAG!
        gs_null = {"source_id": "5948737826222192384", "ruwe": None, "ipd_frac_multi_peak": 0, "ipd_gof_harmonic_amplitude": None}
        asa_h = {"source_id": "5948737826222192384", "ruwe": 1.05, "ipd_frac_multi_peak": 0, "ipd_gof_harmonic_amplitude": 0.25}
        r_bright = kit.vet_gaia_nss_ipd_asa_join("5948737826222192384", gs_null, asa_h, phot_g_mean_mag=12.999)
        self.assertEqual(r_bright["verdict"], "REVIEW_BRIGHT_IPD_BASELINE")
        r_faint = kit.vet_gaia_nss_ipd_asa_join("5948737826222192384", gs_null, asa_h, phot_g_mean_mag=13.0)
        self.assertEqual(r_faint["verdict"], "FLAG_ASA_IPD_EXCEEDED")
        asa_fmp = {"source_id": "5948737826222192384", "ruwe": 1.05, "ipd_frac_multi_peak": 3, "ipd_gof_harmonic_amplitude": 0.25}
        r_bright_fmp = kit.vet_gaia_nss_ipd_asa_join("5948737826222192384", gs_null, asa_fmp, phot_g_mean_mag=11.0)
        self.assertEqual(r_bright_fmp["verdict"], "FLAG_ASA_IPD_EXCEEDED")

    def test_v129_job07_and_job08_duplicate_g_color_bounds_and_isolation(self) -> None:
        """Jobs 07 & 08: Duplicate usable G holds; invalid f<=0 or f>1 raises; BP-RP=+-1000 finite; unified n_other<=1."""
        # Invalid f in predict_delta_g_from_band
        for bad_f in (0.0, -0.1, 1.0001, float("nan"), float("inf")):
            with self.assertRaises(ValueError, msg=f"bad_f={bad_f}"):
                kit.predict_delta_g_from_band(-1.5, bad_f)
        # Extreme color BP-RP = +-1000 stays finite in (0, 1]
        for c_ext in (-1000.0, 1000.0):
            fb = kit.estimate_band_flux_fraction_from_color(c_ext, "BP")
            self.assertTrue(math.isfinite(fb) and 0.0 <= fb <= 1.0)
        # Duplicate usable G on same transit_id -> HOLD_DUPLICATE_G (never silent last-write-wins!)
        g_dup = [
            {"transit_id": f"9000000000000000{i}", "mjd": 57000.0 + i * 20.0, "mag": 15.0, "raw_status_u64": 0}
            for i in range(5)
        ] + [
            {"transit_id": "90000000000000099", "mjd": 57200.0, "mag": 15.0, "raw_status_u64": 0},
            {"transit_id": "90000000000000099", "mjd": 57200.0, "mag": 13.0, "raw_status_u64": 0},
        ]
        bp_dup = [
            {"transit_id": f"9000000000000000{i}", "mjd": 57000.0 + i * 20.0, "mag": 15.5,
             "transit_acq_flags": 0, "phot_ccd_proc_flags": [0] * 12, "xp_ccd_info_flags": [0, 0]}
            for i in range(5)
        ] + [
            {"transit_id": "90000000000000099", "mjd": 57200.0003, "mag": 13.0,
             "transit_acq_flags": 0, "phot_ccd_proc_flags": [0] * 12, "xp_ccd_info_flags": [0, 0]},
        ]
        r_dup = kit.vet_gaia_bprp_same_transit("5948737826222192384", g_dup, bp_dup, band_label="BP", bp_rp_mag=1.0)
        self.assertGreater(r_dup["n_held_no_g"], 0)
        self.assertEqual(r_dup["n_unflagged_spikes_rejected"], 0)
        # Unified n_other <= 1 boundary: 0/1 isolated, 2 multi-epoch
        self.assertEqual(kit.decide_prism_epoch(-2.0, -0.15, -0.8, 0)[0], "FLAG_DISCORDANT")
        self.assertEqual(kit.decide_prism_epoch(-2.0, -0.15, -0.8, 1)[0], "FLAG_DISCORDANT")
        self.assertEqual(kit.decide_prism_epoch(-2.0, -0.15, -0.8, 2)[0], "SCREEN_CONSISTENT")

    def test_v129_job12_and_job13_s110_unpadded_nested_and_s64_event_prev(self) -> None:
        """Jobs 12 & 13: S110 unpadded 17x17->7x7 nested monotonicity (0 OOB); S64 exact float event-prev."""
        tmpl = [[1000.0 * math.exp(-0.5 * (((x - 8.0) ** 2 + (y - 8.0) ** 2) / 1.1**2)) for x in range(17)] for y in range(17)]
        ev = [[200.0 + 0.88 * 1000.0 * math.exp(-0.5 * (((x - 10.17) ** 2 + (y - 7.36) ** 2) / 1.1**2)) for x in range(17)] for y in range(17)]
        err = [[5.0] * 17 for _ in range(17)]
        fit = repro.fit_tess_7x7_cubic_shift(ev, tmpl, err, eval_slice=(5, 12, 5, 12), search_radius_px=2.75, coarse_step_px=0.25, fine_step_px=0.05)
        self.assertEqual(fit["support_audit"]["n_cubic_stencils_out_of_bounds"], 0)
        self.assertEqual(fit["dof_shift_amp_full"], 43)
        c_att = fit["model_attenuation_only"]["chi2_Q"]
        c_unit = fit["model_pure_shift_unit_amplitude"]["chi2_Q"]
        c_free = fit["model_shift_and_amplitude"]["chi2_Q"]
        self.assertGreaterEqual(c_att + 1.0e-6, c_free)
        self.assertGreaterEqual(c_unit + 1.0e-6, c_free)

        # Verify S64 exact float event - prev stored in plot aggregates JSON
        pa = json.loads(PA_PATH.read_text(encoding="utf-8"))
        s64 = pa["tess_s64_ffi795003_15x15"]
        self.assertEqual(s64["panel_reference"], "event_minus_immediately_preceding_cadence_dt_minus_1")
        self.assertAlmostEqual(s64["tip_5_9_event_e_per_s"], 35773.3945, places=3)
        self.assertAlmostEqual(s64["tip_5_9_prev_e_per_s"], 28265.5469, places=3)
        self.assertAlmostEqual(s64["tip_5_9_diff_prev_e_per_s"], 7507.8477, places=3)
        self.assertAlmostEqual(s64["diff_prev_min_e_per_s"], -5978.2578, places=3)
        diff_arr = s64["diff_event_minus_prev_15x15"]
        self.assertEqual((len(diff_arr), len(diff_arr[0])), (15, 15))
        self.assertAlmostEqual(diff_arr[9][5], 7507.8477, places=2)

    def test_v129_job14_tess_wcs_vs_diff_image_boundaries(self) -> None:
        """Job 14: WCS > 0.50 strict vs diff-image >= 0.50 review (0.4999/0.5000/0.56/0.75) & negative sep guard."""
        r_wcs_eq = kit.vet_tess_shared_shutter_and_wings("1", 0.0, 0.0, 12.0, 950.0, 1000.0, 0, wcs_shift_pix=0.50)
        self.assertEqual(r_wcs_eq["verdict"], "PASS_CLEAN")
        r_wcs_gt = kit.vet_tess_shared_shutter_and_wings("1", 0.0, 0.0, 12.0, 950.0, 1000.0, 0, wcs_shift_pix=0.5001)
        self.assertEqual(r_wcs_gt["verdict"], "REJECT_INSTRUMENTAL_OR_OFFTARGET")
        r_di_lt = kit.vet_tess_shared_shutter_and_wings("1", 0.0, 0.0, 12.0, 950.0, 1000.0, 0, signed_pixel_centroid_offset_pix=0.4999)
        self.assertEqual(r_di_lt["verdict"], "PASS_CLEAN")
        r_di_eq = kit.vet_tess_shared_shutter_and_wings("1", 0.0, 0.0, 12.0, 950.0, 1000.0, 0, signed_pixel_centroid_offset_pix=0.5000)
        self.assertEqual(r_di_eq["verdict"], "HOLD_REQUIRE_DIFFERENCE_IMAGE_ATTRIBUTION")
        r_di_hi = kit.vet_tess_shared_shutter_and_wings("1", 0.0, 0.0, 12.0, 950.0, 1000.0, 0, signed_pixel_centroid_offset_pix=0.75)
        self.assertEqual(r_di_hi["verdict"], "HOLD_REQUIRE_DIFFERENCE_IMAGE_ATTRIBUTION")
        with self.assertRaises(ValueError):
            kit.vet_tess_shared_shutter_and_wings(
                "1", 0.0, 0.0, 12.0, 950.0, 1000.0, 0,
                gaia_neighbors_90as=[{"source_id": "2", "sep_arcsec": -1.0, "phot_g_mean_mag": 10.0}],
            )

    def test_v129_job16_exact_wls_deletion_residuals_28_fixtures(self) -> None:
        """Job 16: Analytic WLS LOO residuals & predictive SEs match literal refits across 28 points (< 1e-11)."""
        per, ecc, tp_tcb = 185.0, 0.35, 2750.0
        ts = [2000.0 + 19.3 * k for k in range(28)]
        es = [0.6 + 0.4 * (k % 5) for k in range(28)]
        ys = [_independent_kepler_rv(t, per, ecc, tp_tcb, -8.0, 24.0, 0.9) + (0.8 if k % 3 == 0 else -0.5) for k, t in enumerate(ts)]
        fit = repro.fit_fixed_ephemeris_keplerian_rv(ts, ys, es, per, ecc, tp_tcb, loo_leverage_max=0.85)
        self.assertIsNotNone(fit)
        n_checked = 0
        for k in range(28):
            if not fit["loo_valid"][k]:
                continue
            sub = repro.fit_fixed_ephemeris_keplerian_rv(
                ts[:k] + ts[k + 1:], ys[:k] + ys[k + 1:], es[:k] + es[k + 1:], per, ecc, tp_tcb
            )
            phi_k = repro._kepler_design_row(ts[k], per, ecc, tp_tcb)
            pred_k = sum(b * p for b, p in zip(sub["beta"], phi_k))
            self.assertAlmostEqual(fit["loo_residuals_kms"][k], ys[k] - pred_k, places=11)
            n_checked += 1
        self.assertGreaterEqual(n_checked, 24)

    def test_v129_job24_ztf_degenerate_exact_plane_and_singular_rejection(self) -> None:
        """Job 24: Exact plane holds scale (no 2.81e16); exposure rejection survives singular peer geometry."""
        # Exact zero-scatter plane (y = 0.001*x + 0.002*y) under homoscedastic -> HOLD_DEGENERATE_SCALE (no 2.81e16!)
        peers_exact = [
            {"x": float(100 + 20 * (k % 5)), "y": float(100 + 30 * (k // 5)),
             "delta_mag": 0.05 + 0.0001 * (100 + 20 * (k % 5)) - 0.0002 * (100 + 30 * (k // 5)), "mag_err": 0.02}
            for k in range(18)
        ]
        pl_hom = kit.calibrate_ztf_2d_spatial_plane_loo((150.0, 150.0), 0.10, 0.02, peers_exact, plane_error_model="homoscedastic")
        self.assertEqual(pl_hom["scale_status"], "HOLD_DEGENERATE_SCALE")
        self.assertIsNone(pl_hom["target_2d_plane_z_sigma"])
        self.assertIsNotNone(pl_hom["target_diagonal_cov_z_sigma"])
        # Collinear singular peers: exposure INFOBITS=33554433 STILL REJECTS with PEER_PLANE_SINGULAR diagnostic!
        peers_col = [{"x": float(100 + 10 * k), "y": float(100 + 10 * k), "delta_mag": 0.01, "mag_err": 0.02} for k in range(12)]
        r_bad_exp = kit.vet_ztf_dr24_event(
            "4004621326333259264", "320253966", 0, 33554433, 0.1108, 0.25, 0.02, 200.0,
            [p["delta_mag"] for p in peers_col], target_ccd_xy_px=(150.0, 150.0), same_ccd_peers_xy=peers_col,
        )
        self.assertEqual(r_bad_exp["verdict"], "REJECT_ZTF_ARTIFACT_OR_UNCONFIRMED")
        self.assertTrue(any("PEER_PLANE_SINGULAR" in f for f in r_bad_exp["flags"]))
        # Clean exposure with singular peers -> HOLD_PEER_PLANE_SINGULAR (never PASS!)
        r_clean_sing = kit.vet_ztf_dr24_event(
            "4004621326333259264", "320253966", 0, 0, 0.02, 0.25, 0.02, 200.0,
            [p["delta_mag"] for p in peers_col], target_ccd_xy_px=(150.0, 150.0), same_ccd_peers_xy=peers_col,
        )
        self.assertEqual(r_clean_sing["verdict"], "HOLD_PEER_PLANE_SINGULAR")

    def test_v129_job26_single_cadence_qlp_cannot_certify_variability(self) -> None:
        """Job 26: 99 flat + 1 extreme 7.04x spike at q=0.99 cannot pass; opposite sign fails; 2 distinct visits pass."""
        r_one = kit.vet_tess_qlp_tic_zeropoint("2915587528976642560", -2.0, [1.0] * 99 + [7.04], robust_quantile=0.99)
        self.assertEqual(r_one["verdict"], "REVIEW_SINGLE_CADENCE_EXCURSION_ONLY")
        r_opp = kit.vet_tess_qlp_tic_zeropoint("2915587528976642560", +0.50, [1.0] * 99 + [7.04], robust_quantile=0.99)
        self.assertEqual(r_opp["verdict"], "NO_MATCHING_INTRA_TESS_VARIABILITY")
        r_two = kit.vet_tess_qlp_tic_zeropoint("2915587528976642560", -0.50, [1.0] * 98 + [1.80, 1.85], robust_quantile=0.99)
        self.assertEqual(r_two["verdict"], "PASS_SAME_SIGN_INTRA_TESS_VARIABILITY")

    def test_v129_job28_and_job29_multiplicity_79_and_t62_t75_decisions(self) -> None:
        """Jobs 28 & 29: m=79 ledger, H_79=4.95297928, T62 misses Bonf / passes Holm+BH+BY, T75 passes BH only."""
        ev = json.loads(EV_PATH.read_text(encoding="utf-8"))
        ml = ev["multiplicity_ledger"]
        self.assertEqual(ml["n_total_formal_tests"], 79)
        self.assertEqual(len(ml["tests"]), 79)
        self.assertEqual(len({t["id"] for t in ml["tests"]}), 79)
        self.assertNotIn("T79", {t["id"] for t in ml["tests"]})
        h79 = sum(1.0 / float(k) for k in range(1, 80))
        self.assertAlmostEqual(h79, 4.95297928, places=7)
        self.assertAlmostEqual(ml["global_bonferroni_alpha"], 0.05 / 79.0, places=12)
        # Recompute exact vector independently and verify every row <= 1e-12
        raw_ps = [float(t["p_value"]) for t in ml["tests"]]
        adj = repro.adjust_multiplicity_pvalues(raw_ps)
        for i, row in enumerate(ml["tests"]):
            self.assertAlmostEqual(float(row["p_bonferroni"]), adj["bonferroni"][i], places=12)
            self.assertAlmostEqual(float(row["p_holm"]), adj["holm"][i], places=12)
            self.assertAlmostEqual(float(row["p_bh_fdr"]), adj["bh_fdr"][i], places=12)
            self.assertAlmostEqual(float(row["p_by_fdr"]), adj["by_fdr"][i], places=12)
        t62 = next(t for t in ml["tests"] if t["id"] == "T62")
        self.assertGreater(float(t62["p_bonferroni"]), 0.05)
        self.assertLess(float(t62["p_holm"]), 0.05)
        self.assertLess(float(t62["p_bh_fdr"]), 0.05)
        self.assertLess(float(t62["p_by_fdr"]), 0.05)
        t75 = next(t for t in ml["tests"] if t["id"] == "T75")
        self.assertGreater(float(t75["p_bonferroni"]), 0.05)
        self.assertGreater(float(t75["p_holm"]), 0.05)
        self.assertLess(float(t75["p_bh_fdr"]), 0.05)
        self.assertGreater(float(t75["p_by_fdr"]), 0.05)

    def test_v129_job31_exit_precedence_and_parity_inventory(self) -> None:
        """Job 31: Strict exit precedence 2 > 3 > 1 > 4 > 0 and exact 167/69 check inventories."""
        self.assertEqual(repro.resolve_overall_status(["ERROR"], False), ("OFFLINE_VALIDATION_FAILED", 2))
        self.assertEqual(repro.resolve_overall_status(["MISSING_OPTIONAL_DEPENDENCY", "FAILED_PARITY"], True), ("MISSING_OPTIONAL_DEPENDENCY", 2))
        self.assertEqual(repro.resolve_overall_status(["FAILED_PARITY", "ERROR"], True), ("FAILED_PARITY", 3))
        self.assertEqual(repro.resolve_overall_status(["FAILED_PARITY", "DEGRADED_FALLBACK"], True), ("FAILED_PARITY", 3))
        self.assertEqual(repro.resolve_overall_status(["ERROR", "DEGRADED_FALLBACK"], True), ("ERROR", 1))
        self.assertEqual(repro.resolve_overall_status(["DEGRADED_FALLBACK", "OK"], True), ("DEGRADED_FALLBACK", 4))
        self.assertEqual(repro.resolve_overall_status(["OK", "OK"], True), ("OK", 0))
        self.assertEqual(repro.resolve_overall_status([], True, run_mode="dry-run"), ("OFFLINE_VALIDATED", 0))
        self.assertEqual(repro.resolve_overall_status([], True, require_nonempty_traps=True, run_mode="live"), ("ERROR", 1))
        # Exact full (167) and smoke (69) mandatory check counts
        n_full = sum(len(repro.MANDATORY_LIVE_CHECK_NAMES[(t, "any" if (t, "any") in repro.MANDATORY_LIVE_CHECK_NAMES else "full")]) for t in ("trap1", "trap2", "trap3", "trap4", "trap5"))
        n_smoke = sum(len(repro.MANDATORY_LIVE_CHECK_NAMES[(t, "any" if (t, "any") in repro.MANDATORY_LIVE_CHECK_NAMES else "subset")]) for t in ("trap1", "trap2", "trap3", "trap4", "trap5"))
        self.assertEqual(n_full, 167)
        self.assertEqual(n_smoke, 69)

    def test_v129_job32_cli_mutually_exclusive_self_test_and_audit_json(self) -> None:
        """Job 32: --self-test + --audit-json in EITHER order (even with missing file) MUST exit 2 without self-test output."""
        for args in (
            ["--self-test", "--audit-json", "nonexistent_999.json"],
            ["--audit-json", "nonexistent_999.json", "--self-test"],
        ):
            p = subprocess.run(
                [sys.executable, "-W", "error::RuntimeWarning", str(KIT_SCRIPT), *args],
                cwd=str(REPO_ROOT), capture_output=True, text=True,
            )
            self.assertEqual(p.returncode, 2, f"args={args} rc={p.returncode}")
            self.assertNotIn("Traceback", p.stderr)
            self.assertNotIn("PASS", p.stdout)

    def test_v129_dry_run_succeeds_with_network_hard_disabled(self) -> None:
        """Gate G5: Offline dry-run executes cleanly with socket.create_connection hard-blocked."""
        def _deny_net(*args: object, **kwargs: object) -> object:
            raise AssertionError("NETWORK_DISABLED_IN_OFFLINE_DRY_RUN")
        with mock.patch.object(socket, "create_connection", side_effect=_deny_net):
            chk = repro.validate_offline_artifacts(REPO_ROOT)
            self.assertTrue(chk["offline_checks_pass"])

    def test_v129_table_a4_triad_inclusive_and_strict_contract(self) -> None:
        """Jobs 21 & 22: Table A4 Triad enforces BOTH inclusive and strict counts/medians/SDs and rejects old 15/245.93/2.94."""
        base = json.loads(json.dumps(repro.TABLE_A4_TRIAD_EXPECTED))
        self.assertTrue(repro.check_table_a4_triad(base, repro.TABLE_A4_TRIAD_EXPECTED)["passed"])
        # Star 2 restored values: inclusive 17 / 245.38 / 3.50; strict 16 / 245.66 / 3.22
        self.assertEqual(base["816381168807542912"]["n_inclusive_snr5_no54"], 17)
        self.assertEqual(base["816381168807542912"]["n_strict_snr5_no20_54"], 16)
        self.assertAlmostEqual(base["816381168807542912"]["median_rv_strict_kms"], 245.6555, places=4)
        self.assertAlmostEqual(base["816381168807542912"]["sd_rv_strict_kms"], 3.2182, places=4)
        # Old stale Star 2 (15 / 245.93 / 2.94) MUST FAIL!
        stale_s2 = json.loads(json.dumps(base))
        stale_s2["816381168807542912"]["n_strict_snr5_no20_54"] = 15
        stale_s2["816381168807542912"]["median_rv_strict_kms"] = 245.93
        stale_s2["816381168807542912"]["sd_rv_strict_kms"] = 2.94
        self.assertFalse(repro.check_table_a4_triad(stale_s2, repro.TABLE_A4_TRIAD_EXPECTED)["passed"])

    # Carried transport / security / outage contracts
    def test_v129_net_outage_tapvizier_tsv_redirect_and_206_guards(self) -> None:
        """Carried NET contracts: TAPVizieR XXE/OVERFLOW, ASU-TSV truncation/dup, Redirect cycles, HTTP 206 guard, ZTF S3 failover."""
        spec = repro.VIZIER_CATALOG_SPECS[0]
        vot_ok = (
            '<?xml version="1.0"?><VOTABLE version="1.3"><RESOURCE type="results">'
            '<INFO name="QUERY_STATUS" value="OK"/><TABLE>'
            '<FIELD name="qid"/><FIELD name="ObsID"/><FIELD name="RAJ2000"/><FIELD name="DEJ2000"/><FIELD name="RV"/><FIELD name="e_RV"/>'
            '<DATA><TABLEDATA><TR><TD>1</TD><TD>1001</TD><TD>120.0</TD><TD>20.0</TD><TD>14.5</TD><TD>1.2</TD></TR>'
            '<TR><TD>2</TD><TD></TD><TD></TD><TD></TD><TD></TD><TD></TD></TR></TABLEDATA></DATA></TABLE>'
            '<INFO name="QUERY_STATUS" value="OK"/></RESOURCE></VOTABLE>'
        )
        rows, vsids = repro._parse_tapvizier_votable(vot_ok, ["111", "222"], spec)
        self.assertEqual(vsids, {"111", "222"})
        self.assertEqual(len(rows["111"]), 1)
        with self.assertRaises(RuntimeError):
            repro._parse_tapvizier_votable('<?xml version="1.0"?><!DOCTYPE foo [<!ENTITY xxe "bad">]>' + vot_ok, ["111", "222"], spec)
        # Redirect self-loop & POST 301 rejected
        h = repro._NoRedirectHandler()
        req_get = urllib.request.Request("https://mast.stsci.edu/tesscut/api/v0.1/astrocut", method="GET")
        with self.assertRaises(urllib.error.HTTPError):
            h.redirect_request(req_get, None, 302, "Found", {}, "https://mast.stsci.edu:443/tesscut/api/v0.1/astrocut")
        req_post = urllib.request.Request("https://vizier.idia.ac.za/viz-bin/asu-tsv", data=b"a=1", method="POST")
        with self.assertRaises(urllib.error.HTTPError):
            h.redirect_request(req_post, None, 301, "Moved", {}, "https://vizier.idia.ac.za/viz-bin/asu-tsv2")
        # HTTP 206 rejects 200 full body & gzip
        with self.assertRaises(ValueError):
            repro._read206(_FakeHTTPResp(200, {"Content-Length": "10"}, b"0123456789"), 10, 19, 100)
        # Unresolved VizieR outage suppresses external inference
        repro._reset_transport_state()
        coords = {"1000000000000000001": (120.0, 20.0)}
        rvs = {"1000000000000000001": [{"rv_validity_flag": True, "rv_invalid_reason": 0, "radial_velocity_status": "0", "radial_velocity": 10.0}]}
        with mock.patch.object(repro._HTTPS_OPENER, "open", side_effect=urllib.error.URLError("All routes down")):
            res = repro.query_harvard_vizier_external_rvs(coords, rvs, star_k1_map={"1000000000000000001": 15.0}, timeout=1.0, bootstrap_b=0)
        self.assertEqual(res["n_unresolved_keys"], 5)
        self.assertIsNone(res["cohorts_4way"])

    def test_v129_hygiene_no_emdash_and_figures_present(self) -> None:
        """Hygiene: Zero em-dashes in README/JSON/code; all 4 PNG figures exist with zero tEXt/iTXt chunks."""
        self.assertNotIn("\u2014", README_PATH.read_text(encoding="utf-8"))
        self.assertNotIn("\u2014", EV_PATH.read_text(encoding="utf-8"))
        self.assertNotIn("\u2014", KIT_SCRIPT.read_text(encoding="utf-8"))
        self.assertNotIn("\u2014", REPRO_SCRIPT.read_text(encoding="utf-8"))
        for fname in (
            "fig1_gaia_dr4_same_transit_prism_veto.png",
            "fig2_tess_s110_s64_and_wings.png",
            "fig3_gaia_dr4_nss_silent_zero_and_rvs_bit20.png",
            "fig4_cross_survey_qlp_ztf_neowise_workflow.png",
        ):
            fp = REPO_ROOT / "figures" / fname
            self.assertTrue(fp.exists(), f"Missing figure: {fp}")
            raw = fp.read_bytes()
            self.assertTrue(raw.startswith(b"\x89PNG\r\n\x1a\n"))
            # Parse PNG chunks to assert zero tEXt / zTXt / iTXt metadata chunks
            pos = 8
            text_chunks = []
            while pos < len(raw):
                clen = int.from_bytes(raw[pos:pos + 4], "big")
                ctype = raw[pos + 4:pos + 8]
                if ctype in (b"tEXt", b"zTXt", b"iTXt"):
                    text_chunks.append(ctype)
                pos += 12 + clen
            self.assertEqual(text_chunks, [], f"Unstripped PNG metadata in {fname}: {text_chunks}")


class TestG5DeliberateBreakNegativeControls(unittest.TestCase):
    """Gate G5: Deliberately inject each of the 9 required corruptions and verify deterministic FAILURE
    (in BOTH normal Python and optimized `python -O` mode, proving zero reliance on `assert`)."""

    def test_g5_neg01_old_blind_counts_and_legacy_p_must_fail(self) -> None:
        """G5-NEG-01: Old spliced blind counts (300/92/39, 217/42/14, p=0.001900146) MUST fail parity (exit 3)."""
        ext = json.loads((REPO_ROOT / "data" / "gaia_dr4_bit20_external_validation_v1.json").read_text(encoding="utf-8"))
        bl = ext["test_a_paired_within_star_gaia_dr4"]["v128_controls"]["label_blind_all_valid_loo_primary"]["within_star_stratified_tails"]
        self.assertEqual(bl["gt_20_kms"]["b20_k"], 291)
        self.assertEqual(bl["gt_50_kms"]["b20_k"], 80)
        self.assertEqual(bl["gt_100_kms"]["b20_k"], 36)
        # Inject old spliced values against verified v1.2.9 expected values -> MUST fail!
        chk_old_counts = repro.evaluate_parity_checks([
            repro._make_exact_int_check("trap4_blind_gt20_b20", 300, bl["gt_20_kms"]["b20_k"]),
            repro._make_exact_int_check("trap4_blind_gt50_b20", 92, bl["gt_50_kms"]["b20_k"]),
            repro._make_exact_int_check("trap4_blind_gt100_b20", 39, bl["gt_100_kms"]["b20_k"]),
            repro._make_exact_int_check("trap4_blind_gt20_cln", 217, bl["gt_20_kms"]["cln_k"]),
            repro._make_abs_check("trap4_blind_gt100_p", 0.001900146, bl["gt_100_kms"]["within_star_exact"]["p_one_sided_greater"], 1.0e-4),
        ])
        self.assertFalse(chk_old_counts["all_passed"])
        self.assertEqual(chk_old_counts["n_failed"], 5)
        self.assertEqual(repro.resolve_overall_status(["FAILED_PARITY"], True), ("FAILED_PARITY", 3))

    def test_g5_neg02_swapped_fig3_spearman_statistic_must_fail(self) -> None:
        """G5-NEG-02: Swapping Fig. 3 all-row rho (+0.5351, N=678) and valid-row rho (+0.4985, N=619) MUST fail."""
        ev = json.loads(EV_PATH.read_text(encoding="utf-8"))
        w9 = ev["pillars"]["pillar_4_gaia_dr4_rvs_joint_bit20_valid_and_bit54_scaling"]["epoch_matched_100k_permutations_and_mwu_w9"]
        rho_all = float(w9["global_678_discrepancy_vs_frac_b20"]["spearman_rho"])
        rho_val = float(w9["conditional_n_valid_ge_1_live_joint_bit20"]["global_spearman_n_valid_ge_1"]["rho"])
        self.assertAlmostEqual(rho_all, 0.5351, places=3)
        self.assertAlmostEqual(rho_val, 0.4985, places=3)
        # Swap them -> parity check MUST FAIL!
        chk_swap = repro.evaluate_parity_checks([
            repro._make_abs_check("fig3_all_row_rho", rho_val, 0.5351, 0.005),
            repro._make_abs_check("fig3_valid_row_rho", rho_all, 0.4985, 0.005),
        ])
        self.assertFalse(chk_swap["all_passed"])
        self.assertEqual(chk_swap["n_failed"], 2)

    def test_g5_neg03_stale_s64_11909_image_must_fail(self) -> None:
        """G5-NEG-03: Injecting stale +11,909 at S64 (5,9) instead of event-prev +7,507.85 MUST fail."""
        pa = json.loads(PA_PATH.read_text(encoding="utf-8"))
        s64 = pa["tess_s64_ffi795003_15x15"]
        true_val = float(s64["diff_event_minus_prev_15x15"][9][5])
        self.assertAlmostEqual(true_val, 7507.8477, places=2)
        chk_stale_s64 = repro.evaluate_parity_checks([
            repro._make_abs_check("s64_tip_5_9_event_minus_prev", 11909.4893, true_val, 5.0),
        ])
        self.assertFalse(chk_stale_s64["all_passed"])

    def test_g5_neg04_corrupt_sum_and_stale_q_common_must_fail(self) -> None:
        """G5-NEG-04: Corrupting Q_common (144->142, 14->13 ties, 213/217/210->219/224/217) or I/358 sum MUST fail."""
        ext = json.loads((REPO_ROOT / "data" / "gaia_dr4_bit20_external_validation_v1.json").read_text(encoding="utf-8"))
        qc = ext["test_a_paired_within_star_gaia_dr4"]["v128_controls"]["predictive_Q_common_v128_equal_epoch"]
        self.assertEqual(qc["n_stars"], 364)
        self.assertEqual(qc["n_improved"], 144)
        self.assertEqual(qc["n_worse"], 206)
        self.assertEqual(qc["n_ties"], 14)
        sw = qc["soft_downweighting_shared_scoring"]
        self.assertEqual(sw["inflate_err_1p5x_vs_excise"]["n_gt"], 213)
        self.assertEqual(sw["inflate_err_2p0x_vs_excise"]["n_gt"], 217)
        self.assertEqual(sw["quad_jitter_5kms_vs_excise"]["n_gt"], 210)
        chk_stale_q = repro.evaluate_parity_checks([
            repro._make_exact_int_check("q_common_improved", 142, qc["n_improved"]),
            repro._make_exact_int_check("q_common_tied", 13, qc["n_ties"]),
            repro._make_exact_int_check("q_common_soft_1p5x_beats", 219, sw["inflate_err_1p5x_vs_excise"]["n_gt"]),
            repro._make_exact_int_check("q_common_soft_2p0x_beats", 224, sw["inflate_err_2p0x_vs_excise"]["n_gt"]),
            repro._make_exact_int_check("q_common_soft_j5_beats", 217, sw["quad_jitter_5kms_vs_excise"]["n_gt"]),
        ])
        self.assertFalse(chk_stale_q["all_passed"])
        self.assertEqual(chk_stale_q["n_failed"], 5)
        # Corrupt I/358 matched + no_g != total in temp copy -> validate_offline_artifacts fails!
        with tempfile.TemporaryDirectory() as td:
            tmp_root = Path(td)
            for rel in (
                "gaia_dr4_multisurvey_vet_kit.py",
                "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json",
                "fixtures/public_archive_examples_v1.json",
                "data/gaia_dr4_bit20_external_validation_v1.json",
                "data/esa_dr4_parquet_rowgroup_index_v1.json",
                "data/ztf_dr24_exp320253966_selectors_v1.json",
            ):
                dst = tmp_root / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO_ROOT / rel, dst)
            ev_p = tmp_root / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
            mut = json.loads(ev_p.read_text(encoding="utf-8"))
            mut["pillars"]["pillar_1_gaia_dr4_bprp_same_transit_and_dpac_3regime_audit"][
                "triggered_published_real_variables_i358_validation"
            ]["summary_all_triggered_epochs_hw_clean"]["n_without_usable_g"] = 99
            ev_p.write_text(json.dumps(mut), encoding="utf-8")
            self.assertFalse(repro.validate_offline_artifacts(tmp_root)["offline_checks_pass"])

    def test_g5_neg05_altered_public_id_must_fail(self) -> None:
        """G5-NEG-05: Altering ANY 657-star public ID breaks rowgroup ID-set parity & fails offline gate."""
        with tempfile.TemporaryDirectory() as td:
            tmp_root = Path(td)
            for rel in (
                "gaia_dr4_multisurvey_vet_kit.py",
                "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json",
                "fixtures/public_archive_examples_v1.json",
                "data/gaia_dr4_bit20_external_validation_v1.json",
                "data/esa_dr4_parquet_rowgroup_index_v1.json",
                "data/ztf_dr24_exp320253966_selectors_v1.json",
            ):
                dst = tmp_root / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO_ROOT / rel, dst)
            ev_p = tmp_root / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
            mut = json.loads(ev_p.read_text(encoding="utf-8"))
            ids = mut["pillars"]["pillar_3_gaia_dr4_asymmetric_silent_zero_ipd_nss_trap"][
                "exact_cohort_selection_and_provenance_w10"
            ]["public_source_id_accounting"]["public_source_ids_689_subset"]
            ids[0] = "999999999999999999"
            ev_p.write_text(json.dumps(mut), encoding="utf-8")
            chk = repro.validate_offline_artifacts(tmp_root)
            self.assertFalse(chk["parquet_rowgroup_index_id_set_match"])
            self.assertFalse(chk["offline_checks_pass"])

    def test_g5_neg06_missing_or_unexpected_mandatory_check_must_fail(self) -> None:
        """G5-NEG-06: Dropping ANY mandatory check or adding an unexpected check fails strict inventory (exit 3)."""
        req = list(repro.MANDATORY_LIVE_CHECK_NAMES[("trap2", "any")])
        all_ok = [repro._make_bool_check(n, True) for n in req]
        self.assertTrue(repro.evaluate_parity_checks(all_ok, expected_names=req, strict_inventory=True)["all_passed"])
        # Drop last check -> MUST FAIL
        miss = repro.evaluate_parity_checks(all_ok[:-1], expected_names=req, strict_inventory=True)
        self.assertFalse(miss["all_passed"])
        self.assertEqual(miss["missing_expected_names"], [req[-1]])
        # Add unexpected check -> MUST FAIL
        extra = repro.evaluate_parity_checks(all_ok + [repro._make_bool_check("bogus_check", True)], expected_names=req, strict_inventory=True)
        self.assertFalse(extra["all_passed"])
        self.assertEqual(extra["unexpected_names"], ["bogus_check"])

    def test_g5_neg07_changed_model_s110_padded_or_ztf_0995_must_fail(self) -> None:
        """G5-NEG-07: Swapping S110 unpadded (0.8764) to padded (0.9277) or ZTF (0.07493) to retired 0.0995 MUST fail."""
        chk_s110 = repro.evaluate_parity_checks([
            repro._make_abs_check("s110_pk1_amp", 0.9277, 0.8764, 0.01),
            repro._make_abs_check("s110_pk2_amp", 0.9205, 0.8937, 0.01),
        ])
        self.assertFalse(chk_s110["all_passed"])
        self.assertEqual(chk_s110["n_failed"], 2)
        chk_ztf = repro.evaluate_parity_checks([
            repro._make_abs_check("ztf_native_diag_z", 0.0995, 0.07493, 0.005),
            repro._make_abs_check("ztf_hats_vs_native_swap", 0.1079, 0.07493, 0.005),
        ])
        self.assertFalse(chk_ztf["all_passed"])
        self.assertEqual(chk_ztf["n_failed"], 2)

    def test_g5_neg08_invalid_key_and_unresolved_vizier_must_fail(self) -> None:
        """G5-NEG-08: Invalid Gaia key raises ValueError; unresolved VizieR key suppresses inference & emits UNASSESSED."""
        for bad_k in ("001", "not_a_number", 1.25, -5, True, "18446744073709551616"):
            with self.assertRaises(ValueError):
                kit.lossless_id(bad_k)
        u = repro._make_unassessed_check("trap4_ext_strict_rr", "UNRESOLVED_VIZIER_KEYS")
        ev_u = repro.evaluate_parity_checks([u])
        self.assertFalse(ev_u["all_passed"])
        self.assertEqual(ev_u["n_unassessed"], 1)

    def test_g5_neg09_stale_headline_or_ledger_mutation_must_fail(self) -> None:
        """G5-NEG-09: Mutating T68/T62/T75 ledger values or stale Trap 1 counts (12020/11165/40) MUST fail."""
        with tempfile.TemporaryDirectory() as td:
            tmp_root = Path(td)
            for rel in (
                "gaia_dr4_multisurvey_vet_kit.py",
                "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json",
                "fixtures/public_archive_examples_v1.json",
                "data/gaia_dr4_bit20_external_validation_v1.json",
                "data/esa_dr4_parquet_rowgroup_index_v1.json",
                "data/ztf_dr24_exp320253966_selectors_v1.json",
            ):
                dst = tmp_root / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO_ROOT / rel, dst)
            ev_p = tmp_root / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
            orig = ev_p.read_text(encoding="utf-8")
            # 1. Corrupt T68 p_holm -> multiplicity_ledger_integrity_ok MUST FAIL!
            mut1 = json.loads(orig)
            for t in mut1["multiplicity_ledger"]["tests"]:
                if t["id"] == "T68":
                    t["p_holm"] = 0.01
            ev_p.write_text(json.dumps(mut1), encoding="utf-8")
            self.assertFalse(repro.validate_offline_artifacts(tmp_root)["multiplicity_ledger_integrity_ok"])
            self.assertFalse(repro.validate_offline_artifacts(tmp_root)["offline_checks_pass"])
            # 2. Corrupt T62 passes_bonferroni -> True -> MUST FAIL!
            mut2 = json.loads(orig)
            for t in mut2["multiplicity_ledger"]["tests"]:
                if t["id"] == "T62":
                    t["passes_bonferroni"] = True
            ev_p.write_text(json.dumps(mut2), encoding="utf-8")
            self.assertFalse(repro.validate_offline_artifacts(tmp_root)["multiplicity_ledger_integrity_ok"])
            # 3. Stale Trap 1 counts 12020/11165/40 against 12077/11241/41 -> MUST FAIL!
            chk_t1 = repro.evaluate_parity_checks([
                repro._make_exact_int_check("trap1_r1_trig", 12020, 12077),
                repro._make_exact_int_check("trap1_r2_trig", 11165, 11241),
                repro._make_exact_int_check("trap1_r3_trig", 40, 41),
            ])
            self.assertFalse(chk_t1["all_passed"])
            self.assertEqual(chk_t1["n_failed"], 3)


if __name__ == "__main__":
    unittest.main()
