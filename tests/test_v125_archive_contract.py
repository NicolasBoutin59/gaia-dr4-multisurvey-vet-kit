"""Unit tests for v1.2.5 fail-closed archive, HTTP Range, statistics, and metadata contracts."""
from __future__ import annotations

import io
import json
import math
import subprocess
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import gaia_dr4_multisurvey_vet_kit as kit  # noqa: E402
import reproduce_from_archives as repro  # noqa: E402

REPRO_SCRIPT = REPO_ROOT / "reproduce_from_archives.py"


class _FakeHTTPResp:
    def __init__(self, status: int, headers: dict[str, str], body: bytes) -> None:
        self.status = status
        self.headers = headers
        self._buf = io.BytesIO(body)

    def read(self, n: int = -1) -> bytes:
        return self._buf.read(n)


class TestV125ArchiveContracts(unittest.TestCase):
    def test_resolve_overall_status_unknown_fail_closed(self) -> None:
        self.assertEqual(repro.resolve_overall_status(["UNKNOWN_STATUS"], True), ("ERROR", 1))
        self.assertEqual(repro.resolve_overall_status(["OK", "PARTIAL_SKIP"], True), ("ERROR", 1))
        self.assertEqual(repro.resolve_overall_status([], True), ("OK", 0))

    def test_profile_full_forbids_truncated_overrides(self) -> None:
        with self.assertRaises(ValueError):
            repro.resolve_profile_params("full", 50, None, False)
        with self.assertRaises(ValueError):
            repro.resolve_profile_params("full", None, 25, False)
        p = subprocess.run(
            [
                sys.executable, "-W", "error::RuntimeWarning", str(REPRO_SCRIPT),
                "--mode", "dry-run", "--profile", "full", "--max-per-shard", "50",
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
        )
        self.assertEqual(p.returncode, 2)
        self.assertNotIn("Traceback", p.stderr)
        self.assertIn("--profile full forbids", p.stderr)

    def test_required_mask_and_missing_flags_fail_closed(self) -> None:
        with self.assertRaises(ValueError):
            repro.required_mask({"radial_velocity_status": None}, "radial_velocity_status")
        with self.assertRaises(ValueError):
            repro.required_mask({"rv_invalid_reason": True}, "rv_invalid_reason")
        self.assertEqual(repro.required_mask({"radial_velocity_status": "1048576"}, "radial_velocity_status"), 1048576)

        # Kit Trap 4 fail-closed when both ccd_status and rv_invalid_reason are absent/null
        out = kit.vet_gaia_rvs_bitmasks(
            source_id="5972624437134620416",
            rvs_epochs=[{"radial_velocity": 10.0, "rv_validity_flag": True, "radial_velocity_status": "0"}],
        )
        self.assertEqual(out["verdict"], "HOLD_MISSING_RVS_FLAGS")

        # Kit Trap 1 fail-closed when BP/RP flag word element is None
        dec_bp = kit.classify_gaia_dr4_epoch_flags(
            0, [0] * 10 + [None, 0], [0, 0], band_label="BP", regime="hardware_clean_keep_bit7"
        )
        self.assertFalse(dec_bp["pass_regime"])
        self.assertTrue(dec_bp.get("missing_flag_word"))

    def test_http_206_range_guard_strict(self) -> None:
        payload = b"0123456789"
        ok = _FakeHTTPResp(206, {"Content-Range": "bytes 10-19/100", "Content-Length": "10"}, payload)
        self.assertEqual(repro._read206(ok, 10, 19, 100), payload)

        # Reject HTTP 200 full-file response
        r200 = _FakeHTTPResp(200, {"Content-Length": "10"}, payload)
        with self.assertRaises(ValueError):
            repro._read206(r200, 10, 19, 100)

        # Reject compressed Content-Encoding
        rgz = _FakeHTTPResp(206, {"Content-Range": "bytes 10-19/100", "Content-Encoding": "gzip"}, payload)
        with self.assertRaises(ValueError):
            repro._read206(rgz, 10, 19, 100)

        # Reject mismatched Content-Range
        rbad = _FakeHTTPResp(206, {"Content-Range": "bytes 0-9/100"}, payload)
        with self.assertRaises(ValueError):
            repro._read206(rbad, 10, 19, 100)

        # Reject truncated body
        rshort = _FakeHTTPResp(206, {"Content-Range": "bytes 10-19/100"}, b"01234")
        with self.assertRaises(ValueError):
            repro._read206(rshort, 10, 19, 100)

    def test_fisher_exact_greater_p_exact_values(self) -> None:
        # Exact published Trap 4 external excess (14/286 vs 11/1,273 = 5.6650x)
        p_ext = repro.fisher_exact_greater_p(14, 286 - 14, 11, 1273 - 11)
        self.assertAlmostEqual(p_ext, 2.3306e-5, delta=1.0e-7)

        # Exact live scalar-RV cohort purity (7/9 vs 30/574)
        p_pur = repro.fisher_exact_greater_p(7, 2, 30, 544)
        self.assertAlmostEqual(p_pur, 7.7067e-8, delta=5.0e-10)

        # Exact Trap 1 full-cohort crowding (10/52 vs 423/14,766)
        p_crw = repro.fisher_exact_greater_p(10, 52 - 10, 423, 14766 - 423)
        self.assertAlmostEqual(p_crw, 2.1569e-6, delta=2.0e-8)

        # Boundary case a=0
        self.assertAlmostEqual(repro.fisher_exact_greater_p(0, 10, 5, 5), 1.0, places=6)

    def test_kepler_gamma_kms_and_unrounded_k1_fm(self) -> None:
        per, ecc, tp_tcb = 300.0, 0.45, 2800.0
        gamma_true, a_true, b_true = -22.5, 16.0, -12.0
        ts = [2000.0 + 37.0 * k for k in range(12)]
        ys = []
        for t in ts:
            phi = repro._kepler_design_row(t, per, ecc, tp_tcb)
            # True RV = gamma + A*(cos nu + e) + B*sin nu = (gamma + e*A) + A*cos nu + B*sin nu
            ys.append(gamma_true + a_true * (phi[1] + ecc) + b_true * phi[2])
        fit = repro.fit_fixed_ephemeris_keplerian_rv(ts, ys, [1.0] * 12, per, ecc, tp_tcb)
        self.assertIsNotNone(fit)
        self.assertAlmostEqual(fit["gamma_kms"], gamma_true, places=4)
        self.assertAlmostEqual(fit["intercept_kms"], gamma_true + ecc * a_true, places=4)
        self.assertAlmostEqual(fit["k1_kms_exact"], math.hypot(a_true, b_true), places=6)
        self.assertGreater(fit["fm_spec_msun_exact"], 0.0)

    def test_chrono_predictive_q_common_test_shared_cutoff(self) -> None:
        per, ecc, tp_tcb = 220.0, 0.20, 2800.0
        all_rows = []
        cln_rows = []
        for k in range(14):
            t = 2000.0 + 29.0 * k
            phi = repro._kepler_design_row(t, per, ecc, tp_tcb)
            v_true = 15.0 + 25.0 * phi[1] - 10.0 * phi[2]
            is_b20 = k in (2, 5, 9)
            err = 3.0 if is_b20 else 1.0
            noise = 40.0 if k == 2 else (0.2 if k % 2 == 0 else -0.2)
            row = (t, v_true + noise, err, 10.0)
            all_rows.append(row)
            if not is_b20:
                cln_rows.append(row)
        res = repro.chrono_predictive_q_common_test(all_rows, cln_rows, per, ecc, tp_tcb)
        self.assertIsNotNone(res)
        self.assertGreaterEqual(res["n_test_common"], 3)
        self.assertGreater(res["q_after"], 0.90)

    def test_lamost_mrs_snr_required_and_single_arm_handling(self) -> None:
        # Missing snr must be rejected
        rv_no_snr, _, _ = repro.parse_vizier_external_rv_record(
            {"_survey": "LAMOST_DR7_MRS", "RVb0": "10.0", "RVr0": "11.0", "RVbr0": "10.5"}
        )
        self.assertIsNone(rv_no_snr)
        # Single-arm blue-only row with valid snr >= 5.0 and RVbr0 passes
        rv_b_only, err_b, sv = repro.parse_vizier_external_rv_record(
            {"_survey": "LAMOST_DR7_MRS", "snr": "18.0", "RVb0": "12.3", "RVr0": "", "RVbr0": "12.3", "e_RVbr0": "0.9"}
        )
        self.assertEqual(sv, "LAMOST_DR7_MRS")
        self.assertAlmostEqual(rv_b_only, 12.3, places=4)
        self.assertAlmostEqual(err_b, 0.9, places=4)

    def test_unwise_w3_empty_annulus_guard_and_17x17_reference(self) -> None:
        tiny = [[10.0] * 5 for _ in range(5)]
        tiny_iv = [[1.0] * 5 for _ in range(5)]
        with self.assertRaises(ValueError):
            repro.compute_unwise_w3_675_envelope(tiny, tiny_iv, target_xy=(2.0, 2.0), gal_xy=(2.5, 2.5))
        ref = repro.W3_PUBLIC_REFERENCE
        self.assertEqual(ref["n_configurations"], 675)
        self.assertAlmostEqual(ref["baseline_host_flux_fraction"], 0.2619, places=4)
        self.assertAlmostEqual(ref["baseline_host_excess_stat_only_sigma"], 0.4312, places=4)
        self.assertEqual(ref["host_fraction_min_med_max"], [-0.0402, 0.1950, 0.3685])
        self.assertEqual(ref["stat_only_host_excess_sigma_min_max"], [-1.8975, 1.6243])

    def test_ztf_exact_quadrature_0p024223_and_s3_selectors_no_photometry(self) -> None:
        fx = json.loads((REPO_ROOT / "fixtures" / "public_archive_examples_v1.json").read_text(encoding="utf-8"))
        zfx = fx["examples"]["trap5_ztf_2d_spatial_plane_4004621326333259264"]
        pl = kit.calibrate_ztf_2d_spatial_plane_loo(
            target_ccd_xy_px=tuple(zfx["target_ccd_xy_px"]),
            target_delta_mag=zfx["target_delta_mag"],
            target_mag_err=zfx["target_mag_err"],
            peers_xy=zfx["same_ccd_peers_xy"],
        )
        self.assertAlmostEqual(pl["target_2d_plane_total_pred_err_mag"], 0.024223, places=5)
        self.assertAlmostEqual(pl["target_2d_plane_z_sigma"], 0.0688, places=4)

        sel_path = REPO_ROOT / "data" / "ztf_dr24_exp320253966_selectors_v1.json"
        self.assertTrue(sel_path.exists())
        sel = json.loads(sel_path.read_text(encoding="utf-8"))
        self.assertEqual(sel["target_oid"], "623205400006013")
        self.assertEqual(len(set(sel["peer_oids_18"])), 18)
        self.assertEqual(len(sel["aws_s3_hats_lc_partitions"]), 4)
        self.assertEqual(sum(len(p["row_groups"]) for p in sel["aws_s3_hats_lc_partitions"]), 6)
        # Strict selector-only hygiene: zero photometry stored in selector file
        raw_sel = sel_path.read_text(encoding="utf-8")
        self.assertNotIn("delta_mag", raw_sel)
        self.assertNotIn("medianmag", raw_sel)

    def test_null_or_empty_rvs_flags_and_leading_zero_u64(self) -> None:
        # Explicit None or empty string in rv_invalid_reason or ccd_status MUST fail closed
        for bad_ep in (
            {"radial_velocity": 10.0, "rv_validity_flag": True, "radial_velocity_status": "0", "rv_invalid_reason": None, "ccd_status": 0},
            {"radial_velocity": 10.0, "rv_validity_flag": True, "radial_velocity_status": "0", "rv_invalid_reason": "", "ccd_status": 0},
            {"radial_velocity": 10.0, "rv_validity_flag": True, "radial_velocity_status": "0", "rv_invalid_reason": 0, "ccd_status": None},
        ):
            res = kit.vet_gaia_rvs_bitmasks("5972624437134620416", [bad_ep])
            self.assertEqual(res["verdict"], "HOLD_MISSING_RVS_FLAGS")
        # Leading-zero decimal strings and explicit 0x hex strings parsed cleanly
        self.assertEqual(kit._parse_u64_strict("0010"), 10)
        self.assertEqual(kit._parse_u64_strict("010"), 10)
        self.assertEqual(kit._parse_u64_strict("0x10"), 16)

    def test_lossless_id_strict_uint64_and_predict_delta_g_overflow_safe(self) -> None:
        self.assertEqual(kit.lossless_id("18446744073709551615"), "18446744073709551615")
        for bad_id in (0, "0", 18446744073709551616, "18446744073709551616", "9" * 30):
            with self.assertRaises(ValueError):
                kit.lossless_id(bad_id)
        # Extreme brightening -800 mag must never raise OverflowError
        dg = kit.predict_delta_g_from_band(-800.0, 0.5)
        self.assertTrue(math.isfinite(dg))
        self.assertAlmostEqual(dg, -800.0 - 2.5 * math.log10(0.5), places=4)

    def test_cli_structurally_malformed_audit_json_clean_exit2_zero_tracebacks(self) -> None:
        import tempfile

        kit_script = REPO_ROOT / "gaia_dr4_multisurvey_vet_kit.py"
        malformed_payloads = [
            {"neowise": {"source_id": "1", "exposures": "abc"}},
            {"bprp": {"source_id": "1", "g_epochs": "abc", "bprp_epochs": []}},
            {"bprp": {"source_id": "1", "g_epochs": [123], "bprp_epochs": []}},
            {"rvs": {"source_id": "1", "rvs_epochs": "abc"}},
            {"asa_ipd": {"source_id": "1", "gaia_source_row": [], "asa_row": None}},
            {"ztf": {"source_id": "1", "expid": "1", "catflags": 0, "infobits": 0, "magzprms": 0.01, "delta_mag": 0.1, "mag_err": 0.01, "edge_margin_pix": 100.0, "same_ccd_peer_deltas_mag": "abc"}},
            {"neowise": "not_an_object"},
        ]
        with tempfile.TemporaryDirectory() as td:
            for idx, payload in enumerate(malformed_payloads):
                fp = Path(td) / f"bad_shape_{idx}.json"
                fp.write_text(json.dumps(payload), encoding="utf-8")
                p = subprocess.run(
                    [sys.executable, "-W", "error::RuntimeWarning", str(kit_script), "--audit-json", str(fp)],
                    cwd=str(REPO_ROOT),
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(p.returncode, 2, f"payload {idx}: rc={p.returncode}, err={p.stderr}")
                self.assertNotIn("Traceback", p.stderr, f"payload {idx} leaked traceback!")

    def test_s64_bleed_cutout_requires_west_column_alignment(self) -> None:
        prev15 = [[200.0 for _ in range(15)] for _ in range(15)]
        ev15 = [[200.0 for _ in range(15)] for _ in range(15)]
        for y in range(6, 9):
            for x in range(6, 9):
                prev15[y][x] = 1700.0
                ev15[y][x] = 1700.2
        # Put saturated spike on WRONG side (x=12, east instead of x=4..5 west)
        ev15[10][12] = 108500.0
        prev15[10][12] = 80000.0
        res_wrong = repro.analyze_tess_s64_bleed_cutout(ev15, prev15, target_xy=(7.0, 7.0))
        self.assertFalse(res_wrong["bleed_column_aligned_west_2_to_3_px"])
        self.assertFalse(res_wrong["bleed_column_culprit_confirmed"])

    def test_normalize_orbit_campbell_semi_major_axis_exact_table_a3_fm_ast(self) -> None:
        # Gaia DR4 NssTwoBodyOrbit populates Campbell semi_major_axis (mas) with null Thiele-Innes on Orbital rows!
        # Exact verification against Table A3 (DR4 5972624437134620416: P=73.575 d, a0=0.4945 mas, plx=1.902 mas -> f_M,ast ~ 0.430)
        row = {
            "source_id": "5972624437134620416",
            "solution_type": "Orbital",
            "ra": 259.1234,
            "dec": -38.5678,
            "parallax": 1.902,
            "period": 73.575,
            "eccentricity": 0.21,
            "t_periastron": 10.5,
            "semi_major_axis": 0.4945,
            "a_thiele_innes": None,
            "b_thiele_innes": None,
            "f_thiele_innes": None,
            "g_thiele_innes": None,
        }
        norm = repro._normalize_orbit(row)
        expected_fm = ((0.4945 / 1.902) ** 3) / ((73.575 / 365.2525) ** 2)
        self.assertAlmostEqual(norm["fm_ast_msun"], expected_fm, places=6)
        self.assertGreater(norm["fm_ast_msun"], 0.40)

    def test_wilcoxon_signed_rank_greater_pure_and_scipy(self) -> None:
        xs = [10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0, 26.0, 28.0]
        ys = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
        res = repro.wilcoxon_signed_rank_test(xs, ys, alternative="greater")
        self.assertEqual(res["n_pairs"], 10)
        self.assertEqual(res["n_x_gt_y"], 10)
        self.assertLess(res["p_value"], 0.005)


if __name__ == "__main__":
    unittest.main()
