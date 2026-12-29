"""Real public-archive regression tests and friendly CLI verification for gaia-dr4-multisurvey-vet-kit."""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import gaia_dr4_multisurvey_vet_kit as kit  # noqa: E402

FIXTURE_PATH = REPO_ROOT / "fixtures" / "public_archive_examples_v1.json"
KIT_SCRIPT = REPO_ROOT / "gaia_dr4_multisurvey_vet_kit.py"
REPRO_SCRIPT = REPO_ROOT / "reproduce_from_archives.py"


class TestPublicArchiveRegressions(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.fixture = json.loads(FIXTURE_PATH.read_text(encoding="utf-8"))
        cls.ex = cls.fixture["examples"]

    def test_trap1_bit6_spike_6881224360577942272_regime1_vs_regime2(self) -> None:
        row = self.ex["trap1_bprp_bit6_spike_6881224360577942272"]
        g_med = row["g_median_mag"]
        bp_med = row["band_median_mag"]
        g_epochs = [
            {"transit_id": f"1000000000000000{i}", "mjd": 57000.0 + i * 25.0, "mag": g_med, "raw_status_u64": 0}
            for i in range(5)
        ] + [
            {
                "transit_id": row["transit_id"],
                "mjd": 57200.0,
                "mag": g_med + row["delta_g_exact_tid"],
                "raw_status_u64": 0,
            }
        ]
        # Construct native ESA DR4 flag arrays matching raw phot_ccd_proc_flags[10] = 3648 (Bit 6)
        proc_flags = [0] * 12
        proc_flags[10] = row["phot_ccd_proc_flags_band"]
        bp_epochs = [
            {
                "transit_id": f"1000000000000000{i}",
                "mjd": 57000.0 + i * 25.0,
                "mag": bp_med,
                "transit_acq_flags": 0,
                "phot_ccd_proc_flags": [0] * 12,
                "xp_ccd_info_flags": [0, 0],
            }
            for i in range(5)
        ] + [
            {
                "transit_id": row["transit_id"],
                "mjd": 57200.00034,
                "mag": row["visit_mag"],
                "transit_acq_flags": 0,
                "phot_ccd_proc_flags": proc_flags,
                "xp_ccd_info_flags": [row["xp_ccd_info_flags_band"], 0],
            }
        ]

        # Regime 1 (xp_only_legacy) lets Bit 6 spike through and same-transit G flags it
        r1 = kit.vet_gaia_bprp_same_transit(
            source_id=row["source_id"],
            g_epochs=g_epochs,
            bprp_epochs=bp_epochs,
            band_label="BP",
            band_flux_fraction_of_g=row["f_band_quiescent"],
            dpac_flag_regime="xp_only_legacy",
        )
        self.assertEqual(r1["n_unflagged_spikes_rejected"], 1)
        self.assertEqual(r1["verdict"], "REJECT_PRISM_DISCORDANCE")

        # Regime 2 (hardware_clean_keep_bit7) rejects Bit 6 pre-filter spike before triggering
        r2 = kit.vet_gaia_bprp_same_transit(
            source_id=row["source_id"],
            g_epochs=g_epochs,
            bprp_epochs=bp_epochs,
            band_label="BP",
            band_flux_fraction_of_g=row["f_band_quiescent"],
            dpac_flag_regime="hardware_clean_keep_bit7",
        )
        self.assertEqual(r2["n_unflagged_spikes_rejected"], 0)
        self.assertEqual(r2["verdict"], "PASS_CONSISTENT")

    def test_trap1_regime3_spike_5278224574370673152_bit6_7_hw_clear(self) -> None:
        row = self.ex["trap1_bprp_regime3_spike_5278224574370673152"]
        # Verify raw 7680 clears 8682 = Bit 6 | Bit 7 | hardware bits
        self.assertEqual(row["phot_ccd_proc_flags_band"] & 8682, 0)
        g_med = row["g_median_mag"]
        rp_med = row["band_median_mag"]
        proc_flags = [0] * 12
        proc_flags[11] = row["phot_ccd_proc_flags_band"]
        g_epochs = [
            {"transit_id": f"2000000000000000{i}", "mjd": 57000.0 + i * 25.0, "mag": g_med, "raw_status_u64": 0}
            for i in range(5)
        ] + [
            {
                "transit_id": row["transit_id"],
                "mjd": 57200.0,
                "mag": g_med + row["delta_g_exact_tid"],
                "raw_status_u64": 0,
            }
        ]
        rp_epochs = [
            {
                "transit_id": f"2000000000000000{i}",
                "mjd": 57000.0 + i * 25.0,
                "mag": rp_med,
                "transit_acq_flags": 0,
                "phot_ccd_proc_flags": [0] * 12,
                "xp_ccd_info_flags": [0, 0],
            }
            for i in range(5)
        ] + [
            {
                "transit_id": row["transit_id"],
                "mjd": 57200.00040,
                "mag": row["visit_mag"],
                "transit_acq_flags": 0,
                "phot_ccd_proc_flags": proc_flags,
                "xp_ccd_info_flags": [0, 0],
            }
        ]
        r3 = kit.vet_gaia_bprp_same_transit(
            source_id=row["source_id"],
            g_epochs=g_epochs,
            bprp_epochs=rp_epochs,
            band_label="RP",
            bp_rp_mag=row["bp_rp"],
            dpac_flag_regime="strict_all_dpac_zero",
        )
        self.assertEqual(r3["n_unflagged_spikes_rejected"], 1)
        self.assertEqual(r3["verdict"], "REJECT_PRISM_DISCORDANCE")

    def test_trap1_i358_extreme_red_mira_4040976850223543936_rescued_by_eq1(self) -> None:
        row = self.ex["trap1_i358_rescued_mira_4040976850223543936"]
        dg_pred = kit.predict_delta_g_from_band(row["delta_band_mag"], row["f_band"])
        self.assertAlmostEqual(dg_pred, row["dg_pred_eq1"], places=3)
        # Multi-epoch Mira pulsation (n_near = 2): fixed threshold falsely vetoes Branch (b);
        # color-aware Eq. (1) with f_BP = 0.00636 rescues it cleanly!
        proc_bit7 = [0] * 12
        proc_bit7[10] = 128
        g_epochs = [
            {"transit_id": f"3000000000000000{i}", "mjd": 57000.0 + i * 30.0, "mag": 14.0, "raw_status_u64": 0}
            for i in range(6)
        ] + [
            {"transit_id": row["transit_id"], "mjd": 57200.0, "mag": 14.0 + row["delta_g_exact_tid"], "raw_status_u64": 0},
            {"transit_id": "30000000000000099", "mjd": 57200.074, "mag": 14.0, "raw_status_u64": 0},
        ]
        bp_epochs = [
            {
                "transit_id": f"3000000000000000{i}",
                "mjd": 57000.0 + i * 30.0,
                "mag": 19.5,
                "transit_acq_flags": 0,
                "phot_ccd_proc_flags": [0] * 12,
                "xp_ccd_info_flags": [0, 0],
            }
            for i in range(6)
        ] + [
            {
                "transit_id": row["transit_id"],
                "mjd": 57200.00035,
                "mag": 19.5 + row["delta_band_mag"],
                "transit_acq_flags": 0,
                "phot_ccd_proc_flags": proc_bit7,
                "xp_ccd_info_flags": [0, 0],
            },
            {
                "transit_id": "30000000000000099",
                "mjd": 57200.07435,
                "mag": 18.4,
                "transit_acq_flags": 0,
                "phot_ccd_proc_flags": [0] * 12,
                "xp_ccd_info_flags": [0, 0],
            },
        ]
        res_fixed = kit.vet_gaia_bprp_same_transit(
            source_id=row["source_id"],
            g_epochs=g_epochs,
            bprp_epochs=bp_epochs,
            band_label="BP",
            dpac_flag_regime="hardware_clean_keep_bit7",
        )
        self.assertEqual(res_fixed["verdict"], "REJECT_PRISM_DISCORDANCE")

        res = kit.vet_gaia_bprp_same_transit(
            source_id=row["source_id"],
            g_epochs=g_epochs,
            bprp_epochs=bp_epochs,
            band_label="BP",
            band_flux_fraction_of_g=row["f_band"],
            dpac_flag_regime="hardware_clean_keep_bit7",
        )
        self.assertEqual(res["n_unflagged_spikes_rejected"], 0)
        self.assertEqual(res["verdict"], "PASS_CONSISTENT")

    def test_trap2_tess_s110_pointing_and_s64_bleed_column(self) -> None:
        s110 = self.ex["trap2_tess_s110_pointing_dip_2915587528976642560"]
        r_s110 = kit.vet_tess_shared_shutter_and_wings(
            source_id=s110["source_id"],
            target_ra_deg=s110["target_ra_deg"],
            target_dec_deg=s110["target_dec_deg"],
            target_g_mag=s110["target_g_mag"],
            event_flux_eps=s110["event_flux_eps"],
            baseline_flux_eps=s110["baseline_flux_eps"],
            quality_flag=s110["quality_flag"],
            event_ffi_file=s110["event_ffi_file"],
            wcs_shift_pix=s110["wcs_shift_pix"],
            same_ffi_controls=s110["same_ffi_controls"],
        )
        self.assertEqual(r_s110["verdict"], "REJECT_INSTRUMENTAL_OR_OFFTARGET")
        self.assertTrue(any("WCS_POINTING_SHIFT" in f for f in r_s110["flags"]))
        self.assertTrue(any("SAME_FFI_COMMON_MODE" in f for f in r_s110["flags"]))

        s64 = self.ex["trap2_tess_s64_bleed_column_5233834472477656960"]
        r_s64 = kit.vet_tess_shared_shutter_and_wings(
            source_id=s64["source_id"],
            target_ra_deg=s64["target_ra_deg"],
            target_dec_deg=s64["target_dec_deg"],
            target_g_mag=s64["target_g_mag"],
            event_flux_eps=s64["event_flux_eps"],
            event_flux_err_eps=s64["event_flux_err_eps"],
            baseline_flux_eps=s64["baseline_flux_eps"],
            quality_flag=s64["quality_flag"],
            event_ffi_file=s64["event_ffi_file"],
        )
        self.assertEqual(r_s64["verdict"], "REJECT_INSTRUMENTAL_OR_OFFTARGET")
        self.assertTrue(any("NEGATIVE" in f and "SKY_SUBTRACTED_FLUX" in f for f in r_s64["flags"]))

    def test_trap3_silent_zero_asa_join_5948737826222192384(self) -> None:
        row = self.ex["trap3_asa_silent_zero_ipd_5948737826222192384"]
        r_no_asa = kit.vet_gaia_nss_ipd_asa_join(
            source_id=row["source_id"],
            gaia_source_row=row["gaia_source_row"],
            asa_row=None,
        )
        self.assertEqual(r_no_asa["verdict"], "HOLD_ASA_JOIN_REQUIRED")
        self.assertTrue(r_no_asa["nss_superseded_silent_zero_signature"])

        r_joined = kit.vet_gaia_nss_ipd_asa_join(
            source_id=row["source_id"],
            gaia_source_row=row["gaia_source_row"],
            asa_row=row["asa_row"],
        )
        self.assertEqual(r_joined["verdict"], "FLAG_ASA_IPD_EXCEEDED")
        self.assertTrue(r_joined["silent_zero_trap_caught"])
        self.assertIn("SILENT_ZERO_GAIA_SOURCE_MULTIPK_RECOVERED_IN_ASA", r_joined["flags"])

    def test_trap4_rvs_joint_bit20_and_composite_invalid_masks(self) -> None:
        r5972 = self.ex["trap4_rvs_joint_bit20_valid_5972624437134620416"]
        out_5972 = kit.vet_gaia_rvs_bitmasks(
            source_id=r5972["source_id"],
            rvs_epochs=r5972["rvs_epochs"],
        )
        self.assertEqual(out_5972["bit20_three_mask_audit"]["epoch_bit20_valid_finite_inv0_count"], 14)
        self.assertEqual(out_5972["verdict"], "FLAG_BIT20_AMBIGUOUS_OR_INVALID")

        r5339 = self.ex["trap4_rvs_composite_invalid_masks_5339407689228145920"]
        out_5339 = kit.vet_gaia_rvs_bitmasks(
            source_id=r5339["source_id"],
            rvs_epochs=r5339["rvs_epochs_sample"],
        )
        self.assertEqual(out_5339["bit20_three_mask_audit"]["epoch_rv_invalid_bit11_bitwise_count"], 3)
        self.assertEqual(out_5339["bit20_three_mask_audit"]["epoch_rv_invalid_any_nonzero_count"], 5)
        self.assertEqual(out_5339["bit54_coupling_audit"]["n_bit54_corrected_rows"], 5)
        self.assertEqual(out_5339["verdict"], "FLAG_BIT20_AMBIGUOUS_OR_INVALID")

    def test_trap5_ztf_2d_spatial_plane_exact_18_peers_and_unwise_neowise(self) -> None:
        ztf = self.ex["trap5_ztf_2d_spatial_plane_4004621326333259264"]
        res = kit.vet_ztf_dr24_event(
            source_id=ztf["source_id"],
            expid=ztf["expid"],
            catflags=ztf["catflags"],
            infobits=ztf["infobits"],
            magzprms=ztf["magzprms"],
            delta_mag=ztf["target_delta_mag"],
            mag_err=ztf["target_mag_err"],
            edge_margin_pix=ztf["edge_margin_pix"],
            same_ccd_peer_deltas_mag=[p["delta_mag"] for p in ztf["same_ccd_peers_xy"]],
            target_ccd_xy_px=tuple(ztf["target_ccd_xy_px"]),
            same_ccd_peers_xy=ztf["same_ccd_peers_xy"],
        )
        self.assertEqual(res["verdict"], "REJECT_ZTF_ARTIFACT_OR_UNCONFIRMED")
        plane = res["spatial_2d_plane_loo"]
        self.assertIsNotNone(plane)
        self.assertAlmostEqual(plane["in_sample_r_squared"], ztf["expected_in_sample_r2"], places=3)
        self.assertAlmostEqual(plane["loo_cv_r_squared"], ztf["expected_loo_r2"], places=3)
        self.assertLess(abs(plane["target_2d_plane_z_sigma"]), 0.2)

        w3 = self.ex["trap5_unwise_w3_envelope_5738295836120508800"]
        self.assertEqual(w3["grid_n_configs"], 675)
        self.assertLessEqual(w3["grid_stat_sigma_min_max"][1], 1.50)
        nw = kit.vet_neowise_exposures(w3["source_id"], w3["neowise_sample_exposures"])
        self.assertEqual(nw["n_clean"], 2)
        self.assertEqual(nw["n_rejected"], 2)

    def test_cli_friendly_errors_and_audit_json_smoke_subprocess(self) -> None:
        # 1. Missing file -> clean exit code 2, ZERO Traceback
        p_miss = subprocess.run(
            [sys.executable, "-W", "error::RuntimeWarning", str(KIT_SCRIPT), "--audit-json", "does_not_exist_9999.json"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
        )
        self.assertEqual(p_miss.returncode, 2)
        self.assertNotIn("Traceback", p_miss.stderr)
        self.assertIn("not found", p_miss.stderr.lower())

        # 2. Malformed JSON -> clean exit code 2, ZERO Traceback
        with tempfile.TemporaryDirectory() as td:
            bad = Path(td) / "malformed.json"
            bad.write_text("{broken: json", encoding="utf-8")
            p_bad = subprocess.run(
                [sys.executable, "-W", "error::RuntimeWarning", str(KIT_SCRIPT), "--audit-json", str(bad)],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_bad.returncode, 2)
            self.assertNotIn("Traceback", p_bad.stderr)
            self.assertIn("invalid json", p_bad.stderr.lower())

            # 3. Valid real-data CLI audit payload -> clean exit code 0 + JSON output
            good = Path(td) / "valid_asa.json"
            row3 = self.ex["trap3_asa_silent_zero_ipd_5948737826222192384"]
            good.write_text(
                json.dumps(
                    {
                        "asa_ipd": {
                            "source_id": row3["source_id"],
                            "gaia_source_row": row3["gaia_source_row"],
                            "asa_row": row3["asa_row"],
                        }
                    }
                ),
                encoding="utf-8",
            )
            p_ok = subprocess.run(
                [sys.executable, "-W", "error::RuntimeWarning", str(KIT_SCRIPT), "--audit-json", str(good)],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_ok.returncode, 0, p_ok.stderr)
            out = json.loads(p_ok.stdout)
            self.assertEqual(out["results"]["asa_ipd"]["verdict"], "FLAG_ASA_IPD_EXCEEDED")

    def test_reproduce_from_archives_dry_run_offline(self) -> None:
        p = subprocess.run(
            [sys.executable, "-W", "error::RuntimeWarning", str(REPRO_SCRIPT), "--dry-run"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
        )
        self.assertEqual(p.returncode, 0, p.stderr)
        rep = json.loads(p.stdout)
        self.assertEqual(rep["mode"], "dry-run")
        self.assertTrue(rep["offline_validation"]["offline_checks_pass"])
        self.assertEqual(len(rep["selected_traps"]), 5)


if __name__ == "__main__":
    unittest.main()
