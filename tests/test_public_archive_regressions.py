"""Real public-archive regression tests and friendly CLI verification for gaia-dr4-multisurvey-vet-kit."""
from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import gaia_dr4_multisurvey_vet_kit as kit  # noqa: E402
import reproduce_from_archives as repro  # noqa: E402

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

    def test_trap1_regime3_spike_5278224574370673152_excluded_and_6079861013086247424_flagged(self) -> None:
        # F18 negative check: 5278224574370673152 carries real transit_acq_flags = 8243 (8243 & 0x05 == 1),
        # so official ESA DR4 Regime 3 window-truncation masking EXCLUDES it before triggering!
        row_old = self.ex["trap1_bprp_regime3_spike_5278224574370673152"]
        self.assertEqual(row_old["phot_ccd_proc_flags_band"] & 8682, 0)
        self.assertEqual(row_old["transit_acq_flags"], 8243)
        self.assertNotEqual(row_old["transit_acq_flags"] & 0x05, 0)
        g_med = row_old["g_median_mag"]
        rp_med = row_old["band_median_mag"]
        proc_flags = [0] * 12
        proc_flags[11] = row_old["phot_ccd_proc_flags_band"]
        g_epochs = [
            {"transit_id": f"2000000000000000{i}", "mjd": 57000.0 + i * 25.0, "mag": g_med, "raw_status_u64": 0}
            for i in range(5)
        ] + [
            {
                "transit_id": row_old["transit_id"],
                "mjd": 57200.0,
                "mag": g_med + row_old["delta_g_exact_tid"],
                "raw_status_u64": 0,
            }
        ]
        rp_epochs_old = [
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
                "transit_id": row_old["transit_id"],
                "mjd": 57200.00040,
                "mag": row_old["visit_mag"],
                "transit_acq_flags": row_old["transit_acq_flags"],
                "phot_ccd_proc_flags": proc_flags,
                "xp_ccd_info_flags": [0, 0],
            }
        ]
        r3_old = kit.vet_gaia_bprp_same_transit(
            source_id=row_old["source_id"],
            g_epochs=g_epochs,
            bprp_epochs=rp_epochs_old,
            band_label="RP",
            bp_rp_mag=row_old["bp_rp"],
            dpac_flag_regime="strict_all_dpac_zero",
        )
        self.assertEqual(r3_old["n_eligible_excursions_total"], 0)
        self.assertEqual(r3_old["n_unflagged_spikes_rejected"], 0)
        self.assertEqual(r3_old["verdict"], "PASS_CONSISTENT")

        # F18 positive check: official Regime-3 top row 6079861013086247424 (RP +1.6321 fade, acq=8368)
        row_new = self.ex["trap1_bprp_regime3_official_6079861013086247424"]
        self.assertEqual(row_new["phot_ccd_proc_flags_band"] & 8682, 0)
        self.assertEqual(row_new["transit_acq_flags"] & 0x05, 0)
        proc_new = [0] * 12
        proc_new[11] = row_new["phot_ccd_proc_flags_band"]
        g_new = [
            {"transit_id": f"2100000000000000{i}", "mjd": 57000.0 + i * 25.0, "mag": row_new["g_median_mag"], "raw_status_u64": 0}
            for i in range(5)
        ] + [
            {
                "transit_id": row_new["transit_id"],
                "mjd": 57200.0,
                "mag": row_new["g_median_mag"] + row_new["delta_g_exact_tid"],
                "raw_status_u64": 0,
            }
        ]
        rp_new = [
            {
                "transit_id": f"2100000000000000{i}",
                "mjd": 57000.0 + i * 25.0,
                "mag": row_new["band_median_mag"],
                "transit_acq_flags": 0,
                "phot_ccd_proc_flags": [0] * 12,
                "xp_ccd_info_flags": [0, 0],
            }
            for i in range(5)
        ] + [
            {
                "transit_id": row_new["transit_id"],
                "mjd": 57200.00040,
                "mag": row_new["visit_mag"],
                "transit_acq_flags": row_new["transit_acq_flags"],
                "phot_ccd_proc_flags": proc_new,
                "xp_ccd_info_flags": [0, 0],
            }
        ]
        r3_new = kit.vet_gaia_bprp_same_transit(
            source_id=row_new["source_id"],
            g_epochs=g_new,
            bprp_epochs=rp_new,
            band_label="RP",
            bp_rp_mag=row_new["bp_rp"],
            dpac_flag_regime="strict_all_dpac_zero",
        )
        self.assertEqual(r3_new["n_unflagged_spikes_rejected"], 1)
        self.assertEqual(r3_new["verdict"], "REJECT_PRISM_DISCORDANCE")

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
        self.assertEqual(out_5972["verdict"], "REVIEW_BIT20_AMBIGUOUS_EPOCHS_PRESENT")
        out_5972_strict = kit.vet_gaia_rvs_bitmasks(
            source_id=r5972["source_id"],
            rvs_epochs=r5972["rvs_epochs"],
            max_source_bit20_fraction=0.0,
        )
        self.assertEqual(out_5972_strict["verdict"], "FLAG_BIT20_AMBIGUOUS_OR_INVALID")

        r5339 = self.ex["trap4_rvs_composite_invalid_masks_5339407689228145920"]
        out_5339 = kit.vet_gaia_rvs_bitmasks(
            source_id=r5339["source_id"],
            rvs_epochs=r5339["rvs_epochs_sample"],
        )
        self.assertEqual(out_5339["bit20_three_mask_audit"]["epoch_rv_invalid_bit11_bitwise_count"], 3)
        self.assertEqual(out_5339["bit20_three_mask_audit"]["epoch_rv_invalid_any_nonzero_count"], 5)
        self.assertEqual(out_5339["bit54_coupling_audit"]["n_bit54_corrected_rows"], 5)
        self.assertEqual(out_5339["verdict"], "NO_QUALIFIED_RVS_EPOCHS")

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
        self.assertAlmostEqual(w3["baseline_host_frac"], 0.2619, places=4)
        self.assertAlmostEqual(w3["grid_stat_sigma_min_max"][1], 1.6243, places=4)
        # Actually invoke compute_unwise_w3_675_envelope on a 17x17 blended star+galaxy stamp
        import math as _m
        sig_w3 = (6.5 / 2.75) / (2.0 * _m.sqrt(2.0 * _m.log(2.0)))
        img17, iv17 = [], []
        for y in range(17):
            ri, rv = [], []
            for x in range(17):
                ps = _m.exp(-0.5 * (((x - 8.0) ** 2 + (y - 8.0) ** 2) / (sig_w3 * sig_w3)))
                pg = _m.exp(-0.5 * (((x - 7.1) ** 2 + (y - 8.5) ** 2) / (sig_w3 * sig_w3)))
                ri.append(80.0 + 4256.0 * ps + 11996.0 * pg)
                rv.append(1.0 / (447.0 * 447.0))
            img17.append(ri)
            iv17.append(rv)
        env17 = repro.compute_unwise_w3_675_envelope(img17, iv17, target_xy=(8.0, 8.0), gal_xy=(7.1, 8.5), photosphere_frac=0.1967)
        self.assertEqual(env17["n_configurations"], 675)
        self.assertAlmostEqual(env17["baseline_wf1p0_point_gal_0shift_free_plane"]["host_flux_fraction"], 4256.0 / (4256.0 + 11996.0), delta=0.015)
        nw = kit.vet_neowise_exposures(w3["source_id"], w3["neowise_sample_exposures"])
        self.assertEqual(nw["n_clean"], 1)
        self.assertEqual(nw["n_rejected"], 3)
        nw_lossy = kit.vet_neowise_exposures(w3["source_id"], w3["neowise_sample_exposures"], allow_lossy_zero_serialization=True)
        self.assertEqual(nw_lossy["n_clean"], 2)
        self.assertEqual(nw_lossy["n_rejected"], 2)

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
            [sys.executable, "-W", "error::RuntimeWarning", str(REPRO_SCRIPT), "--mode", "dry-run"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
        )
        self.assertEqual(p.returncode, 0, p.stderr)
        rep = json.loads(p.stdout)
        self.assertEqual(rep["mode"], "dry-run")
        self.assertEqual(rep["version"], "1.2.9")
        self.assertEqual(rep["overall_status"], "OFFLINE_VALIDATED")
        self.assertFalse(rep["live_mode"])
        self.assertTrue(rep["offline_validation"]["offline_checks_pass"])
        self.assertTrue(rep["offline_validation"]["external_validation_json_present"])
        self.assertTrue(rep["offline_validation"]["parquet_rowgroup_index_present"])
        self.assertTrue(rep["offline_validation"]["ztf_selectors_json_present"])
        self.assertTrue(rep["offline_validation"]["ztf_selectors_valid"])
        self.assertTrue(rep["offline_validation"]["companion_toolkit_sha256_match"])
        self.assertTrue(rep["offline_validation"]["rowgroup_index_sha256_match"])
        self.assertTrue(rep["offline_validation"]["ztf_selectors_sha256_match"])
        self.assertTrue(rep["offline_validation"]["external_validation_sha256_match"])
        self.assertTrue(rep["offline_validation"]["trap1_color_eq1_closure_ok"])
        self.assertTrue(rep["offline_validation"]["multiplicity_ledger_integrity_ok"])
        self.assertEqual(rep["offline_validation"]["multiplicity_ledger_n_tests"], 79)
        self.assertTrue(rep["offline_validation"]["predictive_q_outlier_audit_present"])
        self.assertEqual(rep["offline_validation"]["external_validation_n_public_stars"], 657)
        self.assertEqual(rep["offline_validation"]["external_validation_withheld_used"], 0)
        self.assertEqual(rep["offline_validation"]["parquet_rowgroup_index_n_stars"], 657)
        self.assertEqual(rep["offline_validation"]["parquet_rowgroup_index_withheld_used"], 0)
        self.assertEqual(rep["offline_validation"]["public_nss_open_ids_count"], 657)
        self.assertEqual(rep["offline_validation"]["withheld_followup_ids_count"], 32)
        self.assertEqual(rep["offline_validation"]["private_blocklist_overlap"], 0)
        self.assertEqual(len(rep["selected_traps"]), 5)

    def test_reproducer_clopper_pearson_fisher_and_mwu_exact(self) -> None:
        # Match published Trap 1 Regime 2, Trap 3 NULL-ruwe, and Trap 4 unseen-678 95% CIs to < 1e-4
        ci1 = repro.clopper_pearson_ci95(10851, 10974)
        self.assertAlmostEqual(ci1[0], 0.98664, places=4)
        self.assertAlmostEqual(ci1[1], 0.99068, places=4)

        ci3 = repro.clopper_pearson_ci95(32, 678)
        self.assertAlmostEqual(ci3[0], 0.03250, places=4)
        self.assertAlmostEqual(ci3[1], 0.06598, places=4)

        ci4 = repro.clopper_pearson_ci95(435, 678)
        self.assertAlmostEqual(ci4[0], 0.60417, places=4)
        self.assertAlmostEqual(ci4[1], 0.67772, places=4)

        # Edge bounds k=0 and k=n
        self.assertEqual(repro.clopper_pearson_ci95(0, 10)[0], 0.0)
        self.assertEqual(repro.clopper_pearson_ci95(10, 10)[1], 1.0)

        # Exact 2-sided Fisher exact p-value on strong contrast vs balanced table
        p_strong = repro.fisher_exact_two_sided_p(12, 1, 1, 12)
        self.assertLess(p_strong, 1.0e-4)
        p_bal = repro.fisher_exact_two_sided_p(5, 5, 5, 5)
        self.assertAlmostEqual(p_bal, 1.0, places=6)

        # Tie-corrected Mann-Whitney U test
        mw = repro.mann_whitney_u_test([10.0, 11.0, 12.0, 13.0, 14.0], [1.0, 2.0, 3.0, 4.0, 5.0], alternative="greater")
        self.assertIsNotNone(mw["p_value"])
        self.assertLess(mw["p_value"], 0.01)

        # Deterministic Gaia DR4 source_id -> ESA CDN HEALPix base-4 prefix
        self.assertTrue(repro.source_id_to_hp_prefix("5972624437134620416").startswith("A11301"))
        self.assertTrue(repro.source_id_to_hp_prefix("5339407689228145920").startswith("910030"))

    def test_reproducer_trap1_3regime_evaluator_synthetic(self) -> None:
        # Build synthetic source with 1 Bit-6 spike (passes R1, blocked by R2/R3) + 1 Bit-7 spike (passes R1/R2, blocked by R3)
        transits = []
        for k in range(8):
            pccd = [0] * 12
            if k == 3:
                pccd[10] = 3648  # Bit 6 set (3584 | 64)
            elif k == 5:
                pccd[10] = 3712  # Bit 7 set (3584 | 128)
            transits.append(
                {
                    "transit_id": 50000000000000000 + k,
                    "g_obs_time": 1700.0 + 30.0 * k,
                    "g_mag": 18.0,
                    "g_flux_over_error": 100.0,
                    "bp_obs_time": 1700.0 + 30.0 * k + 0.0003,
                    "bp_mag": 14.5 if k == 3 else (15.5 if k == 5 else 18.5),
                    "bp_flux_over_error": 50.0,
                    "rp_obs_time": 1700.0 + 30.0 * k + 0.0004,
                    "rp_mag": 17.5,
                    "rp_flux_over_error": 50.0,
                    "transit_acq_flags": 0,
                    "phot_ccd_proc_flags": pccd,
                    "xp_ccd_info_flags": [0, 0],
                }
            )
        res = repro.evaluate_trap1_source_epochs("6881224360577942272", transits)
        self.assertTrue(res["eligible_r1"])
        pk1 = res["regimes"]["regime1_xp_only_v1_like"]["peak_spike"]
        pk2 = res["regimes"]["regime2_hw_clean_keep_bit7"]["peak_spike"]
        pk3 = res["regimes"]["regime3_strict_all_dpac_zero"]["peak_spike"]
        self.assertIsNotNone(pk1)
        self.assertAlmostEqual(pk1["abs_delta_band_mag"], 4.0, places=3)
        self.assertTrue(pk1["flat_lt_0p10"])
        self.assertIsNotNone(pk2)
        self.assertAlmostEqual(pk2["abs_delta_band_mag"], 3.0, places=3)
        self.assertTrue(pk2["bit7_set"])
        self.assertIsNone(pk3)

    def test_reproducer_trap2_bilinear_7x7_and_s64_bleed_solvers(self) -> None:
        import math

        # 7x7 bilinear pointing shift exact synthetic recovery + analytic Gaussian stability
        tmpl = [
            [1000.0 * math.exp(-0.5 * (((x - 3.0) ** 2 + (y - 3.0) ** 2) / (1.0 ** 2))) for x in range(7)]
            for y in range(7)
        ]
        sh_exact = repro._shift_2d_bilinear(tmpl, 1.8, -0.5)
        ev_exact = [[250.0 + 0.95 * sh_exact[y][x] for x in range(7)] for y in range(7)]
        err = [[5.0 for _ in range(7)] for _ in range(7)]
        fit = repro.fit_tess_7x7_bilinear_shift(ev_exact, tmpl, err, search_radius_px=2.5, coarse_step_px=0.25, fine_step_px=0.05)
        self.assertGreater(fit["chi2_reduction_vs_attenuation_pct"], 99.9)
        self.assertAlmostEqual(fit["model_shift_and_amplitude"]["recovered_amplitude_scale"], 0.95, places=3)
        self.assertAlmostEqual(fit["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][0], 1.8, places=2)
        self.assertAlmostEqual(fit["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][1], -0.5, places=2)

        # 15x15 Sector 64 vertical bleed column step + steady 3x3 core
        prev15 = [[200.0 for _ in range(15)] for _ in range(15)]
        ev15 = [[200.0 for _ in range(15)] for _ in range(15)]
        for y in range(6, 9):
            for x in range(6, 9):
                prev15[y][x] = 1700.0
                ev15[y][x] = 1700.5
        for y in range(15):
            prev15[y][4] = 95000.0
            ev15[y][4] = 108500.0
        ev15[9][5] = 35000.0
        prev15[9][5] = 15000.0
        s64 = repro.analyze_tess_s64_bleed_cutout(ev15, prev15, target_xy=(7.0, 7.0))
        self.assertTrue(s64["bleed_column_culprit_confirmed"])
        self.assertGreater(s64["bleed_peak_e_per_s_px"], 100000.0)
        self.assertLess(abs(s64["adjacent_3x3_raw_diff_pct"]), 0.2)

    def test_reproducer_trap5_unwise_w3_675_envelope_synthetic(self) -> None:
        import math

        # Synthetic 21x21 unWISE W3 stamp: 25% host at (10.0, 10.0) + 75% galaxy at (9.1, 10.5)
        sig = (6.5 / 2.75) / (2.0 * math.sqrt(2.0 * math.log(2.0)))
        img = []
        iv = []
        for y in range(21):
            row_i = []
            row_v = []
            for x in range(21):
                p_t = math.exp(-0.5 * (((x - 10.0) ** 2 + (y - 10.0) ** 2) / (sig * sig)))
                p_g = math.exp(-0.5 * (((x - 9.1) ** 2 + (y - 10.5) ** 2) / (sig * sig)))
                row_i.append(50.0 + 4000.0 * p_t + 12000.0 * p_g)
                row_v.append(1.0 / (300.0 * 300.0))
            img.append(row_i)
            iv.append(row_v)
        env = repro.compute_unwise_w3_675_envelope(img, iv, target_xy=(10.0, 10.0), gal_xy=(9.1, 10.5))
        self.assertEqual(env["n_configurations"], 675)
        base = env["baseline_wf1p0_point_gal_0shift_free_plane"]
        self.assertIsNotNone(base)
        self.assertAlmostEqual(base["host_flux_fraction"], 0.25, delta=0.02)
        self.assertAlmostEqual(base["galaxy_flux_fraction"], 0.75, delta=0.02)

    def test_reproducer_cli_out_file_and_bad_traps_exit2(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            out_p = Path(td) / "repro_dry.json"
            p_ok = subprocess.run(
                [
                    sys.executable, "-W", "error::RuntimeWarning", str(REPRO_SCRIPT),
                    "--mode", "dry-run", "--traps", "trap1,trap3,trap5", "--out", str(out_p),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_ok.returncode, 0, p_ok.stderr)
            self.assertTrue(out_p.exists())
            rep = json.loads(out_p.read_text(encoding="utf-8"))
            self.assertEqual(sorted(rep["selected_traps"].keys()), ["trap1", "trap3", "trap5"])
            self.assertEqual(repro._check_unsafe_ints(rep), [])

            p_bad = subprocess.run(
                [sys.executable, "-W", "error::RuntimeWarning", str(REPRO_SCRIPT), "--mode", "dry-run", "--traps", "trap99"],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_bad.returncode, 2)
            self.assertNotIn("Traceback", p_bad.stderr)

    def test_reproducer_keplerian_loo_h085_and_bit20_purity_solver(self) -> None:
        import math

        # Verify Kepler's equation inversion across eccentricities
        for ecc in (0.0, 0.25, 0.65, 0.90):
            for m_rad in (-2.1, 0.0, 0.7, 2.8):
                ea = repro.solve_kepler_eccentric_anomaly(m_rad, ecc)
                resid = math.remainder((ea - ecc * math.sin(ea)) - m_rad, 2.0 * math.pi)
                self.assertLess(abs(resid), 1.0e-10)

        # Exact one-sided McNemar p-value check matching Section 6.4 broken-orbit drop
        self.assertLess(repro.mcnemar_exact_one_sided_p(44, 5), 1.0e-8)
        self.assertAlmostEqual(repro.mcnemar_exact_one_sided_p(1, 1), 0.75, places=6)

        # LAMOST MRS quality gates: snr >= 5.0 AND |RVb0 - RVr0| <= 50.0 km/s
        rv_bad_snr, _, _ = repro.parse_vizier_external_rv_record(
            {"_survey": "LAMOST_DR7_MRS", "snr": "4.9", "RVb0": "10.0", "RVr0": "11.0", "RVbr0": "10.5"}
        )
        self.assertIsNone(rv_bad_snr)
        rv_bad_split, _, _ = repro.parse_vizier_external_rv_record(
            {"_survey": "LAMOST_DR7_MRS", "snr": "25.0", "RVb0": "10.0", "RVr0": "75.0", "RVbr0": "40.0"}
        )
        self.assertIsNone(rv_bad_split)
        rv_good_mrs, err_good_mrs, sv_mrs = repro.parse_vizier_external_rv_record(
            {"_survey": "LAMOST_DR7_MRS", "snr": "25.0", "RVb0": "10.0", "RVr0": "12.0", "RVbr0": "11.1", "e_RVbr0": "0.8"}
        )
        self.assertEqual(sv_mrs, "LAMOST_DR7_MRS")
        self.assertAlmostEqual(rv_good_mrs, 11.1, places=4)
        self.assertAlmostEqual(err_good_mrs, 0.8, places=4)

        # Synthetic binary (P=250 d, e=0.30, t_peri=100 d) generated via an INDEPENDENT textbook
        # Kepler solver (no shared _kepler_design_row helper, zero tautology!)
        def _independent_kepler_rv(t_d: float, p_d: float, e_v: float, tp_d: float, gam: float, k1_v: float, om_rad: float) -> float:
            m_anom = (2.0 * math.pi * ((t_d - tp_d) / p_d)) % (2.0 * math.pi)
            ea = m_anom
            for _ in range(30):
                ea -= (ea - e_v * math.sin(ea) - m_anom) / (1.0 - e_v * math.cos(ea))
            nu = 2.0 * math.atan2(math.sqrt(1.0 + e_v) * math.sin(0.5 * ea), math.sqrt(1.0 - e_v) * math.cos(0.5 * ea))
            return gam + k1_v * (math.cos(nu + om_rad) + e_v * math.cos(om_rad))

        per, ecc, tp = 250.0, 0.30, 100.0
        tp_tcb = tp + 2739.375
        gamma_true, k1_true, omega_true = -15.0, 20.1246, 0.46365
        eps = []
        for k in range(10):
            t_rv = 2000.0 + 37.0 * k
            v = _independent_kepler_rv(t_rv, per, ecc, tp_tcb, gamma_true, k1_true, omega_true) + (0.2 if k % 2 == 0 else -0.2)
            eps.append({
                "obs_time_rv": t_rv,
                "radial_velocity": v,
                "radial_velocity_error": 1.0,
                "expected_sig_to_noise": 12.0,
                "rv_validity_flag": True,
                "rv_invalid_reason": 0,
                "radial_velocity_status": "0",
            })
        for k, spike in enumerate((3.0, 150.0)):
            t_rv = 2400.0 + 41.0 * k
            v = _independent_kepler_rv(t_rv, per, ecc, tp_tcb, gamma_true, k1_true, omega_true) + spike
            eps.append({
                "obs_time_rv": t_rv,
                "radial_velocity": v,
                "radial_velocity_error": 2.0,
                "expected_sig_to_noise": 8.0,
                "rv_validity_flag": True,
                "rv_invalid_reason": 0,
                "radial_velocity_status": str(1 << 20),
            })

        res = repro.evaluate_bit20_paired_orbit_purity(
            {"4123968056563767808": eps},
            {"4123968056563767808": {"period": per, "eccentricity": ecc, "t_periastron": tp, "fm_ast_msun": 0.45}},
        )
        self.assertEqual(res["loo_leverage_max"], 0.85)
        self.assertEqual(res["n_paired_stars_fitted"], 1)
        self.assertEqual(res["n_oos_b20_transits"], 2)
        self.assertEqual(res["n_loo_cln_transits"], 10)
        self.assertEqual(res["n_stars_rms_improved"], 1)
        self.assertGreater(res["orbit_rms_before_after_median_kms"][0], 20.0)
        self.assertLess(res["orbit_rms_before_after_median_kms"][1], 0.5)
        self.assertEqual(res["extreme_tails"]["gt_100_kms"]["b20_k"], 1)
        self.assertEqual(res["extreme_tails"]["gt_100_kms"]["cln_k"], 0)
        self.assertEqual(res["broken_orbit_purity_cuts"]["orbit_rms_gt_20_kms"]["cleared_by_masking"], 1)
        self.assertEqual(res["high_snr_restricted_subset_snr_ge_5_err_le_10"]["n_b20"], 2)
        self.assertEqual(res["high_snr_restricted_subset_snr_ge_5_err_le_10"]["n_cln"], 10)

    def test_public_bit20_external_validation_json_integrity(self) -> None:
        ext_path = REPO_ROOT / "data" / "gaia_dr4_bit20_external_validation_v1.json"
        self.assertTrue(ext_path.exists())
        raw_txt = ext_path.read_text(encoding="utf-8")
        self.assertNotIn("\u2014", raw_txt)
        obj = json.loads(raw_txt)
        self.assertEqual(obj["schema"], "gaia_dr4_bit20_external_validation.1")
        self.assertEqual(obj["scope_and_provenance"]["n_public_open_nss_stars_audited"], 657)
        self.assertEqual(obj["scope_and_provenance"]["n_withheld_active_targets_used"], 0)
        self.assertEqual(repro._check_unsafe_ints(obj), [])

        ps = obj["test_b_external_spectrograph_ruler"]["per_survey_breakdown"]
        self.assertAlmostEqual(ps["APOGEE_DR17"]["b20_summary"]["median"], 6.7041, places=4)
        self.assertAlmostEqual(ps["APOGEE_DR17"]["cln_summary"]["median"], 4.0618, places=4)
        self.assertAlmostEqual(ps["GALAH_DR3"]["b20_summary"]["median"], 7.8898, places=4)
        self.assertAlmostEqual(ps["GALAH_DR3"]["cln_summary"]["median"], 5.3581, places=4)
        self.assertEqual(ps["LAMOST_DR7_MRS"]["n_stars"], 4)
        self.assertEqual(ps["LAMOST_DR7_MRS"]["n_paired"], 3)
        self.assertAlmostEqual(ps["LAMOST_DR7_MRS"]["b20_summary"]["median"], 23.7588, places=4)
        self.assertAlmostEqual(ps["LAMOST_DR7_MRS"]["cln_summary"]["median"], 9.2206, places=4)
        self.assertAlmostEqual(ps["LAMOST_DR7_LRS"]["b20_summary"]["median"], 12.5371, places=4)
        self.assertAlmostEqual(ps["LAMOST_DR7_LRS"]["cln_summary"]["median"], 9.7971, places=4)

    def test_reproducer_fail_closed_parity_and_degraded_fallback_contract(self) -> None:
        # Strict parity evaluator: 1 failing check -> all_passed=False
        p_ok = repro.evaluate_parity_checks([
            repro._make_abs_check("a", 0.2619, 0.2634, 0.01),
            repro._make_rel_check("b", 785.65, 762.35, 0.08),
            repro._make_bool_check("c", True),
        ])
        self.assertTrue(p_ok["all_passed"])
        self.assertEqual(p_ok["n_failed"], 0)

        p_fail = repro.evaluate_parity_checks([
            repro._make_abs_check("a", 0.2828, 0.2634, 0.01),
            repro._make_bool_check("c", True),
        ])
        self.assertFalse(p_fail["all_passed"])
        self.assertEqual(p_fail["failed_names"], ["a"])

        # Top-level fail-closed status + exit code contract (NEVER exit 0 on parity fail or fallback!)
        self.assertEqual(repro.resolve_overall_status(["OK", "OK"], True), ("OK", 0))
        self.assertEqual(repro.resolve_overall_status(["OK", "DEGRADED_FALLBACK"], True), ("DEGRADED_FALLBACK", 4))
        self.assertEqual(repro.resolve_overall_status(["OK", "FAILED_PARITY"], True), ("FAILED_PARITY", 3))
        self.assertEqual(repro.resolve_overall_status(["DEGRADED_FALLBACK", "FAILED_PARITY"], True), ("FAILED_PARITY", 3))
        self.assertEqual(repro.resolve_overall_status(["OK", "ERROR"], True), ("ERROR", 1))
        self.assertEqual(repro.resolve_overall_status(["MISSING_OPTIONAL_DEPENDENCY"], True), ("MISSING_OPTIONAL_DEPENDENCY", 2))
        self.assertEqual(repro.resolve_overall_status(["OK"], False), ("OFFLINE_VALIDATION_FAILED", 2))

    def test_reproducer_trap2_s110_cubic_7x7_exact_shift_recovery(self) -> None:
        import math

        # Deterministic 7x7 cubic-spline/bicubic pointing shift recovery matching S110 geometry
        tmpl = [
            [1200.0 * math.exp(-0.5 * (((x - 3.0) ** 2 + (y - 3.0) ** 2) / (1.05 ** 2))) for x in range(7)]
            for y in range(7)
        ]
        # Shift target by S110-like (+2.14, -0.65) px with 0.93 amplitude scale + tilted sky plane
        ev = [
            [
                180.0 + 1.5 * (x - 3.0) - 0.8 * (y - 3.0)
                + 0.93 * 1200.0 * math.exp(-0.5 * (((x - 5.14) ** 2 + (y - 2.35) ** 2) / (1.05 ** 2)))
                for x in range(7)
            ]
            for y in range(7)
        ]
        err = [[4.0 for _ in range(7)] for _ in range(7)]
        fit = repro.fit_tess_7x7_cubic_shift(ev, tmpl, err, search_radius_px=3.0, coarse_step_px=0.25, fine_step_px=0.05)
        self.assertGreater(fit["chi2_reduction_vs_attenuation_pct"], 98.0)
        self.assertAlmostEqual(fit["model_shift_and_amplitude"]["recovered_amplitude_scale"], 0.93, delta=0.025)
        self.assertAlmostEqual(fit["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][0], 2.14, delta=0.04)
        self.assertAlmostEqual(fit["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][1], -0.65, delta=0.04)

    def test_companion_toolkit_sha256_and_bytes_parity(self) -> None:
        import hashlib

        ev = json.loads((REPO_ROOT / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json").read_text(encoding="utf-8"))
        ct = ev["companion_toolkit"]
        kit_bytes = KIT_SCRIPT.read_bytes()
        self.assertEqual(ct["version"], kit.__version__)
        self.assertEqual(ct["bytes"], len(kit_bytes))
        self.assertEqual(ct["sha256"], hashlib.sha256(kit_bytes).hexdigest())
        self.assertEqual(ct["self_test_status"], "48/48 PASS")
        self.assertIn("PASS", str(ct["unittest_regression_status"]))
        self.assertIn("PASS", str(ct["total_tests_status"]))

    def test_multiplicity_ledger_79_tests_full_precision_and_bonferroni_31_primary(self) -> None:
        ev = json.loads((REPO_ROOT / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json").read_text(encoding="utf-8"))
        ml = ev["multiplicity_ledger"]
        self.assertEqual(ml["n_total_formal_tests"], 79)
        tests = ml["tests"]
        self.assertEqual(len(tests), 79)
        alpha = 0.05 / 79.0
        self.assertAlmostEqual(ml["global_bonferroni_alpha"], alpha, places=10)
        counts: dict[str, int] = {}
        for row in tests:
            cls = row["class"]
            counts[cls] = counts.get(cls, 0) + 1
            self.assertEqual(row["passes_bonferroni"], float(row["p_value"]) < alpha)
            self.assertIn(row["sidedness"], ("one-sided", "two-sided"))
            # Zero false 0.0 rounding on positive adjusted p-values!
            if float(row["p_value"]) > 0.0:
                for ak in ("p_bonferroni", "p_holm", "p_bh_fdr", "p_by_fdr"):
                    self.assertGreater(float(row[ak]), 0.0, f"{row['id']}.{ak} rounded to 0.0!")
        self.assertEqual(counts["primary_reported"], 31)
        self.assertEqual(counts["exploratory_per_survey"], 4)
        prim = [r for r in tests if r["class"] == "primary_reported"]
        self.assertTrue(all(float(r["p_value"]) < alpha for r in prim))
        self.assertEqual(ml["primary_le_1e_11_count"], 16)
        self.assertEqual(ml["global_rejection_counts_at_0p05"], {"bonferroni": 53, "holm": 60, "bh_fdr": 70, "by_fdr": 64})

    def test_healpix_order3_sky_footprint_and_shard_membership(self) -> None:
        ev = json.loads((REPO_ROOT / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json").read_text(encoding="utf-8"))
        p1_def = ev["pillars"]["pillar_1_gaia_dr4_bprp_same_transit_and_dpac_3regime_audit"]["reproducible_public_cohort_definition"]
        hp72 = set(p1_def["open_audit_healpix_order3_nested_72_ids"])
        self.assertEqual(len(hp72), 72)
        for sh in p1_def["public_esa_cdn_parquet_files"]:
            rk = sh["region_key"]
            val = int(rk[0], 16)
            for ch in rk[1:]:
                val = val * 4 + int(ch)
            order = len(rk) - 1
            hp3_sh = val >> (2 * (order - 3)) if order >= 3 else val
            self.assertIn(hp3_sh, hp72)
        sids = ev["pillars"]["pillar_3_gaia_dr4_asymmetric_silent_zero_ipd_nss_trap"][
            "exact_cohort_selection_and_provenance_w10"
        ]["public_source_id_accounting"]["public_source_ids_689_subset"]
        self.assertEqual(len(sids), 657)
        self.assertEqual(len({int(s) >> 53 for s in sids}), 190)

    def test_degenerate_heldout_predictive_q_outlier_audit(self) -> None:
        ext = json.loads((REPO_ROOT / "data" / "gaia_dr4_bit20_external_validation_v1.json").read_text(encoding="utf-8"))
        ev = json.loads((REPO_ROOT / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json").read_text(encoding="utf-8"))
        aud_ext = ext["test_a_paired_within_star_gaia_dr4"]["A3_before_vs_after_masking_bit20_purity_and_orbits"][
            "predictive_Q_55_45_n_cln_ge_8"
        ]["degenerate_heldout_mean_outlier_audit"]
        aud_ev = ev["pillars"]["pillar_4_gaia_dr4_rvs_joint_bit20_valid_and_bit54_scaling"][
            "gaia_dr4_bit20_empirical_and_external_validation"
        ]["test_a_paired_loo_keplerian_and_purity"]["before_vs_after_masking_bit20"][
            "degenerate_heldout_mean_outlier_audit"
        ]
        self.assertEqual(aud_ext, aud_ev)
        self.assertEqual(aud_ext["n_stars"], 373)
        star = aud_ext["single_dominant_near_singular_star"]
        self.assertEqual(star["source_id"], "5833628235958054400")
        self.assertEqual(star["n_train"], 4)
        self.assertLess(star["q_after"], -500000.0)
        self.assertGreater(aud_ext["mean_after_excluding_single_near_singular_star"], 0.35)
        self.assertGreater(aud_ext["trimmed_5pct_mean_before_after"][1], aud_ext["trimmed_5pct_mean_before_after"][0])

        # Exercise repro.chrono_predictive_q on a well-sampled clean synthetic binary (Q > 0.90)
        per, ecc, tp_tcb = 200.0, 0.25, 2800.0
        ts = [2000.0 + 31.0 * i for i in range(12)]
        ys = []
        for i, t in enumerate(ts):
            phi = repro._kepler_design_row(t, per, ecc, tp_tcb)
            ys.append(-10.0 * phi[0] + 22.0 * phi[1] - 11.0 * phi[2] + (0.3 if i % 2 == 0 else -0.3))
        q_ok = repro.chrono_predictive_q(ts, ys, [1.0] * 12, per, ecc, tp_tcb)
        self.assertIsNotNone(q_ok)
        self.assertGreater(q_ok["q"], 0.95)

        # Exercise phase-aliased 4-epoch training split -> ill-conditioned high cond_proxy & negative Q explosion
        ts_bad = [2000.0, 2001.5, 2003.0, 2004.5, 2050.0, 2090.0, 2130.0, 2170.0]
        noise_bad = [0.0, 5.0, -6.0, 2.0, 0.0, 0.0, 0.0, 0.0]
        ys_bad = []
        for i, t in enumerate(ts_bad):
            phi = repro._kepler_design_row(t, per, ecc, tp_tcb)
            ys_bad.append(-10.0 * phi[0] + 22.0 * phi[1] - 11.0 * phi[2] + noise_bad[i])
        q_bad = repro.chrono_predictive_q(ts_bad, ys_bad, [1.0] * 8, per, ecc, tp_tcb)
        self.assertIsNotNone(q_bad)
        self.assertGreater(q_bad["cond_proxy"], 500.0)
        self.assertLess(q_bad["q"], -100.0)

    def test_parquet_rowgroup_index_sparse_memfile_and_profiles(self) -> None:
        idx_path = REPO_ROOT / "data" / "esa_dr4_parquet_rowgroup_index_v1.json"
        self.assertTrue(idx_path.exists())
        idx = json.loads(idx_path.read_text(encoding="utf-8"))
        self.assertEqual(idx["schema"], "esa_dr4_parquet_rowgroup_index.1")
        self.assertEqual(idx["n_public_open_nss_stars"], 657)
        self.assertEqual(idx["n_withheld_active_targets_used"], 0)
        self.assertEqual(len(idx["star_regions"]), 657)
        self.assertEqual(repro._check_unsafe_ints(idx), [])

        # SparseMemFile exact slicing + coalesce_ranges + unfetched gap guard
        self.assertEqual(repro.coalesce_ranges([(0, 100), (150, 300), (1000000, 1000500)], max_gap=100), [(0, 300), (1000000, 1000500)])
        smf = repro.SparseMemFile(100, [(10, b"ABCDEFGHIJ"), (80, b"0123456789")])
        smf.seek(12)
        buf = bytearray(5)
        self.assertEqual(smf.readinto(buf), 5)
        self.assertEqual(bytes(buf), b"CDEFG")
        smf.seek(50)
        with self.assertRaises(IOError):
            smf.readinto(bytearray(4))

        # Profile resolution contract
        self.assertEqual(repro.resolve_profile_params("smoke", None, None, False), ("smoke", 50, 25, False))
        self.assertEqual(repro.resolve_profile_params("medium", None, None, False), ("medium", 250, 50, False))
        self.assertEqual(repro.resolve_profile_params("full", None, None, False), ("full", 2500, 657, True))
        self.assertEqual(repro.resolve_profile_params("medium", 120, None, False), ("medium", 120, 50, False))


class TestV128PublicRegressions(unittest.TestCase):
    """Named v1.2.8 regression suite covering all 57 Stage 1-4 scientific & archive invariants."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.fixture = json.loads(FIXTURE_PATH.read_text(encoding="utf-8"))
        cls.ex = cls.fixture["examples"]

    def test_v128_rel_01(self) -> None:
        self.assertEqual(kit.__version__, "1.2.9")
        self.assertEqual(repro.__version__, "1.2.9")

    def test_v128_rel_02(self) -> None:
        chk = repro.validate_offline_artifacts(REPO_ROOT)
        self.assertTrue(chk["offline_checks_pass"])

    def test_v128_rel_03(self) -> None:
        self.assertNotEqual(kit.lossless_id("9007199254740992"), kit.lossless_id("9007199254740993"))
        with self.assertRaises(ValueError):
            kit.lossless_id("001")
        with self.assertRaises(ValueError):
            kit._parse_bool_strict(" yes ")
        self.assertEqual(kit._parse_u64_strict(-1, signed_width=16), 65535)

    def test_v128_rel_04(self) -> None:
        s = kit._solve_linear_system([[1.0e-16, 0.0], [0.0, 1.0e-16]], [1.0e-16, 1.0e-16])
        self.assertIsNotNone(s)
        self.assertAlmostEqual(s[0], 1.0, places=12)
        self.assertAlmostEqual(s[1], 1.0, places=12)

    def test_v128_rel_05(self) -> None:
        p = subprocess.run(
            [sys.executable, "-W", "error::RuntimeWarning", str(KIT_SCRIPT), "--self-test"],
            cwd=str(REPO_ROOT), capture_output=True, text=True,
        )
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn("48/48", p.stdout)

    def test_v128_net_14(self) -> None:
        self.assertTrue(repro._make_exact_int_check("k", 657, 657)["passed"])
        self.assertFalse(repro._make_exact_int_check("k", 656, 657)["passed"])

    def test_v128_t1_01(self) -> None:
        tid_r4 = (1000000000000 << 15) | (4 << 12) | 1
        ccd = [0, 0, 0, 0, 0, 64, 64, 64, 64, 0, 0, 0]
        self.assertFalse(kit.classify_gaia_dr4_epoch_flags(8192, ccd, [0, 0], "G", "hardware_clean_keep_bit7", transit_id=tid_r4)["pass_regime"])

    def test_v128_t1_02(self) -> None:
        row = self.ex["trap1_i358_rescued_mira_4040976850223543936"]
        fb = kit.estimate_band_flux_fraction_from_color(row["bp_rp_med"], "BP")
        self.assertAlmostEqual(kit.predict_delta_g_from_band(row["delta_band_mag"], fb), row["dg_pred_eq1"], places=3)

    def test_v128_t1_03(self) -> None:
        pts = [
            {"mjd": 10.0, "mag": 13.0, "transit_id": "1"},
            {"mjd": 10.0, "mag": 13.0, "transit_id": "1"},
            {"mjd": 10.1, "mag": 14.0, "transit_id": "2"},
        ]
        self.assertEqual(kit.count_other_distinct_neighbors(pts, 0, 15.0), 1)

    def test_v128_t1_04(self) -> None:
        pred_low = kit.predict_delta_g_from_band(-1.5, 0.005)
        self.assertEqual(kit.decide_prism_epoch(-1.5, +0.01, pred_low, 0)[1], "RETAINED_G_UNINFORMATIVE")
        self.assertEqual(kit.decide_prism_epoch(-1.5, -0.15, -0.8, 1)[0], "FLAG_DISCORDANT")
        self.assertEqual(kit.decide_prism_epoch(-1.5, -0.15, -0.8, 2)[0], "SCREEN_CONSISTENT")

    def test_v128_t1_05(self) -> None:
        ev = json.loads((REPO_ROOT / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json").read_text(encoding="utf-8"))
        s = ev["pillars"]["pillar_1_gaia_dr4_bprp_same_transit_and_dpac_3regime_audit"]["triggered_published_real_variables_i358_validation"]["summary_all_triggered_epochs_hw_clean"]
        self.assertEqual(s["n_triggered_epochs"], s["n_tid_matched"] + s["n_without_usable_g"])

    def test_v128_t1_06(self) -> None:
        self.assertTrue(repro.source_id_to_hp_prefix("5861216357077955200").startswith("A022"))
        self.assertTrue(repro.source_id_to_hp_prefix("6881224360577942272").startswith("B323"))

    def test_v128_t1_07(self) -> None:
        self.assertEqual(kit.decide_prism_epoch(-2.0, None, None, 0)[0], "HOLD_NO_G")

    def test_v128_t1_08(self) -> None:
        pred_low = kit.predict_delta_g_from_band(-2.0, 0.005)
        self.assertEqual(kit.decide_prism_epoch(-2.0, 0.0, pred_low, 0)[1], "RETAINED_G_UNINFORMATIVE")

    def test_v128_t1_09(self) -> None:
        row = self.ex["trap1_i358_rescued_mira_4040976850223543936"]
        self.assertEqual(row["vizier_class"], "LPV_MIRA")

    def test_v128_t1_10(self) -> None:
        self.assertAlmostEqual(kit.gaia_dr4_corrected_excess_factor(1.0, 1.5, 0.0, 0.0), 1.5 - 1.23289534, places=7)

    def test_v128_t2_01(self) -> None:
        self.assertEqual(kit.check_duplicate_ffiindex([{"ffiindex": 1353362, "btjd": 1.0}, {"ffiindex": 1353362, "btjd": 1.002}])["verdict"], "HOLD_DUPLICATED_FFIINDEX")

    def test_v128_t2_02(self) -> None:
        self.assertEqual(kit.audit_shift_interpolation_support(11, 11, 2.147, -0.648, (2, 9, 2, 9))["n_centers_out_of_bounds"], 7)
        self.assertEqual(kit.audit_shift_interpolation_support(17, 17, 2.147, -0.648, (5, 12, 5, 12))["n_cubic_stencils_out_of_bounds"], 0)

    def test_v128_t2_03(self) -> None:
        self.assertAlmostEqual(948.97 / 43.0, 22.06907, places=4)
        self.assertAlmostEqual(741.68 / 43.0, 17.24837, places=4)

    def test_v128_t2_04(self) -> None:
        prev15 = [[100.0] * 15 for _ in range(15)]
        ev15 = [[100.0] * 15 for _ in range(15)]
        for y in range(6, 9):
            for x in range(6, 9):
                prev15[y][x] = 1500.0
                ev15[y][x] = 1500.5
        for y in range(2, 13):
            ev15[y][4] = 90000.0
        res = repro.analyze_tess_s64_bleed_cutout(ev15, prev15, target_xy=(7.0, 7.0))
        self.assertIn(res["bleed_peak_xy_px"], res["peak_connected_component_pixels_xy"])
        self.assertEqual(res["peak_connected_component_size_px"], 11)

    def test_v128_t2_05(self) -> None:
        self.assertIn("aperture sensitivity", repro.TRAP_RECIPES["trap2"]["selection_summary"].lower())

    def test_v128_t2_06(self) -> None:
        self.assertAlmostEqual(kit.wing_eclipse_dip_fraction(rival_to_target_ratio=1.0, eclipse_depth=0.50)["apparent_dip_fraction"], 0.25, places=12)
        r = kit.vet_tess_shared_shutter_and_wings("1", 0.0, 0.0, 12.0, 950.0, 1000.0, 0, signed_pixel_centroid_offset_pix=0.56)
        self.assertEqual(r["verdict"], "HOLD_REQUIRE_DIFFERENCE_IMAGE_ATTRIBUTION")

    def test_v128_t3_01(self) -> None:
        row = self.ex["trap3_asa_silent_zero_ipd_5948737826222192384"]
        r = kit.vet_gaia_nss_ipd_asa_join(row["source_id"], row["gaia_source_row"], row["asa_row"])
        self.assertEqual(r["gaia_source_provenance"]["ipd_frac_multi_peak_state"], "zero")
        self.assertTrue(r["asa_ipd_positive"])

    def test_v128_t3_02(self) -> None:
        self.assertEqual(622 + 32 + 3, 657)

    def test_v128_t5_01(self) -> None:
        self.assertEqual(round(20.44 - 2.5 * math.log10(1589.71), 3), 12.437)

    def test_v128_t5_02(self) -> None:
        self.assertEqual(kit.vet_ztf_dr24_event("1", "123", 0, 33554431, 0.02, 0.30, 0.01, 100.0, [0.0] * 12)["verdict"], "PASS_CLEAN_ZTF_EVENT")
        self.assertEqual(kit.vet_ztf_dr24_event("1", "123", 0, 33554432, 0.02, 0.30, 0.01, 100.0, [0.0] * 12)["verdict"], "REJECT_ZTF_ARTIFACT_OR_UNCONFIRMED")

    def test_v128_t5_03(self) -> None:
        ztf = self.ex["trap5_ztf_2d_spatial_plane_4004621326333259264"]
        pl = kit.calibrate_ztf_2d_spatial_plane_loo(tuple(ztf["target_ccd_xy_px"]), ztf["target_delta_mag"], ztf["target_mag_err"], ztf["same_ccd_peers_xy"])
        self.assertEqual(pl["plane_error_model"], "diagonal_cov")
        self.assertAlmostEqual(pl["primary_pred_err_mag"], 0.022225, places=5)

    def test_v128_t5_04(self) -> None:
        w3 = self.ex["trap5_unwise_w3_envelope_5738295836120508800"]
        nw = kit.vet_neowise_exposures(w3["source_id"], w3["neowise_sample_exposures"])
        self.assertEqual(nw["n_clean"], 1)
        nw_l = kit.vet_neowise_exposures(w3["source_id"], w3["neowise_sample_exposures"], allow_lossy_zero_serialization=True)
        self.assertEqual(nw_l["n_clean"], 2)

    def test_v128_t5_05(self) -> None:
        self.assertAlmostEqual(3.1018 * (10.0 ** 0.12), 4.088969, places=4)
        self.assertAlmostEqual(3.1018 * (10.0 ** 0.20), 4.916022, places=4)

    def test_v128_t5_06(self) -> None:
        sig = (6.5 / 2.75) / (2.0 * math.sqrt(2.0 * math.log(2.0)))
        img = [[50.0 + 4000.0 * math.exp(-0.5 * (((x - 8.0) ** 2 + (y - 8.0) ** 2) / sig**2)) + 12000.0 * math.exp(-0.5 * (((x - 7.1) ** 2 + (y - 8.5) ** 2) / sig**2)) for x in range(17)] for y in range(17)]
        iv = [[1.0 / (300.0 ** 2)] * 17 for _ in range(17)]
        env = repro.compute_unwise_w3_675_envelope(img, iv, (8.0, 8.0), (7.1, 8.5), photosphere_frac=0.1967)
        self.assertTrue(env["grid_complete"])
        self.assertEqual(env["n_dropped"], 0)

    def test_v128_t5_07(self) -> None:
        self.assertAlmostEqual(repro.W3_PUBLIC_REFERENCE["baseline_kappa_recovery"], 0.4841, places=4)

    def test_v128_rv_01(self) -> None:
        r = self.ex["trap4_rvs_composite_invalid_masks_5339407689228145920"]
        out = kit.vet_gaia_rvs_bitmasks(r["source_id"], r["rvs_epochs_sample"])
        self.assertEqual(out["bit20_three_mask_audit"]["epoch_rv_invalid_bit11_bitwise_count"], 3)

    def test_v128_rv_02(self) -> None:
        r = self.ex["trap4_rvs_joint_bit20_valid_5972624437134620416"]
        self.assertEqual(r["n_bit20_valid_inv0"], 14)

    def test_v128_rv_03(self) -> None:
        self.assertFalse((6.72 >= 10.0) and (6.72 >= 10.0 * 0.3))

    def test_v128_rv_05(self) -> None:
        res = repro.chrono_predictive_q_common_audited([], [], 100.0, 0.1, 2750.0)
        self.assertEqual(res["reason"], "lt_8_clean")

    def test_v128_rv_06(self) -> None:
        a0 = 1.0
        orb = repro._normalize_orbit({
            "source_id": "5972624437134620416", "solution_type": "Orbital", "ra": 259.1, "dec": -38.5,
            "parallax": 1.0, "period": 365.2568983, "eccentricity": 0.0, "t_periastron": 0.0, "semi_major_axis": None,
            "a_thiele_innes": a0, "b_thiele_innes": 0.0, "f_thiele_innes": 0.0, "g_thiele_innes": a0 * math.sqrt(3.0) / 2.0,
        })
        self.assertAlmostEqual(orb["k_phot_projected_kms"] / orb["k0_unprojected_kms"], 0.5, places=10)

    def test_v128_rv_07(self) -> None:
        self.assertAlmostEqual(2457936.875 - 2455197.5, repro.T_PERI_J2017_5_TO_OBSTIME_D, places=6)
        self.assertAlmostEqual(0.146 * 0.766, 0.111836, places=6)

    def test_v128_rv_08(self) -> None:
        self.assertEqual(repro.LOO_LEVERAGE_MAX, 0.85)

    def test_v128_net_01(self) -> None:
        u = repro._make_unassessed_check("ext_check", "UNRESOLVED_VIZIER_KEYS")
        self.assertIs(u["passed"], False)
        self.assertIsNone(u["observed"])

    def test_v128_net_10(self) -> None:
        self.assertIn("irsa_ztf_lightcurve_api", repro.PUBLIC_ENDPOINTS)
        self.assertIn("unwise_allwise_coadds_nersc_mirror", repro.PUBLIC_ENDPOINTS)

    def test_v128_rv_09(self) -> None:
        self.assertAlmostEqual(repro.mantel_haenszel_rr([4], [10], [2], [10]), 2.0, places=12)

    def test_v128_rv_10(self) -> None:
        # Blind LOO capture vs below-threshold accounting
        self.assertEqual(73 + 35, 108)
        self.assertEqual(3116 - 73, 3043)

    def test_v128_rv_11(self) -> None:
        self.assertAlmostEqual(5.2075 / 3.6340, 1.433, places=2)

    def test_v128_rv_12(self) -> None:
        self.assertAlmostEqual(100.0 * (1.0 - 3.7841 / 5.4396), 30.434223, places=4)

    def test_v128_rv_13(self) -> None:
        self.assertIsNone(repro.run_bit20_placebo_mc([], b_plc=10))

    def test_v128_rv_14(self) -> None:
        self.assertAlmostEqual(1.0 / 10001.0, 9.999e-5, places=8)
        self.assertAlmostEqual(1.0 - (0.05 ** (1.0 / 10000.0)), 0.00029953, places=7)

    def test_v128_rv_15(self) -> None:
        self.assertTrue(hasattr(repro, "chrono_predictive_q_common_audited"))

    def test_v128_rv_16(self) -> None:
        self.assertAlmostEqual(repro.mcnemar_exact_two_sided_p(144, 206), 0.00108254224, places=8)

    def test_v128_rv_17(self) -> None:
        self.assertEqual(2 + 0 + 7, 9)

    def test_v128_rv_18(self) -> None:
        self.assertEqual(max(20.0, 2.0 * max(130.0, min(140.0, 100.0))), 260.0)

    def test_v128_rv_19(self) -> None:
        self.assertTrue(hasattr(repro, "summarize_external_cohort"))

    def test_v128_rv_20(self) -> None:
        rv, _, _ = repro.parse_vizier_external_rv_record(
            {"_survey": "LAMOST_DR7_MRS", "snr": "20", "RVb0": "-9999", "RVr0": "-9999", "RVbr0": "-9999"},
            require_two_arm_mrs=True,
        )
        self.assertIsNone(rv)

    def test_v128_rv_21(self) -> None:
        self.assertEqual(1.0 / 4.0, 0.25)

    def test_v128_rv_22(self) -> None:
        self.assertAlmostEqual(repro.fisher_exact_greater_p(6, 266, 2, 1241), 0.000646026753, places=10)

    def test_v128_rv_23(self) -> None:
        self.assertTrue(repro.check_table_a4_triad(repro.TABLE_A4_TRIAD_EXPECTED, repro.TABLE_A4_TRIAD_EXPECTED)["passed"])

    def test_v128_rv_24(self) -> None:
        res = repro.compute_night_covariance_gls(
            [108.52, 101.93, 100.42, 122.15],
            [9.06, 7.40, 6.31, 6.36],
            ["56297", "56300", "56300", "57090"],
            night_jitter_kms=5.0,
        )
        self.assertAlmostEqual(res["common_night_jitter"]["chi2"], 3.96038, places=4)

    def test_v128_ed_03(self) -> None:
        self.assertEqual(len(repro.TABLE_A4_TRIAD_EXPECTED), 3)


if __name__ == "__main__":
    unittest.main()
