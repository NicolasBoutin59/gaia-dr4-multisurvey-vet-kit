#!/usr/bin/env python3
"""Fail-closed live public-archive cohort-to-table regenerator for Boutin (2026, doi:10.83295/un4w-rhm8).

Reproduces published headline statistics, pixel fits, and sensitivity envelopes across
all five operational artifact traps directly from public ESA Gaia DR4 CDN Parquet
shards, ESA Gaia DR4 TAP, MAST TESSCut FFIs, IRSA ZTF DR24 / AllWISE, unWISE AllWISE W3
coadds, and TAPVizieR / IDIA / CDS VizieR external spectrograph catalogs, asserting strict
expected-value parity against VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json
and data/gaia_dr4_bit20_external_validation_v1.json.

Fail-closed status & exit-code contract:
  - "OK"                (exit 0): All requested traps fetched live AND passed 100% of
                                  expected-value parity assertions within documented tolerances.
  - "FAILED_PARITY"     (exit 3): One or more expected-value parity assertions failed.
  - "DEGRADED_FALLBACK" (exit 4): Any sub-step fell back to a shipped public fixture after
                                  an upstream archive timeout (never reported as "OK").
  - "MISSING_OPTIONAL_DEPENDENCY" / CLI error (exit 2): Missing optional live-mode package
                                  or invalid CLI arguments (zero raw tracebacks).
  - "ERROR"             (exit 1): Hard live archive transport/parsing error.

Dependency model:
  --mode dry-run (default): 100% pure Python 3.10+ standard library (zero third-party
      packages, zero network calls). Validates schema-v3 manifests/endpoints/fixtures/data
      and recomputes deterministic CIs, statistical helpers, and 2D LOO plane checks.
  --mode live: Streams live public archive data directly in memory (zero large disk
      downloads) using optional scientific packages (pyarrow, numpy, scipy, astropy).
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import http.client
import io
import json
import math
import os
import statistics
import struct
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import gaia_dr4_multisurvey_vet_kit as kit

__version__ = "1.2.9"

USER_AGENT = "AstroCatalogClient/1.0 (Python urllib; astrophysics archive research)"
ESA_CDN_PRIMARY_HOST = "https://cdn.gea.esac.esa.int"
ESA_CDN_FALLBACK_HOST = "https://gaia-dr4.eu-1.cdn77-storage.com"
UNWISE_PRIMARY_BASE = "https://unwise.me/data/allwise/unwise-coadds/fulldepth/"
UNWISE_NERSC_MIRROR_BASE = "https://portal.nersc.gov/project/cosmo/data/unwise/allwise/unwise-coadds/fulldepth/"
VIZIER_TAP_SYNC_URL = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
MAX_ARCHIVE_RESPONSE_BYTES: int = 128 * 1024 * 1024

EXIT_CODES: Dict[str, int] = {
    "OK": 0,
    "OFFLINE_VALIDATED": 0,
    "ERROR": 1,
    "PREFLIGHT_OR_USAGE_ERROR": 2,
    "OFFLINE_VALIDATION_FAILED": 2,
    "MISSING_OPTIONAL_DEPENDENCY": 2,
    "FAILED_PARITY": 3,
    "DEGRADED_FALLBACK": 4,
}

PROFILE_DEFAULTS: Dict[str, Dict[str, Any]] = {
    "smoke": {"max_per_shard": 50, "nss_limit": 25, "all_public": False},
    "medium": {"max_per_shard": 250, "nss_limit": 50, "all_public": False},
    "full": {"max_per_shard": 2500, "nss_limit": 657, "all_public": True},
}

G_MSUN_KMS_D: float = 1.036149e-7
GAUSSIAN_YEAR_DAYS: float = 365.2568983
C_AU_KMS_PER_AU_D: float = 149597870.7 / 86400.0
T_PERI_J2017_5_TO_OBSTIME_D: float = 2739.375
LOO_LEVERAGE_MAX: float = 0.85

# Primary v1.2.9 unpadded 17x17 -> central 7x7 [5:12, 5:12] expectations (Job 12, 0/49 OOB stencils, dof=43)
S110_UNPADDED17_EXPECTATIONS: Dict[float, Dict[str, Any]] = {
    4360.274848: {
        "n_quiet": 250,
        "att_chi2_Q": 6485.92,
        "shift_only_chi2_Q": 1058.22,
        "shift_amp_chi2_Q": 948.97,
        "nearest_chi2_Q": 948.33,
        "amplitude_scale": 0.8764,
        "shift_dx_px": 2.172,
        "shift_dy_px": -0.642,
        "rms_reduction_pct": 61.75,
        "dof": 43,
    },
    4360.277163: {
        "n_quiet": 251,
        "att_chi2_Q": 6089.43,
        "shift_only_chi2_Q": 816.02,
        "shift_amp_chi2_Q": 741.68,
        "nearest_chi2_Q": 740.97,
        "amplitude_scale": 0.8937,
        "shift_dx_px": 2.514,
        "shift_dy_px": -0.368,
        "rms_reduction_pct": 65.10,
        "dof": 43,
    },
}
# Separate historical 7x7 boundary-padding sensitivity amplitudes (NOT primary!)
S110_PADDED7_SENSITIVITY_AMPLITUDES: Dict[float, float] = {
    4360.274848: 0.9277,
    4360.277163: 0.9205,
}
S110_PUBLIC_AMPLITUDES: Dict[float, float] = S110_PADDED7_SENSITIVITY_AMPLITUDES

W3_PUBLIC_REFERENCE: Dict[str, Any] = {
    "allwise_designation": "J093043.38-122648.5",
    "photosphere_w3_mag": 12.9506,
    "n_fit_pixels": 289,
    "baseline_host_flux_fraction": 0.2619,
    "baseline_host_fraction_stat_se": 0.1512,
    "baseline_host_excess_stat_only_sigma": 0.4312,
    "baseline_flux_anticorrelation_rho": -0.7707,
    "baseline_kappa_recovery": 0.4841,
    "baseline_ul95_total_host_fstar": 2.5958,
    "max_ul95_total_host_fstar": 3.1018,
    "n_configurations": 675,
    "host_fraction_min_med_max": [-0.0402, 0.1950, 0.3685],
    "stat_only_host_excess_sigma_min_max": [-1.8975, 1.6243],
}

PUBLIC_ENDPOINTS: Dict[str, str] = {
    "gaia_dr4_tap_sync": "https://gea.esac.esa.int/tap-server/tap/sync",
    "gaia_dr4_cdn_gaia_source_base": "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/",
    "gaia_dr4_cdn_all_source_astrometry_base": "https://cdn.gea.esac.esa.int/Gaia/gdr4/All-source/AllSourceAstrometry/",
    "gaia_dr4_cdn_nss_two_body_orbit_base": "https://cdn.gea.esac.esa.int/Gaia/gdr4/Non-single_stars/NssTwoBodyOrbit/",
    "gaia_dr4_cdn_epoch_photometry_base": "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/",
    "gaia_dr4_cdn_rvs_epoch_base": "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/",
    "mast_tesscut_astrocut": "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
    "irsa_ztf_ibe_search": "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci",
    "irsa_ztf_lightcurve_api": "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
    "irsa_ztf_s3_dr24_lc_hats_base": "https://ipac-irsa-ztf.s3.us-east-1.amazonaws.com/ztf/enhanced/dr24/lc/hats/ztf_dr24_lc-hats/",
    "irsa_tap_sync": "https://irsa.ipac.caltech.edu/TAP/sync",
    "unwise_allwise_coadds_base": UNWISE_PRIMARY_BASE,
    "unwise_allwise_coadds_nersc_mirror": UNWISE_NERSC_MIRROR_BASE,
    "vizier_tap_sync": VIZIER_TAP_SYNC_URL,
    "vizier_idia_asu_tsv": "https://vizier.idia.ac.za/viz-bin/asu-tsv",
    "vizier_cds_asu_tsv": "https://vizier.cds.unistra.fr/viz-bin/asu-tsv",
    # Harvard CfA VizieR ASU-TSV disabled by default (NET-03: observed HTTP 301 self-redirect loop);
    # retained in PUBLIC_ENDPOINTS only for explicit route-registry provenance.
    "vizier_cfa_asu_tsv_disabled": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
}

# Tightened fail-closed expected-value parity tolerances (NET-14: exact int checks for discrete
# counts; calibrated tight continuous bounds matching cross-platform floating-point precision)
PARITY_TOLERANCES: Dict[str, Any] = {
    "trap1_full_frac_abs": 0.0005,
    "trap1_smoke_r1_min_frac": 0.65,
    "trap1_smoke_r2_flat20_min_frac": 0.90,
    "trap1_smoke_r3_max_frac": 0.05,
    "trap1_full_crowding_ratio_rel": 0.01,
    "trap2_s110_att_chi2_rel": 0.005,
    "trap2_s110_shift_chi2_rel": 0.01,
    "trap2_s110_amp_abs": 0.005,
    "trap2_s110_shift_px_abs": 0.02,
    "trap2_s64_bleed_peak_rel": 0.0005,
    "trap2_s64_raw_3x3_diff_pct_abs": 0.0005,
    "trap3_full_frac_abs": 0.0005,
    "trap4_full_frac_abs": 0.0005,
    "trap4_full_paired_stars_abs": 0,
    "trap4_full_transit_count_rel": 0.0,
    "trap4_full_resid_med_kms_abs": 0.01,
    "trap4_full_tail_ratio_rel": 0.01,
    "trap4_full_rms_improved_stars_abs": 0,
    "trap4_full_broken_orbit_count_abs": 0,
    "trap4_full_ext_med_kms_abs": 0.01,
    "trap5_ztf_r2_abs": 0.005,
    "trap5_ztf_z_sigma_abs": 0.05,
    "trap5_w3_baseline_host_frac_abs": 0.002,
    "trap5_w3_baseline_stat_sigma_abs": 0.01,
    "trap5_w3_grid_min_host_frac_abs": 0.002,
    "trap5_w3_grid_median_host_frac_abs": 0.002,
    "trap5_w3_grid_max_host_frac_abs": 0.002,
    "trap5_w3_grid_min_stat_sigma_abs": 0.02,
    "trap5_w3_grid_max_stat_sigma_cap": 1.65,
}

# Exact public Gaia DR4 coordinates & archive identifiers for flagship worked examples
# (all non-private public IDs already released in VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json)
PUBLIC_TARGETS: Dict[str, Dict[str, Any]] = {
    "trap2_s110_cam14": {
        "source_id": "3203626624464125696",
        "ra_deg": 63.04928634031198,
        "dec_deg": -4.531235089672627,
        "sector": 110,
        "camera_ccd": "1-4",
        "cutout_size": 17,
        "central_eval_size": 7,
        "quiet_btjd_window_d": (0.05, 0.40),
        "event_btjds": [4360.274848, 4360.277163],
        "ffiindex": 1353362,
    },
    "trap2_s64_cam31": {
        "source_id": "5233834472477656960",
        "ra_deg": 177.38949525206647,
        "dec_deg": -70.24276682744102,
        "sector": 64,
        "camera_ccd": "3-1",
        "cutout_size": 15,
        "event_btjd": 3067.746916,
        "ffiindex": 795003,
        "target_wcs_xy": (7.0634, 7.2846),
    },
    "trap5_ztf_plane": {
        "source_id": "4004621326333259264",
        "ra_deg": 177.4571563615622,
        "dec_deg": 24.51558805120226,
        "ztf_oid": "623205400006013",
        "ztf_expid": "320253966",
        "nearest_peer_oids": [
            "623205400005968",
            "623205400005204",
            "623205400005245",
        ],
    },
    "trap5_unwise_w3": {
        "source_id": "5738295836120508800",
        "ra_j2017_5_deg": 142.68072943893563,
        "dec_j2017_5_deg": -12.446868779527291,
        "pmra_mas_yr": 5.958698084305207,
        "pmdec_mas_yr": -5.624069699202929,
        "allwise_epoch_dt_yr": -7.0,
        "vhs_galaxy_ra_deg": 142.681411,
        "vhs_galaxy_dec_deg": -12.446507,
        "stamp_half_px": 8,
        "img_url": "https://unwise.me/data/allwise/unwise-coadds/fulldepth/142/1421m122/unwise-1421m122-w3-img-m.fits",
        "invvar_url": "https://unwise.me/data/allwise/unwise-coadds/fulldepth/142/1421m122/unwise-1421m122-w3-invvar-m.fits.gz",
        "photosphere_fraction_of_allwise_w3": 0.1967,
    },
}

TRAP_RECIPES: Dict[str, Dict[str, Any]] = {
    "trap1": {
        "name": "Gaia DR4 BP/RP Excursions vs. Exact Same-transit_id G & 3-Regime DPAC Flags",
        "primary_archive": "ESA Gaia DR4 CDN EpochPhotometry Parquet (6 public shards, Range streaming)",
        "public_esa_cdn_parquet_urls": [
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=8211/sector_001/EpochPhotometry_8211_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=9022/sector_001/EpochPhotometry_9022_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=A2030/sector_001/EpochPhotometry_A2030_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=A223/sector_001/EpochPhotometry_A223_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=B033/sector_001/EpochPhotometry_B033_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=B323/sector_001/EpochPhotometry_B323_001_001.parquet",
        ],
        "selection_summary": (
            "First N eligible rows per shard (default 2,500 -> 15,000 public stars total); "
            "2.0 < mag < 23.0, flux_over_error >= 5.0; G clean >= 5/9 AF CCDs (flag & 362 == 0, "
            "acq & 4096 == 0); exact transit_id matching across official ESA DR4 bitmasks: "
            "Regime 1 (xp & 0x03 == 0), Regime 2 (hw-clean keeping Bit 7: proc & 8554 == 0, "
            "xp & 0x03 == 0, BP acq & 0x0A == 0 / RP acq & 0x05 == 0), and Regime 3 "
            "(proc & 8682 == 0, xp & 0x03 == 0, BP acq & 0x0A == 0 / RP acq & 0x05 == 0)."
        ),
    },
    "trap2": {
        "name": "TESS Sector 110 Cross-Camera Pointing (17x17 Central 7x7 Cubic-Spline Shift) & Sector 64 Bleed Column (15x15)",
        "primary_archive": "MAST TESSCut Live FFI Cutouts (S110 Cam 1-4 & S64 Cam 3-1)",
        "endpoints": [
            PUBLIC_ENDPOINTS["mast_tesscut_astrocut"],
            PUBLIC_ENDPOINTS["gaia_dr4_tap_sync"],
        ],
        "selection_summary": (
            "Fetch live 17x17 S110 cutout for DR4 3203626624464125696 (FFIINDEX 1353362, BTJD "
            "4360.27485 & 4360.27716), evaluate unpadded central 7x7 cubic-spline shift+amplitude "
            "models with 49/49 in-bounds cubic stencils alongside 7x7 boundary-padding sensitivity; "
            "fetch live 15x15 S64 cutout for DR4 5233834472477656960 (FFIINDEX 795003) and compute "
            "unclipped 4-connected peak bleed component, adjacent-cadence difference image, and "
            "empirical 3x3 aperture sensitivity."
        ),
    },
    "trap3": {
        "name": "Gaia DR4 Silent-Zero ipd_frac_multi_peak Recovery via all_source_astrometry Join",
        "primary_archive": "ESA Gaia DR4 TAP with lossless ESA CDN77 Parquet fallback (gaia_source LEFT JOIN all_source_astrometry on 657 public open NSS IDs)",
        "endpoints": [
            PUBLIC_ENDPOINTS["gaia_dr4_tap_sync"],
            PUBLIC_ENDPOINTS["gaia_dr4_cdn_gaia_source_base"],
            PUBLIC_ENDPOINTS["gaia_dr4_cdn_all_source_astrometry_base"],
        ],
        "selection_summary": (
            "Query gaiadr4.gaia_source LEFT JOIN gaiadr4.all_source_astrometry (with lossless ESA CDN77 "
            "Parquet fallback) on the 657/689 (95.4%) publicly released open NSS IDs (32 active "
            "follow-up targets withheld), verifying exact 3x3 {NULL, 0, >0} transition matrix and "
            "silent-zero ipd_frac_multi_peak recovery."
        ),
    },
    "trap4": {
        "name": "Gaia DR4 RVS Joint Bit 20, Paired Label-Blind LOO Keplerian Residuals (h < 0.85), & External Spectrograph Ruler",
        "primary_archive": "ESA Gaia DR4 CDN RvsEpochParametersSingle + Orbital NSS Orbits + Live TAPVizieR / IDIA / CDS VizieR",
        "endpoints": [
            PUBLIC_ENDPOINTS["gaia_dr4_cdn_rvs_epoch_base"],
            PUBLIC_ENDPOINTS["gaia_dr4_cdn_nss_two_body_orbit_base"],
            PUBLIC_ENDPOINTS["vizier_tap_sync"],
            PUBLIC_ENDPOINTS["vizier_idia_asu_tsv"],
            PUBLIC_ENDPOINTS["vizier_cds_asu_tsv"],
        ],
        "selection_summary": (
            "Stream ESA DR4 CDN RvsEpochParametersSingle Parquet shards on released public open "
            "NSS IDs, verify exact 5-star Table A3 check plus production Table A4 worked-triad verifier, "
            "filter solution_type='Orbital', evaluate Section 6.4 label-blind LOO Keplerian residuals "
            "(h < 0.85) + clean-trained sensitivity, 3-mode x 7-endpoint count-matched placebo, "
            "common-test Q_common with disjoint 391-star attrition waterfall, censoring-aware 4-way "
            "outlier transition table, and symmetric 4-way live VizieR external spectrograph comparison "
            "(3,285 keyed target-table ledger over APOGEE/GALAH/LAMOST MRS/LRS/RAVE)."
        ),
    },
    "trap5": {
        "name": "Cross-Survey Hygiene: ZTF DR24 2D Photometric Gradient Plane (LOO) & Live 675-Config unWISE W3 Envelope",
        "primary_archive": "IRSA IBE ZTF + NASA/IPAC AWS S3 ZTF DR24 HATS Parquet (IRSA LC CSV mirror) + IRSA TAP + live unWISE/NERSC W3 FITS",
        "endpoints": [
            PUBLIC_ENDPOINTS["irsa_ztf_ibe_search"],
            PUBLIC_ENDPOINTS["irsa_ztf_s3_dr24_lc_hats_base"],
            PUBLIC_ENDPOINTS["irsa_ztf_lightcurve_api"],
            PUBLIC_ENDPOINTS["irsa_tap_sync"],
            PUBLIC_ENDPOINTS["unwise_allwise_coadds_base"],
            PUBLIC_ENDPOINTS["unwise_allwise_coadds_nersc_mirror"],
        ],
        "selection_summary": (
            "Verify live ZTF expid 320253966 metadata (INFOBITS=33554433), stream all 19 exact "
            "public same-CCD ZTF DR24 OIDs (target + 18 peers) live from official NASA/IPAC AWS "
            "S3 HATS Parquet (or IRSA LC CSV mirror) for diagonal-covariance 2D spatial gradient "
            "LOO calibration (explicitly reporting DEGRADED_FALLBACK if archive streaming fails), "
            "and compute complete 675/675 4-factor unWISE W3 envelope on 17x17 AllWISE J2010.5 "
            "PM-propagated target + VHS DR5 galaxy coordinates."
        ),
    },
}

ALL_TRAPS = ("trap1", "trap2", "trap3", "trap4", "trap5")


# =============================================================================
# FAIL-CLOSED PARITY ENGINE & PURE-STDLIB STATISTICAL HELPERS
# =============================================================================
def evaluate_parity_checks(
    checks: Sequence[Dict[str, Any]],
    expected_names: Optional[Sequence[str]] = None,
    *,
    strict_inventory: bool = False,
) -> Dict[str, Any]:
    """
    Evaluate explicit expected-value parity assertions fail-closed (NET-13).
      - Every check MUST have a non-empty string name and strict type(passed) is bool.
      - Duplicate check names, blank/non-string names, or unassessed checks fail closed.
      - When expected_names is provided: rejects empty expected_names, duplicate expected
        names, missing expected names, and (when strict_inventory=True) unexpected extras.
      - Distinguishes unassessed checks (status=='UNASSESSED', passed=False, observed=None)
        from established numerical parity mismatches.
    """
    n_total = len(checks)
    raw_names: List[Any] = [c.get("name") if isinstance(c, dict) else None for c in checks]
    invalid_entries: List[str] = []
    valid_names: List[str] = []
    for idx_c, c in enumerate(checks):
        if not isinstance(c, dict):
            invalid_entries.append(f"index_{idx_c}_not_dict")
            continue
        nm = c.get("name")
        if type(nm) is not str or not nm.strip():
            invalid_entries.append(f"index_{idx_c}_invalid_name")
        else:
            valid_names.append(nm)
        if type(c.get("passed")) is not bool:
            invalid_entries.append(f"{nm!r}_non_bool_passed")
        cat_v = c.get("category")
        if cat_v is not None and (type(cat_v) is not str or not cat_v.strip()):
            invalid_entries.append(f"{nm!r}_invalid_category")

    unassessed_names = [
        str(c.get("name", "unnamed"))
        for c in checks
        if isinstance(c, dict) and c.get("status") == "UNASSESSED"
    ]
    failed = [
        c for c in checks
        if (not isinstance(c, dict)) or (c.get("passed") is not True)
    ]
    established_mismatch_names = [
        str(c.get("name", "unnamed"))
        for c in failed
        if isinstance(c, dict) and c.get("status") != "UNASSESSED"
    ]

    missing_expected: List[str] = []
    unexpected_names: List[str] = []
    expected_manifest_invalid = False
    if expected_names is not None:
        if len(expected_names) == 0 or any(type(x) is not str or not x.strip() for x in expected_names):
            expected_manifest_invalid = True
        elif len(set(expected_names)) != len(expected_names):
            expected_manifest_invalid = True
        else:
            exp_set = set(expected_names)
            act_set = set(valid_names)
            missing_expected = [nm for nm in expected_names if nm not in act_set]
            if strict_inventory:
                unexpected_names = [nm for nm in valid_names if nm not in exp_set]

    has_duplicates = len(valid_names) != len(set(valid_names))
    n_structural_errors = (
        len(invalid_entries)
        + len(missing_expected)
        + len(unexpected_names)
        + (1 if expected_manifest_invalid else 0)
        + (1 if has_duplicates else 0)
        + (1 if n_total == 0 else 0)
    )
    structural_error = n_structural_errors > 0
    all_ok = (not structural_error) and (len(failed) == 0) and (len(unassessed_names) == 0)
    by_cat: Dict[str, Dict[str, int]] = {}
    for c in checks:
        if not isinstance(c, dict):
            continue
        cat = str(c.get("category", "live_archive_recomputation"))
        ent = by_cat.setdefault(cat, {"n_checks": 0, "n_passed": 0, "n_failed": 0, "n_unassessed": 0})
        ent["n_checks"] += 1
        if c.get("status") == "UNASSESSED":
            ent["n_unassessed"] += 1
            ent["n_failed"] += 1
        elif c.get("passed") is True:
            ent["n_passed"] += 1
        else:
            ent["n_failed"] += 1
    return {
        "n_checks": n_total,
        "n_passed": n_total - len(failed),
        "n_failed": len(failed) + n_structural_errors,
        "n_structural_errors": n_structural_errors,
        "n_unassessed": len(unassessed_names),
        "structural_error": structural_error,
        "all_passed": all_ok,
        "failed_names": [str(c.get("name", "unnamed")) if isinstance(c, dict) else "invalid" for c in failed],
        "established_mismatch_names": established_mismatch_names,
        "unassessed_names": unassessed_names,
        "missing_expected_names": missing_expected,
        "unexpected_names": unexpected_names,
        "invalid_entries": invalid_entries,
        "expected_manifest_invalid": expected_manifest_invalid,
        "duplicate_names_detected": has_duplicates,
        "by_category": by_cat,
        "checks": list(checks),
    }


def _make_abs_check(
    name: str,
    observed: Optional[float],
    expected: float,
    tol: float,
    category: str = "live_archive_recomputation",
) -> Dict[str, Any]:
    if type(name) is not str or not name.strip():
        raise ValueError(f"Check name must be non-empty str, got {name!r}")
    if (
        type(expected) not in (int, float)
        or not math.isfinite(float(expected))
        or type(tol) not in (int, float)
        or not math.isfinite(float(tol))
        or float(tol) < 0.0
    ):
        raise ValueError(f"Invalid expected={expected!r} or tol={tol!r} in _make_abs_check({name!r})")
    if observed is None or not isinstance(observed, (int, float)) or isinstance(observed, bool) or not math.isfinite(observed):
        return {
            "name": name,
            "kind": "abs_tol",
            "category": category,
            "observed": observed if (observed is None or (isinstance(observed, (int, float)) and not isinstance(observed, bool) and math.isfinite(observed))) else None,
            "expected": float(expected),
            "abs_delta": None,
            "tolerance": float(tol),
            "passed": False,
        }
    obs_f = float(observed)
    exp_f = float(expected)
    delta = abs(obs_f - exp_f)
    return {
        "name": name,
        "kind": "abs_tol",
        "category": category,
        "observed": obs_f,
        "expected": exp_f,
        "abs_delta": delta,
        "tolerance": float(tol),
        "passed": bool(delta <= tol),
    }


def _make_rel_check(
    name: str,
    observed: Optional[float],
    expected: float,
    rel_tol: float,
    category: str = "live_archive_recomputation",
) -> Dict[str, Any]:
    if type(name) is not str or not name.strip():
        raise ValueError(f"Check name must be non-empty str, got {name!r}")
    if (
        type(expected) not in (int, float)
        or not math.isfinite(float(expected))
        or type(rel_tol) not in (int, float)
        or not math.isfinite(float(rel_tol))
        or float(rel_tol) < 0.0
    ):
        raise ValueError(f"Invalid expected={expected!r} or rel_tol={rel_tol!r} in _make_rel_check({name!r})")
    if (
        observed is None
        or not isinstance(observed, (int, float))
        or isinstance(observed, bool)
        or not math.isfinite(observed)
        or expected == 0.0
    ):
        return {
            "name": name,
            "kind": "rel_tol",
            "category": category,
            "observed": observed if (observed is None or (isinstance(observed, (int, float)) and not isinstance(observed, bool) and math.isfinite(observed))) else None,
            "expected": float(expected),
            "rel_delta": None,
            "tolerance": float(rel_tol),
            "passed": False,
        }
    obs_f = float(observed)
    exp_f = float(expected)
    rel = abs(obs_f - exp_f) / abs(exp_f)
    return {
        "name": name,
        "kind": "rel_tol",
        "category": category,
        "observed": obs_f,
        "expected": exp_f,
        "rel_delta": rel,
        "tolerance": float(rel_tol),
        "passed": bool(rel <= rel_tol),
    }


def _make_exact_int_check(
    name: str,
    observed: Any,
    expected: int,
    category: str = "live_archive_recomputation",
) -> Dict[str, Any]:
    """Strict non-Boolean integer equality parity check (NET-14)."""
    if type(expected) is not int:
        raise TypeError(f"Expected int for {name!r}, got {type(expected).__name__}")
    if type(observed) is bool:
        raise TypeError(f"Observed int check {name!r} rejects bool {observed!r}")
    ok = (type(observed) is int) and (observed == expected)
    return {
        "name": name,
        "kind": "exact_int",
        "category": category,
        "observed": observed if type(observed) is int else None,
        "expected": expected,
        "passed": ok,
    }


def _make_unassessed_check(
    name: str,
    reason: str,
    expected: Any = None,
    category: str = "live_archive_recomputation",
) -> Dict[str, Any]:
    """Typed UNASSESSED parity check when an upstream dependency was not served (NET-01/NET-12/NET-13)."""
    return {
        "name": name,
        "kind": "unassessed",
        "status": "UNASSESSED",
        "category": category,
        "observed": None,
        "expected": expected,
        "unassessed_reason": str(reason),
        "passed": False,
    }


def _make_bool_check(
    name: str,
    condition: bool,
    detail: Any = None,
    category: str = "live_archive_recomputation",
) -> Dict[str, Any]:
    if type(name) is not str or not name.strip():
        raise ValueError(f"Check name must be non-empty str, got {name!r}")
    if type(condition) is not bool:
        raise TypeError(f"Boolean parity check {name!r} requires strict bool condition, got {type(condition).__name__}")
    return {
        "name": name,
        "kind": "bool",
        "category": category,
        "passed": condition is True,
        "detail": detail,
    }


def resolve_overall_status(
    trap_statuses: Sequence[str],
    offline_pass: bool,
    *,
    require_nonempty_traps: bool = False,
    run_mode: str = "live",
) -> Tuple[str, int]:
    """
    Deterministic fail-closed top-level status & exit code resolver (NET-12):
      - Preflight / offline failure or missing optional deps -> exit 2
      - Dry-run mode with offline_pass=True -> ('OFFLINE_VALIDATED', 0) (never 'OK' live!)
      - Established parity failure or malformed mandatory inventory -> ('FAILED_PARITY', 3)
      - Unserved dependency / runtime ERROR / PARTIAL / empty live traps -> ('ERROR', 1)
      - Verified snapshot/fixture fallback with no higher-priority error -> ('DEGRADED_FALLBACK', 4)
      - Complete live parity with all traps OK -> ('OK', 0)
    """
    if offline_pass is not True:
        return "OFFLINE_VALIDATION_FAILED", 2
    if any(s == "MISSING_OPTIONAL_DEPENDENCY" for s in trap_statuses):
        return "MISSING_OPTIONAL_DEPENDENCY", 2
    if run_mode == "dry-run" and not require_nonempty_traps and len(trap_statuses) == 0:
        return "OFFLINE_VALIDATED", 0
    if require_nonempty_traps and len(trap_statuses) == 0:
        return "ERROR", 1
    if any(s == "FAILED_PARITY" for s in trap_statuses):
        return "FAILED_PARITY", 3
    if any(s in ("ERROR", "PARTIAL", "UNASSESSED") for s in trap_statuses):
        return "ERROR", 1
    if any(s == "DEGRADED_FALLBACK" for s in trap_statuses):
        return "DEGRADED_FALLBACK", 4
    if any(s != "OK" for s in trap_statuses):
        return "ERROR", 1
    return "OK", 0


def _reduce_trap_status(
    parity: Dict[str, Any],
    *,
    had_error: bool = False,
    had_fallback: bool = False,
    missing_dep: bool = False,
) -> str:
    """
    Canonical trap-level status reducer enforcing precedence 2 > 3 > 1 > 4 > 0 (Job 31):
      MISSING_OPTIONAL_DEPENDENCY (2) > FAILED_PARITY (3) > ERROR (1) > DEGRADED_FALLBACK (4) > OK (0).
    Established numerical mismatches or structural inventory failures ALWAYS return FAILED_PARITY
    even when a separate sub-step encountered a transport ERROR or snapshot fallback.
    """
    if missing_dep:
        return "MISSING_OPTIONAL_DEPENDENCY"
    if parity.get("established_mismatch_names") or parity.get("structural_error"):
        return "FAILED_PARITY"
    if had_error or int(parity.get("n_unassessed", 0)) > 0:
        return "ERROR"
    if had_fallback:
        return "DEGRADED_FALLBACK"
    return "OK" if parity.get("all_passed") is True else "FAILED_PARITY"


def required_mask(row: Dict[str, Any], key: str, *, signed_width: Optional[int] = None) -> int:
    """Strictly parse a required signed/unsigned archive bitmask; raise ValueError if absent or malformed."""
    val = kit._parse_u64_strict(row.get(key), signed_width=signed_width)
    if val is None:
        raise ValueError(f"Missing or malformed required bitmask: {key}")
    return val


def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for incomplete beta I_x(a, b) via modified Lentz algorithm."""
    max_iter = 200
    eps = 3.0e-12
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _reg_inc_beta(x: float, a: float, b: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    bt = math.exp(log_bt)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _beta_ppf_stdlib(q: float, a: float, b: float) -> float:
    if q <= 0.0:
        return 0.0
    if q >= 1.0:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if _reg_inc_beta(mid, a, b) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def clopper_pearson_ci95(k: int, n: int, alpha: float = 0.05) -> List[float]:
    """Exact two-sided (1 - alpha) Clopper-Pearson binomial confidence interval."""
    if n <= 0:
        return [0.0, 1.0]
    if k < 0 or k > n:
        raise ValueError(f"Invalid binomial counts k={k}, n={n}")
    lo = 0.0 if k == 0 else _beta_ppf_stdlib(alpha / 2.0, float(k), float(n - k + 1))
    hi = 1.0 if k == n else _beta_ppf_stdlib(1.0 - alpha / 2.0, float(k + 1), float(n - k))
    return [round(lo, 5), round(hi, 5)]


def _logsumexp_stdlib(log_vals: Sequence[float]) -> float:
    """Overflow/underflow-safe pure-stdlib log-sum-exp (STAT-03)."""
    if not log_vals:
        return -float("inf")
    m = max(log_vals)
    if not math.isfinite(m):
        return m
    return m + math.log(sum(math.exp(v - m) for v in log_vals))


def _format_log10_p_sci(log10_p: float) -> str:
    """Format an arbitrarily small positive probability from log10(p) without binary64 underflow."""
    if not math.isfinite(log10_p):
        return "0"
    if log10_p >= 0.0:
        return "1.0000e+00"
    exp_i = math.floor(log10_p)
    mant = 10.0 ** (log10_p - exp_i)
    return f"{mant:.4f}e{exp_i:+d}"


def fisher_exact_log_result(a: int, b: int, c: int, d: int, alternative: str = "two-sided") -> Dict[str, Any]:
    """
    Exact log-space Fisher 2x2 test preserving extreme tails below binary64
    subnormal underflow (~1e-324) without ever returning a spurious 0.0 (STAT-03).
    """
    if min(a, b, c, d) < 0:
        raise ValueError("2x2 contingency table counts must be non-negative")
    if alternative not in ("two-sided", "greater"):
        raise ValueError(f"Unsupported alternative {alternative!r}")
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    if n == 0 or (alternative == "greater" and (r1 == 0 or r2 == 0)):
        return {"p_value": 1.0, "log10_p": 0.0, "p_sci_str": "1.0000e+00", "underflowed_binary64": False}

    const = (
        math.lgamma(r1 + 1)
        + math.lgamma(r2 + 1)
        + math.lgamma(c1 + 1)
        + math.lgamma(n - c1 + 1)
        - math.lgamma(n + 1)
    )

    def _log_pmf(x: int) -> float:
        return (
            const
            - math.lgamma(x + 1)
            - math.lgamma(r1 - x + 1)
            - math.lgamma(c1 - x + 1)
            - math.lgamma(r2 - c1 + x + 1)
        )

    xmin = max(0, c1 - r2)
    xmax = min(r1, c1)
    if alternative == "greater":
        if a > xmax:
            return {"p_value": 0.0, "log10_p": None, "p_sci_str": "0", "underflowed_binary64": False}
        if a <= xmin:
            return {"p_value": 1.0, "log10_p": 0.0, "p_sci_str": "1.0000e+00", "underflowed_binary64": False}
        lps = [_log_pmf(x) for x in range(a, xmax + 1)]
    else:
        log_p_obs = _log_pmf(a)
        tol = 1.0e-12
        lps = []
        for x in range(xmin, xmax + 1):
            lp = _log_pmf(x)
            if lp <= log_p_obs + tol:
                lps.append(lp)
    log_p = min(0.0, _logsumexp_stdlib(lps))
    log10_p = log_p / math.log(10.0)
    p_val = math.exp(log_p) if log_p > -708.0 else 0.0
    underflowed = (p_val == 0.0) and math.isfinite(log_p)
    return {
        "p_value": (None if underflowed else min(1.0, max(0.0, p_val))),
        "log10_p": round(log10_p, 6),
        "p_sci_str": _format_log10_p_sci(log10_p),
        "underflowed_binary64": underflowed,
    }


def fisher_exact_two_sided_p(a: int, b: int, c: int, d: int) -> float:
    """Exact two-sided Fisher test p-value for 2x2 table [[a, b], [c, d]] (log-space stdlib)."""
    res = fisher_exact_log_result(a, b, c, d, alternative="two-sided")
    return 0.0 if res["p_value"] is None else float(res["p_value"])


def fisher_exact_greater_p(a: int, b: int, c: int, d: int) -> float:
    """Exact one-sided Fisher upper-tail p-value P(X >= a) for 2x2 table [[a, b], [c, d]] (log-space stdlib)."""
    res = fisher_exact_log_result(a, b, c, d, alternative="greater")
    return 0.0 if res["p_value"] is None else float(res["p_value"])


def mcnemar_exact_one_sided_p(cleared: int, newly_triggered: int) -> float:
    """Exact one-sided McNemar binomial p-value P(Bin(cleared+newly_triggered, 0.5) >= cleared)."""
    if cleared < 0 or newly_triggered < 0:
        raise ValueError("McNemar discordant counts must be non-negative")
    n = cleared + newly_triggered
    if n <= 0:
        return 1.0
    p_sum = 0.0
    denom = float(1 << n)
    for k in range(cleared, n + 1):
        p_sum += math.comb(n, k) / denom
    return min(1.0, max(0.0, p_sum))


def mcnemar_exact_two_sided_p(cleared: int, newly_triggered: int) -> float:
    """Exact two-sided McNemar binomial p-value for discordant pairs (cleared, newly_triggered)."""
    if cleared < 0 or newly_triggered < 0:
        raise ValueError("McNemar discordant counts must be non-negative")
    n = cleared + newly_triggered
    if n <= 0:
        return 1.0
    hi = max(cleared, newly_triggered)
    p_tail = mcnemar_exact_one_sided_p(hi, n - hi)
    return min(1.0, max(0.0, 2.0 * p_tail))


def within_star_exact_hypergeom_p(
    k_b20_list: Sequence[int],
    n_b20_list: Sequence[int],
    m_tot_list: Sequence[int],
    n_tot_list: Sequence[int],
) -> Dict[str, Any]:
    """
    Pure-stdlib EXACT-INTEGER within-star conditional permutation test (exact
    integer-combinatorial convolution of per-star hypergeometric distributions)
    under H0 that flagged epochs are randomly drawn without replacement inside
    each star. Retains all degenerate singleton strata in the exact support frame,
    computes exact rational upper/lower tails, doubled-tail two-sided p-value,
    and exact integer probability-ordered two-sided p-value with zero float
    underflow or additive-epsilon bias down to 1e-300.
    """
    if not (len(k_b20_list) == len(n_b20_list) == len(m_tot_list) == len(n_tot_list)):
        raise ValueError("within_star_exact_hypergeom_p input sequences must have identical length")
    num_dist: Dict[int, int] = {0: 1}
    tot_denom: int = 1
    k_obs: int = 0
    k_exp: float = 0.0
    n_informative: int = 0
    for kb_r, nb_r, mt_r, nt_r in zip(k_b20_list, n_b20_list, m_tot_list, n_tot_list):
        kb, nb, mt, nt = int(kb_r), int(nb_r), int(mt_r), int(nt_r)
        if nt < 0 or nb < 0 or mt < 0 or nb > nt or mt > nt:
            raise ValueError(f"Invalid hypergeometric stratum (kb={kb}, nb={nb}, mt={mt}, nt={nt})")
        lo = max(0, nb + mt - nt)
        hi = min(nb, mt)
        if not (lo <= kb <= hi):
            raise ValueError(f"Observed kb={kb} outside feasible hypergeometric support [{lo}, {hi}]")
        k_obs += kb
        if nt > 0:
            k_exp += (nb * mt) / float(nt)
        if lo == hi:
            # Degenerate singleton stratum: shift exact support by lo so k_obs stays aligned!
            if lo != 0:
                num_dist = {s + lo: c for s, c in num_dist.items()}
            continue
        n_informative += 1
        tot_denom *= math.comb(nt, nb)
        counts = {x: math.comb(mt, x) * math.comb(nt - mt, nb - x) for x in range(lo, hi + 1)}
        nd: Dict[int, int] = {}
        for s_prev, c_prev in num_dist.items():
            for x, cx in counts.items():
                nd[s_prev + x] = nd.get(s_prev + x, 0) + c_prev * cx
        num_dist = nd

    ge_num = sum(c for s, c in num_dist.items() if s >= k_obs)
    le_num = sum(c for s, c in num_dist.items() if s <= k_obs)
    obs_num = num_dist.get(k_obs, 0)
    prob_ord_num = sum(c for c in num_dist.values() if c <= obs_num)

    def _ratio(num: int, den: int) -> float:
        if num <= 0:
            return 0.0
        if num >= den:
            return 1.0
        # Exact log-space fallback if integers exceed IEEE float64 max (~1e308)
        if den.bit_length() > 1020 or num.bit_length() > 1020:
            val = math.exp(math.log(num) - math.log(den))
        else:
            val = num / float(den)
        return min(1.0, max(0.0, val))

    p_ge = _ratio(ge_num, tot_denom)
    p_le = _ratio(le_num, tot_denom)
    p_two_doubled = min(1.0, 2.0 * min(p_ge, p_le))
    p_two_prob = _ratio(prob_ord_num, tot_denom)
    return {
        "n_informative_stars": n_informative,
        "k_obs": k_obs,
        "k_expected_null": round(k_exp, 6),
        "p_one_sided_greater": p_ge,
        "p_one_sided_less": p_le,
        "p_two_sided": p_two_doubled,
        "p_two_sided_prob_ordered": p_two_prob,
    }


def mantel_haenszel_rr(
    x1_list: Sequence[int],
    n1_list: Sequence[int],
    x0_list: Sequence[int],
    n0_list: Sequence[int],
) -> Optional[float]:
    """Stratified Mantel-Haenszel relative risk RR_MH across star strata."""
    num = 0.0
    den = 0.0
    for x1, n1, x0, n0 in zip(x1_list, n1_list, x0_list, n0_list):
        nt = n1 + n0
        if nt <= 0:
            continue
        num += (x1 * n0) / nt
        den += (x0 * n1) / nt
    if den <= 0.0:
        return None
    return num / den


def adjust_multiplicity_pvalues(p_values: Sequence[float]) -> Dict[str, List[float]]:
    """
    Pure-stdlib global multiplicity adjustment returning Bonferroni, Holm-Bonferroni,
    Benjamini-Hochberg (BH-FDR), and Benjamini-Yekutieli (BY-FDR) adjusted p-values.
    """
    m = len(p_values)
    if m == 0:
        return {"bonferroni": [], "holm": [], "bh_fdr": [], "by_fdr": []}
    p = [float(v) for v in p_values]
    bonf = [min(1.0, pv * m) for pv in p]
    order = sorted(range(m), key=lambda i: p[i])

    # Holm step-down
    holm = [0.0] * m
    run_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, (m - rank) * p[idx])
        if val > run_max:
            run_max = val
        holm[idx] = run_max

    # BH step-up & BY step-up (c_m = sum_{j=1}^m 1/j)
    c_m = sum(1.0 / j for j in range(1, m + 1))
    bh = [0.0] * m
    by = [0.0] * m
    run_min_bh = 1.0
    run_min_by = 1.0
    for rank in range(m - 1, -1, -1):
        idx = order[rank]
        vb = min(1.0, (m / float(rank + 1)) * p[idx])
        vy = min(1.0, (m * c_m / float(rank + 1)) * p[idx])
        if vb < run_min_bh:
            run_min_bh = vb
        if vy < run_min_by:
            run_min_by = vy
        bh[idx] = run_min_bh
        by[idx] = run_min_by
    return {"bonferroni": bonf, "holm": holm, "bh_fdr": bh, "by_fdr": by}


def mann_whitney_u_test(
    x: Sequence[float],
    y: Sequence[float],
    alternative: str = "greater",
    force_stdlib: bool = False,
) -> Dict[str, Any]:
    """
    Tie-corrected Mann-Whitney U test. Uses scipy when available (unless force_stdlib=True);
    in pure stdlib uses exact DP enumeration when nx + ny <= 20 and there are no ties,
    falling back to tie-corrected normal approximation for larger or tied samples.
    """
    xs = [float(v) for v in x if math.isfinite(float(v))]
    ys = [float(v) for v in y if math.isfinite(float(v))]
    nx, ny = len(xs), len(ys)
    if nx == 0 or ny == 0:
        return {"n_x": nx, "n_y": ny, "u_stat": None, "p_value": None, "alternative": alternative}
    if not force_stdlib:
        try:
            from scipy.stats import mannwhitneyu  # type: ignore[import-not-found]

            res = mannwhitneyu(xs, ys, alternative=alternative)
            return {
                "n_x": nx,
                "n_y": ny,
                "u_stat": round(float(res.statistic), 4),
                "p_value": float(res.pvalue),
                "alternative": alternative,
                "backend": "scipy",
            }
        except ImportError:
            pass

    combined = [(v, 0) for v in xs] + [(v, 1) for v in ys]
    combined.sort(key=lambda t: t[0])
    n_tot = nx + ny
    r_x = 0.0
    tie_term = 0.0
    has_ties = False
    i = 0
    while i < n_tot:
        j = i + 1
        while j < n_tot and combined[j][0] == combined[i][0]:
            j += 1
        avg_rank = 0.5 * ((i + 1) + j)
        t = j - i
        if t > 1:
            has_ties = True
            tie_term += t * t * t - t
        for k in range(i, j):
            if combined[k][1] == 0:
                r_x += avg_rank
        i = j
    u_x = r_x - nx * (nx + 1) / 2.0

    # Exact stdlib DP when nx + ny <= 20 and no ties
    if n_tot <= 20 and not has_ties:
        u_int = int(round(u_x))
        # dp[k][u] = number of subsets of size k from {1..m} achieving U_subset = u
        max_u = nx * ny
        dp: List[Dict[int, int]] = [{} for _ in range(nx + 1)]
        dp[0][0] = 1
        for pos in range(n_tot):
            for k in range(min(nx - 1, pos), -1, -1):
                if not dp[k]:
                    continue
                add_u = pos - k
                dst = dp[k + 1]
                for u_cur, cnt in dp[k].items():
                    nu = u_cur + add_u
                    if nu <= max_u:
                        dst[nu] = dst.get(nu, 0) + cnt
        tot_ways = float(math.comb(n_tot, nx))
        p_ge = sum(cnt for u_v, cnt in dp[nx].items() if u_v >= u_int) / tot_ways
        p_le = sum(cnt for u_v, cnt in dp[nx].items() if u_v <= u_int) / tot_ways
        if alternative == "greater":
            p_val = p_ge
        elif alternative == "less":
            p_val = p_le
        else:
            p_val = min(1.0, 2.0 * min(p_ge, p_le))
        return {
            "n_x": nx,
            "n_y": ny,
            "u_stat": round(u_x, 4),
            "p_value": float(min(1.0, max(0.0, p_val))),
            "alternative": alternative,
            "backend": "stdlib_exact",
        }

    mu = nx * ny / 2.0
    denom_tie = float(n_tot * (n_tot - 1)) if n_tot > 1 else 1.0
    var = (nx * ny / 12.0) * ((n_tot + 1.0) - tie_term / denom_tie)
    if var <= 0.0:
        return {"n_x": nx, "n_y": ny, "u_stat": round(u_x, 4), "p_value": 1.0, "alternative": alternative, "backend": "stdlib"}
    sd = math.sqrt(var)
    if alternative == "greater":
        z = (u_x - mu - 0.5) / sd
        p_val = 0.5 * math.erfc(z / math.sqrt(2.0))
    elif alternative == "less":
        z = (u_x - mu + 0.5) / sd
        p_val = 0.5 * math.erfc(-z / math.sqrt(2.0))
    else:
        z = (abs(u_x - mu) - 0.5) / sd
        p_val = math.erfc(max(0.0, z) / math.sqrt(2.0))
    return {
        "n_x": nx,
        "n_y": ny,
        "u_stat": round(u_x, 4),
        "p_value": float(min(1.0, max(0.0, p_val))),
        "alternative": alternative,
        "backend": "stdlib",
    }


def wilcoxon_signed_rank_test(
    x: Sequence[float],
    y: Sequence[float],
    alternative: str = "greater",
    force_stdlib: bool = False,
) -> Dict[str, Any]:
    """
    Paired Wilcoxon signed-rank test. Uses exact 2^n sign-flip rank-sum enumeration
    when n_nonzero <= 20 (even with ties!) so small-sample inference (e.g. n=8, n=14)
    is exact in both scipy and pure-stdlib modes.
    """
    diffs = [
        float(a) - float(b)
        for a, b in zip(x, y)
        if math.isfinite(float(a)) and math.isfinite(float(b))
    ]
    n_pairs = len(diffs)
    n_pos = sum(1 for d in diffs if d > 0.0)
    n_neg = sum(1 for d in diffs if d < 0.0)
    nz = [d for d in diffs if d != 0.0]
    n_nz = len(nz)
    if n_nz == 0:
        return {"n_pairs": n_pairs, "n_x_gt_y": n_pos, "n_x_lt_y": n_neg, "w_stat": 0.0, "p_value": 1.0, "alternative": alternative}

    ranked = sorted((abs(d), 1 if d > 0.0 else -1) for d in nz)
    ranks: List[float] = []
    signs: List[int] = []
    w_plus = 0.0
    tie_sum = 0.0
    has_ties = False
    i = 0
    while i < n_nz:
        j = i + 1
        while j < n_nz and ranked[j][0] == ranked[i][0]:
            j += 1
        avg_r = 0.5 * ((i + 1) + j)
        t = j - i
        if t > 1:
            has_ties = True
            tie_sum += t * t * t - t
        for k in range(i, j):
            ranks.append(avg_r)
            signs.append(ranked[k][1])
            if ranked[k][1] > 0:
                w_plus += avg_r
        i = j

    # Exact DP over scaled half-integer ranks when n_nz <= 20 (exact even with ties!)
    if n_nz <= 20 and (force_stdlib or has_ties):
        scaled = [int(round(2.0 * r)) for r in ranks]
        w_obs2 = int(round(2.0 * w_plus))
        dp_w: Dict[int, int] = {0: 1}
        for sr in scaled:
            nd_w: Dict[int, int] = {}
            for s_cur, cnt in dp_w.items():
                nd_w[s_cur] = nd_w.get(s_cur, 0) + cnt
                nd_w[s_cur + sr] = nd_w.get(s_cur + sr, 0) + cnt
            dp_w = nd_w
        tot = float(1 << n_nz)
        p_ge = sum(cnt for sv, cnt in dp_w.items() if sv >= w_obs2) / tot
        p_le = sum(cnt for sv, cnt in dp_w.items() if sv <= w_obs2) / tot
        if alternative == "greater":
            p_val = p_ge
        elif alternative == "less":
            p_val = p_le
        else:
            p_val = min(1.0, 2.0 * min(p_ge, p_le))
        return {
            "n_pairs": n_pairs,
            "n_x_gt_y": n_pos,
            "n_x_lt_y": n_neg,
            "w_stat": round(w_plus, 4),
            "p_value": float(min(1.0, max(0.0, p_val))),
            "alternative": alternative,
            "backend": "stdlib_exact",
        }

    if not force_stdlib:
        try:
            from scipy.stats import wilcoxon  # type: ignore[import-not-found]

            meth = "exact" if (n_nz <= 20 and not has_ties) else "auto"
            res = wilcoxon(nz, alternative=alternative, method=meth)
            return {
                "n_pairs": n_pairs,
                "n_x_gt_y": n_pos,
                "n_x_lt_y": n_neg,
                "w_stat": round(float(res.statistic), 4),
                "p_value": float(res.pvalue),
                "alternative": alternative,
                "backend": f"scipy_{meth}",
            }
        except ImportError:
            pass

    mu = n_nz * (n_nz + 1) / 4.0
    var = (n_nz * (n_nz + 1) * (2 * n_nz + 1) - 0.5 * tie_sum) / 24.0
    if var <= 0.0:
        return {"n_pairs": n_pairs, "n_x_gt_y": n_pos, "n_x_lt_y": n_neg, "w_stat": round(w_plus, 4), "p_value": 1.0, "alternative": alternative, "backend": "stdlib"}
    sd = math.sqrt(var)
    if alternative == "greater":
        z = (w_plus - mu - 0.5) / sd
        p_val = 0.5 * math.erfc(z / math.sqrt(2.0))
    elif alternative == "less":
        z = (w_plus - mu + 0.5) / sd
        p_val = 0.5 * math.erfc(-z / math.sqrt(2.0))
    else:
        z = (abs(w_plus - mu) - 0.5) / sd
        p_val = math.erfc(max(0.0, z) / math.sqrt(2.0))
    return {
        "n_pairs": n_pairs,
        "n_x_gt_y": n_pos,
        "n_x_lt_y": n_neg,
        "w_stat": round(w_plus, 4),
        "p_value": float(min(1.0, max(0.0, p_val))),
        "alternative": alternative,
        "backend": "stdlib",
    }


def _check_unsafe_ints(obj: Any, path: str = "$") -> List[Tuple[str, int]]:
    hits: List[Tuple[str, int]] = []
    if isinstance(obj, bool):
        return hits
    if isinstance(obj, int) and abs(obj) >= (1 << 53):
        hits.append((path, obj))
    elif isinstance(obj, dict):
        for k, v in obj.items():
            hits.extend(_check_unsafe_ints(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            hits.extend(_check_unsafe_ints(v, f"{path}[{i}]"))
    return hits


# =============================================================================
# TRAP 1 CORE SOLVER: 3-REGIME DPAC + EXACT SAME-TRANSIT_ID G MATCHING
# =============================================================================
def evaluate_trap1_source_epochs(
    source_id: Any,
    transits: Sequence[Dict[str, Any]],
    isolated_min_abs_delta_mag: float = 1.25,
    neighbor_window_days: float = 0.50,
    neighbor_min_abs_delta_mag: float = 0.50,
) -> Dict[str, Any]:
    """
    Evaluate one Gaia DR4 EpochPhotometry source across Regimes 1, 2, and 3 using
    official ESA Gaia DR4 bitmasks, strict non-null mask checks, duplicate transit_id
    guards, unrounded peak selection with deterministic tie-breaking, PhotPipe Bit 12
    (xp_epoch_crowding) within-host tracking, and exact transit_id matching against clean G.
    """
    sid = kit.lossless_id(source_id)
    g_clean: Dict[str, Tuple[float, float]] = {}
    g_mags: List[float] = []
    seen_tids: set[str] = set()
    n_dup_tids = 0
    dedup_transits: List[Dict[str, Any]] = []
    for r in transits:
        tid_raw = r.get("transit_id")
        if tid_raw is None:
            continue
        tid = kit.lossless_id(tid_raw)
        if tid in seen_tids:
            n_dup_tids += 1
            continue
        seen_tids.add(tid)
        dedup_transits.append(r)

    for r in dedup_transits:
        tid = kit.lossless_id(r["transit_id"])
        gt = kit._finite(r.get("g_obs_time"))
        gm = kit._finite(r.get("g_mag"))
        gfoe = kit._finite(r.get("g_flux_over_error"))
        if gt is None or gm is None or gfoe is None:
            continue
        if not (2.0 < gm < 23.0 and gfoe >= 5.0):
            continue
        acq = kit._parse_u64_strict(r.get("transit_acq_flags"), signed_width=16)
        if acq is None or (acq & kit.GAIA_TRANSIT_ACQ_BIT12_AF_TRIM_MASK) != 0:
            continue
        pccd = r.get("phot_ccd_proc_flags")
        if not isinstance(pccd, (list, tuple)) or len(pccd) != 12:
            continue
        dec_g = kit.classify_gaia_dr4_epoch_flags(
            acq, pccd, [0, 0], "G", "hardware_clean_keep_bit7", transit_id=tid
        )
        if not dec_g["pass_regime"]:
            continue
        g_clean[tid] = (gt, gm)
        g_mags.append(gm)

    if len(g_mags) < 3:
        return {"source_id": sid, "eligible_r1": False, "n_duplicate_transit_ids": n_dup_tids, "regimes": {}}

    g_med = statistics.median(g_mags)
    regimes_out: Dict[str, Any] = {}
    regime_defs = (
        ("regime1_xp_only_v1_like", "xp_only_legacy"),
        ("regime2_hw_clean_keep_bit7", "hardware_clean_keep_bit7"),
        ("regime3_strict_all_dpac_zero", "strict_all_dpac_zero"),
    )

    eligible_r1 = False
    for rkey, kit_regime in regime_defs:
        best_peak: Optional[Dict[str, Any]] = None
        best_abs_exact = -1.0
        best_tie: Tuple[str, str] = ("", "")
        band_eligible = False
        band_clean_map: Dict[str, Tuple[float, List[Tuple[str, float, float, bool, bool]]]] = {}
        for band, t_col, m_col, f_col in (
            ("BP", "bp_obs_time", "bp_mag", "bp_flux_over_error"),
            ("RP", "rp_obs_time", "rp_mag", "rp_flux_over_error"),
        ):
            clean_pts: List[Tuple[str, float, float, bool, bool]] = []
            for r in dedup_transits:
                tid = kit.lossless_id(r["transit_id"])
                bt = kit._finite(r.get(t_col))
                bm = kit._finite(r.get(m_col))
                bfoe = kit._finite(r.get(f_col))
                if bt is None or bm is None or bfoe is None:
                    continue
                if not (2.0 < bm < 23.0 and bfoe >= 5.0):
                    continue
                acq = kit._parse_u64_strict(r.get("transit_acq_flags"), signed_width=16)
                pccd = r.get("phot_ccd_proc_flags")
                xp = r.get("xp_ccd_info_flags")
                if acq is None or not isinstance(pccd, (list, tuple)) or len(pccd) != 12:
                    continue
                if not isinstance(xp, (list, tuple)) or len(xp) != 2:
                    continue
                dec = kit.classify_gaia_dr4_epoch_flags(acq, pccd, xp, band, kit_regime)
                if not dec["pass_regime"]:
                    continue
                clean_pts.append((
                    tid, bt, bm,
                    bool(dec["bit7_5mad_outlier"]),
                    bool(dec["ccd_bit12_xp_crowding_available"]),
                ))
            if len(clean_pts) >= 5:
                band_clean_map[band] = (statistics.median(pt[2] for pt in clean_pts), clean_pts)

        bprp_med: Optional[float] = (
            band_clean_map["BP"][0] - band_clean_map["RP"][0]
            if ("BP" in band_clean_map and "RP" in band_clean_map)
            else None
        )
        for band in ("BP", "RP"):
            if band not in band_clean_map:
                continue
            band_eligible = True
            b_med, clean_pts = band_clean_map[band]
            f_band = (
                kit.estimate_band_flux_fraction_from_color(bprp_med, band)
                if bprp_med is not None
                else None
            )

            pts_for_nb = [{"mjd": pt[1], "mag": pt[2], "transit_id": pt[0]} for pt in clean_pts]
            for idx_pt, (tid, bt, bm, bit7, bit12) in enumerate(clean_pts):
                db = bm - b_med
                abs_db = abs(db)
                if abs_db < isolated_min_abs_delta_mag:
                    continue
                n_other = kit.count_other_distinct_neighbors(
                    pts_for_nb,
                    idx_pt,
                    b_med,
                    neighbor_window_days=neighbor_window_days,
                    neighbor_min_abs_delta_mag=neighbor_min_abs_delta_mag,
                )
                # T1-03: Branch (a) isolated requires n_other <= 1 (0 or 1 other same-sign neighbor)
                if n_other > 1:
                    continue
                tie_key = (bt, band, tid)
                if best_peak is None or abs_db > best_abs_exact or (abs_db == best_abs_exact and tie_key < best_tie):
                    best_abs_exact = abs_db
                    best_tie = tie_key
                    g_hit = g_clean.get(tid)
                    dg = (g_hit[1] - g_med) if g_hit is not None else None
                    pred_dg = kit.predict_delta_g_from_band(db, f_band) if f_band is not None else None
                    fixed_v, color_v = kit.decide_prism_epoch(
                        db,
                        dg,
                        pred_dg,
                        n_other,
                        isolated_min_abs_delta_mag=isolated_min_abs_delta_mag,
                    )
                    non_ev_b12 = sum(1 for pt in clean_pts if pt[0] != tid and pt[4])
                    non_ev_n = len(clean_pts) - 1
                    best_peak = {
                        "band": band,
                        "transit_id": tid,
                        "obs_time": bt,
                        "delta_band_mag": round(db, 5),
                        "abs_delta_band_mag": round(abs_db, 5),
                        "abs_delta_band_mag_exact": abs_db,
                        "n_other_neighbors": n_other,
                        "bit7_set": bit7,
                        "bit12_xp_crowding_set": bit12,
                        "non_event_bit12_count": non_ev_b12,
                        "non_event_transit_count": non_ev_n,
                        "g_matched": g_hit is not None,
                        "delta_g_mag": round(dg, 5) if dg is not None else None,
                        "pred_delta_g_mag": round(pred_dg, 5) if pred_dg is not None else None,
                        "flat_lt_0p20": (dg is not None) and (abs(dg) < 0.20),
                        "flat_lt_0p10": (dg is not None) and (abs(dg) < 0.10),
                        "fixed_verdict": fixed_v,
                        "color_verdict": color_v,
                        "flagged_fixed_branch_a": (fixed_v == "FLAG_DISCORDANT"),
                    }

        if rkey == "regime1_xp_only_v1_like":
            eligible_r1 = band_eligible
        regimes_out[rkey] = {
            "eligible": band_eligible,
            "g_median_mag": round(g_med, 4),
            "peak_spike": best_peak,
        }

    return {
        "source_id": sid,
        "eligible_r1": eligible_r1,
        "n_duplicate_transit_ids": n_dup_tids,
        "g_median_mag": round(g_med, 4),
        "regimes": regimes_out,
    }


# =============================================================================
# TRAP 2 CORE SOLVERS: 7x7 CUBIC-SPLINE & BILINEAR SHIFT + S64 BLEED DIFFERENCE
# =============================================================================
def _shift_2d_bilinear(stamp: Sequence[Sequence[float]], dx: float, dy: float) -> List[List[float]]:
    """Pure-stdlib 2D bilinear sub-pixel shift T(x - dx, y - dy) with zero padding outside stamp."""
    ny = len(stamp)
    nx = len(stamp[0])
    out = [[0.0] * nx for _ in range(ny)]
    for y in range(ny):
        sy = float(y) - dy
        if sy < 0.0 or sy > float(ny - 1):
            continue
        y0 = int(math.floor(sy))
        y1 = min(ny - 1, y0 + 1)
        fy = sy - y0
        for x in range(nx):
            sx = float(x) - dx
            if sx < 0.0 or sx > float(nx - 1):
                continue
            x0 = int(math.floor(sx))
            x1 = min(nx - 1, x0 + 1)
            fx = sx - x0
            v00 = float(stamp[y0][x0])
            v10 = float(stamp[y0][x1])
            v01 = float(stamp[y1][x0])
            v11 = float(stamp[y1][x1])
            out[y][x] = (
                (1.0 - fx) * (1.0 - fy) * v00
                + fx * (1.0 - fy) * v10
                + (1.0 - fx) * fy * v01
                + fx * fy * v11
            )
    return out


def _fit_7x7_with_shifter(
    event_stamp: Sequence[Sequence[float]],
    quiet_template: Sequence[Sequence[float]],
    pixel_err_stamp: Optional[Sequence[Sequence[float]]],
    shift_fn: Any,
    interpolator_name: str,
    search_radius_px: float = 3.0,
    coarse_step_px: float = 0.25,
    fine_step_px: float = 0.05,
    refine_nelder_mead: bool = False,
    eval_slice: Optional[Tuple[int, int, int, int]] = None,
) -> Dict[str, Any]:
    ny = len(event_stamp)
    nx = len(event_stamp[0])
    y0_e, y1_e, x0_e, x1_e = (0, ny, 0, nx) if eval_slice is None else eval_slice
    if not (0 <= y0_e < y1_e <= ny and 0 <= x0_e < x1_e <= nx):
        raise ValueError(f"Invalid eval_slice={eval_slice!r} for stamp {ny}x{nx}")
    cx = 0.5 * (x0_e + x1_e - 1)
    cy = 0.5 * (y0_e + y1_e - 1)
    ev_flat = [float(event_stamp[y][x]) for y in range(y0_e, y1_e) for x in range(x0_e, x1_e)]
    if pixel_err_stamp is not None:
        wt_flat = [1.0 / (float(pixel_err_stamp[y][x]) ** 2) for y in range(y0_e, y1_e) for x in range(x0_e, x1_e)]
    else:
        wt_flat = [1.0] * len(ev_flat)
    dx_c = [float(x) - cx for y in range(y0_e, y1_e) for x in range(x0_e, x1_e)]
    dy_c = [float(y) - cy for y in range(y0_e, y1_e) for x in range(x0_e, x1_e)]
    n_pix = len(ev_flat)
    sum_w = sum(wt_flat)

    def _fit_at(dx: float, dy: float, fix_unit_amp: bool) -> Tuple[float, float, List[float]]:
        sh = shift_fn(quiet_template, dx, dy)
        t_flat = [float(sh[y][x]) for y in range(y0_e, y1_e) for x in range(x0_e, x1_e)]
        if fix_unit_amp:
            ata = [[0.0] * 3 for _ in range(3)]
            atb = [0.0] * 3
            for k in range(n_pix):
                w = wt_flat[k]
                res = ev_flat[k] - t_flat[k]
                phi = (1.0, dx_c[k], dy_c[k])
                for i in range(3):
                    atb[i] += w * phi[i] * res
                    for j in range(3):
                        ata[i][j] += w * phi[i] * phi[j]
            sol = kit._solve_linear_system(ata, atb)
            if sol is None:
                return float("inf"), 1.0, [0.0, 0.0, 0.0]
            bg0, gx, gy = sol
            chi2 = sum(
                wt_flat[k] * ((ev_flat[k] - (t_flat[k] + bg0 + gx * dx_c[k] + gy * dy_c[k])) ** 2)
                for k in range(n_pix)
            )
            return chi2, 1.0, [bg0, gx, gy]

        ata4 = [[0.0] * 4 for _ in range(4)]
        atb4 = [0.0] * 4
        for k in range(n_pix):
            w = wt_flat[k]
            phi4 = (t_flat[k], 1.0, dx_c[k], dy_c[k])
            for i in range(4):
                atb4[i] += w * phi4[i] * ev_flat[k]
                for j in range(4):
                    ata4[i][j] += w * phi4[i] * phi4[j]
        sol4 = kit._solve_linear_system(ata4, atb4)
        if sol4 is None:
            return float("inf"), 0.0, [0.0, 0.0, 0.0]
        amp, bg0, gx, gy = sol4
        chi2 = sum(
            wt_flat[k] * ((ev_flat[k] - (amp * t_flat[k] + bg0 + gx * dx_c[k] + gy * dy_c[k])) ** 2)
            for k in range(n_pix)
        )
        return chi2, amp, [bg0, gx, gy]

    q_att, a_att, bg_att = _fit_at(0.0, 0.0, fix_unit_amp=False)

    def _search(fix_unit_amp: bool) -> Tuple[float, float, float, float, List[float]]:
        best = (float("inf"), 0.0, 0.0, 1.0, [0.0, 0.0, 0.0])
        steps = int(round(search_radius_px / coarse_step_px))
        for iy in range(-steps, steps + 1):
            dy = iy * coarse_step_px
            for ix in range(-steps, steps + 1):
                dx = ix * coarse_step_px
                q, amp, bg = _fit_at(dx, dy, fix_unit_amp=fix_unit_amp)
                if q < best[0]:
                    best = (q, dx, dy, amp, bg)
        _, bx, by, _, _ = best
        fsteps = int(round(coarse_step_px / fine_step_px)) + 1
        for iy in range(-fsteps, fsteps + 1):
            dy = by + iy * fine_step_px
            for ix in range(-fsteps, fsteps + 1):
                dx = bx + ix * fine_step_px
                q, amp, bg = _fit_at(dx, dy, fix_unit_amp=fix_unit_amp)
                if q < best[0]:
                    best = (q, dx, dy, amp, bg)
        if refine_nelder_mead:
            try:
                from scipy.optimize import minimize  # type: ignore[import-not-found]

                res = minimize(
                    lambda p: _fit_at(float(p[0]), float(p[1]), fix_unit_amp=fix_unit_amp)[0],
                    [best[1], best[2]],
                    method="Nelder-Mead",
                    options={"xatol": 1.0e-4, "fatol": 1.0e-4},
                )
                q_r, amp_r, bg_r = _fit_at(float(res.x[0]), float(res.x[1]), fix_unit_amp=fix_unit_amp)
                if q_r < best[0]:
                    best = (q_r, float(res.x[0]), float(res.x[1]), amp_r, bg_r)
            except ImportError:
                pass
        return best

    q_sh, dx_sh, dy_sh, _, bg_sh = _search(fix_unit_amp=True)
    q_sa, dx_sa, dy_sa, a_sa, bg_sa = _search(fix_unit_amp=False)
    q_red_pct = (100.0 * (q_att - q_sa) / q_att) if (math.isfinite(q_att) and q_att > 0.0) else 0.0
    rms_red_pct = (
        100.0 * (1.0 - math.sqrt(max(0.0, q_sa) / q_att))
        if (math.isfinite(q_att) and q_att > 0.0 and math.isfinite(q_sa))
        else 0.0
    )
    dof_full = max(1, n_pix - 6)
    sup_audit = kit.audit_shift_interpolation_support(ny, nx, dx_sa, dy_sa, (y0_e, y1_e, x0_e, x1_e))
    w_rms_att = math.sqrt(q_att / sum_w) if (sum_w > 0.0 and math.isfinite(q_att)) else None
    w_rms_sa = math.sqrt(q_sa / sum_w) if (sum_w > 0.0 and math.isfinite(q_sa)) else None
    return {
        "interpolator": interpolator_name,
        "parent_shape": [ny, nx],
        "eval_slice": [y0_e, y1_e, x0_e, x1_e],
        "n_pixels": n_pix,
        "dof_shift_amp_full": dof_full,
        "support_audit": sup_audit,
        "model_attenuation_only": {
            "chi2_Q": round(q_att, 4),
            "dof": max(1, n_pix - 4),
            "weighted_rms": round(w_rms_att, 6) if w_rms_att is not None else None,
            "amplitude_scale": round(a_att, 4),
            "sky_plane_bg0_gx_gy": [round(v, 4) for v in bg_att],
        },
        "model_pure_shift_unit_amplitude": {
            "chi2_Q": round(q_sh, 4),
            "dof": max(1, n_pix - 5),
            "fitted_shift_dx_dy_px": [round(dx_sh, 4), round(dy_sh, 4)],
            "sky_plane_bg0_gx_gy": [round(v, 4) for v in bg_sh],
        },
        "model_shift_and_amplitude": {
            "chi2_Q": round(q_sa, 4),
            "chi2_per_dof_full": round(q_sa / dof_full, 4),
            "weighted_rms": round(w_rms_sa, 6) if w_rms_sa is not None else None,
            "fitted_shift_dx_dy_px": [round(dx_sa, 4), round(dy_sa, 4)],
            "recovered_amplitude_scale": round(a_sa, 4),
            "sky_plane_bg0_gx_gy": [round(v, 4) for v in bg_sa],
        },
        "chi2_reduction_vs_attenuation_pct": round(q_red_pct, 2),
        "rms_reduction_vs_attenuation_pct": round(rms_red_pct, 2),
    }


def fit_tess_7x7_bilinear_shift(
    event_stamp: Sequence[Sequence[float]],
    quiet_template: Sequence[Sequence[float]],
    pixel_err_stamp: Optional[Sequence[Sequence[float]]] = None,
    search_radius_px: float = 3.0,
    coarse_step_px: float = 0.25,
    fine_step_px: float = 0.05,
    eval_slice: Optional[Tuple[int, int, int, int]] = None,
) -> Dict[str, Any]:
    """Pure-stdlib 7x7 bilinear pointing-shift forward model."""
    return _fit_7x7_with_shifter(
        event_stamp,
        quiet_template,
        pixel_err_stamp,
        _shift_2d_bilinear,
        "bilinear_2d_stdlib",
        search_radius_px=search_radius_px,
        coarse_step_px=coarse_step_px,
        fine_step_px=fine_step_px,
        eval_slice=eval_slice,
    )


def fit_tess_7x7_cubic_shift(
    event_stamp: Sequence[Sequence[float]],
    quiet_template: Sequence[Sequence[float]],
    pixel_err_stamp: Optional[Sequence[Sequence[float]]] = None,
    search_radius_px: float = 3.0,
    coarse_step_px: float = 0.25,
    fine_step_px: float = 0.05,
    boundary_mode: str = "constant",
    eval_slice: Optional[Tuple[int, int, int, int]] = None,
) -> Dict[str, Any]:
    """
    Exact Section 4.1 / Table 2 7x7 cubic-spline pointing-shift forward model
    (scipy.ndimage.shift order=3 with boundary_mode='constant' primary or 'nearest'
    sensitivity + Nelder-Mead sub-pixel refinement when scipy is available; falls
    back to toolkit Catmull-Rom bicubic in pure stdlib). Supports optional
    eval_slice=(y0, y1, x0, x1) inside larger parent stamps (e.g. 5..12 in 17x17, T2-02).
    """
    if boundary_mode not in ("constant", "nearest"):
        raise ValueError(f"Unsupported boundary_mode {boundary_mode!r}; use 'constant' or 'nearest'")
    try:
        import numpy as np  # type: ignore[import-not-found]
        from scipy.ndimage import shift as nd_shift  # type: ignore[import-not-found]

        tmpl_arr = np.asarray(quiet_template, dtype=np.float64)

        def _scipy_cubic(_t: Any, dx: float, dy: float) -> Any:
            if boundary_mode == "constant":
                return nd_shift(tmpl_arr, (dy, dx), order=3, mode="constant", cval=0.0)
            return nd_shift(tmpl_arr, (dy, dx), order=3, mode="nearest")

        return _fit_7x7_with_shifter(
            event_stamp,
            quiet_template,
            pixel_err_stamp,
            _scipy_cubic,
            f"cubic_spline_order3_{boundary_mode}_scipy",
            search_radius_px=search_radius_px,
            coarse_step_px=coarse_step_px,
            fine_step_px=fine_step_px,
            refine_nelder_mead=True,
            eval_slice=eval_slice,
        )
    except ImportError:
        return _fit_7x7_with_shifter(
            event_stamp,
            quiet_template,
            pixel_err_stamp,
            kit._shift_stamp_bicubic,
            "bicubic_catmull_rom_stdlib",
            search_radius_px=search_radius_px,
            coarse_step_px=coarse_step_px,
            fine_step_px=fine_step_px,
            eval_slice=eval_slice,
        )


def analyze_tess_s64_bleed_cutout(
    event_stamp: Sequence[Sequence[float]],
    prev_stamp: Sequence[Sequence[float]],
    target_xy: Tuple[float, float] = (7.0634, 7.2846),
) -> Dict[str, Any]:
    """
    Sector 64 15x15 adjacent-cadence difference-image bleed-column analyzer.
    Requires spatial co-location of the vertical saturated bleed column (x in [cx-3, cx-2],
    >= 5 saturated pixels > 20,000 e-/s in that west band) AND the dominant adjacent-cadence
    bleed-tip step inside the same west bleed columns, while confirming the 3x3 target core
    is disjoint and quiescent.
    """
    ny = len(event_stamp)
    nx = len(event_stamp[0])
    tx, ty = target_xy
    cx, cy = int(round(tx)), int(round(ty))
    bleed_peak = -float("inf")
    bleed_peak_xy = [0, 0]
    n_bleed_gt_2000 = 0
    west_col_sat_gt_20k = 0
    max_abs_diff = 0.0
    max_diff_val = 0.0
    max_diff_xy = [0, 0]
    ann_ev: List[float] = []
    ann_prev: List[float] = []
    quiet_right_ev: List[float] = []
    quiet_right_prev: List[float] = []
    raw_3x3_ev = 0.0
    raw_3x3_prev = 0.0
    max_in_3x3 = -float("inf")

    core_finite_count = 0
    for y in range(ny):
        for x in range(nx):
            ev = float(event_stamp[y][x])
            pv = float(prev_stamp[y][x])
            if abs(x - cx) <= 1 and abs(y - cy) <= 1:
                if not (math.isfinite(ev) and math.isfinite(pv)):
                    raise ValueError(f"Non-finite pixel inside S64 3x3 target core at ({x}, {y})")
                core_finite_count += 1
            if not (math.isfinite(ev) and math.isfinite(pv)):
                continue
            if ev > bleed_peak:
                bleed_peak = ev
                bleed_peak_xy = [x, y]
            if ev > 2000.0:
                n_bleed_gt_2000 += 1
            if (cx - 3 <= x <= cx - 2) and ev > 20000.0:
                west_col_sat_gt_20k += 1
            diff = ev - pv
            if abs(diff) > max_abs_diff:
                max_abs_diff = abs(diff)
                max_diff_val = diff
                max_diff_xy = [x, y]
            r = math.hypot(float(x) - tx, float(y) - ty)
            if 2.0 <= r <= 3.5:
                ann_ev.append(ev)
                ann_prev.append(pv)
            if x >= cx + 2 and r >= 3.5:
                quiet_right_ev.append(ev)
                quiet_right_prev.append(pv)
            if abs(x - cx) <= 1 and abs(y - cy) <= 1:
                raw_3x3_ev += ev
                raw_3x3_prev += pv
                if ev > max_in_3x3:
                    max_in_3x3 = ev

    if core_finite_count != 9 or raw_3x3_prev <= 0.0:
        raise ValueError(f"Invalid S64 3x3 target core: finite_px={core_finite_count}, raw_3x3_prev={raw_3x3_prev}")
    diff_3x3 = raw_3x3_ev - raw_3x3_prev
    diff_3x3_pct = 100.0 * diff_3x3 / raw_3x3_prev
    ann_ev_mean = statistics.fmean(ann_ev) if ann_ev else 0.0
    ann_prev_mean = statistics.fmean(ann_prev) if ann_prev else 0.0
    ann_ev_med = statistics.median(ann_ev) if ann_ev else 0.0
    ann_prev_med = statistics.median(ann_prev) if ann_prev else 0.0
    qr_ev_med = statistics.median(quiet_right_ev) if quiet_right_ev else 0.0
    qr_prev_med = statistics.median(quiet_right_prev) if quiet_right_prev else 0.0
    net_3x3_unmasked_ev = raw_3x3_ev - 9.0 * ann_ev_mean
    net_3x3_unmasked_med_ev = raw_3x3_ev - 9.0 * ann_ev_med
    net_3x3_quiet_ev = raw_3x3_ev - 9.0 * qr_ev_med
    net_3x3_quiet_prev = raw_3x3_prev - 9.0 * qr_prev_med
    net_quiet_ratio = (net_3x3_quiet_ev / net_3x3_quiet_prev) if net_3x3_quiet_prev > 0.0 else None

    bleed_col_aligned = (cx - 3 <= bleed_peak_xy[0] <= cx - 2)
    diff_step_in_west_bleed = (cx - 3 <= max_diff_xy[0] <= cx - 2)
    # T2-04: Unclipped full-stamp 4-connected BFS component of saturated pixels (>20,000 e-/s)
    # containing the global bright peak bleed_peak_xy (NEVER artificially clipped to 2 columns!).
    all_sat_coords = {
        (x, y)
        for y in range(ny)
        for x in range(nx)
        if math.isfinite(float(event_stamp[y][x])) and float(event_stamp[y][x]) > 20000.0
    }
    pk_tuple = (bleed_peak_xy[0], bleed_peak_xy[1])
    comp_px: set[Tuple[int, int]] = set()
    if pk_tuple in all_sat_coords:
        stack = [pk_tuple]
        comp_px.add(pk_tuple)
        while stack:
            ux_c, uy_c = stack.pop()
            for nx_c, ny_c in ((ux_c - 1, uy_c), (ux_c + 1, uy_c), (ux_c, uy_c - 1), (ux_c, uy_c + 1)):
                if (nx_c, ny_c) in all_sat_coords and (nx_c, ny_c) not in comp_px:
                    comp_px.add((nx_c, ny_c))
                    stack.append((nx_c, ny_c))
    comp_sorted = sorted(comp_px, key=lambda q: (q[1], q[0]))
    comp_cols = sorted({p[0] for p in comp_px})
    comp_rows_sorted = sorted({p[1] for p in comp_px})
    comp_bbox = (
        [min(p[0] for p in comp_px), max(p[0] for p in comp_px), min(p[1] for p in comp_px), max(p[1] for p in comp_px)]
        if comp_px
        else None
    )
    comp_bbox_capacity = (
        (comp_bbox[1] - comp_bbox[0] + 1) * (comp_bbox[3] - comp_bbox[2] + 1)
        if comp_bbox is not None
        else 0
    )
    comp_in_cols_345 = sorted((p for p in comp_px if cx - 4 <= p[0] <= cx - 2), key=lambda q: (q[1], q[0]))
    comp_in_cols_45 = sorted((p for p in comp_px if cx - 3 <= p[0] <= cx - 2), key=lambda q: (q[1], q[0]))
    comp_target_3x3_overlap = sorted(
        (p for p in comp_px if abs(p[0] - cx) <= 1 and abs(p[1] - cy) <= 1),
        key=lambda q: (q[1], q[0]),
    )
    comp_touches_edge = any(p[0] in (0, nx - 1) or p[1] in (0, ny - 1) for p in comp_px)
    max_consec_rows = 0
    cur_consec = 0
    prev_r: Optional[int] = None
    for ry in comp_rows_sorted:
        cur_consec = (cur_consec + 1) if (prev_r is not None and ry == prev_r + 1) else 1
        if cur_consec > max_consec_rows:
            max_consec_rows = cur_consec
        prev_r = ry
    diff_xy_t = (max_diff_xy[0], max_diff_xy[1])
    diff_touches_peak_comp = any(
        abs(diff_xy_t[0] - px_c) + abs(diff_xy_t[1] - py_c) <= 1 for (px_c, py_c) in comp_px
    )
    vertical_column_connected = (len(comp_px) >= 5) and (max_consec_rows >= 5) and diff_touches_peak_comp
    min_diff_val = float("inf")
    min_diff_xy = [0, 0]
    diff_15x15: List[List[float]] = []
    for y in range(ny):
        row_d: List[float] = []
        for x in range(nx):
            dv = float(event_stamp[y][x]) - float(prev_stamp[y][x])
            row_d.append(round(dv, 4) if math.isfinite(dv) else 0.0)
            if math.isfinite(dv) and dv < min_diff_val:
                min_diff_val = dv
                min_diff_xy = [x, y]
        diff_15x15.append(row_d)
    tip_ev = float(event_stamp[9][5]) if (ny > 9 and nx > 5) else None
    tip_pv = float(prev_stamp[9][5]) if (ny > 9 and nx > 5) else None
    tip_diff_prev = (tip_ev - tip_pv) if (tip_ev is not None and tip_pv is not None) else None
    return {
        "stamp_shape": [ny, nx],
        "bleed_peak_e_per_s_px": round(bleed_peak, 4),
        "bleed_peak_xy_px": bleed_peak_xy,
        "min_diff_prev_e_per_s_px": round(min_diff_val, 4) if math.isfinite(min_diff_val) else None,
        "min_diff_prev_xy_px": min_diff_xy,
        "tip_y9_x5_event_e_per_s": round(tip_ev, 4) if tip_ev is not None else None,
        "tip_y9_x5_prev_e_per_s": round(tip_pv, 4) if tip_pv is not None else None,
        "tip_y9_x5_diff_prev_e_per_s": round(tip_diff_prev, 4) if tip_diff_prev is not None else None,
        "diff_event_minus_prev_15x15": diff_15x15,
        "bleed_column_aligned_west_2_to_3_px": bleed_col_aligned,
        "west_column_saturated_pixels_gt_20k": west_col_sat_gt_20k,
        "full_stamp_saturated_pixels_gt_20k": len(all_sat_coords),
        "peak_connected_component_size_px": len(comp_px),
        "peak_connected_component_bbox_xmin_xmax_ymin_ymax": comp_bbox,
        "peak_connected_component_bbox_capacity_px": comp_bbox_capacity,
        "peak_connected_component_cols_x": comp_cols,
        "peak_connected_component_rows_y": comp_rows_sorted,
        "peak_connected_component_consecutive_rows": max_consec_rows,
        "peak_connected_component_pixels_xy": [[x, y] for x, y in comp_sorted],
        "peak_component_in_cols_3_4_5_count": len(comp_in_cols_345),
        "peak_component_in_cols_4_5_count": len(comp_in_cols_45),
        "peak_component_target_3x3_overlap_count": len(comp_target_3x3_overlap),
        "peak_component_touches_cutout_edge": comp_touches_edge,
        "diff_max_step_in_west_bleed_cols": diff_step_in_west_bleed,
        "n_pixels_gt_2000_e_per_s": n_bleed_gt_2000,
        "target_3x3_max_pixel_e_per_s": round(max_in_3x3, 4) if math.isfinite(max_in_3x3) else None,
        "adjacent_diff_max_step_e_per_s_px": round(max_diff_val, 4),
        "adjacent_diff_max_step_xy_px": max_diff_xy,
        "unmasked_inner_annulus_mean_prev_e_per_s_px": round(ann_prev_mean, 4),
        "unmasked_inner_annulus_mean_event_e_per_s_px": round(ann_ev_mean, 4),
        "unmasked_inner_annulus_median_prev_e_per_s_px": round(ann_prev_med, 4),
        "unmasked_inner_annulus_median_event_e_per_s_px": round(ann_ev_med, 4),
        "raw_3x3_prev_e_per_s": round(raw_3x3_prev, 4),
        "raw_3x3_event_e_per_s": round(raw_3x3_ev, 4),
        "adjacent_3x3_raw_diff_e_per_s": round(diff_3x3, 4),
        "adjacent_3x3_raw_diff_pct": round(diff_3x3_pct, 4),
        "net_3x3_unmasked_annulus_event_e_per_s": round(net_3x3_unmasked_ev, 4),
        "net_3x3_unmasked_annulus_median_event_e_per_s": round(net_3x3_unmasked_med_ev, 4),
        "net_3x3_quiet_right_half_event_e_per_s": round(net_3x3_quiet_ev, 4),
        "net_3x3_quiet_right_half_ratio_vs_prev": round(net_quiet_ratio, 5) if net_quiet_ratio is not None else None,
        "bleed_column_culprit_confirmed": (
            bleed_col_aligned
            and vertical_column_connected
            and diff_step_in_west_bleed
            and (len(comp_target_3x3_overlap) == 0)
            and (bleed_peak > 50000.0)
            and (abs(max_diff_val) > 2000.0)
            and (abs(diff_3x3_pct) < 1.0)
        ),
    }


# =============================================================================
# TRAP 5 CORE SOLVER: 675-CONFIGURATION 4-FACTOR UNWISE W3 ENVELOPE
# =============================================================================
def compute_unwise_w3_675_envelope(
    img_patch: Sequence[Sequence[float]],
    invvar_patch: Sequence[Sequence[float]],
    target_xy: Tuple[float, float],
    gal_xy: Tuple[float, float],
    photosphere_frac: float = 0.1967,
    pixscale_arcsec: float = 2.75,
    nominal_fwhm_arcsec: float = 6.5,
    fit_radius_px: Optional[float] = None,
) -> Dict[str, Any]:
    """
    Pure-stdlib 675-configuration 4-factor weighted least-squares unWISE W3 deblending
    envelope (default fit_radius_px=None fits the full 17x17 cutout matching Section 7.3):
      5 PSF widths (0.8..1.2x) x 3 galaxy morphologies (1.00, 1.15, 1.30x)
      x 15 galaxy-centroid shifts ([-0.5, -0.3, 0, +0.3, +0.5] arcsec along target-galaxy
      axis x [-0.3, 0, +0.3] arcsec perpendicular, holding Gaia DR4 star fixed)
      x 3 sky models (annulus fixed, free constant, free tilted plane) = 675 configs.
    """
    ny = len(img_patch)
    nx = len(img_patch[0])
    tx, ty = target_xy
    gx, gy = gal_xy
    dx_ax, dy_ax = gx - tx, gy - ty
    dnorm = math.hypot(dx_ax, dy_ax)
    if dnorm <= 1.0e-9:
        raise ValueError("Target and galaxy positions must be distinct")
    ux, uy = dx_ax / dnorm, dy_ax / dnorm
    px_u, py_u = -uy, ux

    ann_vals: List[float] = []
    xf: List[float] = []
    yf: List[float] = []
    yv: List[float] = []
    wv: List[float] = []
    for y in range(ny):
        for x in range(nx):
            val = float(img_patch[y][x])
            iv = float(invvar_patch[y][x])
            if not (math.isfinite(val) and math.isfinite(iv) and iv > 0.0):
                continue
            r = math.hypot(float(x) - tx, float(y) - ty)
            if 6.0 <= r <= 10.0:
                ann_vals.append(val)
            if fit_radius_px is None or r <= fit_radius_px:
                xf.append(float(x))
                yf.append(float(y))
                yv.append(val)
                wv.append(iv)

    if not ann_vals:
        raise ValueError("Missing valid unWISE W3 sky annulus pixels")
    ann_sky = statistics.median(ann_vals)
    n_fit = len(yv)
    if n_fit < 10:
        raise ValueError(f"Insufficient valid unWISE W3 fit pixels: {n_fit}")

    sig_nom = (nominal_fwhm_arcsec / pixscale_arcsec) / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    host_fracs: List[float] = []
    gal_fracs: List[float] = []
    stat_sigmas: List[float] = []
    baseline: Optional[Dict[str, Any]] = None
    max_ul95_cfg: Optional[Dict[str, Any]] = None
    slice_psf_hf: List[float] = []
    slice_sky_hf: List[float] = []
    slice_cent03_hf: List[float] = []
    slice_cent05_hf: List[float] = []
    slice_gal_hf: Dict[float, float] = {}
    z95_one_sided = 1.6448536269514722

    grid_axes = {
        "wf": [0.8, 0.9, 1.0, 1.1, 1.2],
        "gal_morph_mult": [1.0, 1.15, 1.30],
        "shift_par_arcsec": [-0.5, -0.3, 0.0, 0.3, 0.5],
        "shift_perp_arcsec": [-0.3, 0.0, 0.3],
        "sky_mode": ["ann_fixed", "free_const", "free_plane"],
    }
    n_expected_configs = 5 * 3 * 5 * 3 * 3  # 675
    seen_grid_keys: set[Tuple[float, float, float, float, str]] = set()
    dropped_configs: List[Dict[str, Any]] = []
    n_weak_denom = 0
    max_ul95_exact: Optional[float] = None
    z95_two_sided = 1.959963984540054

    for wf in grid_axes["wf"]:
        st = sig_nom * wf
        inv2_st2 = -0.5 / (st * st)
        pt_raw = [math.exp(inv2_st2 * ((xf[k] - tx) ** 2 + (yf[k] - ty) ** 2)) for k in range(n_fit)]
        pt_sum = sum(pt_raw)
        pt = [v / pt_sum for v in pt_raw]
        for gm in grid_axes["gal_morph_mult"]:
            sg = sig_nom * wf * gm
            inv2_sg2 = -0.5 / (sg * sg)
            for s_par_as in grid_axes["shift_par_arcsec"]:
                for s_perp_as in grid_axes["shift_perp_arcsec"]:
                    gx_s = gx + (s_par_as * ux + s_perp_as * px_u) / pixscale_arcsec
                    gy_s = gy + (s_par_as * uy + s_perp_as * py_u) / pixscale_arcsec
                    pg_raw = [math.exp(inv2_sg2 * ((xf[k] - gx_s) ** 2 + (yf[k] - gy_s) ** 2)) for k in range(n_fit)]
                    pg_sum = sum(pg_raw)
                    pg = [v / pg_sum for v in pg_raw]
                    for sky_mode in grid_axes["sky_mode"]:
                        gkey = (wf, gm, s_par_as, s_perp_as, sky_mode)
                        if gkey in seen_grid_keys:
                            raise ValueError(f"Duplicate W3 grid key detected: {gkey!r}")
                        seen_grid_keys.add(gkey)
                        if sky_mode == "ann_fixed":
                            n_par = 2
                            rhs = [yv[k] - ann_sky for k in range(n_fit)]
                        elif sky_mode == "free_const":
                            n_par = 3
                            rhs = yv
                        else:
                            n_par = 5
                            rhs = yv

                        ata = [[0.0] * n_par for _ in range(n_par)]
                        atb = [0.0] * n_par
                        for k in range(n_fit):
                            w = wv[k]
                            if n_par == 2:
                                phi = (pt[k], pg[k])
                            elif n_par == 3:
                                phi = (pt[k], pg[k], 1.0)
                            else:
                                phi = (pt[k], pg[k], 1.0, xf[k] - tx, yf[k] - ty)
                            rk = rhs[k]
                            for i in range(n_par):
                                wpi = w * phi[i]
                                atb[i] += wpi * rk
                                for j in range(i, n_par):
                                    ata[i][j] += wpi * phi[j]
                        for i in range(n_par):
                            for j in range(i):
                                ata[i][j] = ata[j][i]

                        cov = kit._invert_small_matrix(ata)
                        if cov is None:
                            dropped_configs.append({"key": list(gkey), "reason": "singular_covariance"})
                            continue
                        beta = [sum(cov[i][j] * atb[j] for j in range(n_par)) for i in range(n_par)]
                        ft, fg = beta[0], beta[1]
                        tot = ft + fg
                        var_tot = cov[0][0] + 2.0 * cov[0][1] + cov[1][1]
                        if not (math.isfinite(tot) and tot > 0.0 and math.isfinite(var_tot) and var_tot >= 0.0):
                            dropped_configs.append({"key": list(gkey), "reason": "nonpositive_total_or_invalid_var"})
                            continue
                        se_tot = math.sqrt(max(0.0, var_tot))
                        if (tot - z95_two_sided * se_tot) <= 0.0:
                            n_weak_denom += 1
                        hf = ft / tot
                        gf = fg / tot
                        g0 = fg / (tot * tot)
                        g1 = -ft / (tot * tot)
                        var_hf = (
                            g0 * g0 * cov[0][0]
                            + 2.0 * g0 * g1 * cov[0][1]
                            + g1 * g1 * cov[1][1]
                        )
                        if not (math.isfinite(var_hf) and var_hf >= 0.0):
                            dropped_configs.append({"key": list(gkey), "reason": "invalid_ratio_variance"})
                            continue
                        hf_se = math.sqrt(max(1.0e-18, var_hf))
                        z_ex = (hf - photosphere_frac) / hf_se
                        ul95_fstar = (hf + z95_one_sided * hf_se) / photosphere_frac
                        host_fracs.append(hf)
                        gal_fracs.append(gf)
                        stat_sigmas.append(z_ex)
                        if max_ul95_exact is None or ul95_fstar > max_ul95_exact:
                            max_ul95_exact = ul95_fstar
                            max_ul95_cfg = {
                                "wf": wf,
                                "gal_morph_mult": gm,
                                "shift_par_arcsec": s_par_as,
                                "shift_perp_arcsec": s_perp_as,
                                "sky_mode": sky_mode,
                                "host_flux_fraction": round(hf, 5),
                                "host_fraction_stat_se": round(hf_se, 5),
                                "host_excess_stat_only_sigma": round(z_ex, 4),
                                "ul95_total_host_fstar": round(ul95_fstar, 4),
                                "ul95_total_host_fstar_exact": ul95_fstar,
                                "ul95_fainter_photosphere_plus_0p3mag": round(ul95_fstar * (10.0 ** 0.12), 4),
                                "ul95_fainter_photosphere_plus_0p5mag": round(ul95_fstar * (10.0 ** 0.20), 4),
                            }
                        if (
                            gm == 1.0
                            and s_par_as == 0.0
                            and s_perp_as == 0.0
                            and sky_mode == "free_plane"
                        ):
                            slice_psf_hf.append(hf)
                        if (
                            wf == 1.0
                            and gm == 1.0
                            and s_par_as == 0.0
                            and s_perp_as == 0.0
                        ):
                            slice_sky_hf.append(hf)
                        if (
                            wf == 1.0
                            and gm == 1.0
                            and s_perp_as == 0.0
                            and sky_mode == "free_plane"
                        ):
                            if s_par_as in (-0.3, 0.0, 0.3):
                                slice_cent03_hf.append(hf)
                            if s_par_as in (-0.5, 0.0, 0.5):
                                slice_cent05_hf.append(hf)
                        if (
                            wf == 1.0
                            and s_par_as == 0.0
                            and s_perp_as == 0.0
                            and sky_mode == "free_plane"
                        ):
                            slice_gal_hf[gm] = hf
                        if (
                            wf == 1.0
                            and gm == 1.0
                            and s_par_as == 0.0
                            and s_perp_as == 0.0
                            and sky_mode == "free_plane"
                        ):
                            se_ft = math.sqrt(max(1.0e-18, cov[0][0]))
                            se_fg = math.sqrt(max(1.0e-18, cov[1][1]))
                            rho = cov[0][1] / (se_ft * se_fg)
                            baseline = {
                                "host_flux_dn": round(ft, 4),
                                "host_flux_se_dn": round(se_ft, 4),
                                "galaxy_flux_dn": round(fg, 4),
                                "galaxy_flux_se_dn": round(se_fg, 4),
                                "flux_anticorrelation_rho": round(rho, 4),
                                "galaxy_flux_fraction": round(gf, 4),
                                "host_flux_fraction": round(hf, 4),
                                "host_fraction_stat_se": round(hf_se, 4),
                                "host_excess_stat_only_sigma": round(z_ex, 4),
                                "ul95_total_host_fstar": round(ul95_fstar, 4),
                            }

    one_factor_slices: Dict[str, Any] = {}
    if baseline is not None:
        base_hf_v = float(baseline["host_flux_fraction"])
        if slice_psf_hf:
            one_factor_slices["psf_fwhm_0p8x_to_1p2x_half_span"] = round(0.5 * (max(slice_psf_hf) - min(slice_psf_hf)), 5)
            one_factor_slices["psf_fwhm_0p8x_to_1p2x_min_max"] = [round(min(slice_psf_hf), 5), round(max(slice_psf_hf), 5)]
        if slice_sky_hf:
            one_factor_slices["sky_background_3models_half_span"] = round(0.5 * (max(slice_sky_hf) - min(slice_sky_hf)), 5)
            one_factor_slices["sky_background_3models_min_max"] = [round(min(slice_sky_hf), 5), round(max(slice_sky_hf), 5)]
        if slice_cent03_hf:
            one_factor_slices["galaxy_centroid_along_axis_pm_0p3as_half_span"] = round(0.5 * (max(slice_cent03_hf) - min(slice_cent03_hf)), 5)
            one_factor_slices["galaxy_centroid_along_axis_pm_0p3as_min_max"] = [round(min(slice_cent03_hf), 5), round(max(slice_cent03_hf), 5)]
        if slice_cent05_hf:
            one_factor_slices["galaxy_centroid_along_axis_pm_0p5as_half_span"] = round(0.5 * (max(slice_cent05_hf) - min(slice_cent05_hf)), 5)
            one_factor_slices["galaxy_centroid_along_axis_pm_0p5as_min_max"] = [round(min(slice_cent05_hf), 5), round(max(slice_cent05_hf), 5)]
        if 1.0 in slice_gal_hf and 1.30 in slice_gal_hf:
            one_factor_slices["galaxy_extended_1p0x_to_1p30x_shift"] = round(slice_gal_hf[1.30] - slice_gal_hf[1.0], 5)
            one_factor_slices["galaxy_extended_1p0x_to_1p30x_values"] = {str(k): round(v, 5) for k, v in sorted(slice_gal_hf.items())}

    return {
        "n_configurations": len(host_fracs),
        "n_expected_configurations": n_expected_configs,
        "n_unique_grid_keys": len(seen_grid_keys),
        "n_dropped": len(dropped_configs),
        "dropped_configs": dropped_configs,
        "n_weak_denominator": n_weak_denom,
        "grid_complete": (len(host_fracs) == n_expected_configs and len(dropped_configs) == 0 and len(seen_grid_keys) == n_expected_configs and n_weak_denom == 0),
        "grid_axes": grid_axes,
        "n_fit_pixels": n_fit,
        "annulus_sky_dn": round(ann_sky, 4),
        "baseline_wf1p0_point_gal_0shift_free_plane": baseline,
        "max_ul95_total_host_fstar_config": max_ul95_cfg,
        "one_factor_slices_from_grid": one_factor_slices,
        "host_fraction_min_med_max": [
            round(min(host_fracs), 4),
            round(statistics.median(host_fracs), 4),
            round(max(host_fracs), 4),
        ] if host_fracs else [],
        "galaxy_fraction_min_med_max": [
            round(min(gal_fracs), 4),
            round(statistics.median(gal_fracs), 4),
            round(max(gal_fracs), 4),
        ] if gal_fracs else [],
        "stat_only_host_excess_sigma_min_max": [
            round(min(stat_sigmas), 4),
            round(max(stat_sigmas), 4),
        ] if stat_sigmas else [],
    }


# =============================================================================
# TRAP 4 SECTION 6.4 SOLVERS: PAIRED LOO KEPLERIAN PURITY (h < 0.85) & VIZIER
# =============================================================================
def solve_kepler_eccentric_anomaly(mean_anom_rad: float, ecc: float) -> float:
    """Solve Kepler's equation E - e*sin(E) = M in pure stdlib via Newton-Raphson."""
    if not (0.0 <= ecc < 1.0):
        raise ValueError(f"Eccentricity must be in [0, 1), got {ecc}")
    m = math.remainder(mean_anom_rad, 2.0 * math.pi)
    ea = m if ecc < 0.8 else (math.pi if m >= 0.0 else -math.pi)
    for _ in range(30):
        f = ea - ecc * math.sin(ea) - m
        fp = 1.0 - ecc * math.cos(ea)
        step = f / fp
        ea -= step
        if abs(step) < 1.0e-12:
            break
    return ea


def _kepler_design_row(time_d: float, period_d: float, ecc: float, t_peri_tcb_d: float) -> Tuple[float, float, float]:
    """Fixed-ephemeris Keplerian RV basis (1, cos(nu), sin(nu)) -> linear in (gamma, A, B)."""
    m_rad = 2.0 * math.pi * ((time_d - t_peri_tcb_d) / period_d)
    ea = solve_kepler_eccentric_anomaly(m_rad, ecc)
    cos_e = math.cos(ea)
    sin_e = math.sin(ea)
    denom = 1.0 - ecc * cos_e
    cos_nu = (cos_e - ecc) / denom
    sin_nu = (math.sqrt(max(0.0, 1.0 - ecc * ecc)) * sin_e) / denom
    return (1.0, cos_nu, sin_nu)


def fit_fixed_ephemeris_keplerian_rv(
    times_d: Sequence[float],
    rvs: Sequence[float],
    rv_errs: Sequence[float],
    period_d: float,
    ecc: float,
    t_peri_tcb_d: float,
    loo_leverage_max: float = LOO_LEVERAGE_MAX,
) -> Optional[Dict[str, Any]]:
    """
    Weighted linear least-squares fit of v(t) = gamma + A*cos(nu) + B*sin(nu)
    at fixed astrometric ephemeris (P, e, t_peri_tcb_d), matching Section 6.4 (REL-04, RV-08):
      - Scale-invariant column-pivoted Householder QR solver (kit.solve_wls_qr)
      - Strictly positive finite radial_velocity_error > 0 (NO artificial error floor, Job 04!)
      - Exact strict LOO leverage gate h_ii < 0.85 (h == 0.85 excluded from LOO stats)
      - Records scaled and original conditioning separately alongside rank.
    """
    n = len(times_d)
    if n < 5 or period_d <= 0.0 or not (0.0 <= ecc < 1.0):
        return None
    if len(rvs) != n or len(rv_errs) != n:
        return None
    rows = [_kepler_design_row(float(t), period_d, ecc, t_peri_tcb_d) for t in times_d]
    ys = [kit._finite(y) for y in rvs]
    sigs = [kit._finite(e) for e in rv_errs]
    if any((y is None) or (s is None) or (s <= 0.0) for y, s in zip(ys, sigs)):
        return None
    ws = [1.0 / (float(s) * float(s)) for s in sigs]
    if any((not math.isfinite(w)) or w <= 0.0 for w in ws):
        return None

    qr = kit.solve_wls_qr(rows, ys, ws)
    if qr is None:
        return None
    beta = qr["beta"]
    cov = qr["cov"]

    in_res: List[float] = []
    loo_valid: List[bool] = []
    loo_leverage: List[float] = []
    loo_res: List[Optional[float]] = []
    loo_pred_se: List[Optional[float]] = []
    chi2 = 0.0
    for k in range(n):
        phi = rows[k]
        pred = beta[0] * phi[0] + beta[1] * phi[1] + beta[2] * phi[2]
        r_k = ys[k] - pred
        in_res.append(r_k)
        chi2 += ws[k] * r_k * r_k
        quad = sum(phi[i] * cov[i][j] * phi[j] for i in range(3) for j in range(3))
        h_kk = ws[k] * max(0.0, quad)
        loo_leverage.append(h_kk)
        if math.isfinite(h_kk) and h_kk < loo_leverage_max:
            loo_valid.append(True)
            loo_res.append(r_k / (1.0 - h_kk))
            loo_pred_se.append(sigs[k] / math.sqrt(1.0 - h_kk))
        else:
            loo_valid.append(False)
            loo_res.append(None)
            loo_pred_se.append(None)

    rms = math.sqrt(sum(r * r for r in in_res) / n)
    rms_dof = math.sqrt(sum(r * r for r in in_res) / max(1, n - 3))
    chi2_nu = chi2 / max(1, n - 3)
    k1 = math.hypot(beta[1], beta[2])
    fm_spec = G_MSUN_KMS_D * period_d * (k1 ** 3) * ((1.0 - ecc * ecc) ** 1.5)
    return {
        "n": n,
        "rank": qr["rank"],
        "beta": beta,
        "cov": cov,
        "intercept_kms": round(beta[0], 4),
        "gamma_kms": round(beta[0] - ecc * beta[1], 4),
        "k1_kms_exact": k1,
        "fm_spec_msun_exact": fm_spec,
        "rms_kms_exact": rms,
        "rms_dof_kms_exact": rms_dof,
        "chi2_nu_exact": chi2_nu,
        "k1_kms": round(k1, 4),
        "fm_spec_msun": round(fm_spec, 5),
        "rms_kms": round(rms, 4),
        "rms_dof_kms": round(rms_dof, 4),
        "chi2_nu": round(chi2_nu, 4),
        "cond_scaled": round(float(qr["cond_scaled"]), 4),
        "cond_orig": round(float(qr["cond_orig"]), 4),
        "cond_proxy": round(float(qr["cond_scaled"]), 2),
        "loo_leverage": loo_leverage,
        "loo_valid": loo_valid,
        "loo_residuals_kms": loo_res,
        "loo_pred_se_kms": loo_pred_se,
    }


def _split_chrono_v128(
    all_rows: Sequence[Tuple[float, float, float, Optional[float]]],
    cln_rows: Sequence[Tuple[float, float, float, Optional[float]]],
) -> Tuple[List[Tuple[float, float, float, Optional[float]]], List[Tuple[float, float, float, Optional[float]]], List[Tuple[float, float, float, Optional[float]]], float, int]:
    """
    Deterministic v1.2.8 chronological 55%/45% split (RV-15):
      - Sort all valid epochs in ascending time order (ties broken stably by RV, error).
      - Take k = floor(0.55 * N_valid); if k falls inside a tied timestamp group,
        back up strictly before that tied timestamp group so tied visits are never split.
      - Partition all_rows and cln_rows by strict comparison against cutoff.
    """
    ordered = sorted(all_rows, key=lambda r: (float(r[0]), float(r[1]), float(r[2])))
    n_ord = len(ordered)
    k = int(math.floor(0.55 * n_ord))
    if 0 < k < n_ord and float(ordered[k - 1][0]) == float(ordered[k][0]):
        t_tie = float(ordered[k][0])
        while k > 0 and float(ordered[k - 1][0]) == t_tie:
            k -= 1
    if k <= 0:
        return [], [], list(cln_rows), float("-inf"), 0
    cutoff = float(ordered[k - 1][0])
    tr_all = [r for r in ordered if float(r[0]) <= cutoff]
    tr_cln = [r for r in cln_rows if float(r[0]) <= cutoff]
    te_common = [r for r in cln_rows if float(r[0]) > cutoff]
    return tr_all, tr_cln, te_common, cutoff, k


def chrono_predictive_q_common_audited(
    all_rows: Sequence[Tuple[float, float, float, Optional[float]]],
    cln_rows: Sequence[Tuple[float, float, float, Optional[float]]],
    period_d: float,
    ecc: float,
    t_peri_tcb_d: float,
    split_rule: str = "v128_floor_no_tie_split",
) -> Dict[str, Any]:
    """
    Audited common-evaluation-set 55%/45% chronological predictive_Q (RV-05, RV-15, RV-16):
      - Logs exact fixed first-failure attrition reason plus secondary reasons.
      - Uses ONE chronological split, ONE identical future clear test set `te_common`,
        and ONE shared constant baseline `mu_const` (inverse-variance all-valid training mean
        for v1.2.8; legacy clean-training mean only when split_rule='legacy_round_clean_mu').
      - Computes BOTH v=1 equal-epoch primary Q AND v=1/sigma^2 precision-weighted sensitivity Q
        for keep-all, hard-excision, and all three soft-downweighting arms.
    """
    secondary: List[str] = []
    if len(cln_rows) < 8:
        return {"status": "EXCLUDED", "reason": "lt_8_clean", "secondary_reasons": [], "n_cln": len(cln_rows)}

    if split_rule == "legacy_round_clean_mu":
        ordered = sorted(all_rows, key=lambda r: float(r[0]))
        k = max(4, int(round(0.55 * len(ordered))))
        cutoff = float(ordered[k - 1][0])
        tr_all = [r for r in all_rows if float(r[0]) <= cutoff]
        tr_cln = [r for r in cln_rows if float(r[0]) <= cutoff]
        te_common = [r for r in cln_rows if float(r[0]) > cutoff]
    else:
        tr_all, tr_cln, te_common, cutoff, _ = _split_chrono_v128(all_rows, cln_rows)

    if len(tr_cln) < 5:
        if len(te_common) < 3:
            secondary.append("test_common_lt_3")
        return {
            "status": "EXCLUDED",
            "reason": "train_cln_lt_5",
            "secondary_reasons": secondary,
            "n_train_cln": len(tr_cln),
            "n_test_common": len(te_common),
        }
    if len(te_common) < 3:
        return {
            "status": "EXCLUDED",
            "reason": "test_common_lt_3",
            "secondary_reasons": secondary,
            "n_train_cln": len(tr_cln),
            "n_test_common": len(te_common),
        }

    fa = fit_fixed_ephemeris_keplerian_rv(
        [float(r[0]) for r in tr_all], [float(r[1]) for r in tr_all], [float(r[2]) for r in tr_all],
        period_d, ecc, t_peri_tcb_d,
    )
    fc = fit_fixed_ephemeris_keplerian_rv(
        [float(r[0]) for r in tr_cln], [float(r[1]) for r in tr_cln], [float(r[2]) for r in tr_cln],
        period_d, ecc, t_peri_tcb_d,
    )
    if fa is None or fc is None:
        return {
            "status": "EXCLUDED",
            "reason": "rank_or_cond_fail",
            "secondary_reasons": [
                tag for tag, obj in (("train_all_fit_failed", fa), ("train_cln_fit_failed", fc)) if obj is None
            ],
            "n_train_cln": len(tr_cln),
            "n_test_common": len(te_common),
        }

    mu_rows = tr_cln if split_rule == "legacy_round_clean_mu" else tr_all
    ws_mu = [1.0 / (max(1.0e-3, float(r[2])) ** 2) for r in mu_rows]
    mu_const = sum(w * float(r[1]) for w, r in zip(ws_mu, mu_rows)) / sum(ws_mu)
    te_ws = [1.0 / (max(1.0e-3, float(r[2])) ** 2) for r in te_common]
    sse_const_eq = sum((float(r[1]) - mu_const) ** 2 for r in te_common)
    sse_const_iv = sum(w * ((float(r[1]) - mu_const) ** 2) for w, r in zip(te_ws, te_common))
    if sse_const_eq <= 1.0e-9 or sse_const_iv <= 1.0e-12:
        return {
            "status": "EXCLUDED",
            "reason": "zero_denom",
            "secondary_reasons": [],
            "n_train_cln": len(tr_cln),
            "n_test_common": len(te_common),
        }

    te_phis = [_kepler_design_row(float(r[0]), period_d, ecc, t_peri_tcb_d) for r in te_common]

    def _scores(beta: Sequence[float]) -> Tuple[float, float]:
        se_eq = 0.0
        se_iv = 0.0
        for (t, y, _, _), phi, w in zip(te_common, te_phis, te_ws):
            d = float(y) - (beta[0] * phi[0] + beta[1] * phi[1] + beta[2] * phi[2])
            d2 = d * d
            se_eq += d2
            se_iv += w * d2
        return 1.0 - se_eq / sse_const_eq, 1.0 - se_iv / sse_const_iv

    qb_eq, qb_iv = _scores(fa["beta"])
    qa_eq, qa_iv = _scores(fc["beta"])
    if not all(math.isfinite(v) for v in (qb_eq, qa_eq, qb_iv, qa_iv)):
        return {"status": "EXCLUDED", "reason": "nonfinite_score", "secondary_reasons": []}

    # Identify flagged training rows as exact multiset difference (tr_all \ tr_cln)
    cln_counter = Counter((float(r[0]), float(r[1]), float(r[2])) for r in tr_cln)
    tr_b20: List[Tuple[float, float, float, Optional[float]]] = []
    for r in tr_all:
        key_r = (float(r[0]), float(r[1]), float(r[2]))
        if cln_counter[key_r] > 0:
            cln_counter[key_r] -= 1
        else:
            tr_b20.append(r)

    arms_eq: Dict[str, float] = {"keep_all": qb_eq, "excise": qa_eq}
    arms_iv: Dict[str, float] = {"keep_all": qb_iv, "excise": qa_iv}
    for cname, ctype, cval in (
        ("inflate_err_1p5x", "mult", 1.5),
        ("inflate_err_2p0x", "mult", 2.0),
        ("quad_jitter_5kms", "quad", 5.0),
    ):
        if len(tr_b20) == 0:
            arms_eq[cname] = qa_eq
            arms_iv[cname] = qa_iv
        else:
            tr_dw = sorted(
                list(tr_cln)
                + [
                    (r[0], r[1], (r[2] * cval if ctype == "mult" else math.hypot(r[2], cval)), r[3])
                    for r in tr_b20
                ],
                key=lambda r: (float(r[0]), float(r[1]), float(r[2])),
            )
            fdw = fit_fixed_ephemeris_keplerian_rv(
                [float(r[0]) for r in tr_dw],
                [float(r[1]) for r in tr_dw],
                [float(r[2]) for r in tr_dw],
                period_d, ecc, t_peri_tcb_d,
            )
            if fdw is not None:
                qe_d, qi_d = _scores(fdw["beta"])
                arms_eq[cname] = qe_d
                arms_iv[cname] = qi_d
            else:
                arms_eq[cname] = qb_eq
                arms_iv[cname] = qb_iv

    test_digest = hashlib.sha256(
        json.dumps([[round(float(r[0]), 6), round(float(r[1]), 6), round(float(r[2]), 6)] for r in te_common]).encode("utf-8")
    ).hexdigest()[:16]
    return {
        "status": "OK",
        "reason": None,
        "split_rule": split_rule,
        "cutoff_tcb_d": cutoff,
        "mu_const_kms": mu_const,
        "mu_source": "train_clean_wls" if split_rule == "legacy_round_clean_mu" else "train_all_valid_wls",
        "test_set_digest": test_digest,
        "sse_const_equal_epoch": sse_const_eq,
        "sse_const_invvar": sse_const_iv,
        "q_before": qb_eq,
        "q_after": qa_eq,
        "q_before_invvar": qb_iv,
        "q_after_invvar": qa_iv,
        "arms_equal_epoch": arms_eq,
        "arms_invvar": arms_iv,
        "n_train_all": len(tr_all),
        "n_train_cln": len(tr_cln),
        "n_train_b20": len(tr_b20),
        "n_test_common": len(te_common),
        "cond_train_all_scaled": fa["cond_scaled"],
        "cond_train_cln_scaled": fc["cond_scaled"],
    }


def chrono_predictive_q_common_test(
    all_rows: Sequence[Tuple[float, float, float, Optional[float]]],
    cln_rows: Sequence[Tuple[float, float, float, Optional[float]]],
    period_d: float,
    ecc: float,
    t_peri_tcb_d: float,
    split_rule: str = "v128_floor_no_tie_split",
) -> Optional[Dict[str, Any]]:
    """Return audited common-test chronological predictive_Q dict when eligible, else None."""
    res = chrono_predictive_q_common_audited(all_rows, cln_rows, period_d, ecc, t_peri_tcb_d, split_rule=split_rule)
    return res if res.get("status") == "OK" else None


def chrono_predictive_q(
    times_d: Sequence[float],
    rvs: Sequence[float],
    rv_errs: Sequence[float],
    period_d: float,
    ecc: float,
    t_peri_tcb_d: float,
) -> Optional[Dict[str, Any]]:
    """
    Pure-stdlib 55%/45% chronological out-of-sample variance reduction
    Q = 1 - SSE_orbit / SSE_const, returning Q plus training split condition proxy
    so near-singular training splits (e.g. DR4 5833628235958054400) are explicitly audited.
    """
    n = len(times_d)
    if n < 8:
        return None
    order = sorted(range(n), key=lambda i: float(times_d[i]))
    ts = [float(times_d[i]) for i in order]
    ys = [float(rvs[i]) for i in order]
    es = [max(1.0e-3, float(rv_errs[i])) for i in order]
    k = max(4, int(round(0.55 * n)))
    if n - k < 3:
        return None

    # Fit 3-param linear Keplerian WLS on first k chronological epochs (allow n >= 4)
    rows_tr = [_kepler_design_row(ts[i], period_d, ecc, t_peri_tcb_d) for i in range(k)]
    ws_tr = [1.0 / (es[i] * es[i]) for i in range(k)]
    ata = [[0.0] * 3 for _ in range(3)]
    atb = [0.0] * 3
    for idx in range(k):
        w = ws_tr[idx]
        phi = rows_tr[idx]
        y = ys[idx]
        for i in range(3):
            atb[i] += w * phi[i] * y
            for j in range(3):
                ata[i][j] += w * phi[i] * phi[j]
    cov = kit._invert_small_matrix(ata)
    if cov is None:
        return None
    norm_a = math.sqrt(sum(ata[i][j] * ata[i][j] for i in range(3) for j in range(3)))
    norm_inv = math.sqrt(sum(cov[i][j] * cov[i][j] for i in range(3) for j in range(3)))
    if not (math.isfinite(norm_a * norm_inv) and (norm_a * norm_inv) <= 1.0e8):
        return None
    beta = [sum(cov[i][j] * atb[j] for j in range(3)) for i in range(3)]

    w_sum = sum(ws_tr)
    mu_tr = sum(ws_tr[i] * ys[i] for i in range(k)) / w_sum
    sse_orb = 0.0
    sse_const = 0.0
    for idx in range(k, n):
        phi = _kepler_design_row(ts[idx], period_d, ecc, t_peri_tcb_d)
        pred = beta[0] * phi[0] + beta[1] * phi[1] + beta[2] * phi[2]
        sse_orb += (ys[idx] - pred) ** 2
        sse_const += (ys[idx] - mu_tr) ** 2
    if sse_const <= 1.0e-9:
        return None
    q_val = 1.0 - sse_orb / sse_const
    if not math.isfinite(q_val):
        return None
    return {
        "q": q_val,
        "n_train": k,
        "n_test": n - k,
        "cond_proxy": round(math.sqrt(norm_a * norm_inv), 2),
    }


def parse_vizier_external_rv_record(
    rec: Dict[str, str],
    require_two_arm_mrs: bool = False,
) -> Tuple[Optional[float], Optional[float], str]:
    """
    Parse one VizieR external spectrograph record with exact Section 6.4 quality gates (RV-20):
      - Rejects null, non-finite, and catalog sentinel values (e.g. -9999, |RV| >= 1000 km/s)
        BEFORE any arm difference or coadd arithmetic!
      - LAMOST DR7 MRS requires snr >= 5.0 AND |RVb0 - RVr0| <= 50.0 km/s when both valid arms
        are present (and both valid arms required when require_two_arm_mrs=True).
    Returns (rv_kms, err_kms, survey_name).
    """
    sv = str(rec.get("_survey", ""))

    def _flt(key: str) -> Optional[float]:
        return kit._finite(rec.get(key))

    def _valid_rv(key: str) -> Optional[float]:
        v = _flt(key)
        if v is None or abs(v) >= 1000.0 or v <= -999.0:
            return None
        return v

    def _valid_err(key: str) -> Optional[float]:
        e = _flt(key)
        if e is None or e <= 0.0 or abs(e) >= 1000.0:
            return None
        return e

    if sv == "APOGEE_DR17":
        return _valid_rv("HRV"), _valid_err("e_HRV"), sv
    if sv == "GALAH_DR3":
        return _valid_rv("RVgalah"), _valid_err("e_RVgalah"), sv
    if sv == "LAMOST_DR7_MRS":
        snr = _flt("snr")
        if snr is None or snr < 5.0 or snr <= -999.0:
            return None, None, sv
        rvb, rvr = _valid_rv("RVb0"), _valid_rv("RVr0")
        if require_two_arm_mrs and (rvb is None or rvr is None):
            return None, None, sv
        if rvb is not None and rvr is not None and abs(rvb - rvr) > 50.0:
            return None, None, sv
        for rk, ek in (("RVbr0", "e_RVbr0"), ("RVb0", "e_RVb0"), ("RVr0", "e_RVr0")):
            rv = _valid_rv(rk)
            if rv is not None:
                return rv, _valid_err(ek), sv
        return None, None, sv
    if sv == "LAMOST_DR7_LRS":
        rv = _valid_rv("RV")
        if rv is not None:
            return rv, _valid_err("e_RV"), sv
        return None, None, sv
    if sv == "RAVE_DR6":
        return _valid_rv("HRV"), _valid_err("e_HRV"), sv
    return None, None, sv


def evaluate_bit20_paired_orbit_purity(
    rvs_by_sid: Dict[str, Sequence[Dict[str, Any]]],
    orbits_by_sid: Dict[str, Dict[str, Any]],
    min_clean_epochs: int = 6,
    loo_leverage_max: float = LOO_LEVERAGE_MAX,
) -> Dict[str, Any]:
    """
    Complete Section 6.4 paired within-star Keplerian residual & prediction audit (RV-05..RV-18):
      - Primary label-blind all-valid LOO (h < 0.85 on all-valid WLS fit_all, RV-09/RV-10/RV-11)
        plus clean-trained sensitivity (OOS h_aug < 0.85 vs clean LOO h < 0.85)
      - S/N-stratified blind RR (snr >= 5, snr >= 5 & err <= 10, star x S/N bins x phase quartiles)
      - Unprojected K0, projected K_phot (when sin(i) available), and hybrid K_scale tracked explicitly
      - Disjoint exhaustive Q_common attrition waterfall over all 391 paired stars (RV-05)
      - Shared-test Q_common under BOTH v1.2.8 (floor/no-tie/all-valid mu) and legacy (round/clean mu),
        and BOTH equal-epoch (v=1) and precision-weighted (v=1/sigma^2) scoring (RV-15/RV-16)
      - Censoring-aware 4-way extreme-mass transition table (RV-17).
    """
    cln_loo_abs: List[float] = []
    cln_loo_z_rv: List[float] = []
    cln_loo_z_pred: List[float] = []
    b20_oos_abs: List[float] = []
    b20_oos_z_rv: List[float] = []
    b20_oos_z_pred: List[float] = []
    b20_oos_z_pred_h85: List[float] = []
    star_d_5sig_pred: List[float] = []

    # Primary label-blind all-valid LOO accumulators (RV-09, RV-10, RV-11)
    blind_b20_z_pred: List[float] = []
    blind_cln_z_pred: List[float] = []
    blind_b20_abs: List[float] = []
    blind_cln_abs: List[float] = []
    blind_mh: Dict[str, Dict[str, List[int]]] = {
        mk: {"x1": [], "n1": [], "x0": [], "n0": []}
        for mk in (
            "gt_5sigma_pred_se_h_lt_0p85",
            "gt_20_kms",
            "gt_50_kms",
            "gt_100_kms",
            "snr_ge_5_gt_5sigma",
            "snr_ge_5_err_le_10_gt_5sigma",
        )
    }
    blind_snr_phase_mh: Dict[str, List[int]] = {"x1": [], "n1": [], "x0": [], "n0": []}
    blind_snr_phase_total_cells = 0
    blind_snr_phase_overlap_cells = 0

    hi_snr_b20_abs: List[float] = []
    hi_snr_cln_abs: List[float] = []
    hi_snr_b20_z: List[float] = []
    hi_snr_cln_z: List[float] = []

    rms_before_list: List[float] = []
    rms_after_list: List[float] = []
    rms_ols_before_list: List[float] = []
    rms_ols_after_list: List[float] = []
    chi2_before_list: List[float] = []
    chi2_after_list: List[float] = []
    star_med_wls_b20: List[float] = []
    star_med_wls_cln: List[float] = []
    star_med_ols_b20: List[float] = []
    star_med_ols_cln: List[float] = []
    a1_err_b20_meds: List[float] = []
    a1_err_cln_meds: List[float] = []
    a1_snr_b20_meds: List[float] = []
    a1_snr_cln_meds: List[float] = []
    q_before_list: List[float] = []
    q_after_list: List[float] = []
    q_common_before_list: List[float] = []
    q_common_after_list: List[float] = []
    q_common_records: List[Dict[str, Any]] = []
    q_common_excluded: int = 0
    q_common_v128_records: List[Dict[str, Any]] = []
    q_common_v128_waterfall: Dict[str, List[str]] = {
        "evaluated": [],
        "lt_8_clean": [],
        "train_cln_lt_5": [],
        "test_common_lt_3": [],
        "rank_or_cond_fail": [],
        "zero_denom": [],
        "nonfinite_score": [],
    }
    q_common_legacy_waterfall: Dict[str, List[str]] = {
        "evaluated": [],
        "lt_8_clean": [],
        "train_cln_lt_5": [],
        "test_common_lt_3": [],
        "rank_or_cond_fail": [],
        "zero_denom": [],
        "nonfinite_score": [],
    }
    q_outlier_stars: List[Dict[str, Any]] = []
    star_k1_map: Dict[str, float] = {}
    star_k0_map: Dict[str, float] = {}
    star_k_phot_map: Dict[str, float] = {}
    star_k1_source_map: Dict[str, str] = {}
    star_summaries: List[Dict[str, Any]] = []
    paired_fit_inputs: List[Dict[str, Any]] = []

    # Cohort-wide N_valid >= 6 before vs N_clean >= 6 after masking Bit 20
    cohort_n_valid_stars = 0
    cohort_pass_before = 0
    cohort_pass_after = 0
    cohort_outlier_before = 0
    cohort_outlier_after = 0
    cohort_clean_before = 0
    cohort_clean_after = 0
    unphys_cuts: Dict[str, Dict[str, int]] = {
        "fm_spec_ge_10_and_10x_ast": {"out_b": 0, "out_a": 0, "cln_b": 0, "cln_a": 0},
        "fm_spec_ge_10": {"out_b": 0, "out_a": 0, "cln_b": 0, "cln_a": 0},
        "fm_spec_ge_5": {"out_b": 0, "out_a": 0, "cln_b": 0, "cln_a": 0},
        "fm_spec_ge_1p5": {"out_b": 0, "out_a": 0, "cln_b": 0, "cln_a": 0},
    }
    outlier_4way_all: Dict[str, Dict[str, Any]] = {
        ck: {
            "base_out_lost_lt6": 0,
            "base_out_cleared": 0,
            "base_out_retained": 0,
            "base_cln_lost_lt6": 0,
            "base_cln_newly_out": 0,
            "base_cln_stayed_cln": 0,
            "newly_triggered_sids": [],
            "retained_sids": [],
        }
        for ck in unphys_cuts
    }
    outlier_4way_paired: Dict[str, Dict[str, int]] = {
        ck: {"cleared": 0, "retained": 0, "newly_out": 0, "stayed_cln": 0}
        for ck in unphys_cuts
    }
    mh_int: Dict[str, Dict[str, List[int]]] = {
        mk: {"x1": [], "n1": [], "x0": [], "n0": []}
        for mk in ("gt_5sigma_pred_se_h_aug_lt_0p85", "gt_20_kms", "gt_50_kms", "gt_100_kms")
    }

    def _snr_bin(s_val: Optional[float]) -> Optional[int]:
        if s_val is None or not math.isfinite(s_val):
            return None
        if s_val < 2.0:
            return 0
        if s_val < 3.0:
            return 1
        if s_val < 5.0:
            return 2
        return 3

    for sid in sorted(rvs_by_sid.keys()):
        eps = rvs_by_sid[sid]
        orb = orbits_by_sid.get(sid)
        cln_rows: List[Tuple[float, float, float, Optional[float]]] = []
        b20_rows: List[Tuple[float, float, float, Optional[float]]] = []
        for ep in eps:
            vf = kit._parse_bool_strict(ep.get("rv_validity_flag"))
            inv = required_mask(ep, "rv_invalid_reason", signed_width=64)
            st = required_mask(ep, "radial_velocity_status", signed_width=64)
            rv = kit._finite(ep.get("radial_velocity"))
            rve = kit._finite(ep.get("radial_velocity_error"))
            t_rv = kit._finite(ep.get("obs_time_rv"))
            snr_v = kit._finite(ep.get("expected_sig_to_noise"))
            if not vf or inv != 0 or rv is None or rve is None or t_rv is None or rve <= 0.0:
                continue
            if st & kit.GAIA_RVS_STATUS_BIT20_IS_AMBIGUOUS:
                b20_rows.append((t_rv, rv, rve, snr_v))
            else:
                cln_rows.append((t_rv, rv, rve, snr_v))

        # Deterministic ordering within star (RV-13)
        cln_rows.sort(key=lambda r: (r[0], r[1], r[2]))
        b20_rows.sort(key=lambda r: (r[0], r[1], r[2]))

        # A1 model-free paired observables across ALL paired stars (N=433)
        if cln_rows and b20_rows:
            a1_err_b20_meds.append(statistics.median(r[2] for r in b20_rows))
            a1_err_cln_meds.append(statistics.median(r[2] for r in cln_rows))
            sb = [r[3] for r in b20_rows if r[3] is not None]
            sc = [r[3] for r in cln_rows if r[3] is not None]
            if sb and sc:
                a1_snr_b20_meds.append(statistics.median(sb))
                a1_snr_cln_meds.append(statistics.median(sc))

        n_val_tot = len(cln_rows) + len(b20_rows)
        if n_val_tot > 0:
            cohort_n_valid_stars += 1
            if n_val_tot >= min_clean_epochs:
                cohort_pass_before += 1
            if len(cln_rows) >= min_clean_epochs:
                cohort_pass_after += 1

        if not orb:
            continue
        per = kit._finite(orb.get("period"))
        ecc = kit._finite(orb.get("eccentricity"))
        tp = kit._finite(orb.get("t_periastron"))
        if per is None or ecc is None or tp is None or per <= 0.0 or not (0.0 <= ecc < 1.0):
            continue
        fm_ast = kit._finite(orb.get("fm_ast_msun"))
        if fm_ast is None or fm_ast <= 0.0:
            raise ValueError(f"Missing positive astrometric mass function fm_ast_msun for source {sid}")
        # RV-06: distinguish unprojected photocenter scale K_0 from projected K_phot = K_0 * sin(i)
        k0_orb = kit._finite(orb.get("k0_unprojected_kms"))
        if k0_orb is None or k0_orb <= 0.0:
            k0_orb = (fm_ast / (G_MSUN_KMS_D * per * ((1.0 - ecc * ecc) ** 1.5))) ** (1.0 / 3.0)
        star_k0_map[sid] = k0_orb
        star_k1_map[sid] = k0_orb
        star_k1_source_map[sid] = "k0_unprojected_only"
        kphot_orb = kit._finite(orb.get("k_phot_projected_kms"))
        if kphot_orb is not None and kphot_orb > 0.0:
            star_k_phot_map[sid] = kphot_orb
        t_peri_tcb = tp + T_PERI_J2017_5_TO_OBSTIME_D

        all_rows = cln_rows + b20_rows
        n_cln_len = len(cln_rows)
        fit_all = (
            fit_fixed_ephemeris_keplerian_rv(
                [r[0] for r in all_rows],
                [r[1] for r in all_rows],
                [r[2] for r in all_rows],
                per,
                ecc,
                t_peri_tcb,
                loo_leverage_max=loo_leverage_max,
            )
            if len(all_rows) >= min_clean_epochs
            else None
        )
        if fit_all is not None:
            fm_spec_all = fit_all["fm_spec_msun_exact"]
            is_extreme_out = (fm_spec_all >= 10.0) and (fm_spec_all >= 10.0 * fm_ast)
            cut_flags = {
                "fm_spec_ge_10_and_10x_ast": is_extreme_out,
                "fm_spec_ge_10": fm_spec_all >= 10.0,
                "fm_spec_ge_5": fm_spec_all >= 5.0,
                "fm_spec_ge_1p5": fm_spec_all >= 1.5,
            }
            if is_extreme_out:
                cohort_outlier_before += 1
            else:
                cohort_clean_before += 1
            for ck, is_out_c in cut_flags.items():
                if is_out_c:
                    unphys_cuts[ck]["out_b"] += 1
                else:
                    unphys_cuts[ck]["cln_b"] += 1

        fit_cln = (
            fit_fixed_ephemeris_keplerian_rv(
                [r[0] for r in cln_rows],
                [r[1] for r in cln_rows],
                [r[2] for r in cln_rows],
                per,
                ecc,
                t_peri_tcb,
                loo_leverage_max=loo_leverage_max,
            )
            if len(cln_rows) >= min_clean_epochs
            else None
        )
        if fit_all is not None and fit_cln is not None:
            fm_spec_all_g = fit_all["fm_spec_msun_exact"]
            is_ext_g = (fm_spec_all_g >= 10.0) and (fm_spec_all_g >= 10.0 * fm_ast)
            if is_ext_g:
                cohort_outlier_after += 1
            else:
                cohort_clean_after += 1
            for ck, is_out_c in (
                ("fm_spec_ge_10_and_10x_ast", is_ext_g),
                ("fm_spec_ge_10", fm_spec_all_g >= 10.0),
                ("fm_spec_ge_5", fm_spec_all_g >= 5.0),
                ("fm_spec_ge_1p5", fm_spec_all_g >= 1.5),
            ):
                if is_out_c:
                    unphys_cuts[ck]["out_a"] += 1
                else:
                    unphys_cuts[ck]["cln_a"] += 1
        if fit_all is not None:
            fm_spec_all_4w = fit_all["fm_spec_msun_exact"]
            cut_flags_b = {
                "fm_spec_ge_10_and_10x_ast": (fm_spec_all_4w >= 10.0) and (fm_spec_all_4w >= 10.0 * fm_ast),
                "fm_spec_ge_10": fm_spec_all_4w >= 10.0,
                "fm_spec_ge_5": fm_spec_all_4w >= 5.0,
                "fm_spec_ge_1p5": fm_spec_all_4w >= 1.5,
            }
            is_paired_4w = (len(cln_rows) >= min_clean_epochs) and (len(b20_rows) >= 1) and (fit_cln is not None)
            for ck, ob in cut_flags_b.items():
                t4 = outlier_4way_all[ck]
                if fit_cln is None:
                    if ob:
                        t4["base_out_lost_lt6"] += 1
                    else:
                        t4["base_cln_lost_lt6"] += 1
                else:
                    fm_c = fit_cln["fm_spec_msun_exact"]
                    if ck == "fm_spec_ge_10_and_10x_ast":
                        oa = (fm_c >= 10.0) and (fm_c >= 10.0 * fm_ast)
                    elif ck == "fm_spec_ge_10":
                        oa = fm_c >= 10.0
                    elif ck == "fm_spec_ge_5":
                        oa = fm_c >= 5.0
                    else:
                        oa = fm_c >= 1.5
                    if ob and oa:
                        t4["base_out_retained"] += 1
                        t4["retained_sids"].append(sid)
                        if is_paired_4w:
                            outlier_4way_paired[ck]["retained"] += 1
                    elif ob and not oa:
                        t4["base_out_cleared"] += 1
                        if is_paired_4w:
                            outlier_4way_paired[ck]["cleared"] += 1
                    elif (not ob) and oa:
                        t4["base_cln_newly_out"] += 1
                        t4["newly_triggered_sids"].append(sid)
                        if is_paired_4w:
                            outlier_4way_paired[ck]["newly_out"] += 1
                    else:
                        t4["base_cln_stayed_cln"] += 1
                        if is_paired_4w:
                            outlier_4way_paired[ck]["stayed_cln"] += 1
        if fit_cln is not None and math.isfinite(fit_cln["k1_kms_exact"]):
            star_k1_map[sid] = max(k0_orb, min(fit_cln["k1_kms_exact"], 100.0))
            star_k1_source_map[sid] = "max(k0_unprojected, min(k1_clean_wls, 100.0))"

        if len(cln_rows) < min_clean_epochs or len(b20_rows) < 1 or fit_all is None or fit_cln is None:
            continue

        # --- Primary Label-Blind All-Valid LOO on fit_all (RV-09, RV-10, RV-11) ---
        sb_mh: Dict[str, List[int]] = {mk: [0, 0, 0, 0] for mk in blind_mh}
        star_cell_map: Dict[Tuple[int, int], List[int]] = {}  # (snr_bin, phase_q) -> [x1, n1, x0, n0]
        for idx_a, (t_rv, _rv, rve, snr_v) in enumerate(all_rows):
            if not fit_all["loo_valid"][idx_a]:
                continue
            lr_a = fit_all["loo_residuals_kms"][idx_a]
            lse_a = fit_all["loo_pred_se_kms"][idx_a]
            if lr_a is None or lse_a is None:
                continue
            ar_a = abs(lr_a)
            zp_a = ar_a / lse_a
            is_b20_a = idx_a >= n_cln_len
            if is_b20_a:
                blind_b20_abs.append(ar_a)
                blind_b20_z_pred.append(zp_a)
                sb_mh["gt_5sigma_pred_se_h_lt_0p85"][1] += 1
                if zp_a > 5.0:
                    sb_mh["gt_5sigma_pred_se_h_lt_0p85"][0] += 1
                for thr_v, mkey in ((20.0, "gt_20_kms"), (50.0, "gt_50_kms"), (100.0, "gt_100_kms")):
                    sb_mh[mkey][1] += 1
                    if ar_a > thr_v:
                        sb_mh[mkey][0] += 1
                if snr_v is not None and snr_v >= 5.0:
                    sb_mh["snr_ge_5_gt_5sigma"][1] += 1
                    if zp_a > 5.0:
                        sb_mh["snr_ge_5_gt_5sigma"][0] += 1
                    if rve <= 10.0:
                        sb_mh["snr_ge_5_err_le_10_gt_5sigma"][1] += 1
                        if zp_a > 5.0:
                            sb_mh["snr_ge_5_err_le_10_gt_5sigma"][0] += 1
            else:
                blind_cln_abs.append(ar_a)
                blind_cln_z_pred.append(zp_a)
                sb_mh["gt_5sigma_pred_se_h_lt_0p85"][3] += 1
                if zp_a > 5.0:
                    sb_mh["gt_5sigma_pred_se_h_lt_0p85"][2] += 1
                for thr_v, mkey in ((20.0, "gt_20_kms"), (50.0, "gt_50_kms"), (100.0, "gt_100_kms")):
                    sb_mh[mkey][3] += 1
                    if ar_a > thr_v:
                        sb_mh[mkey][2] += 1
                if snr_v is not None and snr_v >= 5.0:
                    sb_mh["snr_ge_5_gt_5sigma"][3] += 1
                    if zp_a > 5.0:
                        sb_mh["snr_ge_5_gt_5sigma"][2] += 1
                    if rve <= 10.0:
                        sb_mh["snr_ge_5_err_le_10_gt_5sigma"][3] += 1
                        if zp_a > 5.0:
                            sb_mh["snr_ge_5_err_le_10_gt_5sigma"][2] += 1
            sb_i = _snr_bin(snr_v)
            if sb_i is not None:
                frac_ph = ((t_rv - t_peri_tcb) / per) % 1.0
                ph_q = min(3, int(math.floor(4.0 * frac_ph)))
                cell = star_cell_map.setdefault((sb_i, ph_q), [0, 0, 0, 0])
                if is_b20_a:
                    cell[1] += 1
                    if zp_a > 5.0:
                        cell[0] += 1
                else:
                    cell[3] += 1
                    if zp_a > 5.0:
                        cell[2] += 1
        for mkey, (x1, n1, x0, n0) in sb_mh.items():
            if n1 > 0 and n0 > 0:
                blind_mh[mkey]["x1"].append(x1)
                blind_mh[mkey]["n1"].append(n1)
                blind_mh[mkey]["x0"].append(x0)
                blind_mh[mkey]["n0"].append(n0)
        for _ckey, (cx1, cn1, cx0, cn0) in star_cell_map.items():
            blind_snr_phase_total_cells += 1
            if cn1 > 0 and cn0 > 0:
                blind_snr_phase_overlap_cells += 1
                blind_snr_phase_mh["x1"].append(cx1)
                blind_snr_phase_mh["n1"].append(cn1)
                blind_snr_phase_mh["x0"].append(cx0)
                blind_snr_phase_mh["n0"].append(cn0)

        # OLS check on the same paired stars (unit errors -> T21 & T30)
        fit_all_ols = fit_fixed_ephemeris_keplerian_rv(
            [r[0] for r in all_rows], [r[1] for r in all_rows], [1.0] * len(all_rows),
            per, ecc, t_peri_tcb, loo_leverage_max=loo_leverage_max,
        )
        fit_cln_ols = fit_fixed_ephemeris_keplerian_rv(
            [r[0] for r in cln_rows], [r[1] for r in cln_rows], [1.0] * len(cln_rows),
            per, ecc, t_peri_tcb, loo_leverage_max=loo_leverage_max,
        )

        beta = fit_cln["beta"]
        cov = fit_cln["cov"]
        star_b20_abs: List[float] = []
        star_cln_abs: List[float] = []
        star_b20_k5 = 0
        star_b20_n_h85 = 0
        s_mh: Dict[str, List[int]] = {mk: [0, 0, 0, 0] for mk in mh_int}
        for t_rv, rv, rve, snr_v in b20_rows:
            phi = _kepler_design_row(t_rv, per, ecc, t_peri_tcb)
            pred = beta[0] * phi[0] + beta[1] * phi[1] + beta[2] * phi[2]
            ar = abs(rv - pred)
            quad = sum(phi[i] * cov[i][j] * phi[j] for i in range(3) for j in range(3))
            sig_p = math.sqrt(max(1.0e-12, rve * rve + max(0.0, quad)))
            q_lev = max(0.0, quad) / max(1.0e-12, rve * rve)
            h_aug = q_lev / (1.0 + q_lev)
            z_p = ar / sig_p
            b20_oos_abs.append(ar)
            b20_oos_z_rv.append(ar / rve)
            b20_oos_z_pred.append(z_p)
            if h_aug < loo_leverage_max:
                b20_oos_z_pred_h85.append(z_p)
                star_b20_n_h85 += 1
                s_mh["gt_5sigma_pred_se_h_aug_lt_0p85"][1] += 1
                if z_p > 5.0:
                    star_b20_k5 += 1
                    s_mh["gt_5sigma_pred_se_h_aug_lt_0p85"][0] += 1
            for thr_v, mkey in ((20.0, "gt_20_kms"), (50.0, "gt_50_kms"), (100.0, "gt_100_kms")):
                s_mh[mkey][1] += 1
                if ar > thr_v:
                    s_mh[mkey][0] += 1
            star_b20_abs.append(ar)
            if snr_v is not None and snr_v >= 5.0 and rve <= 10.0:
                hi_snr_b20_abs.append(ar)
                hi_snr_b20_z.append(ar / rve)

        star_cln_k5 = 0
        star_cln_n = 0
        for k, (_, _, rve, snr_v) in enumerate(cln_rows):
            if not fit_cln["loo_valid"][k]:
                continue
            lr_k = fit_cln["loo_residuals_kms"][k]
            lse_k = fit_cln["loo_pred_se_kms"][k]
            if lr_k is None or lse_k is None:
                continue
            ar = abs(lr_k)
            z_p = ar / lse_k
            cln_loo_abs.append(ar)
            cln_loo_z_rv.append(ar / rve)
            cln_loo_z_pred.append(z_p)
            star_cln_abs.append(ar)
            star_cln_n += 1
            s_mh["gt_5sigma_pred_se_h_aug_lt_0p85"][3] += 1
            if z_p > 5.0:
                star_cln_k5 += 1
                s_mh["gt_5sigma_pred_se_h_aug_lt_0p85"][2] += 1
            for thr_v, mkey in ((20.0, "gt_20_kms"), (50.0, "gt_50_kms"), (100.0, "gt_100_kms")):
                s_mh[mkey][3] += 1
                if ar > thr_v:
                    s_mh[mkey][2] += 1
            if snr_v is not None and snr_v >= 5.0 and rve <= 10.0:
                hi_snr_cln_abs.append(ar)
                hi_snr_cln_z.append(ar / rve)

        for mkey, (x1, n1, x0, n0) in s_mh.items():
            if n1 > 0 and n0 > 0:
                mh_int[mkey]["x1"].append(x1)
                mh_int[mkey]["n1"].append(n1)
                mh_int[mkey]["x0"].append(x0)
                mh_int[mkey]["n0"].append(n0)

        if star_b20_abs and star_cln_abs:
            star_med_wls_b20.append(statistics.median(star_b20_abs))
            star_med_wls_cln.append(statistics.median(star_cln_abs))
        if fit_all_ols is not None and fit_cln_ols is not None:
            rms_ols_before_list.append(fit_all_ols["rms_kms_exact"])
            rms_ols_after_list.append(fit_cln_ols["rms_kms_exact"])
            b_ols = fit_cln_ols["beta"]
            ob20 = [abs(rv - (b_ols[0] + b_ols[1] * _kepler_design_row(t_rv, per, ecc, t_peri_tcb)[1] + b_ols[2] * _kepler_design_row(t_rv, per, ecc, t_peri_tcb)[2])) for t_rv, rv, _, _ in b20_rows]
            ocln = [abs(fit_cln_ols["loo_residuals_kms"][k]) for k in range(len(cln_rows)) if fit_cln_ols["loo_valid"][k] and fit_cln_ols["loo_residuals_kms"][k] is not None]
            if ob20 and ocln:
                star_med_ols_b20.append(statistics.median(ob20))
                star_med_ols_cln.append(statistics.median(ocln))

        if star_b20_n_h85 > 0 and star_cln_n > 0:
            star_d_5sig_pred.append((star_b20_k5 / star_b20_n_h85) - (star_cln_k5 / star_cln_n))

        rms_before_list.append(fit_all["rms_kms_exact"])
        rms_after_list.append(fit_cln["rms_kms_exact"])
        chi2_before_list.append(fit_all["chi2_nu_exact"])
        chi2_after_list.append(fit_cln["chi2_nu_exact"])

        # RV-05 / RV-15 / RV-16: Audited Q_common under BOTH v1.2.8 (primary) AND legacy rules
        qc_v128 = chrono_predictive_q_common_audited(
            all_rows, cln_rows, per, ecc, t_peri_tcb, split_rule="v128_floor_no_tie_split"
        )
        if qc_v128["status"] == "OK":
            q_common_v128_waterfall["evaluated"].append(sid)
            q_common_v128_records.append({
                "source_id": sid,
                "n_cln": len(cln_rows),
                "n_tr_b20": qc_v128["n_train_b20"],
                "q_keep": qc_v128["arms_equal_epoch"]["keep_all"],
                "q_excise": qc_v128["arms_equal_epoch"]["excise"],
                "inflate_err_1p5x": qc_v128["arms_equal_epoch"]["inflate_err_1p5x"],
                "inflate_err_2p0x": qc_v128["arms_equal_epoch"]["inflate_err_2p0x"],
                "quad_jitter_5kms": qc_v128["arms_equal_epoch"]["quad_jitter_5kms"],
                "q_keep_invvar": qc_v128["arms_invvar"]["keep_all"],
                "q_excise_invvar": qc_v128["arms_invvar"]["excise"],
                "inflate_err_1p5x_invvar": qc_v128["arms_invvar"]["inflate_err_1p5x"],
                "inflate_err_2p0x_invvar": qc_v128["arms_invvar"]["inflate_err_2p0x"],
                "quad_jitter_5kms_invvar": qc_v128["arms_invvar"]["quad_jitter_5kms"],
                "test_set_digest": qc_v128["test_set_digest"],
            })
        else:
            q_common_v128_waterfall[qc_v128["reason"]].append(sid)

        qc_leg = chrono_predictive_q_common_audited(
            all_rows, cln_rows, per, ecc, t_peri_tcb, split_rule="legacy_round_clean_mu"
        )
        if qc_leg["status"] == "OK":
            q_common_legacy_waterfall["evaluated"].append(sid)
            q_common_before_list.append(qc_leg["q_before"])
            q_common_after_list.append(qc_leg["q_after"])
            q_common_records.append({
                "source_id": sid,
                "n_cln": len(cln_rows),
                "n_tr_b20": qc_leg["n_train_b20"],
                "q_keep": qc_leg["arms_equal_epoch"]["keep_all"],
                "q_excise": qc_leg["arms_equal_epoch"]["excise"],
                "inflate_err_1p5x": qc_leg["arms_equal_epoch"]["inflate_err_1p5x"],
                "inflate_err_2p0x": qc_leg["arms_equal_epoch"]["inflate_err_2p0x"],
                "quad_jitter_5kms": qc_leg["arms_equal_epoch"]["quad_jitter_5kms"],
                "q_keep_invvar": qc_leg["arms_invvar"]["keep_all"],
                "q_excise_invvar": qc_leg["arms_invvar"]["excise"],
                "inflate_err_1p5x_invvar": qc_leg["arms_invvar"]["inflate_err_1p5x"],
                "inflate_err_2p0x_invvar": qc_leg["arms_invvar"]["inflate_err_2p0x"],
                "quad_jitter_5kms_invvar": qc_leg["arms_invvar"]["quad_jitter_5kms"],
                "test_set_digest": qc_leg["test_set_digest"],
            })
        else:
            q_common_legacy_waterfall[qc_leg["reason"]].append(sid)
            if qc_leg["reason"] != "lt_8_clean":
                q_common_excluded += 1

        if len(cln_rows) >= 8:
            qb_res = chrono_predictive_q(
                [r[0] for r in all_rows], [r[1] for r in all_rows], [r[2] for r in all_rows],
                per, ecc, t_peri_tcb,
            )
            qa_res = chrono_predictive_q(
                [r[0] for r in cln_rows], [r[1] for r in cln_rows], [r[2] for r in cln_rows],
                per, ecc, t_peri_tcb,
            )
            if qb_res is not None and qa_res is not None:
                q_before_list.append(qb_res["q"])
                q_after_list.append(qa_res["q"])
                if qa_res["q"] < -5.0 or qa_res["cond_proxy"] > 1000.0:
                    q_outlier_stars.append({
                        "source_id": sid,
                        "q_before": round(qb_res["q"], 4),
                        "q_after": round(qa_res["q"], 4),
                        "n_train": qa_res["n_train"],
                        "n_test": qa_res["n_test"],
                        "train_cond_proxy": qa_res["cond_proxy"],
                    })

        # Deterministic sorted all_rows with is_b20 flags for 3-mode placebo (RV-12/RV-13/RV-14)
        tagged_all = sorted(
            [(r[0], r[1], r[2], r[3], False) for r in cln_rows]
            + [(r[0], r[1], r[2], r[3], True) for r in b20_rows],
            key=lambda x: (x[0], x[1], x[2], 1 if x[4] else 0),
        )
        paired_fit_inputs.append({
            "source_id": sid,
            "period": per,
            "ecc": ecc,
            "t_peri_tcb": t_peri_tcb,
            "all_rows": [(x[0], x[1], x[2], x[3]) for x in tagged_all],
            "is_b20_mask": [x[4] for x in tagged_all],
            "n_b20": len(b20_rows),
            "rms_before": fit_all["rms_kms_exact"],
            "rms_after": fit_cln["rms_kms_exact"],
            "rms_dof_before": fit_all["rms_dof_kms_exact"],
            "rms_dof_after": fit_cln["rms_dof_kms_exact"],
            "chi2_before": fit_all["chi2_nu_exact"],
            "chi2_after": fit_cln["chi2_nu_exact"],
        })
        star_summaries.append({
            "source_id": sid,
            "n_cln": len(cln_rows),
            "n_b20": len(b20_rows),
            "max_abs_b20_kms": round(max(star_b20_abs), 3),
            "rms_before_kms": fit_all["rms_kms"],
            "rms_after_kms": fit_cln["rms_kms"],
            "chi2_before": fit_all["chi2_nu"],
            "chi2_after": fit_cln["chi2_nu"],
        })

    n_stars = len(star_summaries)
    if n_stars == 0:
        return {
            "n_paired_stars_fitted": 0,
            "loo_leverage_max": loo_leverage_max,
            "star_k1_map": star_k1_map,
            "star_k0_map": star_k0_map,
            "star_k_phot_map": star_k_phot_map,
        }

    def _rate_cmp(xs: Sequence[float], ys: Sequence[float], thresh: float) -> Dict[str, Any]:
        kx = sum(1 for v in xs if v > thresh)
        ky = sum(1 for v in ys if v > thresh)
        nx, ny = len(xs), len(ys)
        rx = kx / nx if nx > 0 else 0.0
        ry = ky / ny if ny > 0 else 0.0
        return {
            "b20_k": kx,
            "b20_n": nx,
            "b20_rate": round(rx, 5),
            "cln_k": ky,
            "cln_n": ny,
            "cln_rate": round(ry, 5),
            "rate_ratio_b20_over_cln": round(rx / ry, 3) if ry > 0 else None,
            "fisher_p_greater": fisher_exact_greater_p(kx, nx - kx, ky, ny - ky),
            "fisher_p_two_sided": fisher_exact_two_sided_p(kx, nx - kx, ky, ny - ky),
            "fisher_log_greater": fisher_exact_log_result(kx, nx - kx, ky, ny - ky, "greater"),
        }

    def _broken_cut(before_vals: Sequence[float], after_vals: Sequence[float], thresh: float) -> Dict[str, Any]:
        b_cnt = sum(1 for v in before_vals if v > thresh)
        a_cnt = sum(1 for v in after_vals if v > thresh)
        cleared = sum(1 for b, a in zip(before_vals, after_vals) if (b > thresh) and (a <= thresh))
        newly = sum(1 for b, a in zip(before_vals, after_vals) if (b <= thresh) and (a > thresh))
        return {
            "n_stars": len(before_vals),
            "before_count": b_cnt,
            "after_count": a_cnt,
            "cleared_by_masking": cleared,
            "newly_triggered_by_masking": newly,
            "net_reduction_frac": round((b_cnt - a_cnt) / b_cnt, 4) if b_cnt > 0 else None,
            "mcnemar_p_one_sided_greater": mcnemar_exact_one_sided_p(cleared, newly),
            "mcnemar_p_two_sided": mcnemar_exact_two_sided_p(cleared, newly),
        }

    def _q_pair_stats(xs: Sequence[float], ys: Sequence[float], alt: str) -> Dict[str, Any]:
        ng = sum(1 for x, y in zip(xs, ys) if x > y)
        nl = sum(1 for x, y in zip(xs, ys) if x < y)
        nt = len(xs) - ng - nl
        return {
            "n_stars": len(xs),
            "n_gt": ng,
            "n_lt": nl,
            "n_ties": nt,
            "median_x": round(statistics.median(xs), 5),
            "median_y": round(statistics.median(ys), 5),
            "median_diff": round(statistics.median([x - y for x, y in zip(xs, ys)]), 5),
            "wilcoxon": wilcoxon_signed_rank_test(xs, ys, alternative=alt),
            "sign_p_greater": mcnemar_exact_one_sided_p(ng, nl),
            "sign_p_two_sided": mcnemar_exact_two_sided_p(ng, nl),
        }

    def _summarize_q_common_block(
        recs: Sequence[Dict[str, Any]],
        waterfall: Dict[str, List[str]],
        suffix: str = "",
    ) -> Dict[str, Any]:
        k_keep = f"q_keep{suffix}"
        k_exc = f"q_excise{suffix}"
        qb_l = [r[k_keep] for r in recs]
        qa_l = [r[k_exc] for r in recs]
        wf_counts = {k: len(v) for k, v in waterfall.items()}
        blk: Dict[str, Any] = {
            "n_stars": len(recs),
            "n_excluded_from_391": sum(v for k, v in wf_counts.items() if k != "evaluated"),
            "n_excluded": sum(v for k, v in wf_counts.items() if k not in ("evaluated", "lt_8_clean")),
            "attrition_waterfall_counts": wf_counts,
            "attrition_waterfall_ids": {k: sorted(v) for k, v in waterfall.items()},
        }
        if not recs:
            return blk
        qca = sorted(qa_l)
        qcb = sorted(qb_l)
        kc5 = int(round(0.05 * len(qca)))
        kc1 = max(1, int(round(0.01 * len(qca))))
        n_qc_imp = sum(1 for b, a in zip(qb_l, qa_l) if a > b)
        n_qc_wor = sum(1 for b, a in zip(qb_l, qa_l) if a < b)
        n_qc_tie = len(recs) - n_qc_imp - n_qc_wor
        sdw_b: Dict[str, Any] = {
            "n_structural_ties_zero_tr_b20": sum(1 for r in recs if r["n_tr_b20"] == 0),
        }
        for cname in ("inflate_err_1p5x", "inflate_err_2p0x", "quad_jitter_5kms"):
            ck_m = f"{cname}{suffix}"
            sdw_b[f"{cname}_vs_excise"] = _q_pair_stats([r[ck_m] for r in recs], qa_l, "greater")
            sdw_b[f"{cname}_vs_keep"] = _q_pair_stats([r[ck_m] for r in recs], qb_l, "two-sided")
        strat_q: Dict[str, Any] = {}
        for slbl, lo_n, hi_n in (("N_clean_8_to_12", 8, 12), ("N_clean_13_to_20", 13, 20), ("N_clean_gt_20", 21, 9999)):
            sub_q = [r for r in recs if lo_n <= r["n_cln"] <= hi_n]
            if sub_q:
                strat_q[slbl] = {
                    "n_stars": len(sub_q),
                    "excise_vs_keep": _q_pair_stats([r[k_exc] for r in sub_q], [r[k_keep] for r in sub_q], "two-sided"),
                    "inflate_2p0x_vs_excise": _q_pair_stats(
                        [r[f"inflate_err_2p0x{suffix}"] for r in sub_q], [r[k_exc] for r in sub_q], "greater"
                    ),
                }
        sdw_b["stratified_by_n_clean"] = strat_q
        blk.update({
            "n_improved": n_qc_imp,
            "n_worse": n_qc_wor,
            "n_ties": n_qc_tie,
            "frac_improved": round(n_qc_imp / len(recs), 4),
            "paired_median_diff_after_minus_before": round(statistics.median([a - b for b, a in zip(qb_l, qa_l)]), 5),
            "sign_test_two_sided_p": mcnemar_exact_two_sided_p(n_qc_imp, n_qc_wor),
            "wilcoxon_after_vs_before_two_sided": wilcoxon_signed_rank_test(qa_l, qb_l, alternative="two-sided"),
            "median_before_after": [round(statistics.median(qcb), 4), round(statistics.median(qca), 4)],
            "trimmed_5pct_mean_before_after": [
                round(statistics.fmean(qcb[kc5:len(qcb) - kc5] or qcb), 4),
                round(statistics.fmean(qca[kc5:len(qca) - kc5] or qca), 4),
            ],
            "trimmed_1pct_mean_before_after": [
                round(statistics.fmean(qcb[kc1:len(qcb) - kc1] or qcb), 4),
                round(statistics.fmean(qca[kc1:len(qca) - kc1] or qca), 4),
            ],
            "soft_downweighting_shared_scoring": sdw_b,
        })
        return blk

    n_rms_improved = sum(1 for b, a in zip(rms_before_list, rms_after_list) if b > a)
    star_summaries.sort(key=lambda r: r["rms_before_kms"] - r["rms_after_kms"], reverse=True)
    q_outlier_stars.sort(key=lambda r: r["q_after"])
    pred_q_summary: Dict[str, Any] = {"n_stars": len(q_after_list)}
    if q_after_list:
        qa_s = sorted(q_after_list)
        qb_s = sorted(q_before_list)
        k5 = int(round(0.05 * len(qa_s)))
        k1 = max(1, int(round(0.01 * len(qa_s))))
        p10_i = max(0, int(0.10 * (len(qa_s) - 1)))
        pred_q_summary.update({
            "median_before_after": [round(statistics.median(q_before_list), 4), round(statistics.median(q_after_list), 4)],
            "p10_before_after": [round(qb_s[p10_i], 4), round(qa_s[p10_i], 4)],
            "trimmed_5pct_mean_before_after": [
                round(statistics.fmean(qb_s[k5:len(qb_s) - k5] or qb_s), 4),
                round(statistics.fmean(qa_s[k5:len(qa_s) - k5] or qa_s), 4),
            ],
            "trimmed_1pct_mean_before_after": [
                round(statistics.fmean(qb_s[k1:len(qb_s) - k1] or qb_s), 4),
                round(statistics.fmean(qa_s[k1:len(qa_s) - k1] or qa_s), 4),
            ],
            "wilcoxon_after_gt_before": wilcoxon_signed_rank_test(q_after_list, q_before_list, alternative="greater"),
            "n_tail_stars_q_after_lt_minus5": sum(1 for v in q_after_list if v < -5.0),
            "tail_stars_q_after_lt_minus5": q_outlier_stars[:10],
        })

    pred_q_common_legacy = _summarize_q_common_block(q_common_records, q_common_legacy_waterfall, suffix="")
    pred_q_common_v128_eq = _summarize_q_common_block(q_common_v128_records, q_common_v128_waterfall, suffix="")
    pred_q_common_v128_iv = _summarize_q_common_block(q_common_v128_records, q_common_v128_waterfall, suffix="_invvar")

    # Label-blind all-valid LOO primary summary (RV-09, RV-10, RV-11)
    blind_ws_tails: Dict[str, Any] = {}
    for mkey, md in blind_mh.items():
        if md["x1"]:
            rr_mh_b = mantel_haenszel_rr(md["x1"], md["n1"], md["x0"], md["n0"])
            ws_p_b = within_star_exact_hypergeom_p(
                md["x1"],
                md["n1"],
                [a + b for a, b in zip(md["x1"], md["x0"])],
                [a + b for a, b in zip(md["n1"], md["n0"])],
            )
            blind_ws_tails[mkey] = {
                "n_stars": len(md["x1"]),
                "b20_k": sum(md["x1"]),
                "b20_n": sum(md["n1"]),
                "cln_k": sum(md["x0"]),
                "cln_n": sum(md["n0"]),
                "rr_mh": round(rr_mh_b, 4) if rr_mh_b is not None else None,
                "within_star_exact": ws_p_b,
            }
    blind_gt5 = _rate_cmp(blind_b20_z_pred, blind_cln_z_pred, 5.0)
    blind_sp_rr = (
        mantel_haenszel_rr(
            blind_snr_phase_mh["x1"], blind_snr_phase_mh["n1"],
            blind_snr_phase_mh["x0"], blind_snr_phase_mh["n0"],
        )
        if blind_snr_phase_mh["x1"]
        else None
    )
    blind_sp_ws = (
        within_star_exact_hypergeom_p(
            blind_snr_phase_mh["x1"],
            blind_snr_phase_mh["n1"],
            [a + b for a, b in zip(blind_snr_phase_mh["x1"], blind_snr_phase_mh["x0"])],
            [a + b for a, b in zip(blind_snr_phase_mh["n1"], blind_snr_phase_mh["n0"])],
        )
        if blind_snr_phase_mh["x1"]
        else None
    )
    label_blind_all_valid_loo = {
        "n_paired_stars_fitted": n_stars,
        "n_loo_b20_transits_h_lt_0p85": len(blind_b20_z_pred),
        "n_loo_cln_transits_h_lt_0p85": len(blind_cln_z_pred),
        "median_abs_resid_kms_b20_vs_cln_loo": [
            round(statistics.median(blind_b20_abs), 4) if blind_b20_abs else None,
            round(statistics.median(blind_cln_abs), 4) if blind_cln_abs else None,
        ],
        "extreme_tails": {
            "gt_5sigma_pred_se_h_lt_0p85": blind_gt5,
            "gt_20_kms": _rate_cmp(blind_b20_abs, blind_cln_abs, 20.0),
            "gt_50_kms": _rate_cmp(blind_b20_abs, blind_cln_abs, 50.0),
            "gt_100_kms": _rate_cmp(blind_b20_abs, blind_cln_abs, 100.0),
        },
        "automatic_rejection_cost_gt5sigma": {
            "events_captured_by_bit20": blind_gt5["b20_k"],
            "events_total_gt5sigma": blind_gt5["b20_k"] + blind_gt5["cln_k"],
            "events_missed_clean": blind_gt5["cln_k"],
            "flagged_below_5sigma_threshold": blind_gt5["b20_n"] - blind_gt5["b20_k"],
            "flagged_total": blind_gt5["b20_n"],
        },
        "within_star_stratified_tails": blind_ws_tails,
        "snr_and_phase_overlap_sensitivity": {
            "total_star_snr_phase_cells": blind_snr_phase_total_cells,
            "overlap_cells_both_labels": blind_snr_phase_overlap_cells,
            "overlap_b20_k": sum(blind_snr_phase_mh["x1"]),
            "overlap_b20_n": sum(blind_snr_phase_mh["n1"]),
            "overlap_cln_k": sum(blind_snr_phase_mh["x0"]),
            "overlap_cln_n": sum(blind_snr_phase_mh["n0"]),
            "rr_mh": round(blind_sp_rr, 4) if blind_sp_rr is not None else None,
            "within_star_exact": blind_sp_ws,
        },
    }

    within_star_tails: Dict[str, Any] = {}
    for mkey, md in mh_int.items():
        if md["x1"]:
            rr_mh = mantel_haenszel_rr(md["x1"], md["n1"], md["x0"], md["n0"])
            ws_p = within_star_exact_hypergeom_p(
                md["x1"],
                md["n1"],
                [a + b for a, b in zip(md["x1"], md["x0"])],
                [a + b for a, b in zip(md["n1"], md["n0"])],
            )
            within_star_tails[mkey] = {
                "n_stars": len(md["x1"]),
                "rr_mh": round(rr_mh, 4) if rr_mh is not None else None,
                "within_star_exact": ws_p,
            }
    unphys_summary: Dict[str, Any] = {}
    for ck, cd in unphys_cuts.items():
        ob, oa, cb, ca = cd["out_b"], cd["out_a"], cd["cln_b"], cd["cln_a"]
        unphys_summary[ck] = {
            "outliers_before": ob,
            "outliers_after": oa,
            "outliers_removed": ob - oa,
            "clean_before": cb,
            "clean_after": ca,
            "clean_retention_frac": round(ca / cb, 4) if cb > 0 else None,
            "fisher_p_greater": fisher_exact_greater_p(ob - oa, oa, cb - ca, ca) if (ob > 0 and cb > 0) else None,
        }
    out_rej_b = cohort_outlier_before - cohort_outlier_after
    cln_drop_b = cohort_clean_before - cohort_clean_after
    return {
        "loo_leverage_max": loo_leverage_max,
        "label_blind_all_valid_loo": label_blind_all_valid_loo,
        "a1_model_free_paired_observables": {
            "n_paired_stars_any": len(a1_err_b20_meds),
            "formal_rv_error_median_b20_vs_cln_kms": [
                round(statistics.median(a1_err_b20_meds), 4) if a1_err_b20_meds else None,
                round(statistics.median(a1_err_cln_meds), 4) if a1_err_cln_meds else None,
            ],
            "formal_rv_error_wilcoxon_b20_gt_cln": wilcoxon_signed_rank_test(a1_err_b20_meds, a1_err_cln_meds, alternative="greater"),
            "expected_snr_median_cln_vs_b20": [
                round(statistics.median(a1_snr_cln_meds), 4) if a1_snr_cln_meds else None,
                round(statistics.median(a1_snr_b20_meds), 4) if a1_snr_b20_meds else None,
            ],
            "expected_snr_wilcoxon_cln_gt_b20": wilcoxon_signed_rank_test(a1_snr_cln_meds, a1_snr_b20_meds, alternative="greater"),
        },
        "n_paired_stars_fitted": n_stars,
        "n_oos_b20_transits": len(b20_oos_abs),
        "n_loo_cln_transits": len(cln_loo_abs),
        "median_abs_resid_kms_b20_vs_cln_loo": [
            round(statistics.median(b20_oos_abs), 4),
            round(statistics.median(cln_loo_abs), 4),
        ],
        "abs_resid_mwu_b20_gt_cln": mann_whitney_u_test(b20_oos_abs, cln_loo_abs, alternative="greater"),
        "star_median_abs_resid_wls_wilcoxon": wilcoxon_signed_rank_test(star_med_wls_b20, star_med_wls_cln, alternative="greater"),
        "star_median_abs_resid_ols_wilcoxon": wilcoxon_signed_rank_test(star_med_ols_b20, star_med_ols_cln, alternative="greater"),
        "extreme_tails": {
            "gt_5sigma_formal_rv_err": _rate_cmp(b20_oos_z_rv, cln_loo_z_rv, 5.0),
            "gt_5sigma_pred_se": _rate_cmp(b20_oos_z_pred, cln_loo_z_pred, 5.0),
            "gt_5sigma_pred_se_h_aug_lt_0p85": _rate_cmp(b20_oos_z_pred_h85, cln_loo_z_pred, 5.0),
            "gt_20_kms": _rate_cmp(b20_oos_abs, cln_loo_abs, 20.0),
            "gt_50_kms": _rate_cmp(b20_oos_abs, cln_loo_abs, 50.0),
            "gt_100_kms": _rate_cmp(b20_oos_abs, cln_loo_abs, 100.0),
        },
        "within_star_stratified_tails": within_star_tails,
        "outlier_transition_4way_all583": outlier_4way_all,
        "outlier_transition_4way_paired391": outlier_4way_paired,
        "star_cluster_gt5sigma_pred_h85_diff": {
            "n_clusters": len(star_d_5sig_pred),
            "mean_d_i": round(statistics.fmean(star_d_5sig_pred), 5) if star_d_5sig_pred else None,
            "wilcoxon_greater": wilcoxon_signed_rank_test(star_d_5sig_pred, [0.0] * len(star_d_5sig_pred), alternative="greater"),
        },
        "high_snr_restricted_subset_snr_ge_5_err_le_10": {
            "n_b20": len(hi_snr_b20_abs),
            "n_cln": len(hi_snr_cln_abs),
            "abs_resid_median_kms": [
                round(statistics.median(hi_snr_b20_abs), 4) if hi_snr_b20_abs else None,
                round(statistics.median(hi_snr_cln_abs), 4) if hi_snr_cln_abs else None,
            ],
            "abs_resid_mwu": mann_whitney_u_test(hi_snr_b20_abs, hi_snr_cln_abs, alternative="greater"),
            "z_sigma_rv_mwu": mann_whitney_u_test(hi_snr_b20_z, hi_snr_cln_z, alternative="greater"),
        },
        "orbit_rms_before_after_median_kms": [
            round(statistics.median(rms_before_list), 4),
            round(statistics.median(rms_after_list), 4),
        ],
        "orbit_rms_wls_wilcoxon_before_gt_after": wilcoxon_signed_rank_test(rms_before_list, rms_after_list, alternative="greater"),
        "orbit_rms_ols_wilcoxon_before_gt_after": wilcoxon_signed_rank_test(rms_ols_before_list, rms_ols_after_list, alternative="greater"),
        "chi2_nu_before_after_median": [
            round(statistics.median(chi2_before_list), 4),
            round(statistics.median(chi2_after_list), 4),
        ],
        "chi2_nu_wilcoxon_before_gt_after": wilcoxon_signed_rank_test(chi2_before_list, chi2_after_list, alternative="greater"),
        "predictive_Q_55_45_n_cln_ge_8": pred_q_summary,
        "predictive_Q_common_test_n_cln_ge_8": pred_q_common_legacy,
        "predictive_Q_common_v128_equal_epoch": pred_q_common_v128_eq,
        "predictive_Q_common_v128_invvar": pred_q_common_v128_iv,
        "n_stars_rms_improved": n_rms_improved,
        "frac_stars_rms_improved": round(n_rms_improved / n_stars, 4),
        "broken_orbit_purity_cuts": {
            "orbit_rms_gt_20_kms": _broken_cut(rms_before_list, rms_after_list, 20.0),
            "orbit_rms_gt_15_kms": _broken_cut(rms_before_list, rms_after_list, 15.0),
            "orbit_chi2_nu_gt_5": _broken_cut(chi2_before_list, chi2_after_list, 5.0),
            "orbit_chi2_nu_gt_3": _broken_cut(chi2_before_list, chi2_after_list, 3.0),
        },
        "unphysical_high_fm_spec_purity_cuts_live_scalar": unphys_summary,
        "cohort_outlier_purity": {
            "estimator": "gaia_scalar_wls_all_epochs",
            "n_valid_rv_stars": cohort_n_valid_stars,
            "n_pass_N_valid_ge_6_before": cohort_pass_before,
            "n_pass_N_clean_ge_6_after": cohort_pass_after,
            "extreme_fm_outliers_before": cohort_outlier_before,
            "extreme_fm_outliers_after": cohort_outlier_after,
            "refitted_outliers_after_total": (
                outlier_4way_all["fm_spec_ge_10_and_10x_ast"]["base_out_retained"]
                + outlier_4way_all["fm_spec_ge_10_and_10x_ast"]["base_cln_newly_out"]
            ),
            "refitted_clean_after_total": (
                outlier_4way_all["fm_spec_ge_10_and_10x_ast"]["base_cln_stayed_cln"]
                + outlier_4way_all["fm_spec_ge_10_and_10x_ast"]["base_out_cleared"]
            ),
            "outliers_removed_by_b20_mask": out_rej_b,
            "outlier_rejection_frac": round(out_rej_b / cohort_outlier_before, 4) if cohort_outlier_before > 0 else None,
            "clean_non_outliers_before": cohort_clean_before,
            "clean_non_outliers_after": cohort_clean_after,
            "clean_retention_frac": round(cohort_clean_after / cohort_clean_before, 4) if cohort_clean_before > 0 else None,
            "fisher_p_greater_outlier_vs_clean_removal": (
                fisher_exact_greater_p(out_rej_b, cohort_outlier_after, cln_drop_b, cohort_clean_after)
                if cohort_outlier_before > 0 and cohort_clean_before > 0
                else None
            ),
        },
        "top_rms_reduction_examples": star_summaries[:5],
        "star_k1_map": {k: round(v, 4) for k, v in sorted(star_k1_map.items())},
        "star_k0_map": {k: round(v, 4) for k, v in sorted(star_k0_map.items())},
        "star_k1_ast_min_map": {k: round(v, 4) for k, v in sorted(star_k0_map.items())},
        "star_k_phot_map": {k: round(v, 4) for k, v in sorted(star_k_phot_map.items())},
        "star_k1_source_counts": {
            "max_k0_and_clean_wls": sum(1 for v in star_k1_source_map.values() if v.startswith("max(")),
            "k0_unprojected_only": sum(1 for v in star_k1_source_map.values() if v == "k0_unprojected_only"),
            "k_phot_projected_available": len(star_k_phot_map),
        },
        "_paired_fit_inputs": paired_fit_inputs,
    }


VIZIER_CATALOG_SPECS: Tuple[Dict[str, Any], ...] = (
    {
        "catalog": "V/156/dr7slrs",
        "survey": "LAMOST_DR7_LRS",
        "resource_tok": "#RESOURCE=yCat_5156",
        "table_tok": "#Name: V/156/dr7slrs",
        "tap_table": "V/156/dr7slrs",
        "tap_key_col": "ObsID",
        "tap_ra_col": "RAJ2000",
        "tap_dec_col": "DEJ2000",
        "tap_cols": ("ObsID", "RAJ2000", "DEJ2000", "RV", "e_RV"),
        "asu_out_cols": "_q,RAJ2000,DEJ2000,ObsID,RV,e_RV",
    },
    {
        "catalog": "V/156/dr7mrs",
        "survey": "LAMOST_DR7_MRS",
        "resource_tok": "#RESOURCE=yCat_5156",
        "table_tok": "#Name: V/156/dr7mrs",
        "tap_table": "V/156/dr7mrs",
        "tap_key_col": "MObsID",
        "tap_ra_col": "RAJ2000",
        "tap_dec_col": "DEJ2000",
        "tap_cols": ("MObsID", "RAJ2000", "DEJ2000", "RVb0", "e_RVb0", "RVr0", "e_RVr0", "RVbr0", "e_RVbr0", "snr"),
        "asu_out_cols": "_q,RAJ2000,DEJ2000,MObsID,RVb0,e_RVb0,RVr0,e_RVr0,RVbr0,e_RVbr0,snr",
    },
    {
        "catalog": "III/286/catalog",
        "survey": "APOGEE_DR17",
        "resource_tok": "#RESOURCE=yCat_3286",
        "table_tok": "#Name: III/286/catalog",
        "tap_table": "III/286/catalog",
        "tap_key_col": "APOGEE",
        "tap_ra_col": "RAJ2000",
        "tap_dec_col": "DEJ2000",
        "tap_cols": ("APOGEE", "RAJ2000", "DEJ2000", "HRV", "e_HRV"),
        "asu_out_cols": "_q,RAJ2000,DEJ2000,APOGEE,HRV,e_HRV",
    },
    {
        "catalog": "J/MNRAS/506/150/spect",
        "survey": "GALAH_DR3",
        "resource_tok": "#RESOURCE=yCat_75060150",
        "table_tok": "#Name: J/MNRAS/506/150/spect",
        "tap_table": "J/MNRAS/506/150/spect",
        "tap_key_col": "sobject_id",
        "tap_ra_col": "RAJ2000",
        "tap_dec_col": "DEJ2000",
        "tap_cols": ("sobject_id", "RAJ2000", "DEJ2000", "RVgalah", "e_RVgalah"),
        "asu_out_cols": "_q,RAJ2000,DEJ2000,sobject_id,RVgalah,e_RVgalah",
    },
    {
        "catalog": "III/283/ravedr6",
        "survey": "RAVE_DR6",
        "resource_tok": "#RESOURCE=yCat_3283",
        "table_tok": "#Name: III/283/ravedr6",
        "tap_table": "III/283/ravedr6",
        "tap_key_col": "ObsID",
        "tap_ra_col": "RAJ2000",
        "tap_dec_col": "DEJ2000",
        "tap_cols": ("ObsID", "RAJ2000", "DEJ2000", "HRV", "e_HRV"),
        "asu_out_cols": "_q,RAJ2000,DEJ2000,ObsID,HRV,e_HRV",
    },
)


def _build_vizier_multipart_body(
    catalog: str,
    coords: Sequence[Tuple[float, float]],
    radius_arcsec: float,
    out_cols: str,
    boundary: str = "----AstroCatalogVizieRBoundary7MA4YWxk",
) -> Tuple[bytes, str]:
    """Build standard VizieR ASU multipart/form-data coordinate-list POST payload."""
    parts: List[str] = []
    for k, v in (
        ("-source", catalog),
        ("-c.rs", f"{radius_arcsec:.1f}"),
        ("-out", out_cols),
        ("-out.max", "unlimited"),
    ):
        parts.append(f'--{boundary}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n')
    coord_body = "\n".join(f"{ra:.6f} {dec:+.6f}" for ra, dec in coords) + "\n"
    parts.append(
        f'--{boundary}\r\nContent-Disposition: form-data; name="-c"; filename="coords.txt"\r\n'
        f"Content-Type: text/plain\r\n\r\n{coord_body}\r\n"
    )
    parts.append(f"--{boundary}--\r\n")
    return "".join(parts).encode("utf-8"), f"multipart/form-data; boundary={boundary}"


def _build_tapvizier_upload_body(
    spec: Dict[str, Any],
    coords: Sequence[Tuple[float, float]],
    radius_arcsec: float,
    maxrec: int = 50000,
    boundary: str = "----AstroCatalogTAPVizieRBoundary7MA4YWxk",
) -> Tuple[bytes, str, str]:
    """
    Build keyed TAPVizieR ADQL POST payload with VOTable target upload and
    LEFT OUTER JOIN (NET-04). Uses strictly allowlisted table and column identifiers.
    """
    rad_deg = float(radius_arcsec) / 3600.0
    vot_lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">',
        '<RESOURCE><TABLE name="targets">',
        '<FIELD name="qid" datatype="int"/>',
        '<FIELD name="ra_deg" datatype="double"/>',
        '<FIELD name="dec_deg" datatype="double"/>',
        '<FIELD name="radius_deg" datatype="double"/>',
        "<DATA><TABLEDATA>",
    ]
    for qid, (ra_v, dec_v) in enumerate(coords, start=1):
        vot_lines.append(
            f"<TR><TD>{qid}</TD><TD>{ra_v:.8f}</TD><TD>{dec_v:.8f}</TD><TD>{rad_deg:.10f}</TD></TR>"
        )
    vot_lines.append("</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>")
    vot_xml = "\n".join(vot_lines)

    tbl = str(spec["tap_table"])
    ra_c = str(spec["tap_ra_col"])
    dec_c = str(spec["tap_dec_col"])
    proj = ", ".join(f'c."{col}"' for col in spec["tap_cols"])
    adql = (
        f'SELECT t.qid, {proj} '
        f'FROM TAP_UPLOAD.targets AS t '
        f'LEFT OUTER JOIN "{tbl}" AS c '
        f"ON 1=CONTAINS(POINT('ICRS', c.\"{ra_c}\", c.\"{dec_c}\"), "
        f"CIRCLE('ICRS', t.ra_deg, t.dec_deg, t.radius_deg))"
    )
    parts: List[str] = []
    for k, v in (
        ("REQUEST", "doQuery"),
        ("LANG", "ADQL"),
        ("FORMAT", "votable"),
        ("MAXREC", str(int(maxrec))),
        ("UPLOAD", "targets,param:targets"),
        ("QUERY", adql),
    ):
        parts.append(f'--{boundary}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n')
    parts.append(
        f'--{boundary}\r\nContent-Disposition: form-data; name="targets"; filename="targets.vot"\r\n'
        f"Content-Type: application/x-votable+xml\r\n\r\n{vot_xml}\r\n"
    )
    parts.append(f"--{boundary}--\r\n")
    return "".join(parts).encode("utf-8"), f"multipart/form-data; boundary={boundary}", adql


def _parse_tapvizier_votable(
    xml_txt: str,
    chunk_sids: Sequence[str],
    spec: Dict[str, Any],
    *,
    maxrec: int = 50000,
) -> Tuple[Dict[str, List[Dict[str, str]]], set[str]]:
    """
    Fail-closed TAPVizieR VOTable parser (NET-04, NET-08):
      - Rejects empty payloads, <!DOCTYPE, <!ENTITY (external entity / XXE defense).
      - Inspects ALL <INFO name="QUERY_STATUS"> nodes through EOF; requires initial OK
        and rejects ANY ERROR or OVERFLOW anywhere (including trailing post-TABLE nodes).
      - Rejects suspicious exact-MAXREC truncation.
      - Verifies every LEFT OUTER JOIN qid against chunk_sids; preserves null-key rows
        as COMPLETE_NO_MATCH and non-null key rows as COMPLETE_MATCH.
    """
    if not xml_txt or not xml_txt.strip():
        raise RuntimeError(f"TAPVizieR/{spec['survey']}: empty XML response")
    low = xml_txt.lower()
    if "<!doctype" in low or "<!entity" in low:
        raise RuntimeError(f"TAPVizieR/{spec['survey']}: disallowed XML DOCTYPE/ENTITY declaration")
    try:
        root = ET.fromstring(xml_txt)
    except ET.ParseError as exc:
        raise RuntimeError(f"TAPVizieR/{spec['survey']}: malformed VOTable XML: {exc}") from exc

    def _local(tag: str) -> str:
        return tag.rsplit("}", 1)[-1] if "}" in tag else tag

    statuses: List[str] = []
    for elem in root.iter():
        if _local(elem.tag) == "INFO" and str(elem.attrib.get("name", "")).upper() == "QUERY_STATUS":
            statuses.append(str(elem.attrib.get("value", "")).strip().upper())
    if not statuses or statuses[0] != "OK":
        raise RuntimeError(f"TAPVizieR/{spec['survey']}: missing/non-OK initial QUERY_STATUS: {statuses!r}")
    if any(s != "OK" for s in statuses):
        raise RuntimeError(f"TAPVizieR/{spec['survey']}: trailing non-OK QUERY_STATUS detected: {statuses!r}")

    table_elem = None
    for elem in root.iter():
        if _local(elem.tag) == "TABLE":
            table_elem = elem
            break
    if table_elem is None:
        raise RuntimeError(f"TAPVizieR/{spec['survey']}: missing <TABLE> in VOTable")

    fields: List[str] = [
        str(ch.attrib.get("name", "")).strip()
        for ch in table_elem
        if _local(ch.tag) == "FIELD"
    ]
    if not fields or "qid" not in fields:
        raise RuntimeError(f"TAPVizieR/{spec['survey']}: missing qid column in VOTable fields: {fields!r}")
    key_col = str(spec["tap_key_col"])
    expected_cols = set(spec["tap_cols"])
    if not expected_cols.issubset(set(fields)):
        raise RuntimeError(
            f"TAPVizieR/{spec['survey']}: schema drift -- missing columns {sorted(expected_cols - set(fields))}"
        )

    out: Dict[str, List[Dict[str, str]]] = {}
    verified_sids: set[str] = set()
    n_rows = 0
    for tr in table_elem.iter():
        if _local(tr.tag) != "TR":
            continue
        tds = [((td.text or "").strip()) for td in tr if _local(td.tag) == "TD"]
        if len(tds) != len(fields):
            raise RuntimeError(
                f"TAPVizieR/{spec['survey']}: ragged <TR> width {len(tds)} != {len(fields)}"
            )
        n_rows += 1
        rec = dict(zip(fields, tds))
        q_raw = rec.get("qid", "")
        if not q_raw.isdigit():
            raise RuntimeError(f"TAPVizieR/{spec['survey']}: non-integer qid={q_raw!r}")
        q_idx = int(q_raw) - 1
        if not (0 <= q_idx < len(chunk_sids)):
            raise RuntimeError(f"TAPVizieR/{spec['survey']}: out-of-range qid={q_raw!r} for chunk {len(chunk_sids)}")
        sid = chunk_sids[q_idx]
        verified_sids.add(sid)
        # Non-empty key column (or finite coordinate/RV when key is nullable) indicates matched catalog row
        has_row = bool(rec.get(key_col, "")) or any(
            bool(rec.get(c, "")) for c in spec["tap_cols"] if c not in ("RAJ2000", "DEJ2000")
        )
        if has_row:
            rec["_survey"] = str(spec["survey"])
            rec["_transport"] = "tapvizier"
            out.setdefault(sid, []).append(rec)
    if maxrec > 0 and n_rows >= maxrec:
        raise RuntimeError(f"TAPVizieR/{spec['survey']}: hit exact MAXREC cap ({n_rows} >= {maxrec})")
    return out, verified_sids


def _validate_archive_text_payload(txt: str, label: str) -> None:
    """Fail-closed archive text guard rejecting empty payloads, HTML/XML errors, JDBC/SQL errors, and IVOA QUERY_STATUS=ERROR/OVERFLOW (DD-2)."""
    if not txt or not txt.strip():
        raise RuntimeError(f"{label}: empty archive response payload")
    low = txt.lower()
    head = low[:1024].lstrip()
    if head.startswith("<html") or head.startswith("<!doctype") or head.startswith("<votable") or head.startswith("<?xml"):
        raise RuntimeError(f"{label}: HTML/XML/VOTable payload returned instead of tabular text: {txt[:200]!r}")
    for bad_tok in (
        'query_status" value="error',
        'query_status" value="overflow',
        "query_status=error",
        "query_status=overflow",
        "#error",
        "#overflow",
        "java.sql.",
        "jdbc",
        "ora-0",
        "ora-1",
        "ora-2",
        "502 bad gateway",
        "503 service unavailable",
        "504 gateway time",
    ):
        if bad_tok in low:
            raise RuntimeError(f"{label}: upstream archive error/overflow marker {bad_tok!r} detected in response")


def _parse_vizier_batch_tsv_verified(
    txt: str,
    chunk_sids: Sequence[str],
    chunk_coords: Sequence[Tuple[float, float]],
    catalog: str,
    survey_name: str,
    resource_tok: str,
) -> Tuple[Dict[str, List[Dict[str, str]]], set[str]]:
    """
    Per-target block-verified VizieR ASU-TSV parser (NET-05, NET-08):
      - Rejects empty/HTML/XML/error/overflow payloads and wrong catalog blocks.
      - Maps every `#Name:` / `#Constraint` block to its exact unique target ordinal.
      - Rejects duplicate target blocks (preventing 107-block forged count with 1 repeat + 1 missing).
      - Rejects torn/ragged final rows (discarding unprovable blocks instead of fabricating zeros).
      - On intact partial responses (e.g., 62 cleanly closed blocks out of 107), commits ONLY the
        verified intact keys and leaves the missing keys (e.g., 45) explicitly UNRESOLVED!
    """
    _validate_archive_text_payload(txt, f"VizieR/{survey_name}")
    if resource_tok and resource_tok not in txt:
        raise RuntimeError(f"VizieR/{survey_name}: missing expected resource marker {resource_tok!r}")

    coord_to_indices: Dict[str, List[int]] = {}
    for idx_c, (ra_v, dec_v) in enumerate(chunk_coords):
        ck = f"{ra_v:.6f} {dec_v:+.6f}"
        coord_to_indices.setdefault(ck, []).append(idx_c)
    coord_cursor: Dict[str, int] = {k: 0 for k in coord_to_indices}

    lines = txt.splitlines()
    # Parse exact VizieR ASU-TSV grammar:
    #   #RESOURCE=... -> optional resource-level #Name: <parent_cat> -> #Constraint <ra> <dec>
    #   -> #Table <tbl> -> table-level #Name: <exact_catalog> -> optional TSV header + 2 unit/dash lines + rows
    blocks: List[Dict[str, Any]] = []
    cur_blk: Optional[Dict[str, Any]] = None
    in_resource_hdr = False
    expect_table_name = False
    pending_constraint: Optional[str] = None
    for raw_ln in lines:
        ln = raw_ln.rstrip("\r")
        if ln.startswith("#RESOURCE="):
            in_resource_hdr = True
            expect_table_name = False
            pending_constraint = None
            cur_blk = None
            continue
        if ln.startswith("#Constraint "):
            c_txt = ln[len("#Constraint "):].strip()
            c_parts = c_txt.split()
            pending_constraint = f"{c_parts[0]} {c_parts[1]}" if len(c_parts) >= 2 else c_txt
            in_resource_hdr = False
            continue
        if ln.startswith("#Table\t") or ln.startswith("#TABLE="):
            in_resource_hdr = False
            expect_table_name = True
            cur_blk = None
            continue
        if ln.startswith("#Name:"):
            name_val = ln.split(":", 1)[1].strip()
            if in_resource_hdr and not expect_table_name:
                # Resource-level catalog header (e.g. "#Name: V/156" or empty "#Name:" on targets 2..N)
                continue
            if name_val != catalog:
                raise RuntimeError(
                    f"VizieR/{survey_name}: wrong catalog block #Name: {name_val!r} != expected {catalog!r}"
                )
            cur_blk = {
                "name": name_val,
                "constraint": pending_constraint,
                "header": None,
                "skip_u": 0,
                "rows": [],
            }
            blocks.append(cur_blk)
            pending_constraint = None
            expect_table_name = False
            continue
        if cur_blk is None:
            continue
        if not ln.strip() or ln.startswith("#"):
            continue
        if cur_blk["header"] is None:
            hdr = [c.strip() for c in ln.split("\t")]
            if "_q" not in hdr:
                raise RuntimeError(f"VizieR/{survey_name}: missing _q column in TSV header: {hdr!r}")
            cur_blk["header"] = hdr
            cur_blk["skip_u"] = 2
            continue
        if cur_blk["skip_u"] > 0:
            cur_blk["skip_u"] -= 1
            continue
        vals = [v.strip() for v in ln.split("\t")]
        if len(vals) != len(cur_blk["header"]):
            raise RuntimeError(
                f"VizieR/{survey_name}: ragged/torn TSV row width {len(vals)} != {len(cur_blk['header'])}: {ln[:160]!r}"
            )
        rec = dict(zip(cur_blk["header"], vals))
        q_raw = rec.get("_q", "").strip()
        if not q_raw.isdigit():
            raise RuntimeError(f"VizieR/{survey_name}: non-integer _q={q_raw!r}")
        q_idx = int(q_raw) - 1
        if not (0 <= q_idx < len(chunk_sids)):
            raise RuntimeError(f"VizieR/{survey_name}: out-of-range _q={q_raw!r} for chunk size {len(chunk_sids)}")
        rec["_survey"] = survey_name
        rec["_transport"] = "asu_tsv"
        cur_blk["rows"].append((q_idx, rec))

    if not blocks:
        raise RuntimeError(f"VizieR/{survey_name}: zero #Name: {catalog} blocks found in payload")

    out: Dict[str, List[Dict[str, str]]] = {}
    verified_sids: set[str] = set()
    seen_indices: set[int] = set()
    for blk_i, blk in enumerate(blocks):
        if blk["header"] is not None and blk["skip_u"] > 0:
            raise RuntimeError(f"VizieR/{survey_name}: truncated header/unit section in block {blk_i}")
        target_idx: Optional[int] = None
        if blk["rows"]:
            q_set = {qi for qi, _ in blk["rows"]}
            if len(q_set) != 1:
                raise RuntimeError(f"VizieR/{survey_name}: mixed _q ordinals {sorted(q_set)} inside single block")
            target_idx = next(iter(q_set))
        if blk["constraint"] is not None:
            cand_idxs = coord_to_indices.get(blk["constraint"])
            if not cand_idxs:
                raise RuntimeError(
                    f"VizieR/{survey_name}: unknown #Constraint {blk['constraint']!r} not in requested chunk"
                )
            if target_idx is not None:
                if target_idx not in cand_idxs:
                    raise RuntimeError(
                        f"VizieR/{survey_name}: _q={target_idx + 1} disagrees with #Constraint {blk['constraint']!r}"
                    )
            else:
                cur_pos = coord_cursor[blk["constraint"]]
                if cur_pos >= len(cand_idxs):
                    raise RuntimeError(
                        f"VizieR/{survey_name}: duplicate #Constraint block for {blk['constraint']!r}"
                    )
                target_idx = cand_idxs[cur_pos]
                coord_cursor[blk["constraint"]] = cur_pos + 1
        elif target_idx is None:
            if len(chunk_sids) == 1 and blk_i == 0:
                target_idx = 0
            elif blk_i < len(chunk_sids):
                target_idx = blk_i
            else:
                raise RuntimeError(
                    f"VizieR/{survey_name}: extra unkeyed block {blk_i} exceeds chunk size {len(chunk_sids)}"
                )
        if target_idx in seen_indices:
            raise RuntimeError(
                f"VizieR/{survey_name}: duplicate target block for index {target_idx} ({chunk_sids[target_idx]})"
            )
        seen_indices.add(target_idx)
        sid = chunk_sids[target_idx]
        verified_sids.add(sid)
        for _, rec in blk["rows"]:
            out.setdefault(sid, []).append(rec)
    return out, verified_sids


def _parse_vizier_batch_tsv(
    txt: str,
    chunk_sids: Sequence[str],
    survey_name: str,
) -> Dict[str, List[Dict[str, str]]]:
    """Backwards-compatible strict ASU-TSV parser validating headers, _q range, and row width."""
    _validate_archive_text_payload(txt, f"VizieR/{survey_name}")
    out: Dict[str, List[Dict[str, str]]] = {}
    header: Optional[List[str]] = None
    skip_u = 0
    for ln in txt.splitlines():
        if (
            ln.startswith("#RESOURCE=")
            or ln.startswith("#Table\t")
            or ln.startswith("#TABLE=")
            or ln.startswith("#Name:")
        ):
            header = None
            skip_u = 0
            continue
        if not ln.strip() or ln.startswith("#"):
            continue
        if header is None:
            header = [c.strip() for c in ln.split("\t")]
            if "_q" not in header:
                raise RuntimeError(f"VizieR/{survey_name}: missing _q column in TSV header: {header!r}")
            skip_u = 2
            continue
        if skip_u > 0:
            skip_u -= 1
            continue
        vals = [v.strip() for v in ln.split("\t")]
        if len(vals) != len(header):
            raise RuntimeError(
                f"VizieR/{survey_name}: ragged TSV row width {len(vals)} != header width {len(header)}: {ln[:160]!r}"
            )
        rec = dict(zip(header, vals))
        q_raw = rec.get("_q", "").strip()
        if not q_raw.isdigit():
            raise RuntimeError(f"VizieR/{survey_name}: non-integer _q={q_raw!r}")
        q_idx = int(q_raw) - 1
        if not (0 <= q_idx < len(chunk_sids)):
            raise RuntimeError(f"VizieR/{survey_name}: out-of-range _q={q_raw!r} for chunk size {len(chunk_sids)}")
        rec["_survey"] = survey_name
        out.setdefault(chunk_sids[q_idx], []).append(rec)
    return out


def _paired_star_bootstrap_rr(
    x1: Sequence[int],
    n1: Sequence[int],
    x0: Sequence[int],
    n0: Sequence[int],
    *,
    b_draws: int = 100000,
    seed: int = 4244,
    cohort_code: int = 0,
) -> Dict[str, Any]:
    """
    Paired-star Mantel-Haenszel & pooled RR bootstrap (RV-22, STAT-03):
      - Resamples whole paired stars with pinned PCG64(SeedSequence([seed, cohort_code])).
      - Distinguishes finite draws (den > 0), unbounded positive/zero draws (+inf),
        and undefined 0/0 draws without dropping mass or emitting non-JSON Infinity/NaN.
    """
    m = len(x1)
    if m == 0 or b_draws <= 0:
        return {"B": b_draws, "seed": seed, "n_stars": m, "status": "EMPTY"}
    try:
        import numpy as np  # type: ignore[import-not-found]
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([int(seed), int(cohort_code)])))
        a = np.array(x1, dtype=np.float64)
        n1_a = np.array(n1, dtype=np.float64)
        c = np.array(x0, dtype=np.float64)
        n0_a = np.array(n0, dtype=np.float64)
        tot = n1_a + n0_a
        w_num = (a * n0_a) / tot
        w_den = (c * n1_a) / tot
        # Chunked to keep peak RAM < 10 MB even at B=100,000
        chunk = 10000
        fin_vals: List[Any] = []
        n_pos_inf = 0
        n_undef = 0
        for start in range(0, b_draws, chunk):
            bs = min(chunk, b_draws - start)
            idx = rng.integers(0, m, size=(bs, m))
            nums = np.sum(w_num[idx], axis=1)
            dens = np.sum(w_den[idx], axis=1)
            is_pos_inf = (nums > 0.0) & (dens == 0.0)
            is_undef = (nums == 0.0) & (dens == 0.0)
            is_fin = dens > 0.0
            n_pos_inf += int(np.sum(is_pos_inf))
            n_undef += int(np.sum(is_undef))
            if np.any(is_fin):
                fin_vals.append(nums[is_fin] / dens[is_fin])
        fin_all = np.sort(np.concatenate(fin_vals)) if fin_vals else np.array([], dtype=np.float64)
        n_fin = int(fin_all.size)
        n_defined = n_fin + n_pos_inf
        if n_defined == 0:
            return {
                "B": b_draws,
                "seed": seed,
                "cohort_code": cohort_code,
                "n_stars": m,
                "lower": None,
                "upper": None,
                "upper_kind": "undefined",
                "n_finite": 0,
                "n_pos_inf": 0,
                "n_undefined_0_over_0": n_undef,
                "undefined_frac": 1.0,
            }
        # Empirical order-statistic 95% CI over defined draws (finite + +inf)
        lo_k = int(math.floor(0.025 * (n_defined - 1)))
        hi_k = int(math.ceil(0.975 * (n_defined - 1)))
        lower = float(fin_all[lo_k]) if lo_k < n_fin else None
        if hi_k < n_fin:
            upper: Optional[float] = float(fin_all[hi_k])
            upper_kind = "finite"
        else:
            upper = None
            upper_kind = "positive_infinity"
        fin_ci = (
            [round(float(np.quantile(fin_all, 0.025)), 4), round(float(np.quantile(fin_all, 0.975)), 4)]
            if n_fin >= 2
            else None
        )
        return {
            "B": b_draws,
            "seed": seed,
            "cohort_code": cohort_code,
            "n_stars": m,
            "lower": round(lower, 4) if lower is not None else None,
            "upper": round(upper, 4) if upper is not None else None,
            "upper_kind": upper_kind,
            "finite_positive_denom_ci95": fin_ci,
            "n_finite": n_fin,
            "n_pos_inf": n_pos_inf,
            "pos_inf_frac": round(n_pos_inf / float(b_draws), 6),
            "n_undefined_0_over_0": n_undef,
            "undefined_frac": round(n_undef / float(b_draws), 6),
        }
    except ImportError:
        import random
        rng_py = random.Random(int(seed) * 1009 + int(cohort_code))
        w_num_py = [(x1[i] * n0[i]) / (n1[i] + n0[i]) for i in range(m)]
        w_den_py = [(x0[i] * n1[i]) / (n1[i] + n0[i]) for i in range(m)]
        b_use = min(b_draws, 5000)
        fin_py: List[float] = []
        n_pos_inf = 0
        n_undef = 0
        for _ in range(b_use):
            num = 0.0
            den = 0.0
            for _j in range(m):
                k_i = rng_py.randrange(m)
                num += w_num_py[k_i]
                den += w_den_py[k_i]
            if den > 0.0:
                fin_py.append(num / den)
            elif num > 0.0:
                n_pos_inf += 1
            else:
                n_undef += 1
        fin_py.sort()
        n_fin = len(fin_py)
        n_defined = n_fin + n_pos_inf
        lo_k = int(math.floor(0.025 * max(0, n_defined - 1)))
        hi_k = int(math.ceil(0.975 * max(0, n_defined - 1)))
        lower = fin_py[lo_k] if lo_k < n_fin else None
        upper = fin_py[hi_k] if hi_k < n_fin else None
        upper_kind = "finite" if upper is not None else ("positive_infinity" if n_pos_inf > 0 else "undefined")
        return {
            "B": b_use,
            "seed": seed,
            "cohort_code": cohort_code,
            "n_stars": m,
            "lower": round(lower, 4) if lower is not None else None,
            "upper": round(upper, 4) if upper is not None else None,
            "upper_kind": upper_kind,
            "n_finite": n_fin,
            "n_pos_inf": n_pos_inf,
            "pos_inf_frac": round(n_pos_inf / float(b_use), 6),
            "n_undefined_0_over_0": n_undef,
            "undefined_frac": round(n_undef / float(b_use), 6),
        }


def summarize_external_cohort(
    raw_by_sid: Dict[str, Sequence[Dict[str, str]]],
    rvs_by_sid: Dict[str, Sequence[Dict[str, Any]]],
    k_map: Dict[str, float],
    *,
    require_two_arm_mrs: bool,
    scale_label: str,
    bootstrap_b: int = 100000,
    bootstrap_seed: int = 4244,
    cohort_code: int = 0,
) -> Dict[str, Any]:
    """
    Unified symmetric external RV cohort evaluator (RV-19, RV-20, RV-21, RV-22):
    Produces the EXACT SAME full schema for both strict (2-arm MRS) and canonical MRS
    cohorts crossed with hybrid K_scale, unprojected K0, or projected K_phot.
    Deduplicates identical visits per (source_id, survey) before taking survey medians.
    """
    survey_priority = ("APOGEE_DR17", "GALAH_DR3", "LAMOST_DR7_MRS", "RAVE_DR6", "LAMOST_DR7_LRS")
    b20_diffs_all: List[float] = []
    cln_diffs_all: List[float] = []
    b20_diffs_pair: List[float] = []
    cln_diffs_pair: List[float] = []
    b20_diffs_nonlrs: List[float] = []
    cln_diffs_nonlrs: List[float] = []
    nonlrs_stars: set[str] = set()
    nonlrs_paired_b20_meds: List[float] = []
    nonlrs_paired_cln_meds: List[float] = []
    paired_star_b20_meds: List[float] = []
    paired_star_cln_meds: List[float] = []
    b20_gt_amp = 0
    cln_gt_amp = 0
    b20_gt_amp_pair = 0
    cln_gt_amp_pair = 0
    b20_n_pair = 0
    cln_n_pair = 0
    b20_gt_50 = 0
    cln_gt_50 = 0
    paired_cluster_d_i: List[float] = []
    paired_mh_x1: List[int] = []
    paired_mh_n1: List[int] = []
    paired_mh_x0: List[int] = []
    paired_mh_n0: List[int] = []
    paired_sids: List[str] = []
    paired_exceedance_contributors: List[Dict[str, Any]] = []
    per_survey_data: Dict[str, Dict[str, Any]] = {
        sv: {"stars": set(), "paired_stars": set(), "b20": [], "cln": []} for sv in survey_priority
    }
    matched_records: List[Dict[str, Any]] = []
    n_paired_stars = 0

    for sid in sorted(raw_by_sid.keys()):
        parsed_by_sv: Dict[str, List[float]] = {}
        seen_visit_keys: set[Tuple[str, str]] = set()
        for rec in raw_by_sid[sid]:
            rv_ext, err_ext, sv = parse_vizier_external_rv_record(
                rec, require_two_arm_mrs=require_two_arm_mrs
            )
            if rv_ext is None or sv not in per_survey_data:
                continue
            vid = str(
                rec.get("ObsID") or rec.get("MObsID") or rec.get("APOGEE") or rec.get("sobject_id") or ""
            ).strip()
            vkey = (sv, f"{vid}|{rv_ext:.6f}|{err_ext if err_ext is not None else ''}")
            if vid and vkey in seen_visit_keys:
                continue
            seen_visit_keys.add(vkey)
            parsed_by_sv.setdefault(sv, []).append(rv_ext)
        if not parsed_by_sv:
            continue

        valid_eps: List[Tuple[int, float]] = []
        for ep in rvs_by_sid.get(sid, ()):
            vf = kit._parse_bool_strict(ep.get("rv_validity_flag"))
            inv = required_mask(ep, "rv_invalid_reason", signed_width=64)
            st = required_mask(ep, "radial_velocity_status", signed_width=64)
            rv = kit._finite(ep.get("radial_velocity"))
            if vf is True and inv == 0 and rv is not None:
                valid_eps.append((st, rv))
        if not valid_eps:
            continue

        k_val = kit._finite(k_map.get(sid))
        if k_val is None or k_val <= 0.0:
            continue
        prim_sv = next((sv for sv in survey_priority if sv in parsed_by_sv), next(iter(parsed_by_sv)))
        rv_ext_prim = statistics.median(parsed_by_sv[prim_sv])
        amp_thresh = max(20.0, 2.0 * k_val)

        star_b20_d: List[float] = []
        star_cln_d: List[float] = []
        star_b20_ex = 0
        star_cln_ex = 0
        for st, rv in valid_eps:
            d = abs(rv - rv_ext_prim)
            if st & kit.GAIA_RVS_STATUS_BIT20_IS_AMBIGUOUS:
                b20_diffs_all.append(d)
                star_b20_d.append(d)
                if d > amp_thresh:
                    b20_gt_amp += 1
                    star_b20_ex += 1
                if d > 50.0:
                    b20_gt_50 += 1
            else:
                cln_diffs_all.append(d)
                star_cln_d.append(d)
                if d > amp_thresh:
                    cln_gt_amp += 1
                    star_cln_ex += 1
                if d > 50.0:
                    cln_gt_50 += 1

        if star_b20_d and star_cln_d:
            n_paired_stars += 1
            paired_sids.append(sid)
            b20_diffs_pair.extend(star_b20_d)
            cln_diffs_pair.extend(star_cln_d)
            paired_star_b20_meds.append(statistics.median(star_b20_d))
            paired_star_cln_meds.append(statistics.median(star_cln_d))
            b20_gt_amp_pair += star_b20_ex
            cln_gt_amp_pair += star_cln_ex
            b20_n_pair += len(star_b20_d)
            cln_n_pair += len(star_cln_d)
            d_i_star = (star_b20_ex / len(star_b20_d)) - (star_cln_ex / len(star_cln_d))
            paired_cluster_d_i.append(d_i_star)
            paired_mh_x1.append(star_b20_ex)
            paired_mh_n1.append(len(star_b20_d))
            paired_mh_x0.append(star_cln_ex)
            paired_mh_n0.append(len(star_cln_d))
            if star_b20_ex > 0 or star_cln_ex > 0:
                paired_exceedance_contributors.append({
                    "source_id": sid,
                    "primary_survey": prim_sv,
                    "amp_thresh_kms": round(amp_thresh, 3),
                    "b20_k": star_b20_ex,
                    "b20_n": len(star_b20_d),
                    "cln_k": star_cln_ex,
                    "cln_n": len(star_cln_d),
                    "d_i": round(d_i_star, 5),
                })

        if prim_sv != "LAMOST_DR7_LRS":
            nonlrs_stars.add(sid)
            b20_diffs_nonlrs.extend(star_b20_d)
            cln_diffs_nonlrs.extend(star_cln_d)
            if star_b20_d and star_cln_d:
                nonlrs_paired_b20_meds.append(statistics.median(star_b20_d))
                nonlrs_paired_cln_meds.append(statistics.median(star_cln_d))

        for sv, sv_rvs in parsed_by_sv.items():
            sv_med = statistics.median(sv_rvs)
            per_survey_data[sv]["stars"].add(sid)
            s_b20, s_cln = [], []
            for st, rv in valid_eps:
                d_sv = abs(rv - sv_med)
                if st & kit.GAIA_RVS_STATUS_BIT20_IS_AMBIGUOUS:
                    s_b20.append(d_sv)
                else:
                    s_cln.append(d_sv)
            per_survey_data[sv]["b20"].extend(s_b20)
            per_survey_data[sv]["cln"].extend(s_cln)
            if s_b20 and s_cln:
                per_survey_data[sv]["paired_stars"].add(sid)

        matched_records.append({
            "source_id": sid,
            "primary_survey": prim_sv,
            "rv_ext_kms": round(rv_ext_prim, 3),
            "k_scale_kms": round(k_val, 3),
            "k_scale_estimator": scale_label,
            "amp_thresh_kms": round(amp_thresh, 3),
            "n_b20_val": len(star_b20_d),
            "n_cln_val": len(star_cln_d),
            "med_diff_b20_kms": round(statistics.median(star_b20_d), 3) if star_b20_d else None,
            "med_diff_cln_kms": round(statistics.median(star_cln_d), 3) if star_cln_d else None,
        })

    per_survey_summary: Dict[str, Any] = {}
    for sv in survey_priority:
        sd = per_survey_data[sv]
        per_survey_summary[sv] = {
            "n_stars": len(sd["stars"]),
            "n_paired": len(sd["paired_stars"]),
            "n_b20_transits": len(sd["b20"]),
            "n_cln_transits": len(sd["cln"]),
            "b20_median_abs_diff_kms": round(statistics.median(sd["b20"]), 4) if sd["b20"] else None,
            "cln_median_abs_diff_kms": round(statistics.median(sd["cln"]), 4) if sd["cln"] else None,
            "mwu_b20_gt_cln": mann_whitney_u_test(sd["b20"], sd["cln"], alternative="greater"),
        }

    nb_all = len(b20_diffs_all)
    nc_all = len(cln_diffs_all)
    rb_amp = (b20_gt_amp / nb_all) if nb_all > 0 else 0.0
    rc_amp = (cln_gt_amp / nc_all) if nc_all > 0 else 0.0
    rb_pair = (b20_gt_amp_pair / b20_n_pair) if b20_n_pair > 0 else 0.0
    rc_pair = (cln_gt_amp_pair / cln_n_pair) if cln_n_pair > 0 else 0.0
    rb_50 = (b20_gt_50 / nb_all) if nb_all > 0 else 0.0
    rc_50 = (cln_gt_50 / nc_all) if nc_all > 0 else 0.0
    pooled_rr_exact = (b20_gt_amp * nc_all) / (nb_all * cln_gt_amp) if (nb_all > 0 and cln_gt_amp > 0) else None
    paired_pooled_rr_exact = (
        (b20_gt_amp_pair * cln_n_pair) / (b20_n_pair * cln_gt_amp_pair)
        if (b20_n_pair > 0 and cln_gt_amp_pair > 0)
        else None
    )

    nz_di = [v for v in paired_cluster_d_i if v != 0.0]
    exact_sign_flip: Optional[Dict[str, Any]] = None
    if 0 < len(nz_di) <= 20:
        n_nz_d = len(nz_di)
        obs_s = sum(nz_di)
        ge_c = 0
        two_c = 0
        for mb in range(1 << n_nz_d):
            sv_s = sum(nz_di[j] if ((mb >> j) & 1) else -nz_di[j] for j in range(n_nz_d))
            if sv_s >= obs_s - 1.0e-12:
                ge_c += 1
            if abs(sv_s) >= abs(obs_s) - 1.0e-12:
                two_c += 1
        exact_sign_flip = {
            "n_nonzero_stars": n_nz_d,
            "n_assignments": 1 << n_nz_d,
            "p_one_sided_greater": ge_c / float(1 << n_nz_d),
            "p_two_sided": two_c / float(1 << n_nz_d),
        }

    ext_rr_mh = mantel_haenszel_rr(paired_mh_x1, paired_mh_n1, paired_mh_x0, paired_mh_n0) if paired_mh_x1 else None
    ext_ws_exact = (
        within_star_exact_hypergeom_p(
            paired_mh_x1,
            paired_mh_n1,
            [a + b for a, b in zip(paired_mh_x1, paired_mh_x0)],
            [a + b for a, b in zip(paired_mh_n1, paired_mh_n0)],
        )
        if paired_mh_x1
        else None
    )
    boot_rr = (
        _paired_star_bootstrap_rr(
            paired_mh_x1, paired_mh_n1, paired_mh_x0, paired_mh_n0,
            b_draws=bootstrap_b, seed=bootstrap_seed, cohort_code=cohort_code,
        )
        if paired_mh_x1 and bootstrap_b > 0
        else None
    )

    # Leave-one-contributor-out influence check (RV-19, RV-22)
    loo_contrib: List[Dict[str, Any]] = []
    if paired_exceedance_contributors and len(paired_mh_x1) >= 2:
        for drop_sid in [c["source_id"] for c in paired_exceedance_contributors]:
            keep_i = [i for i, psid in enumerate(paired_sids) if psid != drop_sid]
            lx1 = [paired_mh_x1[i] for i in keep_i]
            ln1 = [paired_mh_n1[i] for i in keep_i]
            lx0 = [paired_mh_x0[i] for i in keep_i]
            ln0 = [paired_mh_n0[i] for i in keep_i]
            l_rr = mantel_haenszel_rr(lx1, ln1, lx0, ln0)
            l_ws = within_star_exact_hypergeom_p(
                lx1, ln1, [a + b for a, b in zip(lx1, lx0)], [a + b for a, b in zip(ln1, ln0)]
            )
            loo_contrib.append({
                "dropped_source_id": drop_sid,
                "rr_mh": round(l_rr, 4) if l_rr is not None else None,
                "within_star_exact_p_one": l_ws.get("p_one_sided_greater"),
            })

    return {
        "cohort_label": (
            "Mixed-survey external comparison, two usable arms required for MRS"
            if require_two_arm_mrs
            else "Mixed-survey external comparison, canonical MRS admission"
        ),
        "require_two_arm_mrs": bool(require_two_arm_mrs),
        "scale_label": scale_label,
        "n_stars_matched": len(matched_records),
        "n_paired_stars": n_paired_stars,
        "paired_source_ids": paired_sids,
        "pooled_b20_median_abs_diff_kms": round(statistics.median(b20_diffs_all), 5) if b20_diffs_all else None,
        "pooled_cln_median_abs_diff_kms": round(statistics.median(cln_diffs_all), 5) if cln_diffs_all else None,
        "pooled_mwu_b20_gt_cln": mann_whitney_u_test(b20_diffs_all, cln_diffs_all, alternative="greater"),
        "paired_subset": {
            "n_paired_stars": n_paired_stars,
            "b20_median_abs_diff_kms": round(statistics.median(b20_diffs_pair), 5) if b20_diffs_pair else None,
            "cln_median_abs_diff_kms": round(statistics.median(cln_diffs_pair), 5) if cln_diffs_pair else None,
            "mwu_b20_gt_cln": mann_whitney_u_test(b20_diffs_pair, cln_diffs_pair, alternative="greater"),
            "star_median_wilcoxon_b20_gt_cln": wilcoxon_signed_rank_test(paired_star_b20_meds, paired_star_cln_meds, alternative="greater"),
            "star_median_wilcoxon_two_sided": wilcoxon_signed_rank_test(paired_star_b20_meds, paired_star_cln_meds, alternative="two-sided"),
        },
        "high_precision_non_lrs_subset": {
            "n_stars_matched": len(nonlrs_stars),
            "n_paired_stars": len(nonlrs_paired_b20_meds),
            "n_b20_transits": len(b20_diffs_nonlrs),
            "n_cln_transits": len(cln_diffs_nonlrs),
            "b20_median_abs_diff_kms": round(statistics.median(b20_diffs_nonlrs), 5) if b20_diffs_nonlrs else None,
            "cln_median_abs_diff_kms": round(statistics.median(cln_diffs_nonlrs), 5) if cln_diffs_nonlrs else None,
            "mwu_b20_gt_cln": mann_whitney_u_test(b20_diffs_nonlrs, cln_diffs_nonlrs, alternative="greater"),
            "star_median_wilcoxon_b20_gt_cln": wilcoxon_signed_rank_test(nonlrs_paired_b20_meds, nonlrs_paired_cln_meds, alternative="greater"),
            "star_median_wilcoxon_two_sided": wilcoxon_signed_rank_test(nonlrs_paired_b20_meds, nonlrs_paired_cln_meds, alternative="two-sided"),
        },
        "excess_gt_max_20_2K": {
            "b20_k": b20_gt_amp,
            "b20_n": nb_all,
            "b20_rate": round(rb_amp, 6),
            "cln_k": cln_gt_amp,
            "cln_n": nc_all,
            "cln_rate": round(rc_amp, 6),
            "pooled_rate_ratio_exact": round(pooled_rr_exact, 5) if pooled_rr_exact is not None else None,
            "rate_ratio_b20_over_cln": round(pooled_rr_exact, 3) if pooled_rr_exact is not None else None,
            "fisher_p_greater": fisher_exact_greater_p(b20_gt_amp, nb_all - b20_gt_amp, cln_gt_amp, nc_all - cln_gt_amp) if (nb_all > 0 and nc_all > 0) else None,
            "fisher_p_two_sided": fisher_exact_two_sided_p(b20_gt_amp, nb_all - b20_gt_amp, cln_gt_amp, nc_all - cln_gt_amp) if (nb_all > 0 and nc_all > 0) else None,
        },
        "excess_gt_max_20_2K_paired": {
            "b20_k": b20_gt_amp_pair,
            "b20_n": b20_n_pair,
            "cln_k": cln_gt_amp_pair,
            "cln_n": cln_n_pair,
            "pooled_rate_ratio_exact": round(paired_pooled_rr_exact, 5) if paired_pooled_rr_exact is not None else None,
            "rate_ratio_b20_over_cln": round(paired_pooled_rr_exact, 3) if paired_pooled_rr_exact is not None else None,
            "rr_mh": round(ext_rr_mh, 4) if ext_rr_mh is not None else None,
            "fisher_p_greater": fisher_exact_greater_p(b20_gt_amp_pair, b20_n_pair - b20_gt_amp_pair, cln_gt_amp_pair, cln_n_pair - cln_gt_amp_pair) if (b20_n_pair > 0 and cln_n_pair > 0) else None,
            "fisher_p_two_sided": fisher_exact_two_sided_p(b20_gt_amp_pair, b20_n_pair - b20_gt_amp_pair, cln_gt_amp_pair, cln_n_pair - cln_gt_amp_pair) if (b20_n_pair > 0 and cln_n_pair > 0) else None,
            "within_star_exact_hypergeom": ext_ws_exact,
            "paired_star_bootstrap_rr_mh": boot_rr,
            "star_cluster_mean_d_i": round(statistics.fmean(paired_cluster_d_i), 5) if paired_cluster_d_i else None,
            "star_cluster_d_i_wilcoxon_greater": wilcoxon_signed_rank_test(paired_cluster_d_i, [0.0] * len(paired_cluster_d_i), alternative="greater") if paired_cluster_d_i else None,
            "star_cluster_d_i_wilcoxon_two_sided": wilcoxon_signed_rank_test(paired_cluster_d_i, [0.0] * len(paired_cluster_d_i), alternative="two-sided") if paired_cluster_d_i else None,
            "star_cluster_exact_sign_flip": exact_sign_flip,
            "n_exceedance_contributors": len(paired_exceedance_contributors),
            "exceedance_contributors": paired_exceedance_contributors,
            "leave_one_contributor_out": loo_contrib,
        },
        "excess_gt_50_kms": {
            "b20_k": b20_gt_50,
            "b20_n": nb_all,
            "b20_rate": round(rb_50, 6),
            "cln_k": cln_gt_50,
            "cln_n": nc_all,
            "cln_rate": round(rc_50, 6),
            "rate_ratio_b20_over_cln": round(rb_50 / rc_50, 3) if rc_50 > 0 else None,
            "fisher_p_greater": fisher_exact_greater_p(b20_gt_50, nb_all - b20_gt_50, cln_gt_50, nc_all - cln_gt_50) if (nb_all > 0 and nc_all > 0) else None,
            "fisher_p_two_sided": fisher_exact_two_sided_p(b20_gt_50, nb_all - b20_gt_50, cln_gt_50, nc_all - cln_gt_50) if (nb_all > 0 and nc_all > 0) else None,
        },
        "per_survey_breakdown_exploratory": per_survey_summary,
        "matched_records": matched_records,
    }


def query_harvard_vizier_external_rvs(
    coords_by_sid: Dict[str, Tuple[float, float]],
    rvs_by_sid: Dict[str, Sequence[Dict[str, Any]]],
    star_k1_map: Optional[Dict[str, float]] = None,
    star_k1_ast_min_map: Optional[Dict[str, float]] = None,
    star_k_phot_map: Optional[Dict[str, float]] = None,
    radius_arcsec: float = 3.5,
    timeout: float = 40.0,
    max_workers: int = 2,
    bootstrap_b: int = 100000,
    allow_cfa_disabled_route: bool = False,
) -> Dict[str, Any]:
    """
    Fail-closed multi-route VizieR external spectrograph RV cross-match (NET-01..NET-08, NET-15, RV-18..RV-22):
      - Per-table route health qualification across keyed TAPVizieR ADQL, IDIA ASU-TSV,
        and CDS ASU-TSV (CfA ASU-TSV disabled by default due to HTTP 301 self-redirect loop).
      - Adaptive batch splitting (25 -> 5 -> 1) with bounded retries, per-(host, catalog)
        circuit breaker halving failure score on success, and immediate skip on 404/redirect loops.
      - Complete 3,285-key (657 x 5) Target-Table Ledger resolving every (catalog, source_id)
        to COMPLETE_MATCH, COMPLETE_NO_MATCH, or UNRESOLVED (never conflating missing with zero!).
      - Unified symmetric 4-way cohort summary across (strict_2arm_mrs, canonical_mrs) x
        (hybrid_K_scale, K0_only) plus optional K_phot_projected sensitivity.
    """
    ordered_sids = sorted(coords_by_sid.keys())
    candidate_routes: List[Tuple[str, str]] = [
        ("tapvizier", PUBLIC_ENDPOINTS["vizier_tap_sync"]),
        ("asu_tsv", PUBLIC_ENDPOINTS["vizier_idia_asu_tsv"]),
        ("asu_tsv", PUBLIC_ENDPOINTS["vizier_cds_asu_tsv"]),
    ]
    if allow_cfa_disabled_route:
        candidate_routes.append(("asu_tsv", PUBLIC_ENDPOINTS["vizier_cfa_asu_tsv_disabled"]))

    host_locks: Dict[str, threading.Lock] = {}
    for _, rurl in candidate_routes:
        h = urllib.parse.urlsplit(rurl).netloc.lower()
        host_locks.setdefault(h, threading.Lock())

    def _post_route(
        route_kind: str,
        base_url: str,
        payload: bytes,
        ctype: str,
        req_timeout: float,
        catalog_tag: str,
        batch_len: int,
    ) -> Tuple[str, int, str]:
        if not base_url.startswith("https://"):
            raise ValueError(f"Only https:// VizieR routes are permitted: {base_url}")
        host = urllib.parse.urlsplit(base_url).netloc.lower()
        t_start_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        t0_m = time.monotonic()
        with host_locks[host]:
            req = urllib.request.Request(
                base_url,
                data=payload,
                headers={"User-Agent": USER_AGENT, "Content-Type": ctype},
            )
            try:
                with _HTTPS_OPENER.open(req, timeout=req_timeout) as resp:
                    status_code = int(getattr(resp, "status", 200))
                    raw = _read_bounded(resp, MAX_ARCHIVE_RESPONSE_BYTES, base_url)
                txt = _decode_utf8_strict(raw, base_url)
                digest = hashlib.sha256(raw).hexdigest()
                _record_attempt({
                    "catalog": catalog_tag,
                    "route_kind": route_kind,
                    "route": base_url,
                    "method": "POST",
                    "batch_size": batch_len,
                    "start_utc": t_start_utc,
                    "end_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    "duration_s": round(time.monotonic() - t0_m, 3),
                    "http_status": status_code,
                    "bytes_read": len(raw),
                    "response_sha256": digest,
                    "outcome": "HTTP_OK",
                    "error": None,
                })
                return txt, status_code, digest
            except Exception as exc:
                http_code = getattr(exc, "code", None)
                _record_attempt({
                    "catalog": catalog_tag,
                    "route_kind": route_kind,
                    "route": base_url,
                    "method": "POST",
                    "batch_size": batch_len,
                    "start_utc": t_start_utc,
                    "end_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    "duration_s": round(time.monotonic() - t0_m, 3),
                    "http_status": int(http_code) if isinstance(http_code, int) else None,
                    "bytes_read": 0,
                    "response_sha256": None,
                    "outcome": "HTTP_ERROR",
                    "error": str(exc)[:240],
                })
                raise

    # Per-table route health qualification (NET-03): fast 10s probe per route/table
    qualified_routes_by_cat: Dict[str, List[Tuple[str, str]]] = {}
    probe_dead_hosts: set[str] = set()
    if ordered_sids:
        probe_sid = ordered_sids[0]
        probe_coord = [coords_by_sid[probe_sid]]
        for spec in VIZIER_CATALOG_SPECS:
            cat = str(spec["catalog"])
            sv = str(spec["survey"])
            q_routes: List[Tuple[str, str]] = []
            for rkind, rurl in candidate_routes:
                host = urllib.parse.urlsplit(rurl).netloc.lower()
                if host in probe_dead_hosts:
                    continue
                if _is_route_quarantined(rurl, cat):
                    continue
                try:
                    if rkind == "tapvizier":
                        pay, ctype, _ = _build_tapvizier_upload_body(spec, probe_coord, radius_arcsec)
                        txt, _, _ = _post_route(rkind, rurl, pay, ctype, min(timeout, 10.0), cat, 1)
                        _, vsids = _parse_tapvizier_votable(txt, [probe_sid], spec)
                        if probe_sid not in vsids:
                            raise RuntimeError("TAPVizieR probe omitted qid=1")
                    else:
                        pay, ctype = _build_vizier_multipart_body(
                            cat, probe_coord, radius_arcsec, str(spec["asu_out_cols"])
                        )
                        txt, _, _ = _post_route(rkind, rurl, pay, ctype, min(timeout, 12.0), cat, 1)
                        _, vsids = _parse_vizier_batch_tsv_verified(
                            txt, [probe_sid], probe_coord, cat, sv, str(spec["resource_tok"])
                        )
                        if probe_sid not in vsids:
                            raise RuntimeError("ASU probe omitted target 1")
                    _record_host_ok(rurl, cat)
                    q_routes.append((rkind, rurl))
                except urllib.error.HTTPError as he:
                    if he.code in (404, 410):
                        _quarantine_route(rurl, cat, f"HTTP {he.code}")
                    elif "redirect" in str(he).lower() or he.code in (301, 302):
                        _quarantine_route(rurl, cat, f"redirect_loop_{he.code}")
                    else:
                        _record_host_fail(rurl, f"probe_{sv}: HTTP {he.code}", cat)
                except Exception as exc:
                    _record_host_fail(rurl, f"probe_{sv}: {exc}", cat)
                    if isinstance(exc, (TimeoutError, OSError, urllib.error.URLError)) and rkind == "tapvizier":
                        probe_dead_hosts.add(host)
            # Keep fallback routes available if all probes failed momentarily (bounded retries will still fail closed)
            qualified_routes_by_cat[cat] = q_routes if q_routes else [
                (rk, ru) for rk, ru in candidate_routes if not _is_route_quarantined(ru, cat)
            ]

    # Target-table ledger (NET-05): every (catalog, sid) starts UNRESOLVED
    key_ledger: Dict[Tuple[str, str], str] = {
        (str(spec["catalog"]), sid): "UNRESOLVED"
        for spec in VIZIER_CATALOG_SPECS
        for sid in ordered_sids
    }
    raw_by_sid: Dict[str, List[Dict[str, str]]] = {}
    routes_used: set[str] = set()
    n_recovered_attempts = 0
    ledger_lock = threading.Lock()
    wall_deadline = time.monotonic() + 3600.0  # 60 min cap (NET-06)

    def _run_chunk_on_route(
        spec: Dict[str, Any],
        rkind: str,
        rurl: str,
        sids_sub: Sequence[str],
    ) -> Tuple[Dict[str, List[Dict[str, str]]], set[str]]:
        cat = str(spec["catalog"])
        sv = str(spec["survey"])
        coords_sub = [coords_by_sid[s] for s in sids_sub]
        if rkind == "tapvizier":
            pay, ctype, _ = _build_tapvizier_upload_body(spec, coords_sub, radius_arcsec)
            txt, _, _ = _post_route(rkind, rurl, pay, ctype, min(max(timeout, 40.0), 60.0), cat, len(sids_sub))
            return _parse_tapvizier_votable(txt, sids_sub, spec)
        pay, ctype = _build_vizier_multipart_body(cat, coords_sub, radius_arcsec, str(spec["asu_out_cols"]))
        txt, _, _ = _post_route(rkind, rurl, pay, ctype, min(max(timeout, 40.0), 60.0), cat, len(sids_sub))
        return _parse_vizier_batch_tsv_verified(txt, sids_sub, coords_sub, cat, sv, str(spec["resource_tok"]))

    def _resolve_catalog(spec: Dict[str, Any]) -> None:
        nonlocal n_recovered_attempts
        cat = str(spec["catalog"])
        sv = str(spec["survey"])
        pending = list(ordered_sids)
        attempts_by_sid: Dict[str, int] = {s: 0 for s in pending}
        # Adaptive split ladder: 25 -> 5 -> 1 (NET-06)
        for batch_sz in (25, 5, 1):
            if not pending or time.monotonic() > wall_deadline:
                break
            next_pending: List[str] = []
            for i in range(0, len(pending), batch_sz):
                if time.monotonic() > wall_deadline:
                    next_pending.extend(pending[i:])
                    break
                sub = [s for s in pending[i:i + batch_sz] if attempts_by_sid[s] < 9]
                if not sub:
                    continue
                routes_cat = [
                    (rk, ru) for rk, ru in qualified_routes_by_cat.get(cat, [])
                    if not _is_route_quarantined(ru, cat)
                ]
                ordered_routes = _order_routes_by_circuit(routes_cat, cat)
                remaining = list(sub)
                had_prior_fail = False
                for rkind, rurl in ordered_routes:
                    if not remaining or time.monotonic() > wall_deadline:
                        break
                    max_tries = 2 if batch_sz == 1 else 1
                    for try_i in range(max_tries):
                        if not remaining:
                            break
                        for s_a in remaining:
                            attempts_by_sid[s_a] += 1
                        try:
                            loc_rows, vsids = _run_chunk_on_route(spec, rkind, rurl, remaining)
                            if vsids:
                                _record_host_ok(rurl, cat)
                                with ledger_lock:
                                    routes_used.add(f"{rkind}:{rurl}")
                                    if had_prior_fail or try_i > 0 or batch_sz < 25:
                                        n_recovered_attempts += 1
                                    for sid_v in vsids:
                                        recs_v = loc_rows.get(sid_v, [])
                                        if recs_v:
                                            raw_by_sid.setdefault(sid_v, []).extend(recs_v)
                                            key_ledger[(cat, sid_v)] = "COMPLETE_MATCH"
                                        else:
                                            key_ledger[(cat, sid_v)] = "COMPLETE_NO_MATCH"
                                remaining = [s for s in remaining if s not in vsids]
                            else:
                                had_prior_fail = True
                                _record_host_fail(rurl, f"{sv}_empty_verified", cat)
                        except urllib.error.HTTPError as he:
                            had_prior_fail = True
                            if he.code in (404, 410) or "redirect" in str(he).lower():
                                _quarantine_route(rurl, cat, f"HTTP {he.code}: {he}")
                                break
                            _record_host_fail(rurl, f"{sv}: HTTP {he.code}", cat)
                            if he.code in (429, 503):
                                ra_hdr = he.headers.get("Retry-After") if he.headers else None
                                wait_s = float(ra_hdr) if (ra_hdr and str(ra_hdr).isdigit()) else 2.0
                                time.sleep(min(15.0, max(0.5, wait_s)))
                        except Exception as exc:
                            had_prior_fail = True
                            _record_host_fail(rurl, f"{sv}: {exc}", cat)
                            if try_i + 1 < max_tries:
                                time.sleep(min(4.0, 0.7 * (try_i + 1)))
                next_pending.extend(remaining)
                time.sleep(0.05)
            pending = next_pending

    if ordered_sids:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, min(max_workers, 2))) as pool:
            futs = [pool.submit(_resolve_catalog, spec) for spec in VIZIER_CATALOG_SPECS]
            for fut in concurrent.futures.as_completed(futs):
                fut.result()

    n_required = len(key_ledger)
    n_match_keys = sum(1 for v in key_ledger.values() if v == "COMPLETE_MATCH")
    n_nomatch_keys = sum(1 for v in key_ledger.values() if v == "COMPLETE_NO_MATCH")
    unresolved_keys = sorted(f"{cat}:{sid}" for (cat, sid), v in key_ledger.items() if v == "UNRESOLVED")
    n_unresolved = len(unresolved_keys)

    key_ledger_summary = {
        "n_required_keys": n_required,
        "n_complete_match": n_match_keys,
        "n_complete_no_match": n_nomatch_keys,
        "n_unresolved_keys": n_unresolved,
        "unresolved_keys_sample": unresolved_keys[:50],
        "n_recovered_attempts": n_recovered_attempts,
        "routes_qualified_per_catalog": {
            cat: [f"{rk}:{ru}" for rk, ru in rlist] for cat, rlist in qualified_routes_by_cat.items()
        },
        "routes_used": sorted(routes_used),
    }

    # Unified symmetric 4-way cohort summaries (RV-18, RV-19, RV-22)
    k_hybrid = star_k1_map or {}
    k_zero = star_k1_ast_min_map or k_hybrid
    if n_unresolved > 0:
        # NET-01: Do NOT emit authoritative live cohort inference when required keys are unresolved!
        return {
            "n_stars_queried": len(coords_by_sid),
            "n_stars_raw_matches": len(raw_by_sid),
            "n_stars_matched": None,
            "n_paired_stars": None,
            "n_vizier_errors": n_unresolved,
            "n_unresolved_keys": n_unresolved,
            "key_ledger_summary": key_ledger_summary,
            "vizier_mirror_used": sorted(routes_used)[0] if routes_used else None,
            "vizier_mirrors_succeeded": sorted(routes_used),
            "external_inference_suppressed_reason": f"UNRESOLVED_VIZIER_KEYS ({n_unresolved}/{n_required})",
            "cohorts_4way": None,
        }

    c_strict_hybrid = summarize_external_cohort(
        raw_by_sid, rvs_by_sid, k_hybrid,
        require_two_arm_mrs=True, scale_label="max(k0_unprojected, min(k1_clean_wls, 100.0))",
        bootstrap_b=bootstrap_b, bootstrap_seed=4244, cohort_code=0,
    )
    c_strict_k0 = summarize_external_cohort(
        raw_by_sid, rvs_by_sid, k_zero,
        require_two_arm_mrs=True, scale_label="k0_unprojected_only",
        bootstrap_b=bootstrap_b, bootstrap_seed=4244, cohort_code=1,
    )
    c_canon_hybrid = summarize_external_cohort(
        raw_by_sid, rvs_by_sid, k_hybrid,
        require_two_arm_mrs=False, scale_label="max(k0_unprojected, min(k1_clean_wls, 100.0))",
        bootstrap_b=bootstrap_b, bootstrap_seed=4244, cohort_code=2,
    )
    c_canon_k0 = summarize_external_cohort(
        raw_by_sid, rvs_by_sid, k_zero,
        require_two_arm_mrs=False, scale_label="k0_unprojected_only",
        bootstrap_b=bootstrap_b, bootstrap_seed=4244, cohort_code=3,
    )
    c_strict_kphot = (
        summarize_external_cohort(
            raw_by_sid, rvs_by_sid, star_k_phot_map,
            require_two_arm_mrs=True, scale_label="k_phot_projected_only",
            bootstrap_b=bootstrap_b, bootstrap_seed=4244, cohort_code=4,
        )
        if star_k_phot_map
        else None
    )

    return {
        "n_stars_queried": len(coords_by_sid),
        "n_stars_raw_matches": len(raw_by_sid),
        "n_stars_matched": c_canon_hybrid["n_stars_matched"],
        "n_paired_stars": c_canon_hybrid["n_paired_stars"],
        "n_vizier_errors": 0,
        "n_unresolved_keys": 0,
        "key_ledger_summary": key_ledger_summary,
        "vizier_mirror_used": sorted(routes_used)[0] if routes_used else None,
        "vizier_mirrors_succeeded": sorted(routes_used),
        "primary_strict_two_arm_hybrid": c_strict_hybrid,
        "cohorts_4way": {
            "strict_2arm_mrs__hybrid_K_scale": c_strict_hybrid,
            "strict_2arm_mrs__K0_only": c_strict_k0,
            "canonical_mrs__hybrid_K_scale": c_canon_hybrid,
            "canonical_mrs__K0_only": c_canon_k0,
            "strict_2arm_mrs__Kphot_projected": c_strict_kphot,
        },
        # Legacy compatibility aliases backed by exact identical full summaries
        "strict_two_arm_mrs_sensitivity": {
            "n_stars_matched": c_strict_hybrid["n_stars_matched"],
            "n_paired_stars": c_strict_hybrid["n_paired_stars"],
            "b20_k": c_strict_hybrid["excess_gt_max_20_2K"]["b20_k"],
            "b20_n": c_strict_hybrid["excess_gt_max_20_2K"]["b20_n"],
            "cln_k": c_strict_hybrid["excess_gt_max_20_2K"]["cln_k"],
            "cln_n": c_strict_hybrid["excess_gt_max_20_2K"]["cln_n"],
            "pooled_fisher_p_greater": c_strict_hybrid["excess_gt_max_20_2K"]["fisher_p_greater"],
            "rr_mh": c_strict_hybrid["excess_gt_max_20_2K_paired"]["rr_mh"],
            "within_star_exact_hypergeom": c_strict_hybrid["excess_gt_max_20_2K_paired"]["within_star_exact_hypergeom"],
            "full_summary": c_strict_hybrid,
        },
        "astrometry_only_k1_min_sensitivity": {
            "n_stars_matched": c_canon_k0["n_stars_matched"],
            "n_paired_stars": c_canon_k0["n_paired_stars"],
            "b20_k": c_canon_k0["excess_gt_max_20_2K"]["b20_k"],
            "b20_n": c_canon_k0["excess_gt_max_20_2K"]["b20_n"],
            "cln_k": c_canon_k0["excess_gt_max_20_2K"]["cln_k"],
            "cln_n": c_canon_k0["excess_gt_max_20_2K"]["cln_n"],
            "pooled_fisher_p_greater": c_canon_k0["excess_gt_max_20_2K"]["fisher_p_greater"],
            "rr_mh": c_canon_k0["excess_gt_max_20_2K_paired"]["rr_mh"],
            "within_star_exact_hypergeom": c_canon_k0["excess_gt_max_20_2K_paired"]["within_star_exact_hypergeom"],
            "full_summary": c_canon_k0,
        },
        "pooled_b20_median_abs_diff_kms": c_canon_hybrid["pooled_b20_median_abs_diff_kms"],
        "pooled_cln_median_abs_diff_kms": c_canon_hybrid["pooled_cln_median_abs_diff_kms"],
        "pooled_mwu_b20_gt_cln": c_canon_hybrid["pooled_mwu_b20_gt_cln"],
        "paired_35_subset": c_canon_hybrid["paired_subset"],
        "high_precision_non_lrs_subset": c_canon_hybrid["high_precision_non_lrs_subset"],
        "excess_gt_max_20_2K1": c_canon_hybrid["excess_gt_max_20_2K"],
        "excess_gt_max_20_2K1_paired": c_canon_hybrid["excess_gt_max_20_2K_paired"],
        "excess_gt_50_kms": c_canon_hybrid["excess_gt_50_kms"],
        "per_survey_breakdown_exploratory": c_canon_hybrid["per_survey_breakdown_exploratory"],
        "matched_records": c_canon_hybrid["matched_records"],
    }


# =============================================================================
# HTTPS ARCHIVE TRANSPORT HELPERS (NO-REDIRECT, CIRCUIT BREAKER, MULTI-MIRROR)
# =============================================================================
APPROVED_REDIRECT_HOSTS: Tuple[str, ...] = (
    "gea.esac.esa.int",
    "cdn.gea.esac.esa.int",
    "gaia-dr4.eu-1.cdn77-storage.com",
    "mast.stsci.edu",
    "stpubdata.s3.amazonaws.com",
    "irsa.ipac.caltech.edu",
    "ipac-irsa-ztf.s3.us-east-1.amazonaws.com",
    "unwise.me",
    "portal.nersc.gov",
    "vizier.idia.ac.za",
    "vizier.cds.unistra.fr",
    "tapvizier.cds.unistra.fr",
)


class _NoRedirectHandler(urllib.request.HTTPRedirectHandler):
    """
    Fail-closed HTTPS archive redirect handler (NET-07):
      - Strictly forbids http:// downgrades, userinfo (@), non-443 ports, and unapproved hosts.
      - Tracks redirect chains per request; terminates immediately on self-loops or A->B->A cycles
        and caps redirect chains at 3 hops.
      - Preserves POST method & body ONLY on qualified 307/308 redirects; rejects POST 301/302/303
        immediately so callers fail over cleanly without looping.
      - Permits GET 303 only on documented transitions (e.g. MAST TESSCut -> stpubdata S3 or same host).
      - Strips Authorization/Cookie/Proxy-Authorization headers across origins.
    """

    max_hops: int = 3

    def redirect_request(self, req: Any, fp: Any, code: int, msg: str, headers: Any, newurl: str) -> Any:
        resolved = urllib.parse.urljoin(req.full_url, str(newurl))
        parsed = urllib.parse.urlsplit(resolved)
        if parsed.scheme.lower() != "https":
            raise urllib.error.HTTPError(
                req.full_url, code, f"Disallowed non-HTTPS redirect ({code}) -> {resolved}", headers, fp
            )
        if parsed.username is not None or parsed.password is not None:
            raise urllib.error.HTTPError(
                req.full_url, code, f"Disallowed userinfo in redirect ({code}) -> {resolved}", headers, fp
            )
        if parsed.port not in (None, 443):
            raise urllib.error.HTTPError(
                req.full_url, code, f"Disallowed non-443 port {parsed.port} in redirect ({code}) -> {resolved}", headers, fp
            )
        host = (parsed.hostname or "").lower()
        if host not in APPROVED_REDIRECT_HOSTS:
            raise urllib.error.HTTPError(
                req.full_url, code, f"Disallowed unapproved-origin redirect ({code}) -> {resolved}", headers, fp
            )
        # Normalize default :443 out of canonical URL for loop detection
        norm_url = urllib.parse.urlunsplit((
            "https",
            host,
            parsed.path or "/",
            parsed.query,
            "",
        ))
        src_parsed = urllib.parse.urlsplit(req.full_url)
        src_host = (src_parsed.hostname or "").lower()
        src_norm = urllib.parse.urlunsplit((
            "https",
            src_host,
            src_parsed.path or "/",
            src_parsed.query,
            "",
        ))
        method = req.get_method().upper()
        chain: Tuple[Tuple[str, str], ...] = getattr(req, "_redirect_chain", ((method, src_norm),))
        if len(chain) > self.max_hops:
            raise urllib.error.HTTPError(
                req.full_url, code, f"Redirect hop limit ({self.max_hops}) exceeded -> {norm_url}", headers, fp
            )
        if method == "POST":
            if code in (301, 302, 303):
                raise urllib.error.HTTPError(
                    req.full_url, code, f"Disallowed POST {code} redirect -> {norm_url}", headers, fp
                )
            if code not in (307, 308):
                raise urllib.error.HTTPError(
                    req.full_url, code, f"Unsupported POST redirect status {code} -> {norm_url}", headers, fp
                )
            next_method = "POST"
            next_data = req.data
        else:
            if code == 303:
                allowed_303 = (
                    (src_host == "mast.stsci.edu" and host == "stpubdata.s3.amazonaws.com")
                    or (src_host == host)
                )
                if not allowed_303:
                    raise urllib.error.HTTPError(
                        req.full_url, code, f"Disallowed 303 transition {src_host} -> {host}", headers, fp
                    )
            next_method = "GET" if code == 303 else method
            next_data = None if next_method == "GET" else req.data

        if (next_method, norm_url) in chain:
            raise urllib.error.HTTPError(
                req.full_url, code, f"Redirect cycle detected ({next_method} {norm_url})", headers, fp
            )

        cross_origin = (src_host != host)
        strip_hdrs = {"host", "content-length"}
        if cross_origin:
            strip_hdrs.update({"authorization", "cookie", "proxy-authorization"})
        new_headers = {
            k: v
            for k, v in req.header_items()
            if k.lower() not in strip_hdrs
        }
        new_req = urllib.request.Request(
            norm_url,
            data=next_data,
            headers=new_headers,
            origin_req_host=req.origin_req_host,
            unverifiable=True,
            method=next_method,
        )
        setattr(new_req, "_redirect_chain", chain + ((next_method, norm_url),))
        return new_req


_HTTPS_OPENER = urllib.request.build_opener(_NoRedirectHandler())
_CIRCUIT_LOCK = threading.Lock()
_HOST_FAIL_STATE: Dict[Tuple[str, str], Tuple[int, float]] = {}  # (host, catalog) -> (fail_score, last_fail_monotonic)
_QUARANTINED_ROUTES: Dict[Tuple[str, str], str] = {}  # (host, catalog) -> reason
_MIRROR_EVENTS: List[Dict[str, Any]] = []
_ATTEMPT_LOG: List[Dict[str, Any]] = []


def _reset_transport_state() -> None:
    with _CIRCUIT_LOCK:
        _HOST_FAIL_STATE.clear()
        _QUARANTINED_ROUTES.clear()
        _MIRROR_EVENTS.clear()
        _ATTEMPT_LOG.clear()


def _record_attempt(entry: Dict[str, Any]) -> None:
    """Uncapped append-only request-level provenance log (NET-15)."""
    with _CIRCUIT_LOCK:
        item = {"request_id": len(_ATTEMPT_LOG) + 1, **entry}
        _ATTEMPT_LOG.append(item)


def _get_attempt_log() -> List[Dict[str, Any]]:
    with _CIRCUIT_LOCK:
        return list(_ATTEMPT_LOG)


def _get_mirror_events() -> List[Dict[str, Any]]:
    with _CIRCUIT_LOCK:
        return list(_MIRROR_EVENTS)


def _quarantine_route(url: str, catalog: str = "*", reason: str = "quarantined") -> None:
    host = (urllib.parse.urlsplit(url).hostname or urllib.parse.urlsplit(url).netloc).lower()
    with _CIRCUIT_LOCK:
        _QUARANTINED_ROUTES[(host, catalog)] = reason[:220]
        _MIRROR_EVENTS.append({
            "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "host": host,
            "catalog": catalog,
            "quarantined": True,
            "reason": str(reason)[:220],
        })


def _is_route_quarantined(url: str, catalog: str = "*") -> bool:
    host = (urllib.parse.urlsplit(url).hostname or urllib.parse.urlsplit(url).netloc).lower()
    with _CIRCUIT_LOCK:
        return (host, catalog) in _QUARANTINED_ROUTES or (host, "*") in _QUARANTINED_ROUTES


def _record_host_ok(url: str, catalog: str = "*") -> None:
    """Halve failure score on success rather than erasing circuit history (NET-06)."""
    host = (urllib.parse.urlsplit(url).hostname or urllib.parse.urlsplit(url).netloc).lower()
    key = (host, catalog)
    with _CIRCUIT_LOCK:
        if key in _HOST_FAIL_STATE:
            cnt, last_t = _HOST_FAIL_STATE[key]
            new_cnt = cnt // 2
            if new_cnt <= 0:
                _HOST_FAIL_STATE.pop(key, None)
            else:
                _HOST_FAIL_STATE[key] = (new_cnt, last_t)


def _record_host_fail(url: str, reason: str, catalog: str = "*") -> None:
    host = (urllib.parse.urlsplit(url).hostname or urllib.parse.urlsplit(url).netloc).lower()
    key = (host, catalog)
    now = time.monotonic()
    with _CIRCUIT_LOCK:
        cnt, _ = _HOST_FAIL_STATE.get(key, (0, 0.0))
        _HOST_FAIL_STATE[key] = (cnt + 1, now)
        _MIRROR_EVENTS.append({
            "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "host": host,
            "catalog": catalog,
            "failure_score": cnt + 1,
            "reason": str(reason)[:220],
        })


def _order_urls_by_circuit(
    urls: Sequence[str],
    trip_threshold: int = 2,
    cooldown_s: float = 60.0,
    catalog: str = "*",
) -> List[str]:
    """Place healthy mirrors ahead of recently tripped hosts while always keeping all mirrors available."""
    now = time.monotonic()
    healthy: List[Tuple[int, str]] = []
    tripped: List[Tuple[int, str]] = []
    with _CIRCUIT_LOCK:
        for u in urls:
            host = (urllib.parse.urlsplit(u).hostname or urllib.parse.urlsplit(u).netloc).lower()
            cnt, last_t = _HOST_FAIL_STATE.get((host, catalog), _HOST_FAIL_STATE.get((host, "*"), (0, 0.0)))
            if cnt >= trip_threshold and (now - last_t) < cooldown_s:
                tripped.append((cnt, u))
            else:
                healthy.append((cnt, u))
    healthy.sort(key=lambda x: x[0])
    tripped.sort(key=lambda x: x[0])
    return [u for _, u in healthy] + [u for _, u in tripped]


def _order_routes_by_circuit(
    routes: Sequence[Tuple[str, str]],
    catalog: str,
    trip_threshold: int = 2,
    cooldown_s: float = 60.0,
) -> List[Tuple[str, str]]:
    now = time.monotonic()
    healthy: List[Tuple[int, Tuple[str, str]]] = []
    tripped: List[Tuple[int, Tuple[str, str]]] = []
    with _CIRCUIT_LOCK:
        for rkind, rurl in routes:
            host = (urllib.parse.urlsplit(rurl).hostname or urllib.parse.urlsplit(rurl).netloc).lower()
            cnt, last_t = _HOST_FAIL_STATE.get((host, catalog), (0, 0.0))
            if cnt >= trip_threshold and (now - last_t) < cooldown_s:
                tripped.append((cnt, (rkind, rurl)))
            else:
                healthy.append((cnt, (rkind, rurl)))
    healthy.sort(key=lambda x: x[0])
    tripped.sort(key=lambda x: x[0])
    return [r for _, r in healthy] + [r for _, r in tripped]


def _mirror_candidates_for_url(url: str) -> List[str]:
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// archive endpoints are permitted, got: {url}")
    if url.startswith(ESA_CDN_PRIMARY_HOST):
        cands = [url, url.replace(ESA_CDN_PRIMARY_HOST, ESA_CDN_FALLBACK_HOST, 1)]
        return _order_urls_by_circuit(cands)
    if url.startswith(ESA_CDN_FALLBACK_HOST):
        cands = [url, url.replace(ESA_CDN_FALLBACK_HOST, ESA_CDN_PRIMARY_HOST, 1)]
        return _order_urls_by_circuit(cands)
    if url.startswith(UNWISE_PRIMARY_BASE):
        cands = [url, url.replace(UNWISE_PRIMARY_BASE, UNWISE_NERSC_MIRROR_BASE, 1)]
        return _order_urls_by_circuit(cands)
    if url.startswith(UNWISE_NERSC_MIRROR_BASE):
        cands = [url, url.replace(UNWISE_NERSC_MIRROR_BASE, UNWISE_PRIMARY_BASE, 1)]
        return _order_urls_by_circuit(cands)
    return [url]


def _read_bounded(resp: Any, max_bytes: int, label: str) -> bytes:
    """Read HTTP response strictly bounded by max_bytes and validate Content-Length if declared (F13)."""
    gethdr = resp.getheader if hasattr(resp, "getheader") else resp.headers.get
    cl_raw = gethdr("Content-Length")
    expected_cl: Optional[int] = None
    if cl_raw is not None and str(cl_raw).strip().isdigit():
        expected_cl = int(str(cl_raw).strip())
        if expected_cl > max_bytes:
            raise ValueError(f"{label}: declared Content-Length {expected_cl} exceeds cap {max_bytes}")
    chunks: List[bytes] = []
    total = 0
    while True:
        blk = resp.read(65536)
        if not blk:
            break
        total += len(blk)
        if total > max_bytes:
            raise ValueError(f"{label}: response size exceeded cap {max_bytes} bytes")
        chunks.append(blk)
    data = b"".join(chunks)
    if expected_cl is not None and len(data) != expected_cl:
        raise RuntimeError(f"{label}: truncated response {len(data)} != Content-Length {expected_cl}")
    return data


def _gunzip_bounded(blob: bytes, max_bytes: int, label: str) -> bytes:
    """Bounded gzip decompression guarding against decompression bombs (F13)."""
    with gzip.GzipFile(fileobj=io.BytesIO(blob)) as gz:
        out = gz.read(max_bytes + 1)
    if len(out) > max_bytes:
        raise ValueError(f"{label}: decompressed gzip payload exceeds cap {max_bytes} bytes")
    return out


def _decode_utf8_strict(raw: bytes, label: str) -> str:
    """Strict UTF-8-sig text decode (no silent replacement character corruption, F13)."""
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise RuntimeError(f"{label}: invalid UTF-8 response payload: {exc}") from exc


def _http_get_bytes(
    url: str,
    timeout: float = 45.0,
    retries: int = 4,
    *,
    max_bytes: int = MAX_ARCHIVE_RESPONSE_BYTES,
    require_nonempty: bool = True,
) -> bytes:
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// archive endpoints are permitted, got: {url}")
    candidates = _mirror_candidates_for_url(url)
    last_exc: Optional[Exception] = None
    for m_idx, target in enumerate(candidates):
        per_mirror_tries = max(1, (retries + 1) // len(candidates)) if len(candidates) > 1 else max(1, retries)
        for attempt in range(per_mirror_tries):
            try:
                req = urllib.request.Request(target, headers={"User-Agent": USER_AGENT})
                with _HTTPS_OPENER.open(req, timeout=timeout) as resp:
                    status = getattr(resp, "status", 200)
                    if status != 200:
                        raise urllib.error.HTTPError(target, status, "Non-200 status", resp.headers, None)
                    data = _read_bounded(resp, max_bytes, target)
                if require_nonempty and len(data) == 0:
                    raise RuntimeError(f"Empty HTTP 200 response from {target}")
                _record_host_ok(target)
                return data
            except (urllib.error.URLError, TimeoutError, OSError, RuntimeError, ValueError) as exc:
                last_exc = exc
                _record_host_fail(target, str(exc))
                if attempt + 1 < per_mirror_tries or m_idx + 1 < len(candidates):
                    time.sleep(min(4.0, 0.7 * (attempt + 1)))
    if last_exc is None:
        raise RuntimeError("Archive request exhausted retries without capturing an exception")
    raise last_exc


def _http_get_text(url: str, timeout: float = 45.0, retries: int = 4) -> str:
    return _decode_utf8_strict(_http_get_bytes(url, timeout=timeout, retries=retries), url)


def _read206(resp: Any, start: int, end: int, total: int) -> bytes:
    """Strictly verify HTTP 206 Partial Content response BEFORE reading body (reject whole-object 200)."""
    if not (0 <= start <= end < total):
        raise ValueError(f"Invalid byte interval [{start}, {end}] for total={total}")
    n = end - start + 1
    expected_cr = f"bytes {start}-{end}/{total}"
    status = getattr(resp, "status", None)
    if status != 206:
        raise ValueError(f"Expected HTTP 206 Partial Content, received HTTP {status}")
    gethdr = resp.getheader if hasattr(resp, "getheader") else resp.headers.get
    cr = gethdr("Content-Range")
    if cr != expected_cr:
        raise ValueError(f"Content-Range mismatch: got {cr!r}, expected {expected_cr!r}")
    ce = str(gethdr("Content-Encoding") or "identity").strip().lower()
    if ce != "identity":
        raise ValueError(f"Unexpected Content-Encoding on byte-range response: {ce!r}")
    cl = gethdr("Content-Length")
    if cl is not None and str(cl).strip() != str(n):
        raise ValueError(f"Content-Length mismatch: got {cl!r}, expected {n}")
    data = resp.read(n + 1)
    if len(data) != n:
        raise ValueError(f"Range payload length mismatch: got {len(data)}, expected {n}")
    return data


def source_id_to_hp_prefix(source_id: Any) -> str:
    """Map a 64-bit Gaia DR4 source_id deterministically to its ESA CDN HEALPix base-4 prefix."""
    sid = int(kit.lossless_id(source_id))
    face = sid >> 59
    hp12 = (sid & ((1 << 59) - 1)) >> 35
    digits = [str((hp12 >> shift) & 3) for shift in range(22, -1, -2)]
    return f"{face:X}" + "".join(digits)


def _parse_strict_csv_dicts(txt: str, label: str) -> List[Dict[str, str]]:
    """Strict CSV DictReader rejecting HTML/error payloads, missing header, or ragged/truncated rows (F06/F12)."""
    _validate_archive_text_payload(txt, label)
    reader = csv.DictReader(io.StringIO(txt))
    if not reader.fieldnames or any((fn is None or not str(fn).strip()) for fn in reader.fieldnames):
        raise RuntimeError(f"{label}: missing or malformed CSV header: {reader.fieldnames!r}")
    rows: List[Dict[str, str]] = []
    for r_i, row in enumerate(reader):
        if None in row or any(v is None for v in row.values()):
            raise RuntimeError(f"{label}: ragged or truncated CSV row {r_i + 1}: {row!r}")
        rows.append(dict(row))
    return rows


def query_gaia_tap_dicts(adql: str, timeout: float = 45.0, retries: int = 4) -> List[Dict[str, str]]:
    payload = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
    ).encode("utf-8")
    url = PUBLIC_ENDPOINTS["gaia_dr4_tap_sync"]
    last_exc: Optional[Exception] = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                data=payload,
                headers={
                    "User-Agent": USER_AGENT,
                    "Content-Type": "application/x-www-form-urlencoded",
                },
            )
            with _HTTPS_OPENER.open(req, timeout=timeout) as resp:
                raw = _read_bounded(resp, MAX_ARCHIVE_RESPONSE_BYTES, url)
            txt = _decode_utf8_strict(raw, url)
            rows = _parse_strict_csv_dicts(txt, "ESA_Gaia_TAP")
            _record_host_ok(url)
            return rows
        except urllib.error.HTTPError as exc:
            last_exc = exc
            _record_host_fail(url, f"HTTP {exc.code}")
            retryable = exc.code in (408, 429, 500, 502, 503, 504) or (exc.code == 400 and attempt == 0)
            if retryable and attempt + 1 < retries:
                time.sleep(min(8.0, 2.0 * (attempt + 1)))
                continue
            raise
        except (urllib.error.URLError, TimeoutError, OSError, RuntimeError, ValueError) as exc:
            last_exc = exc
            _record_host_fail(url, str(exc))
            if attempt + 1 < retries:
                time.sleep(2.0 * (attempt + 1))
                continue
            raise
    if last_exc is None:
        raise RuntimeError("Archive request exhausted retries without capturing an exception")
    raise last_exc


def query_irsa_tap_dicts(adql: str, timeout: float = 45.0, retries: int = 4) -> List[Dict[str, str]]:
    params = urllib.parse.urlencode({"QUERY": adql, "FORMAT": "csv"})
    url = f"{PUBLIC_ENDPOINTS['irsa_tap_sync']}?{params}"
    last_exc: Optional[Exception] = None
    for attempt in range(retries):
        try:
            txt = _http_get_text(url, timeout=timeout, retries=1)
            return _parse_strict_csv_dicts(txt, "IRSA_TAP")
        except (urllib.error.URLError, TimeoutError, OSError, RuntimeError, ValueError) as exc:
            last_exc = exc
            if attempt + 1 < retries:
                time.sleep(min(6.0, 1.5 * (attempt + 1)))
                continue
            raise
    if last_exc is None:
        raise RuntimeError("Archive request exhausted retries without capturing an exception")
    raise last_exc


def _require_optional_deps(names: Sequence[str]) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    loaded: Dict[str, Any] = {}
    missing: List[str] = []
    for name in names:
        try:
            loaded[name] = __import__(name)
        except ImportError:
            missing.append(name)
    if missing:
        return None, (
            f"Missing optional scientific package(s) for --mode live: {', '.join(missing)}. "
            f"Install with: pip install {' '.join(missing)}"
        )
    return loaded, None


class SparseMemFile(io.RawIOBase):
    """Pure-stdlib sparse in-memory file backed by pre-fetched HTTP byte spans (zero disk, zero PyArrow threading)."""

    def __init__(self, size: int, spans: Sequence[Tuple[int, bytes]]):
        self.size = int(size)
        self.spans = sorted(((int(s), b) for s, b in spans), key=lambda x: x[0])
        self.pos = 0

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        return self.pos

    def readinto(self, b: Any) -> int:
        if self.pos >= self.size:
            return 0
        req_start = self.pos
        req_len = min(len(b), self.size - req_start)
        req_end = req_start + req_len
        # Fast path: single enclosing span
        for sp_start, data in self.spans:
            sp_end = sp_start + len(data)
            if sp_start <= req_start and req_end <= sp_end:
                off = req_start - sp_start
                b[:req_len] = data[off:off + req_len]
                self.pos = req_end
                return req_len
        # Cross-span path: stitch contiguous/overlapping pre-fetched spans cleanly
        cur = req_start
        out_off = 0
        while cur < req_end:
            progressed = False
            for sp_start, data in self.spans:
                sp_end = sp_start + len(data)
                if sp_start <= cur < sp_end:
                    take = min(req_end, sp_end) - cur
                    off = cur - sp_start
                    b[out_off:out_off + take] = data[off:off + take]
                    cur += take
                    out_off += take
                    progressed = True
                    break
            if not progressed:
                raise IOError(f"Unfetched byte range requested: [{req_start}, {req_end}) missing at {cur}")
        self.pos = req_end
        return req_len


def coalesce_ranges(
    ranges: Sequence[Tuple[int, int]],
    max_gap: int = 262144,
    max_span: int = 16 * 1024 * 1024,
) -> List[Tuple[int, int]]:
    """Coalesce adjacent/nearby Parquet column-chunk byte ranges up to max_span to minimize round-trips without giant single-range timeouts."""
    if not ranges:
        return []
    sr = sorted((int(a), int(b)) for a, b in ranges if int(a) <= int(b))
    if not sr:
        return []
    out: List[Tuple[int, int]] = [sr[0]]
    for s, e in sr[1:]:
        ps, pe = out[-1]
        if s <= pe + max_gap and (max(pe, e) - ps + 1) <= max_span:
            out[-1] = (ps, max(pe, e))
        else:
            out.append((s, e))
    return out


def _http_range_get_single_origin(
    url: str,
    start: int,
    end: int,
    timeout: float = 45.0,
    *,
    total: int,
    retries: int = 2,
) -> bytes:
    """Fetch an exact HTTP 206 byte range from a single pinned origin (no mixed-origin byte offsets)."""
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// URLs permitted: {url}")
    if not isinstance(total, int) or isinstance(total, bool) or total <= 0:
        raise ValueError(f"total byte size must be a positive int, got {total!r}")
    last_exc: Optional[Exception] = None
    for attempt in range(retries):
        req = urllib.request.Request(
            url,
            headers={
                "User-Agent": USER_AGENT,
                "Accept-Encoding": "identity",
                "Range": f"bytes={start}-{end}",
            },
        )
        try:
            with _HTTPS_OPENER.open(req, timeout=timeout) as resp:
                data = _read206(resp, start, end, total)
            _record_host_ok(url)
            return data
        except Exception as exc:
            last_exc = exc
            _record_host_fail(url, f"range_{start}_{end}: {exc}")
            if attempt + 1 < retries:
                time.sleep(0.4 * (attempt + 1))
    if last_exc is None:
        raise RuntimeError("Archive request exhausted retries without capturing an exception")
    raise last_exc


def _http_range_get_with_mirror(
    url: str,
    start: int,
    end: int,
    timeout: float = 45.0,
    *,
    total: int,
) -> bytes:
    """Fetch an exact HTTP 206 byte range over https:// with circuit-ordered ESA CDN mirror failover (F04/F05)."""
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// URLs permitted: {url}")
    if not isinstance(total, int) or isinstance(total, bool) or total <= 0:
        raise ValueError(f"total byte size must be a positive int, got {total!r}")
    last_exc: Optional[Exception] = None
    for target in _mirror_candidates_for_url(url):
        try:
            return _http_range_get_single_origin(target, start, end, timeout=timeout, total=total, retries=2)
        except Exception as exc:
            last_exc = exc
    if last_exc is None:
        raise RuntimeError("Archive request exhausted retries without capturing an exception")
    raise last_exc


def _head_file_size_single_origin(url: str, timeout: float = 30.0, retries: int = 2) -> int:
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// URLs permitted: {url}")
    last_exc: Optional[Exception] = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
            with _HTTPS_OPENER.open(req, timeout=timeout) as resp:
                status = getattr(resp, "status", 200)
                if status >= 400:
                    raise urllib.error.HTTPError(url, status, resp.reason, resp.headers, None)
                fsize = int(resp.headers.get("Content-Length") or "0")
                if fsize <= 0:
                    raise ValueError(f"Non-positive Content-Length for {url}: {fsize}")
                _record_host_ok(url)
                return fsize
        except Exception as exc:
            last_exc = exc
            _record_host_fail(url, f"HEAD: {exc}")
            if attempt + 1 < retries:
                time.sleep(0.4 * (attempt + 1))
    if last_exc is None:
        raise RuntimeError("Archive request exhausted retries without capturing an exception")
    raise last_exc


def _head_file_size(url: str, timeout: float = 30.0) -> int:
    """HEAD file size with full circuit-ordered mirror failover (fixes F04 single-origin HEAD crash)."""
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// URLs permitted: {url}")
    last_exc: Optional[Exception] = None
    for target in _mirror_candidates_for_url(url):
        try:
            return _head_file_size_single_origin(target, timeout=timeout, retries=2)
        except Exception as exc:
            last_exc = exc
    if last_exc is None:
        raise RuntimeError("Archive request exhausted retries without capturing an exception")
    raise last_exc


def _stream_esa_cdn_parquet_for_ids(
    table_root_url: str,
    sids: Sequence[str],
    columns: Sequence[str],
    timeout: float = 45.0,
    repo_root: Optional[Path] = None,
    max_workers: int = 6,
    optional_columns: Sequence[str] = (),
) -> Tuple[Dict[str, List[Dict[str, Any]]], Dict[str, Any]]:
    """
    Fast column-pruned HTTP Range Parquet streaming into O(1)-RAM SparseMemFile across
    bounded ThreadPoolExecutor(max_workers=6) workers (zero disk, zero PyArrow threading
    deadlock). Uses data/esa_dr4_parquet_rowgroup_index_v1.json automatically when
    available for RvsEpochParametersSingle to skip HEAD and _data_file_sizes.txt lookups.
    """
    import pyarrow as pa  # type: ignore[import-not-found]
    import pyarrow.compute as pc  # type: ignore[import-not-found]
    import pyarrow.parquet as pq  # type: ignore[import-not-found]

    by_region: Dict[str, List[Tuple[str, Optional[int]]]] = {}
    used_shipped_index = False
    if repo_root is not None and "RvsEpochParametersSingle" in table_root_url:
        idx_p = repo_root / "data" / "esa_dr4_parquet_rowgroup_index_v1.json"
        if idx_p.exists():
            idx_obj = kit._load_json_strict(str(idx_p))
            reg_files = idx_obj.get("region_files", {})
            star_regs = idx_obj.get("star_regions", {})
            if all(sid in star_regs for sid in sids):
                used_shipped_index = True
                for rk, flist in reg_files.items():
                    by_region[rk] = [
                        (f"{ESA_CDN_PRIMARY_HOST}/{item['rel_key']}", int(item["file_size_bytes"]))
                        for item in flist
                    ]

    if not used_shipped_index:
        idx_txt = _http_get_text(table_root_url + "_data_file_sizes.txt", timeout=timeout)
        for ln in idx_txt.splitlines():
            s = ln.strip()
            if not s:
                continue
            parts = s.split()
            rel = parts[0].lstrip("./")
            fsz = int(parts[1]) if (len(parts) >= 2 and parts[1].isdigit()) else None
            if "region=" in rel:
                rgn = rel.split("region=")[1].split("/")[0]
                by_region.setdefault(rgn, []).append((table_root_url + rel, fsz))

    region_to_sids: Dict[str, Dict[int, str]] = {}
    for sid in sids:
        hp = source_id_to_hp_prefix(sid)
        matches = [r for r in by_region if hp.startswith(r)]
        if not matches:
            raise ValueError(f"No ESA CDN HEALPix region found for source_id={sid} in {table_root_url}")
        rgn = max(matches, key=len)
        region_to_sids.setdefault(rgn, {})[int(sid)] = sid

    cols_req = list(columns)
    if "source_id" not in cols_req:
        cols_req = ["source_id"] + cols_req
    opt_set = set(optional_columns)

    tasks: List[Tuple[str, Optional[int], Dict[int, str]]] = []
    for rgn, sid_map in region_to_sids.items():
        for file_url, file_sz in by_region[rgn]:
            tasks.append((file_url, file_sz, sid_map))

    pyarrow_lock = threading.Lock()

    def _fetch_one_shard(item: Tuple[str, Optional[int], Dict[int, str]]) -> Tuple[Dict[str, List[Dict[str, Any]]], int]:
        file_url, file_sz, sid_map = item
        target_ints = set(sid_map.keys())
        last_exc: Optional[Exception] = None
        for origin_url in _mirror_candidates_for_url(file_url):
            bytes_dl = 0
            try:
                fsize = (
                    file_sz
                    if (file_sz is not None and file_sz > 0)
                    else _head_file_size_single_origin(origin_url, timeout=timeout)
                )
                tail_len = min(fsize, 131072)
                tail_start = fsize - tail_len
                tail = _http_range_get_single_origin(origin_url, tail_start, fsize - 1, timeout=timeout, total=fsize)
                bytes_dl += len(tail)
                if len(tail) < 8 or tail[-4:] != b"PAR1":
                    raise RuntimeError(f"Invalid Parquet footer magic in {origin_url}")
                footer_len = struct.unpack("<I", tail[-8:-4])[0]
                if not (0 < footer_len <= fsize - 12):
                    raise RuntimeError(f"Invalid Parquet footer length {footer_len} in {origin_url}")
                footer_start = fsize - 8 - footer_len
                if footer_start < tail_start:
                    full_tail = _http_range_get_single_origin(origin_url, footer_start, fsize - 1, timeout=timeout, total=fsize)
                    bytes_dl += len(full_tail)
                    spans: List[Tuple[int, bytes]] = [(footer_start, full_tail)]
                else:
                    spans = [(tail_start, tail)]

                with pyarrow_lock:
                    pf_meta = pq.ParquetFile(SparseMemFile(fsize, spans), pre_buffer=False)
                    names = pf_meta.schema_arrow.names
                    missing_req = [c for c in cols_req if c not in names and c not in opt_set]
                    if missing_req:
                        raise ValueError(f"Missing required Parquet column(s) {missing_req} in {origin_url}")
                    sid_idx = names.index("source_id")
                    cols_use = [c for c in cols_req if c in names]
                    payload_cols = [c for c in cols_use if c != "source_id"]
                    payload_indices = [names.index(c) for c in payload_cols]
                    candidate_rgs: List[Tuple[int, Tuple[int, int], List[Tuple[int, int]]]] = []
                    for rg_i in range(pf_meta.num_row_groups):
                        md = pf_meta.metadata.row_group(rg_i)
                        st = md.column(sid_idx).statistics
                        if st is not None and st.has_min_max:
                            lo, hi = int(st.min), int(st.max)
                            if not any(lo <= t <= hi for t in target_ints):
                                continue
                        cc_sid = md.column(sid_idx)
                        s_offs = [cc_sid.data_page_offset]
                        if cc_sid.has_dictionary_page and cc_sid.dictionary_page_offset is not None and cc_sid.dictionary_page_offset > 0:
                            s_offs.append(cc_sid.dictionary_page_offset)
                        sid_span = (min(s_offs), min(s_offs) + cc_sid.total_compressed_size - 1)
                        pay_spans: List[Tuple[int, int]] = []
                        for ci in payload_indices:
                            cc = md.column(ci)
                            offs = [cc.data_page_offset]
                            if cc.has_dictionary_page and cc.dictionary_page_offset is not None and cc.dictionary_page_offset > 0:
                                offs.append(cc.dictionary_page_offset)
                            c_start = min(offs)
                            pay_spans.append((c_start, c_start + cc.total_compressed_size - 1))
                        candidate_rgs.append((rg_i, sid_span, pay_spans))
                    del pf_meta

                if not candidate_rgs:
                    return {}, bytes_dl

                # Two-stage column-pruned streaming pinned to ONE origin (F04/F05)
                for rs, re_b in coalesce_ranges([c[1] for c in candidate_rgs], max_gap=262144):
                    chunk = _http_range_get_single_origin(origin_url, rs, re_b, timeout=max(timeout, 60.0), total=fsize)
                    bytes_dl += len(chunk)
                    spans.append((rs, chunk))

                hit_rgs: List[Tuple[int, Any, Any, List[Tuple[int, int]]]] = []
                with pyarrow_lock:
                    pf_sid = pq.ParquetFile(SparseMemFile(fsize, spans), pre_buffer=False)
                    sid_arr = pa.array(sorted(target_ints), type=pa.int64())
                    for rg_i, _, pay_spans in candidate_rgs:
                        sid_tbl = pf_sid.read_row_group(rg_i, columns=["source_id"], use_threads=False)
                        mask = pc.is_in(sid_tbl["source_id"], value_set=sid_arr)
                        if pc.any(mask).as_py():
                            hit_rgs.append((rg_i, sid_tbl.filter(mask), mask, pay_spans))
                    del pf_sid

                if not hit_rgs:
                    return {}, bytes_dl

                if payload_cols:
                    all_pay_ranges = [sp for _, _, _, psp in hit_rgs for sp in psp]
                    for rs, re_b in coalesce_ranges(all_pay_ranges, max_gap=262144):
                        chunk = _http_range_get_single_origin(origin_url, rs, re_b, timeout=max(timeout, 60.0), total=fsize)
                        bytes_dl += len(chunk)
                        spans.append((rs, chunk))

                local_out: Dict[str, List[Dict[str, Any]]] = {}
                with pyarrow_lock:
                    pf = pq.ParquetFile(SparseMemFile(fsize, spans), pre_buffer=False)
                    for rg_i, sub_sid_tbl, mask, _ in hit_rgs:
                        if payload_cols:
                            pay_tbl = pf.read_row_group(rg_i, columns=payload_cols, use_threads=False)
                            sub_pay = pay_tbl.filter(mask).to_pydict()
                            pydict = {"source_id": sub_sid_tbl.to_pydict()["source_id"], **sub_pay}
                        else:
                            pydict = sub_sid_tbl.to_pydict()
                        n_hit = len(pydict["source_id"])
                        for i in range(n_hit):
                            v = pydict["source_id"][i]
                            local_out.setdefault(sid_map[v], []).append({c: pydict[c][i] for c in cols_use})
                    del pf
                return local_out, bytes_dl
            except Exception as exc:
                last_exc = exc
                continue
        if last_exc is None:
            raise RuntimeError("Archive request exhausted retries without capturing an exception")
        raise last_exc

    out: Dict[str, List[Dict[str, Any]]] = {sid: [] for sid in sids}
    total_bytes = 0
    t0_stream = time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(max_workers, max(1, len(tasks)))) as pool:
        futs = [pool.submit(_fetch_one_shard, item) for item in tasks]
        for fut in concurrent.futures.as_completed(futs):
            loc, nbytes = fut.result()
            total_bytes += nbytes
            for sid_k, rows_k in loc.items():
                out[sid_k].extend(rows_k)

    meta = {
        "used_shipped_rowgroup_index": used_shipped_index,
        "streaming_backend": "coalesced_range_sparse_memfile_threaded",
        "max_workers": min(max_workers, max(1, len(tasks))),
        "regions_queried": len(region_to_sids),
        "shards_inspected": len(tasks),
        "total_streamed_mb_ram": round(total_bytes / 1.0e6, 2),
        "elapsed_s": round(time.perf_counter() - t0_stream, 2),
    }
    return out, meta


# =============================================================================
# LIVE ARCHIVE REPRODUCERS (TRAPS 1 TO 5, STRICTLY FAIL-CLOSED)
# =============================================================================
def reproduce_trap1_live(
    ev: Dict[str, Any],
    max_per_shard: int = 2500,
    timeout: float = 45.0,
) -> Dict[str, Any]:
    """Stream the 6 exact ESA Gaia DR4 CDN EpochPhotometry Parquet shards in RAM (fail-closed)."""
    _, err = _require_optional_deps(("pyarrow",))
    if err:
        return {"status": "MISSING_OPTIONAL_DEPENDENCY", "error": err}
    import pyarrow.parquet as pq  # type: ignore[import-not-found]

    p1 = ev["pillars"]["pillar_1_gaia_dr4_bprp_same_transit_and_dpac_3regime_audit"]
    pub_r3 = p1["three_regime_exact_transit_id_results"]
    shard_specs = p1["reproducible_public_cohort_definition"]["public_esa_cdn_parquet_files"]
    cols = [
        "source_id",
        "transit_id",
        "g_obs_time",
        "g_mag",
        "g_flux_over_error",
        "bp_obs_time",
        "bp_mag",
        "bp_flux_over_error",
        "rp_obs_time",
        "rp_mag",
        "rp_flux_over_error",
        "transit_acq_flags",
        "phot_ccd_proc_flags",
        "xp_ccd_info_flags",
    ]

    reg_keys = (
        "regime1_xp_only_v1_like",
        "regime2_hw_clean_keep_bit7",
        "regime3_strict_all_dpac_zero",
    )
    agg: Dict[str, Dict[str, Any]] = {
        rk: {
            "n_eligible_sources": 0,
            "n_spikes": 0,
            "n_bit7_set": 0,
            "n_bit12_crowding_set": 0,
            "n_matched": 0,
            "n_held_no_g": 0,
            "n_flat_lt_0p20": 0,
            "n_flat_lt_0p10": 0,
            "n_flagged_fixed": 0,
            "n_bp": 0,
            "n_rp": 0,
            "n_brightening": 0,
            "n_fading": 0,
            "fixed_x_color_crosstab": {},
            "spike_amps": [],
            "spike_amps_matched": [],
            "spike_g_mags": [],
            "ctrl_g_mags": [],
            "spike_sids": [],
            "ctrl_sids": [],
            "bit12_hosts": [],
        }
        for rk in reg_keys
    }
    shard_receipts: List[Dict[str, Any]] = []
    partition_breakdown: Dict[str, Dict[str, Any]] = {}
    total_mb = 0.0
    t0_all_t1 = time.perf_counter()
    pyarrow_lock = threading.Lock()

    def _process_one_t1_shard(spec: Dict[str, Any]) -> Tuple[Dict[str, Any], Dict[str, Dict[str, Any]], float]:
        url = spec["esa_cdn_url"]
        rgn = spec["region_key"]
        t0 = time.perf_counter()
        loc_agg: Dict[str, Dict[str, Any]] = {
            rk: {
                "n_eligible_sources": 0, "n_spikes": 0, "n_bit7_set": 0,
                "n_bit12_crowding_set": 0, "n_matched": 0, "n_held_no_g": 0,
                "n_flat_lt_0p20": 0, "n_flat_lt_0p10": 0, "n_flagged_fixed": 0,
                "n_bp": 0, "n_rp": 0, "n_brightening": 0, "n_fading": 0,
                "fixed_x_color_crosstab": {},
                "spike_amps": [], "spike_amps_matched": [], "spike_g_mags": [], "ctrl_g_mags": [],
                "spike_sids": [], "ctrl_sids": [], "bit12_hosts": [],
            }
            for rk in reg_keys
        }
        last_t1_exc: Optional[Exception] = None
        for origin_url in _mirror_candidates_for_url(url):
            loc_agg = {
                rk: {
                    "n_eligible_sources": 0, "n_spikes": 0, "n_bit7_set": 0,
                    "n_bit12_crowding_set": 0, "n_matched": 0, "n_held_no_g": 0,
                    "n_flat_lt_0p20": 0, "n_flat_lt_0p10": 0, "n_flagged_fixed": 0,
                    "n_bp": 0, "n_rp": 0, "n_brightening": 0, "n_fading": 0,
                    "fixed_x_color_crosstab": {},
                    "spike_amps": [], "spike_amps_matched": [], "spike_g_mags": [], "ctrl_g_mags": [],
                    "spike_sids": [], "ctrl_sids": [], "bit12_hosts": [],
                }
                for rk in reg_keys
            }
            try:
                fsize = _head_file_size_single_origin(origin_url, timeout=timeout)
                tail_len = min(fsize, 131072)
                tail_start = fsize - tail_len
                tail = _http_range_get_single_origin(origin_url, tail_start, fsize - 1, timeout=timeout, total=fsize)
                bytes_dl = len(tail)
                if len(tail) < 8 or tail[-4:] != b"PAR1":
                    raise RuntimeError(f"Invalid Parquet footer magic in {origin_url}")
                footer_len = struct.unpack("<I", tail[-8:-4])[0]
                if not (0 < footer_len <= fsize - 12):
                    raise RuntimeError(f"Invalid Parquet footer length {footer_len} in {origin_url}")
                footer_start = fsize - 8 - footer_len
                if footer_start < tail_start:
                    full_tail = _http_range_get_single_origin(origin_url, footer_start, fsize - 1, timeout=timeout, total=fsize)
                    bytes_dl += len(full_tail)
                    base_spans: List[Tuple[int, bytes]] = [(footer_start, full_tail)]
                else:
                    base_spans = [(tail_start, tail)]

                with pyarrow_lock:
                    pf_meta = pq.ParquetFile(SparseMemFile(fsize, base_spans), pre_buffer=False)
                    names = pf_meta.schema_arrow.names
                    missing_t1 = [c for c in cols if c not in names]
                    if missing_t1:
                        raise ValueError(f"Missing required Trap 1 EpochPhotometry columns {missing_t1} in {origin_url}")
                    cols_use = list(cols)
                    col_indices = [names.index(c) for c in cols_use]
                    num_rgs = pf_meta.num_row_groups
                    rg_ranges: List[List[Tuple[int, int]]] = []
                    for rg_i in range(num_rgs):
                        md = pf_meta.metadata.row_group(rg_i)
                        rr_list: List[Tuple[int, int]] = []
                        for ci in col_indices:
                            cc = md.column(ci)
                            offs = [cc.data_page_offset]
                            if cc.has_dictionary_page and cc.dictionary_page_offset is not None and cc.dictionary_page_offset > 0:
                                offs.append(cc.dictionary_page_offset)
                            c_start = min(offs)
                            rr_list.append((c_start, c_start + cc.total_compressed_size - 1))
                        rg_ranges.append(coalesce_ranges(rr_list, max_gap=262144))
                    del pf_meta

                selected = 0
                cur_sid: Optional[int] = None
                cur_rows: List[Dict[str, Any]] = []

                def _flush_source(sid_int: int, rows_buf: List[Dict[str, Any]]) -> bool:
                    nonlocal selected
                    res = evaluate_trap1_source_epochs(sid_int, rows_buf)
                    if not res["regimes"].get("regime2_hw_clean_keep_bit7", {}).get("eligible"):
                        return False
                    selected += 1
                    sid_s = kit.lossless_id(sid_int)
                    for rk in reg_keys:
                        rr = res["regimes"].get(rk)
                        if not rr or not rr["eligible"]:
                            continue
                        st = loc_agg[rk]
                        st["n_eligible_sources"] += 1
                        pk = rr["peak_spike"]
                        if pk is not None:
                            st["n_spikes"] += 1
                            if pk["bit7_set"]:
                                st["n_bit7_set"] += 1
                            if pk.get("bit12_xp_crowding_set"):
                                st["n_bit12_crowding_set"] += 1
                            if pk.get("band") == "BP":
                                st["n_bp"] += 1
                            else:
                                st["n_rp"] += 1
                            if float(pk.get("delta_band_mag", 0.0)) < 0.0:
                                st["n_brightening"] += 1
                            else:
                                st["n_fading"] += 1
                            st["spike_amps"].append(pk["abs_delta_band_mag_exact"])
                            st["spike_g_mags"].append(rr["g_median_mag"])
                            if rk == "regime3_strict_all_dpac_zero":
                                st["spike_sids"].append(sid_s)
                                st["bit12_hosts"].append({
                                    "source_id": sid_s,
                                    "g_median_mag": rr["g_median_mag"],
                                    "ev_b12": 1 if pk.get("bit12_xp_crowding_set") else 0,
                                    "non_ev_b12": int(pk.get("non_event_bit12_count", 0)),
                                    "non_ev_n": int(pk.get("non_event_transit_count", 0)),
                                })
                            if pk["g_matched"]:
                                st["n_matched"] += 1
                                st["spike_amps_matched"].append(pk["abs_delta_band_mag_exact"])
                                if pk["flat_lt_0p20"]:
                                    st["n_flat_lt_0p20"] += 1
                                if pk["flat_lt_0p10"]:
                                    st["n_flat_lt_0p10"] += 1
                                if pk["flagged_fixed_branch_a"]:
                                    st["n_flagged_fixed"] += 1
                            else:
                                st["n_held_no_g"] += 1
                            ct_key = f"{pk['fixed_verdict']}|{pk['color_verdict']}"
                            st["fixed_x_color_crosstab"][ct_key] = st["fixed_x_color_crosstab"].get(ct_key, 0) + 1
                        else:
                            st["ctrl_g_mags"].append(rr["g_median_mag"])
                            if rk == "regime3_strict_all_dpac_zero":
                                st["ctrl_sids"].append(sid_s)
                    return selected >= max_per_shard

                done_shard = False
                for rg_i in range(num_rgs):
                    if done_shard:
                        break
                    spans_rg = list(base_spans)
                    for rs, re_b in rg_ranges[rg_i]:
                        chunk = _http_range_get_single_origin(origin_url, rs, re_b, timeout=max(timeout, 60.0), total=fsize)
                        bytes_dl += len(chunk)
                        spans_rg.append((rs, chunk))
                    with pyarrow_lock:
                        pf_rg = pq.ParquetFile(SparseMemFile(fsize, spans_rg), pre_buffer=False)
                        tbl = pf_rg.read_row_group(rg_i, columns=cols_use, use_threads=False)
                        n_rg_rows = tbl.num_rows
                        del pf_rg
                    for off in range(0, n_rg_rows, 16384):
                        if done_shard:
                            break
                        sub_t = tbl.slice(off, min(16384, n_rg_rows - off))
                        pycols = {c: sub_t.column(c).to_pylist() for c in cols_use}
                        n_b = sub_t.num_rows
                        for i in range(n_b):
                            sid_i = pycols["source_id"][i]
                            if sid_i is None:
                                continue
                            if cur_sid is not None and sid_i != cur_sid:
                                if _flush_source(cur_sid, cur_rows):
                                    done_shard = True
                                    break
                                cur_rows = []
                            cur_sid = sid_i
                            cur_rows.append({c: pycols[c][i] for c in cols_use})
                    del spans_rg, tbl
                if not done_shard and cur_sid is not None and cur_rows:
                    _flush_source(cur_sid, cur_rows)

                mb = bytes_dl / 1.0e6
                receipt = {
                    "region_key": rgn,
                    "origin_host": urllib.parse.urlsplit(origin_url).netloc,
                    "status": "OK",
                    "n_eligible_selected": selected,
                    "streamed_mb_ram": round(mb, 2),
                    "elapsed_s": round(time.perf_counter() - t0, 2),
                }
                return receipt, loc_agg, mb
            except Exception as exc:
                last_t1_exc = exc
                continue
        receipt = {
            "region_key": rgn,
            "status": "ERROR",
            "error": str(last_t1_exc),
            "elapsed_s": round(time.perf_counter() - t0, 2),
        }
        return receipt, loc_agg, 0.0

    with concurrent.futures.ThreadPoolExecutor(max_workers=min(6, len(shard_specs))) as pool:
        for receipt, loc_agg, mb in pool.map(_process_one_t1_shard, shard_specs):
            shard_receipts.append(receipt)
            total_mb += mb
            rgn_k = receipt["region_key"]
            part_entry: Dict[str, Any] = {}
            for rk in reg_keys:
                dst = agg[rk]
                src_l = loc_agg[rk]
                n_el_p = src_l["n_eligible_sources"]
                n_sp_p = src_l["n_spikes"]
                n_m_p = src_l["n_matched"]
                ct_p = src_l["fixed_x_color_crosstab"]
                c_cons = sum(v for k, v in ct_p.items() if k.endswith("|SCREEN_CONSISTENT"))
                c_uninf = sum(v for k, v in ct_p.items() if k.endswith("|RETAINED_G_UNINFORMATIVE"))
                c_flag = sum(v for k, v in ct_p.items() if k.endswith("|FLAG_DISCORDANT"))
                c_nocol = sum(v for k, v in ct_p.items() if k.endswith("|UNASSESSABLE_COLOR"))
                part_entry[rk] = {
                    "eligible": n_el_p,
                    "triggered": n_sp_p,
                    "BP": src_l["n_bp"],
                    "RP": src_l["n_rp"],
                    "brightening": src_l["n_brightening"],
                    "fading": src_l["n_fading"],
                    "matched": n_m_p,
                    "hold": src_l["n_held_no_g"],
                    "flat02": src_l["n_flat_lt_0p20"],
                    "flat01": src_l["n_flat_lt_0p10"],
                    "fixed_flag": src_l["n_flagged_fixed"],
                    "consistent": c_cons,
                    "uninformative": c_uninf,
                    "color_flag": c_flag,
                    "no_color": c_nocol,
                    "flat02_rate": round(src_l["n_flat_lt_0p20"] / n_m_p, 6) if n_m_p > 0 else None,
                    "trigger_rate": round(n_sp_p / n_el_p, 6) if n_el_p > 0 else None,
                }
                for k_num in (
                    "n_eligible_sources", "n_spikes", "n_bit7_set", "n_bit12_crowding_set",
                    "n_matched", "n_held_no_g", "n_flat_lt_0p20", "n_flat_lt_0p10", "n_flagged_fixed",
                    "n_bp", "n_rp", "n_brightening", "n_fading",
                ):
                    dst[k_num] += src_l[k_num]
                for k_lst in ("spike_amps", "spike_amps_matched", "spike_g_mags", "ctrl_g_mags", "spike_sids", "ctrl_sids", "bit12_hosts"):
                    dst[k_lst].extend(src_l[k_lst])
                for ck, cv in src_l["fixed_x_color_crosstab"].items():
                    dst["fixed_x_color_crosstab"][ck] = dst["fixed_x_color_crosstab"].get(ck, 0) + cv
            partition_breakdown[rgn_k] = part_entry

    recomputed: Dict[str, Any] = {}
    published: Dict[str, Any] = {}
    deltas: Dict[str, Any] = {}
    for rk in reg_keys:
        st = agg[rk]
        n_el = st["n_eligible_sources"]
        n_sp = st["n_spikes"]
        n_m = st["n_matched"]
        f_sp = (n_sp / n_el) if n_el > 0 else 0.0
        f_m = (n_m / n_sp) if n_sp > 0 else 0.0
        f_20 = (st["n_flat_lt_0p20"] / n_m) if n_m > 0 else 0.0
        f_10 = (st["n_flat_lt_0p10"] / n_m) if n_m > 0 else 0.0
        f_fl = (st["n_flagged_fixed"] / n_m) if n_m > 0 else 0.0
        recomputed[rk] = {
            "n_eligible_sources": n_el,
            "n_isolated_spikes_ge_1p25": n_sp,
            "frac_sources_with_spike": round(f_sp, 5),
            "ci95_frac_sources_with_spike": clopper_pearson_ci95(n_sp, n_el),
            "n_spikes_with_bit7_set": st["n_bit7_set"],
            "n_spikes_with_bit12_xp_crowding_set": st["n_bit12_crowding_set"],
            "exact_transit_id": {
                "n_matched": n_m,
                "frac_matched": round(f_m, 5),
                "ci95_matched": clopper_pearson_ci95(n_m, n_sp),
                "n_held_no_g": st["n_held_no_g"],
                "n_flat_lt_0p20": st["n_flat_lt_0p20"],
                "frac_flat_lt_0p20": round(f_20, 5),
                "ci95_flat_lt_0p20": clopper_pearson_ci95(st["n_flat_lt_0p20"], n_m),
                "n_flat_lt_0p10": st["n_flat_lt_0p10"],
                "frac_flat_lt_0p10": round(f_10, 5),
                "n_flagged_fixed_branch_a": st["n_flagged_fixed"],
                "frac_flagged_fixed_branch_a": round(f_fl, 5),
                "ci95_flagged_fixed": clopper_pearson_ci95(st["n_flagged_fixed"], n_m),
            },
            "spike_band_counts": {"BP": st["n_bp"], "RP": st["n_rp"]},
            "spike_sign_counts": {"brightening": st["n_brightening"], "fading": st["n_fading"]},
            "spike_amplitude_quantiles_matched": (
                {
                    "n": len(st["spike_amps_matched"]),
                    "min": round(min(st["spike_amps_matched"]), 5),
                    "p10": round(float(sorted(st["spike_amps_matched"])[int(0.10 * (len(st["spike_amps_matched"]) - 1))]), 5),
                    "p25": round(float(sorted(st["spike_amps_matched"])[int(0.25 * (len(st["spike_amps_matched"]) - 1))]), 5),
                    "p50": round(float(statistics.median(st["spike_amps_matched"])), 5),
                    "p75": round(float(sorted(st["spike_amps_matched"])[int(0.75 * (len(st["spike_amps_matched"]) - 1))]), 5),
                    "p90": round(float(sorted(st["spike_amps_matched"])[int(0.90 * (len(st["spike_amps_matched"]) - 1))]), 5),
                    "max": round(max(st["spike_amps_matched"]), 5),
                }
                if st["spike_amps_matched"]
                else {"n": 0}
            ),
            "fixed_x_color_crosstab": dict(sorted(st["fixed_x_color_crosstab"].items())),
            "mwu_spike_vs_ctrl_g_mag_greater": mann_whitney_u_test(
                st["spike_g_mags"], st["ctrl_g_mags"], alternative="greater"
            ),
        }
        pr = pub_r3[rk]
        published[rk] = {
            "n_total_sources": pr["n_total_sources"],
            "n_isolated_spikes_ge_1p25": pr["n_isolated_spikes_ge_1p25"],
            "frac_sources_with_spike": pr["frac_sources_with_spike"],
            "exact_transit_id_frac_matched": pr["exact_transit_id"]["frac_matched"],
            "exact_transit_id_frac_flat_lt_0p20": pr["exact_transit_id"]["frac_flat_lt_0p20"],
            "exact_transit_id_frac_flagged_fixed": pr["exact_transit_id"]["frac_flagged_fixed_branch_a"],
        }
        deltas[rk] = {
            "delta_frac_sources_with_spike": round(f_sp - pr["frac_sources_with_spike"], 5),
            "delta_frac_matched": round(f_m - pr["exact_transit_id"]["frac_matched"], 5),
            "delta_frac_flat_lt_0p20": round(f_20 - pr["exact_transit_id"]["frac_flat_lt_0p20"], 5),
            "delta_frac_flagged_fixed": round(f_fl - pr["exact_transit_id"]["frac_flagged_fixed_branch_a"], 5),
        }

    r1s = agg["regime1_xp_only_v1_like"]
    r3s = agg["regime3_strict_all_dpac_zero"]
    fisher_r1_vs_r3_log = fisher_exact_log_result(
        r1s["n_spikes"],
        max(0, r1s["n_eligible_sources"] - r1s["n_spikes"]),
        r3s["n_spikes"],
        max(0, r3s["n_eligible_sources"] - r3s["n_spikes"]),
        alternative="two-sided",
    )
    fisher_r1_vs_r3 = fisher_r1_vs_r3_log["p_value"]
    mwu_amp_r1_vs_r3 = mann_whitney_u_test(r1s["spike_amps"], r3s["spike_amps"], alternative="greater")
    ok_shards = sum(1 for s in shard_receipts if s["status"] == "OK")

    is_full = (max_per_shard == 2500)
    pub_i358 = p1.get("triggered_published_real_variables_i358_validation", {})
    i358_hosts = pub_i358.get("triggered_stars_table", [])
    checks: List[Dict[str, Any]] = [
        _make_bool_check("trap1_all_6_shards_ok", ok_shards == len(shard_specs), f"{ok_shards}/{len(shard_specs)}"),
    ]
    i358_live_replay: Optional[Dict[str, Any]] = None
    if is_full and i358_hosts:
        try:
            i358_sids = [kit.lossless_id(h["source_id"]) for h in i358_hosts]
            ep_root_parent = PUBLIC_ENDPOINTS["gaia_dr4_cdn_epoch_photometry_base"].replace("/data/", "/")
            i358_ep_map, i358_cdn_meta = _stream_esa_cdn_parquet_for_ids(
                ep_root_parent,
                i358_sids,
                (
                    "source_id", "transit_id", "g_obs_time", "g_mag", "g_flux_over_error",
                    "bp_obs_time", "bp_mag", "bp_flux_over_error", "rp_obs_time", "rp_mag", "rp_flux_over_error",
                    "transit_acq_flags", "phot_ccd_proc_flags", "xp_ccd_info_flags",
                ),
                timeout=timeout,
                max_workers=12,
            )
            i_trig = i_match = i_nog = i_col_pres = i_col_flag = 0
            host_ret_rates: List[float] = []
            for h in i358_hosts:
                hsid = kit.lossless_id(h["source_id"])
                bprp_h = float(h["bp_rp_med"])
                g_rows_h, bp_rows_h, rp_rows_h = [], [], []
                for row_e in i358_ep_map.get(hsid, []):
                    tid_e = int(row_e["transit_id"])
                    acq_e = int(row_e["transit_acq_flags"])
                    ccd_e = [int(x) if x is not None else None for x in row_e["phot_ccd_proc_flags"]]
                    xp_e = [int(x) if x is not None else None for x in row_e["xp_ccd_info_flags"]]
                    gt_e, gm_e, gf_e = kit._finite(row_e.get("g_obs_time")), kit._finite(row_e.get("g_mag")), kit._finite(row_e.get("g_flux_over_error"))
                    if gt_e is not None and gm_e is not None and 2.0 < gm_e < 23.0 and (gf_e is not None and gf_e >= 5.0):
                        g_rows_h.append({"mjd": gt_e, "mag": gm_e, "transit_id": tid_e, "transit_acq_flags": acq_e, "phot_ccd_proc_flags": ccd_e})
                    bt_e, bm_e, bf_e = kit._finite(row_e.get("bp_obs_time")), kit._finite(row_e.get("bp_mag")), kit._finite(row_e.get("bp_flux_over_error"))
                    if bt_e is not None and bm_e is not None and 2.0 < bm_e < 23.0 and (bf_e is not None and bf_e >= 5.0):
                        bp_rows_h.append({"mjd": bt_e, "mag": bm_e, "transit_id": tid_e, "transit_acq_flags": acq_e, "phot_ccd_proc_flags": ccd_e, "xp_ccd_info_flags": xp_e})
                    rt_e, rm_e, rf_e = kit._finite(row_e.get("rp_obs_time")), kit._finite(row_e.get("rp_mag")), kit._finite(row_e.get("rp_flux_over_error"))
                    if rt_e is not None and rm_e is not None and 2.0 < rm_e < 23.0 and (rf_e is not None and rf_e >= 5.0):
                        rp_rows_h.append({"mjd": rt_e, "mag": rm_e, "transit_id": tid_e, "transit_acq_flags": acq_e, "phot_ccd_proc_flags": ccd_e, "xp_ccd_info_flags": xp_e})
                hm_tot = hp_tot = 0
                for bl_h, br_h in (("BP", bp_rows_h), ("RP", rp_rows_h)):
                    rc_h = kit.vet_gaia_bprp_same_transit(hsid, g_rows_h, br_h, band_label=bl_h, dpac_flag_regime="hardware_clean_keep_bit7", bp_rp_mag=bprp_h)
                    nt_h = rc_h["n_eligible_excursions_total"]
                    ng_h = rc_h["n_held_no_g"]
                    nm_h = nt_h - ng_h
                    np_h = rc_h["n_eligible_excursions_preserved"] + rc_h["n_retained_g_uninformative"]
                    nf_h = rc_h["n_unflagged_spikes_rejected"]
                    i_trig += nt_h
                    i_nog += ng_h
                    i_match += nm_h
                    i_col_pres += np_h
                    i_col_flag += nf_h
                    hm_tot += nm_h
                    hp_tot += np_h
                if hm_tot > 0:
                    host_ret_rates.append(hp_tot / hm_tot)
            eq_host_mean = round(100.0 * statistics.fmean(host_ret_rates), 2) if host_ret_rates else 0.0
            i358_live_replay = {
                "n_hosts": len(i358_hosts),
                "n_triggered": i_trig,
                "n_matched": i_match,
                "n_without_usable_g": i_nog,
                "color_eq1_preserved": i_col_pres,
                "color_eq1_flagged": i_col_flag,
                "equal_host_mean_retention_pct": eq_host_mean,
                "cdn_meta": i358_cdn_meta,
            }
            exp_i358_sum = pub_i358.get("summary_all_triggered_epochs_hw_clean")
            if not isinstance(exp_i358_sum, dict) or any(
                k not in exp_i358_sum for k in ("n_tid_matched", "color_eq1_preserved", "n_without_usable_g")
            ):
                raise KeyError(
                    "Missing required summary_all_triggered_epochs_hw_clean keys "
                    "(n_tid_matched, color_eq1_preserved, n_without_usable_g)"
                )
            exp_nog = exp_i358_sum["n_without_usable_g"]
            exp_matched = exp_i358_sum["n_tid_matched"]
            exp_pres = exp_i358_sum["color_eq1_preserved"]
            checks.append(_make_bool_check(
                "trap1_i358_18hosts_live_replay_exact",
                (
                    type(exp_matched) is int and i_match == exp_matched
                    and type(exp_pres) is int and i_col_pres == exp_pres
                    and type(exp_nog) is int and i_nog == exp_nog
                ),
                i358_live_replay,
            ))
        except Exception as i_exc:
            i358_live_replay = {"status": "ERROR", "error": str(i_exc)}
            checks.append(_make_bool_check("trap1_i358_18hosts_live_replay_exact", False, str(i_exc)))
    r3_crowding_live: Optional[Dict[str, Any]] = None
    crowd_error = False
    if is_full:
        tol = PARITY_TOLERANCES["trap1_full_frac_abs"]
        for rk in reg_keys:
            live_r = recomputed[rk]
            ref_r = pub_r3[rk]
            obs_inv = (
                live_r["n_eligible_sources"],
                live_r["n_isolated_spikes_ge_1p25"],
                live_r["exact_transit_id"]["n_matched"],
                live_r["exact_transit_id"]["n_flat_lt_0p20"],
            )
            exp_inv = (
                ref_r["n_total_sources"],
                ref_r["n_isolated_spikes_ge_1p25"],
                ref_r["exact_transit_id"]["n_matched"],
                ref_r["exact_transit_id"]["n_flat_lt_0p20"],
            )
            checks.append(_make_bool_check(
                f"trap1_exact_inventory_{rk}",
                obs_inv == exp_inv,
                {"observed": list(obs_inv), "expected": list(exp_inv)},
            ))
        checks.extend([
            _make_abs_check("trap1_r1_spike_frac", recomputed["regime1_xp_only_v1_like"]["frac_sources_with_spike"], published["regime1_xp_only_v1_like"]["frac_sources_with_spike"], tol),
            _make_abs_check("trap1_r1_matched_frac", recomputed["regime1_xp_only_v1_like"]["exact_transit_id"]["frac_matched"], published["regime1_xp_only_v1_like"]["exact_transit_id_frac_matched"], tol),
            _make_abs_check("trap1_r1_flat20_frac", recomputed["regime1_xp_only_v1_like"]["exact_transit_id"]["frac_flat_lt_0p20"], published["regime1_xp_only_v1_like"]["exact_transit_id_frac_flat_lt_0p20"], tol),
            _make_abs_check("trap1_r2_spike_frac", recomputed["regime2_hw_clean_keep_bit7"]["frac_sources_with_spike"], published["regime2_hw_clean_keep_bit7"]["frac_sources_with_spike"], tol),
            _make_abs_check("trap1_r2_matched_frac", recomputed["regime2_hw_clean_keep_bit7"]["exact_transit_id"]["frac_matched"], published["regime2_hw_clean_keep_bit7"]["exact_transit_id_frac_matched"], tol),
            _make_abs_check("trap1_r2_flat20_frac", recomputed["regime2_hw_clean_keep_bit7"]["exact_transit_id"]["frac_flat_lt_0p20"], published["regime2_hw_clean_keep_bit7"]["exact_transit_id_frac_flat_lt_0p20"], tol),
            _make_abs_check("trap1_r3_spike_frac", recomputed["regime3_strict_all_dpac_zero"]["frac_sources_with_spike"], published["regime3_strict_all_dpac_zero"]["frac_sources_with_spike"], tol),
            _make_abs_check("trap1_r3_matched_frac", recomputed["regime3_strict_all_dpac_zero"]["exact_transit_id"]["frac_matched"], published["regime3_strict_all_dpac_zero"]["exact_transit_id_frac_matched"], tol),
            _make_abs_check("trap1_r3_flat20_frac", recomputed["regime3_strict_all_dpac_zero"]["exact_transit_id"]["frac_flat_lt_0p20"], published["regime3_strict_all_dpac_zero"]["exact_transit_id_frac_flat_lt_0p20"], tol),
        ])
        # PhotPipe Bit 12 (xp_epoch_crowding) within-host case-crossover analysis on Regime 3 spikes
        b12_hosts = r3s["bit12_hosts"]
        b12_ev_k = sum(h["ev_b12"] for h in b12_hosts)
        b12_ev_n = len(b12_hosts)
        b12_ne_k = sum(h["non_ev_b12"] for h in b12_hosts)
        b12_ne_n = sum(h["non_ev_n"] for h in b12_hosts)
        mh_or_num = sum(h["ev_b12"] * (h["non_ev_n"] - h["non_ev_b12"]) / (1.0 + h["non_ev_n"]) for h in b12_hosts if h["non_ev_n"] > 0)
        mh_or_den = sum((1 - h["ev_b12"]) * h["non_ev_b12"] / (1.0 + h["non_ev_n"]) for h in b12_hosts if h["non_ev_n"] > 0)
        b12_cond_or = (mh_or_num / mh_or_den) if mh_or_den > 0.0 else None
        b12_ws_p = within_star_exact_hypergeom_p(
            [h["ev_b12"] for h in b12_hosts],
            [1 for _ in b12_hosts],
            [h["ev_b12"] + h["non_ev_b12"] for h in b12_hosts],
            [1 + h["non_ev_n"] for h in b12_hosts],
        )
        # Live full-cohort ESA DR4 CDN GaiaSource + AllSourceAstrometry crowding verification
        # on ALL Regime-3 spikes (41 under official DR4 bitmasks with Row-4 AF9 exclusion) vs ALL controls (14,777)
        try:
            sp_ids = r3s["spike_sids"]
            ct_ids = r3s["ctrl_sids"]
            all_crowd_ids = sp_ids + ct_ids
            if len(set(all_crowd_ids)) != len(all_crowd_ids) or len(all_crowd_ids) != r3s["n_eligible_sources"]:
                raise ValueError(f"Duplicate or mismatched Regime-3 crowding IDs: spikes={len(sp_ids)}, ctrls={len(ct_ids)}, total={r3s['n_eligible_sources']}")
            crowd_cols = (
                "source_id", "phot_g_mean_flux", "phot_bp_mean_flux",
                "phot_rp_mean_flux", "bp_rp",
            )
            crowd_backend = "esa_cdn_gaia_source+all_source_astrometry"
            crowd_meta: Dict[str, Any] = {}
            try:
                gs_map, gs_c_meta = _stream_esa_cdn_parquet_for_ids(
                    PUBLIC_ENDPOINTS["gaia_dr4_cdn_gaia_source_base"],
                    all_crowd_ids,
                    crowd_cols,
                    timeout=timeout,
                )
                asa_c_map, asa_c_meta = _stream_esa_cdn_parquet_for_ids(
                    PUBLIC_ENDPOINTS["gaia_dr4_cdn_all_source_astrometry_base"],
                    all_crowd_ids,
                    ("source_id", "ipd_frac_odd_win"),
                    timeout=timeout,
                )
                crowd_rows: Dict[str, Dict[str, Any]] = {}
                n_absent_gs = 0
                for sid_c in all_crowd_ids:
                    glist = gs_map.get(sid_c) or []
                    alist = asa_c_map.get(sid_c) or []
                    if len(alist) != 1:
                        raise ValueError(f"Expected 1 AllSourceAstrometry row for {sid_c}, got {len(alist)}")
                    if len(glist) > 1:
                        raise ValueError(f"Expected <= 1 GaiaSource row for {sid_c}, got {len(glist)}")
                    if len(glist) == 1:
                        row_m = dict(glist[0])
                    else:
                        n_absent_gs += 1
                        row_m = {
                            "source_id": sid_c,
                            "phot_g_mean_flux": None,
                            "phot_bp_mean_flux": None,
                            "phot_rp_mean_flux": None,
                            "bp_rp": None,
                        }
                    row_m["ipd_frac_odd_win"] = alist[0].get("ipd_frac_odd_win")
                    crowd_rows[sid_c] = row_m
                crowd_meta = {
                    "gaia_source_meta": gs_c_meta,
                    "all_source_astrometry_meta": asa_c_meta,
                    "n_absent_from_gaia_source_covered_by_asa": n_absent_gs,
                }
            except Exception as cdn_c_exc:
                crowd_backend = "esa_dr4_tap_fallback"
                crowd_meta = {"cdn_error": str(cdn_c_exc)}
                crowd_rows = {}
                try:
                    for i_c in range(0, len(all_crowd_ids), 50):
                        ch_c = all_crowd_ids[i_c:i_c + 50]
                        adql_c = (
                            "SELECT asa.source_id, gs.phot_g_mean_flux, gs.phot_bp_mean_flux, "
                            "gs.phot_rp_mean_flux, gs.bp_rp, asa.ipd_frac_odd_win "
                            "FROM gaiadr4.all_source_astrometry AS asa "
                            "LEFT JOIN gaiadr4.gaia_source AS gs ON asa.source_id = gs.source_id "
                            "WHERE asa.source_id IN (" + ", ".join(ch_c) + ")"
                        )
                        for row_c in query_gaia_tap_dicts(adql_c, timeout=timeout, retries=4):
                            crowd_rows[kit.lossless_id(row_c["source_id"])] = row_c
                    if set(crowd_rows.keys()) != set(all_crowd_ids):
                        raise ValueError(f"Incomplete TAP crowding fallback: {len(crowd_rows)}/{len(all_crowd_ids)}")
                except Exception as tap_c_exc:
                    raise RuntimeError(f"CDN ({cdn_c_exc}); TAP ({tap_c_exc})") from tap_c_exc

            sp_rows = [crowd_rows[s] for s in sp_ids]
            ct_rows = [crowd_rows[s] for s in ct_ids]

            def _cstar_dr4(row: Dict[str, Any]) -> Optional[float]:
                gf = kit._finite(row.get("phot_g_mean_flux"))
                bpf = kit._finite(row.get("phot_bp_mean_flux"))
                rpf = kit._finite(row.get("phot_rp_mean_flux"))
                col = kit._finite(row.get("bp_rp"))
                if None in (gf, bpf, rpf, col) or gf <= 0.0:
                    return None
                return kit.gaia_dr4_corrected_excess_factor(gf, bpf, rpf, col)

            def _cstar_edr3_legacy(row: Dict[str, Any]) -> Optional[float]:
                gf = kit._finite(row.get("phot_g_mean_flux"))
                bpf = kit._finite(row.get("phot_bp_mean_flux"))
                rpf = kit._finite(row.get("phot_rp_mean_flux"))
                col = kit._finite(row.get("bp_rp"))
                if None in (gf, bpf, rpf, col) or gf <= 0.0:
                    return None
                c = (bpf + rpf) / gf
                if col < 0.5:
                    f_c = 1.154360 + 0.033772 * col + 0.032277 * col * col
                elif col < 4.0:
                    f_c = 1.162004 + 0.011464 * col + 0.049255 * col * col - 0.005879 * (col ** 3)
                else:
                    f_c = 1.057572 + 0.140537 * col
                return c - f_c

            def _count_odd_strict(rows: Sequence[Dict[str, Any]]) -> int:
                vals = [kit._finite(r.get("ipd_frac_odd_win")) for r in rows]
                if any(v is None or not (0.0 <= v <= 100.0) for v in vals):
                    raise ValueError("Missing or out-of-range ipd_frac_odd_win in crowding cohort")
                return sum(1 for v in vals if v is not None and v > 0.0)

            sp_cs = [v for v in (_cstar_dr4(r) for r in sp_rows) if v is not None]
            ct_cs = [v for v in (_cstar_dr4(r) for r in ct_rows) if v is not None]
            sp_cs_edr3 = [v for v in (_cstar_edr3_legacy(r) for r in sp_rows) if v is not None]
            ct_cs_edr3 = [v for v in (_cstar_edr3_legacy(r) for r in ct_rows) if v is not None]
            sp_gt020 = sum(1 for v in sp_cs if v > 0.20)
            ct_gt020 = sum(1 for v in ct_cs if v > 0.20)
            sp_odd = _count_odd_strict(sp_rows)
            ct_odd = _count_odd_strict(ct_rows)
            mwu_cs = mann_whitney_u_test(sp_cs, ct_cs, alternative="greater")
            mwu_cs_edr3 = mann_whitney_u_test(sp_cs_edr3, ct_cs_edr3, alternative="greater")
            # Job 28: Exact G-magnitude stratified C* MWU on the 41 Regime-3 spikes vs controls (for T02/T03!)
            sp_g_map = {s: g for s, g in zip(sp_ids, r3s["spike_g_mags"])}
            ct_g_map = {s: g for s, g in zip(ct_ids, r3s["ctrl_g_mags"])}
            r3_cstar_by_gbin: Dict[str, Any] = {}
            for gblbl, glo, ghi in (("G_lt_18", -99.0, 18.0), ("G_18_to_19p5", 18.0, 19.5), ("G_ge_19p5", 19.5, 99.0)):
                sp_b = [v for s, r in zip(sp_ids, sp_rows) for v in [_cstar_dr4(r)] if v is not None and sp_g_map.get(s) is not None and (glo <= sp_g_map[s] < ghi)]
                ct_b = [v for s, r in zip(ct_ids, ct_rows) for v in [_cstar_dr4(r)] if v is not None and ct_g_map.get(s) is not None and (glo <= ct_g_map[s] < ghi)]
                r3_cstar_by_gbin[gblbl] = {
                    "n_spikes_finite_cstar": len(sp_b),
                    "n_ctrl_finite_cstar": len(ct_b),
                    "median_cstar_spike_vs_ctrl": [
                        round(statistics.median(sp_b), 5) if sp_b else None,
                        round(statistics.median(ct_b), 5) if ct_b else None,
                    ],
                    "mwu_greater": mann_whitney_u_test(sp_b, ct_b, alternative="greater") if (sp_b and ct_b) else None,
                }
            p_cs_gt020 = fisher_exact_greater_p(sp_gt020, len(sp_cs) - sp_gt020, ct_gt020, len(ct_cs) - ct_gt020)
            p_odd = fisher_exact_greater_p(sp_odd, len(sp_rows) - sp_odd, ct_odd, len(ct_rows) - ct_odd)
            odd_ratio = ((sp_odd / len(sp_rows)) / (ct_odd / len(ct_rows))) if (ct_odd > 0 and sp_rows and ct_rows) else None
            r3_crowding_live = {
                "backend": crowd_backend,
                "archive_receipt": crowd_meta,
                "n_r3_spikes": len(sp_rows),
                "n_ctrl_all": len(ct_rows),
                "n_finite_cstar_spike_vs_ctrl": [len(sp_cs), len(ct_cs)],
                "official_dr4_cstar_median_spike_vs_ctrl": [
                    round(statistics.median(sp_cs), 5) if sp_cs else None,
                    round(statistics.median(ct_cs), 5) if ct_cs else None,
                ],
                "official_dr4_cstar_gt_0p20_spike_vs_ctrl": [sp_gt020, len(sp_cs), ct_gt020, len(ct_cs)],
                "official_dr4_cstar_gt_0p20_fisher_p_greater": p_cs_gt020,
                "official_dr4_cstar_mwu": mwu_cs,
                "official_dr4_cstar_by_g_bin": r3_cstar_by_gbin,
                "legacy_edr3_cstar_median_spike_vs_ctrl": [
                    round(statistics.median(sp_cs_edr3), 5) if sp_cs_edr3 else None,
                    round(statistics.median(ct_cs_edr3), 5) if ct_cs_edr3 else None,
                ],
                "legacy_edr3_cstar_mwu": mwu_cs_edr3,
                "odd_win_gt0_spike_vs_ctrl": [sp_odd, len(sp_rows), ct_odd, len(ct_rows)],
                "odd_win_source_fraction_ratio": round(odd_ratio, 4) if odd_ratio is not None else None,
                "odd_win_fisher_p_greater": p_odd,
                "photpipe_bit12_within_host_case_crossover": {
                    "event_bit12_k": b12_ev_k,
                    "event_bit12_n": b12_ev_n,
                    "non_event_bit12_k": b12_ne_k,
                    "non_event_bit12_n": b12_ne_n,
                    "conditional_mh_or": round(b12_cond_or, 4) if b12_cond_or is not None else None,
                    "within_host_exact_p": b12_ws_p,
                },
            }
            p_cs_v = kit._finite(mwu_cs.get("p_value"))
            checks.extend([
                _make_bool_check("trap1_full_r3_official_dr4_cstar_mwu_lt_1e-8", p_cs_v is not None and p_cs_v < 1.0e-8, p_cs_v),
                _make_bool_check("trap1_full_r3_official_dr4_cstar_gt020_exact", (sp_gt020, len(sp_cs)) == (19, 41), [sp_gt020, len(sp_cs), ct_gt020, len(ct_cs)]),
                _make_bool_check("trap1_full_r3_odd_win_exact_counts", (sp_odd, len(sp_rows), ct_odd, len(ct_rows)) == (3, 41, 345, 14777), r3_crowding_live["odd_win_gt0_spike_vs_ctrl"]),
                _make_bool_check("trap1_full_r3_bit12_crowding_exact", (b12_ev_k, b12_ev_n) == (17, 41), [b12_ev_k, b12_ev_n]),
                _make_rel_check("trap1_full_r3_bit12_exact_p_one", b12_ws_p.get("p_one_sided_greater"), 0.3785537284, 0.005),
                _make_rel_check("trap1_full_r3_bit12_exact_p_two", b12_ws_p.get("p_two_sided"), 0.7571074568, 0.005),
            ])
        except Exception as c_exc:
            crowd_error = True
            r3_crowding_live = {"status": "ERROR", "error": str(c_exc)}
            checks.append(_make_bool_check("trap1_full_r3_crowding_archive_ok", False, str(c_exc)))
    else:
        checks.extend([
            _make_bool_check("trap1_smoke_r1_spike_rate_gt_65pct", recomputed["regime1_xp_only_v1_like"]["frac_sources_with_spike"] >= PARITY_TOLERANCES["trap1_smoke_r1_min_frac"], recomputed["regime1_xp_only_v1_like"]["frac_sources_with_spike"]),
            _make_bool_check("trap1_smoke_r2_flat20_gt_90pct", recomputed["regime2_hw_clean_keep_bit7"]["exact_transit_id"]["frac_flat_lt_0p20"] >= PARITY_TOLERANCES["trap1_smoke_r2_flat20_min_frac"], recomputed["regime2_hw_clean_keep_bit7"]["exact_transit_id"]["frac_flat_lt_0p20"]),
            _make_bool_check("trap1_smoke_r3_spike_rate_lt_5pct", recomputed["regime3_strict_all_dpac_zero"]["frac_sources_with_spike"] <= PARITY_TOLERANCES["trap1_smoke_r3_max_frac"], recomputed["regime3_strict_all_dpac_zero"]["frac_sources_with_spike"]),
            _make_bool_check("trap1_smoke_fisher_r1_vs_r3_lt_1e-6", float(fisher_r1_vs_r3_log["log10_p"]) < -6.0, fisher_r1_vs_r3_log),
        ])
    parity = evaluate_parity_checks(checks)
    status = _reduce_trap_status(parity, had_error=(ok_shards < len(shard_specs) or crowd_error))
    return {
        "status": status,
        "run_scope": (
            "full_public_cohort"
            if max_per_shard == 2500
            else ("custom_noncanonical" if max_per_shard > 2500 else ("medium_subset" if max_per_shard >= 200 else "smoke_subset"))
        ),
        "streaming_backend": "coalesced_range_sparse_memfile_threaded",
        "elapsed_s": round(time.perf_counter() - t0_all_t1, 2),
        "max_per_shard": max_per_shard,
        "shards_ok": ok_shards,
        "shards_total": len(shard_specs),
        "total_streamed_mb_ram": round(total_mb, 2),
        "shard_receipts": shard_receipts,
        "partition_breakdown": partition_breakdown,
        "cross_regime_stats": {
            "fisher_exact_two_sided_p_r1_vs_r3_spike_rate": fisher_r1_vs_r3,
            "fisher_exact_two_sided_r1_vs_r3_log": fisher_r1_vs_r3_log,
            "mwu_r1_vs_r3_spike_amplitude_greater": mwu_amp_r1_vs_r3,
        },
        "r3_crowding_live": r3_crowding_live,
        "i358_live_replay": i358_live_replay,
        "recomputed": recomputed,
        "published_schema_v3": published,
        "deltas": deltas,
        "parity_checks": parity,
    }


def _fetch_tesscut_fits_validated(
    ra_deg: float,
    dec_deg: float,
    size_px: int,
    sector: int,
    expected_cam_ccd: str,
    timeout: float = 60.0,
    retries: int = 3,
) -> Tuple[str, int, Any, Any, Any, Any]:
    """Download, extract (bounded <= 64 MB), and validate MAST TESSCut ZIP/FITS inside the retry loop (F11)."""
    import numpy as np  # type: ignore[import-not-found]
    from astropy.io import fits  # type: ignore[import-not-found]

    qs = urllib.parse.urlencode({
        "ra": f"{ra_deg:.7f}",
        "dec": f"{dec_deg:.7f}",
        "y": size_px,
        "x": size_px,
        "sector": sector,
    })
    url = f"{PUBLIC_ENDPOINTS['mast_tesscut_astrocut']}?{qs}"
    exp_cam, exp_ccd = (int(x) for x in expected_cam_ccd.split("-"))
    last_exc: Optional[Exception] = None
    for attempt in range(retries):
        try:
            blob = _http_get_bytes(url, timeout=timeout, retries=1, max_bytes=64 * 1024 * 1024)
            with zipfile.ZipFile(io.BytesIO(blob)) as zf:
                fits_names = [n for n in zf.namelist() if n.endswith(".fits")]
                if len(fits_names) != 1:
                    raise RuntimeError(f"Expected 1 FITS member in TESSCut ZIP, got {fits_names!r}")
                fname = fits_names[0]
                info = zf.getinfo(fname)
                if info.file_size > 64 * 1024 * 1024:
                    raise ValueError(f"TESSCut FITS member exceeds 64 MB cap: {info.file_size}")
                raw_fits = zf.read(fname)
            with fits.open(io.BytesIO(raw_fits)) as hdul:
                hdr0 = hdul[0].header
                if int(hdr0.get("SECTOR", -1)) != sector:
                    raise ValueError(f"TESSCut SECTOR mismatch: got {hdr0.get('SECTOR')}, expected {sector}")
                if int(hdr0.get("CAMERA", -1)) != exp_cam or int(hdr0.get("CCD", -1)) != exp_ccd:
                    raise ValueError(
                        f"TESSCut CAMERA-CCD mismatch: got {hdr0.get('CAMERA')}-{hdr0.get('CCD')}, expected {expected_cam_ccd}"
                    )
                tab = hdul[1].data
                flux = np.array(tab["FLUX"], dtype=np.float64)
                ferr = np.array(tab["FLUX_ERR"], dtype=np.float64)
                qual = np.array(tab["QUALITY"], dtype=np.int64)
                btjd = np.array(tab["TIME"], dtype=np.float64)
            if flux.ndim != 3 or flux.shape[1:] != (size_px, size_px) or ferr.shape != flux.shape:
                raise ValueError(f"Unexpected TESSCut cube shape {flux.shape} (expected (*, {size_px}, {size_px}))")
            return fname, len(blob), flux, ferr, qual, btjd
        except Exception as exc:
            last_exc = exc
            if attempt + 1 < retries:
                time.sleep(min(4.0, 1.0 * (attempt + 1)))
    if last_exc is None:
        raise RuntimeError("Archive request exhausted retries without capturing an exception")
    raise last_exc


def reproduce_trap2_live(ev: Dict[str, Any], timeout: float = 60.0) -> Dict[str, Any]:
    """Fetch live MAST TESSCut FFI cutouts for S110 (7x7 cubic spline) and S64 (15x15 bleed), fail-closed."""
    deps, err = _require_optional_deps(("numpy", "astropy", "scipy"))
    if err:
        return {"status": "MISSING_OPTIONAL_DEPENDENCY", "error": err}
    np = deps["numpy"]

    p2 = ev["pillars"]["pillar_2_tess_s110_pointing_s64_bleed_column_and_60_90as_wings"]
    pub_s110 = p2["s110_cross_camera_and_reproducible_7x7_recipe_w12"]
    pub_s64 = p2["s64_live_15x15_saturated_bleed_column_closure_w14"]

    out: Dict[str, Any] = {}
    checks: List[Dict[str, Any]] = []
    had_error = False

    # --- S110 Cam 1-4 (3203626624464125696) 17x17 unpadded parent -> central 7x7 + 7x7 boundary sensitivity ---
    t110 = PUBLIC_TARGETS["trap2_s110_cam14"]
    try:
        sz_parent = int(t110["cutout_size"])  # 17
        c_half = int(t110.get("central_eval_size", 7)) // 2  # 3
        p_mid = sz_parent // 2  # 8
        c_lo, c_hi = p_mid - c_half, p_mid + c_half + 1  # 5, 12
        fname, nbytes110, flux17, ferr17, qual, btjd = _fetch_tesscut_fits_validated(
            t110["ra_deg"], t110["dec_deg"], sz_parent, int(t110["sector"]), str(t110["camera_ccd"]), timeout=timeout
        )
        flux7 = flux17[:, c_lo:c_hi, c_lo:c_hi]
        ferr7 = ferr17[:, c_lo:c_hi, c_lo:c_hi]
        yy7, xx7 = np.mgrid[0:7, 0:7]
        border7 = (xx7 == 0) | (xx7 == 6) | (yy7 == 0) | (yy7 == 6)
        yy17, xx17 = np.mgrid[0:sz_parent, 0:sz_parent]
        border17 = (xx17 == 0) | (xx17 == sz_parent - 1) | (yy17 == 0) | (yy17 == sz_parent - 1)
        ap_r1p5 = np.hypot(xx7 - 3.0, yy7 - 3.0) <= 1.5
        dlo, dhi = t110["quiet_btjd_window_d"]

        ev_recomputed: List[Dict[str, Any]] = []
        pub_ev_map = {round(e["btjd"], 4): e for e in pub_s110["events"]}
        for target_btjd in t110["event_btjds"]:
            idxs = np.flatnonzero(np.isfinite(btjd) & (np.abs(btjd - target_btjd) <= 0.00005))
            if len(idxs) != 1:
                raise ValueError(f"Expected 1 S110 cadence near BTJD {target_btjd}, got {len(idxs)}")
            idx = int(idxs[0])
            if int(qual[idx]) != 0:
                raise ValueError(f"Expected QUALITY=0 at S110 idx={idx}, got {int(qual[idx])}")
            qmask7 = (
                (qual == 0)
                & np.all(np.isfinite(flux7), axis=(1, 2))
                & (np.abs(btjd - btjd[idx]) >= dlo)
                & (np.abs(btjd - btjd[idx]) <= dhi)
            )
            qmask17 = (
                (qual == 0)
                & np.all(np.isfinite(flux17), axis=(1, 2))
                & (np.abs(btjd - btjd[idx]) >= dlo)
                & (np.abs(btjd - btjd[idx]) <= dhi)
            )
            quiet_cube7 = flux7[qmask7]
            med_stamp7 = np.nanmedian(quiet_cube7, axis=0)
            tmpl7 = med_stamp7 - float(np.median(med_stamp7[border7]))
            base_ap_flux = float(np.sum(tmpl7[ap_r1p5]))

            ev_stamp7 = flux7[idx]
            er_raw7 = ferr7[idx]
            er_med7 = float(np.nanmedian(er_raw7[np.isfinite(er_raw7) & (er_raw7 > 0)]))
            er_stamp7 = np.where(np.isfinite(er_raw7) & (er_raw7 > 0), er_raw7, er_med7)

            # Primary v1.2.8 zero-padding-free 17x17 parent evaluated on central 7x7 [5:12, 5:12] (T2-02!)
            quiet_cube17 = flux17[qmask17]
            med_stamp17 = np.nanmedian(quiet_cube17, axis=0)
            tmpl17 = med_stamp17 - float(np.median(med_stamp17[border17]))
            ev_stamp17 = flux17[idx]
            er_raw17 = ferr17[idx]
            er_med17 = float(np.nanmedian(er_raw17[np.isfinite(er_raw17) & (er_raw17 > 0)]))
            er_stamp17 = np.where(np.isfinite(er_raw17) & (er_raw17 > 0), er_raw17, er_med17)
            fit_unpadded_17 = fit_tess_7x7_cubic_shift(
                ev_stamp17.tolist(),
                tmpl17.tolist(),
                er_stamp17.tolist(),
                search_radius_px=3.0,
                coarse_step_px=0.25,
                fine_step_px=0.05,
                boundary_mode="constant",
                eval_slice=(c_lo, c_hi, c_lo, c_hi),
            )
            fit_unpadded_17_nearest = fit_tess_7x7_cubic_shift(
                ev_stamp17.tolist(),
                tmpl17.tolist(),
                er_stamp17.tolist(),
                search_radius_px=3.0,
                coarse_step_px=0.25,
                fine_step_px=0.05,
                boundary_mode="nearest",
                eval_slice=(c_lo, c_hi, c_lo, c_hi),
            )

            # Historical 7x7 boundary-padding sensitivity (same central 7x7 crop)
            fit_cubic = fit_tess_7x7_cubic_shift(
                ev_stamp7.tolist(),
                tmpl7.tolist(),
                er_stamp7.tolist(),
                search_radius_px=3.0,
                coarse_step_px=0.25,
                fine_step_px=0.05,
                boundary_mode="constant",
            )
            fit_cubic_nearest = fit_tess_7x7_cubic_shift(
                ev_stamp7.tolist(),
                tmpl7.tolist(),
                er_stamp7.tolist(),
                search_radius_px=3.0,
                coarse_step_px=0.25,
                fine_step_px=0.05,
                boundary_mode="nearest",
            )
            ev_bg_med = float(np.median(ev_stamp7[border7]))
            rel_ap_flux = float(np.sum((ev_stamp7 - ev_bg_med)[ap_r1p5]) / base_ap_flux) if base_ap_flux > 0 else None
            pe = pub_ev_map.get(round(float(target_btjd), 4))
            if pe is None:
                raise ValueError(f"Missing published S110 reference for BTJD {target_btjd}")
            exp_amp = S110_PUBLIC_AMPLITUDES[target_btjd]
            ev_recomputed.append({
                "cadence_index": idx,
                "btjd": round(float(btjd[idx]), 6),
                "quality_flag": int(qual[idx]),
                "n_quiet_baseline_cadences": int(quiet_cube7.shape[0]),
                "n_quiet_baseline_cadences_17x17": int(quiet_cube17.shape[0]),
                "raw_relative_flux_r1p5": round(rel_ap_flux, 4) if rel_ap_flux is not None else None,
                "recomputed_unpadded_17x17_central_7x7": fit_unpadded_17,
                "recomputed_unpadded_17x17_central_7x7_nearest": fit_unpadded_17_nearest,
                "recomputed_cubic_7x7": fit_cubic,
                "recomputed_cubic_7x7_nearest_sensitivity": fit_cubic_nearest,
                "phenomenological_fit_note": (
                    f"Formally rejected by pixel errors (unpadded 17x17->7x7 chi2/dof_43="
                    f"{fit_unpadded_17['model_shift_and_amplitude']['chi2_per_dof_full']:.2f}; "
                    f"historical 7x7 chi2/dof_43={fit_cubic['model_shift_and_amplitude']['chi2_per_dof_full']:.2f}); "
                    "identifies pointing-shift morphology without modeling pixel residuals to the noise floor."
                ),
                "published_schema_v3": {
                    "n_quiet_baseline_cadences": pe["n_quiet_baseline_cadences"],
                    "attenuation_chi2_Q": pe["model_attenuation_only"]["chi2_Q"],
                    "shift_amp_chi2_Q": pe["model_shift_and_amplitude"]["chi2_Q"],
                    "recovered_amplitude_scale": exp_amp,
                    "fitted_shift_dx_dy_px": pe["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"],
                },
                "deltas": {
                    "delta_attenuation_chi2_Q": round(
                        fit_cubic["model_attenuation_only"]["chi2_Q"] - pe["model_attenuation_only"]["chi2_Q"], 2
                    ),
                    "delta_shift_amp_chi2_Q": round(
                        fit_cubic["model_shift_and_amplitude"]["chi2_Q"] - pe["model_shift_and_amplitude"]["chi2_Q"], 2
                    ),
                    "delta_amplitude_scale": round(
                        fit_cubic["model_shift_and_amplitude"]["recovered_amplitude_scale"] - exp_amp, 4
                    ),
                    "delta_shift_dx_px": round(
                        fit_cubic["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][0]
                        - pe["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][0], 4
                    ),
                    "delta_shift_dy_px": round(
                        fit_cubic["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][1]
                        - pe["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][1], 4
                    ),
                },
            })
            tag = f"s110_idx{idx}"
            sa17 = fit_unpadded_17["support_audit"]
            exp17 = S110_UNPADDED17_EXPECTATIONS[target_btjd]
            c2_att_17 = float(fit_unpadded_17["model_attenuation_only"]["chi2_Q"])
            c2_sh1_17 = float(fit_unpadded_17["model_pure_shift_unit_amplitude"]["chi2_Q"])
            c2_shA_17 = float(fit_unpadded_17["model_shift_and_amplitude"]["chi2_Q"])
            c2_near_17 = float(fit_unpadded_17_nearest["model_shift_and_amplitude"]["chi2_Q"])
            nested_mono_17 = (c2_shA_17 <= c2_sh1_17 + 1e-6) and (c2_sh1_17 <= c2_att_17 + 1e-6)
            checks.extend([
                _make_bool_check(f"{tag}_17x17_central_7x7_zero_oob_stencils", bool(sa17["full_cubic_stencil_in_bounds"]) and sa17["n_eval_pixels"] == 49, sa17),
                _make_bool_check(f"{tag}_17x17_nested_objective_monotone", nested_mono_17, [round(c2_att_17, 2), round(c2_sh1_17, 2), round(c2_shA_17, 2)]),
                _make_abs_check(f"{tag}_17x17_rms_red_pct", fit_unpadded_17["rms_reduction_vs_attenuation_pct"], exp17["rms_reduction_pct"], 0.25),
                _make_bool_check(f"{tag}_n_quiet_exact", int(quiet_cube17.shape[0]) == exp17["n_quiet"], int(quiet_cube17.shape[0])),
                _make_rel_check(f"{tag}_att_chi2_Q", c2_att_17, exp17["att_chi2_Q"], PARITY_TOLERANCES["trap2_s110_att_chi2_rel"]),
                _make_rel_check(f"{tag}_shift_only_chi2_Q", c2_sh1_17, exp17["shift_only_chi2_Q"], PARITY_TOLERANCES["trap2_s110_shift_chi2_rel"]),
                _make_rel_check(f"{tag}_shift_amp_chi2_Q", c2_shA_17, exp17["shift_amp_chi2_Q"], PARITY_TOLERANCES["trap2_s110_shift_chi2_rel"]),
                _make_rel_check(f"{tag}_nearest_chi2_Q", c2_near_17, exp17["nearest_chi2_Q"], PARITY_TOLERANCES["trap2_s110_shift_chi2_rel"]),
                _make_abs_check(f"{tag}_amplitude_scale", fit_unpadded_17["model_shift_and_amplitude"]["recovered_amplitude_scale"], exp17["amplitude_scale"], 0.0005),
                _make_abs_check(f"{tag}_shift_dx_px", fit_unpadded_17["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][0], exp17["shift_dx_px"], PARITY_TOLERANCES["trap2_s110_shift_px_abs"]),
                _make_abs_check(f"{tag}_shift_dy_px", fit_unpadded_17["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][1], exp17["shift_dy_px"], PARITY_TOLERANCES["trap2_s110_shift_px_abs"]),
                _make_abs_check(f"{tag}_padded7_sensitivity_amp", fit_cubic["model_shift_and_amplitude"]["recovered_amplitude_scale"], exp_amp, 0.0005),
            ])
        if len(ev_recomputed) != 2:
            raise ValueError(f"Expected 2 S110 events, got {len(ev_recomputed)}")
        out["s110_cam14_3203626624464125696"] = {
            "status": "OK",
            "fits_member": fname,
            "downloaded_mb_ram": round(nbytes110 / 1.0e6, 2),
            "events": ev_recomputed,
        }
    except Exception as exc:
        had_error = True
        out["s110_cam14_3203626624464125696"] = {"status": "ERROR", "error": str(exc)}

    # --- S64 Cam 3-1 (5233834472477656960) 15x15 cutout ---
    t64 = PUBLIC_TARGETS["trap2_s64_cam31"]
    try:
        fname64, nbytes64, flux, _ferr64, qual, btjd = _fetch_tesscut_fits_validated(
            t64["ra_deg"], t64["dec_deg"], int(t64["cutout_size"]), int(t64["sector"]), str(t64["camera_ccd"]), timeout=timeout
        )
        i64_arr = np.flatnonzero(np.isfinite(btjd) & (np.abs(btjd - t64["event_btjd"]) <= 0.0005))
        if len(i64_arr) != 1 or int(i64_arr[0]) <= 0:
            raise ValueError(f"Expected unique S64 cadence > 0 near BTJD {t64['event_btjd']}, got {i64_arr.tolist()}")
        i64 = int(i64_arr[0])
        if int(qual[i64]) != 0 or int(qual[i64 - 1]) != 0:
            raise ValueError(f"Expected QUALITY=0 at S64 cadences {i64-1},{i64}; got {int(qual[i64-1])},{int(qual[i64])}")
        dt_prev_d = float(btjd[i64] - btjd[i64 - 1])
        if not (0.0018 <= dt_prev_d <= 0.0028):
            raise ValueError(f"Unexpected S64 adjacent cadence spacing dt={dt_prev_d:.6f} d (expected ~0.002315 d)")
        bleed = analyze_tess_s64_bleed_cutout(
            flux[i64].tolist(), flux[i64 - 1].tolist(), target_xy=t64["target_wcs_xy"]
        )
        pub_peak = pub_s64["physical_detector_culprit_in_live_15x15_cutout"]["peak_saturated_bleed_flux_e_per_s_px"]
        pub_3x3_prev_pct = float(
            pub_s110.get("v126_s110_solver_reconciliation_and_rms", {})
            .get("solver_matrix_4modes", {})
            .get("s64", {})
            .get("baselines", {})
            .get("prev_only_dt_m1", {})
            .get("diff_pct", 0.13874)
        )
        mid_stamp = 0.5 * (flux[i64 - 1] + flux[i64 + 1]) if (i64 + 1 < flux.shape[0] and int(qual[i64 + 1]) == 0) else None
        mid_3x3_diff_pct: Optional[float] = None
        if mid_stamp is not None:
            raw_ev_c = float(np.sum(flux[i64, 6:9, 6:9]))
            raw_mid_c = float(np.sum(mid_stamp[6:9, 6:9]))
            if raw_mid_c > 0.0:
                mid_3x3_diff_pct = round(100.0 * (raw_ev_c / raw_mid_c - 1.0), 5)
        out["s64_cam31_5233834472477656960"] = {
            "status": "OK",
            "fits_member": fname64,
            "downloaded_mb_ram": round(nbytes64 / 1.0e6, 2),
            "cadence_index": i64,
            "btjd": round(float(btjd[i64]), 6),
            "prev_cadence_dt_days": round(dt_prev_d, 6),
            "quality_flag": int(qual[i64]),
            "adjacent_3x3_midpoint_diff_pct": mid_3x3_diff_pct,
            "recomputed": bleed,
            "published_schema_v3": {
                "peak_saturated_bleed_flux_e_per_s_px": pub_peak,
                "adjacent_cadence_3x3_raw_diff_prev_only_pct": pub_3x3_prev_pct,
            },
            "deltas": {
                "delta_bleed_peak_pct": round(100.0 * (bleed["bleed_peak_e_per_s_px"] - pub_peak) / pub_peak, 3),
                "delta_adjacent_3x3_raw_diff_prev_only_pct": round(bleed["adjacent_3x3_raw_diff_pct"] - pub_3x3_prev_pct, 5),
            },
        }
        checks.extend([
            _make_bool_check("s64_bleed_column_culprit_confirmed", bleed["bleed_column_culprit_confirmed"], bleed["bleed_peak_xy_px"]),
            _make_bool_check(
                "s64_bleed_unclipped_component_geometry_valid",
                (
                    (bleed["bleed_peak_xy_px"] in bleed["peak_connected_component_pixels_xy"])
                    and int(bleed["peak_connected_component_size_px"]) <= int(bleed["peak_connected_component_bbox_capacity_px"])
                    and int(bleed["peak_connected_component_consecutive_rows"]) >= 5
                    and int(bleed["peak_component_target_3x3_overlap_count"]) == 0
                ),
                {
                    "area_px": bleed["peak_connected_component_size_px"],
                    "bbox_capacity": bleed["peak_connected_component_bbox_capacity_px"],
                    "consecutive_rows": bleed["peak_connected_component_consecutive_rows"],
                    "cols_3_4_5": bleed["peak_component_in_cols_3_4_5_count"],
                    "cols_4_5": bleed["peak_component_in_cols_4_5_count"],
                    "target_3x3_overlap": bleed["peak_component_target_3x3_overlap_count"],
                },
            ),
            _make_bool_check("s64_n_pixels_gt_2000_exact_61", bleed["n_pixels_gt_2000_e_per_s"] == 61, bleed["n_pixels_gt_2000_e_per_s"]),
            _make_rel_check("s64_bleed_peak_e_per_s_px", bleed["bleed_peak_e_per_s_px"], pub_peak, PARITY_TOLERANCES["trap2_s64_bleed_peak_rel"]),
            _make_abs_check("s64_raw_3x3_diff_pct", bleed["adjacent_3x3_raw_diff_pct"], pub_3x3_prev_pct, PARITY_TOLERANCES["trap2_s64_raw_3x3_diff_pct_abs"]),
            _make_abs_check("s64_tip_y9_x5_diff_prev_eps", bleed["tip_y9_x5_diff_prev_e_per_s"], 7507.85, 0.5),
            _make_abs_check("s64_min_diff_prev_eps", bleed["min_diff_prev_e_per_s_px"], -5978.26, 0.5),
            _make_abs_check("s64_raw_3x3_midpoint_diff_pct", mid_3x3_diff_pct, 0.0163, 0.002),
            _make_bool_check(
                "s64_peak_connected_36px_exact",
                (
                    int(bleed["peak_connected_component_size_px"]) == 36
                    and int(bleed["peak_component_in_cols_3_4_5_count"]) == 27
                    and int(bleed["peak_component_in_cols_4_5_count"]) == 21
                    and int(bleed["peak_component_target_3x3_overlap_count"]) == 0
                ),
                {
                    "size": bleed["peak_connected_component_size_px"],
                    "x3_5": bleed["peak_component_in_cols_3_4_5_count"],
                    "x4_5": bleed["peak_component_in_cols_4_5_count"],
                    "overlap": bleed["peak_component_target_3x3_overlap_count"],
                },
            ),
        ])
    except Exception as exc:
        had_error = True
        out["s64_cam31_5233834472477656960"] = {"status": "ERROR", "error": str(exc)}

    parity = evaluate_parity_checks(checks)
    out["parity_checks"] = parity
    out["status"] = _reduce_trap_status(parity, had_error=had_error)
    return out


def _select_public_nss_ids(ev: Dict[str, Any], nss_limit: Optional[int], all_public: bool) -> Tuple[List[str], Dict[str, Any]]:
    p3 = ev["pillars"]["pillar_3_gaia_dr4_asymmetric_silent_zero_ipd_nss_trap"]
    p4 = ev["pillars"]["pillar_4_gaia_dr4_rvs_joint_bit20_valid_and_bit54_scaling"]
    acct = p3["exact_cohort_selection_and_provenance_w10"]["public_source_id_accounting"]
    all_pub_657 = [kit.lossless_id(x) for x in acct["public_source_ids_689_subset"]]
    pub_set = set(all_pub_657)

    priority: List[str] = []
    for row in p4["live_joint_bit20_and_rv_validity_flag_audit_w7"]["v1_table7_5_stars_forensic_erratum_audit"]:
        sid = kit.lossless_id(row["source_id"])
        if sid in pub_set and sid not in priority:
            priority.append(sid)
    for row in p3["table5_public_recovery_examples"]:
        sid = kit.lossless_id(row["source_id"])
        if sid in pub_set and sid not in priority:
            priority.append(sid)
    for sid_raw in p3["trap3_corrected_recovery_counts"]["finite_gs_ruwe_with_asa_fmp_gt_0_public_ids"]:
        sid = kit.lossless_id(sid_raw)
        if sid in pub_set and sid not in priority:
            priority.append(sid)

    val_blk = p4.get("gaia_dr4_bit20_empirical_and_external_validation")
    if isinstance(val_blk, dict):
        for ex_r in val_blk.get("test_a_paired_loo_keplerian_and_purity", {}).get("before_vs_after_masking_bit20", {}).get("top_5_public_rms_reduction_examples", [])[:3]:
            sid = kit.lossless_id(ex_r["source_id"])
            if sid in pub_set and sid not in priority:
                priority.append(sid)
        for sid_raw in val_blk.get("test_b_external_spectrograph_ruler", {}).get("public_paired_flagship_ids", [])[:5]:
            sid = kit.lossless_id(sid_raw)
            if sid in pub_set and sid not in priority:
                priority.append(sid)

    ordered = priority + [sid for sid in all_pub_657 if sid not in set(priority)]
    is_full = bool(all_public or nss_limit is None or nss_limit >= len(ordered))
    chosen = ordered if is_full else ordered[: max(len(priority), nss_limit)]

    disclaimer = {
        "run_scope": "full_public_cohort" if is_full else "smoke_subset",
        "n_total_cohort_in_paper": acct["n_total_cohort"],
        "n_public_released_ids": acct["n_public_emitted_ids_689"],
        "n_withheld_active_followup_targets": acct["n_redacted_active_followup_ids"],
        "public_release_fraction": round(acct["n_public_emitted_ids_689"] / acct["n_total_cohort"], 5),
        "n_queried_this_run": len(chosen),
        "withheld_disclaimer": (
            "32 active follow-up targets are intentionally excluded from the public manifest "
            "(657/689 = 95.36% open IDs released; zero overlap with withheld follow-up targets)."
        ),
    }
    return chosen, disclaimer


def reproduce_trap3_live(
    ev: Dict[str, Any],
    nss_limit: Optional[int] = 100,
    all_public: bool = False,
    timeout: float = 45.0,
) -> Dict[str, Any]:
    """Query live ESA Gaia DR4 TAP (with per-chunk ESA CDN Parquet fallback) on public NSS IDs, fail-closed."""
    p3 = ev["pillars"]["pillar_3_gaia_dr4_asymmetric_silent_zero_ipd_nss_trap"]
    pub_rec = p3["trap3_corrected_recovery_counts"]
    sids, disclaimer = _select_public_nss_ids(ev, nss_limit=nss_limit, all_public=all_public)

    rows_all: List[Dict[str, Any]] = []
    source_backend = "esa_dr4_tap"
    cdn_meta: Optional[Dict[str, Any]] = None
    batch_size = 50
    missed_sids: List[str] = []
    tap_errors: List[str] = []
    for i in range(0, len(sids), batch_size):
        chunk = sids[i:i + batch_size]
        id_csv = ", ".join(chunk)
        adql = (
            "SELECT gs.source_id, gs.ruwe AS gs_ruwe, gs.ipd_frac_multi_peak AS gs_fmp, "
            "gs.ipd_gof_harmonic_amplitude AS gs_harm, gs.astrometry_origin, "
            "asa.source_id AS asa_source_id, "
            "asa.ruwe AS asa_ruwe, asa.ipd_frac_multi_peak AS asa_fmp, "
            "asa.ipd_gof_harmonic_amplitude AS asa_harm "
            "FROM gaiadr4.gaia_source AS gs "
            "LEFT JOIN gaiadr4.all_source_astrometry AS asa ON gs.source_id = asa.source_id "
            f"WHERE gs.source_id IN ({id_csv})"
        )
        try:
            batch = query_gaia_tap_dicts(adql, timeout=timeout, retries=5)
            got_ids = {kit.lossless_id(r["source_id"]) for r in batch}
            if (
                len(batch) != len(chunk)
                or got_ids != set(chunk)
                or any(
                    r.get("asa_source_id") in (None, "")
                    or kit.lossless_id(r["asa_source_id"]) != kit.lossless_id(r["source_id"])
                    for r in batch
                )
            ):
                raise ValueError(f"Incomplete or mismatched TAP ASA join in chunk of {len(chunk)}")
            rows_all.extend(batch)
        except Exception as tap_exc:
            missed_sids.extend(chunk)
            tap_errors.append(str(tap_exc))
        if i + batch_size < len(sids):
            time.sleep(0.5)

    if missed_sids:
        _, dep_err = _require_optional_deps(("pyarrow",))
        if dep_err:
            return {"status": "ERROR", "cohort_accounting": disclaimer, "error": f"TAP failed on {len(missed_sids)} IDs ({tap_errors[0]}); {dep_err}"}
        try:
            source_backend = f"esa_dr4_tap+cdn_fallback (tap_rows={len(rows_all)}, cdn_fallback_ids={len(missed_sids)})"
            gs_map, m_gs = _stream_esa_cdn_parquet_for_ids(
                PUBLIC_ENDPOINTS["gaia_dr4_cdn_gaia_source_base"],
                missed_sids,
                ("source_id", "ruwe", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "astrometry_origin"),
                timeout=timeout,
            )
            asa_map, m_asa = _stream_esa_cdn_parquet_for_ids(
                PUBLIC_ENDPOINTS["gaia_dr4_cdn_all_source_astrometry_base"],
                missed_sids,
                ("source_id", "ruwe", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude"),
                timeout=timeout,
            )
            cdn_meta = {"gaia_source": m_gs, "all_source_astrometry": m_asa}
            for sid in missed_sids:
                glist = gs_map.get(sid) or []
                alist = asa_map.get(sid) or []
                if len(glist) != 1 or len(alist) != 1:
                    raise ValueError(f"Non-unique CDN Trap 3 join for {sid}: gs={len(glist)}, asa={len(alist)}")
                gr = glist[0]
                ar = alist[0]
                if kit.lossless_id(gr["source_id"]) != sid or kit.lossless_id(ar["source_id"]) != sid:
                    raise ValueError(f"CDN source_id mismatch on Trap 3 join for {sid}")
                rows_all.append({
                    "source_id": sid,
                    "asa_source_id": sid,
                    "gs_ruwe": gr.get("ruwe"),
                    "gs_fmp": gr.get("ipd_frac_multi_peak"),
                    "gs_harm": gr.get("ipd_gof_harmonic_amplitude"),
                    "astrometry_origin": gr.get("astrometry_origin"),
                    "asa_ruwe": ar.get("ruwe"),
                    "asa_fmp": ar.get("ipd_frac_multi_peak"),
                    "asa_harm": ar.get("ipd_gof_harmonic_amplitude"),
                })
        except Exception as cdn_exc:
            return {"status": "ERROR", "cohort_accounting": disclaimer, "error": f"TAP ({tap_errors[0]}); CDN ({cdn_exc})"}

    # Strict lossless deduplication guard (reject duplicates or missing IDs)
    dedup: Dict[str, Dict[str, Any]] = {}
    for r in rows_all:
        sid_k = kit.lossless_id(r["source_id"])
        if sid_k in dedup:
            return {"status": "ERROR", "cohort_accounting": disclaimer, "error": f"Duplicate joined source_id={sid_k}"}
        dedup[sid_k] = r
    if set(dedup.keys()) != set(sids):
        return {
            "status": "ERROR",
            "cohort_accounting": disclaimer,
            "error": f"Joined Trap 3 cohort mismatch: got {len(dedup)}/{len(sids)}",
        }

    n_all = n_null_ruwe = n_fin_ruwe = 0
    all_fmp = all_h20 = all_h25 = all_union = 0
    null_fmp = null_h20 = null_h25 = null_union = 0
    fin_fmp = fin_h20 = 0
    silent_zero_caught = 0
    n_asa_fmp_null = 0
    n_asa_harm_null = 0
    fmp_3x3_all: Dict[str, int] = {}
    fmp_3x3_null_ruwe: Dict[str, int] = {}
    harm_3x3_all: Dict[str, int] = {}
    fmp_thresh_counts: Dict[str, Dict[str, int]] = {
        f"fmp_gt_{thr}": {"asa_post_join": 0, "gs_pre_join": 0, "incremental_recovered": 0}
        for thr in (0, 2, 5, 10)
    }
    erratum_finite_found: List[str] = []

    def _cls_fmp(val: Any) -> str:
        fv = kit._finite(val)
        if fv is None:
            return "NULL"
        return "0" if fv == 0.0 else "GT_0"

    def _cls_harm(val: Any) -> str:
        fv = kit._finite(val)
        if fv is None:
            return "NULL"
        return "GE_0p20" if fv >= 0.20 else "LT_0p20"

    for sid, r in dedup.items():
        gs_row = {
            "source_id": sid,
            "ruwe": r.get("gs_ruwe"),
            "ipd_frac_multi_peak": r.get("gs_fmp"),
            "ipd_gof_harmonic_amplitude": r.get("gs_harm"),
            "astrometry_origin": r.get("astrometry_origin") or "",
        }
        asa_row = {
            "source_id": sid,
            "ruwe": r.get("asa_ruwe"),
            "ipd_frac_multi_peak": r.get("asa_fmp"),
            "ipd_gof_harmonic_amplitude": r.get("asa_harm"),
        }
        v = kit.vet_gaia_nss_ipd_asa_join(sid, gs_row, asa_row)
        n_all += 1
        gs_ruwe_f = kit._finite(gs_row["ruwe"])
        gs_fmp_f = kit._finite(gs_row["ipd_frac_multi_peak"])
        asa_fmp_f = kit._finite(asa_row["ipd_frac_multi_peak"])
        asa_harm_f = kit._finite(asa_row["ipd_gof_harmonic_amplitude"])
        for thr in (0, 2, 5, 10):
            a_ok = (asa_fmp_f is not None) and (asa_fmp_f > thr)
            g_ok = (gs_fmp_f is not None) and (gs_fmp_f > thr)
            tk_f = f"fmp_gt_{thr}"
            if a_ok:
                fmp_thresh_counts[tk_f]["asa_post_join"] += 1
            if g_ok:
                fmp_thresh_counts[tk_f]["gs_pre_join"] += 1
            if a_ok and (not g_ok):
                fmp_thresh_counts[tk_f]["incremental_recovered"] += 1
        if asa_fmp_f is None:
            n_asa_fmp_null += 1
        if asa_harm_f is None:
            n_asa_harm_null += 1
        kf = f"gs:{_cls_fmp(gs_row['ipd_frac_multi_peak'])}__asa:{_cls_fmp(asa_row['ipd_frac_multi_peak'])}"
        kh = f"gs:{_cls_harm(gs_row['ipd_gof_harmonic_amplitude'])}__asa:{_cls_harm(asa_row['ipd_gof_harmonic_amplitude'])}"
        fmp_3x3_all[kf] = fmp_3x3_all.get(kf, 0) + 1
        harm_3x3_all[kh] = harm_3x3_all.get(kh, 0) + 1
        has_fmp = (asa_fmp_f is not None) and (asa_fmp_f > 0.0)
        has_h20 = (asa_harm_f is not None) and (asa_harm_f >= 0.20)
        has_h25 = (asa_harm_f is not None) and (asa_harm_f >= 0.25)
        has_u = has_fmp or has_h20
        if v.get("silent_zero_trap_caught"):
            silent_zero_caught += 1
        if has_fmp:
            all_fmp += 1
        if has_h20:
            all_h20 += 1
        if has_h25:
            all_h25 += 1
        if has_u:
            all_union += 1
        if gs_ruwe_f is None:
            n_null_ruwe += 1
            fmp_3x3_null_ruwe[kf] = fmp_3x3_null_ruwe.get(kf, 0) + 1
            if has_fmp:
                null_fmp += 1
            if has_h20:
                null_h20 += 1
            if has_h25:
                null_h25 += 1
            if has_u:
                null_union += 1
        else:
            n_fin_ruwe += 1
            if has_fmp:
                fin_fmp += 1
                erratum_finite_found.append(sid)
            if has_h20:
                fin_h20 += 1

    f_all_fmp = (all_fmp / n_all) if n_all > 0 else 0.0
    f_all_u = (all_union / n_all) if n_all > 0 else 0.0
    f_null_fmp = (null_fmp / n_null_ruwe) if n_null_ruwe > 0 else 0.0
    f_null_u = (null_union / n_null_ruwe) if n_null_ruwe > 0 else 0.0

    erratum_ok = set(pub_rec["finite_gs_ruwe_with_asa_fmp_gt_0_public_ids"]).issubset(set(erratum_finite_found))
    checks: List[Dict[str, Any]] = [
        _make_bool_check("trap3_all_queried_ids_joined", n_all == len(sids), f"{n_all}/{len(sids)}"),
        _make_bool_check("trap3_zero_asa_null_diagnostics", n_asa_fmp_null == 0 and n_asa_harm_null == 0, [n_asa_fmp_null, n_asa_harm_null]),
        _make_bool_check("trap3_all_3_erratum_finite_ruwe_ids_verified", erratum_ok, sorted(erratum_finite_found)),
        _make_bool_check("trap3_silent_zero_caught_gt_0", silent_zero_caught > 0, silent_zero_caught),
    ]
    if disclaimer["run_scope"] == "full_public_cohort":
        checks.extend([
            _make_bool_check("trap3_public_657_fmp_gt_0", (all_fmp, n_all) == (35, 657), [all_fmp, n_all]),
            _make_bool_check("trap3_public_647_null_ruwe_fmp_gt_0", (null_fmp, n_null_ruwe) == (32, 647), [null_fmp, n_null_ruwe]),
            _make_bool_check("trap3_public_657_union", (all_union, n_all) == (156, 657), [all_union, n_all]),
            _make_bool_check("trap3_public_10_finite_ruwe_fmp_gt_0", (fin_fmp, n_fin_ruwe) == (3, 10), [fin_fmp, n_fin_ruwe]),
            _make_bool_check("trap3_public_silent_zero_caught_32", silent_zero_caught == 32, silent_zero_caught),
            _make_bool_check(
                "trap3_public_3x3_fmp_matrix_exact",
                fmp_3x3_all == {"gs:0__asa:0": 622, "gs:0__asa:GT_0": 32, "gs:GT_0__asa:GT_0": 3},
                dict(sorted(fmp_3x3_all.items())),
            ),
            _make_bool_check(
                "trap3_public_3x3_harm_matrix_exact",
                harm_3x3_all == {"gs:GE_0p20__asa:GE_0p20": 7, "gs:LT_0p20__asa:LT_0p20": 3, "gs:NULL__asa:GE_0p20": 133, "gs:NULL__asa:LT_0p20": 514},
                dict(sorted(harm_3x3_all.items())),
            ),
        ])
    parity = evaluate_parity_checks(checks)

    recomputed = {
        "n_joined_rows": n_all,
        "silent_zero_trap_caught_count": silent_zero_caught,
        "n_asa_fmp_null": n_asa_fmp_null,
        "n_asa_harm_null": n_asa_harm_null,
        "fmp_3x3_transition_matrix_all": dict(sorted(fmp_3x3_all.items())),
        "fmp_3x3_transition_matrix_null_ruwe": dict(sorted(fmp_3x3_null_ruwe.items())),
        "harm_3x3_transition_matrix_all": dict(sorted(harm_3x3_all.items())),
        "fmp_thresholds_post_vs_pre": fmp_thresh_counts,
        "all_queried": {
            "n": n_all,
            "asa_fmp_gt_0": all_fmp,
            "frac_fmp_gt_0": round(f_all_fmp, 5),
            "ci95_fmp_gt_0": clopper_pearson_ci95(all_fmp, n_all),
            "asa_harm_ge_0p20": all_h20,
            "asa_harm_ge_0p25": all_h25,
            "union_fmp_or_harm20": all_union,
            "frac_union": round(f_all_u, 5),
            "ci95_union": clopper_pearson_ci95(all_union, n_all),
        },
        "null_gs_ruwe_subset": {
            "n": n_null_ruwe,
            "asa_fmp_gt_0": null_fmp,
            "frac_fmp_gt_0": round(f_null_fmp, 5),
            "ci95_fmp_gt_0": clopper_pearson_ci95(null_fmp, n_null_ruwe),
            "asa_harm_ge_0p20": null_h20,
            "asa_harm_ge_0p25": null_h25,
            "union_fmp_or_harm20": null_union,
            "frac_union": round(f_null_u, 5),
            "ci95_union": clopper_pearson_ci95(null_union, n_null_ruwe),
        },
        "finite_gs_ruwe_subset": {
            "n": n_fin_ruwe,
            "asa_fmp_gt_0": fin_fmp,
            "asa_harm_ge_0p20": fin_h20,
            "finite_gs_ruwe_with_asa_fmp_gt_0_ids": sorted(erratum_finite_found),
        },
    }
    published = {
        "all_689_orbits_frac_fmp_gt_0": pub_rec["all_689_orbits"]["frac_fmp_gt_0"],
        "all_689_orbits_frac_union": pub_rec["all_689_orbits"]["frac_union"],
        "null_gs_ruwe_678_frac_fmp_gt_0": pub_rec["null_gs_ruwe_678_subset"]["frac_fmp_gt_0"],
        "null_gs_ruwe_678_frac_union": pub_rec["null_gs_ruwe_678_subset"]["frac_union"],
        "finite_gs_ruwe_with_asa_fmp_gt_0_public_ids": sorted(pub_rec["finite_gs_ruwe_with_asa_fmp_gt_0_public_ids"]),
    }
    deltas = {
        "delta_public_657_frac_fmp_gt_0": round(f_all_fmp - (35.0 / 657.0), 5) if disclaimer["run_scope"] == "full_public_cohort" else None,
        "delta_public_657_frac_union": round(f_all_u - (156.0 / 657.0), 5) if disclaimer["run_scope"] == "full_public_cohort" else None,
        "delta_public_647_null_ruwe_frac_fmp_gt_0": round(f_null_fmp - (32.0 / 647.0), 5) if disclaimer["run_scope"] == "full_public_cohort" else None,
        "historical_689_delta_all_frac_fmp_gt_0": round(f_all_fmp - pub_rec["all_689_orbits"]["frac_fmp_gt_0"], 5),
        "historical_689_delta_all_frac_union": round(f_all_u - pub_rec["all_689_orbits"]["frac_union"], 5),
        "all_3_erratum_finite_ruwe_ids_verified": erratum_ok,
    }
    return {
        "status": "OK" if parity["all_passed"] else "FAILED_PARITY",
        "backend": source_backend,
        "cdn_streaming": cdn_meta,
        "cohort_accounting": disclaimer,
        "recomputed": recomputed,
        "published_schema_v3": published,
        "deltas": deltas,
        "parity_checks": parity,
    }


_TI_COLS = ("a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes")
_NSS_ORBIT_COLUMNS = (
    "source_id",
    "solution_type",
    "ra",
    "dec",
    "parallax",
    "period",
    "eccentricity",
    "t_periastron",
    "semi_major_axis",
    "a_thiele_innes",
    "b_thiele_innes",
    "f_thiele_innes",
    "g_thiele_innes",
    "semi_amplitude_primary",
)


def _normalize_orbit(row: Dict[str, Any], gs: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """
    Construct a lossless normalized Gaia DR4 Orbital solution from either ESA TAP or ESA CDN
    NssTwoBodyOrbit Parquet, supporting BOTH Campbell semi_major_axis (mas) and Thiele-Innes
    (a/b/f/g_thiele_innes) parameterizations (preserving fm_ast_msun losslessly!).
    """
    sid = kit.lossless_id(row["source_id"])
    tags = {
        str(row[k]).strip()
        for k in ("solution_type", "nss_solution_type")
        if row.get(k) not in (None, "")
    }
    if tags != {"Orbital"}:
        raise ValueError(f"Expected solution_type='Orbital' for {sid}, got {tags!r}")

    ra_v = kit._finite(row.get("ra"))
    dec_v = kit._finite(row.get("dec"))
    per_v = kit._finite(row.get("period"))
    ecc_v = kit._finite(row.get("eccentricity"))
    tp_v = kit._finite(row.get("t_periastron"))
    if None in (ra_v, dec_v, per_v, ecc_v, tp_v):
        raise ValueError(f"Incomplete orbital ephemeris for {sid}")
    if not (per_v > 0.0 and 0.0 <= ecc_v < 1.0 and 0.0 <= ra_v < 360.0 and -90.0 <= dec_v <= 90.0):
        raise ValueError(f"Out-of-range orbital parameters for {sid}")

    plx = kit._finite(row.get("parallax"))
    plx_source = "nss_two_body_orbit"
    if plx is None and gs is not None:
        if kit.lossless_id(gs["source_id"]) != sid:
            raise ValueError(f"GaiaSource parallax join mismatch for {sid}")
        if str(gs.get("astrometry_origin") or "").strip() != "nss_two_body_orbit":
            raise ValueError(f"Refusing non-NSS parallax substitution for {sid}")
        plx = kit._finite(gs.get("parallax"))
        plx_source = "gaia_source"
    if plx is None or plx <= 0.0:
        raise ValueError(f"Missing positive parallax for {sid}")

    sma_mas = kit._finite(row.get("semi_major_axis"))
    if sma_mas is not None and sma_mas > 0.0:
        a0_mas = sma_mas
        a0_source = "semi_major_axis"
    else:
        ti_vals = [kit._finite(row.get(k)) for k in _TI_COLS]
        if any(v is None for v in ti_vals):
            raise ValueError(f"Missing both semi_major_axis and Thiele-Innes coefficients for {sid}")
        a_ti, b_ti, f_ti, g_ti = ti_vals  # type: ignore[misc]
        # Cancellation-free Thiele-Innes semi-major axis identity:
        # a0 = 0.5 * (sqrt((A+G)^2 + (B-F)^2) + sqrt((A-G)^2 + (B+F)^2))
        a0_mas = 0.5 * (math.hypot(a_ti + g_ti, b_ti - f_ti) + math.hypot(a_ti - g_ti, b_ti + f_ti))
        a0_source = "thiele_innes"

    a0_au = a0_mas / plx
    p_yr = per_v / GAUSSIAN_YEAR_DAYS
    fm_ast = (a0_au ** 3) / (p_yr * p_yr)
    if not (math.isfinite(fm_ast) and fm_ast > 0.0):
        raise ValueError(f"Non-positive astrometric mass function for {sid}: {fm_ast}")

    # RV-06: distinguish unprojected photocenter velocity scale K0 from projected K_phot = K0 * sin(i)
    k0_unprojected_kms = (2.0 * math.pi * C_AU_KMS_PER_AU_D * a0_au) / (per_v * math.sqrt(1.0 - ecc_v * ecc_v))
    sin_i_val: Optional[float] = None
    k_phot_projected_kms: Optional[float] = None
    ti_check = [kit._finite(row.get(k)) for k in _TI_COLS]
    if all(v is not None for v in ti_check):
        a_ti, b_ti, f_ti, g_ti = ti_check  # type: ignore[misc]
        p_ti = 0.5 * (a_ti * a_ti + b_ti * b_ti + f_ti * f_ti + g_ti * g_ti)
        q_ti = a_ti * g_ti - b_ti * f_ti
        disc = max(0.0, p_ti * p_ti - q_ti * q_ti)
        a_sq = p_ti + math.sqrt(disc)
        if a_sq > 0.0:
            cos_i = max(-1.0, min(1.0, q_ti / a_sq))
            sin_i_val = math.sqrt(max(0.0, 1.0 - cos_i * cos_i))
            if sin_i_val > 0.0:
                k_phot_projected_kms = k0_unprojected_kms * sin_i_val

    return {
        "source_id": sid,
        "solution_type": "Orbital",
        "nss_solution_type": "Orbital",
        "ra": ra_v,
        "dec": dec_v,
        "parallax": plx,
        "parallax_source": plx_source,
        "period": per_v,
        "eccentricity": ecc_v,
        "t_periastron": tp_v,
        "a0_mas": a0_mas,
        "a0_source": a0_source,
        "k0_unprojected_kms": k0_unprojected_kms,
        "sin_i": sin_i_val,
        "k_phot_projected_kms": k_phot_projected_kms,
        "semi_amplitude_primary": kit._finite(row.get("semi_amplitude_primary")),
        "fm_ast_msun": fm_ast,
    }


TABLE_A4_TRIAD_EXPECTED: Dict[str, Dict[str, Any]] = {
    "3968571844751543808": {
        "n_total": 33,
        "n_valid_inv0": 15,
        "n_bit20_valid_inv0": 11,
        "n_bit54_all": 33,
        "n_inclusive_snr5_no54": 0,
        "n_inclusive_bit20_removed": 0,
        "median_rv_inclusive_kms": None,
        "sd_rv_inclusive_kms": None,
        "n_strict_snr5_no20_54": 0,
        "n_strict_snr5_no20_11_54": 0,
        "median_rv_strict_kms": None,
        "sd_rv_strict_kms": None,
    },
    "816381168807542912": {
        "n_total": 29,
        "n_valid_inv0": 28,
        "n_bit20_valid_inv0": 2,
        "n_bit54_all": 0,
        "n_inclusive_snr5_no54": 17,
        "n_inclusive_bit20_removed": 1,
        "median_rv_inclusive_kms": 245.3797,
        "sd_rv_inclusive_kms": 3.5041,
        "n_strict_snr5_no20_54": 16,
        "n_strict_snr5_no20_11_54": 16,
        "median_rv_strict_kms": 245.6555,
        "sd_rv_strict_kms": 3.2182,
    },
    "3662313051317207808": {
        "n_total": 41,
        "n_valid_inv0": 40,
        "n_bit20_valid_inv0": 11,
        "n_bit54_all": 0,
        "n_inclusive_snr5_no54": 25,
        "n_inclusive_bit20_removed": 3,
        "median_rv_inclusive_kms": 131.9473,
        "sd_rv_inclusive_kms": 2.7092,
        "n_strict_snr5_no20_54": 22,
        "n_strict_snr5_no20_11_54": 22,
        "median_rv_strict_kms": 132.0264,
        "sd_rv_strict_kms": 2.3965,
    },
}


def check_table_a4_triad(
    actual: Dict[str, Dict[str, Any]],
    expected: Dict[str, Dict[str, Any]] = TABLE_A4_TRIAD_EXPECTED,
    *,
    rv_tol_kms: float = 1.0e-4,
) -> Dict[str, Any]:
    """
    Production Table A4 worked-triad verifier (RV-23):
      - Enforces exact lossless string source_id key set equality.
      - Checks all 5 non-Boolean integer counts (n_total, n_valid_inv0, n_bit20_valid_inv0,
        n_bit54_all, n_strict_snr5_no20_11_54) for exact equality.
      - Checks median_rv_strict_kms and sample SD sd_rv_strict_kms (ddof=1) against expected
        within strict tolerance (requiring None when n_strict == 0 or n_strict < 2 for SD).
    """
    if not isinstance(actual, dict) or not isinstance(expected, dict) or not expected:
        return {"passed": False, "mismatches": ["actual and expected must be non-empty dicts"]}
    mismatches: List[str] = []
    act_keys = set(actual.keys())
    exp_keys = set(expected.keys())
    if act_keys != exp_keys:
        mismatches.append(f"source_id key set mismatch: actual={sorted(act_keys)} vs expected={sorted(exp_keys)}")
        return {"passed": False, "mismatches": mismatches}

    int_fields = ("n_total", "n_valid_inv0", "n_bit20_valid_inv0", "n_bit54_all", "n_strict_snr5_no20_11_54")
    for sid in sorted(exp_keys):
        try:
            canon_sid = kit.lossless_id(sid)
        except Exception as exc:
            mismatches.append(f"{sid}: invalid lossless source_id ({exc})")
            continue
        if canon_sid != sid:
            mismatches.append(f"{sid}: non-canonical source_id string")
        a_row = actual.get(sid)
        e_row = expected.get(sid)
        if not isinstance(a_row, dict) or not isinstance(e_row, dict):
            mismatches.append(f"{sid}: row must be a dict")
            continue
        for fld in int_fields:
            av = a_row.get(fld)
            ev_i = e_row.get(fld)
            if type(av) is not int or type(ev_i) is not int or av != ev_i:
                mismatches.append(f"{sid}.{fld}: actual={av!r} != expected={ev_i!r}")
        for opt_ifld in ("n_inclusive_snr5_no54", "n_inclusive_bit20_removed", "n_strict_snr5_no20_54"):
            if opt_ifld in e_row:
                av = a_row.get(opt_ifld)
                ev_i = e_row.get(opt_ifld)
                if type(av) is not int or type(ev_i) is not int or av != ev_i:
                    mismatches.append(f"{sid}.{opt_ifld}: actual={av!r} != expected={ev_i!r}")
        if "n_inclusive_snr5_no54" in e_row:
            n_inc = e_row["n_inclusive_snr5_no54"]
            for sfld, min_n in (("median_rv_inclusive_kms", 1), ("sd_rv_inclusive_kms", 2)):
                if sfld in e_row:
                    av_s = a_row.get(sfld)
                    ev_s = e_row.get(sfld)
                    if isinstance(n_inc, int) and n_inc < min_n:
                        if av_s is not None or ev_s is not None:
                            mismatches.append(f"{sid}.{sfld}: expected None for n_inc={n_inc}")
                    else:
                        if not isinstance(av_s, (int, float)) or isinstance(av_s, bool) or not isinstance(ev_s, (int, float)) or abs(float(av_s) - float(ev_s)) > rv_tol_kms:
                            mismatches.append(f"{sid}.{sfld}: actual={av_s!r} != expected={ev_s!r}")
        for opt_ifld in ("n_inclusive_snr5_no54", "n_inclusive_bit20_removed", "n_strict_snr5_no20_54"):
            if opt_ifld in e_row:
                av = a_row.get(opt_ifld)
                ev_i = e_row.get(opt_ifld)
                if type(av) is not int or type(ev_i) is not int or av != ev_i:
                    mismatches.append(f"{sid}.{opt_ifld}: actual={av!r} != expected={ev_i!r}")
        if "n_inclusive_snr5_no54" in e_row:
            n_inc = e_row["n_inclusive_snr5_no54"]
            for sfld, min_n in (("median_rv_inclusive_kms", 1), ("sd_rv_inclusive_kms", 2)):
                if sfld in e_row:
                    av_s = a_row.get(sfld)
                    ev_s = e_row.get(sfld)
                    if isinstance(n_inc, int) and n_inc < min_n:
                        if av_s is not None or ev_s is not None:
                            mismatches.append(f"{sid}.{sfld}: expected None for n_inc={n_inc}")
                    else:
                        if not isinstance(av_s, (int, float)) or isinstance(av_s, bool) or not isinstance(ev_s, (int, float)) or abs(float(av_s) - float(ev_s)) > rv_tol_kms:
                            mismatches.append(f"{sid}.{sfld}: actual={av_s!r} != expected={ev_s!r}")
        n_str = e_row.get("n_strict_snr5_no20_11_54")
        for sfld, min_n in (("median_rv_strict_kms", 1), ("sd_rv_strict_kms", 2)):
            av_s = a_row.get(sfld)
            ev_s = e_row.get(sfld)
            if isinstance(n_str, int) and n_str < min_n:
                if av_s is not None or ev_s is not None:
                    mismatches.append(f"{sid}.{sfld}: expected None for n_strict={n_str}, got actual={av_s!r} expected={ev_s!r}")
            else:
                av_f = kit._finite(av_s)
                ev_f = kit._finite(ev_s)
                if av_f is None or ev_f is None or abs(av_f - ev_f) > rv_tol_kms:
                    mismatches.append(f"{sid}.{sfld}: actual={av_s!r} vs expected={ev_s!r} (tol={rv_tol_kms})")
    return {"passed": len(mismatches) == 0, "n_stars": len(exp_keys), "mismatches": mismatches}


def compute_night_covariance_gls(
    rvs: Sequence[float],
    errs: Sequence[float],
    night_ids: Sequence[Any],
    night_jitter_kms: float = 5.0,
) -> Dict[str, Any]:
    """
    GLS constant-RV consistency test with same-night correlated covariance
    C = diag(sigma^2) + jitter^2 * Z Z^T (including the diagonal, RV-24).
    """
    n = len(rvs)
    if n < 2 or len(errs) != n or len(night_ids) != n:
        raise ValueError("rvs, errs, and night_ids must share length >= 2")
    ys = [float(v) for v in rvs]
    es = [float(e) for e in errs]
    if any((not math.isfinite(y)) or (not math.isfinite(e)) or e <= 0.0 for y, e in zip(ys, es)):
        raise ValueError("All RVs must be finite and errors strictly positive")
    j2 = float(night_jitter_kms) ** 2

    def _solve_cov(cov_mat: List[List[float]]) -> Dict[str, float]:
        inv_c = kit._invert_small_matrix(cov_mat)
        if inv_c is None:
            raise ValueError("Singular covariance matrix")
        ones = [1.0] * n
        c_inv_1 = [sum(inv_c[i][j] * ones[j] for j in range(n)) for i in range(n)]
        c_inv_y = [sum(inv_c[i][j] * ys[j] for j in range(n)) for i in range(n)]
        denom = sum(c_inv_1)
        mu = sum(c_inv_y) / denom
        res = [ys[i] - mu for i in range(n)]
        chi2 = sum(res[i] * sum(inv_c[i][j] * res[j] for j in range(n)) for i in range(n))
        dof = n - 1
        # Regularized upper incomplete gamma Q(dof/2, chi2/2) for exact chi-square p-value
        p_val = _chi2_sf_exact(chi2, dof)
        return {"mu_kms": round(mu, 5), "chi2": round(chi2, 5), "dof": dof, "p_value": round(p_val, 5)}

    cov_formal = [[(es[i] ** 2 if i == j else 0.0) for j in range(n)] for i in range(n)]
    cov_indep = [[((es[i] ** 2 + j2) if i == j else 0.0) for j in range(n)] for i in range(n)]
    cov_night = [
        [(es[i] ** 2 if i == j else 0.0) + (j2 if night_ids[i] == night_ids[j] else 0.0) for j in range(n)]
        for i in range(n)
    ]
    return {
        "formal_only": _solve_cov(cov_formal),
        "independent_jitter": _solve_cov(cov_indep),
        "common_night_jitter": _solve_cov(cov_night),
    }


def _chi2_sf_exact(x: float, dof: int) -> float:
    """Exact upper tail P(Chi^2_dof >= x) in pure stdlib using series/CF regularized gamma Q(a, z)."""
    if x <= 0.0:
        return 1.0
    a = 0.5 * float(dof)
    z = 0.5 * float(x)
    if z < a + 1.0:
        # Series for P(a, z)
        ap = a
        term = 1.0 / a
        s = term
        for _ in range(300):
            ap += 1.0
            term *= z / ap
            s += term
            if abs(term) < abs(s) * 1.0e-15:
                break
        p_lo = s * math.exp(-z + a * math.log(z) - math.lgamma(a))
        return max(0.0, min(1.0, 1.0 - p_lo))
    # Lentz continued fraction for Q(a, z)
    b = z + 1.0 - a
    c = 1.0 / 1.0e-300
    d = 1.0 / b
    h = d
    for i in range(1, 300):
        an = -float(i) * (float(i) - a)
        b += 2.0
        d = an * d + b
        if abs(d) < 1.0e-300:
            d = 1.0e-300
        c = b + an / c
        if abs(c) < 1.0e-300:
            c = 1.0e-300
        d = 1.0 / d
        del_v = d * c
        h *= del_v
        if abs(del_v - 1.0) < 1.0e-15:
            break
    return max(0.0, min(1.0, math.exp(-z + a * math.log(z) - math.lgamma(a)) * h))


def _placebo_single_mode(
    sorted_inputs: Sequence[Dict[str, Any]],
    mode: str,
    mode_code: int,
    b_plc: int,
    seed: int,
    *,
    allow_snr_imputation: bool = False,
) -> Dict[str, Any]:
    """
    Single-mode count-matched placebo simulator (RV-12, RV-13, RV-14):
      - Per-star PCG64 stream keyed by SeedSequence([seed, mode_code, sid_lo32, sid_hi32]).
      - Modes: 'uniform' (0), 'inverse_snr' (1), 'phase_matched' (2).
      - No silent np.mean(y_s) fallback on singular retained fits (marks failed draws as NaN!).
      - Computes ALL 7 primary endpoints + 2 per-star descriptive extras from identical before/after vectors.
    """
    import numpy as np  # type: ignore[import-not-found]

    n_ps = len(sorted_inputs)
    rb_arr = np.array([p["rms_before"] for p in sorted_inputs], dtype=np.float64)
    ra_obs = np.array([p["rms_after"] for p in sorted_inputs], dtype=np.float64)
    rb_dof = np.array([p["rms_dof_before"] for p in sorted_inputs], dtype=np.float64)
    ra_dof_obs = np.array([p["rms_dof_after"] for p in sorted_inputs], dtype=np.float64)
    cb_arr = np.array([p["chi2_before"] for p in sorted_inputs], dtype=np.float64)
    ca_obs = np.array([p["chi2_after"] for p in sorted_inputs], dtype=np.float64)

    ra_mat = np.full((b_plc, n_ps), np.nan, dtype=np.float64)
    ra_dof_mat = np.full((b_plc, n_ps), np.nan, dtype=np.float64)
    ca_mat = np.full((b_plc, n_ps), np.nan, dtype=np.float64)
    n_missing_snr_epochs = 0
    n_singular_star_draws = 0
    n_phase_clamped_stars = 0

    for si, pinfo in enumerate(sorted_inputs):
        sid_int = int(kit.lossless_id(pinfo["source_id"]))
        sid_lo32 = sid_int & 0xFFFFFFFF
        sid_hi32 = (sid_int >> 32) & 0xFFFFFFFF
        rng_s = np.random.Generator(
            np.random.PCG64(np.random.SeedSequence([int(seed), int(mode_code), sid_lo32, sid_hi32]))
        )
        ar = pinfo["all_rows"]
        n_all_s = len(ar)
        n_b20_s = int(pinfo["n_b20"])
        n_keep = n_all_s - n_b20_s
        per_s, ecc_s, tp_s = float(pinfo["period"]), float(pinfo["ecc"]), float(pinfo["t_peri_tcb"])
        X_s = np.array([_kepler_design_row(r[0], per_s, ecc_s, tp_s) for r in ar], dtype=np.float64)
        y_s = np.array([r[1] for r in ar], dtype=np.float64)
        w_s = np.array([1.0 / (max(1.0e-3, r[2]) ** 2) for r in ar], dtype=np.float64)

        keep_m = np.ones((b_plc, n_all_s), dtype=np.float64)
        if mode == "uniform":
            u = rng_s.random((b_plc, n_all_s))
            keys = -np.log(np.maximum(1.0e-300, 1.0 - u))
            drop_idx = np.argpartition(keys, n_b20_s, axis=1)[:, :n_b20_s]
            keep_m[np.arange(b_plc)[:, None], drop_idx] = 0.0
        elif mode == "inverse_snr":
            raw_snrs = [r[3] for r in ar]
            miss_c = sum(1 for v in raw_snrs if v is None or not math.isfinite(float(v)) or float(v) <= 0.0)
            n_missing_snr_epochs += miss_c
            if miss_c > 0 and not allow_snr_imputation:
                return {
                    "mode": mode,
                    "mode_code": mode_code,
                    "status": "MISSING_SNR_UNIMPUTED",
                    "n_missing_snr_epochs": n_missing_snr_epochs,
                }
            snrs = np.array(
                [max(0.1, float(v)) if (v is not None and math.isfinite(float(v)) and float(v) > 0.0) else 2.5 for v in raw_snrs],
                dtype=np.float64,
            )
            wts = 1.0 / snrs
            wts /= np.sum(wts)
            u = rng_s.random((b_plc, n_all_s))
            keys = -np.log(np.maximum(1.0e-300, 1.0 - u)) / wts[None, :]
            drop_idx = np.argpartition(keys, n_b20_s, axis=1)[:, :n_b20_s]
            keep_m[np.arange(b_plc)[:, None], drop_idx] = 0.0
        elif mode == "phase_matched":
            is_b20_m = pinfo.get("is_b20_mask") or ([False] * (n_all_s - n_b20_s) + [True] * n_b20_s)
            bins = [min(3, int(math.floor(4.0 * (((r[0] - tp_s) / per_s) % 1.0)))) for r in ar]
            u = rng_s.random((b_plc, n_all_s))
            keys = -np.log(np.maximum(1.0e-300, 1.0 - u))
            row_ids = np.arange(b_plc)[:, None]
            for bq in range(4):
                idx_in_bin = [i for i, bv in enumerate(bins) if bv == bq]
                k_drop_bin = sum(1 for i in idx_in_bin if is_b20_m[i])
                if k_drop_bin <= 0:
                    continue
                if k_drop_bin >= len(idx_in_bin):
                    n_phase_clamped_stars += 1
                    keep_m[:, idx_in_bin] = 0.0
                else:
                    sub_idx = np.array(idx_in_bin, dtype=np.int64)
                    sub_k = keys[:, sub_idx]
                    local_drop = np.argpartition(sub_k, k_drop_bin, axis=1)[:, :k_drop_bin]
                    chosen = sub_idx[local_drop]
                    keep_m[row_ids, chosen] = 0.0
        else:
            raise ValueError(f"Unsupported placebo mode: {mode!r}")

        if n_keep <= 3:
            n_singular_star_draws += b_plc
            continue

        wk = keep_m * w_s[None, :]
        ata = np.einsum("bi,ij,ik->bjk", wk, X_s, X_s)
        atb = np.einsum("bi,ij,i->bj", wk, X_s, y_s)
        # Scale-invariant determinant / rank check without silently substituting mean(y_s)!
        diag_s = np.sqrt(np.maximum(1.0e-300, np.diagonal(ata, axis1=1, axis2=2)))
        ata_norm = ata / (diag_s[:, :, None] * diag_s[:, None, :])
        dets = np.linalg.det(ata_norm)
        good_mask = np.isfinite(dets) & (np.abs(dets) > 1.0e-12)
        n_bad = int(np.sum(~good_mask))
        n_singular_star_draws += n_bad
        if not np.any(good_mask):
            continue
        good_idx = np.flatnonzero(good_mask)
        try:
            betas_g = np.linalg.solve(ata[good_idx], atb[good_idx, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            betas_g = np.full((len(good_idx), 3), np.nan, dtype=np.float64)
            for gi_pos, bi in enumerate(good_idx):
                try:
                    betas_g[gi_pos] = np.linalg.solve(ata[bi], atb[bi])
                except np.linalg.LinAlgError:
                    n_singular_star_draws += 1
        fin_b = np.all(np.isfinite(betas_g), axis=1)
        if not np.all(fin_b):
            n_singular_star_draws += int(np.sum(~fin_b))
            good_idx = good_idx[fin_b]
            betas_g = betas_g[fin_b]
        if len(good_idx) == 0:
            continue
        preds = betas_g @ X_s.T
        diff = y_s[None, :] - preds
        km_g = keep_m[good_idx]
        res2 = (diff * diff) * km_g
        wres2 = res2 * w_s[None, :]
        ra_mat[good_idx, si] = np.sqrt(np.sum(res2, axis=1) / float(n_keep))
        ra_dof_mat[good_idx, si] = np.sqrt(np.sum(res2, axis=1) / float(n_keep - 3))
        ca_mat[good_idx, si] = np.sum(wres2, axis=1) / float(n_keep - 3)

    valid_draw_mask = np.all(np.isfinite(ra_mat), axis=1) & np.all(np.isfinite(ra_dof_mat), axis=1) & np.all(np.isfinite(ca_mat), axis=1)
    n_valid_draws = int(np.sum(valid_draw_mask))
    n_failed_draws = b_plc - n_valid_draws
    ra_v = ra_mat[valid_draw_mask]
    ra_dof_v = ra_dof_mat[valid_draw_mask]
    ca_v = ca_mat[valid_draw_mask]

    def _summarize_endpoint(obs_val: float, plc_vec: Any, is_int: bool = False) -> Dict[str, Any]:
        if n_valid_draws == 0:
            return {
                "observed": int(obs_val) if is_int else round(float(obs_val), 4),
                "placebo_median": None,
                "placebo_max": None,
                "n_draws_ge_obs": None,
                "n_valid_draws": 0,
                "n_failed_draws": n_failed_draws,
                "p_mc_exact": None,
            }
        k_ge = int(np.sum(plc_vec >= (obs_val - (0.0 if is_int else 1.0e-12))))
        med_v = float(np.median(plc_vec))
        max_v = float(np.max(plc_vec))
        return {
            "observed": int(obs_val) if is_int else round(float(obs_val), 4),
            "placebo_median": round(med_v, 4),
            "placebo_max": int(max_v) if is_int else round(max_v, 4),
            "n_draws_ge_obs": k_ge,
            "n_valid_draws": n_valid_draws,
            "n_failed_draws": n_failed_draws,
            "p_mc_exact": (k_ge + 1.0) / float(n_valid_draws + 1),
        }

    # 7 Primary Endpoints (RV-12, RV-14)
    obs_n_imp_rms = float(np.sum(ra_obs < rb_arr))
    plc_n_imp_rms = np.sum(ra_v < rb_arr[None, :], axis=1)

    med_rb = float(np.median(rb_arr))
    obs_coh_red_rms = 100.0 * (1.0 - float(np.median(ra_obs)) / med_rb)
    plc_coh_red_rms = 100.0 * (1.0 - np.median(ra_v, axis=1) / med_rb) if n_valid_draws else np.array([])

    obs_n_imp_dof = float(np.sum(ra_dof_obs < rb_dof))
    plc_n_imp_dof = np.sum(ra_dof_v < rb_dof[None, :], axis=1)

    med_rb_dof = float(np.median(rb_dof))
    obs_coh_red_dof = 100.0 * (1.0 - float(np.median(ra_dof_obs)) / med_rb_dof)
    plc_coh_red_dof = 100.0 * (1.0 - np.median(ra_dof_v, axis=1) / med_rb_dof) if n_valid_draws else np.array([])

    b_rms20 = int(np.sum(rb_arr > 20.0))
    obs_res_rms20 = float(b_rms20 - int(np.sum(ra_obs > 20.0)))
    plc_res_rms20 = float(b_rms20) - np.sum(ra_v > 20.0, axis=1)

    b_chi3 = int(np.sum(cb_arr > 3.0))
    obs_res_chi3 = float(b_chi3 - int(np.sum(ca_obs > 3.0)))
    plc_res_chi3 = float(b_chi3) - np.sum(ca_v > 3.0, axis=1)

    b_chi5 = int(np.sum(cb_arr > 5.0))
    obs_res_chi5 = float(b_chi5 - int(np.sum(ca_obs > 5.0)))
    plc_res_chi5 = float(b_chi5) - np.sum(ca_v > 5.0, axis=1)

    # 2 Descriptive Per-Star Reduction Extras (explicitly separated from cohort-median reduction, RV-12!)
    obs_star_red_rms = float(np.median(100.0 * (1.0 - ra_obs / rb_arr)))
    plc_star_red_rms = np.median(100.0 * (1.0 - ra_v / rb_arr[None, :]), axis=1) if n_valid_draws else np.array([])
    obs_star_red_dof = float(np.median(100.0 * (1.0 - ra_dof_obs / rb_dof)))
    plc_star_red_dof = np.median(100.0 * (1.0 - ra_dof_v / rb_dof[None, :]), axis=1) if n_valid_draws else np.array([])

    return {
        "mode": mode,
        "mode_code": mode_code,
        "B": b_plc,
        "seed": seed,
        "sign_convention": "positive_reduction_pct",
        "n_stars": n_ps,
        "n_valid_draws": n_valid_draws,
        "n_failed_draws": n_failed_draws,
        "n_singular_star_draws": n_singular_star_draws,
        "n_missing_snr_epochs": n_missing_snr_epochs,
        "n_phase_clamped_stars": n_phase_clamped_stars,
        "full_b_valid": (n_failed_draws == 0),
        "endpoints_7": {
            "n_stars_rms_improved": _summarize_endpoint(obs_n_imp_rms, plc_n_imp_rms, is_int=True),
            "cohort_median_rms_reduction_pct": _summarize_endpoint(obs_coh_red_rms, plc_coh_red_rms, is_int=False),
            "n_stars_rms_dof_improved": _summarize_endpoint(obs_n_imp_dof, plc_n_imp_dof, is_int=True),
            "cohort_median_rms_dof_reduction_pct": _summarize_endpoint(obs_coh_red_dof, plc_coh_red_dof, is_int=False),
            "net_rescue_rms_gt_20": _summarize_endpoint(obs_res_rms20, plc_res_rms20, is_int=True),
            "net_rescue_chi2_gt_3": _summarize_endpoint(obs_res_chi3, plc_res_chi3, is_int=True),
            "net_rescue_chi2_gt_5": _summarize_endpoint(obs_res_chi5, plc_res_chi5, is_int=True),
        },
        "descriptive_per_star_extras": {
            "median_star_rms_reduction_pct": _summarize_endpoint(obs_star_red_rms, plc_star_red_rms, is_int=False),
            "median_star_rms_dof_reduction_pct": _summarize_endpoint(obs_star_red_dof, plc_star_red_dof, is_int=False),
        },
    }


def run_bit20_placebo_mc(
    paired_fit_inputs: Sequence[Dict[str, Any]],
    b_plc: int = 10000,
    seed: int = 4242,
    modes: Sequence[str] = ("uniform", "inverse_snr", "phase_matched"),
    allow_snr_imputation: bool = False,
) -> Optional[Dict[str, Any]]:
    """
    Deterministic 3-mode x 7-endpoint count-matched Bit-20 placebo suite (RV-12, RV-13, RV-14):
      - Modes: uniform (0), inverse_snr (1), phase_matched (2)
      - Pinned PCG64(SeedSequence([seed, mode_code, sid_lo32, sid_hi32])) per star
      - Explicitly splits cohort_median_rms_reduction_pct vs median_star_rms_reduction_pct
      - No silent np.mean(y_s) fallback on singular fits; rank losses reported honestly.
    """
    if not paired_fit_inputs:
        return None
    try:
        import numpy as _np  # noqa: F401  # type: ignore[import-not-found]
    except ImportError:
        return None

    mode_codes = {"uniform": 0, "inverse_snr": 1, "phase_matched": 2}
    sorted_inputs = sorted(paired_fit_inputs, key=lambda p: kit.lossless_id(p["source_id"]))
    mode_results: Dict[str, Any] = {}
    for m_name in modes:
        if m_name not in mode_codes:
            raise ValueError(f"Unknown placebo mode {m_name!r}")
        mode_results[m_name] = _placebo_single_mode(
            sorted_inputs, m_name, mode_codes[m_name], b_plc, seed,
            allow_snr_imputation=allow_snr_imputation,
        )

    snr_blk = mode_results.get("inverse_snr")
    snr_ep = (snr_blk or {}).get("endpoints_7") or {}
    return {
        "schema": "bit20_placebo_mc_3modes_7endpoints.2",
        "B": b_plc,
        "seed": seed,
        "sign_convention": "positive_reduction_pct",
        "modes": mode_results,
        "all_3_modes_present": all(m in mode_results for m in ("uniform", "inverse_snr", "phase_matched")),
        # Backwards-compatible convenience pointers to inverse_snr mode (without overloading estimand names!)
        "n_stars_rms_improved": snr_ep.get("n_stars_rms_improved"),
        "cohort_median_rms_reduction_pct": snr_ep.get("cohort_median_rms_reduction_pct"),
        "median_star_rms_reduction_pct": ((snr_blk or {}).get("descriptive_per_star_extras") or {}).get("median_star_rms_reduction_pct"),
    }


def reproduce_trap4_live(
    ev: Dict[str, Any],
    nss_limit: Optional[int] = 100,
    all_public: bool = False,
    timeout: float = 45.0,
    repo_root: Optional[Path] = None,
) -> Dict[str, Any]:
    """
    Full Section 6.4 Trap 4 live reproduction (fail-closed):
      - Streams ESA DR4 CDN RvsEpochParametersSingle Parquet shards in RAM using
        coalesced column-pruned HTTP Range requests + ThreadPoolExecutor(max_workers=6)
        (auto-loading data/esa_dr4_parquet_rowgroup_index_v1.json when available)
      - Verifies 5-star Table A4 flagship check bit-for-bit
      - Fetches deduplicated solution_type='Orbital' astrometric orbits (TAP + CDN fallback)
      - Evaluates paired LOO Keplerian residuals (h < 0.85), high-SNR control, broken-orbit
        McNemar cuts, chronological 55/45 predictive_Q, and cohort outlier purity
      - Queries live Harvard CfA VizieR across ALL queried stars (zero cap under --all-public)
        computing excess > max(20, 2*K1) and per-survey exploratory breakdowns.
    """
    _, err = _require_optional_deps(("pyarrow",))
    if err:
        return {"status": "MISSING_OPTIONAL_DEPENDENCY", "error": err}

    p4 = ev["pillars"]["pillar_4_gaia_dr4_rvs_joint_bit20_valid_and_bit54_scaling"]
    w7 = p4["live_joint_bit20_and_rv_validity_flag_audit_w7"]
    pub_689 = w7["subsets"]["all_689_open"]
    pub_t7 = {kit.lossless_id(r["source_id"]): r for r in w7["v1_table7_5_stars_forensic_erratum_audit"]}
    sids, disclaimer = _select_public_nss_ids(ev, nss_limit=nss_limit, all_public=all_public)

    try:
        raw_by_sid, cdn_meta = _stream_esa_cdn_parquet_for_ids(
            PUBLIC_ENDPOINTS["gaia_dr4_cdn_rvs_epoch_base"],
            sids,
            (
                "source_id",
                "obs_time_rv",
                "radial_velocity",
                "radial_velocity_error",
                "expected_sig_to_noise",
                "rv_validity_flag",
                "rv_invalid_reason",
                "radial_velocity_status",
            ),
            timeout=timeout,
            repo_root=repo_root,
        )
        by_sid: Dict[str, List[Dict[str, Any]]] = {
            sid: [
                {
                    "obs_time_rv": r.get("obs_time_rv"),
                    "radial_velocity": r.get("radial_velocity"),
                    "radial_velocity_error": r.get("radial_velocity_error"),
                    "expected_sig_to_noise": r.get("expected_sig_to_noise"),
                    "rv_validity_flag": r.get("rv_validity_flag"),
                    "rv_invalid_reason": (
                        str(r.get("rv_invalid_reason")) if r.get("rv_invalid_reason") is not None else None
                    ),
                    "radial_velocity_status": (
                        str(r.get("radial_velocity_status")) if r.get("radial_velocity_status") is not None else None
                    ),
                }
                for r in rows
            ]
            for sid, rows in raw_by_sid.items()
        }
    except Exception as exc:
        return {"status": "ERROR", "cohort_accounting": disclaimer, "error": str(exc)}

    tot_transits = tot_valid_fin = tot_valid_inv0 = tot_b20_all = tot_b20_valid_inv0 = 0
    tot_inv_bit11 = tot_inv_any = tot_b54_all = 0
    n_targets_with_rows = n_t_b20_any = n_t_b20_joint_valid = 0
    n_any_valid_inv0 = n_paired_valid_inv0 = 0

    table_a3_check: List[Dict[str, Any]] = []
    for sid in sids:
        eps = by_sid[sid]
        if not eps:
            continue
        n_targets_with_rows += 1
        audit = kit.vet_gaia_rvs_bitmasks(sid, eps)
        if audit["verdict"] == "HOLD_MISSING_RVS_FLAGS":
            return {
                "status": "ERROR",
                "cohort_accounting": disclaimer,
                "error": f"Incomplete scalar RVS quality masks on source {sid}",
            }
        b20 = audit["bit20_three_mask_audit"]
        b54 = audit["bit54_coupling_audit"]
        n_valid_inv0_star = sum(
            1
            for ep in eps
            if kit._parse_bool_strict(ep.get("rv_validity_flag")) is True
            and required_mask(ep, "rv_invalid_reason") == 0
            and kit._finite(ep.get("radial_velocity")) is not None
        )
        n_joint_star = b20["epoch_bit20_valid_finite_inv0_count"]
        tot_transits += audit["n_total_rows"]
        tot_valid_fin += audit["n_valid_finite_rows"]
        tot_valid_inv0 += n_valid_inv0_star
        if n_valid_inv0_star > 0:
            n_any_valid_inv0 += 1
        if 0 < n_joint_star < n_valid_inv0_star:
            n_paired_valid_inv0 += 1
        tot_b20_all += b20["epoch_bit20_all_rows_count"]
        tot_b20_valid_inv0 += n_joint_star
        tot_inv_bit11 += b20["epoch_rv_invalid_bit11_bitwise_count"]
        tot_inv_any += b20["epoch_rv_invalid_any_nonzero_count"]
        tot_b54_all += b54["n_bit54_corrected_rows"]
        if b20["epoch_bit20_all_rows_count"] > 0:
            n_t_b20_any += 1
        if n_joint_star > 0:
            n_t_b20_joint_valid += 1
        if sid in pub_t7:
            pr = pub_t7[sid]
            table_a3_check.append({
                "source_id": sid,
                "recomputed": {
                    "n_total_transits": audit["n_total_rows"],
                    "n_valid_true_finite_rv": audit["n_valid_finite_rows"],
                    "n_bit20_all": b20["epoch_bit20_all_rows_count"],
                    "n_bit20_valid_inv0": b20["epoch_bit20_valid_finite_inv0_count"],
                    "n_inv2048_bitwise": b20["epoch_rv_invalid_bit11_bitwise_count"],
                    "n_inv_any_nonzero": b20["epoch_rv_invalid_any_nonzero_count"],
                    "n_bit54_all": b54["n_bit54_corrected_rows"],
                },
                "published_schema_v3": {
                    "n_total_transits": pr["n_scalar_transits_total"],
                    "n_valid_true_finite_rv": pr["n_valid_true_finite_rv"],
                    "n_bit20_all": pr["n_bit20_all"],
                    "n_bit20_valid_inv0": pr["n_bit20_and_valid_true_inv0"],
                    "n_inv2048_bitwise": pr["n_inv2048_all"],
                    "n_bit54_all": pr["n_bit54_all"],
                },
                "exact_match": (
                    audit["n_total_rows"] == pr["n_scalar_transits_total"]
                    and audit["n_valid_finite_rows"] == pr["n_valid_true_finite_rv"]
                    and b20["epoch_bit20_all_rows_count"] == pr["n_bit20_all"]
                    and b20["epoch_bit20_valid_finite_inv0_count"] == pr["n_bit20_and_valid_true_inv0"]
                    and b20["epoch_rv_invalid_bit11_bitwise_count"] == pr["n_inv2048_all"]
                    and b54["n_bit54_corrected_rows"] == pr["n_bit54_all"]
                ),
            })

    # Fetch deduplicated solution_type = 'Orbital' astrometric orbits + coordinates losslessly
    # (ESA CDN77 NssTwoBodyOrbit primary -> TAP fallback, preserving Campbell semi_major_axis & Thiele-Innes!)
    orbits_by_sid: Dict[str, Dict[str, Any]] = {}
    coords_by_sid: Dict[str, Tuple[float, float]] = {}
    orbit_backend = "esa_cdn_nss_two_body_orbit"
    orbit_cdn_meta: Optional[Dict[str, Any]] = None
    orbit_fallback_ids: List[str] = []
    try:
        try:
            nss_map, orbit_cdn_meta = _stream_esa_cdn_parquet_for_ids(
                PUBLIC_ENDPOINTS["gaia_dr4_cdn_nss_two_body_orbit_base"],
                sids,
                _NSS_ORBIT_COLUMNS,
                timeout=timeout,
                optional_columns=("semi_amplitude_primary", "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes"),
            )
            chosen_rows: Dict[str, Dict[str, Any]] = {}
            need_plx: List[str] = []
            for sid_o in sids:
                orb_cands = [
                    r for r in nss_map.get(sid_o, [])
                    if str(r.get("solution_type") or r.get("nss_solution_type") or "").strip() == "Orbital"
                ]
                if len(orb_cands) != 1:
                    raise ValueError(f"Expected 1 CDN Orbital row for {sid_o}, got {len(orb_cands)}")
                chosen_rows[sid_o] = orb_cands[0]
                if kit._finite(orb_cands[0].get("parallax")) is None:
                    need_plx.append(sid_o)
            gs_plx_map: Dict[str, List[Dict[str, Any]]] = {}
            if need_plx:
                gs_plx_map, _ = _stream_esa_cdn_parquet_for_ids(
                    PUBLIC_ENDPOINTS["gaia_dr4_cdn_gaia_source_base"],
                    need_plx,
                    ("source_id", "parallax", "astrometry_origin"),
                    timeout=timeout,
                )
            for sid_o, r0 in chosen_rows.items():
                gs_row = None
                if sid_o in need_plx:
                    glist = gs_plx_map.get(sid_o) or []
                    if len(glist) != 1:
                        raise ValueError(f"Missing GaiaSource parallax row for {sid_o}")
                    gs_row = glist[0]
                orbits_by_sid[sid_o] = _normalize_orbit(r0, gs_row)
        except Exception as cdn_orb_exc:
            orbit_backend = f"esa_dr4_tap_fallback ({type(cdn_orb_exc).__name__})"
            orbit_fallback_ids = list(sids)
            orbits_by_sid = {}
            tap_raw_orb: Dict[str, Dict[str, Any]] = {}
            tap_need_plx: List[str] = []
            for i in range(0, len(sids), 50):
                chunk = sids[i:i + 50]
                id_csv = ", ".join(chunk)
                adql_orb = (
                    "SELECT " + ", ".join(_NSS_ORBIT_COLUMNS)
                    + " FROM gaiadr4.nss_two_body_orbit "
                    f"WHERE solution_type = 'Orbital' AND source_id IN ({id_csv})"
                )
                rows_tap = query_gaia_tap_dicts(adql_orb, timeout=timeout, retries=4)
                grouped: Dict[str, List[Dict[str, Any]]] = {sid_c: [] for sid_c in chunk}
                for row_t in rows_tap:
                    sid_t = kit.lossless_id(row_t["source_id"])
                    if sid_t in grouped:
                        grouped[sid_t].append(row_t)
                for sid_c, cands in grouped.items():
                    if len(cands) != 1:
                        raise ValueError(f"Expected 1 TAP Orbital row for {sid_c}, got {len(cands)}")
                    tap_raw_orb[sid_c] = cands[0]
                    if kit._finite(cands[0].get("parallax")) is None:
                        tap_need_plx.append(sid_c)
                if i + 50 < len(sids):
                    time.sleep(0.35)
            tap_gs_plx: Dict[str, Dict[str, Any]] = {}
            if tap_need_plx:
                for i in range(0, len(tap_need_plx), 50):
                    ch_p = tap_need_plx[i:i + 50]
                    adql_p = (
                        "SELECT source_id, parallax, astrometry_origin FROM gaiadr4.gaia_source "
                        f"WHERE source_id IN ({', '.join(ch_p)})"
                    )
                    for rp in query_gaia_tap_dicts(adql_p, timeout=timeout, retries=4):
                        tap_gs_plx[kit.lossless_id(rp["source_id"])] = rp
            for sid_c, row_c in tap_raw_orb.items():
                orbits_by_sid[sid_c] = _normalize_orbit(row_c, tap_gs_plx.get(sid_c))

        if set(orbits_by_sid.keys()) != set(sids):
            raise ValueError(f"Incomplete orbital cohort: {len(orbits_by_sid)}/{len(sids)}")
        coords_by_sid = {sid_o: (o["ra"], o["dec"]) for sid_o, o in orbits_by_sid.items()}
    except Exception as orb_exc:
        return {"status": "ERROR", "cohort_accounting": disclaimer, "error": f"Orbit retrieval failed: {orb_exc}"}

    orbit_purity = evaluate_bit20_paired_orbit_purity(by_sid, orbits_by_sid, loo_leverage_max=LOO_LEVERAGE_MAX)
    paired_fit_inputs = orbit_purity.pop("_paired_fit_inputs", [])
    star_k1_map = orbit_purity.get("star_k1_map", {})
    star_k0_map = orbit_purity.get("star_k0_map", orbit_purity.get("star_k1_ast_min_map", {}))
    star_k_phot_map = orbit_purity.get("star_k_phot_map", {})

    # Deterministic 3-mode x 7-endpoint B=10,000 count-matched placebo suite on full cohort (RV-12..RV-14)
    placebo_10k_live: Optional[Dict[str, Any]] = (
        run_bit20_placebo_mc(
            paired_fit_inputs, b_plc=10000, seed=4242,
            modes=("uniform", "inverse_snr", "phase_matched"),
        )
        if disclaimer["run_scope"] == "full_public_cohort" and paired_fit_inputs
        else None
    )

    # Multi-route keyed VizieR external spectrograph query across ALL stars (3,285 keyed ledger under --all-public)
    viz_coords = {sid: coords_by_sid[sid] for sid in sids if sid in coords_by_sid}
    vizier_ruler = (
        query_harvard_vizier_external_rvs(
            viz_coords,
            by_sid,
            star_k1_map=star_k1_map,
            star_k1_ast_min_map=star_k0_map,
            star_k_phot_map=star_k_phot_map,
            radius_arcsec=3.5,
            timeout=min(max(timeout, 40.0), 60.0),
        )
        if viz_coords
        else {"n_stars_queried": 0, "n_stars_matched": 0, "n_vizier_errors": 0, "n_unresolved_keys": 0}
    )

    frac_t_joint = (n_t_b20_joint_valid / n_targets_with_rows) if n_targets_with_rows > 0 else 0.0
    frac_tr_joint = (tot_b20_valid_inv0 / tot_valid_inv0) if tot_valid_inv0 > 0 else 0.0
    tA3_ok = (len(table_a3_check) == 5) and all(r["exact_match"] for r in table_a3_check)

    # Live Table A4 worked-example triad RVS check (exact counts, Bit 54, strict median & SD, F30!)
    triad_ids = ("3968571844751543808", "816381168807542912", "3662313051317207808")
    table_a4_triad_check: Dict[str, Any] = {}
    triad_missing = [tid for tid in triad_ids if tid not in by_sid]
    triad_extra: Dict[str, List[Dict[str, Any]]] = {}
    if disclaimer["run_scope"] == "full_public_cohort" and triad_missing:
        try:
            triad_extra, _ = _stream_esa_cdn_parquet_for_ids(
                PUBLIC_ENDPOINTS["gaia_dr4_cdn_rvs_epoch_base"],
                triad_missing,
                (
                    "source_id", "transit_id", "obs_time_rv", "radial_velocity", "radial_velocity_error",
                    "expected_sig_to_noise", "rv_validity_flag", "rv_invalid_reason", "radial_velocity_status",
                ),
                timeout=timeout,
            )
        except Exception as tr_exc:
            table_a4_triad_check["error"] = str(tr_exc)
    if disclaimer["run_scope"] == "full_public_cohort" and "error" not in table_a4_triad_check:
        for tid in triad_ids:
            eps_t = by_sid.get(tid) or triad_extra.get(tid) or []
            n_val_t = n_b20_t = n_b54_t = n_incl_b20_removed = 0
            rvs_inclusive: List[float] = []
            rvs_strict: List[float] = []
            tids_inclusive: List[str] = []
            tids_strict: List[str] = []
            for ep in eps_t:
                vf = kit._parse_bool_strict(ep.get("rv_validity_flag"))
                inv = kit._parse_u64_strict(ep.get("rv_invalid_reason"), signed_width=64)
                st = kit._parse_u64_strict(ep.get("radial_velocity_status"), signed_width=64)
                rv = kit._finite(ep.get("radial_velocity"))
                rve = kit._finite(ep.get("radial_velocity_error"))
                snr = kit._finite(ep.get("expected_sig_to_noise"))
                ep_tid = kit.lossless_id(ep["transit_id"]) if ep.get("transit_id") is not None else None
                if st is not None and (st & kit.GAIA_RVS_STATUS_BIT54_ASTROMETRIC_CORRECTED):
                    n_b54_t += 1
                if vf is True and inv == 0 and st is not None and rv is not None:
                    n_val_t += 1
                    is_b20_t = bool(st & kit.GAIA_RVS_STATUS_BIT20_IS_AMBIGUOUS)
                    if is_b20_t:
                        n_b20_t += 1
                    # Jobs 21-22: removed cross-column (st & (1<<11)) bug; require positive finite rve, S/N>=5, Bit54==0!
                    if (
                        rve is not None
                        and rve > 0.0
                        and snr is not None
                        and snr >= 5.0
                        and not (st & kit.GAIA_RVS_STATUS_BIT54_ASTROMETRIC_CORRECTED)
                    ):
                        rvs_inclusive.append(rv)
                        if ep_tid is not None:
                            tids_inclusive.append(ep_tid)
                        if is_b20_t:
                            n_incl_b20_removed += 1
                        else:
                            rvs_strict.append(rv)
                            if ep_tid is not None:
                                tids_strict.append(ep_tid)
            med_incl = round(statistics.median(rvs_inclusive), 4) if rvs_inclusive else None
            sd_incl = round(statistics.stdev(rvs_inclusive), 4) if len(rvs_inclusive) >= 2 else None
            med_str = round(statistics.median(rvs_strict), 4) if rvs_strict else None
            sd_str = round(statistics.stdev(rvs_strict), 4) if len(rvs_strict) >= 2 else None
            table_a4_triad_check[tid] = {
                "n_total": len(eps_t),
                "n_valid_inv0": n_val_t,
                "n_bit20_valid_inv0": n_b20_t,
                "n_bit54_all": n_b54_t,
                "n_inclusive_snr5_no54": len(rvs_inclusive),
                "n_inclusive_bit20_removed": n_incl_b20_removed,
                "median_rv_inclusive_kms": med_incl,
                "sd_rv_inclusive_kms": sd_incl,
                "n_strict_snr5_no20_54": len(rvs_strict),
                "n_strict_snr5_no20_11_54": len(rvs_strict),  # backward-compatible key alias (fixed: no st Bit 11!)
                "median_rv_strict_kms": med_str,
                "sd_rv_strict_kms": sd_str,
                "median_strict_minus_inclusive_kms": round(med_str - med_incl, 4) if (med_str is not None and med_incl is not None) else None,
                "transit_ids_inclusive": sorted(tids_inclusive),
                "transit_ids_strict": sorted(tids_strict),
            }

    val_pub = p4.get("gaia_dr4_bit20_empirical_and_external_validation", {})
    recomputed = {
        "n_targets_with_rvs_rows": n_targets_with_rows,
        "per_transit": {
            "n_total_transits": tot_transits,
            "n_valid_true_finite_rv": tot_valid_fin,
            "n_valid_true_inv0_finite_rv": tot_valid_inv0,
            "n_bit20_all_transits": tot_b20_all,
            "n_bit20_and_valid_true_inv0": tot_b20_valid_inv0,
            "n_clean_bit20_0_valid_inv0": tot_valid_inv0 - tot_b20_valid_inv0,
            "frac_bit20_valid_of_all_valid": round(frac_tr_joint, 5),
            "ci95_bit20_valid_of_all_valid": clopper_pearson_ci95(tot_b20_valid_inv0, tot_valid_inv0),
            "n_inv2048_bitwise_all": tot_inv_bit11,
            "n_inv_any_nonzero_all": tot_inv_any,
            "n_bit54_all": tot_b54_all,
        },
        "per_target": {
            "n_targets_bit20_any_row": n_t_b20_any,
            "n_targets_any_valid_inv0": n_any_valid_inv0,
            "n_targets_paired_b20_and_cln": n_paired_valid_inv0,
            "n_targets_joint_bit20_valid_inv0": n_t_b20_joint_valid,
            "frac_targets_joint_bit20_valid_inv0": round(frac_t_joint, 5),
            "ci95_targets_joint_bit20_valid_inv0": clopper_pearson_ci95(n_t_b20_joint_valid, n_targets_with_rows),
        },
        "table_a3_five_star_flagship_check": {
            "n_checked": len(table_a3_check),
            "all_5_exact_match": tA3_ok,
            "stars": table_a3_check,
        },
        "table_a4_worked_triad_live_check": table_a4_triad_check,
        "placebo_10k_snr_weighted_live": placebo_10k_live,
        "paired_loo_keplerian_purity": {
            "orbit_backend": orbit_backend,
            "orbit_fallback_ids_count": len(orbit_fallback_ids),
            "orbit_fallback_ids": orbit_fallback_ids[:20],
            "orbit_cdn_meta": orbit_cdn_meta,
            "n_orbits_complete": len(orbits_by_sid),
            "n_missing_fm_ast": sum(kit._finite(o.get("fm_ast_msun")) is None for o in orbits_by_sid.values()),
            **orbit_purity,
        },
        "external_spectrograph_ruler_live": vizier_ruler,
        "upstream_raw_ca_ii_ledger_scope_note": (
            "Multiplicity ledger tests T08-T18 and T36 derive from the archived upstream raw Ca II IRT "
            "RvsEpochSpectrumGoldenSample spectral cohort and are explicitly NOT regenerated from "
            "scalar RvsEpochParametersSingle radial velocities here."
        ),
    }
    published = {
        "public_657_frac_bit20_valid_of_all_valid": round(3456.0 / 16013.0, 5),
        "public_657_frac_targets_joint_bit20_valid": round(443.0 / 657.0, 5),
        "historical_all_689_open_frac_bit20_valid_of_all_valid": pub_689["per_transit"]["frac_bit20_valid_of_all_valid_transits"],
        "historical_all_689_open_frac_targets_joint_bit20_valid": pub_689["per_target"]["frac_targets_joint_bit20_and_valid_true"],
        "pub_657_orbit_rms_before_after_kms": (
            val_pub.get("test_a_paired_loo_keplerian_and_purity", {})
            .get("before_vs_after_masking_bit20", {})
            .get("orbit_rms_median_kms_before_after")
        ),
        "pub_657_orbit_rms_improved_frac": (
            val_pub.get("test_a_paired_loo_keplerian_and_purity", {})
            .get("before_vs_after_masking_bit20", {})
            .get("orbit_rms_improved_frac")
        ),
        "pub_external_pooled_median_b20_vs_cln_kms": (
            val_pub.get("test_b_external_spectrograph_ruler", {})
            .get("pooled_all_matched_median_kms_b20_vs_cln")
        ),
    }
    deltas = {
        "delta_public_657_per_transit_joint_bit20_valid": round(frac_tr_joint - (3456.0 / 16013.0), 5) if disclaimer["run_scope"] == "full_public_cohort" else None,
        "delta_public_657_per_target_joint_bit20_valid": round(frac_t_joint - (443.0 / 657.0), 5) if disclaimer["run_scope"] == "full_public_cohort" else None,
        "historical_689_delta_per_transit_joint_bit20_valid": round(frac_tr_joint - pub_689["per_transit"]["frac_bit20_valid_of_all_valid_transits"], 5),
        "historical_689_delta_per_target_joint_bit20_valid": round(frac_t_joint - pub_689["per_target"]["frac_targets_joint_bit20_and_valid_true"], 5),
        "table_a3_all_5_exact_match": tA3_ok,
    }

    viz_unresolved = int(vizier_ruler.get("n_unresolved_keys", vizier_ruler.get("n_vizier_errors", 0)) or 0)
    checks: List[Dict[str, Any]] = [
        _make_bool_check("trap4_table_a3_all_5_exact_match", tA3_ok, len(table_a3_check)),
        _make_bool_check("trap4_all_queried_targets_fetched", n_targets_with_rows == len(sids), f"{n_targets_with_rows}/{len(sids)}"),
        _make_bool_check("trap4_all_orbits_complete_lossless_fm_ast", len(orbits_by_sid) == len(sids) and all(o.get("fm_ast_msun", 0.0) > 0.0 for o in orbits_by_sid.values()), len(orbits_by_sid)),
        _make_bool_check("trap4_keplerian_paired_stars_fitted_gt_0", orbit_purity.get("n_paired_stars_fitted", 0) > 0, orbit_purity.get("n_paired_stars_fitted", 0)),
        _make_bool_check("trap4_vizier_zero_errors", viz_unresolved == 0, viz_unresolved),
        (
            _make_unassessed_check("trap4_vizier_matched_gt_0", "UNRESOLVED_VIZIER_KEYS", {"n_unresolved_keys": viz_unresolved})
            if viz_unresolved > 0
            else _make_bool_check("trap4_vizier_matched_gt_0", (vizier_ruler.get("n_stars_matched") or 0) > 0, vizier_ruler.get("n_stars_matched"))
        ),
    ]
    if orbit_purity.get("n_paired_stars_fitted", 0) > 0:
        rms_ba = orbit_purity["orbit_rms_before_after_median_kms"]
        checks.append(_make_bool_check("trap4_orbit_rms_improves_after_masking", rms_ba[1] < rms_ba[0], rms_ba))
    if disclaimer["run_scope"] == "full_public_cohort":
        tol_med = PARITY_TOLERANCES["trap4_full_resid_med_kms_abs"]
        tol_ext = PARITY_TOLERANCES["trap4_full_ext_med_kms_abs"]
        med_r = orbit_purity.get("median_abs_resid_kms_b20_vs_cln_loo") or [None, None]
        tails = orbit_purity.get("extreme_tails", {})
        blind_loo = orbit_purity.get("label_blind_all_valid_loo", {})
        blind_gt5 = (blind_loo.get("extreme_tails") or {}).get("gt_5sigma_pred_se_h_lt_0p85", {})
        rms_ba = orbit_purity.get("orbit_rms_before_after_median_kms") or [None, None]
        brk = orbit_purity.get("broken_orbit_purity_cuts", {})
        cop = orbit_purity.get("cohort_outlier_purity", {})
        t4_ext = orbit_purity.get("outlier_transition_4way_all583", {}).get("fm_spec_ge_10_and_10x_ast", {})
        a1 = orbit_purity.get("a1_model_free_paired_observables", {})
        hi_snr = orbit_purity.get("high_snr_restricted_subset_snr_ge_5_err_le_10", {})
        pq_nat = orbit_purity.get("predictive_Q_55_45_n_cln_ge_8", {})
        pq_com = orbit_purity.get("predictive_Q_common_test_n_cln_ge_8", {})
        pq_v128 = orbit_purity.get("predictive_Q_common_v128_equal_epoch", {})
        sc_h85 = orbit_purity.get("star_cluster_gt5sigma_pred_h85_diff", {})

        def _tail_tuple(key: str) -> Tuple[Any, Any, Any, Any]:
            d = tails.get(key, {})
            return (d.get("b20_k"), d.get("b20_n"), d.get("cln_k"), d.get("cln_n"))

        def _p_lt(d: Dict[str, Any], key: str, cap: float) -> bool:
            pv = kit._finite(d.get(key))
            return pv is not None and pv < cap

        a1_err_m = a1.get("formal_rv_error_median_b20_vs_cln_kms") or [None, None]
        a1_snr_m = a1.get("expected_snr_median_cln_vs_b20") or [None, None]
        ws_tails = orbit_purity.get("within_star_stratified_tails", {})
        blind_tails = blind_loo.get("extreme_tails", {})
        blind_ws = blind_loo.get("within_star_stratified_tails", {})
        blind_ov = blind_loo.get("snr_and_phase_overlap_sensitivity", {})
        sdw_v128 = pq_v128.get("soft_downweighting_shared_scoring", {})
        # RV-23: call top-level production Table A4 triad verifier directly (zero inline partial check!)
        triad_verdict = check_table_a4_triad(table_a4_triad_check, TABLE_A4_TRIAD_EXPECTED)
        plc_modes = (placebo_10k_live or {}).get("modes") or {}
        plc_3modes_ok = (
            placebo_10k_live is not None
            and bool(placebo_10k_live.get("all_3_modes_present"))
            and all(
                isinstance(plc_modes.get(mk), dict)
                and isinstance((plc_modes[mk].get("endpoints_7") or {}).get("n_stars_rms_improved"), dict)
                and plc_modes[mk]["endpoints_7"]["n_stars_rms_improved"]["n_draws_ge_obs"] == 0
                and plc_modes[mk]["endpoints_7"]["cohort_median_rms_reduction_pct"]["n_draws_ge_obs"] == 0
                for mk in ("uniform", "inverse_snr", "phase_matched")
            )
        )
        wf_v128_sum = sum((pq_v128.get("attrition_waterfall_counts") or {}).values())
        checks.extend([
            _make_bool_check("trap4_table_a4_triad_3stars_exact", triad_verdict["passed"], triad_verdict),
            _make_bool_check("trap4_full_per_transit_joint_b20", (tot_b20_valid_inv0, tot_valid_inv0) == (3456, 16013), [tot_b20_valid_inv0, tot_valid_inv0]),
            _make_bool_check("trap4_full_per_target_joint_b20", (n_t_b20_joint_valid, n_targets_with_rows) == (443, 657), [n_t_b20_joint_valid, n_targets_with_rows]),
            _make_bool_check("trap4_full_transit_inventory", (tot_transits, tot_valid_inv0 - tot_b20_valid_inv0, n_any_valid_inv0, n_paired_valid_inv0) == (19408, 12557, 598, 433), [tot_transits, tot_valid_inv0 - tot_b20_valid_inv0, n_any_valid_inv0, n_paired_valid_inv0]),
            _make_abs_check("trap4_full_a1_err_med_b20", a1_err_m[0], 5.2075, 0.05),
            _make_abs_check("trap4_full_a1_err_med_cln", a1_err_m[1], 3.6340, 0.05),
            _make_abs_check("trap4_full_a1_snr_med_cln", a1_snr_m[0], 3.4175, 0.05),
            _make_abs_check("trap4_full_a1_snr_med_b20", a1_snr_m[1], 2.6231, 0.05),
            _make_bool_check("trap4_full_a1_433_formal_err_wilcoxon", a1.get("n_paired_stars_any") == 433 and _p_lt(a1.get("formal_rv_error_wilcoxon_b20_gt_cln", {}), "p_value", 1.0e-40), a1.get("formal_rv_error_wilcoxon_b20_gt_cln")),
            _make_bool_check("trap4_full_a1_433_expected_snr_wilcoxon", _p_lt(a1.get("expected_snr_wilcoxon_cln_gt_b20", {}), "p_value", 1.0e-40), a1.get("expected_snr_wilcoxon_cln_gt_b20")),
            _make_bool_check("trap4_full_paired_stars_391", orbit_purity.get("n_paired_stars_fitted") == 391, orbit_purity.get("n_paired_stars_fitted")),
            _make_bool_check("trap4_full_label_blind_loo_gt5sigma_exact", (blind_gt5.get("b20_k"), blind_gt5.get("b20_n"), blind_gt5.get("cln_k"), blind_gt5.get("cln_n")) == (73, 3116, 35, 8877), blind_gt5),
            _make_rel_check("trap4_full_blind_loo_gt5sig_ws_p", (blind_ws.get("gt_5sigma_pred_se_h_lt_0p85") or {}).get("within_star_exact", {}).get("p_one_sided_greater"), 3.86e-15, 0.02),
            _make_bool_check("trap4_full_blind_loo_gt20_exact", ((blind_tails.get("gt_20_kms") or {}).get("b20_k"), (blind_tails.get("gt_20_kms") or {}).get("b20_n"), (blind_tails.get("gt_20_kms") or {}).get("cln_k"), (blind_tails.get("gt_20_kms") or {}).get("cln_n")) == (291, 3116, 203, 8877), blind_tails.get("gt_20_kms")),
            _make_bool_check("trap4_full_blind_loo_gt50_exact", ((blind_tails.get("gt_50_kms") or {}).get("b20_k"), (blind_tails.get("gt_50_kms") or {}).get("b20_n"), (blind_tails.get("gt_50_kms") or {}).get("cln_k"), (blind_tails.get("gt_50_kms") or {}).get("cln_n")) == (80, 3116, 36, 8877), blind_tails.get("gt_50_kms")),
            _make_bool_check("trap4_full_blind_loo_gt100_exact", ((blind_tails.get("gt_100_kms") or {}).get("b20_k"), (blind_tails.get("gt_100_kms") or {}).get("b20_n"), (blind_tails.get("gt_100_kms") or {}).get("cln_k"), (blind_tails.get("gt_100_kms") or {}).get("cln_n")) == (36, 3116, 9, 8877), blind_tails.get("gt_100_kms")),
            _make_rel_check("trap4_full_blind_loo_gt20_ws_p", (blind_ws.get("gt_20_kms") or {}).get("within_star_exact", {}).get("p_one_sided_greater"), 5.44e-31, 0.02),
            _make_rel_check("trap4_full_blind_loo_gt50_ws_p", (blind_ws.get("gt_50_kms") or {}).get("within_star_exact", {}).get("p_one_sided_greater"), 3.29e-11, 0.02),
            _make_rel_check("trap4_full_blind_loo_gt100_ws_p", (blind_ws.get("gt_100_kms") or {}).get("within_star_exact", {}).get("p_one_sided_greater"), 1.77e-4, 0.02),
            _make_bool_check("trap4_full_blind_loo_overlap_exact", (blind_ov.get("overlap_b20_k"), blind_ov.get("overlap_b20_n"), blind_ov.get("overlap_cln_k"), blind_ov.get("overlap_cln_n")) == (44, 2325, 13, 4498), blind_ov),
            _make_bool_check("trap4_full_blind_loo_snr5_exact", ((blind_ws.get("snr_ge_5_gt_5sigma") or {}).get("b20_k"), (blind_ws.get("snr_ge_5_gt_5sigma") or {}).get("b20_n"), (blind_ws.get("snr_ge_5_gt_5sigma") or {}).get("cln_k"), (blind_ws.get("snr_ge_5_gt_5sigma") or {}).get("cln_n")) == (3, 110, 17, 1156), blind_ws.get("snr_ge_5_gt_5sigma")),
            _make_bool_check("trap4_full_oos_b20_transits_3117", orbit_purity.get("n_oos_b20_transits") == 3117, orbit_purity.get("n_oos_b20_transits")),
            _make_bool_check("trap4_full_loo_cln_transits_8865", orbit_purity.get("n_loo_cln_transits") == 8865, orbit_purity.get("n_loo_cln_transits")),
            _make_abs_check("trap4_full_med_abs_b20_4p64", med_r[0], 4.636, tol_med),
            _make_abs_check("trap4_full_med_abs_cln_2p56", med_r[1], 2.555, tol_med),
            _make_bool_check("trap4_full_star_med_wls_wilcoxon", _p_lt(orbit_purity.get("star_median_abs_resid_wls_wilcoxon", {}), "p_value", 1.0e-20), orbit_purity.get("star_median_abs_resid_wls_wilcoxon")),
            _make_bool_check("trap4_full_star_med_ols_wilcoxon", _p_lt(orbit_purity.get("star_median_abs_resid_ols_wilcoxon", {}), "p_value", 1.0e-18), orbit_purity.get("star_median_abs_resid_ols_wilcoxon")),
            _make_bool_check("trap4_full_gt5sigma_rv_exact", _tail_tuple("gt_5sigma_formal_rv_err") == (90, 3117, 54, 8865), list(_tail_tuple("gt_5sigma_formal_rv_err"))),
            _make_bool_check("trap4_full_gt5sigma_pred_exact", _tail_tuple("gt_5sigma_pred_se") == (67, 3117, 29, 8865), list(_tail_tuple("gt_5sigma_pred_se"))),
            _make_bool_check("trap4_full_gt5sigma_pred_h_aug_lt_0p85_exact", _tail_tuple("gt_5sigma_pred_se_h_aug_lt_0p85") == (67, 3110, 29, 8865), list(_tail_tuple("gt_5sigma_pred_se_h_aug_lt_0p85"))),
            _make_rel_check("trap4_full_ws_exact_p_gt5sig_h85", ws_tails.get("gt_5sigma_pred_se_h_aug_lt_0p85", {}).get("within_star_exact", {}).get("p_one_sided_greater"), 7.2209818588e-17, 0.01),
            _make_rel_check("trap4_full_ws_exact_p_gt20", ws_tails.get("gt_20_kms", {}).get("within_star_exact", {}).get("p_one_sided_greater"), 4.3046642959e-31, 0.01),
            _make_rel_check("trap4_full_ws_exact_p_gt50", ws_tails.get("gt_50_kms", {}).get("within_star_exact", {}).get("p_one_sided_greater"), 1.5560597345e-11, 0.01),
            _make_rel_check("trap4_full_ws_exact_p_gt100", ws_tails.get("gt_100_kms", {}).get("within_star_exact", {}).get("p_one_sided_greater"), 0.001900146, 0.01),
            _make_bool_check("trap4_full_star_cluster_gt5sig_h85_wilcoxon", _p_lt(sc_h85.get("wilcoxon_greater", {}), "p_value", 1.0e-8), sc_h85),
            _make_bool_check("trap4_full_gt20_kms_exact", _tail_tuple("gt_20_kms") == (306, 3117, 210, 8865), list(_tail_tuple("gt_20_kms"))),
            _make_bool_check("trap4_full_gt50_kms_exact", _tail_tuple("gt_50_kms") == (91, 3117, 41, 8865), list(_tail_tuple("gt_50_kms"))),
            _make_bool_check("trap4_full_gt100_kms_exact", _tail_tuple("gt_100_kms") == (39, 3117, 12, 8865), list(_tail_tuple("gt_100_kms"))),
            _make_bool_check("trap4_full_high_snr_counts_97_1593", (hi_snr.get("n_b20"), hi_snr.get("n_cln")) == (97, 1593), [hi_snr.get("n_b20"), hi_snr.get("n_cln")]),
            _make_bool_check("trap4_full_high_snr_subset_mwu", _p_lt(hi_snr.get("abs_resid_mwu", {}), "p_value", 1.0e-5), hi_snr.get("abs_resid_mwu")),
            _make_bool_check("trap4_full_rms_improved_309", orbit_purity.get("n_stars_rms_improved") == 309, orbit_purity.get("n_stars_rms_improved")),
            _make_abs_check("trap4_full_rms_before_5p44", rms_ba[0], 5.4396, tol_med),
            _make_abs_check("trap4_full_rms_after_3p78", rms_ba[1], 3.7841, tol_med),
            _make_bool_check("trap4_full_rms_wls_wilcoxon", _p_lt(orbit_purity.get("orbit_rms_wls_wilcoxon_before_gt_after", {}), "p_value", 1.0e-35), orbit_purity.get("orbit_rms_wls_wilcoxon_before_gt_after")),
            _make_bool_check("trap4_full_rms_ols_wilcoxon", _p_lt(orbit_purity.get("orbit_rms_ols_wilcoxon_before_gt_after", {}), "p_value", 1.0e-35), orbit_purity.get("orbit_rms_ols_wilcoxon_before_gt_after")),
            _make_bool_check("trap4_full_chi2_wilcoxon", _p_lt(orbit_purity.get("chi2_nu_wilcoxon_before_gt_after", {}), "p_value", 1.0e-9), orbit_purity.get("chi2_nu_wilcoxon_before_gt_after")),
            _make_bool_check(
                "trap4_full_predictive_q_native_and_common_exact",
                (
                    pq_v128.get("n_stars") == 364
                    and pq_v128.get("n_improved") == 144
                    and pq_v128.get("n_worse") == 206
                    and pq_v128.get("n_ties") == 14
                    and wf_v128_sum == 391
                ),
                {
                    "v128_n_stars": pq_v128.get("n_stars"),
                    "v128_imp_wor_tie": [pq_v128.get("n_improved"), pq_v128.get("n_worse"), pq_v128.get("n_ties")],
                    "v128_waterfall": pq_v128.get("attrition_waterfall_counts"),
                },
            ),
            _make_bool_check(
                "trap4_full_soft_downweighting_shared_scoring_exact",
                (
                    sdw_v128.get("n_structural_ties_zero_tr_b20") == 14
                    and sdw_v128.get("inflate_err_1p5x_vs_excise", {}).get("n_gt") == 213
                    and sdw_v128.get("inflate_err_2p0x_vs_excise", {}).get("n_gt") == 217
                    and sdw_v128.get("quad_jitter_5kms_vs_excise", {}).get("n_gt") == 210
                ),
                sdw_v128,
            ),
            _make_bool_check(
                "trap4_full_placebo_10k_3modes_zero_exceedances",
                plc_3modes_ok,
                {k: (plc_modes.get(k) or {}).get("endpoints_7") for k in ("uniform", "inverse_snr", "phase_matched")},
            ),
            _make_bool_check("trap4_full_broken_rms20_exact", (brk.get("orbit_rms_gt_20_kms", {}).get("before_count"), brk.get("orbit_rms_gt_20_kms", {}).get("after_count")) == (25, 10), brk.get("orbit_rms_gt_20_kms")),
            _make_bool_check("trap4_full_broken_chi2_5_exact", (brk.get("orbit_chi2_nu_gt_5", {}).get("before_count"), brk.get("orbit_chi2_nu_gt_5", {}).get("after_count")) == (22, 8), brk.get("orbit_chi2_nu_gt_5")),
            _make_bool_check("trap4_full_broken_chi2_3_exact", (brk.get("orbit_chi2_nu_gt_3", {}).get("before_count"), brk.get("orbit_chi2_nu_gt_3", {}).get("after_count")) == (61, 22), brk.get("orbit_chi2_nu_gt_3")),
            _make_bool_check(
                "trap4_full_outlier_4way_refit_exact",
                (
                    t4_ext.get("base_out_lost_lt6"),
                    t4_ext.get("base_out_cleared"),
                    t4_ext.get("base_out_retained"),
                    t4_ext.get("base_cln_newly_out"),
                    t4_ext.get("base_cln_stayed_cln"),
                ) == (7, 0, 2, 1, 543) and t4_ext.get("newly_triggered_sids") == ["2205070917407893120"],
                t4_ext,
            ),
            _make_bool_check(
                "trap4_full_scalar_cohort_outlier_purity_exact",
                (
                    cop.get("extreme_fm_outliers_before"),
                    cop.get("extreme_fm_outliers_after"),
                    cop.get("refitted_outliers_after_total"),
                    cop.get("refitted_clean_after_total"),
                ) == (9, 2, 3, 543),
                cop,
            ),
        ])
        # NET-01: Every external VizieR parity check depends STRICTLY on complete live 3,285-key resolution!
        ext_check_names = (
            "trap4_full_vizier_3285_keys_complete",
            "trap4_full_vizier_inventory_exact",
            "trap4_full_ext_med_b20_10p34",
            "trap4_full_ext_med_cln_6p71",
            "trap4_full_ext_paired35_mwu",
            "trap4_full_ext_nonlrs_mwu",
            "trap4_full_ext_excess_14_286_vs_11_1273_exact",
            "trap4_full_ext_ws_exact_p_one",
            "trap4_full_ext_strict_2arm_mrs_exact",
            "trap4_full_ext_ast_only_k1_exact",
            "trap4_full_ext_excess_paired35_p_lt_1e-3",
            "trap4_full_ext_star_level_exact_wilcoxon_lt_0p02",
            "trap4_full_ext_gt50_6_286_vs_4_1273_exact",
            "trap4_full_persurvey_APOGEE_DR17_b20_gt_cln",
            "trap4_full_persurvey_GALAH_DR3_b20_gt_cln",
            "trap4_full_persurvey_LAMOST_DR7_MRS_b20_gt_cln",
            "trap4_full_persurvey_LAMOST_DR7_LRS_b20_gt_cln",
        )
        if viz_unresolved > 0:
            for ecn in ext_check_names:
                checks.append(_make_unassessed_check(
                    ecn, "UNRESOLVED_VIZIER_KEYS",
                    {"n_unresolved_keys": viz_unresolved, "ledger": vizier_ruler.get("key_ledger_summary")},
                ))
        else:
            ext_amp = vizier_ruler.get("excess_gt_max_20_2K1", {})
            ext_amp_p = vizier_ruler.get("excess_gt_max_20_2K1_paired", {})
            ext_50 = vizier_ruler.get("excess_gt_50_kms", {})
            p35 = vizier_ruler.get("paired_35_subset", {})
            nlrs = vizier_ruler.get("high_precision_non_lrs_subset", {})
            ps_live = vizier_ruler.get("per_survey_breakdown_exploratory", {})
            t4_s2a = vizier_ruler.get("strict_two_arm_mrs_sensitivity") or {}
            t4_ak1 = vizier_ruler.get("astrometry_only_k1_min_sensitivity") or {}
            kls = vizier_ruler.get("key_ledger_summary") or {}
            checks.extend([
                _make_bool_check("trap4_full_vizier_3285_keys_complete", kls.get("n_required_keys") == 3285 and kls.get("n_unresolved_keys") == 0, kls),
                _make_bool_check("trap4_full_vizier_inventory_exact", (vizier_ruler.get("n_stars_queried"), vizier_ruler.get("n_stars_matched"), vizier_ruler.get("n_paired_stars")) == (657, 49, 35), [vizier_ruler.get("n_stars_queried"), vizier_ruler.get("n_stars_matched"), vizier_ruler.get("n_paired_stars")]),
                _make_abs_check("trap4_full_ext_med_b20_10p34", vizier_ruler.get("pooled_b20_median_abs_diff_kms"), 10.3431, tol_ext),
                _make_abs_check("trap4_full_ext_med_cln_6p71", vizier_ruler.get("pooled_cln_median_abs_diff_kms"), 6.7126, tol_ext),
                _make_bool_check("trap4_full_ext_paired35_mwu", _p_lt(p35.get("mwu_b20_gt_cln", {}), "p_value", 1.0e-4), p35.get("mwu_b20_gt_cln")),
                _make_bool_check("trap4_full_ext_nonlrs_mwu", nlrs.get("n_stars_matched") == 22 and nlrs.get("n_paired_stars") == 15 and _p_lt(nlrs.get("mwu_b20_gt_cln", {}), "p_value", 1.0e-4), nlrs),
                _make_bool_check("trap4_full_ext_excess_14_286_vs_11_1273_exact", (ext_amp.get("b20_k"), ext_amp.get("b20_n"), ext_amp.get("cln_k"), ext_amp.get("cln_n")) == (14, 286, 11, 1273), ext_amp),
                _make_rel_check("trap4_full_ext_ws_exact_p_one", (ext_amp_p.get("within_star_exact_hypergeom") or {}).get("p_one_sided_greater"), 0.0035508059, 0.01),
                _make_bool_check("trap4_full_ext_strict_2arm_mrs_exact", (t4_s2a.get("n_stars_matched"), t4_s2a.get("n_paired_stars"), t4_s2a.get("b20_k"), t4_s2a.get("cln_k")) == (48, 34, 6, 2), t4_s2a),
                _make_bool_check("trap4_full_ext_ast_only_k1_exact", (t4_ak1.get("b20_k"), t4_ak1.get("b20_n"), t4_ak1.get("cln_k"), t4_ak1.get("cln_n")) == (14, 286, 11, 1273), t4_ak1),
                _make_bool_check("trap4_full_ext_excess_paired35_p_lt_1e-3", _p_lt(ext_amp_p, "fisher_p_greater", 1.0e-3), ext_amp_p),
                _make_bool_check("trap4_full_ext_star_level_exact_wilcoxon_lt_0p02", _p_lt(ext_amp_p.get("star_cluster_d_i_wilcoxon_greater") or {}, "p_value", 0.02), ext_amp_p.get("star_cluster_d_i_wilcoxon_greater")),
                _make_bool_check("trap4_full_ext_gt50_6_286_vs_4_1273_exact", (ext_50.get("b20_k"), ext_50.get("b20_n"), ext_50.get("cln_k"), ext_50.get("cln_n")) == (6, 286, 4, 1273), ext_50),
            ])
            for sv_key in ("APOGEE_DR17", "GALAH_DR3", "LAMOST_DR7_MRS", "LAMOST_DR7_LRS"):
                sv_d = ps_live.get(sv_key, {})
                bm_sv, cm_sv = sv_d.get("b20_median_abs_diff_kms"), sv_d.get("cln_median_abs_diff_kms")
                checks.append(_make_bool_check(
                    f"trap4_full_persurvey_{sv_key}_b20_gt_cln",
                    (bm_sv is not None and cm_sv is not None and bm_sv > cm_sv),
                    [bm_sv, cm_sv],
                ))
    parity = evaluate_parity_checks(checks)
    # NET-01 / NET-12: Distinguish genuine numerical parity mismatch (FAILED_PARITY, exit 3)
    # from unresolved VizieR outage (ERROR, exit 1)!
    non_outage_failed = [
        c["name"] for c in checks
        if (not c.get("passed")) and c.get("status") != "UNASSESSED" and c["name"] != "trap4_vizier_zero_errors"
    ]
    if non_outage_failed:
        t4_status = "FAILED_PARITY"
    elif viz_unresolved > 0 or parity["n_unassessed"] > 0:
        t4_status = "ERROR"
    elif parity["all_passed"]:
        t4_status = "OK"
    else:
        t4_status = "FAILED_PARITY"
    return {
        "status": t4_status,
        "cohort_accounting": disclaimer,
        "cdn_streaming": cdn_meta,
        "recomputed": recomputed,
        "published_schema_v3": published,
        "deltas": deltas,
        "parity_checks": parity,
    }


def _stream_ztf_s3_dr24_exp320253966(
    repo_root: Path,
    timeout: float = 65.0,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """
    Stream all 19 exact public ZTF DR24 light curves (target 623205400006013 + 18 same-CCD
    field=623 rcid=19 zr peers) LIVE from official NASA/IPAC AWS S3 ZTF DR24 HATS Parquet
    via targeted HTTP Range requests across the 6 exact (Npix, row_group) chunks, and fit
    the 2D spatial extinction LOO plane directly from live archive photometry.
    """
    import pyarrow as pa  # type: ignore[import-not-found]
    import pyarrow.compute as pc  # type: ignore[import-not-found]
    import pyarrow.parquet as pq  # type: ignore[import-not-found]

    sel_path = repo_root / "data" / "ztf_dr24_exp320253966_selectors_v1.json"
    if not sel_path.exists():
        raise FileNotFoundError(f"Missing public ZTF selector file: {sel_path}")
    sel = kit._load_json_strict(str(sel_path))
    target_oid = kit.lossless_id(sel["target_oid"])
    peer_oids = [kit.lossless_id(x) for x in sel["peer_oids_18"]]
    if len(peer_oids) != 18:
        raise ValueError(f"Expected 18 ZTF peer OIDs in selector file, found {len(peer_oids)}")
    want_oids = {target_oid} | set(peer_oids)
    want_ints = sorted(int(x) for x in want_oids)
    event_hmjd = float(sel["event_hmjd"])
    event_tol = float(sel["event_hmjd_tol_d"])
    excl_half = float(sel["baseline_exclude_half_window_d"])
    s3_base = PUBLIC_ENDPOINTS["irsa_ztf_s3_dr24_lc_hats_base"].rstrip("/")

    # Fetch Parquet footers once per unique partition file (4 tiny files), then stream 6 row groups in parallel
    part_entries = list(sel["aws_s3_hats_lc_partitions"])
    footer_cache: Dict[str, Tuple[str, int, List[Tuple[int, bytes]], Any]] = {}

    def _fetch_footer(rel_key: str) -> Tuple[str, str, int, List[Tuple[int, bytes]], Any]:
        pq_url = f"{s3_base}/{rel_key.lstrip('/')}"
        fsize = _head_file_size(pq_url, timeout=min(timeout, 30.0))
        tl = min(fsize, 262144)
        tail = _http_range_get_with_mirror(pq_url, fsize - tl, fsize - 1, timeout=min(timeout, 30.0), total=fsize)
        if len(tail) < 8 or tail[-4:] != b"PAR1":
            raise ValueError(f"Invalid Parquet tail magic from {pq_url}")
        fl = struct.unpack("<I", tail[-8:-4])[0]
        fstart = fsize - 8 - fl
        if fstart < 0:
            raise ValueError(f"Invalid Parquet footer length {fl} for {pq_url}")
        if fstart < fsize - tl:
            spans = [(fstart, _http_range_get_with_mirror(pq_url, fstart, fsize - 1, timeout=min(timeout, 30.0), total=fsize))]
        else:
            spans = [(fsize - tl, tail)]
        pf = pq.ParquetFile(SparseMemFile(fsize, spans), pre_buffer=False)
        return rel_key, pq_url, fsize, spans, pf.metadata

    with concurrent.futures.ThreadPoolExecutor(max_workers=min(4, max(1, len(part_entries)))) as pool:
        for rk, pq_url, fsize, spans, md_file in pool.map(lambda p: _fetch_footer(str(p["rel_key"])), part_entries):
            footer_cache[rk] = (pq_url, fsize, spans, md_file)

    rg_tasks: List[Tuple[str, int]] = []
    for p in part_entries:
        rk = str(p["rel_key"])
        for rg in p["row_groups"]:
            rg_tasks.append((rk, int(rg)))

    want_pa = pa.array(want_ints, type=pa.int64())

    def _read_rg_chunk(task: Tuple[str, int]) -> Tuple[List[Dict[str, Any]], int]:
        rk, rg = task
        pq_url, fsize, base_spans, md_file = footer_cache[rk]
        md = md_file.row_group(rg)
        bytes_dl = 0

        def _col_ranges(col_indices: Sequence[int]) -> List[Tuple[int, int]]:
            rngs: List[Tuple[int, int]] = []
            for ci in col_indices:
                cc = md.column(ci)
                offs = [cc.data_page_offset] + (
                    [cc.dictionary_page_offset] if cc.has_dictionary_page and cc.dictionary_page_offset else []
                )
                lo = min(offs)
                rngs.append((lo, lo + cc.total_compressed_size - 1))
            return coalesce_ranges(rngs)

        # Stage 1: fetch objectid/objra/objdec (~1 MB) to check membership
        id_names = ("objectid", "objra", "objdec")
        id_idx = [c for c in range(md.num_columns) if md.column(c).path_in_schema in id_names]
        if len(id_idx) < 3:
            raise ValueError(f"Missing required ZTF HATS columns in {rk} rg={rg}")
        spans = list(base_spans)
        for a, b in _col_ranges(id_idx):
            blob = _http_range_get_with_mirror(pq_url, a, b, timeout=timeout, total=fsize)
            bytes_dl += len(blob)
            spans.append((a, blob))
        pf_id = pq.ParquetFile(SparseMemFile(fsize, spans), pre_buffer=False)
        tid = pf_id.read_row_group(rg, columns=list(id_names), use_threads=False)
        mask = pc.is_in(tid["objectid"], value_set=want_pa)
        if not pc.any(mask).as_py():
            return [], bytes_dl

        # Stage 2: fetch only lightcurve hmjd/mag/magerr/catflags columns for this row group
        lc_idx = [
            c for c in range(md.num_columns)
            if md.column(c).path_in_schema.startswith("lightcurve.")
            and any(
                f".{tok}." in md.column(c).path_in_schema or md.column(c).path_in_schema.endswith(f".{tok}")
                for tok in ("hmjd", "mag", "magerr", "catflags")
            )
        ]
        if len(lc_idx) < 4:
            raise ValueError(f"Missing required ZTF lightcurve sub-columns in {rk} rg={rg}")
        for a, b in _col_ranges(lc_idx):
            blob = _http_range_get_with_mirror(pq_url, a, b, timeout=timeout, total=fsize)
            bytes_dl += len(blob)
            spans.append((a, blob))
        pf_lc = pq.ParquetFile(SparseMemFile(fsize, spans), pre_buffer=False)
        tlc = pf_lc.read_row_group(
            rg,
            columns=[
                "objectid",
                "objra",
                "objdec",
                "lightcurve.hmjd",
                "lightcurve.mag",
                "lightcurve.magerr",
                "lightcurve.catflags",
            ],
            use_threads=False,
        ).filter(mask).to_pydict()

        rows_out: List[Dict[str, Any]] = []
        for i in range(len(tlc["objectid"])):
            oid = kit.lossless_id(tlc["objectid"][i])
            ra_v = float(tlc["objra"][i])
            dec_v = float(tlc["objdec"][i])
            lc = tlc["lightcurve"][i]
            hmjd, mag, err, cf = lc["hmjd"], lc["mag"], lc["magerr"], lc["catflags"]
            if not hmjd:
                continue
            hits = [
                k for k, t in enumerate(hmjd)
                if t is not None and abs(float(t) - event_hmjd) <= event_tol
            ]
            if not hits:
                continue
            clean_hits = [
                k for k in hits
                if cf[k] is not None and int(cf[k]) == 0 and mag[k] is not None and err[k] is not None
            ]
            if len(clean_hits) != 1:
                raise ValueError(f"Expected 1 clean ZTF exposure hit at hmjd={event_hmjd} for OID {oid}, got {len(clean_hits)}")
            k_ev = clean_hits[0]
            ev_m = float(mag[k_ev])
            ev_e = float(err[k_ev])
            if not (math.isfinite(ev_m) and math.isfinite(ev_e) and ev_e > 0.0):
                continue
            if not (len(hmjd) == len(mag) == len(err) == len(cf)):
                raise ValueError(f"Mismatched ZTF lightcurve array lengths for OID {oid}")
            clean_m = [
                float(mv)
                for t, mv, c in zip(hmjd, mag, cf, strict=True)
                if c is not None and int(c) == 0 and t is not None
                and abs(float(t) - event_hmjd) > excl_half
                and mv is not None and math.isfinite(float(mv))
            ]
            if len(clean_m) < 200:
                continue
            med = float(statistics.median(clean_m))
            rows_out.append({
                "oid": oid,
                "ra": ra_v,
                "dec": dec_v,
                "baseline_median_mag": med,
                "event_mag": ev_m,
                "delta_mag": ev_m - med,
                "mag_err": max(0.005, ev_e),
                "n_clean_baseline_epochs": len(clean_m),
            })
        return rows_out, bytes_dl

    found: Dict[str, Dict[str, Any]] = {}
    total_bytes = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(6, max(1, len(rg_tasks)))) as pool:
        for chunk_rows, chunk_bytes in pool.map(_read_rg_chunk, rg_tasks):
            total_bytes += chunk_bytes
            for r in chunk_rows:
                if r["oid"] in found:
                    raise RuntimeError(f"Duplicate ZTF OID {r['oid']} encountered across HATS partitions")
                found[r["oid"]] = r

    if target_oid not in found:
        raise RuntimeError(f"Target ZTF OID {target_oid} not recovered at hmjd={event_hmjd} from AWS S3 DR24 HATS")
    missing_peers = [p for p in peer_oids if p not in found]
    if missing_peers:
        raise RuntimeError(f"Missing {len(missing_peers)}/18 ZTF DR24 peer OIDs from AWS S3 HATS: {missing_peers[:4]}")

    tgt = found[target_oid]
    ra0, dec0 = tgt["ra"], tgt["dec"]
    cosd = math.cos(math.radians(dec0))
    # Affine-invariant tangent-plane coordinates in ZTF pixel scale (1.012 arcsec/px)
    peers_s3_plane: List[Dict[str, Any]] = []
    for p_oid in peer_oids:
        b = found[p_oid]
        dx_px = -((b["ra"] - ra0) * cosd * 3600.0) / 1.012
        dy_px = ((b["dec"] - dec0) * 3600.0) / 1.012
        peers_s3_plane.append({
            "x": dx_px,
            "y": dy_px,
            "delta_mag": b["delta_mag"],
            "mag_err": b["mag_err"],
        })

    plane_fit = kit.calibrate_ztf_2d_spatial_plane_loo(
        target_ccd_xy_px=(0.0, 0.0),
        target_delta_mag=tgt["delta_mag"],
        target_mag_err=tgt["mag_err"],
        peers_xy=peers_s3_plane,
    )
    meta = {
        "source": "NASA/IPAC AWS S3 ZTF DR24 HATS Parquet (ipac-irsa-ztf)",
        "n_partitions": len(part_entries),
        "n_row_groups": len(rg_tasks),
        "n_oids_recovered": 1 + len(peer_oids),
        "streamed_mb_ram": round(total_bytes / 1.0e6, 2),
        "target_oid": target_oid,
        "target_delta_mag": round(tgt["delta_mag"], 6),
        "target_mag_err": round(tgt["mag_err"], 6),
        "target_n_clean_baseline_epochs": tgt["n_clean_baseline_epochs"],
    }
    return plane_fit, meta


def _fetch_ztf_irsa_lightcurve_api_exp320253966(
    repo_root: Path,
    timeout: float = 65.0,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """
    Secondary live ZTF DR24 mirror using the official IRSA Lightcurve CSV API
    (https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?ID=<oid>&FORMAT=CSV)
    when AWS S3 HATS Parquet is unreachable, before falling back to DEGRADED_FALLBACK (F09).
    """
    sel_path = repo_root / "data" / "ztf_dr24_exp320253966_selectors_v1.json"
    if not sel_path.exists():
        raise FileNotFoundError(f"Missing public ZTF selector file: {sel_path}")
    sel = kit._load_json_strict(str(sel_path))
    target_oid = kit.lossless_id(sel["target_oid"])
    peer_oids = [kit.lossless_id(x) for x in sel["peer_oids_18"]]
    if len(peer_oids) != 18:
        raise ValueError(f"Expected 18 ZTF peer OIDs in selector file, found {len(peer_oids)}")
    all_oids = [target_oid] + peer_oids
    event_hmjd = float(sel["event_hmjd"])
    event_tol = float(sel["event_hmjd_tol_d"])
    excl_half = float(sel["baseline_exclude_half_window_d"])
    api_base = PUBLIC_ENDPOINTS["irsa_ztf_lightcurve_api"]

    # Fetch exact RA/Dec coordinates for all 19 OIDs from IRSA TAP ztf_objects_dr24
    tap_coords_rows = query_irsa_tap_dicts(
        f"SELECT oid, ra, dec FROM ztf_objects_dr24 WHERE oid IN ({', '.join(all_oids)})",
        timeout=timeout,
    )
    coords_map: Dict[str, Tuple[float, float]] = {}
    for row in tap_coords_rows:
        oid_k = kit.lossless_id(row["oid"])
        ra_v = kit._finite(row.get("ra"))
        dec_v = kit._finite(row.get("dec"))
        if ra_v is None or dec_v is None:
            raise ValueError(f"Non-finite coordinates for ZTF OID {oid_k}")
        coords_map[oid_k] = (ra_v, dec_v)
    if set(coords_map.keys()) != set(all_oids):
        raise RuntimeError(f"Incomplete IRSA TAP coordinate lookup: {len(coords_map)}/{len(all_oids)}")

    def _fetch_one_oid(oid: str) -> Tuple[Dict[str, Any], int]:
        qs = urllib.parse.urlencode({"ID": oid, "FORMAT": "CSV"})
        txt = _http_get_text(f"{api_base}?{qs}", timeout=timeout, retries=3)
        rows = _parse_strict_csv_dicts(txt, f"IRSA_ZTF_LC/{oid}")
        clean_hits: List[Tuple[float, float]] = []
        clean_m: List[float] = []
        for r in rows:
            t_v = kit._finite(r.get("hmjd"))
            m_v = kit._finite(r.get("mag"))
            e_v = kit._finite(r.get("magerr"))
            cf_v = kit._parse_u64_strict(r.get("catflags"))
            if t_v is None or m_v is None or e_v is None or cf_v is None or cf_v != 0:
                continue
            if abs(t_v - event_hmjd) <= event_tol:
                if e_v > 0.0:
                    clean_hits.append((m_v, e_v))
            elif abs(t_v - event_hmjd) > excl_half:
                clean_m.append(m_v)
        if len(clean_hits) != 1:
            raise ValueError(f"IRSA ZTF LC API expected 1 clean hit at hmjd={event_hmjd} for {oid}, got {len(clean_hits)}")
        if len(clean_m) < 200:
            raise ValueError(f"IRSA ZTF LC API insufficient clean baseline epochs ({len(clean_m)}) for {oid}")
        ev_m, ev_e = clean_hits[0]
        med = float(statistics.median(clean_m))
        ra_v, dec_v = coords_map[oid]
        return {
            "oid": oid,
            "ra": ra_v,
            "dec": dec_v,
            "baseline_median_mag": med,
            "event_mag": ev_m,
            "delta_mag": ev_m - med,
            "mag_err": max(0.005, ev_e),
            "n_clean_baseline_epochs": len(clean_m),
        }, len(txt.encode("utf-8"))

    found: Dict[str, Dict[str, Any]] = {}
    total_bytes = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for rec, nbytes in pool.map(_fetch_one_oid, all_oids):
            found[rec["oid"]] = rec
            total_bytes += nbytes

    tgt = found[target_oid]
    ra0, dec0 = tgt["ra"], tgt["dec"]
    cosd = math.cos(math.radians(dec0))
    peers_plane = [
        {
            "x": -((found[p]["ra"] - ra0) * cosd * 3600.0) / 1.012,
            "y": ((found[p]["dec"] - dec0) * 3600.0) / 1.012,
            "delta_mag": found[p]["delta_mag"],
            "mag_err": found[p]["mag_err"],
        }
        for p in peer_oids
    ]
    plane_fit = kit.calibrate_ztf_2d_spatial_plane_loo(
        target_ccd_xy_px=(0.0, 0.0),
        target_delta_mag=tgt["delta_mag"],
        target_mag_err=tgt["mag_err"],
        peers_xy=peers_plane,
    )
    meta = {
        "source": "IRSA ZTF Lightcurve CSV API mirror (nph_light_curves)",
        "n_oids_recovered": len(found),
        "downloaded_mb_ram": round(total_bytes / 1.0e6, 2),
        "target_oid": target_oid,
        "target_delta_mag": round(tgt["delta_mag"], 6),
        "target_mag_err": round(tgt["mag_err"], 6),
        "target_n_clean_baseline_epochs": tgt["n_clean_baseline_epochs"],
    }
    return plane_fit, meta


def reproduce_trap5_live(
    ev: Dict[str, Any],
    repo_root: Path,
    timeout: float = 45.0,
) -> Dict[str, Any]:
    """
    Live Trap 5 reproduction (fail-closed + explicit DEGRADED_FALLBACK):
      - ZTF DR24: live IRSA IBE metadata + IRSA TAP ztf_objects_dr24 + live 19-OID
        (target + 18 exact same-CCD peers) NASA/IPAC AWS S3 ZTF DR24 HATS Parquet 2D LOO
        spatial extinction plane. If live S3 streaming fails and fixture fallback is used,
        status is DEGRADED_FALLBACK (exit 4, NEVER OK!).
      - unWISE W3: live IRSA AllWISE TAP + live unwise.me AllWISE W3 FITS/invvar on exact J2010.5
        PM-propagated target + VHS DR5 galaxy coordinates on 17x17 cutout -> exact 675-config parity!
    """
    deps, err = _require_optional_deps(("numpy", "astropy", "pyarrow"))
    if err:
        return {"status": "MISSING_OPTIONAL_DEPENDENCY", "error": err}
    np = deps["numpy"]
    from astropy.io import fits  # type: ignore[import-not-found]
    from astropy.wcs import WCS  # type: ignore[import-not-found]

    p5 = ev["pillars"]["pillar_5_cross_survey_spoc_ztf_2d_loo_and_unwise_w3_budget"]
    pub_ztf = p5["ztf_2d_spatial_extinction_plane_loo_closure_w13"]
    pub_w3 = p5["unwise_w3_675config_4factor_uncertainty_budget_w18"]
    out: Dict[str, Any] = {}
    checks: List[Dict[str, Any]] = []
    had_error = False
    had_fallback = False

    # --- 5A. Live ZTF DR24 IBE metadata + ztf_objects_dr24 + AWS S3 HATS 2D LOO plane ---
    t_ztf = PUBLIC_TARGETS["trap5_ztf_plane"]
    ztf_res: Dict[str, Any] = {}
    try:
        ibe_q = urllib.parse.urlencode({
            "POS": f"{t_ztf['ra_deg']:.6f},{t_ztf['dec_deg']:.6f}",
            "WHERE": f"expid={t_ztf['ztf_expid']}",
            "COLUMNS": "filefracday,field,ccdid,qid,filtercode,imgtypecode,infobits,seeing,expid",
            "ct": "csv",
        })
        ibe_txt = _http_get_text(f"{PUBLIC_ENDPOINTS['irsa_ztf_ibe_search']}?{ibe_q}", timeout=max(timeout, 65.0))
        csv_rows = _parse_strict_csv_dicts(ibe_txt, "IRSA_ZTF_IBE")
        if csv_rows and "infobits" in csv_rows[0]:
            r0 = csv_rows[0]
            ffd = str(r0["filefracday"]).strip()
            fld = int(r0["field"])
            ccd = int(r0["ccdid"])
            qid = int(r0["qid"])
            flt = str(r0["filtercode"]).strip()
            infob = int(r0["infobits"])
            see = float(r0["seeing"])
            eid = str(r0["expid"]).strip()
            ztf_res["live_ibe_metadata"] = {
                "status": "OK",
                "filefracday": ffd,
                "field": fld,
                "ccdid": ccd,
                "qid": qid,
                "filtercode": flt,
                "infobits": infob,
                "seeing_arcsec": see,
                "expid": eid,
                "infobits_ge_2pow25": infob >= kit.ZTF_DR24_BAD_INFOBITS_MIN,
            }
            checks.append(_make_bool_check(
                "ztf_live_ibe_exact_exposure",
                (
                    infob == 33554433
                    and eid == t_ztf["ztf_expid"]
                    and fld == 623
                    and ccd == 5
                    and qid == 4
                    and flt == "zr"
                ),
                [infob, eid, fld, ccd, qid, flt],
            ))
        else:
            ztf_res["live_ibe_metadata"] = {"status": "NO_ROWS"}
            checks.append(_make_bool_check("ztf_live_ibe_rows_present", False, 0))

        expected_oid_set = {t_ztf["ztf_oid"]} | set(t_ztf["nearest_peer_oids"])
        oid_list = ", ".join([t_ztf["ztf_oid"]] + t_ztf["nearest_peer_oids"])
        tap_rows = query_irsa_tap_dicts(
            f"SELECT oid, ra, dec, medianmag, nobs, filtercode FROM ztf_objects_dr24 WHERE oid IN ({oid_list})",
            timeout=max(timeout, 65.0),
        )
        got_oid_set = {kit.lossless_id(r["oid"]) for r in tap_rows if r.get("oid")}
        ztf_res["live_ztf_objects_dr24"] = {
            "status": "OK",
            "n_rows": len(tap_rows),
            "target_medianmag": next(
                (round(float(r["medianmag"]), 5) for r in tap_rows if str(r["oid"]).strip() == t_ztf["ztf_oid"]),
                None,
            ),
        }
        checks.append(_make_bool_check("ztf_live_objects_dr24_4_rows_exact", len(tap_rows) == 4 and got_oid_set == expected_oid_set, sorted(got_oid_set)))

        plane_source = "live_irsa_ztf_s3_dr24_hats"
        plane_fit: Optional[Dict[str, Any]] = None
        try:
            plane_fit, s3_meta = _stream_ztf_s3_dr24_exp320253966(repo_root, timeout=max(timeout, 65.0))
            ztf_res["live_s3_hats_streaming"] = s3_meta
        except Exception as s3_exc:
            ztf_res["live_s3_hats_error"] = str(s3_exc)
            try:
                plane_fit, lc_meta = _fetch_ztf_irsa_lightcurve_api_exp320253966(repo_root, timeout=max(timeout, 65.0))
                plane_source = "live_irsa_ztf_lightcurve_api_mirror"
                ztf_res["live_irsa_lc_api_mirror"] = lc_meta
            except Exception as lc_exc:
                ztf_res["live_irsa_lc_api_error"] = str(lc_exc)

        if plane_fit is None:
            had_fallback = True
            plane_source = "shipped_public_18peer_fixture_fallback"
            fx = kit._load_json_strict(str(repo_root / "fixtures" / "public_archive_examples_v1.json"))
            zfx = fx["examples"]["trap5_ztf_2d_spatial_plane_4004621326333259264"]
            plane_fit = kit.calibrate_ztf_2d_spatial_plane_loo(
                target_ccd_xy_px=(zfx["target_ccd_xy_px"][0], zfx["target_ccd_xy_px"][1]),
                target_delta_mag=zfx["target_delta_mag"],
                target_mag_err=zfx["target_mag_err"],
                peers_xy=zfx["same_ccd_peers_xy"],
            )

        pub_pl = pub_ztf["spatial_extinction_2d_plane_regression"]
        ztf_res["plane_source"] = plane_source
        ztf_res["recomputed_2d_loo_plane"] = {
            "n_peers": plane_fit["n_peers"],
            "dof": plane_fit["dof"],
            "ols_residual_s_mag": plane_fit["ols_residual_s_mag"],
            "target_leverage_h0": plane_fit["target_leverage_h0"],
            "in_sample_r_squared": plane_fit["in_sample_r_squared"],
            "loo_cv_r_squared": plane_fit["loo_cv_r_squared"],
            "loo_cv_rms_mag": plane_fit["loo_cv_rms_mag"],
            "target_2d_plane_residual_mag": plane_fit["target_2d_plane_residual_mag"],
            "target_homoscedastic_pred_err_mag": plane_fit["target_homoscedastic_pred_err_mag"],
            "target_homoscedastic_z_sigma": plane_fit["target_homoscedastic_z_sigma"],
            "target_heteroscedastic_pred_err_mag": plane_fit["target_heteroscedastic_pred_err_mag"],
            "target_heteroscedastic_z_sigma": plane_fit["target_heteroscedastic_z_sigma"],
            "target_diagonal_cov_pred_err_mag": plane_fit["target_diagonal_cov_pred_err_mag"],
            "target_diagonal_cov_z_sigma": plane_fit["target_diagonal_cov_z_sigma"],
            "target_2d_plane_total_pred_err_mag": plane_fit["target_2d_plane_total_pred_err_mag"],
            "target_2d_plane_z_sigma": plane_fit["target_2d_plane_z_sigma"],
            "target_empirical_p_two_sided": plane_fit["target_empirical_p_two_sided"],
        }
        ztf_res["published_schema_v3"] = {
            "single_frame_psfcat_in_sample_r_squared": pub_pl["in_sample_r_squared"],
            "single_frame_psfcat_loo_cv_r_squared": pub_pl["loo_cv_r_squared"],
            "single_frame_psfcat_target_residual_mag": pub_pl["target_2d_plane_residual_mag"],
            "single_frame_psfcat_target_z_sigma": pub_pl["target_2d_plane_z_sigma"],
            "single_frame_psfcat_empirical_p_two_sided": pub_pl["target_empirical_p_two_sided"],
            "live_s3_dr24_hats_expected_in_sample_r_squared": 0.9697,
            "live_s3_dr24_hats_expected_loo_cv_r_squared": 0.9555,
            "live_s3_dr24_hats_expected_target_residual_mag": 0.001723,
            "live_s3_dr24_hats_expected_target_z_sigma": 0.1079,
        }
        ztf_res["deltas"] = {
            "delta_in_sample_r2_vs_single_frame": round(plane_fit["in_sample_r_squared"] - pub_pl["in_sample_r_squared"], 4),
            "delta_loo_r2_vs_single_frame": round(plane_fit["loo_cv_r_squared"] - pub_pl["loo_cv_r_squared"], 4),
            "delta_target_resid_vs_single_frame_mag": round(plane_fit["target_2d_plane_residual_mag"] - pub_pl["target_2d_plane_residual_mag"], 6),
            "delta_target_z_sigma_vs_single_frame": round(plane_fit["target_2d_plane_z_sigma"] - pub_pl["target_2d_plane_z_sigma"], 4),
        }
        is_live_ztf = plane_source in ("live_irsa_ztf_s3_dr24_hats", "live_irsa_ztf_lightcurve_api_mirror")
        ztf_res["status"] = "OK" if is_live_ztf else "DEGRADED_FALLBACK"
        if is_live_ztf:
            checks.extend([
                _make_bool_check("ztf_live_18_peers_exact", plane_fit["n_peers"] == 18, plane_fit["n_peers"]),
                _make_abs_check("ztf_s3_dr24_in_sample_r2", plane_fit["in_sample_r_squared"], 0.9697, 0.005),
                _make_abs_check("ztf_s3_dr24_loo_r2", plane_fit["loo_cv_r_squared"], 0.9555, 0.005),
                _make_abs_check("ztf_s3_dr24_target_resid_mag", plane_fit["target_2d_plane_residual_mag"], 0.001723, 0.002),
                _make_abs_check("ztf_s3_dr24_target_z_sigma", plane_fit["target_2d_plane_z_sigma"], 0.1079, 0.005),
                _make_bool_check("ztf_2d_plane_null_residual_lt_0p25sig", abs(plane_fit["target_2d_plane_z_sigma"]) <= 0.25, plane_fit["target_2d_plane_z_sigma"]),
                _make_bool_check("ztf_2d_plane_exact_diag_cov_present", plane_fit["target_diagonal_cov_pred_err_mag"] is not None and abs(float(plane_fit["target_diagonal_cov_z_sigma"])) < 0.25, [plane_fit["target_diagonal_cov_pred_err_mag"], plane_fit["target_diagonal_cov_z_sigma"]]),
            ])
        else:
            checks.extend([
                _make_abs_check("ztf_2d_loo_r2", plane_fit["loo_cv_r_squared"], pub_pl["loo_cv_r_squared"], PARITY_TOLERANCES["trap5_ztf_r2_abs"]),
                _make_abs_check("ztf_2d_target_z_sigma", plane_fit["target_2d_plane_z_sigma"], pub_pl["target_2d_plane_z_sigma"], PARITY_TOLERANCES["trap5_ztf_z_sigma_abs"]),
            ])
    except Exception as exc:
        had_error = True
        ztf_res["status"] = "ERROR"
        ztf_res["error"] = str(exc)
    out["ztf_dr24_2d_plane_4004621326333259264"] = ztf_res

    # --- 5B. Live AllWISE TAP + Live unWISE AllWISE W3 FITS 675-config envelope (exact J2010.5 PM + 17x17) ---
    t_w3 = PUBLIC_TARGETS["trap5_unwise_w3"]
    w3_res: Dict[str, Any] = {}
    try:
        ra17, dec17 = t_w3["ra_j2017_5_deg"], t_w3["dec_j2017_5_deg"]
        dt_yr = t_w3["allwise_epoch_dt_yr"]
        ra_ep = ra17 + (t_w3["pmra_mas_yr"] * dt_yr / 3.6e6) / math.cos(math.radians(dec17))
        dec_ep = dec17 + (t_w3["pmdec_mas_yr"] * dt_yr / 3.6e6)
        ra_g, dec_g = t_w3["vhs_galaxy_ra_deg"], t_w3["vhs_galaxy_dec_deg"]

        aw_rows = query_irsa_tap_dicts(
            "SELECT designation, ra, dec, w1mpro, w2mpro, w3mpro, w3sigmpro, w3snr "
            "FROM allwise_p3as_psd "
            f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra17:.6f}, {dec17:.6f}, 0.0028))=1",
            timeout=max(timeout, 65.0),
        )
        aw_match = next(
            (r for r in aw_rows if str(r.get("designation", "")).strip() == W3_PUBLIC_REFERENCE["allwise_designation"]),
            None,
        )
        w3_res["live_allwise_tap"] = aw_match
        checks.append(_make_bool_check(
            "unwise_w3_allwise_tap_exact_designation",
            aw_match is not None,
            aw_match.get("designation") if aw_match else [r.get("designation") for r in aw_rows],
        ))
        w3mpro_live = kit._finite(aw_match.get("w3mpro")) if aw_match else None
        if w3mpro_live is None:
            raise ValueError("Missing finite live AllWISE w3mpro for target J093043.38-122648.5")
        phot_frac_live = 10.0 ** (-0.4 * (W3_PUBLIC_REFERENCE["photosphere_w3_mag"] - w3mpro_live))
        f_allwise_dn_live = 10.0 ** (0.4 * (22.5 - w3mpro_live))

        # Fetch unWISE image + invvar with verified live unwise.me <-> NERSC mirror failover & bounded gunzip (F08/F13)
        img_bytes = _http_get_bytes(t_w3["img_url"], timeout=timeout, max_bytes=64 * 1024 * 1024)
        iv_gz = _http_get_bytes(t_w3["invvar_url"], timeout=timeout, max_bytes=32 * 1024 * 1024)
        iv_bytes = _gunzip_bounded(iv_gz, 64 * 1024 * 1024, "unWISE_W3_invvar")
        with fits.open(io.BytesIO(img_bytes)) as hi, fits.open(io.BytesIO(iv_bytes)) as hiv:
            img = np.array(hi[0].data, dtype=np.float64)
            iv = np.array(hiv[0].data, dtype=np.float64)
            if img.ndim != 2 or iv.shape != img.shape:
                raise ValueError(f"Mismatched unWISE W3 img/invvar shapes: {img.shape} vs {iv.shape}")
            wcs = WCS(hi[0].header)
            xt, yt = wcs.wcs_world2pix(ra_ep, dec_ep, 0)
            xg, yg = wcs.wcs_world2pix(ra_g, dec_g, 0)
            cx, cy = int(round(float(xt))), int(round(float(yt)))
            half = int(t_w3["stamp_half_px"])
            expected_side = 2 * half + 1
            if cy - half < 0 or cx - half < 0 or cy + half + 1 > img.shape[0] or cx + half + 1 > img.shape[1]:
                raise ValueError(f"17x17 cutout out of bounds at ({cx}, {cy}) for shape {img.shape}")
            sub_img = img[cy - half:cy + half + 1, cx - half:cx + half + 1]
            sub_iv = iv[cy - half:cy + half + 1, cx - half:cx + half + 1]
            if sub_img.shape != (expected_side, expected_side) or sub_iv.shape != (expected_side, expected_side):
                raise ValueError(f"Unexpected cutout shape {sub_img.shape} / {sub_iv.shape}, expected {(expected_side, expected_side)}")
            tx_sub = float(xt) - (cx - half)
            ty_sub = float(yt) - (cy - half)
            gx_sub = float(xg) - (cx - half)
            gy_sub = float(yg) - (cy - half)

        env = compute_unwise_w3_675_envelope(
            sub_img.tolist(),
            sub_iv.tolist(),
            target_xy=(tx_sub, ty_sub),
            gal_xy=(gx_sub, gy_sub),
            photosphere_frac=phot_frac_live,
            fit_radius_px=None,
        )
        base_r = env["baseline_wf1p0_point_gal_0shift_free_plane"]
        kappa_live = (base_r["host_flux_dn"] + base_r["galaxy_flux_dn"]) / f_allwise_dn_live
        w3_res["live_photosphere_frac"] = round(phot_frac_live, 6)
        w3_res["live_kappa_recovery"] = round(kappa_live, 5)
        pub_prop = pub_w3["live_unwise_allwise_w3_4factor_uncertainty_propagation"]
        pub_base = pub_prop["baseline_fit_wf1p0_point_gal_0shift_free_plane"]
        pub_grid = pub_prop["full_4factor_grid_summary"]
        w3_res["status"] = "OK"
        w3_res["epoch_propagation_note"] = (
            "Gaia DR4 J2017.5 target position propagated -7.0 yr via DR4 proper motion to "
            "AllWISE W3 epoch J2010.5 alongside VHS DR5 galaxy coordinates on a 17x17 cutout."
        )
        w3_res["downloaded_mb_ram"] = round((len(img_bytes) + len(iv_bytes)) / 1.0e6, 2)
        w3_res["recomputed_675_envelope"] = env
        w3_res["published_schema_v3"] = {
            "baseline_host_flux_fraction": pub_base["host_flux_fraction"],
            "baseline_host_fraction_stat_se": pub_base["host_fraction_stat_se"],
            "baseline_host_excess_stat_only_sigma": pub_base["host_excess_stat_only_sigma"],
            "n_configurations": pub_grid["n_configurations"],
            "host_fraction_min_med_max": pub_grid["host_fraction_min_med_max"],
            "stat_only_host_excess_sigma_min_max": pub_grid["stat_only_host_excess_sigma_min_max"],
        }
        w3_res["deltas"] = {
            "delta_baseline_host_frac": round(base_r["host_flux_fraction"] - pub_base["host_flux_fraction"], 4),
            "delta_baseline_stat_sigma": round(base_r["host_excess_stat_only_sigma"] - pub_base["host_excess_stat_only_sigma"], 4),
            "delta_grid_min_host_frac": round(env["host_fraction_min_med_max"][0] - pub_grid["host_fraction_min_med_max"][0], 4),
            "delta_grid_median_host_frac": round(env["host_fraction_min_med_max"][1] - pub_grid["host_fraction_min_med_max"][1], 4),
            "delta_grid_max_host_frac": round(env["host_fraction_min_med_max"][2] - pub_grid["host_fraction_min_med_max"][2], 4),
            "delta_grid_min_stat_sigma": round(env["stat_only_host_excess_sigma_min_max"][0] - pub_grid["stat_only_host_excess_sigma_min_max"][0], 4),
            "delta_grid_max_stat_sigma": round(env["stat_only_host_excess_sigma_min_max"][1] - pub_grid["stat_only_host_excess_sigma_min_max"][1], 4),
            "max_sigma_below_cap": env["stat_only_host_excess_sigma_min_max"][1] <= PARITY_TOLERANCES["trap5_w3_grid_max_stat_sigma_cap"],
        }
        w3_ref = W3_PUBLIC_REFERENCE
        checks.extend([
            _make_bool_check("unwise_w3_n_fit_pixels_289", env["n_fit_pixels"] == w3_ref["n_fit_pixels"], env["n_fit_pixels"]),
            _make_bool_check("unwise_w3_n_configs_675", env["n_configurations"] == w3_ref["n_configurations"] and bool(env.get("grid_complete")), {"n": env["n_configurations"], "n_dropped": env.get("n_dropped"), "n_weak_denominator": env.get("n_weak_denominator"), "grid_complete": env.get("grid_complete")}),
            _make_abs_check("unwise_w3_baseline_host_frac", base_r["host_flux_fraction"], w3_ref["baseline_host_flux_fraction"], PARITY_TOLERANCES["trap5_w3_baseline_host_frac_abs"]),
            _make_abs_check("unwise_w3_baseline_host_frac_se", base_r["host_fraction_stat_se"], w3_ref["baseline_host_fraction_stat_se"], 0.005),
            _make_abs_check("unwise_w3_baseline_kappa_recovery", kappa_live, w3_ref["baseline_kappa_recovery"], 0.01),
            _make_abs_check("unwise_w3_baseline_stat_sigma", base_r["host_excess_stat_only_sigma"], w3_ref["baseline_host_excess_stat_only_sigma"], PARITY_TOLERANCES["trap5_w3_baseline_stat_sigma_abs"]),
            _make_abs_check("unwise_w3_grid_min_host_frac", env["host_fraction_min_med_max"][0], w3_ref["host_fraction_min_med_max"][0], PARITY_TOLERANCES["trap5_w3_grid_min_host_frac_abs"]),
            _make_abs_check("unwise_w3_grid_median_host_frac", env["host_fraction_min_med_max"][1], w3_ref["host_fraction_min_med_max"][1], PARITY_TOLERANCES["trap5_w3_grid_median_host_frac_abs"]),
            _make_abs_check("unwise_w3_grid_max_host_frac", env["host_fraction_min_med_max"][2], w3_ref["host_fraction_min_med_max"][2], PARITY_TOLERANCES["trap5_w3_grid_max_host_frac_abs"]),
            _make_abs_check("unwise_w3_grid_min_stat_sigma", env["stat_only_host_excess_sigma_min_max"][0], w3_ref["stat_only_host_excess_sigma_min_max"][0], PARITY_TOLERANCES["trap5_w3_grid_min_stat_sigma_abs"]),
            _make_abs_check("unwise_w3_grid_max_stat_sigma", env["stat_only_host_excess_sigma_min_max"][1], w3_ref["stat_only_host_excess_sigma_min_max"][1], 0.05),
            _make_bool_check("unwise_w3_max_sigma_below_cap", env["stat_only_host_excess_sigma_min_max"][1] <= PARITY_TOLERANCES["trap5_w3_grid_max_stat_sigma_cap"], env["stat_only_host_excess_sigma_min_max"][1]),
            _make_abs_check(
                "unwise_w3_max_ul95_total_host_fstar",
                (env.get("max_ul95_total_host_fstar_config") or {}).get("ul95_total_host_fstar"),
                w3_ref["max_ul95_total_host_fstar"],
                0.05,
            ),
            _make_abs_check("unwise_w3_evidence_json_sync_baseline", base_r["host_flux_fraction"], pub_base["host_flux_fraction"], PARITY_TOLERANCES["trap5_w3_baseline_host_frac_abs"]),
            _make_abs_check("unwise_w3_evidence_json_sync_max_sigma", env["stat_only_host_excess_sigma_min_max"][1], pub_grid["stat_only_host_excess_sigma_min_max"][1], 0.05),
        ])
    except Exception as exc:
        had_error = True
        w3_res["status"] = "ERROR"
        w3_res["error"] = str(exc)
    out["unwise_w3_675config_5738295836120508800"] = w3_res

    parity = evaluate_parity_checks(checks)
    out["parity_checks"] = parity
    out["status"] = _reduce_trap_status(parity, had_error=had_error, had_fallback=had_fallback)
    return out


# =============================================================================
# OFFLINE DRY-RUN VALIDATION & DETERMINISTIC RECOMPUTATION (PURE STDLIB)
# =============================================================================
def validate_offline_artifacts(repo_root: Path) -> Dict[str, Any]:
    ev_path = repo_root / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
    fix_path = repo_root / "fixtures" / "public_archive_examples_v1.json"
    ext_path = repo_root / "data" / "gaia_dr4_bit20_external_validation_v1.json"
    idx_path = repo_root / "data" / "esa_dr4_parquet_rowgroup_index_v1.json"
    ztf_sel_path = repo_root / "data" / "ztf_dr24_exp320253966_selectors_v1.json"
    kit_path = repo_root / "gaia_dr4_multisurvey_vet_kit.py"
    checks: Dict[str, Any] = {
        "all_endpoints_https": all(u.startswith("https://") for u in PUBLIC_ENDPOINTS.values()),
        "all_cdn_urls_https": all(
            u.startswith("https://") for u in TRAP_RECIPES["trap1"]["public_esa_cdn_parquet_urls"]
        ),
        "user_agent_neutral": USER_AGENT.startswith("AstroCatalogClient/"),
        "evidence_json_present": ev_path.exists(),
        "public_fixture_present": fix_path.exists(),
        "external_validation_json_present": ext_path.exists(),
        "parquet_rowgroup_index_present": idx_path.exists(),
        "ztf_selectors_json_present": ztf_sel_path.exists(),
    }
    deterministic: Dict[str, Any] = {}
    public_id_set: Optional[set[str]] = None
    if ev_path.exists():
        ev = kit._load_json_strict(str(ev_path))
        checks["evidence_schema"] = ev.get("schema")
        p1 = ev["pillars"]["pillar_1_gaia_dr4_bprp_same_transit_and_dpac_3regime_audit"]
        p3 = ev["pillars"]["pillar_3_gaia_dr4_asymmetric_silent_zero_ipd_nss_trap"]
        p4 = ev["pillars"]["pillar_4_gaia_dr4_rvs_joint_bit20_valid_and_bit54_scaling"]
        cdn_list = [x["esa_cdn_url"] for x in p1["reproducible_public_cohort_definition"]["public_esa_cdn_parquet_files"]]
        checks["cdn_urls_match_evidence_json"] = (
            cdn_list == TRAP_RECIPES["trap1"]["public_esa_cdn_parquet_urls"]
        )
        acct = p3["exact_cohort_selection_and_provenance_w10"]["public_source_id_accounting"]
        pub_ids_list = [kit.lossless_id(x) for x in acct["public_source_ids_689_subset"]]
        public_id_set = set(pub_ids_list)
        checks["public_nss_open_ids_count"] = len(pub_ids_list)
        checks["public_nss_open_ids_unique"] = (len(pub_ids_list) == len(public_id_set) == 657)
        checks["withheld_followup_ids_count"] = acct["n_redacted_active_followup_ids"]
        checks["private_blocklist_overlap"] = acct["private_blocklist_overlap_in_emitted_ids"]

        # Verify ALL declared SHA-256 checksums (toolkit + rowgroup index + ZTF selectors + optional external validation)
        ct = ev.get("companion_toolkit", {})
        if kit_path.exists():
            kb = kit_path.read_bytes()
            ksha = hashlib.sha256(kb).hexdigest()
            checks["companion_toolkit_sha256_match"] = (ct.get("sha256") == ksha) and (ct.get("bytes") == len(kb))
        else:
            checks["companion_toolkit_sha256_match"] = False

        if idx_path.exists() and ct.get("rowgroup_index_sha256"):
            checks["rowgroup_index_sha256_match"] = (
                hashlib.sha256(idx_path.read_bytes()).hexdigest() == ct.get("rowgroup_index_sha256")
            )
        else:
            checks["rowgroup_index_sha256_match"] = False

        if ztf_sel_path.exists() and ct.get("ztf_s3_selectors_sha256"):
            checks["ztf_selectors_sha256_match"] = (
                hashlib.sha256(ztf_sel_path.read_bytes()).hexdigest() == ct.get("ztf_s3_selectors_sha256")
            )
        else:
            checks["ztf_selectors_sha256_match"] = False

        # Mandatory external validation SHA-256 (F24: zero else-True bypass!)
        if ext_path.exists() and ct.get("external_validation_sha256"):
            checks["external_validation_sha256_match"] = (
                hashlib.sha256(ext_path.read_bytes()).hexdigest() == ct.get("external_validation_sha256")
            )
        else:
            checks["external_validation_sha256_match"] = False

        # Trap 1 Color Eq. (1) closure invariant across all 3 regimes (F17!)
        t1_r3_blk = p1.get("three_regime_exact_transit_id_results", {})
        t1_col_closure_ok = True
        for rk_c in ("regime1_xp_only_v1_like", "regime2_hw_clean_keep_bit7", "regime3_strict_all_dpac_zero"):
            et_c = t1_r3_blk.get(rk_c, {}).get("exact_transit_id", {})
            n_m_c = et_c.get("n_matched")
            n_ass_c = et_c.get("color_eq1_assessed_matched", et_c.get("n_color_assessed"))
            n_una_c = et_c.get("color_eq1_unassessable_no_quiescent_flux", et_c.get("n_color_unassessable"))
            n_cf_c = et_c.get("color_eq1_flagged")
            n_cp_c = et_c.get("color_eq1_preserved")
            if (
                not isinstance(n_m_c, int)
                or not isinstance(n_ass_c, int)
                or not isinstance(n_una_c, int)
                or (n_ass_c + n_una_c != n_m_c)
            ):
                t1_col_closure_ok = False
            if n_cf_c is not None and n_cp_c is not None:
                if not isinstance(n_cf_c, int) or not isinstance(n_cp_c, int) or (n_cf_c + n_cp_c != n_ass_c):
                    t1_col_closure_ok = False
        # Also assert exact matched + held == total across all 3 regimes and I/358 variable hosts
        for rk_c in ("regime1_xp_only_v1_like", "regime2_hw_clean_keep_bit7", "regime3_strict_all_dpac_zero"):
            et_c = t1_r3_blk.get(rk_c, {}).get("exact_transit_id", {})
            n_tot_c = et_c.get("n_total_spikes")
            n_m_c = et_c.get("n_matched")
            n_h_c = et_c.get("n_held_no_g")
            if not (isinstance(n_tot_c, int) and isinstance(n_m_c, int) and isinstance(n_h_c, int) and (n_m_c + n_h_c == n_tot_c)):
                t1_col_closure_ok = False
        i358_sum = p1.get("triggered_published_real_variables_i358_validation", {}).get("summary_all_triggered_epochs_hw_clean", {})
        i358_t = i358_sum.get("n_triggered_epochs")
        i358_m = i358_sum.get("n_tid_matched")
        i358_h = i358_sum.get("n_without_usable_g")
        if not (isinstance(i358_t, int) and isinstance(i358_m, int) and isinstance(i358_h, int) and (i358_m + i358_h == i358_t)):
            t1_col_closure_ok = False
        checks["trap1_color_eq1_closure_ok"] = t1_col_closure_ok

        # Honest multiplicity_ledger audit (F27): strict bool passes_bonferroni, dynamic N == len(tests),
        # unique IDs, finite p in [0,1], and relative-tolerance reconciliation across ALL 4 adjusted columns
        # (Bonferroni, Holm, BH-FDR, BY-FDR) so tiny scientific-notation p-values cannot silently round to 0.0!
        ml = ev.get("multiplicity_ledger", {})
        ml_tests = ml.get("tests", [])
        n_ml = len(ml_tests)
        n_decl = int(ml.get("n_total_formal_tests", -1))
        alpha_ml = (0.05 / n_ml) if n_ml > 0 else 0.0
        ml_ids = [str(t.get("id", "")) for t in ml_tests]
        ml_unique = (n_ml > 0) and (n_ml == n_decl) and (len(ml_ids) == len(set(ml_ids)))
        ml_consistent = ml_unique
        p_vec: List[float] = []
        actual_class_counts: Dict[str, int] = {}
        for t in ml_tests:
            pv = kit._finite(t.get("p_value"))
            pb_raw = t.get("passes_bonferroni")
            if pv is None or not (0.0 <= pv <= 1.0) or type(pb_raw) is not bool:
                ml_consistent = False
                break
            p_vec.append(pv)
            cls_k = str(t.get("class", ""))
            actual_class_counts[cls_k] = actual_class_counts.get(cls_k, 0) + 1
            expected_pass = pv < alpha_ml
            if pb_raw is not expected_pass:
                ml_consistent = False
                break
        if ml_consistent and p_vec:
            adj = adjust_multiplicity_pvalues(p_vec)
            for idx_t, t in enumerate(ml_tests):
                for fk, ak in (
                    ("p_bonferroni", "bonferroni"),
                    ("p_holm", "holm"),
                    ("p_bh_fdr", "bh_fdr"),
                    ("p_by_fdr", "by_fdr"),
                ):
                    if fk not in t or t[fk] is None:
                        ml_consistent = False
                        break
                    fv = kit._finite(t[fk])
                    exp_a = adj[ak][idx_t]
                    tol_a = 1.0e-4 * abs(exp_a) if exp_a > 0.0 else 0.0
                    if fv is None or (exp_a > 0.0 and fv <= 0.0) or abs(fv - exp_a) > tol_a:
                        ml_consistent = False
                        break
                if not ml_consistent:
                    break
        decl_class_counts = ml.get("counts_by_class")
        class_counts_ok = (decl_class_counts == actual_class_counts) if isinstance(decl_class_counts, dict) else False
        prim_tests = [t for t in ml_tests if t.get("class") in ("primary_reported", "primary_confirmatory")]
        prim_pass_actual = sum(1 for t in prim_tests if t.get("passes_bonferroni") is True)
        claimed_prim_total = ml.get("primary_reported_total_count", ml.get("primary_confirmatory_total_count"))
        claimed_prim_pass = ml.get("primary_reported_pass_count", ml.get("primary_confirmatory_pass_count"))
        checks["multiplicity_ledger_n_tests"] = n_ml
        checks["multiplicity_ledger_integrity_ok"] = (
            ml_unique
            and ml_consistent
            and class_counts_ok
            and len(prim_tests) == claimed_prim_total
            and prim_pass_actual == claimed_prim_pass
        )

        # Verify held-out predictive_Q near-singular outlier audit presence
        val_blk = p4.get("gaia_dr4_bit20_empirical_and_external_validation", {})
        pq_aud = (
            val_blk.get("test_a_paired_loo_keplerian_and_purity", {})
            .get("before_vs_after_masking_bit20", {})
            .get("degenerate_heldout_mean_outlier_audit", {})
        )
        checks["predictive_q_outlier_audit_present"] = (
            pq_aud.get("single_dominant_near_singular_star", {}).get("source_id") == "5833628235958054400"
        )

        r2_tid = p1["three_regime_exact_transit_id_results"]["regime2_hw_clean_keep_bit7"]["exact_transit_id"]
        ci_p1_r2 = clopper_pearson_ci95(int(r2_tid["n_flat_lt_0p20"]), int(r2_tid["n_matched"]))
        pub_p1_r2 = r2_tid["ci95_flat_lt_0p20"]
        p3_null = p3["trap3_corrected_recovery_counts"]["null_gs_ruwe_678_subset"]
        ci_p3_null = clopper_pearson_ci95(int(p3_null["asa_fmp_gt_0"]), int(p3_null["n"]))
        pub_p3_null = p3_null["ci95_fmp_gt_0"]
        p4_u678_blk = p4["live_joint_bit20_and_rv_validity_flag_audit_w7"]["subsets"]["unseen_678"]
        p4_678 = p4_u678_blk["per_target"]
        n_u678_tot = int(p4_u678_blk.get("n_targets", p4_u678_blk.get("n_sources", 678)))
        ci_p4_678 = clopper_pearson_ci95(int(p4_678["n_targets_joint_bit20_and_valid_true"]), n_u678_tot)
        pub_p4_678 = p4_678["ci95_joint_bit20_and_valid_true"]
        ci_max_err = max(
            abs(ci_p1_r2[0] - pub_p1_r2[0]),
            abs(ci_p1_r2[1] - pub_p1_r2[1]),
            abs(ci_p3_null[0] - pub_p3_null[0]),
            abs(ci_p3_null[1] - pub_p3_null[1]),
            abs(ci_p4_678[0] - pub_p4_678[0]),
            abs(ci_p4_678[1] - pub_p4_678[1]),
        )
        deterministic["clopper_pearson_ci95_max_abs_diff"] = round(ci_max_err, 6)
        deterministic["clopper_pearson_ci95_parity_ok"] = ci_max_err < 1.0e-4

    if ext_path.exists():
        ext_obj = kit._load_json_strict(str(ext_path))
        checks["external_validation_schema"] = ext_obj.get("schema")
        checks["external_validation_n_public_stars"] = ext_obj.get("scope_and_provenance", {}).get("n_public_open_nss_stars_audited")
        checks["external_validation_withheld_used"] = ext_obj.get("scope_and_provenance", {}).get("n_withheld_active_targets_used")

    if idx_path.exists():
        idx_obj = kit._load_json_strict(str(idx_path))
        checks["parquet_rowgroup_index_schema"] = idx_obj.get("schema")
        checks["parquet_rowgroup_index_n_stars"] = idx_obj.get("n_public_open_nss_stars")
        checks["parquet_rowgroup_index_withheld_used"] = idx_obj.get("n_withheld_active_targets_used")
        sr_keys = set(str(k) for k in idx_obj.get("star_regions", {}).keys())
        checks["parquet_rowgroup_index_id_set_match"] = (public_id_set is not None and sr_keys == public_id_set)

    if ztf_sel_path.exists():
        zsel = kit._load_json_strict(str(ztf_sel_path))
        z_peers = [kit.lossless_id(x) for x in zsel.get("peer_oids_18", [])]
        z_tgt = kit.lossless_id(zsel.get("target_oid")) if zsel.get("target_oid") else ""
        checks["ztf_selectors_n_peers"] = len(z_peers)
        checks["ztf_selectors_valid"] = (
            z_tgt == PUBLIC_TARGETS["trap5_ztf_plane"]["ztf_oid"]
            and len(z_peers) == 18
            and len(set(z_peers)) == 18
            and (z_tgt not in set(z_peers))
            and len(zsel.get("aws_s3_hats_lc_partitions", [])) == 4
        )

    if fix_path.exists():
        fx = kit._load_json_strict(str(fix_path))
        checks["public_fixture_schema"] = fx.get("schema")
        checks["public_fixture_traps_present"] = sorted(fx.get("examples", {}).keys())
        zfx = fx["examples"]["trap5_ztf_2d_spatial_plane_4004621326333259264"]
        pl = kit.calibrate_ztf_2d_spatial_plane_loo(
            target_ccd_xy_px=(zfx["target_ccd_xy_px"][0], zfx["target_ccd_xy_px"][1]),
            target_delta_mag=zfx["target_delta_mag"],
            target_mag_err=zfx["target_mag_err"],
            peers_xy=zfx["same_ccd_peers_xy"],
        )
        deterministic["ztf_2d_in_sample_r2_recomputed"] = pl["in_sample_r_squared"]
        deterministic["ztf_2d_loo_r2_recomputed"] = pl["loo_cv_r_squared"]
        deterministic["ztf_2d_loo_r2_published"] = zfx["expected_loo_r2"]
        deterministic["ztf_2d_z_sigma_recomputed"] = pl["target_2d_plane_z_sigma"]
        deterministic["ztf_2d_z_sigma_published"] = zfx["expected_residual_z_sigma"]
        deterministic["ztf_2d_loo_parity_ok"] = (
            abs(pl["in_sample_r_squared"] - zfx["expected_in_sample_r2"]) < 1.0e-3
            and abs(pl["loo_cv_r_squared"] - zfx["expected_loo_r2"]) < 1.0e-3
            and abs(pl["target_2d_plane_z_sigma"] - zfx["expected_residual_z_sigma"]) < 1.0e-3
        )

    checks["deterministic_recomputations"] = deterministic
    checks["offline_checks_pass"] = bool(
        checks["all_endpoints_https"]
        and checks["all_cdn_urls_https"]
        and checks["user_agent_neutral"]
        and checks["evidence_json_present"]
        and checks["public_fixture_present"]
        and checks["external_validation_json_present"]
        and checks["parquet_rowgroup_index_present"]
        and checks["ztf_selectors_json_present"]
        and checks.get("ztf_selectors_valid", False)
        and checks.get("cdn_urls_match_evidence_json", False)
        and checks.get("public_nss_open_ids_unique", False)
        and checks.get("companion_toolkit_sha256_match", False)
        and checks.get("rowgroup_index_sha256_match", False)
        and checks.get("ztf_selectors_sha256_match", False)
        and checks.get("external_validation_sha256_match", False)
        and checks.get("trap1_color_eq1_closure_ok", False)
        and checks.get("multiplicity_ledger_integrity_ok", False)
        and checks.get("predictive_q_outlier_audit_present", False)
        and checks.get("private_blocklist_overlap", 1) == 0
        and checks.get("external_validation_n_public_stars") == 657
        and checks.get("external_validation_withheld_used", 1) == 0
        and checks.get("parquet_rowgroup_index_n_stars") == 657
        and checks.get("parquet_rowgroup_index_withheld_used", 1) == 0
        and checks.get("parquet_rowgroup_index_id_set_match", False)
        and deterministic.get("clopper_pearson_ci95_parity_ok", False)
        and deterministic.get("ztf_2d_loo_parity_ok", False)
    )
    return checks


def resolve_profile_params(
    profile: Optional[str],
    max_per_shard: Optional[int],
    nss_limit: Optional[int],
    all_public: bool,
) -> Tuple[str, int, int, bool]:
    """Resolve --profile smoke|medium|full with explicit CLI flag overrides."""
    if profile is not None:
        base = PROFILE_DEFAULTS[profile]
        mps = max_per_shard if max_per_shard is not None else int(base["max_per_shard"])
        nlim = nss_limit if nss_limit is not None else int(base["nss_limit"])
        apub = True if (all_public or bool(base["all_public"])) else False
        if profile == "full" and (mps != 2500 or nlim != 657 or not apub):
            raise ValueError(
                f"--profile full forbids truncating full-cohort limits (got max_per_shard={mps}, nss_limit={nlim}, all_public={apub}); "
                "use --profile smoke, --profile medium, or omit --profile for custom limits."
            )
        return profile, mps, nlim, apub
    mps = max_per_shard if max_per_shard is not None else 2500
    nlim = nss_limit if nss_limit is not None else (657 if all_public else 100)
    prof = "full" if (all_public and mps == 2500 and nlim == 657) else "custom"
    return prof, mps, nlim, bool(all_public)


def _parse_traps_arg(raw: str) -> List[str]:
    s = raw.strip().lower()
    if s == "all":
        return list(ALL_TRAPS)
    items = [p.strip() for p in s.split(",") if p.strip()]
    if not items or any(p not in ALL_TRAPS for p in items):
        raise ValueError(f"Invalid --traps value {raw!r}; use 'all' or comma-separated subset of {list(ALL_TRAPS)}")
    seen: List[str] = []
    for it in items:
        if it not in seen:
            seen.append(it)
    return seen


MANDATORY_LIVE_CHECK_NAMES: Dict[Tuple[str, str], Tuple[str, ...]] = {
    ("trap1", "full"): (
        "trap1_all_6_shards_ok",
        "trap1_i358_18hosts_live_replay_exact",
        "trap1_exact_inventory_regime1_xp_only_v1_like",
        "trap1_exact_inventory_regime2_hw_clean_keep_bit7",
        "trap1_exact_inventory_regime3_strict_all_dpac_zero",
        "trap1_r1_spike_frac",
        "trap1_r1_matched_frac",
        "trap1_r1_flat20_frac",
        "trap1_r2_spike_frac",
        "trap1_r2_matched_frac",
        "trap1_r2_flat20_frac",
        "trap1_r3_spike_frac",
        "trap1_r3_matched_frac",
        "trap1_r3_flat20_frac",
        "trap1_full_r3_official_dr4_cstar_mwu_lt_1e-8",
        "trap1_full_r3_official_dr4_cstar_gt020_exact",
        "trap1_full_r3_odd_win_exact_counts",
        "trap1_full_r3_bit12_crowding_exact",
        "trap1_full_r3_bit12_exact_p_one",
        "trap1_full_r3_bit12_exact_p_two",
    ),
    ("trap1", "subset"): (
        "trap1_all_6_shards_ok",
        "trap1_smoke_r1_spike_rate_gt_65pct",
        "trap1_smoke_r2_flat20_gt_90pct",
        "trap1_smoke_r3_spike_rate_lt_5pct",
    ),
    ("trap2", "any"): (
        "s110_idx6200_17x17_central_7x7_zero_oob_stencils",
        "s110_idx6200_17x17_nested_objective_monotone",
        "s110_idx6200_17x17_rms_red_pct",
        "s110_idx6200_n_quiet_exact",
        "s110_idx6200_att_chi2_Q",
        "s110_idx6200_shift_only_chi2_Q",
        "s110_idx6200_shift_amp_chi2_Q",
        "s110_idx6200_nearest_chi2_Q",
        "s110_idx6200_amplitude_scale",
        "s110_idx6200_shift_dx_px",
        "s110_idx6200_shift_dy_px",
        "s110_idx6200_padded7_sensitivity_amp",
        "s110_idx6201_17x17_central_7x7_zero_oob_stencils",
        "s110_idx6201_17x17_nested_objective_monotone",
        "s110_idx6201_17x17_rms_red_pct",
        "s110_idx6201_n_quiet_exact",
        "s110_idx6201_att_chi2_Q",
        "s110_idx6201_shift_only_chi2_Q",
        "s110_idx6201_shift_amp_chi2_Q",
        "s110_idx6201_nearest_chi2_Q",
        "s110_idx6201_amplitude_scale",
        "s110_idx6201_shift_dx_px",
        "s110_idx6201_shift_dy_px",
        "s110_idx6201_padded7_sensitivity_amp",
        "s64_bleed_column_culprit_confirmed",
        "s64_bleed_unclipped_component_geometry_valid",
        "s64_n_pixels_gt_2000_exact_61",
        "s64_bleed_peak_e_per_s_px",
        "s64_raw_3x3_diff_pct",
        "s64_tip_y9_x5_diff_prev_eps",
        "s64_min_diff_prev_eps",
        "s64_raw_3x3_midpoint_diff_pct",
        "s64_peak_connected_36px_exact",
    ),
    ("trap3", "full"): (
        "trap3_all_queried_ids_joined",
        "trap3_zero_asa_null_diagnostics",
        "trap3_all_3_erratum_finite_ruwe_ids_verified",
        "trap3_silent_zero_caught_gt_0",
        "trap3_public_657_fmp_gt_0",
        "trap3_public_647_null_ruwe_fmp_gt_0",
        "trap3_public_657_union",
        "trap3_public_10_finite_ruwe_fmp_gt_0",
        "trap3_public_silent_zero_caught_32",
        "trap3_public_3x3_fmp_matrix_exact",
        "trap3_public_3x3_harm_matrix_exact",
    ),
    ("trap3", "subset"): (
        "trap3_all_queried_ids_joined",
        "trap3_zero_asa_null_diagnostics",
        "trap3_all_3_erratum_finite_ruwe_ids_verified",
    ),
    ("trap4", "full"): (
        "trap4_table_a3_all_5_exact_match",
        "trap4_all_queried_targets_fetched",
        "trap4_all_orbits_complete_lossless_fm_ast",
        "trap4_keplerian_paired_stars_fitted_gt_0",
        "trap4_vizier_zero_errors",
        "trap4_vizier_matched_gt_0",
        "trap4_orbit_rms_improves_after_masking",
        "trap4_table_a4_triad_3stars_exact",
        "trap4_full_per_transit_joint_b20",
        "trap4_full_per_target_joint_b20",
        "trap4_full_transit_inventory",
        "trap4_full_a1_err_med_b20",
        "trap4_full_a1_err_med_cln",
        "trap4_full_a1_snr_med_cln",
        "trap4_full_a1_snr_med_b20",
        "trap4_full_a1_433_formal_err_wilcoxon",
        "trap4_full_a1_433_expected_snr_wilcoxon",
        "trap4_full_paired_stars_391",
        "trap4_full_label_blind_loo_gt5sigma_exact",
        "trap4_full_blind_loo_gt5sig_ws_p",
        "trap4_full_blind_loo_gt20_exact",
        "trap4_full_blind_loo_gt50_exact",
        "trap4_full_blind_loo_gt100_exact",
        "trap4_full_blind_loo_gt20_ws_p",
        "trap4_full_blind_loo_gt50_ws_p",
        "trap4_full_blind_loo_gt100_ws_p",
        "trap4_full_blind_loo_overlap_exact",
        "trap4_full_blind_loo_snr5_exact",
        "trap4_full_oos_b20_transits_3117",
        "trap4_full_loo_cln_transits_8865",
        "trap4_full_med_abs_b20_4p64",
        "trap4_full_med_abs_cln_2p56",
        "trap4_full_star_med_wls_wilcoxon",
        "trap4_full_star_med_ols_wilcoxon",
        "trap4_full_gt5sigma_rv_exact",
        "trap4_full_gt5sigma_pred_exact",
        "trap4_full_gt5sigma_pred_h_aug_lt_0p85_exact",
        "trap4_full_ws_exact_p_gt5sig_h85",
        "trap4_full_ws_exact_p_gt20",
        "trap4_full_ws_exact_p_gt50",
        "trap4_full_ws_exact_p_gt100",
        "trap4_full_star_cluster_gt5sig_h85_wilcoxon",
        "trap4_full_gt20_kms_exact",
        "trap4_full_gt50_kms_exact",
        "trap4_full_gt100_kms_exact",
        "trap4_full_high_snr_counts_97_1593",
        "trap4_full_high_snr_subset_mwu",
        "trap4_full_rms_improved_309",
        "trap4_full_rms_before_5p44",
        "trap4_full_rms_after_3p78",
        "trap4_full_rms_wls_wilcoxon",
        "trap4_full_rms_ols_wilcoxon",
        "trap4_full_chi2_wilcoxon",
        "trap4_full_predictive_q_native_and_common_exact",
        "trap4_full_soft_downweighting_shared_scoring_exact",
        "trap4_full_placebo_10k_3modes_zero_exceedances",
        "trap4_full_broken_rms20_exact",
        "trap4_full_broken_chi2_5_exact",
        "trap4_full_broken_chi2_3_exact",
        "trap4_full_outlier_4way_refit_exact",
        "trap4_full_scalar_cohort_outlier_purity_exact",
        "trap4_full_vizier_3285_keys_complete",
        "trap4_full_vizier_inventory_exact",
        "trap4_full_ext_med_b20_10p34",
        "trap4_full_ext_med_cln_6p71",
        "trap4_full_ext_paired35_mwu",
        "trap4_full_ext_nonlrs_mwu",
        "trap4_full_ext_excess_14_286_vs_11_1273_exact",
        "trap4_full_ext_ws_exact_p_one",
        "trap4_full_ext_strict_2arm_mrs_exact",
        "trap4_full_ext_ast_only_k1_exact",
        "trap4_full_ext_excess_paired35_p_lt_1e-3",
        "trap4_full_ext_star_level_exact_wilcoxon_lt_0p02",
        "trap4_full_ext_gt50_6_286_vs_4_1273_exact",
        "trap4_full_persurvey_APOGEE_DR17_b20_gt_cln",
        "trap4_full_persurvey_GALAH_DR3_b20_gt_cln",
        "trap4_full_persurvey_LAMOST_DR7_MRS_b20_gt_cln",
        "trap4_full_persurvey_LAMOST_DR7_LRS_b20_gt_cln",
    ),
    ("trap4", "subset"): (
        "trap4_table_a3_all_5_exact_match",
        "trap4_all_queried_targets_fetched",
        "trap4_all_orbits_complete_lossless_fm_ast",
        "trap4_vizier_zero_errors",
    ),
    ("trap5", "any"): (
        "ztf_live_ibe_exact_exposure",
        "ztf_live_objects_dr24_4_rows_exact",
        "ztf_live_18_peers_exact",
        "ztf_s3_dr24_in_sample_r2",
        "ztf_s3_dr24_loo_r2",
        "ztf_s3_dr24_target_resid_mag",
        "ztf_s3_dr24_target_z_sigma",
        "ztf_2d_plane_null_residual_lt_0p25sig",
        "ztf_2d_plane_exact_diag_cov_present",
        "unwise_w3_allwise_tap_exact_designation",
        "unwise_w3_n_fit_pixels_289",
        "unwise_w3_n_configs_675",
        "unwise_w3_baseline_host_frac",
        "unwise_w3_baseline_host_frac_se",
        "unwise_w3_baseline_kappa_recovery",
        "unwise_w3_baseline_stat_sigma",
        "unwise_w3_grid_min_host_frac",
        "unwise_w3_grid_median_host_frac",
        "unwise_w3_grid_max_host_frac",
        "unwise_w3_grid_min_stat_sigma",
        "unwise_w3_grid_max_stat_sigma",
        "unwise_w3_max_sigma_below_cap",
        "unwise_w3_max_ul95_total_host_fstar",
        "unwise_w3_evidence_json_sync_baseline",
        "unwise_w3_evidence_json_sync_max_sigma",
    ),
}


def _collect_receipt_provenance(repo_root: Path, utc_start: str, t0_mono: float, exit_code: int) -> Dict[str, Any]:
    """Build cryptographic SHA-256 receipt sealing metadata (F20)."""
    def _sha(p: Path) -> Optional[str]:
        return hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None

    pkg_vers: Dict[str, Optional[str]] = {}
    for mod_name in ("numpy", "scipy", "astropy", "pyarrow"):
        try:
            m = __import__(mod_name)
            pkg_vers[mod_name] = getattr(m, "__version__", "unknown")
        except ImportError:
            pkg_vers[mod_name] = None

    return {
        "utc_start": utc_start,
        "utc_end": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_total_s": round(time.perf_counter() - t0_mono, 2),
        "python_version": sys.version.split()[0],
        "package_versions": pkg_vers,
        "exit_code": exit_code,
        "file_sha256s": {
            "reproduce_from_archives.py": _sha(Path(__file__).resolve()),
            "gaia_dr4_multisurvey_vet_kit.py": _sha(repo_root / "gaia_dr4_multisurvey_vet_kit.py"),
            "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json": _sha(
                repo_root / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
            ),
            "fixtures/public_archive_examples_v1.json": _sha(
                repo_root / "fixtures" / "public_archive_examples_v1.json"
            ),
            "data/esa_dr4_parquet_rowgroup_index_v1.json": _sha(
                repo_root / "data" / "esa_dr4_parquet_rowgroup_index_v1.json"
            ),
            "data/ztf_dr24_exp320253966_selectors_v1.json": _sha(
                repo_root / "data" / "ztf_dr24_exp320253966_selectors_v1.json"
            ),
            "data/gaia_dr4_bit20_external_validation_v1.json": _sha(
                repo_root / "data" / "gaia_dr4_bit20_external_validation_v1.json"
            ),
        },
        "mirror_events": _get_mirror_events(),
        "attempt_log_count": len(_get_attempt_log()),
        "attempt_log": _get_attempt_log(),
    }


PROTECTED_ARTIFACT_BASENAMES: Tuple[str, ...] = (
    "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json",
    "gaia_dr4_multisurvey_vet_kit.py",
    "reproduce_from_archives.py",
    "README.md",
    "CITATION.cff",
)


def _validate_out_path_not_protected(out_raw: str, repo_root: Path) -> Path:
    """
    Fail-closed --out destination guard (NET-16):
      - Resolves relative/symlink paths and checks inode identity (os.path.samefile)
        against protected reference receipts, evidence tables, fixtures/, data/, and
        frozen archives BEFORE executing any expensive live network call.
    """
    out_p = Path(out_raw)
    try:
        resolved = out_p.resolve(strict=False)
    except OSError as exc:
        raise ValueError(f"Invalid --out path {out_raw!r}: {exc}") from exc
    if resolved.exists() and resolved.is_dir():
        raise ValueError(f"--out destination is a directory: {resolved}")
    repo_res = repo_root.resolve()
    name_low = resolved.name.lower()
    if (
        name_low.startswith("live_reproduction_reference")
        or resolved.name in PROTECTED_ARTIFACT_BASENAMES
        or "v127_frozen_archive" in str(resolved)
    ):
        raise ValueError(f"Refusing to overwrite protected release artifact via --out: {resolved}")
    protected_dirs = (repo_res / "fixtures", repo_res / "data", repo_res / "tests", repo_res / "figures")
    for pdir in protected_dirs:
        try:
            resolved.relative_to(pdir)
            raise ValueError(f"Refusing to write --out inside protected directory {pdir}: {resolved}")
        except ValueError as ve:
            if "Refusing to write" in str(ve):
                raise
    # Hardlink / symlink alias check against existing protected files in repo_root
    if out_p.exists():
        protected_files: List[Path] = [repo_res / bn for bn in PROTECTED_ARTIFACT_BASENAMES if (repo_res / bn).exists()]
        protected_files.extend(p for p in repo_res.glob("live_reproduction_reference*.json") if p.exists())
        for pdir in (repo_res / "fixtures", repo_res / "data"):
            if pdir.exists():
                protected_files.extend(p for p in pdir.glob("*.json") if p.exists())
        for pf in protected_files:
            try:
                if os.path.samefile(out_p, pf):
                    raise ValueError(f"Refusing to overwrite protected artifact alias {out_p} -> {pf}")
            except OSError:
                continue
    return resolved


def _atomic_write_utf8(out_path: Path, text: str) -> None:
    """Atomic no-partial-file UTF-8 write via unique temp sibling + os.replace (NET-16)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_name(f".{out_path.name}.tmp.{os.getpid()}.{time.time_ns()}")
    try:
        tmp_path.write_bytes(text.encode("utf-8"))
        os.replace(tmp_path, out_path)
    except Exception:
        try:
            if tmp_path.exists():
                tmp_path.unlink()
        except OSError:
            pass
        raise


def main(argv: Optional[Sequence[str]] = None) -> int:
    utc_start = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    t0_mono = time.perf_counter()
    _reset_transport_state()
    ap = argparse.ArgumentParser(
        description=(
            "Fail-closed live public-archive cohort-to-table regenerator for all 5 Gaia DR4 & "
            "multi-survey traps in Boutin (2026, doi:10.83295/un4w-rhm8)."
        )
    )
    ap.add_argument(
        "--mode",
        choices=("dry-run", "live"),
        default=None,
        help="Execution mode: 'dry-run' (stdlib offline validation, default) or 'live' (stream public archives).",
    )
    ap.add_argument("--dry-run", action="store_true", default=False, help="Alias for --mode dry-run.")
    ap.add_argument("--live", action="store_true", default=False, help="Alias for --mode live.")
    ap.add_argument(
        "--traps",
        default=None,
        help="Comma-separated traps to execute (e.g. 'trap1,trap3') or 'all' (default: all).",
    )
    ap.add_argument("--trap", default=None, help="Backwards-compatible alias for --traps.")
    ap.add_argument(
        "--profile",
        choices=("smoke", "medium", "full"),
        default=None,
        help=(
            "Predefined live workload profile: 'smoke' (50/shard, 25 NSS), "
            "'medium' (250/shard = 1,500 Trap 1 stars, 50 NSS), or 'full' "
            "(2,500/shard = 15,000 Trap 1 stars, all 657 public open NSS IDs with full headline parity)."
        ),
    )
    ap.add_argument(
        "--max-per-shard",
        type=int,
        default=None,
        help="Trap 1 eligible sources per ESA DR4 CDN Parquet shard (default: profile value or 2500).",
    )
    ap.add_argument(
        "--nss-limit",
        type=int,
        default=None,
        help="Trap 3/4 public open NSS limit when --all-public is not set (default: profile value or 100).",
    )
    ap.add_argument(
        "--all-public",
        action="store_true",
        default=False,
        help="Query all 657/689 publicly released open NSS IDs (and full VizieR cross-match) for Traps 3 & 4.",
    )
    ap.add_argument(
        "--timeout",
        type=float,
        default=45.0,
        help="Per-request HTTPS timeout in seconds for live mode (default: 45.0).",
    )
    ap.add_argument(
        "--out",
        default=None,
        help="Optional file path to write the structured JSON comparison report.",
    )
    args = ap.parse_args(argv)

    if args.dry_run and args.live:
        print("Error: --dry-run and --live are mutually exclusive.", file=sys.stderr)
        return 2
    if args.mode is not None:
        if (args.mode == "live" and args.dry_run) or (args.mode == "dry-run" and args.live):
            print("Error: --mode conflicts with --dry-run/--live.", file=sys.stderr)
            return 2
        run_mode = args.mode
    elif args.live:
        run_mode = "live"
    else:
        run_mode = "dry-run"

    if args.traps is not None and args.trap is not None and args.traps.strip().lower() != args.trap.strip().lower():
        print("Error: --traps and --trap conflict.", file=sys.stderr)
        return 2

    try:
        prof_name, max_per_shard, nss_limit, all_public = resolve_profile_params(
            args.profile, args.max_per_shard, args.nss_limit, args.all_public
        )
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    if not math.isfinite(args.timeout) or args.timeout <= 0.0 or max_per_shard <= 0 or nss_limit <= 0:
        print("Error: --timeout (finite), --max-per-shard, and --nss-limit must be positive.", file=sys.stderr)
        return 2

    raw_traps = args.traps if args.traps is not None else (args.trap if args.trap is not None else "all")
    try:
        selected = _parse_traps_arg(raw_traps)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    repo_root = Path(__file__).resolve().parent
    validated_out_path: Optional[Path] = None
    if args.out:
        try:
            validated_out_path = _validate_out_path_not_protected(args.out, repo_root)
        except ValueError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 2

    try:
        offline = validate_offline_artifacts(repo_root)
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as exc:
        print(f"Error: offline artifact validation failed cleanly ({exc})", file=sys.stderr)
        return 2

    report: Dict[str, Any] = {
        "script": "reproduce_from_archives.py",
        "version": __version__,
        "mode": run_mode,
        "live_mode": (run_mode == "live"),
        "profile": prof_name,
        "effective_limits": {
            "max_per_shard": max_per_shard,
            "nss_limit": nss_limit,
            "all_public": all_public,
        },
        "user_agent": USER_AGENT,
        "parity_tolerances": PARITY_TOLERANCES,
        "public_endpoints": PUBLIC_ENDPOINTS,
        "selected_traps": {k: TRAP_RECIPES[k] for k in selected},
        "offline_validation": offline,
    }

    # Fail-closed gate (F25): NEVER execute live archive queries if offline artifacts fail validation!
    trap_statuses: List[str] = []
    if run_mode == "live" and offline.get("offline_checks_pass") is True:
        ev_path = repo_root / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
        if not ev_path.exists():
            print(f"Error: evidence table JSON not found at {ev_path}", file=sys.stderr)
            return 2
        ev = kit._load_json_strict(str(ev_path))
        live_results: Dict[str, Any] = {}
        for tk in selected:
            try:
                if tk == "trap1":
                    res = reproduce_trap1_live(ev, max_per_shard=max_per_shard, timeout=args.timeout)
                elif tk == "trap2":
                    res = reproduce_trap2_live(ev, timeout=args.timeout)
                elif tk == "trap3":
                    res = reproduce_trap3_live(
                        ev, nss_limit=nss_limit, all_public=all_public, timeout=args.timeout
                    )
                elif tk == "trap4":
                    res = reproduce_trap4_live(
                        ev, nss_limit=nss_limit, all_public=all_public, timeout=args.timeout, repo_root=repo_root
                    )
                elif tk == "trap5":
                    res = reproduce_trap5_live(ev, repo_root=repo_root, timeout=args.timeout)
                else:
                    res = {"status": "ERROR", "error": f"Unknown trap selector {tk!r}"}
            except Exception as exc:
                res = {"status": "ERROR", "error": str(exc)}
            # Independent top-level parity re-verification against mandatory named check inventory (Job 31: applies under OK AND DEGRADED_FALLBACK!)
            if res.get("status") in ("OK", "DEGRADED_FALLBACK"):
                pc_blk = res.get("parity_checks")
                raw_checks = pc_blk.get("checks") if isinstance(pc_blk, dict) else None
                if not isinstance(raw_checks, list) or len(raw_checks) == 0:
                    res["status"] = "FAILED_PARITY"
                    res["parity_guard_error"] = "Live trap returned OK/DEGRADED_FALLBACK without any parity check list"
                else:
                    if tk == "trap1":
                        inv_key = ("trap1", "full" if max_per_shard == 2500 else "subset")
                    elif tk in ("trap3", "trap4"):
                        is_full_nss = bool(all_public or nss_limit >= 657)
                        inv_key = (tk, "full" if is_full_nss else "subset")
                    else:
                        inv_key = (tk, "any")
                    recheck = evaluate_parity_checks(
                        raw_checks,
                        expected_names=MANDATORY_LIVE_CHECK_NAMES.get(inv_key),
                        strict_inventory=(inv_key[1] in ("full", "any")),
                    )
                    if not (recheck["all_passed"] is True and pc_blk.get("all_passed") is True):
                        res["status"] = "FAILED_PARITY"
                        res["parity_guard_error"] = (
                            f"Top-level mandatory parity re-verification failed: "
                            f"failed={recheck['failed_names']}, missing={recheck['missing_expected_names']}, "
                            f"unexpected={recheck['unexpected_names']}"
                        )
            live_results[tk] = res
            trap_statuses.append(str(res.get("status", "ERROR")))
        report["live_reproduction"] = live_results

    overall_status, exit_code = resolve_overall_status(
        trap_statuses,
        offline.get("offline_checks_pass") is True,
        require_nonempty_traps=(run_mode == "live" and offline.get("offline_checks_pass") is True),
        run_mode=run_mode,
    )
    report["overall_status"] = overall_status
    report["receipt_provenance"] = _collect_receipt_provenance(repo_root, utc_start, t0_mono, exit_code)

    unsafe = _check_unsafe_ints(report)
    if unsafe:
        print(f"Error: internal lossless-ID guard caught unsafe JSON int(s): {unsafe[:3]}", file=sys.stderr)
        return 2

    out_txt = json.dumps(report, indent=2, ensure_ascii=True, allow_nan=False) + "\n"
    if validated_out_path is not None:
        try:
            _atomic_write_utf8(validated_out_path, out_txt)
        except OSError as exc:
            print(f"Error: failed writing --out destination {validated_out_path}: {exc}", file=sys.stderr)
            return 2
    print(out_txt, end="")

    if overall_status == "MISSING_OPTIONAL_DEPENDENCY" and "live_reproduction" in report:
        for tk, v in report["live_reproduction"].items():
            if v.get("status") == "MISSING_OPTIONAL_DEPENDENCY":
                print(f"Error ({tk}): {v['error']}", file=sys.stderr)
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
