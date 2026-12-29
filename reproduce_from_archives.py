#!/usr/bin/env python3
"""Fail-closed live public-archive cohort-to-table regenerator for Boutin (2026, doi:10.83295/un4w-rhm8).

Reproduces published headline statistics, pixel fits, and sensitivity envelopes across
all five operational artifact traps directly from public ESA Gaia DR4 CDN Parquet
shards, ESA Gaia DR4 TAP, MAST TESSCut FFIs, IRSA ZTF DR24 / AllWISE, unWISE AllWISE W3
coadds, and Harvard CfA VizieR external spectrograph catalogs, asserting strict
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
import statistics
import struct
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import gaia_dr4_multisurvey_vet_kit as kit

__version__ = "1.2.5"

USER_AGENT = "AstroCatalogClient/1.0 (Python urllib; astrophysics archive research)"
ESA_CDN_PRIMARY_HOST = "https://cdn.gea.esac.esa.int"
ESA_CDN_FALLBACK_HOST = "https://gaia-dr4.eu-1.cdn77-storage.com"

PROFILE_DEFAULTS: Dict[str, Dict[str, Any]] = {
    "smoke": {"max_per_shard": 50, "nss_limit": 25, "all_public": False},
    "medium": {"max_per_shard": 250, "nss_limit": 50, "all_public": False},
    "full": {"max_per_shard": 2500, "nss_limit": 657, "all_public": True},
}

G_MSUN_KMS_D: float = 1.036149e-7
T_PERI_J2017_5_TO_OBSTIME_D: float = 2739.375
LOO_LEVERAGE_MAX: float = 0.85

S110_PUBLIC_AMPLITUDES: Dict[float, float] = {
    4360.274848: 0.9277,
    4360.277163: 0.9205,
}

W3_PUBLIC_REFERENCE: Dict[str, Any] = {
    "baseline_host_flux_fraction": 0.2619,
    "baseline_host_fraction_stat_se": 0.1512,
    "baseline_host_excess_stat_only_sigma": 0.4312,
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
    "mast_api_invoke": "https://mast.stsci.edu/api/v0/invoke",
    "irsa_ztf_ibe_search": "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci",
    "irsa_ztf_ibe_data": "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/",
    "irsa_ztf_lightcurve_api": "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
    "irsa_ztf_s3_dr24_lc_hats_base": "https://ipac-irsa-ztf.s3.us-east-1.amazonaws.com/ztf/enhanced/dr24/lc/hats/ztf_dr24_lc-hats/",
    "irsa_tap_sync": "https://irsa.ipac.caltech.edu/TAP/sync",
    "unwise_allwise_coadds_base": "https://unwise.me/data/allwise/unwise-coadds/fulldepth/",
    "vizier_cfa_tap_sync": "https://vizier.cfa.harvard.edu/viz-bin/votable",
    "vizier_cfa_asu_tsv": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
}

# Documented fail-closed expected-value parity tolerances
PARITY_TOLERANCES: Dict[str, Any] = {
    "trap1_full_frac_abs": 0.015,
    "trap1_smoke_r1_min_frac": 0.65,
    "trap1_smoke_r2_flat20_min_frac": 0.90,
    "trap1_smoke_r3_max_frac": 0.05,
    "trap1_full_crowding_ratio_rel": 0.25,
    "trap2_s110_att_chi2_rel": 0.02,
    "trap2_s110_shift_chi2_rel": 0.08,
    "trap2_s110_amp_abs": 0.02,
    "trap2_s110_shift_px_abs": 0.05,
    "trap2_s64_bleed_peak_rel": 0.02,
    "trap2_s64_raw_3x3_diff_pct_abs": 0.50,
    "trap3_full_frac_abs": 0.015,
    "trap4_full_frac_abs": 0.025,
    "trap4_full_paired_stars_abs": 3,
    "trap4_full_transit_count_rel": 0.02,
    "trap4_full_resid_med_kms_abs": 0.25,
    "trap4_full_tail_ratio_rel": 0.15,
    "trap4_full_rms_improved_stars_abs": 5,
    "trap4_full_broken_orbit_count_abs": 2,
    "trap4_full_ext_med_kms_abs": 0.50,
    "trap5_ztf_r2_abs": 0.02,
    "trap5_ztf_z_sigma_abs": 0.25,
    "trap5_w3_baseline_host_frac_abs": 0.010,
    "trap5_w3_baseline_stat_sigma_abs": 0.050,
    "trap5_w3_grid_min_host_frac_abs": 0.015,
    "trap5_w3_grid_median_host_frac_abs": 0.015,
    "trap5_w3_grid_max_host_frac_abs": 0.015,
    "trap5_w3_grid_min_stat_sigma_abs": 0.10,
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
        "cutout_size": 7,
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
            "acq & 4096 == 0); exact transit_id matching across Regime 1 (xp & 8554 == 0), "
            "Regime 2 (hw-clean keeping Bit 7: proc & 8554 == 0), and Regime 3 (proc & 8682 == 0)."
        ),
    },
    "trap2": {
        "name": "TESS Sector 110 Cross-Camera Pointing (7x7 Cubic-Spline Shift) & Sector 64 Bleed Column (15x15)",
        "primary_archive": "MAST TESSCut Live FFI Cutouts (S110 Cam 1-4 & S64 Cam 3-1)",
        "endpoints": [
            PUBLIC_ENDPOINTS["mast_tesscut_astrocut"],
            PUBLIC_ENDPOINTS["gaia_dr4_tap_sync"],
        ],
        "selection_summary": (
            "Fetch live 7x7 S110 cutout for DR4 3203626624464125696 (FFIINDEX 1353362, BTJD "
            "4360.27485 & 4360.27716), build quiet median template from |dt| in [0.05, 0.40] d "
            "(n=250/251 cadences) with border-median sky subtraction, fit nested attenuation vs "
            "cubic-spline shift+amplitude models; fetch live 15x15 S64 cutout for DR4 5233834472477656960 "
            "(FFIINDEX 795003) and compute adjacent-cadence bleed-column difference image."
        ),
    },
    "trap3": {
        "name": "Gaia DR4 Silent-Zero ipd_frac_multi_peak Recovery via all_source_astrometry Join",
        "primary_archive": "ESA Gaia DR4 TAP (gaia_source LEFT JOIN all_source_astrometry on 657 public open NSS IDs)",
        "endpoints": [PUBLIC_ENDPOINTS["gaia_dr4_tap_sync"]],
        "selection_summary": (
            "Query gaiadr4.gaia_source LEFT JOIN gaiadr4.all_source_astrometry (with ESA CDN "
            "Parquet fallback) on the 657/689 (95.4%) publicly released open NSS IDs (32 active "
            "follow-up targets withheld), verifying silent-zero ipd_frac_multi_peak recovery."
        ),
    },
    "trap4": {
        "name": "Gaia DR4 RVS Joint Bit 20, Paired LOO Keplerian Orbit Purity (h < 0.85), & External Spectrograph Ruler",
        "primary_archive": "ESA Gaia DR4 CDN RvsEpochParametersSingle + Orbital NSS Orbits + Live Harvard CfA VizieR",
        "endpoints": [
            PUBLIC_ENDPOINTS["gaia_dr4_cdn_rvs_epoch_base"],
            PUBLIC_ENDPOINTS["gaia_dr4_cdn_nss_two_body_orbit_base"],
            PUBLIC_ENDPOINTS["vizier_cfa_asu_tsv"],
        ],
        "selection_summary": (
            "Stream ESA DR4 CDN RvsEpochParametersSingle Parquet shards on released public open "
            "NSS IDs, verify exact 5-star Table A4 check, filter solution_type='Orbital', "
            "evaluate Section 6.4 paired zero-leakage LOO Keplerian residuals (h < 0.85), broken-orbit "
            "McNemar cuts, high-SNR control (SNR>=5 & err<=10), cohort outlier purity, and live "
            "Harvard CfA VizieR external spectrograph ruler (APOGEE/GALAH/LAMOST MRS/LRS/RAVE) "
            "with no artificial star cap under --all-public."
        ),
    },
    "trap5": {
        "name": "Cross-Survey Hygiene: ZTF DR24 2D Extinction Plane (LOO) & Live 675-Config unWISE W3 Envelope",
        "primary_archive": "IRSA IBE ZTF + NASA/IPAC AWS S3 ZTF DR24 HATS Parquet + IRSA TAP + live unWISE AllWISE W3 FITS",
        "endpoints": [
            PUBLIC_ENDPOINTS["irsa_ztf_ibe_search"],
            PUBLIC_ENDPOINTS["irsa_ztf_s3_dr24_lc_hats_base"],
            PUBLIC_ENDPOINTS["irsa_tap_sync"],
            PUBLIC_ENDPOINTS["unwise_allwise_coadds_base"],
        ],
        "selection_summary": (
            "Verify live ZTF expid 320253966 metadata (INFOBITS=33554433), stream all 19 exact "
            "public same-CCD ZTF DR24 OIDs (target + 18 peers) live from official NASA/IPAC AWS "
            "S3 HATS Parquet for 2D spatial extinction plane LOO calibration (explicitly reporting "
            "DEGRADED_FALLBACK if archive streaming fails), and compute live 675-config 4-factor "
            "unWISE W3 envelope on 17x17 AllWISE J2010.5 PM-propagated target + VHS DR5 galaxy coordinates."
        ),
    },
}

ALL_TRAPS = ("trap1", "trap2", "trap3", "trap4", "trap5")


# =============================================================================
# FAIL-CLOSED PARITY ENGINE & PURE-STDLIB STATISTICAL HELPERS
# =============================================================================
def evaluate_parity_checks(checks: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    """
    Evaluate explicit expected-value parity assertions fail-closed.
    Each check specifies: name, passed (bool), and observed/expected/tolerance details.
    """
    n_total = len(checks)
    failed = [c for c in checks if not bool(c.get("passed"))]
    return {
        "n_checks": n_total,
        "n_passed": n_total - len(failed),
        "n_failed": len(failed),
        "all_passed": (n_total > 0) and (len(failed) == 0),
        "failed_names": [str(c.get("name", "unnamed")) for c in failed],
        "checks": list(checks),
    }


def _make_abs_check(name: str, observed: Optional[float], expected: float, tol: float) -> Dict[str, Any]:
    if observed is None or not math.isfinite(observed):
        return {
            "name": name,
            "kind": "abs_tol",
            "observed": observed,
            "expected": expected,
            "abs_delta": None,
            "tolerance": tol,
            "passed": False,
        }
    delta = abs(observed - expected)
    return {
        "name": name,
        "kind": "abs_tol",
        "observed": round(observed, 5),
        "expected": round(expected, 5),
        "abs_delta": round(delta, 5),
        "tolerance": tol,
        "passed": delta <= tol,
    }


def _make_rel_check(name: str, observed: Optional[float], expected: float, rel_tol: float) -> Dict[str, Any]:
    if observed is None or not math.isfinite(observed) or expected == 0.0:
        return {
            "name": name,
            "kind": "rel_tol",
            "observed": observed,
            "expected": expected,
            "rel_delta": None,
            "tolerance": rel_tol,
            "passed": False,
        }
    rel = abs(observed - expected) / abs(expected)
    return {
        "name": name,
        "kind": "rel_tol",
        "observed": round(observed, 5),
        "expected": round(expected, 5),
        "rel_delta": round(rel, 5),
        "tolerance": rel_tol,
        "passed": rel <= rel_tol,
    }


def _make_bool_check(name: str, condition: bool, detail: Any = None) -> Dict[str, Any]:
    return {"name": name, "kind": "bool", "passed": bool(condition), "detail": detail}


def resolve_overall_status(trap_statuses: Sequence[str], offline_pass: bool) -> Tuple[str, int]:
    """
    Fail-closed top-level status & exit code resolver:
      - offline validation fail or missing optional deps -> exit 2
      - any FAILED_PARITY -> FAILED_PARITY (exit 3)
      - any ERROR -> ERROR (exit 1)
      - any DEGRADED_FALLBACK -> DEGRADED_FALLBACK (exit 4)
      - all OK -> OK (exit 0)
    """
    if not offline_pass:
        return "OFFLINE_VALIDATION_FAILED", 2
    if any(s == "MISSING_OPTIONAL_DEPENDENCY" for s in trap_statuses):
        return "MISSING_OPTIONAL_DEPENDENCY", 2
    if any(s == "FAILED_PARITY" for s in trap_statuses):
        return "FAILED_PARITY", 3
    if any(s in ("ERROR", "PARTIAL") for s in trap_statuses):
        return "ERROR", 1
    if any(s == "DEGRADED_FALLBACK" for s in trap_statuses):
        return "DEGRADED_FALLBACK", 4
    if any(s != "OK" for s in trap_statuses):
        return "ERROR", 1
    return "OK", 0


def required_mask(row: Dict[str, Any], key: str) -> int:
    """Strictly parse a required uint64 archive bitmask; raise ValueError if absent or malformed."""
    val = kit._parse_u64_strict(row.get(key))
    if val is None:
        raise ValueError(f"Missing or malformed required uint64 mask: {key}")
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


def fisher_exact_two_sided_p(a: int, b: int, c: int, d: int) -> float:
    """Exact two-sided Fisher test p-value for 2x2 table [[a, b], [c, d]] (pure stdlib)."""
    if min(a, b, c, d) < 0:
        raise ValueError("2x2 contingency table counts must be non-negative")
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    if n == 0:
        return 1.0

    def _log_pmf(x: int) -> float:
        return (
            math.lgamma(r1 + 1)
            + math.lgamma(r2 + 1)
            + math.lgamma(c1 + 1)
            + math.lgamma(n - c1 + 1)
            - math.lgamma(n + 1)
            - math.lgamma(x + 1)
            - math.lgamma(r1 - x + 1)
            - math.lgamma(c1 - x + 1)
            - math.lgamma(r2 - c1 + x + 1)
        )

    xmin = max(0, c1 - r2)
    xmax = min(r1, c1)
    log_p_obs = _log_pmf(a)
    tol = 1.0e-12
    p_sum = 0.0
    for x in range(xmin, xmax + 1):
        lp = _log_pmf(x)
        if lp <= log_p_obs + tol:
            p_sum += math.exp(lp)
    return min(1.0, max(0.0, p_sum))


def fisher_exact_greater_p(a: int, b: int, c: int, d: int) -> float:
    """Exact one-sided Fisher upper-tail p-value P(X >= a) for 2x2 table [[a, b], [c, d]]."""
    if min(a, b, c, d) < 0:
        raise ValueError("2x2 contingency table counts must be non-negative")
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    if n == 0 or r1 == 0 or r2 == 0:
        return 1.0
    xmax = min(r1, c1)
    if a > xmax:
        return 0.0
    xmin = max(0, c1 - r2)
    if a <= xmin:
        return 1.0
    const = (
        math.lgamma(r1 + 1)
        + math.lgamma(r2 + 1)
        + math.lgamma(c1 + 1)
        + math.lgamma(n - c1 + 1)
        - math.lgamma(n + 1)
    )
    p_sum = 0.0
    for x in range(a, xmax + 1):
        lp = (
            const
            - math.lgamma(x + 1)
            - math.lgamma(r1 - x + 1)
            - math.lgamma(c1 - x + 1)
            - math.lgamma(r2 - c1 + x + 1)
        )
        p_sum += math.exp(lp)
    return min(1.0, max(0.0, p_sum))


def mcnemar_exact_one_sided_p(cleared: int, newly_triggered: int) -> float:
    """Exact one-sided McNemar binomial p-value P(Bin(cleared+newly_triggered, 0.5) >= cleared)."""
    n = cleared + newly_triggered
    if n <= 0:
        return 1.0
    p_sum = 0.0
    denom = float(1 << n)
    for k in range(cleared, n + 1):
        p_sum += math.comb(n, k) / denom
    return min(1.0, max(0.0, p_sum))


def mann_whitney_u_test(
    x: Sequence[float],
    y: Sequence[float],
    alternative: str = "greater",
) -> Dict[str, Any]:
    """Tie-corrected Mann-Whitney U test (uses scipy if available, else exact normal approx)."""
    xs = [float(v) for v in x if math.isfinite(float(v))]
    ys = [float(v) for v in y if math.isfinite(float(v))]
    nx, ny = len(xs), len(ys)
    if nx == 0 or ny == 0:
        return {"n_x": nx, "n_y": ny, "u_stat": None, "p_value": None, "alternative": alternative}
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
    i = 0
    while i < n_tot:
        j = i + 1
        while j < n_tot and combined[j][0] == combined[i][0]:
            j += 1
        avg_rank = 0.5 * ((i + 1) + j)
        t = j - i
        if t > 1:
            tie_term += t * t * t - t
        for k in range(i, j):
            if combined[k][1] == 0:
                r_x += avg_rank
        i = j
    u_x = r_x - nx * (nx + 1) / 2.0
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
) -> Dict[str, Any]:
    """Paired Wilcoxon signed-rank test (scipy if available, else tie-corrected stdlib)."""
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
    try:
        from scipy.stats import wilcoxon  # type: ignore[import-not-found]

        res = wilcoxon(nz, alternative=alternative)
        return {
            "n_pairs": n_pairs,
            "n_x_gt_y": n_pos,
            "n_x_lt_y": n_neg,
            "w_stat": round(float(res.statistic), 4),
            "p_value": float(res.pvalue),
            "alternative": alternative,
            "backend": "scipy",
        }
    except ImportError:
        pass

    ranked = sorted((abs(d), 1 if d > 0.0 else -1) for d in nz)
    w_plus = 0.0
    tie_sum = 0.0
    i = 0
    while i < n_nz:
        j = i + 1
        while j < n_nz and ranked[j][0] == ranked[i][0]:
            j += 1
        avg_r = 0.5 * ((i + 1) + j)
        t = j - i
        if t > 1:
            tie_sum += t * t * t - t
        for k in range(i, j):
            if ranked[k][1] > 0:
                w_plus += avg_r
        i = j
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
    exact schema-v3 quality gates and exact transit_id matching against clean G.
    """
    sid = kit.lossless_id(source_id)
    g_clean: Dict[str, Tuple[float, float]] = {}
    g_mags: List[float] = []
    for r in transits:
        tid_raw = r.get("transit_id")
        gt = kit._finite(r.get("g_obs_time"))
        gm = kit._finite(r.get("g_mag"))
        gfoe = kit._finite(r.get("g_flux_over_error"))
        if tid_raw is None or gt is None or gm is None or gfoe is None:
            continue
        if not (2.0 < gm < 23.0 and gfoe >= 5.0):
            continue
        acq = int(r.get("transit_acq_flags") or 0)
        if (acq & kit.GAIA_TRANSIT_ACQ_BIT12_MASK) != 0:
            continue
        pccd = r.get("phot_ccd_proc_flags")
        if not isinstance(pccd, (list, tuple)) or len(pccd) < 10:
            continue
        n_af_clean = sum(1 for k in range(1, 10) if (int(pccd[k]) & 362) == 0)
        if n_af_clean < 5:
            continue
        tid = kit.lossless_id(tid_raw)
        g_clean[tid] = (gt, gm)
        g_mags.append(gm)

    if len(g_mags) < 3:
        return {"source_id": sid, "eligible_r1": False, "regimes": {}}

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
        band_eligible = False
        for band, t_col, m_col, f_col in (
            ("BP", "bp_obs_time", "bp_mag", "bp_flux_over_error"),
            ("RP", "rp_obs_time", "rp_mag", "rp_flux_over_error"),
        ):
            clean_pts: List[Tuple[str, float, float, bool]] = []
            for r in transits:
                tid_raw = r.get("transit_id")
                bt = kit._finite(r.get(t_col))
                bm = kit._finite(r.get(m_col))
                bfoe = kit._finite(r.get(f_col))
                if tid_raw is None or bt is None or bm is None or bfoe is None:
                    continue
                if not (2.0 < bm < 23.0 and bfoe >= 5.0):
                    continue
                acq = int(r.get("transit_acq_flags") or 0)
                pccd = r.get("phot_ccd_proc_flags")
                xp = r.get("xp_ccd_info_flags")
                if not isinstance(pccd, (list, tuple)) or len(pccd) < 12:
                    continue
                if not isinstance(xp, (list, tuple)) or len(xp) < 2:
                    continue
                dec = kit.classify_gaia_dr4_epoch_flags(acq, pccd, xp, band, kit_regime)
                if not dec["pass_regime"]:
                    continue
                clean_pts.append((kit.lossless_id(tid_raw), bt, bm, bool(dec["bit7_5mad_outlier"])))

            if len(clean_pts) < 5:
                continue
            band_eligible = True
            b_med = statistics.median(pt[2] for pt in clean_pts)

            for tid, bt, bm, bit7 in clean_pts:
                db = bm - b_med
                abs_db = abs(db)
                if abs_db < isolated_min_abs_delta_mag:
                    continue
                near_ts: List[float] = []
                for _, ot, om, _ in clean_pts:
                    od = om - b_med
                    if abs(ot - bt) <= neighbor_window_days and abs(od) >= neighbor_min_abs_delta_mag and (od * db > 0.0):
                        if not any(abs(ot - seen) <= 1.0e-6 for seen in near_ts):
                            near_ts.append(ot)
                if len(near_ts) > 1:
                    continue
                if best_peak is None or abs_db > best_peak["abs_delta_band_mag"]:
                    g_hit = g_clean.get(tid)
                    dg = (g_hit[1] - g_med) if g_hit is not None else None
                    same_sign_confirm = (dg is not None) and (dg * db > 0.0) and (abs(dg) >= 0.20)
                    best_peak = {
                        "band": band,
                        "transit_id": tid,
                        "obs_time": bt,
                        "delta_band_mag": round(db, 5),
                        "abs_delta_band_mag": round(abs_db, 5),
                        "bit7_set": bit7,
                        "g_matched": g_hit is not None,
                        "delta_g_mag": round(dg, 5) if dg is not None else None,
                        "flat_lt_0p20": (dg is not None) and (abs(dg) < 0.20),
                        "flat_lt_0p10": (dg is not None) and (abs(dg) < 0.10),
                        "flagged_fixed_branch_a": (dg is not None) and (not same_sign_confirm),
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
) -> Dict[str, Any]:
    ny = len(event_stamp)
    nx = len(event_stamp[0])
    cx = 0.5 * (nx - 1)
    cy = 0.5 * (ny - 1)
    ev_flat = [float(event_stamp[y][x]) for y in range(ny) for x in range(nx)]
    if pixel_err_stamp is not None:
        wt_flat = [1.0 / (float(pixel_err_stamp[y][x]) ** 2) for y in range(ny) for x in range(nx)]
    else:
        wt_flat = [1.0] * (nx * ny)
    dx_c = [float(x) - cx for y in range(ny) for x in range(nx)]
    dy_c = [float(y) - cy for y in range(ny) for x in range(nx)]
    n_pix = nx * ny

    def _fit_at(dx: float, dy: float, fix_unit_amp: bool) -> Tuple[float, float, List[float]]:
        sh = shift_fn(quiet_template, dx, dy)
        t_flat = [float(sh[y][x]) for y in range(ny) for x in range(nx)]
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
    return {
        "interpolator": interpolator_name,
        "model_attenuation_only": {
            "chi2_Q": round(q_att, 4),
            "amplitude_scale": round(a_att, 4),
            "sky_plane_bg0_gx_gy": [round(v, 4) for v in bg_att],
        },
        "model_pure_shift_unit_amplitude": {
            "chi2_Q": round(q_sh, 4),
            "fitted_shift_dx_dy_px": [round(dx_sh, 4), round(dy_sh, 4)],
            "sky_plane_bg0_gx_gy": [round(v, 4) for v in bg_sh],
        },
        "model_shift_and_amplitude": {
            "chi2_Q": round(q_sa, 4),
            "fitted_shift_dx_dy_px": [round(dx_sa, 4), round(dy_sa, 4)],
            "recovered_amplitude_scale": round(a_sa, 4),
            "sky_plane_bg0_gx_gy": [round(v, 4) for v in bg_sa],
        },
        "chi2_reduction_vs_attenuation_pct": round(q_red_pct, 2),
    }


def fit_tess_7x7_bilinear_shift(
    event_stamp: Sequence[Sequence[float]],
    quiet_template: Sequence[Sequence[float]],
    pixel_err_stamp: Optional[Sequence[Sequence[float]]] = None,
    search_radius_px: float = 3.0,
    coarse_step_px: float = 0.25,
    fine_step_px: float = 0.05,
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
    )


def fit_tess_7x7_cubic_shift(
    event_stamp: Sequence[Sequence[float]],
    quiet_template: Sequence[Sequence[float]],
    pixel_err_stamp: Optional[Sequence[Sequence[float]]] = None,
    search_radius_px: float = 3.0,
    coarse_step_px: float = 0.25,
    fine_step_px: float = 0.05,
) -> Dict[str, Any]:
    """
    Exact Section 4.1 / Table 2 7x7 cubic-spline pointing-shift forward model
    (scipy.ndimage.shift order=3 mode='constant' cval=0.0 + Nelder-Mead sub-pixel
    refinement when scipy is available; falls back to toolkit Catmull-Rom bicubic
    in pure stdlib).
    """
    try:
        import numpy as np  # type: ignore[import-not-found]
        from scipy.ndimage import shift as nd_shift  # type: ignore[import-not-found]

        tmpl_arr = np.asarray(quiet_template, dtype=np.float64)

        def _scipy_cubic(_t: Any, dx: float, dy: float) -> Any:
            return nd_shift(tmpl_arr, (dy, dx), order=3, mode="constant", cval=0.0)

        return _fit_7x7_with_shifter(
            event_stamp,
            quiet_template,
            pixel_err_stamp,
            _scipy_cubic,
            "cubic_spline_order3_scipy",
            search_radius_px=search_radius_px,
            coarse_step_px=coarse_step_px,
            fine_step_px=fine_step_px,
            refine_nelder_mead=True,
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
        )


def analyze_tess_s64_bleed_cutout(
    event_stamp: Sequence[Sequence[float]],
    prev_stamp: Sequence[Sequence[float]],
    target_xy: Tuple[float, float] = (7.0634, 7.2846),
) -> Dict[str, Any]:
    """Sector 64 15x15 adjacent-cadence difference-image bleed-column analyzer."""
    ny = len(event_stamp)
    nx = len(event_stamp[0])
    tx, ty = target_xy
    cx, cy = int(round(tx)), int(round(ty))
    bleed_peak = -float("inf")
    bleed_peak_xy = [0, 0]
    n_bleed_gt_2000 = 0
    max_abs_diff = 0.0
    max_diff_val = 0.0
    max_diff_xy = [0, 0]
    ann_ev: List[float] = []
    ann_prev: List[float] = []
    quiet_right_ev: List[float] = []
    quiet_right_prev: List[float] = []
    raw_3x3_ev = 0.0
    raw_3x3_prev = 0.0

    for y in range(ny):
        for x in range(nx):
            ev = float(event_stamp[y][x])
            pv = float(prev_stamp[y][x])
            if not (math.isfinite(ev) and math.isfinite(pv)):
                continue
            if ev > bleed_peak:
                bleed_peak = ev
                bleed_peak_xy = [x, y]
            if ev > 2000.0:
                n_bleed_gt_2000 += 1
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

    diff_3x3 = raw_3x3_ev - raw_3x3_prev
    diff_3x3_pct = (100.0 * diff_3x3 / raw_3x3_prev) if raw_3x3_prev != 0.0 else 0.0
    ann_ev_mean = statistics.fmean(ann_ev) if ann_ev else 0.0
    ann_prev_mean = statistics.fmean(ann_prev) if ann_prev else 0.0
    qr_ev_med = statistics.median(quiet_right_ev) if quiet_right_ev else 0.0
    qr_prev_med = statistics.median(quiet_right_prev) if quiet_right_prev else 0.0
    net_3x3_unmasked_ev = raw_3x3_ev - 9.0 * ann_ev_mean
    net_3x3_quiet_ev = raw_3x3_ev - 9.0 * qr_ev_med
    net_3x3_quiet_prev = raw_3x3_prev - 9.0 * qr_prev_med
    net_quiet_ratio = (net_3x3_quiet_ev / net_3x3_quiet_prev) if net_3x3_quiet_prev > 0.0 else None

    bleed_col_aligned = (cx - 3 <= bleed_peak_xy[0] <= cx - 2)
    return {
        "stamp_shape": [ny, nx],
        "bleed_peak_e_per_s_px": round(bleed_peak, 4),
        "bleed_peak_xy_px": bleed_peak_xy,
        "bleed_column_aligned_west_2_to_3_px": bleed_col_aligned,
        "n_pixels_gt_2000_e_per_s": n_bleed_gt_2000,
        "adjacent_diff_max_step_e_per_s_px": round(max_diff_val, 4),
        "adjacent_diff_max_step_xy_px": max_diff_xy,
        "unmasked_inner_annulus_mean_prev_e_per_s_px": round(ann_prev_mean, 4),
        "unmasked_inner_annulus_mean_event_e_per_s_px": round(ann_ev_mean, 4),
        "raw_3x3_prev_e_per_s": round(raw_3x3_prev, 4),
        "raw_3x3_event_e_per_s": round(raw_3x3_ev, 4),
        "adjacent_3x3_raw_diff_e_per_s": round(diff_3x3, 4),
        "adjacent_3x3_raw_diff_pct": round(diff_3x3_pct, 4),
        "net_3x3_unmasked_annulus_event_e_per_s": round(net_3x3_unmasked_ev, 4),
        "net_3x3_quiet_right_half_event_e_per_s": round(net_3x3_quiet_ev, 4),
        "net_3x3_quiet_right_half_ratio_vs_prev": round(net_quiet_ratio, 5) if net_quiet_ratio is not None else None,
        "bleed_column_culprit_confirmed": bleed_col_aligned and (bleed_peak > 50000.0) and (abs(max_diff_val) > 2000.0) and (abs(diff_3x3_pct) < 1.0),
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

    for wf in (0.8, 0.9, 1.0, 1.1, 1.2):
        st = sig_nom * wf
        inv2_st2 = -0.5 / (st * st)
        pt_raw = [math.exp(inv2_st2 * ((xf[k] - tx) ** 2 + (yf[k] - ty) ** 2)) for k in range(n_fit)]
        pt_sum = sum(pt_raw)
        pt = [v / pt_sum for v in pt_raw]
        for gm in (1.0, 1.15, 1.30):
            sg = sig_nom * wf * gm
            inv2_sg2 = -0.5 / (sg * sg)
            for s_par_as in (-0.5, -0.3, 0.0, 0.3, 0.5):
                for s_perp_as in (-0.3, 0.0, 0.3):
                    gx_s = gx + (s_par_as * ux + s_perp_as * px_u) / pixscale_arcsec
                    gy_s = gy + (s_par_as * uy + s_perp_as * py_u) / pixscale_arcsec
                    pg_raw = [math.exp(inv2_sg2 * ((xf[k] - gx_s) ** 2 + (yf[k] - gy_s) ** 2)) for k in range(n_fit)]
                    pg_sum = sum(pg_raw)
                    pg = [v / pg_sum for v in pg_raw]
                    for sky_mode in ("ann_fixed", "free_const", "free_plane"):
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
                            continue
                        beta = [sum(cov[i][j] * atb[j] for j in range(n_par)) for i in range(n_par)]
                        ft, fg = beta[0], beta[1]
                        tot = ft + fg
                        if tot <= 0.0:
                            continue
                        hf = ft / tot
                        gf = fg / tot
                        g0 = fg / (tot * tot)
                        g1 = -ft / (tot * tot)
                        var_hf = (
                            g0 * g0 * cov[0][0]
                            + 2.0 * g0 * g1 * cov[0][1]
                            + g1 * g1 * cov[1][1]
                        )
                        hf_se = math.sqrt(max(1.0e-18, var_hf))
                        z_ex = (hf - photosphere_frac) / hf_se
                        host_fracs.append(hf)
                        gal_fracs.append(gf)
                        stat_sigmas.append(z_ex)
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
                            }

    return {
        "n_configurations": len(host_fracs),
        "n_fit_pixels": n_fit,
        "annulus_sky_dn": round(ann_sky, 4),
        "baseline_wf1p0_point_gal_0shift_free_plane": baseline,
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
    at fixed astrometric ephemeris (P, e, t_peri_tcb_d), matching Section 6.4:
      - Exact error floor err >= 1e-3 km/s
      - Exact LOO leverage gate h_ii < 0.85 (high-leverage epochs excluded from LOO stats)
      - Returns gamma, K1, f_M_spec, rms, chi2_nu, and masked LOO residuals/pred SEs.
    """
    n = len(times_d)
    if n < 5 or period_d <= 0.0 or not (0.0 <= ecc < 1.0):
        return None
    rows = [_kepler_design_row(float(t), period_d, ecc, t_peri_tcb_d) for t in times_d]
    sigs = [max(1.0e-3, float(e)) for e in rv_errs]
    ws = [1.0 / (s * s) for s in sigs]

    ata = [[0.0] * 3 for _ in range(3)]
    atb = [0.0] * 3
    for k in range(n):
        w = ws[k]
        phi = rows[k]
        y = float(rvs[k])
        for i in range(3):
            atb[i] += w * phi[i] * y
            for j in range(3):
                ata[i][j] += w * phi[i] * phi[j]
    cov = kit._invert_small_matrix(ata)
    if cov is None:
        return None

    # Condition-number guard via Frobenius norm of X^T W X and its inverse (cond <= 1e4 -> ||A||*||A^-1|| <= 1e8)
    norm_a = math.sqrt(sum(ata[i][j] * ata[i][j] for i in range(3) for j in range(3)))
    norm_inv = math.sqrt(sum(cov[i][j] * cov[i][j] for i in range(3) for j in range(3)))
    if not (math.isfinite(norm_a * norm_inv) and (norm_a * norm_inv) <= 1.0e8):
        return None

    beta = [sum(cov[i][j] * atb[j] for j in range(3)) for i in range(3)]

    in_res: List[float] = []
    loo_valid: List[bool] = []
    loo_res: List[Optional[float]] = []
    loo_pred_se: List[Optional[float]] = []
    chi2 = 0.0
    for k in range(n):
        phi = rows[k]
        pred = beta[0] * phi[0] + beta[1] * phi[1] + beta[2] * phi[2]
        r_k = float(rvs[k]) - pred
        in_res.append(r_k)
        chi2 += ws[k] * r_k * r_k
        quad = sum(phi[i] * cov[i][j] * phi[j] for i in range(3) for j in range(3))
        h_kk = ws[k] * quad
        if h_kk < loo_leverage_max:
            loo_valid.append(True)
            loo_res.append(r_k / (1.0 - h_kk))
            loo_pred_se.append(sigs[k] / math.sqrt(1.0 - h_kk))
        else:
            loo_valid.append(False)
            loo_res.append(None)
            loo_pred_se.append(None)

    rms = math.sqrt(sum(r * r for r in in_res) / n)
    chi2_nu = chi2 / max(1, n - 3)
    k1 = math.hypot(beta[1], beta[2])
    fm_spec = G_MSUN_KMS_D * period_d * (k1 ** 3) * ((1.0 - ecc * ecc) ** 1.5)
    return {
        "n": n,
        "beta": beta,
        "cov": cov,
        "intercept_kms": round(beta[0], 4),
        "gamma_kms": round(beta[0] - ecc * beta[1], 4),
        "k1_kms_exact": k1,
        "fm_spec_msun_exact": fm_spec,
        "k1_kms": round(k1, 4),
        "fm_spec_msun": round(fm_spec, 5),
        "rms_kms": round(rms, 4),
        "chi2_nu": round(chi2_nu, 4),
        "cond_proxy": round(math.sqrt(norm_a * norm_inv), 2),
        "loo_valid": loo_valid,
        "loo_residuals_kms": loo_res,
        "loo_pred_se_kms": loo_pred_se,
    }


def chrono_predictive_q_common_test(
    all_rows: Sequence[Tuple[float, float, float, Optional[float]]],
    cln_rows: Sequence[Tuple[float, float, float, Optional[float]]],
    period_d: float,
    ecc: float,
    t_peri_tcb_d: float,
) -> Optional[Dict[str, Any]]:
    """
    Common-evaluation-set 55%/45% chronological predictive_Q: uses ONE chronological cutoff
    on all valid epochs, fits WLS via fit_fixed_ephemeris_keplerian_rv (requiring >= 5
    training epochs & cond <= 1e4) on train_all vs train_clean, and evaluates both on
    IDENTICAL held-out clean epochs test_common using a single constant predictor estimated
    strictly from clean training data.
    """
    if len(cln_rows) < 8:
        return None
    ordered = sorted(all_rows, key=lambda r: float(r[0]))
    k = max(4, int(round(0.55 * len(ordered))))
    cutoff = float(ordered[k - 1][0])
    tr_all = [r for r in all_rows if float(r[0]) <= cutoff]
    tr_cln = [r for r in cln_rows if float(r[0]) <= cutoff]
    te_common = [r for r in cln_rows if float(r[0]) > cutoff]
    if len(tr_cln) < 5 or len(te_common) < 3:
        return None

    fa = fit_fixed_ephemeris_keplerian_rv(
        [float(r[0]) for r in tr_all], [float(r[1]) for r in tr_all], [float(r[2]) for r in tr_all],
        period_d, ecc, t_peri_tcb_d,
    )
    fc = fit_fixed_ephemeris_keplerian_rv(
        [float(r[0]) for r in tr_cln], [float(r[1]) for r in tr_cln], [float(r[2]) for r in tr_cln],
        period_d, ecc, t_peri_tcb_d,
    )
    if fa is None or fc is None:
        return None
    b_all = fa["beta"]
    b_cln = fc["beta"]

    ws_c = [1.0 / (max(1.0e-3, float(r[2])) ** 2) for r in tr_cln]
    mu_const = sum(w * float(r[1]) for w, r in zip(ws_c, tr_cln)) / sum(ws_c)
    sse_const = sum((float(r[1]) - mu_const) ** 2 for r in te_common)
    if sse_const <= 1.0e-9:
        return None

    def _sse(beta: Sequence[float]) -> float:
        tot = 0.0
        for t, y, _, _ in te_common:
            phi = _kepler_design_row(float(t), period_d, ecc, t_peri_tcb_d)
            tot += (float(y) - (beta[0] * phi[0] + beta[1] * phi[1] + beta[2] * phi[2])) ** 2
        return tot

    qb = 1.0 - _sse(b_all) / sse_const
    qa = 1.0 - _sse(b_cln) / sse_const
    if not (math.isfinite(qb) and math.isfinite(qa)):
        return None
    return {"q_before": qb, "q_after": qa, "n_train_cln": len(tr_cln), "n_test_common": len(te_common)}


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


def parse_vizier_external_rv_record(rec: Dict[str, str]) -> Tuple[Optional[float], Optional[float], str]:
    """
    Parse one Harvard CfA VizieR external spectrograph record with exact Section 6.4
    quality gates, including LAMOST DR7 MRS snr >= 5.0 AND |RVb0 - RVr0| <= 50.0 km/s.
    Returns (rv_kms, err_kms, survey_name).
    """
    sv = str(rec.get("_survey", ""))

    def _flt(key: str) -> Optional[float]:
        return kit._finite(rec.get(key))

    if sv == "APOGEE_DR17":
        return _flt("HRV"), _flt("e_HRV"), sv
    if sv == "GALAH_DR3":
        return _flt("RVgalah"), _flt("e_RVgalah"), sv
    if sv == "LAMOST_DR7_MRS":
        snr = _flt("snr")
        if snr is None or snr < 5.0:
            return None, None, sv
        rvb, rvr = _flt("RVb0"), _flt("RVr0")
        if rvb is not None and rvr is not None and abs(rvb - rvr) > 50.0:
            return None, None, sv
        for rk, ek in (("RVbr0", "e_RVbr0"), ("RVb0", "e_RVb0"), ("RVr0", "e_RVr0")):
            rv = _flt(rk)
            if rv is not None and abs(rv) < 1000.0:
                return rv, _flt(ek), sv
        return None, None, sv
    if sv == "LAMOST_DR7_LRS":
        rv = _flt("RV")
        if rv is not None and abs(rv) < 1000.0:
            return rv, _flt("e_RV"), sv
        return None, None, sv
    if sv == "RAVE_DR6":
        return _flt("HRV"), _flt("e_HRV"), sv
    return None, None, sv


def evaluate_bit20_paired_orbit_purity(
    rvs_by_sid: Dict[str, Sequence[Dict[str, Any]]],
    orbits_by_sid: Dict[str, Dict[str, Any]],
    min_clean_epochs: int = 6,
    loo_leverage_max: float = LOO_LEVERAGE_MAX,
) -> Dict[str, Any]:
    """
    Complete Section 6.4 paired within-star LOO Keplerian accuracy (h < 0.85 plus
    augmented-leverage h_aug < 0.85 sensitivity), restricted high-SNR subset
    (SNR >= 5 & err <= 10), residual-threshold McNemar cuts (RMS > 20/15, chi2_nu > 5/3),
    common-evaluation-set chronological predictive_Q, and live scalar-RV cohort outlier purity.
    """
    cln_loo_abs: List[float] = []
    cln_loo_z_rv: List[float] = []
    cln_loo_z_pred: List[float] = []
    b20_oos_abs: List[float] = []
    b20_oos_z_rv: List[float] = []
    b20_oos_z_pred: List[float] = []
    b20_oos_z_pred_h85: List[float] = []
    star_d_5sig_pred: List[float] = []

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
    q_common_excluded: int = 0
    q_outlier_stars: List[Dict[str, Any]] = []
    star_k1_map: Dict[str, float] = {}
    star_k1_source_map: Dict[str, str] = {}
    star_summaries: List[Dict[str, Any]] = []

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

    for sid, eps in rvs_by_sid.items():
        orb = orbits_by_sid.get(sid)
        cln_rows: List[Tuple[float, float, float, Optional[float]]] = []
        b20_rows: List[Tuple[float, float, float, Optional[float]]] = []
        for ep in eps:
            vf = kit._parse_bool_strict(ep.get("rv_validity_flag"))
            inv = required_mask(ep, "rv_invalid_reason")
            st = required_mask(ep, "radial_velocity_status")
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
        k1_ast_min = (fm_ast / (G_MSUN_KMS_D * per * ((1.0 - ecc * ecc) ** 1.5))) ** (1.0 / 3.0)
        star_k1_map[sid] = k1_ast_min
        star_k1_source_map[sid] = "k1_ast_min_only"
        t_peri_tcb = tp + T_PERI_J2017_5_TO_OBSTIME_D

        all_rows = cln_rows + b20_rows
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
            if is_extreme_out:
                cohort_outlier_before += 1
                if len(cln_rows) >= min_clean_epochs:
                    cohort_outlier_after += 1
            else:
                cohort_clean_before += 1
                if len(cln_rows) >= min_clean_epochs:
                    cohort_clean_after += 1
            cut_flags = {
                "fm_spec_ge_10_and_10x_ast": is_extreme_out,
                "fm_spec_ge_10": fm_spec_all >= 10.0,
                "fm_spec_ge_5": fm_spec_all >= 5.0,
                "fm_spec_ge_1p5": fm_spec_all >= 1.5,
            }
            for ck, is_out_c in cut_flags.items():
                if is_out_c:
                    unphys_cuts[ck]["out_b"] += 1
                    if len(cln_rows) >= min_clean_epochs:
                        unphys_cuts[ck]["out_a"] += 1
                else:
                    unphys_cuts[ck]["cln_b"] += 1
                    if len(cln_rows) >= min_clean_epochs:
                        unphys_cuts[ck]["cln_a"] += 1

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
        if fit_cln is not None and math.isfinite(fit_cln["k1_kms_exact"]):
            star_k1_map[sid] = max(k1_ast_min, min(fit_cln["k1_kms_exact"], 100.0))
            star_k1_source_map[sid] = "max(k1_ast_min, min(k1_clean_wls, 100.0))"

        if len(cln_rows) < min_clean_epochs or len(b20_rows) < 1 or fit_all is None or fit_cln is None:
            continue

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
                if z_p > 5.0:
                    star_b20_k5 += 1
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
            if z_p > 5.0:
                star_cln_k5 += 1
            if snr_v is not None and snr_v >= 5.0 and rve <= 10.0:
                hi_snr_cln_abs.append(ar)
                hi_snr_cln_z.append(ar / rve)

        if star_b20_abs and star_cln_abs:
            star_med_wls_b20.append(statistics.median(star_b20_abs))
            star_med_wls_cln.append(statistics.median(star_cln_abs))
        if fit_all_ols is not None and fit_cln_ols is not None:
            rms_ols_before_list.append(fit_all_ols["rms_kms"])
            rms_ols_after_list.append(fit_cln_ols["rms_kms"])
            b_ols = fit_cln_ols["beta"]
            ob20 = [abs(rv - (b_ols[0] + b_ols[1] * _kepler_design_row(t_rv, per, ecc, t_peri_tcb)[1] + b_ols[2] * _kepler_design_row(t_rv, per, ecc, t_peri_tcb)[2])) for t_rv, rv, _, _ in b20_rows]
            ocln = [abs(fit_cln_ols["loo_residuals_kms"][k]) for k in range(len(cln_rows)) if fit_cln_ols["loo_valid"][k] and fit_cln_ols["loo_residuals_kms"][k] is not None]
            if ob20 and ocln:
                star_med_ols_b20.append(statistics.median(ob20))
                star_med_ols_cln.append(statistics.median(ocln))

        if star_b20_n_h85 > 0 and star_cln_n > 0:
            star_d_5sig_pred.append((star_b20_k5 / star_b20_n_h85) - (star_cln_k5 / star_cln_n))

        rms_before_list.append(fit_all["rms_kms"])
        rms_after_list.append(fit_cln["rms_kms"])
        chi2_before_list.append(fit_all["chi2_nu"])
        chi2_after_list.append(fit_cln["chi2_nu"])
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
            qc_res = chrono_predictive_q_common_test(all_rows, cln_rows, per, ecc, t_peri_tcb)
            if qc_res is not None:
                q_common_before_list.append(qc_res["q_before"])
                q_common_after_list.append(qc_res["q_after"])
            else:
                q_common_excluded += 1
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
        return {"n_paired_stars_fitted": 0, "loo_leverage_max": loo_leverage_max, "star_k1_map": star_k1_map}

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
        }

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
    pred_q_common_summary: Dict[str, Any] = {"n_stars": len(q_common_after_list), "n_excluded": q_common_excluded}
    if q_common_after_list:
        qca = sorted(q_common_after_list)
        qcb = sorted(q_common_before_list)
        kc5 = int(round(0.05 * len(qca)))
        kc1 = max(1, int(round(0.01 * len(qca))))
        n_qc_imp = sum(1 for b, a in zip(q_common_before_list, q_common_after_list) if a > b)
        pred_q_common_summary.update({
            "n_improved": n_qc_imp,
            "frac_improved": round(n_qc_imp / len(q_common_after_list), 4),
            "median_before_after": [round(statistics.median(qcb), 4), round(statistics.median(qca), 4)],
            "trimmed_5pct_mean_before_after": [
                round(statistics.fmean(qcb[kc5:len(qcb) - kc5] or qcb), 4),
                round(statistics.fmean(qca[kc5:len(qca) - kc5] or qca), 4),
            ],
            "trimmed_1pct_mean_before_after": [
                round(statistics.fmean(qcb[kc1:len(qcb) - kc1] or qcb), 4),
                round(statistics.fmean(qca[kc1:len(qca) - kc1] or qca), 4),
            ],
        })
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
        "predictive_Q_common_test_n_cln_ge_8": pred_q_common_summary,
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
        "star_k1_source_counts": {
            "max_k1_ast_min_and_clean_wls": sum(1 for v in star_k1_source_map.values() if v.startswith("max(")),
            "k1_ast_min_only": sum(1 for v in star_k1_source_map.values() if v == "k1_ast_min_only"),
        },
    }


def query_harvard_vizier_external_rvs(
    coords_by_sid: Dict[str, Tuple[float, float]],
    rvs_by_sid: Dict[str, Sequence[Dict[str, Any]]],
    star_k1_map: Optional[Dict[str, float]] = None,
    radius_arcsec: float = 3.5,
    timeout: float = 20.0,
    max_workers: int = 3,
) -> Dict[str, Any]:
    """
    Live Harvard CfA VizieR external spectrograph RV cross-match across ALL supplied
    stars (no hard-coded cap; single 5-catalog request per star over APOGEE DR17,
    GALAH DR3, LAMOST DR7 MRS [SNR >= 5 & |RVb0 - RVr0| <= 50], LAMOST DR7 LRS,
    and RAVE DR6), reporting pooled excess > max(20, 2*K1) and per-survey breakdowns.
    Uses polite concurrency (max_workers=3) and verifies ALL 4 expected VizieR
    #RESOURCE blocks (including final yCat_3283 RAVE DR6) so truncated/throttled
    responses are retried instead of silently dropped.
    """
    res_map = {
        "yCat_5156": "LAMOST_DR7",
        "yCat_3286": "APOGEE_DR17",
        "yCat_75060150": "GALAH_DR3",
        "yCat_3283": "RAVE_DR6",
    }
    survey_priority = ("APOGEE_DR17", "GALAH_DR3", "LAMOST_DR7_MRS", "RAVE_DR6", "LAMOST_DR7_LRS")
    required_resources = ("#RESOURCE=yCat_5156", "#RESOURCE=yCat_3286", "#RESOURCE=yCat_75060150", "#RESOURCE=yCat_3283")

    def _query_one(sid: str, ra: float, dec: float) -> Tuple[str, List[Dict[str, str]], int]:
        qs = urllib.parse.urlencode({
            "-source": "V/156/dr7slrs,V/156/dr7mrs,III/286/catalog,J/MNRAS/506/150/spect,III/283/ravedr6",
            "-c": f"{ra:.6f} {dec:+.6f}",
            "-c.rs": f"{radius_arcsec:.1f}",
            "-out": "RAJ2000,DEJ2000,ObsID,MObsID,RV,e_RV,RVb0,e_RVb0,RVr0,e_RVr0,RVbr0,e_RVbr0,HRV,e_HRV,RVgalah,e_RVgalah,snr",
        })
        primary_url = f"{PUBLIC_ENDPOINTS['vizier_cfa_asu_tsv']}?{qs}"
        txt: Optional[str] = None
        for attempt in range(5):
            try:
                cand = _http_get_text(primary_url, timeout=timeout, retries=2)
                if (
                    "<html" not in cand[:512].lower()
                    and "CatalogsExamined=5" in cand
                    and all(tok in cand for tok in required_resources)
                    and "#Column\te_HRV" in cand.split("#RESOURCE=yCat_3283", 1)[1]
                ):
                    txt = cand
                    break
            except Exception:
                pass
            time.sleep(0.5 * (attempt + 1))
        if txt is None:
            return sid, [], 1
        matches: List[Dict[str, str]] = []
        cur_res: Optional[str] = None
        header: Optional[List[str]] = None
        skip_u = 0
        for ln in txt.splitlines():
            if ln.startswith("#RESOURCE="):
                cur_res = ln.split("=", 1)[1].strip()
                header = None
                skip_u = 0
                continue
            if ln.startswith("#TABLE="):
                header = None
                skip_u = 0
                continue
            if not ln.strip() or ln.startswith("#"):
                continue
            if header is None:
                header = [c.strip() for c in ln.split("\t")]
                skip_u = 2
                continue
            if skip_u > 0:
                skip_u -= 1
                continue
            vals = [v.strip() for v in ln.split("\t")]
            if len(vals) < len(header):
                vals += [""] * (len(header) - len(vals))
            rec = dict(zip(header, vals))
            if cur_res == "yCat_5156":
                rec["_survey"] = "LAMOST_DR7_MRS" if ("MObsID" in header or "RVb0" in header) else "LAMOST_DR7_LRS"
            else:
                rec["_survey"] = res_map.get(str(cur_res), str(cur_res))
            matches.append(rec)
        return sid, matches, 0

    raw_by_sid: Dict[str, List[Dict[str, str]]] = {}
    n_errors = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
        futs = [pool.submit(_query_one, sid, ra, dec) for sid, (ra, dec) in coords_by_sid.items()]
        for fut in concurrent.futures.as_completed(futs):
            sid, recs, err_c = fut.result()
            n_errors += err_c
            if recs:
                raw_by_sid[sid] = recs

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
    per_survey_data: Dict[str, Dict[str, Any]] = {
        sv: {"stars": set(), "paired_stars": set(), "b20": [], "cln": []} for sv in survey_priority
    }
    matched_records: List[Dict[str, Any]] = []
    n_paired_stars = 0

    for sid in sorted(raw_by_sid.keys()):
        parsed_by_sv: Dict[str, List[float]] = {}
        for rec in raw_by_sid[sid]:
            rv_ext, _, sv = parse_vizier_external_rv_record(rec)
            if rv_ext is not None and sv in per_survey_data:
                parsed_by_sv.setdefault(sv, []).append(rv_ext)
        if not parsed_by_sv:
            continue

        valid_eps: List[Tuple[int, float]] = []
        for ep in rvs_by_sid.get(sid, ()):
            vf = kit._parse_bool_strict(ep.get("rv_validity_flag"))
            inv = required_mask(ep, "rv_invalid_reason")
            st = required_mask(ep, "radial_velocity_status")
            rv = kit._finite(ep.get("radial_velocity"))
            if vf is True and inv == 0 and rv is not None:
                valid_eps.append((st, rv))
        if not valid_eps:
            continue

        prim_sv = next((sv for sv in survey_priority if sv in parsed_by_sv), next(iter(parsed_by_sv)))
        rv_ext_prim = statistics.median(parsed_by_sv[prim_sv])
        k1_b = kit._finite((star_k1_map or {}).get(sid))
        if k1_b is None or k1_b <= 0.0:
            raise ValueError(f"Missing positive astrometry/clean-RV K1 bound for external-matched source {sid}")
        amp_thresh = max(20.0, 2.0 * k1_b)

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
            b20_diffs_pair.extend(star_b20_d)
            cln_diffs_pair.extend(star_cln_d)
            paired_star_b20_meds.append(statistics.median(star_b20_d))
            paired_star_cln_meds.append(statistics.median(star_cln_d))
            b20_gt_amp_pair += star_b20_ex
            cln_gt_amp_pair += star_cln_ex
            b20_n_pair += len(star_b20_d)
            cln_n_pair += len(star_cln_d)
            paired_cluster_d_i.append((star_b20_ex / len(star_b20_d)) - (star_cln_ex / len(star_cln_d)))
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
            s_b20 = []
            s_cln = []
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
            "k1_bound_kms": round(k1_b, 3),
            "k1_estimator": "max(k1_ast_min, min(k1_clean_wls, 100.0))",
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
    return {
        "n_stars_queried": len(coords_by_sid),
        "n_stars_raw_matches": len(raw_by_sid),
        "n_stars_matched": len(matched_records),
        "n_paired_stars": n_paired_stars,
        "n_vizier_errors": n_errors,
        "pooled_b20_median_abs_diff_kms": round(statistics.median(b20_diffs_all), 4) if b20_diffs_all else None,
        "pooled_cln_median_abs_diff_kms": round(statistics.median(cln_diffs_all), 4) if cln_diffs_all else None,
        "pooled_mwu_b20_gt_cln": mann_whitney_u_test(b20_diffs_all, cln_diffs_all, alternative="greater"),
        "paired_35_subset": {
            "n_paired_stars": n_paired_stars,
            "b20_median_abs_diff_kms": round(statistics.median(b20_diffs_pair), 4) if b20_diffs_pair else None,
            "cln_median_abs_diff_kms": round(statistics.median(cln_diffs_pair), 4) if cln_diffs_pair else None,
            "mwu_b20_gt_cln": mann_whitney_u_test(b20_diffs_pair, cln_diffs_pair, alternative="greater"),
            "star_median_wilcoxon_b20_gt_cln": wilcoxon_signed_rank_test(paired_star_b20_meds, paired_star_cln_meds, alternative="greater"),
        },
        "high_precision_non_lrs_subset": {
            "n_stars_matched": len(nonlrs_stars),
            "n_paired_stars": len(nonlrs_paired_b20_meds),
            "n_b20_transits": len(b20_diffs_nonlrs),
            "n_cln_transits": len(cln_diffs_nonlrs),
            "b20_median_abs_diff_kms": round(statistics.median(b20_diffs_nonlrs), 4) if b20_diffs_nonlrs else None,
            "cln_median_abs_diff_kms": round(statistics.median(cln_diffs_nonlrs), 4) if cln_diffs_nonlrs else None,
            "mwu_b20_gt_cln": mann_whitney_u_test(b20_diffs_nonlrs, cln_diffs_nonlrs, alternative="greater"),
            "star_median_wilcoxon_b20_gt_cln": wilcoxon_signed_rank_test(nonlrs_paired_b20_meds, nonlrs_paired_cln_meds, alternative="greater"),
        },
        "excess_gt_max_20_2K1": {
            "b20_k": b20_gt_amp,
            "b20_n": nb_all,
            "b20_rate": round(rb_amp, 5),
            "cln_k": cln_gt_amp,
            "cln_n": nc_all,
            "cln_rate": round(rc_amp, 5),
            "rate_ratio_b20_over_cln": round(rb_amp / rc_amp, 3) if rc_amp > 0 else None,
            "fisher_p_greater": fisher_exact_greater_p(b20_gt_amp, nb_all - b20_gt_amp, cln_gt_amp, nc_all - cln_gt_amp),
            "fisher_p_two_sided": fisher_exact_two_sided_p(b20_gt_amp, nb_all - b20_gt_amp, cln_gt_amp, nc_all - cln_gt_amp),
        },
        "excess_gt_max_20_2K1_paired": {
            "b20_k": b20_gt_amp_pair,
            "b20_n": b20_n_pair,
            "cln_k": cln_gt_amp_pair,
            "cln_n": cln_n_pair,
            "rate_ratio_b20_over_cln": round(rb_pair / rc_pair, 3) if rc_pair > 0 else None,
            "fisher_p_greater": fisher_exact_greater_p(b20_gt_amp_pair, b20_n_pair - b20_gt_amp_pair, cln_gt_amp_pair, cln_n_pair - cln_gt_amp_pair),
            "star_cluster_mean_d_i": round(statistics.fmean(paired_cluster_d_i), 5) if paired_cluster_d_i else None,
        },
        "excess_gt_50_kms": {
            "b20_k": b20_gt_50,
            "b20_n": nb_all,
            "b20_rate": round(rb_50, 5),
            "cln_k": cln_gt_50,
            "cln_n": nc_all,
            "cln_rate": round(rc_50, 5),
            "rate_ratio_b20_over_cln": round(rb_50 / rc_50, 3) if rc_50 > 0 else None,
            "fisher_p_greater": fisher_exact_greater_p(b20_gt_50, nb_all - b20_gt_50, cln_gt_50, nc_all - cln_gt_50),
            "fisher_p_two_sided": fisher_exact_two_sided_p(b20_gt_50, nb_all - b20_gt_50, cln_gt_50, nc_all - cln_gt_50),
        },
        "per_survey_breakdown_exploratory": per_survey_summary,
        "matched_records": matched_records,
    }


# =============================================================================
# HTTPS ARCHIVE TRANSPORT HELPERS (ZERO DISK FOOTPRINT, RANGE STREAMING)
# =============================================================================
def _http_get_bytes(url: str, timeout: float = 45.0, retries: int = 4) -> bytes:
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// archive endpoints are permitted, got: {url}")
    alt_url = (
        url.replace(ESA_CDN_PRIMARY_HOST, ESA_CDN_FALLBACK_HOST, 1)
        if url.startswith(ESA_CDN_PRIMARY_HOST)
        else url
    )
    last_exc: Optional[Exception] = None
    for attempt in range(retries):
        target = url if attempt < max(1, retries - 1) else alt_url
        try:
            req = urllib.request.Request(target, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_exc = exc
            if attempt + 1 < retries:
                time.sleep(1.0 * (attempt + 1))
    assert last_exc is not None
    raise last_exc


def _http_get_text(url: str, timeout: float = 45.0, retries: int = 4) -> str:
    return _http_get_bytes(url, timeout=timeout, retries=retries).decode("utf-8", errors="replace")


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


class HttpRangeFile(io.RawIOBase):
    """Seekable HTTP/1.1 keep-alive Range reader with tail-footer prefetch cache (zero disk)."""

    def __init__(self, url: str, timeout: float = 45.0, tail_cache_bytes: int = 131072):
        if not url.startswith("https://"):
            raise ValueError(f"Only https:// URLs permitted: {url}")
        self.url = url
        self.timeout = timeout
        parsed = urllib.parse.urlsplit(url)
        self._host = parsed.netloc
        self._path = parsed.path + (f"?{parsed.query}" if parsed.query else "")
        self._lock = threading.Lock()
        self._conn: Optional[http.client.HTTPSConnection] = None
        self.size = self._head_content_length()
        self.pos = 0
        self.bytes_fetched = 0
        self._tail_start = max(0, self.size - tail_cache_bytes)
        self._tail_buf = self._fetch_range(self._tail_start, self.size - 1) if self.size > 0 else b""
        self._prefetched: List[Tuple[int, int, bytes]] = []

    def prefetch_ranges(self, ranges: Sequence[Tuple[int, int]], max_workers: int = 6) -> None:
        """Fetch multiple independent byte ranges concurrently in pure Python (zero PyArrow threading)."""
        valid = [(max(0, int(a)), min(self.size - 1, int(b))) for a, b in ranges if int(a) <= int(b) < self.size]
        if not valid:
            self._prefetched = []
            return

        def _get_one(a: int, b: int) -> Tuple[int, int, bytes]:
            last_exc: Optional[Exception] = None
            for attempt in range(3):
                conn = http.client.HTTPSConnection(self._host, timeout=self.timeout)
                try:
                    conn.request(
                        "GET",
                        self._path,
                        headers={
                            "User-Agent": USER_AGENT,
                            "Accept-Encoding": "identity",
                            "Range": f"bytes={a}-{b}",
                        },
                    )
                    resp = conn.getresponse()
                    if resp.status != 206:
                        raise ValueError(f"Expected HTTP 206, received {resp.status}")
                    data = _read206(resp, a, b, self.size)
                    return a, b, data
                except Exception as exc:
                    last_exc = exc
                    if attempt < 2:
                        time.sleep(0.5 * (attempt + 1))
                finally:
                    try:
                        conn.close()
                    except Exception:
                        pass
            assert last_exc is not None
            raise last_exc

        results: List[Tuple[int, int, bytes]] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(max_workers, len(valid))) as pool:
            for item in pool.map(lambda ab: _get_one(ab[0], ab[1]), valid):
                results.append(item)
                self.bytes_fetched += len(item[2])
        self._prefetched = results

    def clear_prefetch(self) -> None:
        self._prefetched = []

    def _get_conn(self) -> http.client.HTTPSConnection:
        if self._conn is None:
            self._conn = http.client.HTTPSConnection(self._host, timeout=self.timeout)
        return self._conn

    def _reset_conn(self) -> None:
        if self._conn is not None:
            try:
                self._conn.close()
            except Exception:
                pass
            self._conn = None

    def _head_content_length(self) -> int:
        last_exc: Optional[Exception] = None
        for attempt in range(3):
            try:
                conn = self._get_conn()
                conn.request("HEAD", self._path, headers={"User-Agent": USER_AGENT, "Connection": "keep-alive"})
                resp = conn.getresponse()
                resp.read()
                if resp.status >= 400:
                    raise urllib.error.HTTPError(self.url, resp.status, resp.reason, resp.headers, None)
                size_v = int(resp.getheader("Content-Length") or "0")
                if size_v <= 0:
                    raise ValueError(f"Non-positive Content-Length from HEAD {self.url}: {size_v}")
                return size_v
            except Exception as exc:
                last_exc = exc
                self._reset_conn()
                if attempt < 2:
                    time.sleep(0.5 * (attempt + 1))
        assert last_exc is not None
        raise last_exc

    def _fetch_range(self, start: int, end: int) -> bytes:
        last_exc: Optional[Exception] = None
        for attempt in range(3):
            try:
                conn = self._get_conn()
                conn.request(
                    "GET",
                    self._path,
                    headers={
                        "User-Agent": USER_AGENT,
                        "Accept-Encoding": "identity",
                        "Range": f"bytes={start}-{end}",
                        "Connection": "keep-alive",
                    },
                )
                resp = conn.getresponse()
                if resp.status != 206:
                    raise ValueError(f"Expected HTTP 206, received {resp.status}")
                data = _read206(resp, start, end, self.size)
                self.bytes_fetched += len(data)
                return data
            except Exception as exc:
                last_exc = exc
                self._reset_conn()
                if attempt < 2:
                    time.sleep(0.5 * (attempt + 1))
        assert last_exc is not None
        raise last_exc

    def close(self) -> None:
        self._reset_conn()
        super().close()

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

    def read(self, size: int = -1) -> bytes:
        with self._lock:
            if size == 0 or self.pos >= self.size:
                return b""
            end = self.size - 1 if (size is None or size < 0) else min(self.size - 1, self.pos + size - 1)
            if self.pos >= self._tail_start and end < self.size:
                s_off = self.pos - self._tail_start
                e_off = end - self._tail_start + 1
                data = self._tail_buf[s_off:e_off]
                self.pos += len(data)
                return data
            for pa_s, pa_e, pa_buf in self._prefetched:
                if self.pos >= pa_s and end <= pa_e:
                    s_off = self.pos - pa_s
                    e_off = end - pa_s + 1
                    data = pa_buf[s_off:e_off]
                    self.pos += len(data)
                    return data
            data = self._fetch_range(self.pos, end)
            self.pos += len(data)
            return data

    def readinto(self, b: Any) -> int:
        data = self.read(len(b))
        n = len(data)
        b[:n] = data
        return n


def source_id_to_hp_prefix(source_id: Any) -> str:
    """Map a 64-bit Gaia DR4 source_id deterministically to its ESA CDN HEALPix base-4 prefix."""
    sid = int(kit.lossless_id(source_id))
    face = sid >> 59
    hp12 = (sid & ((1 << 59) - 1)) >> 35
    digits = [str((hp12 >> shift) & 3) for shift in range(22, -1, -2)]
    return f"{face:X}" + "".join(digits)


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
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            if txt.lstrip().startswith("<"):
                raise RuntimeError(f"ESA TAP returned XML/HTML error instead of CSV: {txt[:200]}")
            reader = csv.DictReader(io.StringIO(txt))
            return [dict(row) for row in reader]
        except urllib.error.HTTPError as exc:
            last_exc = exc
            retryable = exc.code in (408, 429, 500, 502, 503, 504) or (exc.code == 400 and attempt == 0)
            if retryable and attempt + 1 < retries:
                time.sleep(min(8.0, 2.0 * (attempt + 1)))
                continue
            raise
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_exc = exc
            if attempt + 1 < retries:
                time.sleep(2.0 * (attempt + 1))
                continue
            raise
    assert last_exc is not None
    raise last_exc


def query_irsa_tap_dicts(adql: str, timeout: float = 45.0) -> List[Dict[str, str]]:
    params = urllib.parse.urlencode({"QUERY": adql, "FORMAT": "csv"})
    url = f"{PUBLIC_ENDPOINTS['irsa_tap_sync']}?{params}"
    txt = _http_get_text(url, timeout=timeout)
    if txt.lstrip().startswith("<"):
        raise RuntimeError(f"IRSA TAP returned XML/HTML error instead of CSV: {txt[:200]}")
    reader = csv.DictReader(io.StringIO(txt))
    return [dict(row) for row in reader]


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
        for sp_start, data in self.spans:
            sp_end = sp_start + len(data)
            if sp_start <= req_start and req_end <= sp_end:
                off = req_start - sp_start
                b[:req_len] = data[off:off + req_len]
                self.pos = req_end
                return req_len
        raise IOError(f"Unfetched byte range requested: [{req_start}, {req_end})")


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


def _http_range_get_with_mirror(
    url: str,
    start: int,
    end: int,
    timeout: float = 45.0,
    *,
    total: Optional[int] = None,
) -> bytes:
    """Fetch an exact HTTP 206 byte range over https:// with ESA CDN primary + EU mirror retry."""
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// URLs permitted: {url}")
    alt_url = (
        url.replace(ESA_CDN_PRIMARY_HOST, ESA_CDN_FALLBACK_HOST, 1)
        if url.startswith(ESA_CDN_PRIMARY_HOST)
        else url
    )
    expected_len = end - start + 1
    last_exc: Optional[Exception] = None
    for attempt in range(4):
        target = url if attempt < 2 else alt_url
        req = urllib.request.Request(
            target,
            headers={
                "User-Agent": USER_AGENT,
                "Accept-Encoding": "identity",
                "Range": f"bytes={start}-{end}",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                if total is not None:
                    return _read206(resp, start, end, total)
                if getattr(resp, "status", None) != 206:
                    raise ValueError(f"Expected HTTP 206, received {getattr(resp, 'status', None)}")
                data = resp.read(expected_len + 1)
                if len(data) != expected_len:
                    raise ValueError(f"Range length mismatch: got {len(data)}, expected {expected_len}")
                return data
        except Exception as exc:
            last_exc = exc
            if attempt < 3:
                time.sleep(0.4 * (attempt + 1))
    assert last_exc is not None
    raise last_exc


def _head_file_size(url: str, timeout: float = 30.0) -> int:
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// URLs permitted: {url}")
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        if getattr(resp, "status", 200) >= 400:
            raise urllib.error.HTTPError(url, resp.status, resp.reason, resp.headers, None)
        fsize = int(resp.headers.get("Content-Length") or "0")
        if fsize <= 0:
            raise ValueError(f"Non-positive Content-Length for {url}: {fsize}")
        return fsize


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
            idx_obj = json.loads(idx_p.read_text(encoding="utf-8"))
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
        bytes_dl = 0
        fsize = file_sz if (file_sz is not None and file_sz > 0) else _head_file_size(file_url, timeout=timeout)
        tail_len = min(fsize, 131072)
        tail_start = fsize - tail_len
        tail = _http_range_get_with_mirror(file_url, tail_start, fsize - 1, timeout=timeout, total=fsize)
        bytes_dl += len(tail)
        if len(tail) < 8 or tail[-4:] != b"PAR1":
            raise RuntimeError(f"Invalid Parquet footer magic in {file_url}")
        footer_len = struct.unpack("<I", tail[-8:-4])[0]
        if not (0 < footer_len <= fsize - 12):
            raise RuntimeError(f"Invalid Parquet footer length {footer_len} in {file_url}")
        footer_start = fsize - 8 - footer_len
        if footer_start < tail_start:
            full_tail = _http_range_get_with_mirror(file_url, footer_start, fsize - 1, timeout=timeout, total=fsize)
            bytes_dl += len(full_tail)
            spans: List[Tuple[int, bytes]] = [(footer_start, full_tail)]
        else:
            spans = [(tail_start, tail)]

        with pyarrow_lock:
            pf_meta = pq.ParquetFile(SparseMemFile(fsize, spans), pre_buffer=False)
            names = pf_meta.schema_arrow.names
            missing_req = [c for c in cols_req if c not in names and c not in opt_set]
            if missing_req:
                raise ValueError(f"Missing required Parquet column(s) {missing_req} in {file_url}")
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

        # Two-stage column-pruned streaming: fetch ONLY tiny source_id column first (~1 MB),
        # skipping 30 MB payload column fetches on any row-group/shard that misses!
        for rs, re_b in coalesce_ranges([c[1] for c in candidate_rgs], max_gap=262144):
            chunk = _http_range_get_with_mirror(file_url, rs, re_b, timeout=max(timeout, 60.0), total=fsize)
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
                chunk = _http_range_get_with_mirror(file_url, rs, re_b, timeout=max(timeout, 60.0), total=fsize)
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
            "n_matched": 0,
            "n_held_no_g": 0,
            "n_flat_lt_0p20": 0,
            "n_flat_lt_0p10": 0,
            "n_flagged_fixed": 0,
            "spike_amps": [],
            "spike_g_mags": [],
            "ctrl_g_mags": [],
            "spike_sids": [],
            "ctrl_sids": [],
        }
        for rk in reg_keys
    }
    shard_receipts: List[Dict[str, Any]] = []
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
                "n_matched": 0, "n_held_no_g": 0, "n_flat_lt_0p20": 0,
                "n_flat_lt_0p10": 0, "n_flagged_fixed": 0,
                "spike_amps": [], "spike_g_mags": [], "ctrl_g_mags": [],
                "spike_sids": [], "ctrl_sids": [],
            }
            for rk in reg_keys
        }
        try:
            fsize = _head_file_size(url, timeout=timeout)
            tail_len = min(fsize, 131072)
            tail_start = fsize - tail_len
            tail = _http_range_get_with_mirror(url, tail_start, fsize - 1, timeout=timeout, total=fsize)
            bytes_dl = len(tail)
            if len(tail) < 8 or tail[-4:] != b"PAR1":
                raise RuntimeError(f"Invalid Parquet footer magic in {url}")
            footer_len = struct.unpack("<I", tail[-8:-4])[0]
            if not (0 < footer_len <= fsize - 12):
                raise RuntimeError(f"Invalid Parquet footer length {footer_len} in {url}")
            footer_start = fsize - 8 - footer_len
            if footer_start < tail_start:
                full_tail = _http_range_get_with_mirror(url, footer_start, fsize - 1, timeout=timeout, total=fsize)
                bytes_dl += len(full_tail)
                base_spans: List[Tuple[int, bytes]] = [(footer_start, full_tail)]
            else:
                base_spans = [(tail_start, tail)]

            with pyarrow_lock:
                pf_meta = pq.ParquetFile(SparseMemFile(fsize, base_spans), pre_buffer=False)
                names = pf_meta.schema_arrow.names
                missing_t1 = [c for c in cols if c not in names]
                if missing_t1:
                    raise ValueError(f"Missing required Trap 1 EpochPhotometry columns {missing_t1} in {url}")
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
                # Published cohort selects first max_per_shard sources eligible under Regime 2 (hw-clean Bit-7 kept),
                # guaranteeing exact 15,000 denominators for both Regime 1 and Regime 2 and 14,818 for Regime 3!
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
                        st["spike_amps"].append(pk["abs_delta_band_mag"])
                        st["spike_g_mags"].append(rr["g_median_mag"])
                        if rk == "regime3_strict_all_dpac_zero":
                            st["spike_sids"].append(sid_s)
                        if pk["g_matched"]:
                            st["n_matched"] += 1
                            if pk["flat_lt_0p20"]:
                                st["n_flat_lt_0p20"] += 1
                            if pk["flat_lt_0p10"]:
                                st["n_flat_lt_0p10"] += 1
                            if pk["flagged_fixed_branch_a"]:
                                st["n_flagged_fixed"] += 1
                        else:
                            st["n_held_no_g"] += 1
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
                    chunk = _http_range_get_with_mirror(url, rs, re_b, timeout=max(timeout, 60.0), total=fsize)
                    bytes_dl += len(chunk)
                    spans_rg.append((rs, chunk))
                with pyarrow_lock:
                    pf_rg = pq.ParquetFile(SparseMemFile(fsize, spans_rg), pre_buffer=False)
                    tbl = pf_rg.read_row_group(rg_i, columns=cols_use, use_threads=False)
                    n_rg_rows = tbl.num_rows
                    del pf_rg
                # Slice Arrow table in small 16k-row chunks so we never materialize 2M+ list-column Python objects!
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
                "status": "OK",
                "n_eligible_selected": selected,
                "streamed_mb_ram": round(mb, 2),
                "elapsed_s": round(time.perf_counter() - t0, 2),
            }
            return receipt, loc_agg, mb
        except Exception as exc:
            receipt = {
                "region_key": rgn,
                "status": "ERROR",
                "error": str(exc),
                "elapsed_s": round(time.perf_counter() - t0, 2),
            }
            return receipt, loc_agg, 0.0

    with concurrent.futures.ThreadPoolExecutor(max_workers=min(6, len(shard_specs))) as pool:
        for receipt, loc_agg, mb in pool.map(_process_one_t1_shard, shard_specs):
            shard_receipts.append(receipt)
            total_mb += mb
            for rk in reg_keys:
                dst = agg[rk]
                src = loc_agg[rk]
                for k_num in (
                    "n_eligible_sources", "n_spikes", "n_bit7_set", "n_matched",
                    "n_held_no_g", "n_flat_lt_0p20", "n_flat_lt_0p10", "n_flagged_fixed",
                ):
                    dst[k_num] += src[k_num]
                for k_lst in ("spike_amps", "spike_g_mags", "ctrl_g_mags", "spike_sids", "ctrl_sids"):
                    dst[k_lst].extend(src[k_lst])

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
    fisher_r1_vs_r3 = fisher_exact_two_sided_p(
        r1s["n_spikes"],
        max(0, r1s["n_eligible_sources"] - r1s["n_spikes"]),
        r3s["n_spikes"],
        max(0, r3s["n_eligible_sources"] - r3s["n_spikes"]),
    )
    mwu_amp_r1_vs_r3 = mann_whitney_u_test(r1s["spike_amps"], r3s["spike_amps"], alternative="greater")
    ok_shards = sum(1 for s in shard_receipts if s["status"] == "OK")

    is_full = max_per_shard >= 2500
    pub_i358 = p1.get("triggered_published_real_variables_i358_validation", {})
    i358_sum = pub_i358.get("summary_all_triggered_epochs_hw_clean", {})
    i358_ok = (
        pub_i358.get("n_triggered_stars_ge_1p25_hw_clean") == 18
        and i358_sum.get("n_tid_matched") == 285
        and i358_sum.get("color_eq1_preserved") == 267
    )

    checks: List[Dict[str, Any]] = [
        _make_bool_check("trap1_all_6_shards_ok", ok_shards == len(shard_specs), f"{ok_shards}/{len(shard_specs)}"),
        _make_bool_check(
            "trap1_i358_18hosts_267_of_285_manifest_ok",
            i358_ok,
            {
                "n_hosts": pub_i358.get("n_triggered_stars_ge_1p25_hw_clean"),
                "n_tid_matched": i358_sum.get("n_tid_matched"),
                "color_eq1_preserved": i358_sum.get("color_eq1_preserved"),
            },
        ),
    ]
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
        # Live full-cohort ESA DR4 CDN GaiaSource crowding verification on ALL 52 Regime-3 spikes vs ALL 14,766 controls
        # Computes phot_bp_rp_excess_factor = (phot_bp_mean_flux + phot_rp_mean_flux) / phot_g_mean_flux directly from DR4 fluxes
        try:
            sp_ids = r3s["spike_sids"]
            ct_ids = r3s["ctrl_sids"]
            all_crowd_ids = sp_ids + ct_ids
            if len(sp_ids) != 52 or len(ct_ids) != 14766 or len(set(all_crowd_ids)) != len(all_crowd_ids):
                raise ValueError(f"Unexpected Regime-3 crowding cohort: spikes={len(sp_ids)}, ctrls={len(ct_ids)}")
            crowd_cols = (
                "source_id", "phot_g_mean_flux", "phot_bp_mean_flux",
                "phot_rp_mean_flux", "bp_rp",
            )
            crowd_backend = "esa_cdn_gaia_source+all_source_astrometry"
            crowd_meta: Dict[str, Any] = {}
            try:
                # Stream photometry from GaiaSource for Riello+21 C*, AND stream ipd_frac_odd_win
                # directly from AllSourceAstrometry for ALL 14,818 stars (avoiding Trap 3's silent
                # zeroing of ipd_frac_odd_win on gaia_source_environment rows in GaiaSource!).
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

            def _cstar(row: Dict[str, Any]) -> Optional[float]:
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

            sp_cs = [v for v in (_cstar(r) for r in sp_rows) if v is not None]
            ct_cs = [v for v in (_cstar(r) for r in ct_rows) if v is not None]
            sp_odd = _count_odd_strict(sp_rows)
            ct_odd = _count_odd_strict(ct_rows)
            mwu_cs = mann_whitney_u_test(sp_cs, ct_cs, alternative="greater")
            p_odd = fisher_exact_greater_p(sp_odd, len(sp_rows) - sp_odd, ct_odd, len(ct_rows) - ct_odd)
            r3_crowding_live = {
                "backend": crowd_backend,
                "archive_receipt": crowd_meta,
                "n_r3_spikes": len(sp_rows),
                "n_ctrl_all": len(ct_rows),
                "n_finite_cstar_spike_vs_ctrl": [len(sp_cs), len(ct_cs)],
                "cstar_median_spike_vs_ctrl": [
                    round(statistics.median(sp_cs), 4) if sp_cs else None,
                    round(statistics.median(ct_cs), 4) if ct_cs else None,
                ],
                "cstar_mwu": mwu_cs,
                "odd_win_gt0_spike_vs_ctrl": [sp_odd, len(sp_rows), ct_odd, len(ct_rows)],
                "odd_win_fisher_p_greater": p_odd,
            }
            odd_ratio = ((sp_odd / len(sp_rows)) / (ct_odd / len(ct_rows))) if (ct_odd > 0 and sp_rows and ct_rows) else None
            r3_crowding_live["odd_win_source_fraction_ratio"] = round(odd_ratio, 4) if odd_ratio is not None else None
            p_cs_v = kit._finite(mwu_cs.get("p_value"))
            checks.extend([
                _make_bool_check("trap1_full_r3_cstar_mwu_lt_1e-6", p_cs_v is not None and p_cs_v < 1.0e-6, p_cs_v),
                _make_bool_check(
                    "trap1_full_r3_odd_win_exact_counts",
                    (sp_odd, len(sp_rows), ct_odd, len(ct_rows)) == (10, 52, 423, 14766),
                    r3_crowding_live["odd_win_gt0_spike_vs_ctrl"],
                ),
                _make_rel_check(
                    "trap1_full_r3_odd_win_ratio",
                    odd_ratio,
                    6.7135,
                    PARITY_TOLERANCES["trap1_full_crowding_ratio_rel"],
                ),
                _make_rel_check("trap1_full_r3_odd_win_fisher_greater", p_odd, 2.156875472448745e-6, 1.0e-6),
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
            _make_bool_check("trap1_smoke_fisher_r1_vs_r3_lt_1e-6", fisher_r1_vs_r3 < 1.0e-6, fisher_r1_vs_r3),
        ])
    parity = evaluate_parity_checks(checks)
    status = "ERROR" if (ok_shards < len(shard_specs) or crowd_error) else ("OK" if parity["all_passed"] else "FAILED_PARITY")
    return {
        "status": status,
        "run_scope": "full_public_cohort" if is_full else ("medium_subset" if max_per_shard >= 200 else "smoke_subset"),
        "streaming_backend": "coalesced_range_sparse_memfile_threaded",
        "elapsed_s": round(time.perf_counter() - t0_all_t1, 2),
        "max_per_shard": max_per_shard,
        "shards_ok": ok_shards,
        "shards_total": len(shard_specs),
        "total_streamed_mb_ram": round(total_mb, 2),
        "shard_receipts": shard_receipts,
        "cross_regime_stats": {
            "fisher_exact_two_sided_p_r1_vs_r3_spike_rate": fisher_r1_vs_r3,
            "mwu_r1_vs_r3_spike_amplitude_greater": mwu_amp_r1_vs_r3,
        },
        "r3_crowding_live": r3_crowding_live,
        "recomputed": recomputed,
        "published_schema_v3": published,
        "deltas": deltas,
        "parity_checks": parity,
    }


def reproduce_trap2_live(ev: Dict[str, Any], timeout: float = 60.0) -> Dict[str, Any]:
    """Fetch live MAST TESSCut FFI cutouts for S110 (7x7 cubic spline) and S64 (15x15 bleed), fail-closed."""
    deps, err = _require_optional_deps(("numpy", "astropy", "scipy"))
    if err:
        return {"status": "MISSING_OPTIONAL_DEPENDENCY", "error": err}
    np = deps["numpy"]
    from astropy.io import fits  # type: ignore[import-not-found]

    p2 = ev["pillars"]["pillar_2_tess_s110_pointing_s64_bleed_column_and_60_90as_wings"]
    pub_s110 = p2["s110_cross_camera_and_reproducible_7x7_recipe_w12"]
    pub_s64 = p2["s64_live_15x15_saturated_bleed_column_closure_w14"]

    out: Dict[str, Any] = {}
    checks: List[Dict[str, Any]] = []
    had_error = False

    # --- S110 Cam 1-4 (3203626624464125696) 7x7 cutout ---
    t110 = PUBLIC_TARGETS["trap2_s110_cam14"]
    try:
        q110 = urllib.parse.urlencode({
            "ra": f"{t110['ra_deg']:.7f}",
            "dec": f"{t110['dec_deg']:.7f}",
            "y": t110["cutout_size"],
            "x": t110["cutout_size"],
            "sector": t110["sector"],
        })
        blob110 = _http_get_bytes(f"{PUBLIC_ENDPOINTS['mast_tesscut_astrocut']}?{q110}", timeout=timeout)
        with zipfile.ZipFile(io.BytesIO(blob110)) as zf:
            fname = [n for n in zf.namelist() if n.endswith(".fits")][0]
            with fits.open(io.BytesIO(zf.read(fname))) as hdul:
                tab = hdul[1].data
                flux = np.array(tab["FLUX"], dtype=np.float64)
                ferr = np.array(tab["FLUX_ERR"], dtype=np.float64)
                qual = np.array(tab["QUALITY"], dtype=np.int64)
                btjd = np.array(tab["TIME"], dtype=np.float64)
                yy, xx = np.mgrid[0:7, 0:7]
                border = (xx == 0) | (xx == 6) | (yy == 0) | (yy == 6)
                ap_r1p5 = np.hypot(xx - 3.0, yy - 3.0) <= 1.5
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
                    qmask = (
                        (qual == 0)
                        & np.all(np.isfinite(flux), axis=(1, 2))
                        & (np.abs(btjd - btjd[idx]) >= dlo)
                        & (np.abs(btjd - btjd[idx]) <= dhi)
                    )
                    quiet_cube = flux[qmask]
                    med_stamp = np.nanmedian(quiet_cube, axis=0)
                    tmpl = med_stamp - float(np.median(med_stamp[border]))
                    base_ap_flux = float(np.sum(tmpl[ap_r1p5]))

                    ev_stamp = flux[idx]
                    er_raw = ferr[idx]
                    er_med = float(np.nanmedian(er_raw[np.isfinite(er_raw) & (er_raw > 0)]))
                    er_stamp = np.where(np.isfinite(er_raw) & (er_raw > 0), er_raw, er_med)
                    fit_cubic = fit_tess_7x7_cubic_shift(
                        ev_stamp.tolist(),
                        tmpl.tolist(),
                        er_stamp.tolist(),
                        search_radius_px=3.0,
                        coarse_step_px=0.25,
                        fine_step_px=0.05,
                    )
                    ev_bg_med = float(np.median(ev_stamp[border]))
                    rel_ap_flux = float(np.sum((ev_stamp - ev_bg_med)[ap_r1p5]) / base_ap_flux) if base_ap_flux > 0 else None
                    pe = pub_ev_map.get(round(float(target_btjd), 4))
                    if pe is None:
                        raise ValueError(f"Missing published S110 reference for BTJD {target_btjd}")
                    exp_amp = S110_PUBLIC_AMPLITUDES[target_btjd]
                    ev_recomputed.append({
                        "cadence_index": idx,
                        "btjd": round(float(btjd[idx]), 6),
                        "quality_flag": int(qual[idx]),
                        "n_quiet_baseline_cadences": int(quiet_cube.shape[0]),
                        "raw_relative_flux_r1p5": round(rel_ap_flux, 4) if rel_ap_flux is not None else None,
                        "recomputed_cubic_7x7": fit_cubic,
                        "published_schema_v3": {
                            "n_quiet_baseline_cadences": pe["n_quiet_baseline_cadences"],
                            "attenuation_chi2_Q": pe["model_attenuation_only"]["chi2_Q"],
                            "shift_amp_chi2_Q": pe["model_shift_and_amplitude"]["chi2_Q"],
                            "recovered_amplitude_scale": exp_amp,
                            "historical_v120_amplitude_scale": pe["model_shift_and_amplitude"]["recovered_amplitude_scale"],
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
                    checks.extend([
                        _make_bool_check(f"{tag}_n_quiet_exact", int(quiet_cube.shape[0]) == pe["n_quiet_baseline_cadences"], int(quiet_cube.shape[0])),
                        _make_rel_check(f"{tag}_att_chi2_Q", fit_cubic["model_attenuation_only"]["chi2_Q"], pe["model_attenuation_only"]["chi2_Q"], PARITY_TOLERANCES["trap2_s110_att_chi2_rel"]),
                        _make_rel_check(f"{tag}_shift_amp_chi2_Q", fit_cubic["model_shift_and_amplitude"]["chi2_Q"], pe["model_shift_and_amplitude"]["chi2_Q"], PARITY_TOLERANCES["trap2_s110_shift_chi2_rel"]),
                        _make_abs_check(f"{tag}_amplitude_scale", fit_cubic["model_shift_and_amplitude"]["recovered_amplitude_scale"], exp_amp, 0.0005),
                        _make_abs_check(f"{tag}_shift_dx_px", fit_cubic["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][0], pe["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][0], PARITY_TOLERANCES["trap2_s110_shift_px_abs"]),
                        _make_abs_check(f"{tag}_shift_dy_px", fit_cubic["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][1], pe["model_shift_and_amplitude"]["fitted_shift_dx_dy_px"][1], PARITY_TOLERANCES["trap2_s110_shift_px_abs"]),
                    ])
                if len(ev_recomputed) != 2:
                    raise ValueError(f"Expected 2 S110 events, got {len(ev_recomputed)}")
                out["s110_cam14_3203626624464125696"] = {
                    "status": "OK",
                    "fits_member": fname,
                    "downloaded_mb_ram": round(len(blob110) / 1.0e6, 2),
                    "events": ev_recomputed,
                }
    except Exception as exc:
        had_error = True
        out["s110_cam14_3203626624464125696"] = {"status": "ERROR", "error": str(exc)}

    # --- S64 Cam 3-1 (5233834472477656960) 15x15 cutout ---
    t64 = PUBLIC_TARGETS["trap2_s64_cam31"]
    try:
        q64 = urllib.parse.urlencode({
            "ra": f"{t64['ra_deg']:.7f}",
            "dec": f"{t64['dec_deg']:.7f}",
            "y": t64["cutout_size"],
            "x": t64["cutout_size"],
            "sector": t64["sector"],
        })
        blob64 = _http_get_bytes(f"{PUBLIC_ENDPOINTS['mast_tesscut_astrocut']}?{q64}", timeout=timeout)
        with zipfile.ZipFile(io.BytesIO(blob64)) as zf:
            fname64 = [n for n in zf.namelist() if n.endswith(".fits")][0]
            with fits.open(io.BytesIO(zf.read(fname64))) as hdul:
                tab = hdul[1].data
                flux = np.array(tab["FLUX"], dtype=np.float64)
                btjd = np.array(tab["TIME"], dtype=np.float64)
                qual = np.array(tab["QUALITY"], dtype=np.int64)
                i64_arr = np.flatnonzero(np.isfinite(btjd) & (np.abs(btjd - t64["event_btjd"]) <= 0.0005))
                if len(i64_arr) != 1 or int(i64_arr[0]) <= 0:
                    raise ValueError(f"Expected unique S64 cadence > 0 near BTJD {t64['event_btjd']}, got {i64_arr.tolist()}")
                i64 = int(i64_arr[0])
                bleed = analyze_tess_s64_bleed_cutout(
                    flux[i64].tolist(), flux[i64 - 1].tolist(), target_xy=t64["target_wcs_xy"]
                )
                pub_peak = pub_s64["physical_detector_culprit_in_live_15x15_cutout"]["peak_saturated_bleed_flux_e_per_s_px"]
                pub_3x3_pct = pub_s64["independent_bleed_free_background_recovery"]["adjacent_cadence_3x3_raw_diff_pct"]
                out["s64_cam31_5233834472477656960"] = {
                    "status": "OK",
                    "fits_member": fname64,
                    "downloaded_mb_ram": round(len(blob64) / 1.0e6, 2),
                    "cadence_index": i64,
                    "btjd": round(float(btjd[i64]), 6),
                    "quality_flag": int(qual[i64]),
                    "recomputed": bleed,
                    "published_schema_v3": {
                        "peak_saturated_bleed_flux_e_per_s_px": pub_peak,
                        "adjacent_cadence_3x3_raw_diff_pct": pub_3x3_pct,
                    },
                    "deltas": {
                        "delta_bleed_peak_pct": round(100.0 * (bleed["bleed_peak_e_per_s_px"] - pub_peak) / pub_peak, 3),
                        "delta_adjacent_3x3_raw_diff_pct": round(bleed["adjacent_3x3_raw_diff_pct"] - pub_3x3_pct, 4),
                    },
                }
                checks.extend([
                    _make_bool_check("s64_bleed_column_culprit_confirmed", bleed["bleed_column_culprit_confirmed"], bleed["bleed_peak_xy_px"]),
                    _make_rel_check("s64_bleed_peak_e_per_s_px", bleed["bleed_peak_e_per_s_px"], pub_peak, PARITY_TOLERANCES["trap2_s64_bleed_peak_rel"]),
                    _make_abs_check("s64_raw_3x3_diff_pct", bleed["adjacent_3x3_raw_diff_pct"], pub_3x3_pct, PARITY_TOLERANCES["trap2_s64_raw_3x3_diff_pct_abs"]),
                ])
    except Exception as exc:
        had_error = True
        out["s64_cam31_5233834472477656960"] = {"status": "ERROR", "error": str(exc)}

    parity = evaluate_parity_checks(checks)
    out["parity_checks"] = parity
    out["status"] = "ERROR" if had_error else ("OK" if parity["all_passed"] else "FAILED_PARITY")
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
    erratum_finite_found: List[str] = []

    for sid, r in dedup.items():
        gs_row = {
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
        asa_fmp_f = kit._finite(asa_row["ipd_frac_multi_peak"])
        asa_harm_f = kit._finite(asa_row["ipd_gof_harmonic_amplitude"])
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
        ])
    parity = evaluate_parity_checks(checks)

    recomputed = {
        "n_joined_rows": n_all,
        "silent_zero_trap_caught_count": silent_zero_caught,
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
        u_ti = 0.5 * (a_ti * a_ti + b_ti * b_ti + f_ti * f_ti + g_ti * g_ti)
        v_ti = a_ti * g_ti - b_ti * f_ti
        a0_mas = math.sqrt(max(0.0, u_ti + math.sqrt(max(0.0, u_ti * u_ti - v_ti * v_ti))))
        a0_source = "thiele_innes"

    a0_au = a0_mas / plx
    p_yr = per_v / 365.2525
    fm_ast = (a0_au ** 3) / (p_yr * p_yr)
    if not (math.isfinite(fm_ast) and fm_ast > 0.0):
        raise ValueError(f"Non-positive astrometric mass function for {sid}: {fm_ast}")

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
        "semi_amplitude_primary": kit._finite(row.get("semi_amplitude_primary")),
        "fm_ast_msun": fm_ast,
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

    table_a4_check: List[Dict[str, Any]] = []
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
            table_a4_check.append({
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
                    orbits_by_sid[sid_c] = _normalize_orbit(cands[0])
                if i + 50 < len(sids):
                    time.sleep(0.35)

        if set(orbits_by_sid.keys()) != set(sids):
            raise ValueError(f"Incomplete orbital cohort: {len(orbits_by_sid)}/{len(sids)}")
        coords_by_sid = {sid_o: (o["ra"], o["dec"]) for sid_o, o in orbits_by_sid.items()}
    except Exception as orb_exc:
        return {"status": "ERROR", "cohort_accounting": disclaimer, "error": f"Orbit retrieval failed: {orb_exc}"}

    orbit_purity = evaluate_bit20_paired_orbit_purity(by_sid, orbits_by_sid, loo_leverage_max=LOO_LEVERAGE_MAX)
    star_k1_map = orbit_purity.get("star_k1_map", {})

    # Query Harvard CfA VizieR across ALL stars with coordinates (NO artificial 20-star cap!)
    viz_coords = {sid: coords_by_sid[sid] for sid in sids if sid in coords_by_sid}
    vizier_ruler = (
        query_harvard_vizier_external_rvs(viz_coords, by_sid, star_k1_map=star_k1_map, radius_arcsec=3.5, timeout=min(timeout, 20.0))
        if viz_coords
        else {"n_stars_queried": 0, "n_stars_matched": 0, "n_vizier_errors": 0}
    )

    frac_t_joint = (n_t_b20_joint_valid / n_targets_with_rows) if n_targets_with_rows > 0 else 0.0
    frac_tr_joint = (tot_b20_valid_inv0 / tot_valid_inv0) if tot_valid_inv0 > 0 else 0.0
    tA4_ok = (len(table_a4_check) == 5) and all(r["exact_match"] for r in table_a4_check)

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
        "table_a4_five_star_flagship_check": {
            "n_checked": len(table_a4_check),
            "all_5_exact_match": tA4_ok,
            "stars": table_a4_check,
        },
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
            "Multiplicity ledger tests T08-T18 derive from the archived upstream raw Ca II IRT "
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
        "table_a4_all_5_exact_match": tA4_ok,
    }

    checks: List[Dict[str, Any]] = [
        _make_bool_check("trap4_table_a4_all_5_exact_match", tA4_ok, len(table_a4_check)),
        _make_bool_check("trap4_all_queried_targets_fetched", n_targets_with_rows == len(sids), f"{n_targets_with_rows}/{len(sids)}"),
        _make_bool_check("trap4_all_orbits_complete_lossless_fm_ast", len(orbits_by_sid) == len(sids) and all(o.get("fm_ast_msun", 0.0) > 0.0 for o in orbits_by_sid.values()), len(orbits_by_sid)),
        _make_bool_check("trap4_keplerian_paired_stars_fitted_gt_0", orbit_purity.get("n_paired_stars_fitted", 0) > 0, orbit_purity.get("n_paired_stars_fitted", 0)),
        _make_bool_check("trap4_vizier_zero_errors", vizier_ruler.get("n_vizier_errors", 1) == 0, vizier_ruler.get("n_vizier_errors")),
        _make_bool_check("trap4_vizier_matched_gt_0", vizier_ruler.get("n_stars_matched", 0) > 0, vizier_ruler.get("n_stars_matched")),
    ]
    if orbit_purity.get("n_paired_stars_fitted", 0) > 0:
        rms_ba = orbit_purity["orbit_rms_before_after_median_kms"]
        checks.append(_make_bool_check("trap4_orbit_rms_improves_after_masking", rms_ba[1] < rms_ba[0], rms_ba))
    if disclaimer["run_scope"] == "full_public_cohort":
        tol_med = PARITY_TOLERANCES["trap4_full_resid_med_kms_abs"]
        tol_ext = PARITY_TOLERANCES["trap4_full_ext_med_kms_abs"]
        med_r = orbit_purity.get("median_abs_resid_kms_b20_vs_cln_loo") or [None, None]
        tails = orbit_purity.get("extreme_tails", {})
        rms_ba = orbit_purity.get("orbit_rms_before_after_median_kms") or [None, None]
        brk = orbit_purity.get("broken_orbit_purity_cuts", {})
        cop = orbit_purity.get("cohort_outlier_purity", {})
        ext_amp = vizier_ruler.get("excess_gt_max_20_2K1", {})
        ext_amp_p = vizier_ruler.get("excess_gt_max_20_2K1_paired", {})
        ext_50 = vizier_ruler.get("excess_gt_50_kms", {})
        p35 = vizier_ruler.get("paired_35_subset", {})
        nlrs = vizier_ruler.get("high_precision_non_lrs_subset", {})
        a1 = orbit_purity.get("a1_model_free_paired_observables", {})
        hi_snr = orbit_purity.get("high_snr_restricted_subset_snr_ge_5_err_le_10", {})
        pq_nat = orbit_purity.get("predictive_Q_55_45_n_cln_ge_8", {})
        pq_com = orbit_purity.get("predictive_Q_common_test_n_cln_ge_8", {})
        ps_live = vizier_ruler.get("per_survey_breakdown_exploratory", {})

        def _tail_tuple(key: str) -> Tuple[Any, Any, Any, Any]:
            d = tails.get(key, {})
            return (d.get("b20_k"), d.get("b20_n"), d.get("cln_k"), d.get("cln_n"))

        def _p_lt(d: Dict[str, Any], key: str, cap: float) -> bool:
            pv = kit._finite(d.get(key))
            return pv is not None and pv < cap

        checks.extend([
            _make_bool_check("trap4_full_per_transit_joint_b20", (tot_b20_valid_inv0, tot_valid_inv0) == (3456, 16013), [tot_b20_valid_inv0, tot_valid_inv0]),
            _make_bool_check("trap4_full_per_target_joint_b20", (n_t_b20_joint_valid, n_targets_with_rows) == (443, 657), [n_t_b20_joint_valid, n_targets_with_rows]),
            _make_bool_check("trap4_full_transit_inventory", (tot_transits, tot_valid_inv0 - tot_b20_valid_inv0, n_any_valid_inv0, n_paired_valid_inv0) == (19408, 12557, 598, 433), [tot_transits, tot_valid_inv0 - tot_b20_valid_inv0, n_any_valid_inv0, n_paired_valid_inv0]),
            _make_bool_check("trap4_full_a1_433_formal_err_wilcoxon", a1.get("n_paired_stars_any") == 433 and _p_lt(a1.get("formal_rv_error_wilcoxon_b20_gt_cln", {}), "p_value", 1.0e-40), a1.get("formal_rv_error_wilcoxon_b20_gt_cln")),
            _make_bool_check("trap4_full_a1_433_expected_snr_wilcoxon", _p_lt(a1.get("expected_snr_wilcoxon_cln_gt_b20", {}), "p_value", 1.0e-40), a1.get("expected_snr_wilcoxon_cln_gt_b20")),
            _make_bool_check("trap4_full_paired_stars_391", orbit_purity.get("n_paired_stars_fitted") == 391, orbit_purity.get("n_paired_stars_fitted")),
            _make_bool_check("trap4_full_oos_b20_transits_3117", orbit_purity.get("n_oos_b20_transits") == 3117, orbit_purity.get("n_oos_b20_transits")),
            _make_bool_check("trap4_full_loo_cln_transits_8865", orbit_purity.get("n_loo_cln_transits") == 8865, orbit_purity.get("n_loo_cln_transits")),
            _make_abs_check("trap4_full_med_abs_b20_4p64", med_r[0], 4.636, tol_med),
            _make_abs_check("trap4_full_med_abs_cln_2p56", med_r[1], 2.555, tol_med),
            _make_bool_check("trap4_full_star_med_wls_wilcoxon", _p_lt(orbit_purity.get("star_median_abs_resid_wls_wilcoxon", {}), "p_value", 1.0e-20), orbit_purity.get("star_median_abs_resid_wls_wilcoxon")),
            _make_bool_check("trap4_full_star_med_ols_wilcoxon", _p_lt(orbit_purity.get("star_median_abs_resid_ols_wilcoxon", {}), "p_value", 1.0e-18), orbit_purity.get("star_median_abs_resid_ols_wilcoxon")),
            _make_bool_check("trap4_full_gt5sigma_rv_exact", _tail_tuple("gt_5sigma_formal_rv_err") == (90, 3117, 54, 8865), list(_tail_tuple("gt_5sigma_formal_rv_err"))),
            _make_bool_check("trap4_full_gt5sigma_pred_exact", _tail_tuple("gt_5sigma_pred_se") == (67, 3117, 29, 8865), list(_tail_tuple("gt_5sigma_pred_se"))),
            _make_bool_check("trap4_full_gt20_kms_exact", _tail_tuple("gt_20_kms") == (306, 3117, 210, 8865), list(_tail_tuple("gt_20_kms"))),
            _make_bool_check("trap4_full_gt50_kms_exact", _tail_tuple("gt_50_kms") == (91, 3117, 41, 8865), list(_tail_tuple("gt_50_kms"))),
            _make_bool_check("trap4_full_gt100_kms_exact", _tail_tuple("gt_100_kms") == (39, 3117, 12, 8865), list(_tail_tuple("gt_100_kms"))),
            _make_bool_check("trap4_full_high_snr_subset_mwu", _p_lt(hi_snr.get("abs_resid_mwu", {}), "p_value", 1.0e-5), hi_snr.get("abs_resid_mwu")),
            _make_bool_check("trap4_full_rms_improved_309", orbit_purity.get("n_stars_rms_improved") == 309, orbit_purity.get("n_stars_rms_improved")),
            _make_abs_check("trap4_full_rms_before_5p44", rms_ba[0], 5.4396, tol_med),
            _make_abs_check("trap4_full_rms_after_3p78", rms_ba[1], 3.7841, tol_med),
            _make_bool_check("trap4_full_rms_wls_wilcoxon", _p_lt(orbit_purity.get("orbit_rms_wls_wilcoxon_before_gt_after", {}), "p_value", 1.0e-35), orbit_purity.get("orbit_rms_wls_wilcoxon_before_gt_after")),
            _make_bool_check("trap4_full_rms_ols_wilcoxon", _p_lt(orbit_purity.get("orbit_rms_ols_wilcoxon_before_gt_after", {}), "p_value", 1.0e-35), orbit_purity.get("orbit_rms_ols_wilcoxon_before_gt_after")),
            _make_bool_check("trap4_full_chi2_wilcoxon", _p_lt(orbit_purity.get("chi2_nu_wilcoxon_before_gt_after", {}), "p_value", 1.0e-9), orbit_purity.get("chi2_nu_wilcoxon_before_gt_after")),
            _make_bool_check("trap4_full_predictive_q_native_and_common_present", pq_nat.get("n_stars") == 373 and pq_com.get("n_stars") == 364, [pq_nat.get("n_stars"), pq_com.get("n_stars")]),
            _make_bool_check("trap4_full_broken_rms20_exact", (brk.get("orbit_rms_gt_20_kms", {}).get("before_count"), brk.get("orbit_rms_gt_20_kms", {}).get("after_count")) == (25, 10), brk.get("orbit_rms_gt_20_kms")),
            _make_bool_check("trap4_full_broken_chi2_5_exact", (brk.get("orbit_chi2_nu_gt_5", {}).get("before_count"), brk.get("orbit_chi2_nu_gt_5", {}).get("after_count")) == (22, 8), brk.get("orbit_chi2_nu_gt_5")),
            _make_bool_check("trap4_full_broken_chi2_3_exact", (brk.get("orbit_chi2_nu_gt_3", {}).get("before_count"), brk.get("orbit_chi2_nu_gt_3", {}).get("after_count")) == (61, 22), brk.get("orbit_chi2_nu_gt_3")),
            _make_bool_check(
                "trap4_full_scalar_cohort_outlier_purity_exact",
                (
                    cop.get("extreme_fm_outliers_before"),
                    cop.get("extreme_fm_outliers_after"),
                    cop.get("clean_non_outliers_before"),
                    cop.get("clean_non_outliers_after"),
                ) == (9, 2, 574, 544),
                cop,
            ),
            _make_bool_check("trap4_full_vizier_inventory_exact", (vizier_ruler.get("n_stars_queried"), vizier_ruler.get("n_stars_matched"), vizier_ruler.get("n_paired_stars")) == (657, 49, 35), [vizier_ruler.get("n_stars_queried"), vizier_ruler.get("n_stars_matched"), vizier_ruler.get("n_paired_stars")]),
            _make_abs_check("trap4_full_ext_med_b20_10p30", vizier_ruler.get("pooled_b20_median_abs_diff_kms"), 10.2979, tol_ext),
            _make_abs_check("trap4_full_ext_med_cln_6p89", vizier_ruler.get("pooled_cln_median_abs_diff_kms"), 6.8915, tol_ext),
            _make_bool_check("trap4_full_ext_paired35_mwu", _p_lt(p35.get("mwu_b20_gt_cln", {}), "p_value", 1.0e-4), p35.get("mwu_b20_gt_cln")),
            _make_bool_check("trap4_full_ext_nonlrs_mwu", nlrs.get("n_stars_matched") == 21 and nlrs.get("n_paired_stars") == 14 and _p_lt(nlrs.get("mwu_b20_gt_cln", {}), "p_value", 1.0e-4), nlrs),
            _make_bool_check("trap4_full_ext_excess_14_286_vs_11_1273_exact", (ext_amp.get("b20_k"), ext_amp.get("b20_n"), ext_amp.get("cln_k"), ext_amp.get("cln_n")) == (14, 286, 11, 1273), ext_amp),
            _make_bool_check("trap4_full_ext_excess_paired35_p_lt_1e-3", _p_lt(ext_amp_p, "fisher_p_greater", 1.0e-3), ext_amp_p),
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
    return {
        "status": "OK" if parity["all_passed"] else "FAILED_PARITY",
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
    sel = json.loads(sel_path.read_text(encoding="utf-8"))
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
            k_ev = next(
                (k for k in hits if cf[k] is not None and int(cf[k]) == 0 and mag[k] is not None and err[k] is not None),
                None,
            )
            if k_ev is None:
                continue
            ev_m = float(mag[k_ev])
            ev_e = float(err[k_ev])
            if not (math.isfinite(ev_m) and math.isfinite(ev_e) and ev_e > 0.0):
                continue
            clean_m = [
                float(mv)
                for t, mv, c in zip(hmjd, mag, cf)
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
        csv_rows = list(csv.DictReader(io.StringIO(ibe_txt)))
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
            checks.append(_make_bool_check("ztf_live_infobits_33554433", infob == 33554433 and eid == t_ztf["ztf_expid"], [infob, eid]))
        else:
            ztf_res["live_ibe_metadata"] = {"status": "NO_ROWS"}
            checks.append(_make_bool_check("ztf_live_ibe_rows_present", False, 0))

        oid_list = ", ".join([t_ztf["ztf_oid"]] + t_ztf["nearest_peer_oids"])
        tap_rows = query_irsa_tap_dicts(
            f"SELECT oid, ra, dec, medianmag, nobs, filtercode FROM ztf_objects_dr24 WHERE oid IN ({oid_list})",
            timeout=max(timeout, 65.0),
        )
        ztf_res["live_ztf_objects_dr24"] = {
            "status": "OK",
            "n_rows": len(tap_rows),
            "target_medianmag": next(
                (round(float(r["medianmag"]), 5) for r in tap_rows if str(r["oid"]).strip() == t_ztf["ztf_oid"]),
                None,
            ),
        }
        checks.append(_make_bool_check("ztf_live_objects_dr24_4_rows", len(tap_rows) == 4, len(tap_rows)))

        plane_source = "live_irsa_ztf_s3_dr24_hats"
        plane_fit: Optional[Dict[str, Any]] = None
        try:
            plane_fit, s3_meta = _stream_ztf_s3_dr24_exp320253966(repo_root, timeout=max(timeout, 65.0))
            ztf_res["live_s3_hats_streaming"] = s3_meta
        except Exception as s3_exc:
            ztf_res["live_s3_hats_error"] = str(s3_exc)

        if plane_fit is None:
            had_fallback = True
            plane_source = "shipped_public_18peer_fixture_fallback"
            fx = json.loads((repo_root / "fixtures" / "public_archive_examples_v1.json").read_text(encoding="utf-8"))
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
            "in_sample_r_squared": plane_fit["in_sample_r_squared"],
            "loo_cv_r_squared": plane_fit["loo_cv_r_squared"],
            "loo_cv_rms_mag": plane_fit["loo_cv_rms_mag"],
            "target_2d_plane_residual_mag": plane_fit["target_2d_plane_residual_mag"],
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
            "live_s3_dr24_hats_expected_target_z_sigma": 0.0995,
        }
        ztf_res["deltas"] = {
            "delta_in_sample_r2_vs_single_frame": round(plane_fit["in_sample_r_squared"] - pub_pl["in_sample_r_squared"], 4),
            "delta_loo_r2_vs_single_frame": round(plane_fit["loo_cv_r_squared"] - pub_pl["loo_cv_r_squared"], 4),
            "delta_target_resid_vs_single_frame_mag": round(plane_fit["target_2d_plane_residual_mag"] - pub_pl["target_2d_plane_residual_mag"], 6),
            "delta_target_z_sigma_vs_single_frame": round(plane_fit["target_2d_plane_z_sigma"] - pub_pl["target_2d_plane_z_sigma"], 4),
        }
        ztf_res["status"] = "DEGRADED_FALLBACK" if plane_source != "live_irsa_ztf_s3_dr24_hats" else "OK"
        if plane_source == "live_irsa_ztf_s3_dr24_hats":
            checks.extend([
                _make_bool_check("ztf_live_18_peers_exact", plane_fit["n_peers"] == 18, plane_fit["n_peers"]),
                _make_abs_check("ztf_s3_dr24_in_sample_r2", plane_fit["in_sample_r_squared"], 0.9697, 0.005),
                _make_abs_check("ztf_s3_dr24_loo_r2", plane_fit["loo_cv_r_squared"], 0.9555, 0.005),
                _make_abs_check("ztf_s3_dr24_target_resid_mag", plane_fit["target_2d_plane_residual_mag"], 0.001723, 0.002),
                _make_abs_check("ztf_s3_dr24_target_z_sigma", plane_fit["target_2d_plane_z_sigma"], 0.0995, 0.05),
                _make_bool_check("ztf_2d_plane_null_residual_lt_0p25sig", abs(plane_fit["target_2d_plane_z_sigma"]) <= PARITY_TOLERANCES["trap5_ztf_z_sigma_abs"], plane_fit["target_2d_plane_z_sigma"]),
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
        w3_res["live_allwise_tap"] = aw_rows[0] if aw_rows else None
        checks.append(_make_bool_check("unwise_w3_allwise_tap_present", bool(aw_rows), len(aw_rows)))

        img_bytes = _http_get_bytes(t_w3["img_url"], timeout=timeout)
        iv_bytes = gzip.decompress(_http_get_bytes(t_w3["invvar_url"], timeout=timeout))
        with fits.open(io.BytesIO(img_bytes)) as hi, fits.open(io.BytesIO(iv_bytes)) as hiv:
            img = np.array(hi[0].data, dtype=np.float64)
            iv = np.array(hiv[0].data, dtype=np.float64)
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
            photosphere_frac=t_w3["photosphere_fraction_of_allwise_w3"],
            fit_radius_px=None,
        )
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
        base_r = env["baseline_wf1p0_point_gal_0shift_free_plane"]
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
            _make_bool_check("unwise_w3_n_configs_675", env["n_configurations"] == w3_ref["n_configurations"], env["n_configurations"]),
            _make_abs_check("unwise_w3_baseline_host_frac", base_r["host_flux_fraction"], w3_ref["baseline_host_flux_fraction"], PARITY_TOLERANCES["trap5_w3_baseline_host_frac_abs"]),
            _make_abs_check("unwise_w3_baseline_stat_sigma", base_r["host_excess_stat_only_sigma"], w3_ref["baseline_host_excess_stat_only_sigma"], PARITY_TOLERANCES["trap5_w3_baseline_stat_sigma_abs"]),
            _make_abs_check("unwise_w3_grid_min_host_frac", env["host_fraction_min_med_max"][0], w3_ref["host_fraction_min_med_max"][0], PARITY_TOLERANCES["trap5_w3_grid_min_host_frac_abs"]),
            _make_abs_check("unwise_w3_grid_median_host_frac", env["host_fraction_min_med_max"][1], w3_ref["host_fraction_min_med_max"][1], PARITY_TOLERANCES["trap5_w3_grid_median_host_frac_abs"]),
            _make_abs_check("unwise_w3_grid_max_host_frac", env["host_fraction_min_med_max"][2], w3_ref["host_fraction_min_med_max"][2], PARITY_TOLERANCES["trap5_w3_grid_max_host_frac_abs"]),
            _make_abs_check("unwise_w3_grid_min_stat_sigma", env["stat_only_host_excess_sigma_min_max"][0], w3_ref["stat_only_host_excess_sigma_min_max"][0], PARITY_TOLERANCES["trap5_w3_grid_min_stat_sigma_abs"]),
            _make_abs_check("unwise_w3_grid_max_stat_sigma", env["stat_only_host_excess_sigma_min_max"][1], w3_ref["stat_only_host_excess_sigma_min_max"][1], 0.05),
            _make_bool_check("unwise_w3_max_sigma_below_cap", env["stat_only_host_excess_sigma_min_max"][1] <= PARITY_TOLERANCES["trap5_w3_grid_max_stat_sigma_cap"], env["stat_only_host_excess_sigma_min_max"][1]),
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
    if had_error:
        out["status"] = "ERROR"
    elif not parity["all_passed"]:
        out["status"] = "FAILED_PARITY"
    elif had_fallback:
        out["status"] = "DEGRADED_FALLBACK"
    else:
        out["status"] = "OK"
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
        ev = json.loads(ev_path.read_text(encoding="utf-8"))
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

        # Verify companion_toolkit SHA-256 and byte-size parity
        ct = ev.get("companion_toolkit", {})
        if kit_path.exists():
            kb = kit_path.read_bytes()
            ksha = hashlib.sha256(kb).hexdigest()
            checks["companion_toolkit_sha256_match"] = (ct.get("sha256") == ksha) and (ct.get("bytes") == len(kb))
        else:
            checks["companion_toolkit_sha256_match"] = False

        # Honest 51-test multiplicity_ledger audit: unique T01..T51, finite p in [0,1], exact passes_bonferroni truth
        ml = ev.get("multiplicity_ledger", {})
        ml_tests = ml.get("tests", [])
        alpha_51 = 0.05 / 51.0
        ml_ids = [str(t.get("id", "")) for t in ml_tests]
        ml_unique = len(ml_ids) == 51 and len(set(ml_ids)) == 51
        ml_consistent = True
        for t in ml_tests:
            pv = kit._finite(t.get("p_value"))
            if pv is None or not (0.0 <= pv <= 1.0):
                ml_consistent = False
                break
            expected_pass = pv < alpha_51
            if bool(t.get("passes_bonferroni")) != expected_pass:
                ml_consistent = False
                break
        prim_tests = [t for t in ml_tests if t.get("class") in ("primary_reported", "primary_confirmatory")]
        prim_pass_actual = sum(1 for t in prim_tests if bool(t.get("passes_bonferroni")))
        claimed_prim_total = ml.get("primary_reported_total_count", ml.get("primary_confirmatory_total_count"))
        claimed_prim_pass = ml.get("primary_reported_pass_count", ml.get("primary_confirmatory_pass_count"))
        checks["multiplicity_ledger_n_tests"] = len(ml_tests)
        checks["multiplicity_ledger_integrity_ok"] = (
            ml_unique
            and ml_consistent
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

        ci_p1_r2 = clopper_pearson_ci95(10851, 10974)
        pub_p1_r2 = p1["three_regime_exact_transit_id_results"]["regime2_hw_clean_keep_bit7"]["exact_transit_id"]["ci95_flat_lt_0p20"]
        ci_p3_null = clopper_pearson_ci95(32, 678)
        pub_p3_null = p3["trap3_corrected_recovery_counts"]["null_gs_ruwe_678_subset"]["ci95_fmp_gt_0"]
        ci_p4_678 = clopper_pearson_ci95(435, 678)
        pub_p4_678 = p4["live_joint_bit20_and_rv_validity_flag_audit_w7"]["subsets"]["unseen_678"]["per_target"]["ci95_joint_bit20_and_valid_true"]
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
        ext_obj = json.loads(ext_path.read_text(encoding="utf-8"))
        checks["external_validation_schema"] = ext_obj.get("schema")
        checks["external_validation_n_public_stars"] = ext_obj.get("scope_and_provenance", {}).get("n_public_open_nss_stars_audited")
        checks["external_validation_withheld_used"] = ext_obj.get("scope_and_provenance", {}).get("n_withheld_active_targets_used")

    if idx_path.exists():
        idx_obj = json.loads(idx_path.read_text(encoding="utf-8"))
        checks["parquet_rowgroup_index_schema"] = idx_obj.get("schema")
        checks["parquet_rowgroup_index_n_stars"] = idx_obj.get("n_public_open_nss_stars")
        checks["parquet_rowgroup_index_withheld_used"] = idx_obj.get("n_withheld_active_targets_used")
        sr_keys = set(str(k) for k in idx_obj.get("star_regions", {}).keys())
        checks["parquet_rowgroup_index_id_set_match"] = (public_id_set is not None and sr_keys == public_id_set)

    if ztf_sel_path.exists():
        zsel = json.loads(ztf_sel_path.read_text(encoding="utf-8"))
        checks["ztf_selectors_n_peers"] = len(zsel.get("peer_oids_18", []))
        checks["ztf_selectors_valid"] = (
            zsel.get("target_oid") == PUBLIC_TARGETS["trap5_ztf_plane"]["ztf_oid"]
            and len(zsel.get("peer_oids_18", [])) == 18
            and len(zsel.get("aws_s3_hats_lc_partitions", [])) == 4
        )

    if fix_path.exists():
        fx = json.loads(fix_path.read_text(encoding="utf-8"))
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
    prof = profile if profile is not None else ("full" if all_public else "custom")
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
        return prof, mps, nlim, apub
    mps = max_per_shard if max_per_shard is not None else 2500
    nlim = nss_limit if nss_limit is not None else 100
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


def main(argv: Optional[Sequence[str]] = None) -> int:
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
        run_mode = args.mode
    elif args.live:
        run_mode = "live"
    else:
        run_mode = "dry-run"

    try:
        prof_name, max_per_shard, nss_limit, all_public = resolve_profile_params(
            args.profile, args.max_per_shard, args.nss_limit, args.all_public
        )
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    if args.timeout <= 0.0 or max_per_shard <= 0 or nss_limit <= 0:
        print("Error: --timeout, --max-per-shard, and --nss-limit must be positive.", file=sys.stderr)
        return 2

    raw_traps = args.traps if args.traps is not None else (args.trap if args.trap is not None else "all")
    try:
        selected = _parse_traps_arg(raw_traps)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    repo_root = Path(__file__).resolve().parent
    offline = validate_offline_artifacts(repo_root)
    report: Dict[str, Any] = {
        "script": "reproduce_from_archives.py",
        "version": __version__,
        "mode": run_mode,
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

    trap_statuses: List[str] = []
    if run_mode == "live":
        ev_path = repo_root / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
        if not ev_path.exists():
            print(f"Error: evidence table JSON not found at {ev_path}", file=sys.stderr)
            return 2
        ev = json.loads(ev_path.read_text(encoding="utf-8"))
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
            # Fail-closed guard: an OK live trap MUST execute >= 1 parity check and pass 100%
            if res.get("status") == "OK":
                pc_blk = res.get("parity_checks")
                if not isinstance(pc_blk, dict) or int(pc_blk.get("n_checks", 0)) <= 0 or not bool(pc_blk.get("all_passed")):
                    res["status"] = "FAILED_PARITY"
                    res["parity_guard_error"] = "Live trap returned OK without passing >= 1 parity checks"
            live_results[tk] = res
            trap_statuses.append(str(res.get("status", "ERROR")))
        report["live_reproduction"] = live_results

    overall_status, exit_code = resolve_overall_status(trap_statuses, offline["offline_checks_pass"])
    report["overall_status"] = overall_status

    unsafe = _check_unsafe_ints(report)
    if unsafe:
        print(f"Error: internal lossless-ID guard caught unsafe JSON int(s): {unsafe[:3]}", file=sys.stderr)
        return 2

    out_txt = json.dumps(report, indent=2, ensure_ascii=True, allow_nan=False) + "\n"
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(out_txt.encode("utf-8"))
    print(out_txt, end="")

    if overall_status == "MISSING_OPTIONAL_DEPENDENCY" and "live_reproduction" in report:
        for tk, v in report["live_reproduction"].items():
            if v.get("status") == "MISSING_OPTIONAL_DEPENDENCY":
                print(f"Error ({tk}): {v['error']}", file=sys.stderr)
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
