#!/usr/bin/env python3
"""Reproduce public archive queries for all five traps in Boutin (2026, doi:10.83295/un4w-rhm8).

Pure Python 3.10+ standard library (zero third-party dependencies).

Modes:
  --dry-run (default): Print verified HTTPS endpoints, exact ESA Gaia DR4 TAP ADQL
      queries, ESA CDN Parquet shard URLs, MAST TESS/SPOC endpoints, IRSA ZTF/WISE
      endpoints, and validate local companion manifests/fixtures offline (used in CI).
  --live: Execute lightweight live HTTPS verification queries against public ESA Gaia
      DR4 TAP, CDS VizieR, MAST, and IRSA endpoints with fail-closed timeouts.
"""
from __future__ import annotations

import argparse
import json
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

__version__ = "1.2.1"

USER_AGENT = "AstroCatalogClient/1.0 (Python urllib; astrophysics archive research)"

PUBLIC_ENDPOINTS: Dict[str, str] = {
    "gaia_dr4_tap_sync": "https://gea.esac.esa.int/tap-server/tap/sync",
    "gaia_dr4_cdn_epoch_photometry_base": "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/",
    "gaia_dr4_cdn_rvs_epoch_base": "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/data/",
    "mast_tesscut_astrocut": "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
    "mast_api_invoke": "https://mast.stsci.edu/api/v0/invoke",
    "irsa_ztf_lightcurve_api": "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
    "irsa_tap_sync": "https://irsa.ipac.caltech.edu/TAP/sync",
    "unwise_coadds_base": "https://unwise.me/data/neo7/unwise-coadds/fulldepth/",
    "vizier_cfa_tap_sync": "https://vizier.cfa.harvard.edu/viz-bin/votable",
}

TRAP_RECIPES: Dict[str, Dict[str, Any]] = {
    "trap1": {
        "name": "Gaia DR4 BP/RP Excursions vs. Exact Same-transit_id G & 3-Regime DPAC Flags",
        "primary_archive": "ESA Gaia DR4 CDN EpochPhotometry Parquet + VizieR I/358",
        "public_esa_cdn_parquet_urls": [
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=8211/sector_001/EpochPhotometry_8211_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=9022/sector_001/EpochPhotometry_9022_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=A2030/sector_001/EpochPhotometry_A2030_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=A223/sector_001/EpochPhotometry_A223_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=B033/sector_001/EpochPhotometry_B033_001_001.parquet",
            "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=B323/sector_001/EpochPhotometry_B323_001_001.parquet",
        ],
        "adql_sample_check": (
            "SELECT source_id, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, "
            "phot_bp_rp_excess_factor, ipd_frac_odd_win, ipd_gof_harmonic_amplitude "
            "FROM gaiadr4.gaia_source "
            "WHERE source_id IN (6881224360577942272, 5278224574370673152, 4040976850223543936)"
        ),
        "selection_summary": (
            "First 2,500 eligible rows per shard (15,000 public stars total); exact transit_id join "
            "(missing G held as HOLD_NO_G); Regime 2 hardware-clean keeping Bit 7 (& 8554 == 0, acq Bit 12 == 0) "
            "vs. Regime 3 Bit 6/7/hw-clear (& 8682 == 0, acq Bit 12 == 0)."
        ),
    },
    "trap2": {
        "name": "TESS Sector 110 Cross-Camera Pointing, Sector 64 Bleed Column, & 60-90 arcsec PRF Wings",
        "primary_archive": "MAST TESSCut / SPOC & TICA FFIs + Gaia DR4 90-arcsec neighbor query",
        "endpoints": [
            PUBLIC_ENDPOINTS["mast_tesscut_astrocut"],
            PUBLIC_ENDPOINTS["mast_api_invoke"],
            PUBLIC_ENDPOINTS["gaia_dr4_tap_sync"],
        ],
        "adql_sample_check": (
            "SELECT source_id, ra, dec, phot_g_mean_mag "
            "FROM gaiadr4.gaia_source "
            "WHERE source_id IN (2915587528976642560, 5233834472477656960, 5941474521131025280, 5918313308663884928, 5918313239944400768)"
        ),
        "selection_summary": (
            "Verify original FFI WCS headers (>0.50 px shift), duplicated FFIINDEX 1353362 in S110, "
            "15x15 cutout bleed-column step on S64 FFIINDEX 795003, and Gaia DR4 neighbors out to 90 arcsec."
        ),
    },
    "trap3": {
        "name": "Gaia DR4 Silent-Zero ipd_frac_multi_peak Recovery via all_source_astrometry Join",
        "primary_archive": "ESA Gaia DR4 TAP (gaia_source LEFT JOIN all_source_astrometry)",
        "adql_sample_check": (
            "SELECT gs.source_id, gs.ruwe AS gs_ruwe, gs.ipd_frac_multi_peak AS gs_fmp, "
            "gs.ipd_gof_harmonic_amplitude AS gs_harm, asa.ruwe AS asa_ruwe, "
            "asa.ipd_frac_multi_peak AS asa_fmp, asa.ipd_gof_harmonic_amplitude AS asa_harm "
            "FROM gaiadr4.gaia_source AS gs "
            "JOIN gaiadr4.all_source_astrometry AS asa ON gs.source_id = asa.source_id "
            "WHERE gs.source_id IN (5948737826222192384, 4098435025717100672, 3968571844751543808)"
        ),
        "selection_summary": (
            "Exact 1:1 source_id join against gaiadr4.all_source_astrometry restores single-star AGIS "
            "IPD diagnostics zeroed/nulled in gaia_source on 77.5M superseded (7.18M NSS) rows."
        ),
    },
    "trap4": {
        "name": "Gaia DR4 RVS Same-Row Joint (Bit 20 & rv_validity_flag == True) & Bit 54 Coupling",
        "primary_archive": "ESA Gaia DR4 TAP / CDN RvsEpochParametersSingle & nss_two_body_orbit",
        "adql_sample_check": (
            "SELECT source_id, transit_id, radial_velocity, radial_velocity_error, "
            "rv_validity_flag, rv_invalid_reason, radial_velocity_status "
            "FROM gaiadr4.rvs_epoch_parameters_single "
            "WHERE source_id IN (5972624437134620416, 5339407689228145920)"
        ),
        "selection_summary": (
            "Audit same-row (radial_velocity_status & 1048576) != 0 alongside rv_validity_flag == True "
            "and full bitwise rv_invalid_reason != 0 (catching single-bit 2, composite 514, and composite 2050 = 2048 | 2)."
        ),
    },
    "trap5": {
        "name": "Cross-Survey Hygiene: TESS-SPOC PDCSAP, ZTF DR24 2D Extinction Plane, & unWISE W3",
        "primary_archive": "MAST TESS-SPOC + IRSA ZTF DR24 + IRSA AllWISE/NEOWISE + unWISE W3",
        "endpoints": [
            PUBLIC_ENDPOINTS["mast_api_invoke"],
            PUBLIC_ENDPOINTS["irsa_ztf_lightcurve_api"],
            PUBLIC_ENDPOINTS["irsa_tap_sync"],
            PUBLIC_ENDPOINTS["unwise_coadds_base"],
        ],
        "adql_sample_check": (
            "SELECT designation, ra, dec, w1mpro, w2mpro, w3mpro, w3sigmpro, w3snr "
            "FROM allwise_p3as_psd "
            "WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 142.6810, -12.4465, 0.0028)) = 1"
        ),
        "selection_summary": (
            "Compare TESS-SPOC PDCSAP e-/s baselines against QLP offsets, enforce ZTF DR24 catflags == 0 "
            "and INFOBITS < 33554432 with 2D spatial LOO peer plane, and propagate unWISE W3 675-config sensitivity."
        ),
    },
}


def _http_get_text(url: str, timeout: float = 20.0) -> str:
    if not url.startswith("https://"):
        raise ValueError(f"Only https:// archive endpoints are permitted, got: {url}")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def query_gaia_tap_csv(adql: str, timeout: float = 25.0) -> List[List[str]]:
    params = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
    )
    url = f"{PUBLIC_ENDPOINTS['gaia_dr4_tap_sync']}?{params}"
    txt = _http_get_text(url, timeout=timeout)
    lines = [ln.strip() for ln in txt.splitlines() if ln.strip()]
    return [ln.split(",") for ln in lines]


def validate_offline_artifacts(repo_root: Path) -> Dict[str, Any]:
    ev_path = repo_root / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json"
    fix_path = repo_root / "fixtures" / "public_archive_examples_v1.json"
    checks: Dict[str, Any] = {
        "all_endpoints_https": all(u.startswith("https://") for u in PUBLIC_ENDPOINTS.values()),
        "all_cdn_urls_https": all(
            u.startswith("https://") for u in TRAP_RECIPES["trap1"]["public_esa_cdn_parquet_urls"]
        ),
        "user_agent_neutral": USER_AGENT.startswith("AstroCatalogClient/"),
        "evidence_json_present": ev_path.exists(),
        "public_fixture_present": fix_path.exists(),
    }
    if ev_path.exists():
        ev = json.loads(ev_path.read_text(encoding="utf-8"))
        checks["evidence_schema"] = ev.get("schema")
        p1 = ev["pillars"]["pillar_1_gaia_dr4_bprp_same_transit_and_dpac_3regime_audit"]
        cdn_list = [x["esa_cdn_url"] for x in p1["reproducible_public_cohort_definition"]["public_esa_cdn_parquet_files"]]
        checks["cdn_urls_match_evidence_json"] = (
            cdn_list == TRAP_RECIPES["trap1"]["public_esa_cdn_parquet_urls"]
        )
    if fix_path.exists():
        fx = json.loads(fix_path.read_text(encoding="utf-8"))
        checks["public_fixture_schema"] = fx.get("schema")
        checks["public_fixture_traps_present"] = sorted(fx.get("examples", {}).keys())
    checks["offline_checks_pass"] = bool(
        checks["all_endpoints_https"]
        and checks["all_cdn_urls_https"]
        and checks["user_agent_neutral"]
        and checks["evidence_json_present"]
        and checks["public_fixture_present"]
        and checks.get("cdn_urls_match_evidence_json", False)
    )
    return checks


def run_live_queries(selected_traps: Sequence[str], timeout: float) -> Dict[str, Any]:
    live_out: Dict[str, Any] = {}
    for tk in selected_traps:
        rec = TRAP_RECIPES[tk]
        if tk in ("trap1", "trap2", "trap3", "trap4"):
            try:
                rows = query_gaia_tap_csv(rec["adql_sample_check"], timeout=timeout)
                live_out[tk] = {
                    "status": "OK",
                    "endpoint": PUBLIC_ENDPOINTS["gaia_dr4_tap_sync"],
                    "header": rows[0] if rows else [],
                    "n_rows": max(0, len(rows) - 1),
                }
            except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
                live_out[tk] = {
                    "status": "UNREACHABLE_OR_TIMEOUT",
                    "endpoint": PUBLIC_ENDPOINTS["gaia_dr4_tap_sync"],
                    "error": str(exc),
                }
        elif tk == "trap5":
            params = urllib.parse.urlencode(
                {"QUERY": rec["adql_sample_check"], "FORMAT": "csv"}
            )
            url = f"{PUBLIC_ENDPOINTS['irsa_tap_sync']}?{params}"
            try:
                txt = _http_get_text(url, timeout=timeout)
                lines = [ln.strip() for ln in txt.splitlines() if ln.strip()]
                live_out[tk] = {
                    "status": "OK",
                    "endpoint": PUBLIC_ENDPOINTS["irsa_tap_sync"],
                    "n_rows": max(0, len(lines) - 1),
                }
            except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
                live_out[tk] = {
                    "status": "UNREACHABLE_OR_TIMEOUT",
                    "endpoint": PUBLIC_ENDPOINTS["irsa_tap_sync"],
                    "error": str(exc),
                }
    return live_out


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="Reproduce public archive queries for all 5 traps (pure Python 3 stdlib)."
    )
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument(
        "--dry-run",
        action="store_true",
        default=False,
        help="Validate endpoints/manifests offline and print exact public queries (default if --live not set).",
    )
    mode.add_argument(
        "--live",
        action="store_true",
        default=False,
        help="Execute lightweight live HTTPS verification queries against public ESA/IRSA TAP endpoints.",
    )
    ap.add_argument(
        "--trap",
        choices=("all", "trap1", "trap2", "trap3", "trap4", "trap5"),
        default="all",
        help="Which trap recipe to inspect or query (default: all).",
    )
    ap.add_argument(
        "--timeout",
        type=float,
        default=20.0,
        help="Per-request HTTPS timeout in seconds for --live mode (default: 20.0).",
    )
    args = ap.parse_args(argv)
    if args.timeout <= 0.0:
        print("Error: --timeout must be positive.", file=sys.stderr)
        return 2

    repo_root = Path(__file__).resolve().parent
    selected = list(TRAP_RECIPES.keys()) if args.trap == "all" else [args.trap]
    offline = validate_offline_artifacts(repo_root)

    report: Dict[str, Any] = {
        "script": "reproduce_from_archives.py",
        "version": __version__,
        "mode": "live" if args.live else "dry-run",
        "user_agent": USER_AGENT,
        "public_endpoints": PUBLIC_ENDPOINTS,
        "selected_traps": {k: TRAP_RECIPES[k] for k in selected},
        "offline_validation": offline,
    }
    if args.live:
        report["live_results"] = run_live_queries(selected, timeout=args.timeout)

    print(json.dumps(report, indent=2, ensure_ascii=True))
    if not offline["offline_checks_pass"]:
        return 2
    if args.live:
        if any(v.get("status") != "OK" for v in report["live_results"].values()):
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
