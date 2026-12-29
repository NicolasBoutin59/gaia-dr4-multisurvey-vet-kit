# gaia-dr4-multisurvey-vet-kit

Companion verification toolkit, public evidence tables, real-archive regression fixtures, archive-query reproducer, and standalone figure-reproduction scripts for:

> **Five Operational Artifact Traps in Gaia DR4 and Multi-Survey Time-Domain Photometry: Same-Transit Focal-Plane Consistency, TESS Sector 110 Pointing Controls, and Cross-Survey Hygiene**
> Nicolas Boutin (ORCID: [0009-0002-2181-3556](https://orcid.org/0009-0002-2181-3556) | X: [@MonkeyDAstro59](https://x.com/MonkeyDAstro59) | Valency: [W_kumw329s](https://hub.valency.io/works/W_kumw329s) | DOI: [10.83295/un4w-rhm8](https://doi.org/10.83295/un4w-rhm8))

## Overview

`gaia_dr4_multisurvey_vet_kit.py` (`v1.2.4`) is a zero-dependency Python 3.10+ standard-library toolkit that screens five operational artifact modes across Gaia Data Release 4 (DR4), TESS, ZTF DR24, and WISE/NEOWISE before committing spectroscopic follow-up:

1. **Trap 1 (Gaia DR4 `BP/RP` Excursions vs. Exact Same-`transit_id` `G`):** Exact `transit_id` focal-plane consistency screen (`vet_gaia_bprp_same_transit`) with `HOLD_NO_G` handling (no twin-FoV fallback), three-regime `phot_ccd_proc_flags[10/11]` vs. `xp_ccd_info_flags[0/1]` decomposition preserving DPAC `Bit 7`, and ESA DR4 `v3.5` passband-calibrated color Equation (1) with `UNASSESSABLE_COLOR_BLIND` reporting.
2. **Trap 2 (TESS Sector 110 Cross-Camera Pointing, Sector 64 Bleed Column, & `60-90"` Wings):** Same-exposure field-control checks, WCS shift guard (`> 0.50 px`), duplicated `FFIINDEX` warning, reproducible `7x7` quiet-template sub-pixel shift-plus-amplitude forward model (`fit_tess_7x7_shift_amplitude`), negative-flux / bleed-column checks, and `60-90"` `G + 1.0` crowding susceptibility triggers paired with difference-image centroid offsets (`> 0.75 px`).
3. **Trap 3 (Gaia DR4 Silent-Zero `ipd_frac_multi_peak` Schema Asymmetry):** Explicit `source_id`-verified join against `gaiadr4.all_source_astrometry` (`vet_gaia_nss_ipd_asa_join`), failing closed when joined diagnostics are absent.
4. **Trap 4 (Gaia DR4 RVS Three-Mask `Bit 20`, Paired Keplerian Purity, & `Bit 54` Coupling Guard):** Disambiguated 64-bit mask screening enforcing same-row joint `(Bit 20 == 1 & rv_validity_flag == True & rv_invalid_reason == 0)` checks, full bitwise `rv_invalid_reason != 0` auditing (catching single-bit `2`, composite non-Bit-11 `514 = 512 | 2`, and composite Bit-11 `2050 = 2048 | 2`), paired zero-leakage LOO Keplerian orbit-purity & external spectrograph (`APOGEE/GALAH/LAMOST/RAVE`) validation (`4.7x-9.2x` catastrophic outlier tail beyond formal error bars, `79.0%` orbit RMS improvement, `60-64%` broken-orbit drop), and `Bit 54` preliminary CU4 orbit coupling at scale `0.146 a_0 / K_1`.
5. **Trap 5 (Cross-Survey Hygiene):** Sign-consistent TESS-SPOC/QLP checks, ZTF DR24 `INFOBITS < 2^25` + leave-one-out 2D spatial extinction plane calibration across same-CCD peers (`>= 10` peers), and integer-safe NEOWISE exposure quality (`moon_masked in {'00', '0'}`) + live 675-configuration unWISE `W3` PSF attribution checks.

All 64-bit Gaia `source_id` and `transit_id` identifiers are validated and preserved as lossless decimal strings to prevent IEEE-754 floating-point truncation.

## Quickstart

No third-party packages are required to run the verification toolkit, offline regression tests, or dry-run archive validation (Python 3.10+ standard library only):

```bash
python -W error::RuntimeWarning gaia_dr4_multisurvey_vet_kit.py --self-test
python -W error::RuntimeWarning -m unittest discover -s tests -v
python -W error::RuntimeWarning reproduce_from_archives.py --mode dry-run
```

This runs all 28 built-in unit regression tests (`28/28 PASS`), all 22 real public-archive, solver, CI, fail-closed parity, SHA-256 integrity, 51-test Bonferroni ledger, and CLI regression tests (`22/22 PASS`, total **`50/50 PASS`**), and offline validation of all five public archive manifests, `data/gaia_dr4_bit20_external_validation_v1.json`, `data/esa_dr4_parquet_rowgroup_index_v1.json`, `multiplicity_ledger` (`51` tests), deterministic Clopper-Pearson 95% CIs, and ZTF 2D LOO plane checks.

To audit a custom candidate payload JSON (missing, unreadable, or malformed JSON files return clean exit code `2` with an actionable error message and no traceback):

```bash
python gaia_dr4_multisurvey_vet_kit.py --audit-json your_candidate.json
```

## Live Public-Archive Cohort-to-Table Regeneration (`reproduce_from_archives.py`)

`reproduce_from_archives.py` (`v1.2.4`) streams live public archive data directly in memory using **coalesced column-pruned HTTP `Range:` Parquet reads** (`SparseMemFile` + bounded `ThreadPoolExecutor(max_workers=6)` + public `data/esa_dr4_parquet_rowgroup_index_v1.json`, zero large local downloads, zero PyArrow threading deadlock) and asserts fail-closed expected-value parity against `VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json` and `data/gaia_dr4_bit20_external_validation_v1.json`.

**Fail-closed status & exit-code contract:**

* `OK` (`exit 0`): Every requested trap fetched live AND passed 100% of expected-value parity checks within documented tolerances.
* `FAILED_PARITY` (`exit 3`): One or more expected-value parity checks fell outside documented tolerances.
* `DEGRADED_FALLBACK` (`exit 4`): Any sub-step fell back to a shipped public fixture after an upstream archive timeout (e.g., IRSA ZTF single-frame `psfcat.fits`); degraded fallback runs are never reported as `OK`.
* `MISSING_OPTIONAL_DEPENDENCY` / CLI validation error (`exit 2`): Missing optional live-mode package or invalid CLI argument (clean message, no traceback).
* `ERROR` (`exit 1`): Hard live archive transport or parsing error.

Optional scientific packages for `--mode live`:

```bash
pip install pyarrow numpy scipy astropy
```

Workload profiles (`--profile smoke|medium|full`):

```bash
# Offline stdlib-only manifest, SHA-256, 51-test multiplicity ledger, CI, and fixture check (0 network calls)
python -W error::RuntimeWarning reproduce_from_archives.py --mode dry-run

# Fast live smoke verification (~1 min: 50/shard Trap 1, MAST TESSCut S110/S64, 25 NSS Trap 3/4, Trap 5)
python -W error::RuntimeWarning reproduce_from_archives.py --mode live --profile smoke --traps all --out smoke_repro.json

# Medium multi-shard + multi-star benchmark (~1-2 min: 1,500 Trap 1 stars across 6 shards + 50 NSS stars)
python -W error::RuntimeWarning reproduce_from_archives.py --mode live --profile medium --traps all --out medium_repro.json

# Full public cohort regeneration (15,000 Trap 1 stars + all 657/689 released public open NSS IDs
# with uncapped live Harvard CfA VizieR and full Table 6 / Section 3.3 headline parity assertions;
# 32 active follow-up targets remain intentionally withheld from the public manifest)
python -W error::RuntimeWarning reproduce_from_archives.py --mode live --profile full --traps all --out full_public_repro.json
```

## Repository Contents

* `gaia_dr4_multisurvey_vet_kit.py`: Standalone pure-stdlib verification toolkit (`v1.2.4`, MIT license).
* `reproduce_from_archives.py`: Fail-closed live public-archive cohort-to-table regenerator (`v1.2.4`; `--mode dry-run` pure Python stdlib default; `--mode live` with `--profile smoke|medium|full` using column-pruned HTTP `Range:` `SparseMemFile` Parquet streaming across ESA DR4 CDN Parquet, ESA DR4 TAP, MAST TESSCut, IRSA ZTF/AllWISE, unWISE AllWISE W3 FITS [galaxy-centroid 675-config grid matching published `[-0.040, +0.373]` bounds], and Harvard CfA VizieR over HTTPS).
* `data/gaia_dr4_bit20_external_validation_v1.json`: Public Section 6.4 empirical `Bit 20` validation bundle across all 657 released open NSS stars (`0` withheld targets), including paired zero-leakage LOO Keplerian orbit-purity (`h < 0.85`), broken-orbit McNemar cuts, high-SNR matched control, chronological `predictive_Q` degenerate-star audit (`5833628235958054400`), pooled and per-survey external spectrograph validation (`APOGEE DR17`, `GALAH DR3`, `LAMOST DR7 MRS`, `LAMOST DR7 LRS`, `RAVE DR6`), and all 49 matched star records (`CC-BY-4.0`).
* `data/esa_dr4_parquet_rowgroup_index_v1.json`: Compact public 657-star ESA Gaia DR4 `RvsEpochParametersSingle` HEALPix region and file-size manifest (`467` regions, `600` Parquet files, `0` withheld targets) enabling direct zero-HEAD coalesced HTTP `Range:` Parquet streaming (`CC-BY-4.0`).
* `fixtures/public_archive_examples_v1.json`: Verified real public-archive regression fixture derived directly from `VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json` (lossless 64-bit string IDs across Traps 1-5).
* `tests/test_public_archive_regressions.py`: Standard-library `unittest` suite (`22` tests) covering real public-archive rows across Traps 1-5, exact Clopper-Pearson/Fisher/McNemar/Mann-Whitney statistics, 3-regime Trap 1 evaluator, 7x7 bilinear & cubic-spline shift and S64 bleed solvers, Section 6.4 LOO (`h < 0.85`) Keplerian purity & LAMOST MRS quality-gate solvers, 675-config unWISE W3 envelope solver, fail-closed `FAILED_PARITY`/`DEGRADED_FALLBACK` exit-code contracts, live `companion_toolkit` SHA-256 parity, 51-test `multiplicity_ledger` Bonferroni verification, `5833628235958054400` held-out `predictive_Q` outlier audit, `SparseMemFile`/profile verification, and friendly CLI exit-code-2 handling.
* `VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json`: Public verified evidence tables, live SHA-256 `companion_toolkit` stamp, machine-auditable 51-test `multiplicity_ledger` (`24/24` primary `< 0.05/51`), 657/689 released open NSS source IDs (32 active follow-up targets withheld), embedded Section 6.4 empirical `Bit 20` & per-survey external spectrograph validation summary (with `5833628235958054400` held-out `predictive_Q` audit), and Section 8.2 worked examples (`schema: valency_paper1_verified_evidence_tables.3`, `CC-BY-4.0`).
* `figures/build_valency_paper1_figures.py`: 100% standalone 300-DPI figure-generation script reading only the shipped JSONs (requires `matplotlib` and `numpy`).
* `figures/valency_paper1_plot_aggregates_20261228.json`: Verified plot aggregates read by `build_valency_paper1_figures.py`.
* `CITATION.cff`: Citation metadata linking this repository (`v1.2.4`) and `doi:10.83295/un4w-rhm8`.
* `LICENSE`: MIT License covering all code in this repository.

## Reproducing the Figures

```bash
pip install matplotlib numpy
python figures/build_valency_paper1_figures.py
```

## Acknowledgments

This research was supported by a grant from Emergent Ventures at the Mercatus Center, George Mason University. The author thanks Tyler Cowen and the Emergent Ventures team for their support of independent research.

All underlying observations derive from public ESA *Gaia* DR4 (DPAC), NASA/MIT TESS (MAST), ZTF DR24 (Palomar/IRSA), AllWISE/NEOWISE, unWISE, GAMS DR4, LAMOST DR7/DR12, and CDS VizieR archives.

## Licenses

* **Code (`*.py`):** MIT License (see `LICENSE`).
* **Public Evidence Tables & Fixtures (`*.json`):** Creative Commons Attribution 4.0 International (`CC-BY-4.0`).
