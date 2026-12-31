# gaia-dr4-multisurvey-vet-kit

Companion verification toolkit, public evidence tables, real-archive regression fixtures, archive-query reproducer, and standalone figure-reproduction scripts for:

> **Five Operational Artifact Traps in Gaia DR4 and Multi-Survey Time-Domain Photometry: Same-Transit Focal-Plane Consistency, TESS Sector 110 Pointing Controls, and Cross-Survey Hygiene**
> Nicolas Boutin (ORCID: [0009-0002-2181-3556](https://orcid.org/0009-0002-2181-3556) | X: [@MonkeyDAstro59](https://x.com/MonkeyDAstro59) | Valency: [W_kumw329s](https://hub.valency.io/works/W_kumw329s) | DOI: [10.83295/un4w-rhm8](https://doi.org/10.83295/un4w-rhm8))

## Overview

The toolkit screens individual measurements. The full profile tests the public selections named in the coverage table. Its orbital analysis begins with 657 published identifiers. The earlier discovery search and 32 withheld targets are outside that replay. Each result identifies its inputs and whether this invocation fetched them live. The standard-library checks work offline. Live mode requires the tested scientific environment. A snapshot can support a separate replay during an outage. Its use in live mode returns `DEGRADED_FALLBACK` (exit `4`). Only a complete live run with every required check passing can return `OK`.

`gaia_dr4_multisurvey_vet_kit.py` (`v1.2.9`, pure Python 3.10+ standard library) implements five measurement-level vetting workflows across Gaia DR4, TESS, ZTF DR24, and WISE/NEOWISE:

1. **Trap 1 (Gaia DR4 Same-Transit `BP`/`RP` vs. `G` Consistency):** Exact `transit_id` matching (`vet_gaia_bprp_same_transit`) with `HOLD_NO_G` handling, Row-4 absent-`AF9` exclusion (`>= 5/8` AF CCDs on CCD row 4, `>= 5/9` elsewhere), distinct-neighbor counting (`n_other <= 1` vs. `>= 2` excluding self and `|dt| <= 1e-6 d`), unified fixed and color-dependent Eq. (1) verdicts (`decide_prism_epoch`, archive v3.4 ZP `0.55668157 mag` and v3.5 synthetic ZP `0.5626 mag`), and three-regime DPAC flag decomposition across 15,000 public stars in 6 ESA DR4 partitions. Allowing `Bit 7` (Regime 2 operational default) yields `10,910/11,034` (`98.88%`) matched spikes with `|delta_G| < 0.20 mag` (`10,965/11,034 = 99.37%` fixed-flagged; `207` `HOLD_NO_G`); excluding `Bit 7` (Regime 3) leaves `41/14,818` (`0.28%`) spikes (`39/41 = 95.12%` `< 0.20 mag`, `40/41 = 97.56%` fixed-flagged), elevated in official DR4 `C*` (`19/41 = 46.34%` vs. `1,637/14,669 = 11.16%`, Fisher `p = 1.82e-8`, MWU `p = 1.12e-10`) while `ipd_frac_odd_win > 0` (`3/41` vs. `345/14,777`, `p = 0.071`) and within-host `Bit 12` (`17/41`, exact `p_one = 0.379`) are non-significant. On 18 published `I/358` variable hosts (`292` triggered, `285` matched, `7` without usable `G`), dropping `Bit 7` removes `159/285` (`55.79%`) matched excursions while color Eq. (1) retains `267/285` (`93.68%` pooled; `79.01%` equal-host mean).
2. **Trap 2 (TESS Sector 110 Pointing, Sector 64 Bleed Column, and `60-90"` Wings):** Same-exposure field-control verification, duplicated `FFIINDEX` hold, and unpadded `17x17 -> central 7x7` (`0/49` out-of-bounds centers and cubic stencils, `43` dof) quiet-template sub-pixel shift-plus-amplitude modeling on S110 Cam 1-4 (`chi2: 6486 -> 949` and `6089 -> 742`, `-61.75% / -65.10%` weighted RMS reduction, recovered amplitude `0.876 / 0.894`, formally rejected by pixel errors `chi2/dof = 22.07 / 17.25`). On S64 Cam 3-1 (`FFIINDEX 795003`), the live `15x15` cutout contains a `108,695.53 e-/s/px` bleed peak inside an within-stamp 36-pixel within-stamp 4-connected `>20,000 e-/s/px` component (`27` pixels in columns `3..5`, `21` in `4..5`, `0` overlap with the target `3x3`, `61` whole-stamp pixels `>2,000 e-/s/px`), driving unmasked inner-annulus mean (`28,896 -> 29,093 e-/s/px`) and median (`993 -> 2,021 e-/s/px`) failures while bleed-free local baselines give `0.6868%` empirical aperture sensitivity. Synthetic `60-90"` PRF wing grids (`beta = 2.0-3.0` and empirical core-plus-halo) give `1.06-9.12%` (`3x3`) and `11.3-24.8%` (`5x5`) wing contamination, routing `>= 0.50 px` difference-image offsets (including `0.56 px`) to review.
3. **Trap 3 (Gaia DR4 Silent-Zero `ipd_frac_multi_peak` Schema Asymmetry):** Origin-aware join (`vet_gaia_nss_ipd_asa_join`) against `gaiadr4.all_source_astrometry` preserving value provenance (`zero` / `null` / `missing` / `finite_nonzero`). Across the 657 released public orbital systems (`647` `NULL-ruwe`, `10` finite-`ruwe`), joining ASA recovers `32` silent-zero `fmp > 0` systems (`35/657` post-join; only `4/657 > 2%`, `1 > 5%`, `0 > 10%`) and `149/657` incremental (`156/657` post-join) union (`fmp > 0` or `harm >= 0.20`).
4. **Trap 4 (Gaia DR4 RVS `Bit 20` Residual Tails, Placebos, `Q_common`, and External RVs):** Three-mask epoch vetting enforcing joint same-row `(Bit 20 == 1 & rv_validity_flag == True & rv_invalid_reason == 0)` checks and explicit CCD-status accounting. On `N = 391` paired public NSS orbits, label-blind all-valid leave-one-out Keplerian residuals exceed `5 sigma_pred` (`h < 0.85`) in `73/3,116` (`2.34%`) flagged vs. `35/8,877` (`0.39%`) unflagged transits (`RR_MH = 5.18`, exact within-star `p_one = 3.86e-15`; persisting inside `star x S/N x phase` overlap cells at `44/2,325` vs. `13/4,498`, `RR_MH = 6.09`, `p_one = 5.50e-8`; sparse `SNR >= 5` support `3/110` vs. `17/1,156`, `p_one = 0.253`). Observed `Bit 20` masking beats `10,000/10,000` count-matched placebos across all `3` samplers (`uniform`, `inverse_snr` median `208.0`, `phase_matched`) and all `7` endpoints (`p_MC = 9.999e-5`, `0` failed draws). In censoring-aware refitting (`N = 583`), `7/9` extreme `f_M >= 10 M_sun` systems drop below `6` epochs, `2/2` evaluable remain extreme, and `1` system (`2205070917407893120`) newly crosses. On the disjoint 391-star `Q_common` waterfall (`364` evaluated + `17` `<8` clean + `9` `<5` train + `1` `<3` test), equal-epoch `Q_common` degrades under blind excision (`0.7265` keep-all vs. `0.6992` excise, `144 better, 206 worse, 14 tied`, 2-sided Wilcoxon `p = 5.04e-5`; `invvar` `0.7641` vs. `0.7463`, `p = 1.37e-3`), whereas soft down-weighting (`1.5x/2.0x/5 km/s`) beats excision (`213/217/210` of `364`, `p <= 7.75e-7`) with no detected advantage over keep-all (`p >= 0.173`). Against live VizieR external RVs (`3,285/3,285` star x catalog keys resolved), the primary strict 2-arm MRS cohort (`48` matched / `34` paired) gives `6/272` vs. `2/1,243` exceedances (pooled `RR = 13.71`, `RR_MH = 5.67`, exact `p_one = 0.0152`, `B = 100,000` bootstrap `[1.56, +inf)`) and the canonical `49/35` cohort gives `14/286` vs. `11/1,273` (pooled `RR = 5.66`, `RR_MH = 2.65`, `p_one = 0.00355`, bootstrap `[1.80, +inf)`), both identical under hybrid `K_scale` and `K_0`-only thresholds.
5. **Trap 5 (Calibration and Source Attribution across TESS, ZTF DR24, and WISE/NEOWISE/unWISE):** TESS-SPOC vs. QLP magnitude reconciliation (`T = 12.437 mag` in observed SPOC sectors), ZTF DR24 `INFOBITS < 2^25` plus 2D spatial plane calibration (`N = 18` same-CCD peers) using exact `diagonal_cov` predictive standard errors as the primary decision model (`SE = 0.022225 mag`, `+0.075 sigma` single-frame; `SE = 0.015977 mag`, `+0.108 sigma` live AWS S3 HATS Parquet with IRSA LC API failover), strict NEOWISE literal `'00'` `moon_masked` validation (lossy `'0'`/`0` opt-in only), and complete `675/675` `17x17` (`289`-pixel) unWISE `W3` WLS PSF attribution (`2.60 F_*` baseline / `3.1018 F_*` max catalog-norm, scaling to `4.09-4.92 F_*` for a `+0.3` to `+0.5 mag` fainter photosphere; direct width/sky-calibrated `kappa(wf, sky)` `U_DN` across `15` same-tile `1421m122` calibrators gives `2.70 F_*` baseline and `3.4536 F_*` max total-host 95% UL).

All 64-bit Gaia `source_id` and `transit_id` identifiers are validated and preserved as lossless decimal strings (rejecting leading zeros, booleans, floats, and out-of-range values).

## Quickstart (Offline Standard-Library Checks)

No third-party packages are required to run the verification toolkit, unit/contract test suite, or offline dry-run validation (Python 3.10+ standard library only):

```bash
python -W error::RuntimeWarning gaia_dr4_multisurvey_vet_kit.py --self-test
python -W error::RuntimeWarning -m unittest discover -s tests -v
python -W error::RuntimeWarning reproduce_from_archives.py --mode dry-run
```

This executes all `48/48` built-in toolkit self-tests, all `109/109` offline unit, archive-contract, and Gate G5 deliberate-break negative-control tests (`tests/test_public_archive_regressions.py` + `tests/test_v129_archive_contract.py`, `157/157` total offline tests verified in both normal and `-O` optimized modes with zero runtime warnings), and offline SHA-256, schema, Color Eq. (1) closure, 79-test multiplicity ledger, Clopper-Pearson CI, and ZTF LOO validation (`overall_status: OFFLINE_VALIDATED`, exit `0`).

To audit a candidate payload JSON (malformed JSON, duplicate keys, NaN/Inf, or invalid IDs return clean exit `2` with no traceback):

```bash
python -W error::RuntimeWarning gaia_dr4_multisurvey_vet_kit.py --audit-json your_candidate.json
```

## Live Public-Archive Reproduction (`reproduce_from_archives.py`)

Optional scientific dependencies required only for `--mode live`:

```bash
pip install pyarrow numpy scipy astropy
```

Workload commands (always write local runs to a fresh `--out` file such as `live_reproduction_local.json`; overwriting shipped evidence tables, fixtures, or reference receipts is blocked fail-closed with exit `2`):

```bash
# Offline stdlib validation (no network)
python -W error::RuntimeWarning reproduce_from_archives.py --mode dry-run

# Observed Windows smoke took 625.46 s (10 min 25 s). Archive latency varies.
python -W error::RuntimeWarning reproduce_from_archives.py --mode live --profile smoke --traps all --out smoke_reproduction_local.json

# Observed Linux full took 2440.11 s (40 min 40 s). Public cohort regeneration (15,000 Trap 1 stars, 18 I/358 hosts, S110/S64 TESS, 657 public NSS + 3,285 VizieR keys, ZTF + W3)
python -W error::RuntimeWarning reproduce_from_archives.py --mode live --profile full --traps all --timeout 60 --out live_reproduction_local.json
```

### Claim-to-Evidence Coverage Matrix

| Key | Paper location | Result | Replay mode | Scope and inputs |
| --- | --- | --- | --- | --- |
| C01 | §§3.1-3.2, Fig. 1a | Six partitions, event counts | LIVE | EpochPhotometry, original masks and held rows |
| C01s | §3.1, Fig. 1a | Response curves and synthetic templates | DERIVED | Versioned curves, input spectra, perturbations and integration script or UNAVAILABLE |
| C02 | §3.3, Table 2, Fig. 1b | Variable-host epochs | LIVE | DR4 visits on a named frozen host list. Host association is a separate dated input |
| C02s | §3.3, Table 2 | 40 host associations | SNAPSHOT | DR3 I/358 to DR4 map with epochs and dispositions |
| C03 | §3.3 | R3 controls and C* | LIVE | GaiaSource, ASA and selected visits |
| C04 | Table A1 | Ten XP examples plus R3 | DERIVED | Archived rows, including A022 outside six partitions |
| C05 | §§4.1-4.2, Table 3, Fig. 2a-b | Cam 1 fits and S64 pixels | LIVE | TESSCut calibrated cutouts with named reference cadences |
| C05s | §4.1, Table 3 | Cam 2 and header timing | SNAPSHOT | Require separate control and native header checks to promote to LIVE |
| C06 | §4.3, Table 3, Fig. 2c | Wing calculations | DERIVED | Scene geometry, input colors and synthetic profiles |
| C07 | §5, Table A2 | 657 public transitions and identified rows | LIVE | DR4 main and upstream astrometry with NSS membership |
| C07s | §§5-6, Fig. 3a-b | 689 and two 678 sets, valid subset 619 | DERIVED | Plot from archived anonymous aggregates. Full source reconstruction unavailable |
| C08 | §§6.1, 6.3-6.4, Tables 4-6, A3 | Public scalar flags, observed Bit 54 rows, LOO, Q and refits | LIVE | NSS and epoch RV only for keyed public rows with explicit checks. Verify any extra A3 IDs separately |
| C08s | Tables 4-5 | Mask definitions and hypothetical scales | DERIVED | Cited schema, stated inputs and equations |
| C09 | §6.4, Table 6 | 3285 key outcomes and external RV | LIVE | Five products, four surveys. Dated fallback is exit 4 |
| C10 | §§6.1-6.2, A3, Fig. 3b | Discovery spectra, K, raw-fit mass and upstream selection | UNAVAILABLE | Report dated summaries only. No scalar replay claim |
| C11 | §§5-6 | 32 withheld targets | UNAVAILABLE | No private identifiers in the public package |
| C12 | §7.1, Table 7, Fig. 4a | Two SPOC and QLP examples | SNAPSHOT | Dated MAST products or archived summaries |
| C13 | §7.2, Table 7, Fig. 4b | ZTF native and catalog fits | LIVE | IRSA frames and HATS, documented equivalent catalog fallback. Verify both branches separately |
| C14 | §7.3, Table 7, Fig. 4c | Target-only 675 grid | LIVE | unWISE intensity and weights plus catalog inputs. Claim only live components |
| C14s | §7.3, Table 7, Fig. 4c | 15 calibrators, empirical PSF, direct DN | SNAPSHOT | Archived inputs and results. DERIVED for reanalysis of dated inputs. Promote only after full calibration replay |
| C15 | §8.2, A4 | Worked-star RVS counts and both summaries | LIVE | Separate three-ID invocation, no dependency on the 657 membership |
| C15s | §8.2, A4 | Other worked checks and dated catalogs | SNAPSHOT | Dated rows or images per observable. Missing products UNAVAILABLE. Failed lookups UNASSESSED |

### Fail-Closed Run & Exit-Code Semantics

Exit precedence is strictly deterministic (`2 > 3 > 1 > 4 > 0`):

| Exit Code | `overall_status` | Meaning |
| --- | --- | --- |
| `0` | `OK` / `OFFLINE_VALIDATED` | Live mode: offline validation passed, all requested traps fetched live with zero fallbacks, and `100%` of mandatory checks passed (`167/167` in `--profile full --traps all`: `20` Trap 1 + `33` Trap 2 + `11` Trap 3 + `78` Trap 4 + `25` Trap 5). Dry-run mode: all offline artifact checks passed (`OFFLINE_VALIDATED`). |
| `2` | `OFFLINE_VALIDATION_FAILED` / `MISSING_OPTIONAL_DEPENDENCY` / CLI error | Failed offline SHA-256/ledger/closure check (aborts before network), missing live package, invalid CLI arguments, or protected `--out` target. |
| `3` | `FAILED_PARITY` | One or more mandatory or numerical parity checks failed, went missing, or appeared unexpectedly. |
| `1` | `ERROR` | Hard live archive transport/parsing error or unresolved VizieR keys (`UNASSESSED` checks). |
| `4` | `DEGRADED_FALLBACK` | A live archive backend failed and a dated public snapshot/fixture substitute was used; never reported as `OK`. |

## Repository Contents

* `gaia_dr4_multisurvey_vet_kit.py`: Standalone pure-stdlib verification toolkit (`v1.2.9`, MIT license, `48/48` built-in self-tests).
* `reproduce_from_archives.py`: Fail-closed live public-archive cohort-to-table regenerator (`v1.2.9`, exact `167`-check mandatory inventory in `--profile full --traps all`, full uncapped request provenance).
* `VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json`: Public verified evidence tables (`v1.2.9`, `CC-BY-4.0`) with live 4-artifact SHA-256 stamps, 79-test multiplicity ledger with retrospective family metadata, and `claim_to_evidence_coverage_map`.
* `data/gaia_dr4_bit20_external_validation_v1.json`: Public Section 6.4 `Bit 20` validation bundle across all `657` released open NSS stars (`0` withheld targets; `CC-BY-4.0`).
* `data/esa_dr4_parquet_rowgroup_index_v1.json`: Public 657-star ESA Gaia DR4 `RvsEpochParametersSingle` HEALPix region and file-size manifest (`467` regions, `600` Parquet files; `CC-BY-4.0`).
* `data/ztf_dr24_exp320253966_selectors_v1.json`: Public NASA/IPAC ZTF DR24 OID and HATS Parquet selector manifest (`target + 18` peers; `CC-BY-4.0`).
* `fixtures/public_archive_examples_v1.json`: Verified real public-archive regression fixture (`CC-BY-4.0`).
* `tests/test_public_archive_regressions.py` & `tests/test_v129_archive_contract.py`: Pure-stdlib `unittest` regression and contract suite (`109/109` pure-stdlib regression, contract, and Gate G5 negative-control tests; `157/157` total with `--self-test`, passing in normal and `-O` modes).
* `figures/build_valency_paper1_figures.py`, `figures/valency_paper1_plot_aggregates_20261228.json`, and 4 clean 300-DPI PNG figures (`fig1_gaia_dr4_same_transit_prism_veto.png`, `fig2_tess_s110_s64_and_wings.png`, `fig3_gaia_dr4_nss_silent_zero_and_rvs_bit20.png`, `fig4_cross_survey_qlp_ztf_neowise_workflow.png`; zero PNG text/time/exif metadata chunks).
* `CITATION.cff` & `LICENSE`: Citation metadata (`v1.2.9`, `doi:10.83295/un4w-rhm8`) and MIT License.

## Reproducing the Figures

```bash
pip install matplotlib numpy
python figures/build_valency_paper1_figures.py
```

## Acknowledgments

This research was supported by a grant from Emergent Ventures at the Mercatus Center, George Mason University. The author thanks Tyler Cowen and the Emergent Ventures team for their support of independent research.

All underlying observations derive from public ESA *Gaia* DR4 (DPAC), NASA/MIT TESS (MAST), ZTF DR24 (Palomar/IRSA), AllWISE/NEOWISE, unWISE, GAMS DR4, LAMOST DR7, APOGEE DR17, GALAH DR3, RAVE DR6, and VizieR archives.

## Licenses

* **Code (`*.py`):** MIT License (see `LICENSE`).
* **Public Evidence Tables & Fixtures (`*.json`):** Creative Commons Attribution 4.0 International (`CC-BY-4.0`).
