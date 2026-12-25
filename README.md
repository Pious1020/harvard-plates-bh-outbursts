# Four Unreported Black-Hole Outbursts on Harvard Plates (DASCH DR7) and Recurrence-Rate Reanalysis

**Status:** unrefereed archival candidates and rate reanalysis (24 December 2026).

This archive packages the forced-photometry results, light-curve tables, control checks, Astra colour-corrected recurrence-rate and orbital-period reanalysis (`plates/astra/`), analysis scripts, and diagnostic figures for four historical black-hole X-ray transient outbursts found on 25,860 Harvard College Observatory plate images (DASCH DR7, 1890–1990) across 34 targets, with no prior report found.

## The Four Outbursts

| System | Position (J2000) | Discovered | Plate Outburst | Evidence |
|---|---|---|---|---|
| **QZ Vul** (`GS 2000+251`) | `300.706, +25.236` | 1988 | 8–13 Sep 1925 | 6 consecutive nights (5 blind + `mf9749` of 8 Sep measured afterwards at S/N `3.9`), `g ≈ 16.0–16.3`, stack S/N `12.6`; Astra equiv `B = 16.67` (5 plates, 29 comparison stars, `-0.36 to +0.16 mag`); `W = 12.73`, `0/1300` controls (`0/31,084` empty positions); window `p < 0.002`. **Caveat:** 1.13 mag brighter than adopted `B = 17.80` (`V = 16.4, E(B-V) = 1.40`) peak. |
| **MAXI J0637-430** | `99.099, -42.868` | 2019 | 11–14 Feb 1940 | 3 nights (`mf27329_0`, `mf27339_0`, `mf27345_0`), S/N `10.8, 11.1, 8.4`, `g ≈ 15.6–16.0`; Astra equiv `B = 16.37` (34 comparison stars, `-0.08 to +0.13 mag`); `W = 12.36`, `0/1440` controls (`0/31,564` empty positions); preceded by 15 blank plates over 100 d; window `p < 0.002`. |
| **GU Mus** (`GRS 1124-684`) | `171.611, -68.676` | 1991 | Mar–Apr 1923 | 8 plates over ~1 month, best S/N `7.8`; Astra equiv `B = 14.58` (40 comparison stars, `-0.15 to +0.13 mag`); `W = 13.34`, `1/816` controls; matched-plate difference `9.65` vs max `5.92` in `13,622` controls; window `p < 0.002`. **Note:** DASCH's own pipeline recorded 2 detections (`19` & `27 Apr 1923`, plates `b53572`, `b53658` — same plates, different software). |
| **MM Vel** (`GRS 1009-45`) | `153.401, -45.075` | 1993 | 29 May 1902 | Single plate `b29873_0`, S/N `26.8` (`26.75` at `1.97"` in Astra; `1.3–3.3"` depending on centring), `g ≈ 13.6–13.93`. **Weakest of the four:** single plate only; window permutation `p = 0.12` (next `0.24`). DASCH lists APASS entries at `1.0"` (0 det) and `3.9"` (1 det, `14.12`, same plate). |

Known historical outbursts recovered blind by the same pipeline include `A0620-00` (1917, `0.008 ± 0.001 mag/d` smooth decline), `V404 Cyg` (1938), `GRO J1655-40` (1945), `V4641 Sgr` (1901), `Cen X-4` (1979), and `XTE J1118+480` (1928).

## Astra Recurrence-Rate & Orbital-Period Reanalysis
Using nine well-covered binaries (`>= 10` effective yr in the original census, keeping `QZ Vul` and `MAXI J0637-430` outside the rate denominator to avoid selection bias) with local APASS `B`/`B-V` plate colour calibration:
- **Inclusive rate (`8` candidate episodes / `308.57` eff. yr):** `0.0259 yr^-1`, or **1 per `38.57 yr`** (exact Garwood 95%: `19.58–89.34 yr`; 68%: `25.88–58.85 yr`). Without colour correction: `356.54 yr` (`44.57 yr` — blue sensitivity removes `13.5%` of watched time).
- **Multiple-night only (`6 / 270.00 yr`):** **1 per `45.00 yr`** (95%: `20.67–122.62 yr`). Dropping `MM Vel` while keeping exposure (`7 / 308.57 yr`): `44.08 yr` (`21.39–109.64 yr`).
- **Period scaling (plates `8` + Swift/BAT `2` in `128.27` eff. yr):** `rate ∝ P^β` with **`β = +0.4897`** (exact conditional 95%: `-0.0099 to +0.9644`, two-sided `p = 0.0543`); long/short ratio `R = 3.4598` (`0.8205–16.6692`, `p = 0.0983`). The `√P` recurrence-time benchmark (`β = -0.5`) has upper-tail `p = 0.00786` (plates alone) and `0.000176` (joint), rising to **`0.1518`** when `V404 Cyg` and `GRO J1655-40` are both removed.

## Prior-Claim Checks (24 Dec 2026) & Caveats
- **NASA ADS full text (API token, 24 Dec 2026):** 0 hits for `QZ Vul + 1925`, `MAXI J0637-430 + 1940 + plate`, and `GU Mus + b53572/b53658/April 1923/Apr 1923`.
- **Grindlay, Miller & Gomez (2018, `2018AAS...23142306G`):** full ADS abstract mentions only `A0620-00`, `V404 Cyg`, and `V4641 Sgr` (northern hemisphere poster PDF not archived in ADS).
- **Schaefer (2025, `2025ApJ...988...35S`, `arXiv:2507.13515`):** full PDF searched — `1923` refers to a different binary, `1902` to `T Pyx`, `1940` to `Sco X-1`/`V4641 Sgr`, and `GU Mus` only to orbital `Ṗ` (1992–2013).
- **Skydex live `llms.txt` (2,382 entries, 24 Dec 2026):** 0 hits.
- **SIMBAD:** unavailable on 24 December 2026 (CDS outage; CfA mirror timed out).
- **DASCH ATLAS reference catalogue:** not checked.
- **AI note:** analysis, independent Astra reanalysis, and packaging were carried out with AI agents (Claude, Anthropic; Codex/Astra; Gemini, Google Antigravity) under the author's direction. Raw 28 GB plate cutouts are kept locally and omitted from this compact deposit.

## Reproducing Summary Checks
```sh
python3 skydex/reproduce.py
```
Uses only the Python standard library on the CSV tables in `data/` to verify the Garwood Poisson rates, exact conditional binomial ratio test (`R`), exact conditional multinomial slope test (`β`), `√P` upper-tail probabilities, and key event photometry.

## Contents
- `data/`: Astra CSV outputs (`inclusive_sample.csv`, `inclusive_rates.csv`, `inclusive_comparisons.csv`, `power_tests.csv`, `rates.csv`, `comparisons.csv`, `event_photometry.csv`, `events.csv`, `single_hits.csv`, `bat_*.csv`, `color_equations.csv`, `validation.csv`, etc.), `plates_RESULT.md`, and `astra_report.md`.
- `code/`: parent forced-photometry scripts and Astra reanalysis scripts (`verify.py`, `regenerate.sh`, etc.).
- `figures/`: `lightcurves.png`, `qz_stack.png`, `j0637.png`, `gumus_zoom.png`, `mmvel_zoom.png`.
- `skydex/`: Skydex submission draft (`harvard-plates-four-bh-outbursts.md`) and pure-stdlib verifier (`reproduce.py`).
