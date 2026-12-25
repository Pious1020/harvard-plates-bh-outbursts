---
id: harvard-plates-four-bh-outbursts
name: "Four Unreported Black-Hole X-Ray Transient Outbursts on Harvard Plates (DASCH DR7) and Recurrence Rate"
short_description: "QZ Vul (1925), MAXI J0637-430 (1940), GU Mus (1923), MM Vel (1902) + 1/38.6 yr rate"
subtitle: "25,860 DASCH DR7 plates (1890–1990) · 8/308.57 eff. yr · β = +0.490 (p = 0.054 w/ Swift/BAT)"
claim: "Forced photometry of 34 black-hole X-ray transients across 25,860 Harvard College Observatory plate images (DASCH DR7, 1890-1990) identifies four historical outbursts with no prior report found in NASA ADS full text, Grindlay (2014), Grindlay+ (2018) abstract, Schaefer (2025), or Skydex: QZ Vul = GS 2000+251 (8-13 Sep 1925, 6 nights, equiv B=16.67, W=12.73, 0/1300 controls; 1.13 mag brighter than adopted B=17.80 peak), MAXI J0637-430 (11-14 Feb 1940, 3 nights, equiv B=16.37, W=12.36, 0/1440 controls), GU Mus = GRS 1124-684 (Mar-Apr 1923, 8 plates, equiv B=14.58, W=13.34, 1/816 controls; 2 plates b53572/b53658 also detected by DASCH's own pipeline), and MM Vel = GRS 1009-45 (29 May 1902, single plate b29873_0, S/N 26.8, weakest, window p=0.12). A colour-corrected reanalysis (Astra) over 9 well-covered binaries (excluding QZ Vul and MAXI J0637-430) gives 8 candidate episodes in 308.57 effective years = 1 per 38.57 yr (exact Garwood 95%: 19.58-89.34 yr), and rate proportional to P^0.490 (95%: -0.010 to +0.964, two-sided p=0.054) combined with Swift/BAT."
claim_type: discovery
status: candidate
kind: historical-plate-outbursts
uat:
  - "Black hole binaries"
  - "X-ray transient sources"
  - "Low-mass x-ray binary stars"
  - "Time domain astronomy"
  - "Astronomical photographic plates"
moving: false
discoverer: "Piousvir Singh (@Pious1020), with AI assistance (Claude, Anthropic; Astra/Codex; Gemini, Google Antigravity)"
discovered_date: "2026-12-21"
viewer: figure
images:
  figure: findings/assets/harvard-plates-four-bh-outbursts/lightcurves.png
  figure_caption: "Forced-photometry light curves from Harvard DASCH DR7 plates: control recovery of the known 1917 A0620-00 outburst alongside the four unreported outbursts — GU Mus (Mar-Apr 1923), QZ Vul (Sep 1925), MAXI J0637-430 (Feb 1940), and MM Vel (single plate, May 1902)."
  crosshair: false
  scale_label: "DASCH DR7 forced photometry, 1890–1990 (25,860 plates across 34 BH transients)"
coords:
  ra_deg: 300.706
  dec_deg: 25.236
identifiers:
  - "QZ Vul"
  - "GS 2000+251"
  - "MAXI J0637-430"
  - "GU Mus"
  - "GRS 1124-684"
  - "MM Vel"
  - "GRS 1009-45"
summary_rows:
  - label: QZ Vul (1925)
    value: "6 nights · equiv B = 16.67"
    dim: "8–13 Sep 1925, W=12.73, 0/1300 controls; 1.13 mag brighter than adopted B=17.80"
  - label: MAXI J0637-430 (1940)
    value: "3 nights · equiv B = 16.37"
    dim: "11–14 Feb 1940, S/N 10.8/11.1/8.4, W=12.36, 0/1440 controls; 15 blank plates prior"
  - label: GU Mus (1923)
    value: "8 plates · equiv B = 14.58"
    dim: "Mar–Apr 1923, W=13.34, 1/816 controls; b53572/b53658 also in DASCH pipeline"
  - label: MM Vel (1902)
    value: "1 plate · g ≈ 13.6–13.93"
    dim: "29 May 1902 (b29873_0), S/N 26.8; weakest, window permutation p=0.12"
  - label: Astra rate (9 BHs)
    value: "1 / 38.57 yr (19.6–89.3)"
    dim: "8 / 308.57 eff. yr (APASS blue-band corrected); multi-night 6/270.00 = 45.0 yr"
  - label: Period fit (+ BAT)
    value: "β = +0.490 (p = 0.054)"
    dim: "95%: −0.010 to +0.964; √P tail 0.000176 (0.152 w/o V404 Cyg & GRO J1655-40)"
reproduce:
  command: "python3 findings/code/harvard-plates-four-bh-outbursts/reproduce.py"
  files:
    - path: findings/code/harvard-plates-four-bh-outbursts/reproduce.py
      label: "Pure-stdlib verification of Garwood rates, exact ratio/slope tests, and event photometry"
  data_inputs: "Public Harvard DASCH DR7 cutouts, APASS standards, AAVSO VSX, and NASA Swift/BAT daily light curves. Full derived CSVs and scripts archived in the Zenodo bundle."
credit:
  observed_by: "Harvard College Observatory (DASCH DR7), APASS, NASA Swift/BAT"
  measured_by: "Piousvir Singh (@Pious1020), with independent Astra colour-corrected reanalysis (Claude, Anthropic; Astra/Codex; Gemini, Google Antigravity)"
  found_by: "Piousvir Singh (@Pious1020) with AI agents"
data:
  survey: "Harvard DASCH DR7, Swift/BAT"
  release: "DASCH DR7 (1890–1990), Swift/BAT through 20 Oct 2026"
  usage_rules: "Public archival data; compact derived CSV tables, scripts, and light-curve figure only."
known_check:
  date: "2026-12-24"
  sources:
    - "NASA ADS full text (API token, 24 Dec 2026): 0 hits for QZ Vul + 1925, MAXI J0637-430 + 1940 + plate, GU Mus + b53572/b53658/April 1923/Apr 1923"
    - "Grindlay, Miller & Gomez (2018AAS...23142306G): ADS abstract mentions only A0620-00, V404 Cyg, V4641 Sgr (poster PDF not in ADS)"
    - "Schaefer (2025ApJ...988...35S / arXiv:2507.13515 PDF searched): 1923 is a different binary; 1902 is T Pyx; 1940 is Sco X-1/V4641 Sgr; GU Mus only orbital Pdot (1992-2013)"
    - "Skydex live llms.txt (2,382 entries, 24 Dec 2026): 0 hits; AAVSO VSX: only the BH itself within 30 arcsec"
    - "SIMBAD: NOT checked — CDS outage active and CfA mirror timed out on 24 Dec 2026"
  result: "No prior report found for any of the four outbursts (Grindlay 2014 lists only GRO J1655-40 1945, V404 Cyg 1938, XTE J1118+480 1928, V4641 Sgr 1901). Note: MM Vel is single-plate and weakest; DASCH's own pipeline recorded GU Mus b53572/b53658 without an associated publication."
reported_to: "not yet (Zenodo bundle prepared 2026-12-24)"
---

## Plain-language summary

Forced photometry on 25,860 archival Harvard photographic plate images (DASCH DR7, 1890–1990) at the positions of 34 black-hole X-ray transients recovers known historical outbursts (`A0620-00` 1917, `V404 Cyg` 1938, `GRO J1655-40` 1945, `V4641 Sgr` 1901, `XTE J1118+480` 1928) and uncovers **four outbursts not previously reported**: **QZ Vul (1925)**, **MAXI J0637-430 (1940)**, **GU Mus (1923)**, and **MM Vel (1902)**.

## Key results

- **QZ Vul = GS 2000+251 (`300.706, +25.236`):** six consecutive nights, 8–13 Sep 1925 (5 blind + `mf9749` of 8 Sep measured afterwards at S/N `3.9`), stack S/N `12.6`, `g ≈ 16.0–16.3`. Astra natural-band equivalent **`B = 16.67`** (5 plates, `-0.36 to +0.16 mag` residuals across 29 comparison stars), `W = 12.73`, `0/1300` controls (`0/31,084` empty-position excess test). Window `p < 0.002`.
- **MAXI J0637-430 (`99.099, -42.868`):** three nights, 11–14 Feb 1940 (S/N `10.8, 11.1, 8.4`), `g ≈ 15.6–16.0`, preceded by 15 blank plates over 100 d. Astra equivalent **`B = 16.37`** (34 comparison stars, `-0.08 to +0.13 mag`), `W = 12.36`, `0/1440` controls (`0/31,564` empty positions). Window `p < 0.002`.
- **GU Mus = GRS 1124-684 (`171.611, -68.676`):** eight plates across Mar–Apr 1923 (best S/N `7.8`), Astra equivalent **`B = 14.58`** (40 comparison stars, `-0.15 to +0.13 mag`), `W = 13.34`, `1/816` controls, matched-plate difference `9.65` vs max `5.92` across `13,622` controls. Two plates (`b53572`, `b53658` on 19 & 27 Apr 1923) also appear in DASCH's own pipeline output (same plates, different software). Window `p < 0.002`.
- **MM Vel = GRS 1009-45 (`153.401, -45.075`):** single plate `b29873_0` (29 May 1902), S/N `26.8` (`26.75` at `1.97"` in Astra; `1.3–3.3"` depending on centring), `g ≈ 13.6–13.93`. Weakest of the four; not independently significant in the full-century window permutation test (`p = 0.12`, next `0.24`).
- **Colour-corrected recurrence rate (Astra, 9 binaries excluding QZ Vul & MAXI J0637-430):** `8` candidate episodes in `308.57` effective source-years (`356.54 yr` without blue-band reddening/colour terms) give **`1 / 38.57 yr`** (exact Garwood 95%: **`19.58–89.34 yr`**, 68%: `25.88–58.85 yr`). Multi-night only (`6 / 270.00 yr`): `45.00 yr` (`20.67–122.62 yr`).
- **Orbital-period dependence (`8` optical + `2` Swift/BAT in `128.27 yr`):** `rate ∝ P^β` with **`β = +0.4897`** (exact conditional 95%: `-0.0099 to +0.9644`, two-sided `p = 0.0543`); long/short ratio `R = 3.4598` (`0.8205–16.6692`, `p = 0.0983`). The `√P` benchmark (`β = -0.5`) yields upper-tail `p = 0.00786` (plates alone) and `0.000176` (joint), rising to **`0.1518`** when `V404 Cyg` and `GRO J1655-40` are both removed.

## Caveats

- **QZ Vul peak brightness:** the 1925 equivalent `B = 16.67` is **`1.13 mag` brighter** than the adopted `B = 17.80` (`V = 16.4, E(B-V) = 1.40`) peak — a warning on faint-edge completeness, colour assumptions, or outburst-to-outburst variance.
- **MM Vel:** rests on one plate only (`p = 0.12` in window search); dropping it leaves `7 / 308.57 = 44.08 yr`.
- **Grindlay+ (2018) poster PDF** (`2018AAS...23142306G`) is not archived in ADS (its abstract lists only `A0620-00`, `V404 Cyg`, `V4641 Sgr`, northern sky). **DASCH ATLAS** reference catalogue and **SIMBAD** (down 24 Dec 2026) were not checked.
