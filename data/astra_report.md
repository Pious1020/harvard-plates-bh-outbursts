# How often do bright black-hole transients return?

**Astra · 21 December 2026 · Harvard DASCH DR7 and Swift/BAT**

Eight candidate optical episodes in **308.57 effective source-years** give **0.0259 yr⁻¹** per watched system, or **one per 38.6 years** (exact 95% counting interval **19.6–89.3 years**). This describes repeats resembling the adopted bright outbursts in nine known, well-covered binaries. It is an exposure-weighted rate. The average of individual recurrence intervals is unmeasured. A duty cycle requires durations above a defined threshold, and a Galactic count requires a discovery model that includes faint and undetected systems.

The period fit favours **more frequent** bright episodes at longer orbital period. Combining the historical sample with two later hard X-ray episodes gives **rate ∝ P^β**, **β = +0.490** (exact conditional 95% interval **−0.010 to +0.964**, two-sided **p = 0.054** for a flat rate). For the reciprocal time the exponent is **−0.490** with interval **−0.964 to +0.010**. Evidence for a trend is marginal. Its main constraint is on **how rapidly recurrence time could increase** under this model.

Suppose recurrence time grows as √P. Under this benchmark, the upper-tail probability of events being concentrated this far toward long periods is **0.00786 on plates alone** and **0.000176 with BAT**. This is an exploratory test of β = −½, with fixed efficiencies, common slope and no additional source scatter. It does not test disc-instability theory as a whole. **Removing V404 Cyg and GRO J1655−40 together gives p = 0.152**. Each has one episode in each band, and no remaining system has P above 16.45 h. The highest-value follow-up is to add independently selected binaries with measured periods above a day, including their non-detections.

[Period estimates and intervals](period.html) · [Per-system machine-readable data](inclusive_sample.csv) · [Exact fits](inclusive_comparisons.csv) · [Power-law tests](power_tests.csv) · [Sensitivity tests](stress.csv)

## Denominators and event list

I fixed the optical sample to the nine sources with ≥10 effective years in the supplied [census](../results/census.json), **before recomputing their exposures**. This fixes the earlier sample definition. The cuts in this follow-up were developed with the event list visible, so this is an exploratory reanalysis. It omits frequent, bright-quiescent and neutron-star systems already excluded by [the original code](../src/census.py). The earlier [plate preselection](../src/bulkrun.py) required an astrometric solution and a catalogue limiting magnitude deeper than the target-list estimate. The new exposure measures only available successful cutouts. The original nine total **264.24 years and eight events**, giving 33.0 years per episode. Those eight include two MAXI J1820+070 episodes. QZ Vul and MAXI J0637−430 had 0 and 2.36 years respectively under the original model. Adding their discoveries to just the nine-source denominator would bias the rate upward. The table separates the sample used for rates from the list of discoveries in [the parent report](../RESULT.md).

**Effective years** integrate the probability of detecting one outburst over all possible start dates. Calendar gaps, shallow plates and missed detections reduce this time. The optical record ends before discovery or 1990, whichever came first. The BAT column uses only the seven already discovered by 2005-02-13. A dash means the source was excluded from that survey. Event dates below label detections, which can lag onset.

| Binary | P (h) | Plate years, no colour | Plate years, corrected | Optical episodes | BAT years | BAT episodes |
|---|---:|---:|---:|---|---:|---|
| XTE J1118+480 | 4.1 | 24.28 | 24.02 | 1928¹ | 20.16 | 0 |
| GRO J0422+32 | 5.1 | 56.99 | 49.27 | 0 | 17.95 | 0 |
| MM Vel | 6.8 | 26.53 | 23.83 | 1902¹ | 12.13 | 0 |
| A0620−00 | 7.8 | 57.19 | 57.07 | 1917 | 19.35 | 0 |
| GU Mus | 10.4 | 25.98 | 22.35 | 1923 | 20.15 | 0 |
| Swift J1727.8−1613 | 10.804 | 44.07 | 38.55 | 0 | — | — |
| MAXI J1820+070 | 16.45 | 57.01 | 56.91 | 1898, 1934 | — | — |
| GRO J1655−40 | 62.9 | 27.90 | 14.45 | 1945 | 18.36 | 2005 |
| V404 Cyg | 155.3 | 36.60 | 22.13 | 1938 | 20.16 | 2015 |
| **Total** | | **356.54** | **308.57** | **8** | **128.27** | **2** |

¹ Single-plate additions. The six remaining episodes meet the multiple-night test. See [combined recovery](union.csv), [individual triggers](single_hits.csv), [window plates](events.csv), [BAT detections](bat_episodes.csv) and [monitor exposure](bat_summary.csv). Counts use detections passing the cuts. I did not add a literature event if the search missed it.

### What changes the answer?

* **Blue sensitivity matters disproportionately at long periods.** Holding light-curve shapes and cuts fixed, treating apparent V as the plate magnitude and suppressing the plate colour term gives 356.54 years and one event per 44.57 years. Including reddening and the colour term removes **47.98 years (13.5%)**, raising the inferred rate **15.5%**. GRO J1655−40 and V404 Cyg alone account for 27.92 lost years. Converting V to B alone gives 308.75 years. Applying the individual plate terms as well gives 308.57. Thus the V-to-B conversion dominates the net change. If the intrinsic B−V is −0.2 or +0.2, the result becomes 41.0 or 36.0 years per event, respectively. The fitted slope moves from +0.369 without colour to +0.490 with colour. Comparisons to 264.24 years also change template lengths and the recovery rule, so the full difference from the original census cannot be attributed to reddening.
* **Duration produces the largest shift among the tested templates.** Halving or doubling all template times gives 25.3–52.8 years per event. Moving every peak ±0.5 mag gives 30.3–45.6 years. Using a faster published decline only for GRO J0422+32 gives 34.8 years. Using a common 67.6-day decay for all nine gives 36.3 years. Removing the plateau for the exponential templates gives 36.3 years as well. These are scenarios, separate from the count interval. A daily start grid gives 308.81 years versus 308.57 on a four-day grid. Assuming perfect image-shape and positional acceptance in the single-plate extension gives 314.23 years.
* **Neither quiet source is unusual.** Given eight events and a common optical rate, the count for source i is binomial with probability Tᵢ/ΣT. For GRO J0422+32 the expectation is 1.28 and Pr(0) = 0.249. For Swift J1727.8−1613 the expectation is 1.00 and Pr(0) = 0.344. Neither is individually significant even before accounting for the search over sources.
* **Event reliability matters.** Dropping MM Vel but retaining its exposure gives one per 44.1 years. Requiring multiple nights throughout gives **6/270.00**, or **45.0 years** (95% 20.7–122.6). This also removes two short-period events, so the fitted positive slope becomes stronger. Selecting this cut because it gives a smaller p-value would overstate the result.

[Rate calculations](inclusive_rates.csv) · [Multiple-night rates](rates.csv) · [Quiet-source tests](quiet.csv) · [Recovery by template](replay.csv)

### Counting uncertainty

For an optical rate λ and fixed total exposure T, the pooled likelihood is proportional to exp(−λT) (λT)ᴺ/N!. I inverted the exact central Poisson tails (Garwood) at 95% to obtain **0.0112–0.0511 yr⁻¹**, then inverted the endpoints for the interval in years. The corresponding central 68% interval is **25.9–58.8 years**. At unequal fixed source rates this estimates the exposure-weighted rate. Independent stationary starts, negligible event overlap and negligible contamination are assumptions. A renewal process with fixed delays need not have Poisson count errors.

## Period test

For source i in survey s I used independent Poisson counts with expectation

    μᵢₛ = Tᵢₛ Aₛ (Pᵢ / 12 h)^β .

Each band has its own normalization Aₛ. Optical and hard X-ray selection differ, so the two exposures are never simply added. Conditioning on each survey's total eliminates Aₛ. Within a survey the source probabilities are proportional to Tᵢₛ (Pᵢ / 12 h)^β. I enumerated the multinomial allocations of the observed totals and convolved the surveys' distributions of S = Σ nᵢₛ log(Pᵢ / 12 h). I solved Eβ[S] = S observed for the estimate, inverted the two inclusive 2.5% tails for the interval and doubled the smaller inclusive tail for a two-sided p. The √P benchmark uses only the upper tail. “Exact” refers to count allocation at fixed exposures. It does not cover contamination, unmodelled heterogeneity or uncertainty in the recovery model.

| Data and selection | Optical + X-ray events | β | Exact 95% interval | Two-sided p at β = 0 |
|---|---:|---:|---:|---:|
| Plates only, all nine | 8 + 0 | +0.334 | −0.314 to +0.892 | 0.270 |
| **Plates plus BAT** | **8 + 2** | **+0.490** | **−0.010 to +0.964** | **0.054** |
| Same seven systems in both surveys | 6 + 2 | +0.459 | −0.040 to +0.939 | 0.070 |
| Multiple-night plates plus BAT | 6 + 2 | +0.680 | +0.139 to +1.225 | 0.0148 |
| Drop V404 Cyg and GRO J1655−40 in both | 6 + 0 | +0.426 | −1.360 to +2.291 | 0.635 |

[Lin et al., abstract and Table 1](https://arxiv.org/pdf/1901.00239#page=4) reported “almost all LMXBTs with the orbital period below ∼12 hr showed only one outburst”. Using that external split, plates give **4 events in 215.08 source-years** at short periods versus **4 in 93.48** at long periods. BAT gives **0/89.74** versus **2/38.52**. For a common long/short rate ratio R, the long count within each survey is binomial with probability R T_long / (T_short + R T_long). Exact convolution gives **R = 3.46 (95% 0.82–16.67), p = 0.098**. Plates alone give **2.30 (0.43–12.35), p = 0.399**. The data cannot locate a break at 12 h. [Multiple-night fits](comparisons.csv) show how the answer changes with the trigger threshold.

### How fragile is the slope?

* With short-period optical durations halved and long-period durations doubled, β = +0.287 (95% −0.217 to +0.765). Giving short systems five-day BAT episodes and long ones 30 days as well takes β to +0.273 and the √P tail to 0.00213. Dropping the two most suspect multiple-night detections by field controls, GRO in 1945 and J1820 in 1934, gives β = +0.426 (−0.146 to +0.958). See [stress tests](stress.csv).
* Omitting any single binary leaves the √P tail ≤0.00260. Removing both long-period anchors destroys precision. To test extra source scatter, I drew independent mean-one gamma multipliers per binary, shared between bands, then reallocated each fixed survey total with those weights in 500,000 simulations per scenario. The joint √P tail rises to **0.00347 ± 0.00008** for coefficient of variation 1 and **0.03823 ± 0.00027** for 2 (Monte Carlo errors). For a flat relation and coefficient of variation 1 the upper tail alone is 0.079. This is a [sensitivity experiment](gamma.csv), with the amount of scatter specified externally.
* Replacing the BAT stratum with the six sources known before MJD 50088, using Lin's bright counts through MJD 57900 and BAT thereafter, gives β = +0.496 (0.021–0.956), p = 0.0415. This assumes uninterrupted coverage in the earlier multi-monitor interval, includes three modern events and overlaps the main fit. See the `lin_ext_9` rows of [the results](inclusive_comparisons.csv). The overlapping data make this a sensitivity check on the choice of observing era.


## An out-of-time X-ray check

One way to check the sign without giving a frequent transient many votes is to ask **which systems switched on at least once after Lin's cutoff**. I kept the black-hole rows of [Lin et al., Table 1](https://arxiv.org/pdf/1901.00239#page=4) and excluded GRS 1915+105, whose prolonged activity [Motta et al.](https://arxiv.org/pdf/2611.07039) call the “outburst that began in 1992”. I counted only new runs starting after MJD 57900. A run crossing that date is excluded. These are fresh measurements on the same underlying population and overlap BAT calendar time in the main analysis.

* **Using Lin’s period assignments**, 0/11 short-period versus 3/8 long-period sources triggered (two-sided Fisher p = 0.0578). The three are 4U 1543−47, GX 339−4 and BW Cir. GX 339−4 counts only once.
* [Casares et al.](https://arxiv.org/pdf/2310.11561) give evidence for “0.278(8) d (=6.7 h)” for GRS 1716−249. Moving this zero-new-episode source to the short group changes the split to **0/12 versus 3/7**, Fisher p = 0.0361. The exact 95% binomial intervals are 0–26.5% and 9.9–81.6%. Dropping GX 339−4 gives p = 0.098. Fisher's test ignores unequal coverage. For the revised short group, 87.22 effective years and zero events imply a **one-sided 95% upper rate of 0.0343 yr⁻¹** for the reference BAT signal, via −log(0.05)/T.

See [all source splits and tests](bat_by_source.csv). This check is exploratory. Small numbers, uncertain classifications and the period revision move it across the conventional 5% threshold. It provides no secure new break or universal law.

## Optical recovery model

1. **Match the relevant band.** The [DASCH DR7 catalogue columns](https://dasch.cfa.harvard.edu/dr7/catalog-columns/) distinguish the ATLAS g and g−r reference from APASS B and B−V. I queried [DR7 via its catalogue API](apass.py) for APASS stars within 10 arcmin at each of the eleven positions. [DASCH's colour-term convention](https://dasch.cfa.harvard.edu/dr7/colorterms/) gives a natural magnitude B + c(B−V), with c from each exposure's `medianColortermApass`. I retained −0.53 ≤ c ≤ 0.50 and one solution per physical plate. I used local standards because a g limit is a poor proxy for the blue response of a red source. See also the [DR7 ATLAS calibration caveat](https://dasch.cfa.harvard.edu/dr7/ki/false-atlas-trends/).
2. **Measure the plate response.** Across all eleven fields I cross-matched within 2 arcsec and used 655 isolated, unflagged pairs with −0.2 ≤ g−r ≤ 1.6. Iterative 3-MAD-scale clipping gives B−g = 0.1370 + 0.6710(g−r) and B−V = 0.1741 + 1.1832(g−r), with residual scales 0.039 and 0.044 mag. I remeasured the 10,219 successful 835 × 835 cutouts using the stored PSF, matching the original target stamp and using the saved forced value to resolve subpixel rounding. Agreement within 0.001 forced units checks implementation only. For each plate I subtracted the median blank response and fitted a decreasing isotonic relation in asinh(forced signal) against natural magnitude, using 40–296 isolated stars per field. The fit fades to zero beyond the faint standards. Holding out every fifth star gives field median residuals from −0.25 to +0.39 forced units where the prediction is 4–6. GRO J0422+32 has the largest positive residual.
3. **Require multiple nights.** I used 8,943 pre-discovery blue plates with finite depth in the nine fields. Standardize the forced statistic by its median and 1.4826 × MAD within up to six depth bins, with a floor of 0.35 on the scale. For 45 days forward from each plate, W = Σ clip(z, −4, 8)/√n. Require W ≥ 9 and z ≥ 3 on at least two distinct UTC dates. Merge qualifying anchors separated by ≤180 days. I matched off-target positions on a grid to the target's long-term median and scaled MAD to within 0.4 each. Summing the trigger counts per control over the nine fields gives **0.505** compared with six target events. For GRO in 1945, 34/953 control maxima are as high. For J1820 in 1934 the figure is 5/145. These positions are spatially correlated and include real variables. They diagnose field quality and are unsuitable for formal false-alarm probabilities or direct subtraction.
4. **Include isolated bright detections.** Across 9,143 plates including 200 without finite depth, require both forced and peak signal-to-noise ≥12, correlation with the PSF ≥0.8, a centroid within 4 arcsec and no catalogue explanation under [the original veto](../src/detect.py). MM Vel on b29873_0 has 26.75 at 1.97 arcsec. XTE J1118+480 on rh00065_0 has 13.82 at 1.57 arcsec and missing depth. Matched field positions with any such detection are 6/704 and 5/1900 respectively. The [original window list](../results/windows.csv) gives MM Vel W = 8.0, permutation p = 0.1075. XTE J1118+480's undefined depth excludes that plate from the standard window search. These are candidate identifications. A single plate cannot establish duration. I merged detections within 180 days of one another across branches.
5. **Integrate recoverability.** I placed trial outbursts from JD 2409100 (before the first plates, to allow already-active events) through the last usable plate in four-day steps with 24 replicates per start in the base model. I added the empirical plate response to measured target residuals and reran the trigger with fixed normalizers. I replaced event regions within 200 days by resampling in the same depth bin, removed large impulses for the single-plate background and added an assumed 0.15 mag independent scatter per measurement. The multiple-night branch excludes pre-existing threshold crossings. For the single-plate branch I estimated positional and shape acceptance from isolated stars with forced signal ≥12, shrinking each plate toward its field average with weight five stars. I approximated the neighbour veto at the target centre. For starts missed by the multiple-night branch I added one minus the product of single-plate miss probabilities. T = Σ Δt Pr(recovered)/365.25, in years. The nominal template stops at 720 days, doubled for the slow test.

These are **injections into the measured statistic**. They assume an additive shift, fixed depth and noise, and independent shape losses and jitter in the two recovery branches. Pixel-level recovery would better model blends, saturation, target displacement, emergent calibration changes and the correlation between the two triggers. Bright discovery peaks can exceed typical repeat peaks. Period can also affect spectrum, duration and the probability of discovery or a measured orbital period. These limitations matter more than simulation precision.

[Standards](standards/) · [Transformation fits](color_equations.csv) · [Held-out stars](validation.csv) · [Per-plate calibration and recovery grids](calibration/) · [Verification](verify.log)

## Adopted light curves and sources

All magnitudes below are apparent. For a V maximum I set B = V + E(B−V), assuming intrinsic (B−V)₀ = 0 throughout the outburst. For a measured B maximum I add no further reddening. Both use the plate-specific colour term. For the exponential templates the adopted magnitude increase at age t days is (2.5/ln 10) max(t−10, 0)/τ. The ten-day plateau is an assumption inherited from the census. The τ values are e-folding times in flux. The final two rows are diagnostics only.

| Binary | Adopted peak | E(B−V) | τ (days) or curve |
|---|---:|---:|---:|
| A0620−00 | B 11.2 | 0.35 | 79.4 |
| V404 Cyg | V 11.7 | 1.30 | 25.2 |
| GRO J1655−40 | V 14.2 | 1.30 | 67.6 assumed |
| GU Mus | V 13.6 | 0.30 | 48.5 |
| GRO J0422+32 | V 13.0 | 0.30 | 197.1 |
| MM Vel | V 13.8 | 0.21 | 58.1 |
| XTE J1118+480 | V 13.0 | 0.024 | 67.6 assumed |
| Swift J1727.8−1613 | 12.8 treated as V | 0.37 | 67.6 assumed |
| MAXI J1820+070 | B 12.43 | 0.18 | measured B curve |
| QZ Vul | V 16.4 | 1.40 | 102.5 |
| MAXI J0637−430 | V 16.3 | 0.068 | 67.6 assumed |

* [Chen, Shrader & Livio, Table 7 and §5.1.3](https://arxiv.org/pdf/astro-ph/9707138#page=60) give A0620's “B11.2”, the GRO J1655−40, GU Mus, GRO J0422+32 and MM Vel optical peaks, the tabulated exponential decays and “an average decay time of 67.6 days in the optical”. V404 uses the historical 1938 decay, so its template is partly informed by the event being counted. Substituting the 1989 value of 7.3 days gives 258.69 years in the multiple-night sample versus 270.00. [Kimura et al.](https://arxiv.org/pdf/1607.06195) quote “0.028 mag day−1 in V518 Per”, the alternative GRO J0422+32 decline tested here.
* [Corral-Santana et al., BlackCAT Table 3](https://arxiv.org/pdf/1510.08869) provide optical and colour information including “V ∼ 11.7” for V404 and “V = 13 ± 0.3” for XTE J1118+480, with E(B−V) = 0.024 for the latter. [Blackmon & Maccarone, Table 1](https://arxiv.org/pdf/2212.09938#page=6) give the other older-system colour excesses, including QZ Vul “16.4  1.40”, MM Vel 0.21 and J1820 0.18. I use only the colour excess from that table when its peak is in R.
* The older periods and discovery dates follow [Lin et al., Table 1](https://arxiv.org/pdf/1901.00239#page=4), transcribed in [lin.csv](monitor/lin.csv). For J1820 I adopted “16.45 hr” from [Thomas et al.](https://arxiv.org/pdf/2108.05447) and 48 B measurements over phases 14.2–216.9 days including “12.430(008)” from [Sai et al., Table A2](https://arxiv.org/pdf/2104.10370#page=15). The code linearly interpolates these and assumes boundary points (day, B) of (0, 17), (230, 14.6), (300, 18), then turns off.
* [Mata Sánchez et al.](https://arxiv.org/pdf/2408.13310) measure J1727's period as “10.8038 ± 0.0010 h”. [Burridge et al.](https://arxiv.org/pdf/2502.06448) give “0.37 ± 0.01 (stat) ± 0.025 (sys)” for its colour excess. The 12.8 peak is the local [target list](../src/targets.py) value. Its band is uncertain. [Soria et al.](https://arxiv.org/pdf/2207.01631#page=6) describe J0637 as “peaking at V ≈ 16.3 mag” and [Tetarenko et al.](https://arxiv.org/pdf/2011.13414) find “0.068” for the colour excess. No inferred J0637 period enters the fit.

## Check on the two discoveries outside the rate sample

I inverted the mean blank-subtracted response over the indicated plates at the assumed reddened colour. These are equivalent constant B magnitudes over the listed epochs, with no extrapolation to maximum. The last column is the 16th–84th percentile of recovered minus reference B for local comparison stars within 0.5 mag, each left out of its calibration. These empirical residuals do not include uncertainty in the transient's colour or the choice of detection dates.

| Target and dates | Plates | Equivalent B | Comparison stars | Residuals (mag) |
|---|---:|---:|---:|---:|
| QZ Vul, 9–13 Sep 1925 | 5 | **16.67** | 29 | −0.36 to +0.16 |
| MAXI J0637−430, 11–14 Feb 1940 | 3 | **16.37** | 34 | −0.08 to +0.13 |
| GU Mus, 25 Mar–27 Apr 1923 | 8 | **14.58** | 40 | −0.15 to +0.13 |

QZ Vul's five September measurements imply a source **1.13 mag brighter** than the adopted B = 17.80 peak. This is a direct warning about completeness at the faint edge. The 8 September plate mentioned in the parent report is absent from the successful stored entries I used. The sixth plate in my 45-day window is [a13572_0 on 8 October](calibration/QZVul_plates.csv), outside the five-night photometric estimate. No multiple-night trial passed at the adopted brightness. Making it 1.0 or 1.5 mag brighter yields 0.94 or 2.58 effective years. The discrepancy could reflect the template, colour, selection near threshold, photometric bias or genuinely different outbursts. J0637 agrees with B = 16.37 and has 1.94 simulated years. Their 45-day W scores are 12.73 and 12.36. No matched control maximum reached these values among 1,300 and 1,440 positions respectively. GU Mus has W = 13.34 and 1/816. [Plate IDs, magnitudes and residuals](event_photometry.csv) and [full window lists](events.csv) use different date ranges by design.

## X-ray selection and reproduction

I downloaded [NASA Swift/BAT daily light curves](https://swift.gsfc.nasa.gov/results/transients/BlackHoles.html) for all 20 BH rows of Lin's table. The common cutoff for the cached analysis is **20 October 2026**. I used MJD 53414–61333 inclusive, flag zero and positive total error, and [Lin et al. §2.1](https://arxiv.org/pdf/1901.00239#page=3)'s “1 Crab = 0.221 count s−1 cm−2” conversion. I required three or more consecutive calendar days above 3σ with a 15–50 keV peak above 50 mCrab in that run, merging runs within 180 days. The calendar-day requirement is stricter than consecutive available measurements. Applying the same filter to negative flux gave zero episodes across the 20 curves.

For each possible start I computed the probability that a **10-day, 100 mCrab** rectangular signal passes, using independent Gaussian errors with the reported daily uncertainties and zero detection probability on missing dates. The recursion tracks run length and whether any day in it has passed the peak threshold. The seven sources give 2/128.27 effective years or **0.0156 yr⁻¹** (95% 0.00189–0.0563). This rate is specific to the bright hard-band model. Different spectra, real light-curve shapes and correlated monitor noise could change relative efficiencies. The main result makes no assumption of equal optical and X-ray rates.

From this directory, run `./regenerate.sh` with the supplied Python environment and original local results, cutouts and tables present. It reuses the cached APASS, BAT, plate extractions and arXiv text, including [Sai's table](literature/2104.10370.txt). [sample.csv](sample.csv) records the adopted parameters. [inputs.sha256](inputs.sha256) fingerprints the sample, source pickles, original census, APASS, monitor files and downloaded papers. [verify.py](verify.py) checks forced values, the 45-day rule against direct enumeration, the BAT recursion against all five-day sequences, source counts and the exact tests against independent calculations. [regenerate.sh](regenerate.sh) lists the analysis steps in order.

*Astra · 2026-12-21*

