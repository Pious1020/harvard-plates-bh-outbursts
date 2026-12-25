# Four black-hole outbursts recorded on Harvard plates and never reported

Forced photometry at the positions of 34 black-hole X-ray transients on 25,860 Harvard plate images (DASCH DR7), 1890-1990. Code in `plates/src`.

## The four
| Black hole | Discovered | Outburst on the plates | Evidence |
|---|---|---|---|
| QZ Vul = GS 2000+251 | 1988 | 8-13 Sep 1925 | six consecutive nights, S/N 3.9 to 6.7 at g about 16.0-16.3 (five plates from the blind search; the sixth, mf9749 of 8 September, was below the depth cut and was measured afterwards, at 3.9); the nine plates of the preceding months stack to S/N 0.3 and nineteen plates of 1926 to -1.4; the six nights stack to 12.6 |
| MAXI J0637-430 | 2019 | 11-14 Feb 1940 | three nights at S/N 10.8, 11.1, 8.4, g about 15.6-16.0; fourteen earlier plates of 1939-40 and everything from Aug 1940 on are blank |
| GU Mus = GRS 1124-684 | 1991 | Mar-Apr 1923 | eight plates in one month run high, the best at S/N 7.8. DASCH's own pipeline also records detections on exactly two dates in the whole century, 19 and 27 April 1923. Those are two of the same plates (b53572, b53658), so this is different software on the same data, not a second observation |
| MM Vel = GRS 1009-45 | 1993 | 29 May 1902 | one plate, S/N 26.8, g = 13.6, star-shaped; the weakest of the four because the position is 1.3 to 3.3 arcsec from the black hole depending on the centring method |

## Why they were missed: only partly understood
DASCH measures positions listed in a reference catalogue, and a black hole in quiescence is far fainter than the APASS limit of about magnitude 17. For two of the four that is a sufficient explanation, for the other two it is not:
- **QZ Vul and MAXI J0637-430:** no APASS entry within 4 arcsec, so no APASS-based light curve exists at the position.
- **GU Mus:** it does have an entry, and DASCH's own light curve contains the April 1923 detections. The data were there to be read.
- **MM Vel:** entries at 1.0 arcsec (no detections) and at 3.9 arcsec (one detection, magnitude 14.12, on 29 May 1902, the same plate as mine).

DASCH's second reference catalogue, ATLAS, was not checked.

## Checks that each one survived
- Positions normally empty in other years, tested for an excess on every event night at least as large as the black hole's: QZ Vul 0 of 31,084; MAXI J0637 0 of 31,564.
- Difference against matched plates from other years (GU Mus): the black hole scores 9.65, the best of 13,622 other positions 5.92; without the discovery plate 8.47, still none above it.
- Plate centres move between the event nights, so a reflection ghost is excluded.
- No Gaia DR4 source brighter than G = 19 within 10 arcsec of either of the two cleanest positions.
- Known outbursts are recovered blind by the same pipeline: A0620-00 in 1917, V404 Cyg in 1938, GRO J1655-40 in 1945, V4641 Sgr in 1901, Cen X-4 in 1979, and XTE J1118+480 in 1928.
- Killed along the way: a V404 Cyg "1921 outburst" (plate defect), GU Mus 1897 (10.7 sigma off position), MM Vel 1963 (blend), XTE J1650-500 1932 (halo of a magnitude 8.8 star), GX 339-4 (a constant star 12 arcsec away).

## What it is worth
Known plate outbursts of black-hole transients were four systems (Grindlay 2014: GRO J1655-40 1945, V404 Cyg 1938, XTE J1118+480 1928, V4641 Sgr 1901). These are different systems, and none of them appears in that list.

**Eruption rate (recomputed by Astra, `plates/astra/report.md`; I reproduced its numbers from the published table):** one bright outburst per **38.6 years** per system, 95% interval 19.6 to 89.3, from 8 candidate outbursts in 308.57 effective source-years across nine well-covered systems. Requiring detections on two nights gives 45.0 years (20.7 to 122.6). This replaces my first figure of 33 years, which ignored that the plates are blue. QZ Vul and MAXI J0637-430 are outside this sample.

**Does the rate depend on orbital period?** Combining the plates with Swift/BAT gives rate proportional to P^0.49, interval -0.01 to 0.96, p = 0.054 against no dependence: suggestive only. A recurrence time that grows as the square root of the period is disfavoured (p = 0.00018), but that rests on two long-period systems, V404 Cyg and GRO J1655-40; without them p = 0.15.

Open: the 2018 conference abstract by Grindlay, Miller and Gomez (AAS 231, 423.06) covers the northern half of the sky and could not be read tonight; it might mention MM Vel, which is the weakest of the four anyway.

## Two more checks, done after the first write-up

**The variable-star index.** At each of the four positions the only catalogued variable within 30 arcsec is the black hole itself (AAVSO VSX, through the Harvard mirror). No nova, no other variable that could be mistaken for one. The catalogued outburst maxima are also a sanity check on brightness: MM Vel 13.8 against my 1902 measurement of 13.6-14.1, GU Mus 13.3 against 14.3-14.9 in 1923, MAXI J0637-430 14.9 against 15.6-16.0 in 1940, all consistent. QZ Vul is the exception: its catalogued maximum is 17.5 and the 1925 plates give 16.0-16.3, so the 1925 event would have been brighter than its 1988 discovery outburst. That is possible, outbursts differ, but it is the one number in the set that does not sit comfortably.

**A neutron-star comparison, and why it is harder than it looks.** The same pipeline was run on seven neutron-star transients. It recovers the known 1979 outburst of Cen X-4 (p < 0.001) and, as a control, detects the persistent symbiotic binary 3A 1954+319 on all 187 of its plates. It finds nothing for Aql X-1 in 841 plates deep enough by the catalogue peak magnitude, nothing for SAX J1808.4-3658 in 461.
The reason is a systematic that matters for the whole exercise: **the plates are blue, and the catalogue peak magnitudes are V or i'**. For a reddened source in the Galactic plane, B at outburst is one to two magnitudes fainter than V, so the number of plates genuinely deep enough is much smaller than the count suggests. Aql X-1 sits behind about 1.5 magnitudes of visual extinction; Cen X-4, which the pipeline does recover, sits behind almost none. The four discoveries are unaffected, since they are measurements rather than inferences, but a rate derived from watched time needs the real extinctions. Astra has since done that correction: it removes 13.5 per cent of the watched time (rate section above).

## Light curves, and why they look like black-hole novae

Forced photometry gives a magnitude on every plate in the window and a limit where there is no flux (`plates/src/lc2.py`, figure `plates/figures/lightcurves.png`).

| Event | detections | span | brightest | decline |
|---|---|---|---|---|
| A0620-00, 1917, known | 7 | 95 d | 11.67 | 0.008 +- 0.001 mag/day |
| GU Mus, Apr 1923 | 6 | 33 d | 13.94 | 0.017 +- 0.013 mag/day |
| QZ Vul, Sep 1925 | 5 | 4 d | 16.10 | unconstrained; the nearby plates are shallower than the detections |
| MAXI J0637-430, Feb 1940 | 3 | 3 d | 16.02 | preceded by 15 blank plates over 100 days, down to 16.5-17 |
| MM Vel, May 1902 | 1 | - | 13.93 | single plate |

The known 1917 outburst of A0620-00 comes back with the slow, smooth decline that a black-hole X-ray nova is supposed to have, 0.008 magnitudes a day over three months, which is the control this whole method needed. GU Mus in 1923 was detected over at least 33 days; its fitted decline is only 1.3 sigma from zero, so it says nothing about the decay. MAXI J0637-430 shows the other diagnostic, a clean rise out of a hundred days of blank plates. Three of the four are seen on several plates, which excludes a cosmic ray or a single-plate defect. MM Vel is not.

## One outburst each, and no more

Running the window search over the whole century for the four systems, with 600 scrambles each, gives exactly one significant window per system and nothing else above chance: QZ Vul 1925 (p < 0.002, next best p = 1.0), MAXI J0637-430 1940 (p < 0.002, next p = 1.0), GU Mus 1923 (p < 0.002, next p = 0.33), MM Vel 1902 (p = 0.12, next p = 0.24). MM Vel is therefore not significant by this test on its own; its case rests on one bright, star-shaped detection.
