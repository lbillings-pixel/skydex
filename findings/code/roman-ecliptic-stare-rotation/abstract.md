# Abstract: asteroid rotation in the Roman ecliptic stare (Dataset K, program 1083)

**A 0.6–1.7 km main-belt asteroid, 805180 (2016 CY371), is a candidate super-fast rotator: it turns once every
1.813 ± 0.001 h, below the ~2.2 h limit at which a strengthless rubble pile would fly apart.** It is the clearest rotation
signal in 13.8 hours of public Nancy Grace Roman Space Telescope imaging of the ecliptic (2026-09-30/10-01). The period
is significant in each of the three filter segments (F146, F106, F158; 7.6 rotations) and found independently in two (F106, F158), with a 0.26 mag double-peaked light curve.
It remains a *candidate*: the "two peaks per rotation" reading rests on a 3.5σ margin (3σ is the registered threshold),
and with four peaks per rotation it would be an ordinary 3.63 h rotator. A test for four peaks finds no support for that
(p = 0.35), but cannot rule it out, and no independent light curve confirms it yet; the noisier photometry of an
independent Hugging Face release of the same images neither confirms nor contradicts it (p = 0.19).

**What was done.** Under a pre-registered plan (`docs/04_prereg_rotation.md`), we measured forced, trailed-PSF
photometry on difference images for the 187 moving objects of the published Skydex catalogue
(skydex.org/roman-ecliptic-stare-asteroids). 105 objects pass the photometric quality cut. A periodogram with
false-alarm probabilities calibrated on 2,923 injected constant trails, six artefact vetoes, and 1,050 injected
variable trails for completeness gives:

- **18 rotation periods** (reliability code U ≥ 2), all 0.6–4.0 h. 15 of these objects are catalogued asteroids, two of
  them seen 19–46″ from their predicted places; 3 are among the uncatalogued candidates. Another 25 objects are uncertain (U = 1), 21 vary too slowly for a period (lower
  limits), and 41 are flat.
- **A second short period, K0181** (uncatalogued; 0.595 h, 0.41 mag, one filter segment), is not a candidate under the
  registered rule: its size (0.23–0.32 km) straddles the 0.3 km cut, and 4 of its 20 control trails peak at the same
  frequency.
- **Fast-rotator fraction** (P < 2.2 h, amplitude ≥ 0.1 mag, corrected for completeness): 0.015 for objects ≥ 0.3 km
  (1 of 80) and 0.030 over all sizes (N = 102). This is consistent with Pan-STARRS1 values, but each bin rests on one
  object.
- **Reliability** from injections: wrong periods at U = 3 are rare (11/261 over all shapes, 0/249 for double-peaked
  shapes); a slow rotator is labelled fast in 2 of 374 injections.

**Cross-checks.** Fluxes match the survey catalogue to 0.01 mag, and absolute magnitudes match JPL's to a median of
0.03 mag. A cross-match with the independent Hugging Face release (rpinho1/roman-1083-ecl-moving-objects) recovers 141
of the 187 tracks.

**Departures from the plan, disclosed.** The registered false-alarm calibration failed its own check (50 of 2,923 null
trails at FAP ≤ 1e-3). The headline uses an empirical recalibration chosen after that failure. The results as frozen
and under a second remedy are reported alongside, and give the same fast rotators.

**Credit.** Data: NASA/STScI Roman program 1083 (public, MAST). Analysis: @lbillings-pixel with Claude (Anthropic).
Independent release used for cross-checks: rpinho1 (Hugging Face).
