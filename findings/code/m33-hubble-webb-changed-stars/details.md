# Details: fading of 2MASS J01335316+3038389 (row 10632 of our Hubble table)

Code and history: https://github.com/lbillings-pixel/skydex/tree/6a707c7d458f69f1a30521072f2d4ec83cc1f4ff/analysis/m33-hubble-webb-changed-stars

## 1. The search
Pre-registered (docs/prereg.md in the code history, commit d79d181ecc6f8581f738556b353fbed963c553cb; changed by A1-A3 after runs of the checks, commit a4fb604b422f5045606ca25795ed37bca41e9a3f, before the search): stars of the PHATTER catalogue with F160W < 18.0 or F814W < 19.5, compared with program 9622 mosaics (observations 007 and 009, December 2026) in F150W, F212N and F090W.
Classes: vanished (2.5 mag in F150W and 2.0 in F212N), strong fade, strong brightening, supergiant change. 10817 stars testable, 10243 for the first time (two earlier runs of ours used observation 007). Not testable: 654 of 9098 entries with data in observation 009 and 1062 of 4322 in 007; 126 of these stars were tested in the other field, so 1575 of 12392 stars were not tested at all (untested.json).
- Vanished: 30, of which 21 foreground stars that moved, 7 very bright stars that are present but saturated, and rows 10632 and 5370, both visible. Row 5370, at 23.42882 +30.63814, fell by 3.8 mag after 2017 but has recovered 0.5 mag since 2022 (second_star.txt). Strong fade: 7, all probable AGB variables. Strong brightening: none among the Hubble stars.
- Stars selected in the Webb images: no new star. 18 sources without a catalogue star are bright in the Hubble images themselves. Five probable AGB variables are brighter by 1.5-2.0 mag.
- Planted changes: 98.85% of erased stars were called vanished, 96.19% of 2 mag fades and 99.78% of 2 mag brightenings were found; no unchanged star was put in a class (4516 planted). Details: docs/control_final.txt.
- Known Miras change more than like stars (rank test p = 1.3e-53). All nine known moving stars were recognised by the motion test; four of them lie in places that later counted as not testable (A3).
- **Check that failed:** stars seen in both fields should never differ by more than 0.6 mag. After one fix, 1 of 875 still did in F150W; none did in F212N (819) or in both bands (782). By our own plan the classes should have been dropped. The owner of the run kept vanished, fade and brightening after seeing the results (amendment A6).
- **Second check that failed:** planted 1 mag changes of supergiants were found in 67.1% (fading) and 68.8% (brightening) of 535 cases, against 70% required. The class "supergiant change" is therefore exploratory. Only the known luminous blue variable Var C is in it.

## 2. The star in the Webb images
webb_pairs.csv has every comparison star. Same apertures at both dates; the star's change is relative to the median of stars with at least 0.3 of its earlier flux (or, if fewer than 8, the brightest 40%). In F090W of December 2026 it was measured at its known place, because the star finder missed it; it is about 4 times the noise there, and random spots nearby are sometimes as bright.
The images are not on one flux scale: in December 2026 the neighbours read 0.17 mag (F150W) and 0.25 mag (F090W) fainter than in the earlier images in the same filters, and 0.02 mag brighter in F770W. All changes given here and on the page are free of this. The flux table in section 5 and the picture on the page show the images as measured, so the star looks 0.17 mag too faint in the last picture.
Since Hubble, in the mosaic: 3.37 mag (F150W), 2.21 (F212N), 3.77 (F090W), each against the brightness predicted from Hubble colours. single_exposures.csv: 8 F150W exposures, 3.33 to 3.56 mag.

## 3. K magnitude
- UKIRT 2003-07: 12 measurements on 11 nights (Javadi et al. 2011). UKIRT Hemisphere Survey: K 15.31 on 2018-11-16. For 51 stars of K 14-16 near it this survey reads 0.13 mag brighter than the older UKIRT data, so on the older scale the star was at 15.43. Its missing J (2014) and H (2022) detections carry no weight: that catalogue lists fewer than half of the bright stars here.
- December 2026: F212N with the zero point of ordinary red stars gives 18.04. Correcting for the star's own colours gives 17.93-17.95; a direct calculation from its Webb fluxes gives 17.85. On the earlier flux scale of F150W it is 17.85 too. F212N has no earlier image in the same filter; its neighbours read 0.06 mag fainter than in F200W of 2022. If none of that were due to the different filters, the direct value would be 17.79, inside the range on the page.
- August 2022: the direct calculation gives 16.43. Fluxes use approximate aperture corrections (5-10%).
- Field stars as red as this one (red_stars.csv, F150W-F212N of 1.0-1.5): 35 with K 14.5-17.2 give 17.53 (zero point -2.67, scatter 0.50); all 66 with any K give 17.75. We tested one explanation, that they varied between the two dates: the 20 least variable give 17.86, but only 4 of those have K 14.5-17.2, and these give 17.20. So the gap to the star's own fluxes is unexplained.
- Not among the 13: 2MASS, K 14.46 on 1997-12-05 (also the Ks of Massey et al. 2021), and a mean K of 14.91 from 11 epochs of 2005-07 without single dates (Javadi et al. 2015). Both are bright.
- Without K: the faintest of 14 Spitzer visits at 3.6 micron had 737 uJy, against 134.4 in F360M now: 1.85 mag. 874 bright sources in the same field (spitzer_field.csv) differ between the telescopes by 0.48 mag (scatter 0.53); taking that out leaves 1.37 mag. At 4.5 micron (12 visits) the same steps give 1.01 and 0.78 mag.
- The offset is larger near this star, so those lower values are not a floor (A11). Sources around it, the star itself left out, at 3.6 micron: within 30 arcsec 1.31 mag (24 sources, scatter 0.76), leaves 0.53; within 60 arcsec 1.18 mag (56 sources, scatter 0.69), leaves 0.66; within 120 arcsec 1.06 mag (190 sources, scatter 0.89), leaves 0.79. At 4.5 micron: within 30 arcsec 0.67 mag (14 sources, scatter 0.90), leaves 0.33; within 60 arcsec 0.41 mag (33 sources, scatter 0.52), leaves 0.60; within 120 arcsec 0.55 mag (117 sources, scatter 0.74), leaves 0.45.
- Single sources scatter (A13): within 60 arcsec, 10 of 56 at 3.6 micron and 8 of 33 at 4.5 micron look fainter with Webb by at least as much as this star (cuts 1.85 and 1.01 mag); the scatter there is 0.69 and 0.52 mag.
- The median offset depends on distance: for all sources within 300 arcsec of the star it is 0.58 mag at 3.6 micron and 0.31 mag at 4.5 micron.
- Which end is right is open. In Webb images blurred to Spitzer's resolution the neighbours give 3.4% (3.6 micron) and 4.0% (4.5 micron) of the star's Spitzer flux, which speaks for the higher values. But sources within 120 arcsec with 0.5-2 times its Spitzer flux and at most 1.5 times its neighbours' light show the offset as well: 1.07 mag from 36 sources, leaving 0.78 at 3.6 micron, 0.59 mag from 37 sources, leaving 0.42 at 4.5 micron (one choice of limits, made after seeing the star).

## 4. Pulsation (exploratory, after the search)
One cosine, common period and phase, own mean and swing per band.

| Data | Points | Period (d) | Allowed (d) | chi2 |
|---|---|---|---|---|
| K | 12 | 815 | 762-919 | 31.7 for 8 |
| K without its faintest point | 11 | 826 | 769-921 | 2.8 for 7 |
| Spitzer | 26 | 947 | 926-964 | 15.9 for 20 |
| all | 38 | 935 | 903-959 | 67.9 for 30 |
| all without the faintest K point | 37 | 934 | 915-955 | 32.0 for 29 |
| Spitzer, single exposures added, without the outlier | 31 | 947 | 926-964 | 16.2 for 25 |
| Spitzer, all single exposures added | 32 | 953 | 884-998 | 156.0 for 26 |

The page's Spitzer fit uses visits with at least two exposures. That left out 6 visits with one exposure, all at 4.5 micron (spitzer_single.csv). Five of them change nothing; the sixth, 12.45 mag on MJD 55622, disagrees with 3.6 micron on the same day and with the visits around it, and would widen the allowed range.
The K data alone allow a full swing of 0.93-1.65 mag. The K range measured in 2003-07 is 1.50 mag. For periods from 700 to 1100 days no fit goes below K 15.94. The joint fit predicts K 15.32 for November 2018 (seen: 15.31).
Joint-fit phases (0 = brightest): Hubble Aug 2017 0.91, Webb Aug 2022 0.87, Webb Jan 2024 0.42, Webb Dec 2026 0.56. In August 2017 Hubble measured F160W 16.27, where the fit expects H of 15.1-15.5 (similar, not identical filters). A regular cycle does not explain that.
These phases are for the best period only. Over the allowed periods, the K data alone allow every phase in December 2026 (largest gap 0.02); Spitzer alone and the joint fit allow about a third and a half of the cycle, around the minimum.
The two Webb dates in F150W are 1069 days apart. With only two UKIRT H points (15.10 and 16.18) the normal swing at 1.5 micron is badly known. The three J points span 2.14 mag, as much as the drop itself, so the drop alone proves nothing unusual. The level does: 2.1-2.6 mag below our estimate for October 2003 (the flux of January 2024 and the fade since then; level15.json: straight line 102-107 uJy; that line is 0.15-0.44 mag too faint at H on the three dates with J, H and K), and below the whole K range.

## 5. Light output
fluxes.csv, straight lines between bands, 0.86 Mpc, in solar luminosities. The 2022-24 set mixes two dates. For the light, December 2026 fluxes in the filters used at both dates were put on the scale of the earlier images (section 2); as measured, the loss would differ by less than 1%.
- 1.5-4.4 micron: 21485 (2003-07, median), 6575 (2022-24), 1929 (December 2026).
- 1.5-7.6 micron: 9416 (2022-24), 3307 (December 2026). 0.9-20.8 micron, December 2026: 6659.
- 7.6-20.8 micron, December 2026: 3177, against 6109 lost at 1.5-7.6 micron since 2022-24. There are no usable earlier data at 10-21 micron.
- Spitzer at 8 and 24 micron is not used: at its resolution the star cannot be separated from the glow around it. At 3.6 micron neighbours add about 3%.

| Epoch | Source | Band | Micron | Flux (uJy) |
|---|---|---|---|---|
| 2003-07 | UKIRT median | J | 1.25 | 175.9 |
| 2003-07 | UKIRT median | H | 1.63 | 567.9 |
| 2003-07 | UKIRT median | K | 2.2 | 656.9 |
| 2003-07 | Spitzer mean | 3.6 | 3.55 | 1011 |
| 2003-07 | Spitzer mean | 4.5 | 4.49 | 728.7 |
| 2022-24 | Webb MJD 59810 | F090W | 0.903 | 9.62 |
| 2022-24 | Webb MJD 60326 | F150W | 1.501 | 107.2 |
| 2022-24 | Webb MJD 59810 | F200W | 1.989 | 141.9 |
| 2022-24 | Webb MJD 59810 | F335M | 3.365 | 354.9 |
| 2022-24 | Webb MJD 60326 | F335M | 3.365 | 365.9 |
| 2022-24 | Webb MJD 59810 | F444W | 4.421 | 449.7 |
| 2022-24 | Webb MJD 60326 | F770W | 7.639 | 407.6 |
| Dec 2026 | Webb 9622 | F090W | 0.903 | 1.47 |
| Dec 2026 | Webb 9622 | F150W | 1.501 | 12.68 |
| Dec 2026 | Webb 9622 | F212N | 2.12 | 42.41 |
| Dec 2026 | Webb 9622 | F360M | 3.621 | 134.4 |
| Dec 2026 | Webb 9622 | F430M | 4.28 | 183.5 |
| Dec 2026 | Webb 9622 | F770W | 7.639 | 243 |
| Dec 2026 | Webb 9622 | F1000W | 9.953 | 698.8 |
| Dec 2026 | Webb 9622 | F2100W | 20.795 | 553.8 |

## 6. Image judge
A fresh agent judged 14 shuffled pairs of pictures (dates in random order) under a rule written first: this star, 8 constant neighbours, 5 planted changes. Round 1 failed its control: our planted 2.15 mag fades looked like damaged pixels. In round 2 all 3 were called fainter, all 8 constant stars the same, and this star fainter, point-like, neighbours alike. Files: judge_r1_*, judge_r2_*, judge_scores.txt.

## 7. Amendments to the plan
A1-A3 before the search results were seen: saturation, badly aligned places, gates as met. After: A4 (A3 was too favourable; "vanished" not to be used for red stars that are still visible), A5 (Webb-selected half; tests of this star), A6 (the owner's decision), A7 (tests for this page, all chosen after seeing the star), A8, A9 and A10 (changes after the reviews of this page), A11 (two changes to the caveats after the last review, before publication), A12 (one sentence about A4 added to a caveat, before publication), A13 (the point "Not only in K" rewritten, before publication).

## 8. The planned tests of a changed star
1. Hubble was right: signal-to-noise above 10 in all four bands used (F475W 19.7, F160W 1489); a point source in the F160W image.
2. Not a blend: no star of similar brightness within 0.8 arcsec.
3. Not motion: no Webb source nearby matches the lost star. Gaia DR4 does not list the star, so there is no Gaia motion.
4. Not an artefact: seen in eight filters and in 8 single exposures.
5. Image judge: section 6.
6. Known variable: yes (section 9).
7. Third dates: Webb programs 2128 and 3436 used; no public combined image of programs 2130, 3322 or 6555 covers the star. Gaia DR4 has only a variable star 1.3 arcsec away (G 20.47). ZTF lists sources 1.6 arcsec away on average, NEOWISE (not in the plan) 128 detections in 2014-2024 with season positions 1.6-5.7 arcsec away and W1 12.9, about twice the light of this star in 2003-07. Both blend it with neighbours, so they are not used.
8. Dust: fluxes to 21 micron in section 5. The planned comparison with stars of like Hubble colour was not made.

## 9. Prior claims, checked 24-25 December 2026
- Published: Javadi et al. 2011 (variable, 12 K measurements), 2015 (variable); Hartman et al. 2006 (variable in r and i); Massey et al. 2021 (red supergiant from colours, log L 5.03); Maravelias et al. 2026 (red supergiant, machine learning, probability 0.785).
- Nothing on this fading in Skydex (merged pages and open pull requests), arXiv, Zenodo, GitHub, a web search, VSX and the M33 variability tables we could read. SIMBAD (control object returned): no entry within 4 arcsec.
- Not checked: the table of Alizadeh et al. 2026 (arXiv 2610.37591; their text does not name this star), the light curve of Hartman et al., ADS, TNS, ATel.
