# Check against the public files of the Minor Planet Center (26 December 2026)
Made after the page was published. Offline: the files were downloaded and compared here; no position was sent to the Minor Planet Center. MPChecker, its online service, was not used.
Files, as of 26 December 2026: MPCORB.DAT.gz (1,604,103 orbits), Distant.txt (10,389), DAILY.DAT (33,350), itf.txt.gz (isolated tracklets). Their sha256 sums are in SHA256.txt.

**Result: no match** for the 164 candidates and the 50 of the tuning strip.

## Orbits: a real check
Rule, fixed before any candidate was compared: a two-body place from Roman within 30 arcsec of the detections, drifting by less than 1.5 arcsec over them.
- 2015 TP362 and 2017 RZ137 come out 0.9 arcsec from our detections, 2025 VG39 37 arcsec (36 on the page, with a better orbit integration).
- A wider net (900 arcsec, like rate and distance) gives four pairs and no match: R1400-S114, R1400-S130 and R1400-S142 with 2025 VG39, which is much closer to another of our objects (R1400-K004) and 2.6 mag brighter
  than these; R1400-D048 with 2025 WX46, 699 arcsec away and drifting apart by 6.8 arcsec, where H 7.2 predicts about mag 23.7 against AB 26.3.
- An object whose published orbit is poor could still be one of ours.

## Isolated tracklets since January 2024: almost no power
- Only tracklets since January 2024 were compared: 5,680 in this part of the sky. One of them is fainter than 23.5; our brightest candidate is AB 24.0 (23.9 in the tuning strip). So these could hardly include our objects.
- Older ones were left out, because the predicted places are then up to degrees wide. About 23,200 of those 111,514 are fainter than 23.5, so the file may still hold some of our objects.
- Only tracklets at RA 26-46, Dec -14 to 4 were compared. For ten objects (S001, S025, S031, S053, S058, S076, S154, D023, D037, D041) part of the possible places since January 2024 lies outside; tracklets there were not compared.
- Each candidate's possible bound orbits were followed back to each tracklet. With place and motion: no hit. With place alone (tracklets of under half an hour): 63 hits, 19 of them for the 15 candidates brighter
  than AB 25, where shifted copies of the file give 16 on average. All 63 move at least 8.8 arcsec/h faster than their candidate can (after a 2-sigma allowance), and none fits a common orbit (best chi2 per degree of freedom 4.0, limit 2).
- 102 slow or long tracklets were compared one by one. One lies near a possible path (P22dIqT, R1400-S055); it moves at 6.0 arcsec/h where 1.4-1.7 is allowed, and is 4 mag brighter (one_out.txt).
- Controls: made-up tracklets of the three known objects pass the first filter (300 of 300 for 2015 TP362 and 2017 RZ137 up to a length of 1 day, 93 of 100 at 2 days) and 12 of 12 the common orbit. Those of 2025 VG39 fail
  near our own dates, as its published orbit is 36 arcsec off.
- Changed after the rules were fixed: the common orbit uses 0.7 arcsec for the error of a tracklet, not 0.5 (more lenient); the filter control and the one-by-one comparison were added.

## Run it
Put the four files in `<work>/dl/`, set MPC_WORK=<work>, and run with Python 3, numpy, scipy and astropy: itf_field.py (writes itf_field.csv), controls.py, match.py > <work>/match_out.txt, refit.py, gate_test.py, slow_test.py, one.py.
`python3 itf_field.py <work>/dl/itf.txt.gz <work>/itf_field.csv`; the others take no arguments. roman_xyz.csv: Roman's place from the Sun, JPL Horizons. The files *_out.txt are our outputs.
