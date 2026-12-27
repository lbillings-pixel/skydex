# Star leak and planted T dwarfs: result and deviations (no candidate opened)
Result: leak.json; limits of RULES2.json met. Sensitivity runs leak_s1 to leak_s6 (colour errors of 0.1 mag, scatter x 1.5) also meet them.
Deviations from the pre-registration text, none of which changes a cut or a limit:
- M8 to M9 densities and brightness from Bardalez Gagliuffi+2019, not named in the pre-registration. Halo fraction 0.51%, not 0.5%.
- Added: 95% bound with L and M8-M9 leak x 1.8; count of real movers with F106-F129 >= 0.45 and F129-F146 > 0.02, which the cuts exclude.
  Real 42, model 80; the excess is the thick-disc term (published densities already include such stars). It overstates the leak, not the T yield.
- A partial-data run (half of F213) preceded the final one, to find errors in the code. One F213 catalogue was refused by the archive and skipped.
Not looked up: mean lags 46 and 220 km/s, J error formula, VIDEO H completeness line.
Not covered: faults seen only in images, rare types without a template.

## Amendment A4 (after the selection): time gap by tile
The forecast used one mean gap of 15.4 years. The VIDEO J stacks date from 2009.9-2010.9 (east), 2011.8-2013.7 (centre) and 2015.7-2016.7 (west). With 16.5, 14.2 and 10.7
years the expected number is 16.7 T4+ and 0.02 stars (tiles.json), not 18.3 and 0.03. The motion test is in arcsec, so the cuts and the survivors do not change.
Found 26 (6 west, 6 centre, 14 east) against 3.7, 6.0 and 7.0. This correction was made after the 26 were known and lowers the forecast, away from the number found.

## Amendment A6 (after the 26 were known): forecast corrected
Asked for by the owner's supervising session after the count was known. Cuts and list unchanged (forecast.py, forecast.json).
1. J detection was looked up at each star's F129. T dwarfs are about 0.5 mag brighter in J (AB) than in F129, ordinary stars about 0.2. Now looked up at J: 16.6 (16.65; 16.7 in A4) becomes 17.8.
2. The Sun's motion and the disc's drift were left out. Now Soubiran+2003 velocities relative to the Sun, and the Sun's U and W from Schoenrich+2010: 20.7.
3. The thick disc was left out for T dwarfs. Now 12% locally, 900 pc, taken out of the published density, which counts all stars: 24.7.
Range 18.0 to 28.8 (disc height 200 or 400 pc, or the densities of Best+2021). All three steps raise the forecast towards the 26 found, so the agreement is not an independent test.
The star leak was not redone: it keeps the thick disc on top of the full density and a slightly larger drift (58 and 232 km/s relative to the Sun), both of which overstate it.
The lags of 46 and 220 km/s used there remain not looked up.
