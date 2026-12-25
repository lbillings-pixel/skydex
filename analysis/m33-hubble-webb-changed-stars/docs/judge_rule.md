# Rule for the blind image judge (written before any judge saw an image)
Each numbered picture shows the same patch of sky (2.4 x 2.4 arcsec, north up) twice, in the same filter and on the same brightness scale; the top row is a normal stretch, the bottom row a stretch that shows faint light.
A and B are the two dates, in random order. The star in question is at the centre (marked by short ticks outside the image).

For each picture give:
1. `change`: `same` (the central star looks equally bright in A and B, or differs by clearly less than a factor 2), `A fainter`, `B fainter` (clearly fainter, but still visible as a star), `gone in A`, `gone in B` (no star at the centre), or `unclear`.
2. `point`: `yes` if the central source is one point-like star wherever it is visible, otherwise `no` with the reason (blend, extended, diffraction spike, detector edge or gap, bad pixels).
3. `neighbours`: `yes` if the other stars in the patch look alike in A and B, otherwise `no`.
4. One short remark if something looks wrong with the image (doubled stars, misalignment, missing data).

The star under test passes if it is judged fainter but still visible at the later date, point-like, with unchanged neighbours. If more than one constant control is called changed, or more than one planted fade of 2.15 mag is missed, the test says nothing and is reported as failed.

## Round 1 failed its positive control (added before round 2)
Round 1 (answers: star10632/results/judge_r1_answers.txt): the star under test was called fainter, point-like, neighbours alike; all 8 constant controls `same`; the fade of 1.0 mag `fainter`; the erased star `gone`.
All three planted fades of 2.15 mag were noticed as changes but called `gone` with bad pixels: the planting had subtracted a mean star image and left ragged remnants. By the rule above this counts as three missed fades,
so round 1 says nothing. Round 2: a new judge, new random order, the same rule; fades are planted by dimming the star's own pixels. There is no round 3.

## Round 2 (added afterwards)
All three planted fades of 2.15 mag and the one of 1.0 mag were called `fainter`, the erased star `gone`, all 8 constant controls `same`. The star under test: fainter at the later date, point-like, neighbours alike. It passes.
In 4 of the 5 planted pairs the judge also saw nearby stars dimmed; the planting dims everything within 0.3 arcsec. That was not seen for the star under test. Scores: star10632/results/judge_scores.txt.
