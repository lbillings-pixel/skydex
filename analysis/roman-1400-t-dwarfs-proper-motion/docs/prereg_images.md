# Pre-registration, part 3: blind image check

Written before the frozen cuts were applied to real sources and before any image was seen.
- Items: every survivor of select_t.py, mixed in random order with at least as many controls, half of them moving red-side stars (F129-F146 > 0.02,
  cannot be T dwarfs) and half ordinary point sources that do not move, matched in J. Numbered labels only: no colours, offsets or group names shown.
- Images: Roman F129 or F146 and VIDEO J, on the same sky frame, the Roman place and the VIDEO place marked in both.
- Judge: a fresh agent that has not seen this run. For each item: (1) real, star-like source in Roman, not on a spike, edge, or bright neighbour;
  (2) real source in VIDEO J at the marked place; (3) moved, not moved, or cannot tell.
- A survivor is dropped if (1) or (2) is judged "no" or (3) "not moved". "Cannot tell" stays, and is labelled so.
- The check itself counts as working only if at least 80% of the moving controls with offsets above 0.5 arcsec are judged moved, and at most 10% of the still ones.
- Then prior claims for every remaining object; known objects are reported as recovered, not as new.
