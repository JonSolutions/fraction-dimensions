# Calibration summary

The final hidden corpus contains 36 solve systems and 48 additional pressure points. Systems have one to four states and include finite, arithmetic-progression, and quadratic digit families, cycles, parallel edges, and mixed scales.

Reference-vs-higher-resolution oracle maxima observed before packaging:

- dimension: 1.0689227281091007e-12
- lyapunov: 6.020381215776638e-7
- edge flux: 2.4558133304708463e-12
- sampled log-pressure: 3.219646771412954e-15

Verifier tolerances are 2e-9, 2e-5, 2e-7, and 2e-10 respectively. These are wider than correct-method disagreement while remaining far below the measured legacy failures.

The untouched starter fails the first finite gate case on edge flux by 0.5224798940011854. A second gate case misses by 0.3045756580962981. The gate is intentionally finite so nop/legacy failure is fast and does not depend on an expensive infinite-tail run.
