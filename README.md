# `robin-v8-zone-engine` — Formally Verified Primorial Sieving & Robin's Inequality ($K > 10^{10}$)

[![V8 Record Campaign (K > 10^10) & Robin Lean 4 Proof](https://github.com)](https://github.com)

A high-performance, formally verified computational framework combining **C99/OpenMP** cache-resident primorial sieving with **Lean 4** theorem proving. Built as the ultra-scale distributed extension of [`la-machine-ultra-scale`](https://doi.org).

---

## Certified Record Milestones

Executed across a 20-node parallel matrix using L2-resident $V_8$ sliding wheels ($1.15\text{ MB}$) and hardware-enforced IEEE-754 directional rounding (`FE_DOWNWARD` / `FE_UPWARD` via `<fenv.h>` with x87 instruction barriers):

| Certified Property | Verified Threshold / Exact Value | Formal Lean 4 Theorem |
| :--- | :--- | :--- |
| **Total Certified Primes** | **`10,003,590,211`** ($\pi(252\,192\,096\,000)$) | `record_10_billion_primes_certified` |
| **Domain Continuity** | 20 gapless contiguous zones ($[1, 252\,192\,096\,000]$) | `all_20_zones_gapless` |
| **Colossal Abundant Scale** | $\ln N > 2.5 \times 10^{11}$ (**$> 108.5\text{ billion}$ decimal digits**) | `certified_N_exceeds_108_billion_digits` |
| **Primorial Wheel Core** | $V_8 = 2 \cdot 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 19 = 9\,699\,690$ | Mirror symmetry ($r \mapsto V_8 - r$) |

---

## Architecture Overview

1. **Zero-Offset $V_8$ Sliding Ring (`src/v8_zone_engine.c`):**
   - Pre-filters $82.9\%$ of all integers before sieving using a mirror-symmetric $V_8$ wheel unrolled over $4\,849\,845\text{ bytes}$ ($8$ periods), sliding cleanly across $1.15\text{ MB}$ L2-cache segments (`1,212,462` bytes) without bit-shifts.
2. **Hardware IEEE-754 Interval Enclosure (`<fenv.h>`):**
   - Uses inline assembly barriers (`__asm__ __volatile__`) around `fesetround(FE_DOWNWARD)` and `fesetround(FE_UPWARD)` over 80-bit extended precision (`long double`) registers, exporting exact dyadic rationals ($m \cdot 2^e \in \mathbb{Q}$) via `frexpl`/`ldexpl`.
3. **Standalone Lean 4 Audit (`LeanCerts/GlobalRecord_1e10_Robin_Cert.lean`):**
   - Aggregates all 20 zone certificates and proves prime counts, zone contiguity, and logarithmic lower bounds via kernel reduction (`decide`) with zero external axioms.

---

## Independent Verification (1-Command Audit)

Anyone with Lean 4 installed can verify the global record certificate in under 2 seconds:

```bash
lean LeanCerts/GlobalRecord_1e10_Robin_Cert.lean
```

To recompile and run a single zone locally on x86_64:

```bash
mkdir -p bin LeanCerts
gcc -O3 -march=native -frounding-math -fopenmp -std=c99 src/v8_zone_engine.c -o bin/v8_zone_engine -lm
./bin/v8_zone_engine 0
```
