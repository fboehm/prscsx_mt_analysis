# Shared vs private causal SNPs (2026-11-28)

## Question

Stage 2 (`../real_ld/`) found that mvcs beats PRS-CSx at biobank N, and that
most of the gain disappears at rg 0. But every arm there used
`frac_shared_causal = 1`, so both traits had the *same* causal SNPs even at rg 0.
At high per-SNP signal, mvcs still gained +0.02 to +0.03 at rg 0, presumably
because its ψ is shared across traits.

Real trait pairs share only some causal SNPs. How much of mvcs's gain comes from
shared causal *locations*, and how much from correlated *effects*? And what is
left when the traits share some or no causal SNPs?

## Design

Same as stage 2's 300k tier:
- real chr22 LD (14,425 SNPs);
- a 500-person sample panel as the reference;
- sumstat GWAS at EUR 300k / EAS 50k;
- the cap kept for both methods;
- h2_genome {0.1, 0.5} × causal fraction {1%, 10%}, seeds 1–10.

Each trait always has the same number of causal SNPs, so per-SNP noncentrality
is unchanged across arms. A fraction f of them is shared, with effects correlated
at rg. The rest are private to each trait. The realised genetic correlation is
f × rg (checked: 0.801, 0.398, −0.006, 0.000 over 20 draws).

| f | rg | realised rg | where |
|---|---|---|---|
| 1 | 0.8 | 0.8 | `../real_ld/runs` (already done) |
| 1 | 0.4 | 0.4 | **here** |
| 0.5 | 0.8 | 0.4 | **here** |
| 1 | 0 | 0 | `../real_ld/runs` (already done) |
| 0.5 | 0 | 0 | **here** |
| 0 | — | 0 | **here** (rg has no effect with no shared SNPs) |

16 new arms, 160 jobs. Same per-task cost as stage 2 (16 h / 6 GB requested).

### Contrasts (in `summarize.py`)

All contrasts are between arms, so they are unpaired.
- **f1 rg0.4 − f0.5 rg0.8:** the same realised correlation, with all causal SNPs
  shared vs half. This is the cleanest test of location sharing.
- **Location sharing at f** = gain(f, rg 0) − gain(f 0). This is what shared ψ buys
  with no effect correlation.
- **Effect borrowing at f** = gain(f, rg 0.8) − gain(f, rg 0).
- **f 0** is the honest "unrelated traits" control. mvcs's gain there should be
  about 0 or slightly negative.

`summarize.py` reads the f = 1 arms from `../real_ld/runs`. Pass another
directory as its second argument if those runs have moved.

## Running (cluster)

```bash
git pull
cd sim_sweep/mvcs_diagnosis/shared_causal
LD_PANEL_DIR=/path/to/ld_ref ./launch.sh -p <partition>    # same partition as stage 2
python3 summarize.py > summary.txt
```

## Checks (local)

- **Simulator:** realised rg is f × rg; the per-trait causal count is constant;
  the runner passes `frac_shared_causal` to both simulation paths.
- **summarize.py:** run on fake output files laid out like the cluster's, with
  one missing seed. It reports the missing seed, and every table and contrast
  prints.
- **Not smoke-tested:** a real replicate wasn't run locally, because the
  1000 Genomes panel isn't on this laptop. The only difference from stage 2's
  scenarios is the values of `frac_shared_causal` and `rg`.

## Result (2026-12-18)

Ran on 2026-11-28 (launched against analysis `5ce5378`, PRScsx_mt `a60d130`, PRScsx
`29711ce`), 160/160; summarized 2026-12-18 in `summary.txt`. Units: `mvcs` − PRS-CSx as a
share of the ceiling, mean (SE) over 10 seeds, auto φ unless noted. nc = per-causal-SNP
noncentrality.

**`mvcs` − PRS-CSx by arm (auto φ)**

| pop | h2, causal | nc | f 1, rg 0.8 | f 1, rg 0.4 | f 0.5, rg 0.8 | f 1, rg 0 | f 0.5, rg 0 | f 0 |
|---|---|---|---|---|---|---|---|---|
| EUR | 0.1, 1% | 3.0 | +0.117 | +0.044 | +0.030 | +0.022 | +0.008 | −0.013 |
| EUR | 0.1, 10% | 0.3 | +0.068 | +0.006 | +0.022 | −0.004 | −0.001 | +0.004 |
| EUR | 0.5, 1% | 15 | +0.018 | +0.019 | +0.000 | +0.025 | +0.007 | −0.009 |
| EUR | 0.5, 10% | 1.5 | +0.062 | +0.032 | +0.030 | +0.030 | +0.024 | +0.019 |
| EAS | 0.1, 1% | 0.5 | +0.104 | +0.032 | +0.011 | +0.012 | −0.014 | −0.036 |
| EAS | 0.1, 10% | 0.05 | +0.040 | +0.007 | +0.003 | −0.005 | −0.010 | −0.010 |
| EAS | 0.5, 1% | 2.5 | +0.038 | +0.010 | −0.017 | +0.010 | −0.024 | −0.056 |
| EAS | 0.5, 10% | 0.25 | +0.066 | +0.014 | +0.015 | −0.007 | −0.007 | −0.015 |

**Decomposition (auto φ, unpaired across arms).** Location sharing at f = gain(f, rg 0) −
gain(f 0). Effect borrowing at f = gain(f, rg 0.8) − gain(f, rg 0).

| pop | h2, causal | location, f 1 | location, f 0.5 | effects, f 1 | effects, f 0.5 |
|---|---|---|---|---|---|
| EUR | 0.1, 1% | +0.035 (0.010) | +0.021 (0.007) | +0.095 (0.013) | +0.022 (0.010) |
| EUR | 0.1, 10% | −0.008 (0.008) | −0.005 (0.007) | +0.072 (0.008) | +0.023 (0.009) |
| EUR | 0.5, 1% | +0.034 (0.002) | +0.016 (0.002) | −0.006 (0.003) | −0.007 (0.002) |
| EUR | 0.5, 10% | +0.011 (0.002) | +0.005 (0.003) | +0.031 (0.003) | +0.005 (0.005) |
| EAS | 0.1, 1% | +0.048 (0.008) | +0.021 (0.011) | +0.091 (0.011) | +0.026 (0.012) |
| EAS | 0.1, 10% | +0.005 (0.007) | −0.001 (0.007) | +0.045 (0.010) | +0.013 (0.009) |
| EAS | 0.5, 1% | +0.065 (0.004) | +0.032 (0.004) | +0.028 (0.005) | +0.007 (0.005) |
| EAS | 0.5, 10% | +0.009 (0.003) | +0.008 (0.004) | +0.073 (0.004) | +0.022 (0.004) |

**1. Both mechanisms are real, and effect borrowing is usually the larger.** With every
causal SNP shared, effect borrowing is +0.03 to +0.10 in 7 of 8 arms. Location sharing is
+0.03 to +0.07 at 1% causal and −0.008 to +0.011 at 10% causal. Location dominates only at
h2 0.5 / 1% causal, the highest per-SNP signal in each ancestry (nc 15 EUR, 2.5 EAS).

**2. Location sharing scales with f; effect borrowing falls faster.** At f 0.5, location
sharing is about half its f 1 value where it is clearly non-zero (EAS h2 0.5 / 1%: +0.032
vs +0.065). Effect borrowing drops to a sixth to a third, mostly about a quarter (EUR
h2 0.1 / 1%: +0.022 vs +0.095; EAS h2 0.5 / 10%: +0.022 vs +0.073). The realised rg halves
(0.8 → 0.4), so a borrowing gain that goes with rg² would drop to a quarter (not tested).

**3. At the same realised rg 0.4, sharing all causal SNPs beats sharing half, but only at
h2 0.5 / 1% causal.** f 1 / rg 0.4 minus f 0.5 / rg 0.8 is +0.019 (0.003) in EUR and
+0.028 (0.007) in EAS there. The other six differences are within about 2 SE of 0
(−0.016 (0.009) to +0.021 (0.011)).

**4. Learned r follows the realised rg (f × rg), not the correlation among the shared
SNPs.** At f 0.5 / rg 0.8 the EUR r is 0.39–0.50, the same as at f 1 / rg 0.4 (0.38–0.47).
One R per ancestry averages a strong correlation on the shared SNPs with none on the
private ones, so `mvcs` can't put the 0.8 where it applies. That is a plausible reason
half-shared causal sets borrow less (not tested).

**5. Unrelated traits (f 0) cost `mvcs`, mostly in EAS and mostly under auto φ.** Auto φ:
EAS −0.010 to −0.056 in all four arms, EUR −0.013 to +0.019. Fixed φ: EUR −0.003 to −0.000,
EAS −0.003 to −0.016. At EAS h2 0.5 / 1% the cost is −0.056 (0.002) with auto φ and −0.003
(0.002) with fixed φ, so most of it goes with learning φ. Auto φ also adds a component
unrelated to sharing: EUR h2 0.5 / 10% gains +0.019 even at f 0 (fixed φ −0.003). An
untested reading: with disjoint causal sets, the shared ψ and φ must cover the union of
both traits' causal SNPs, so each trait is shrunk as if it were twice as dense.

**6. Partly shared causal sets give much smaller gains.** At f 0.5 / rg 0.8, `mvcs` −
PRS-CSx is +0.000 to +0.030 in EUR and −0.017 to +0.015 in EAS, against +0.018 to +0.117
when every causal SNP is shared. Real trait pairs are likely nearer the f 0.5 column.

### Checks

- **Reproduces the chr22 PRSxtra run exactly.** Four arms here (f 0 and f 0.5 / rg 0.8,
  at h2 0.5 / 1% and h2 0.1 / 10%) match the untuned `mvcs` − PRS-CSx in
  `../../analysis_prsxtra_chr22/` to the third decimal, mean and SE (e.g. EAS h2 0.5 / 1%,
  f 0: −0.056 (0.002) in both). The two runs simulated the same data.
- 10/10 seeds in every arm; samplers `a60d130` / `29711ce` in every trace. The f = 1 arms
  come from `../real_ld/runs`.

### Next

- The borrowing slide's numbers stand (effect borrowing +0.03 to +0.10 in 7 of 8 arms at
  f 1). Its location-sharing caveat now has numbers: +0.03 to +0.07 at 1% causal, about 0
  at 10% causal.
- Model ideas (untested): an R that can differ between shared and private SNPs (e.g. a
  two-component mixture), or trait-specific ψ with a shared component, so `mvcs` couples
  only where the traits share signal. First, find out why auto φ costs at f 0.
