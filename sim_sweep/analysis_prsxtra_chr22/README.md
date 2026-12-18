# PRSxtra on real chr22 LD: does `mvcs` + ridge beat PRSxtra at realistic per-SNP signal? (2026-12-18)

## Question

v3 (`../analysis_prsxtra_v3/`) found that `mvcs` + ridge loses to PRSxtra in every cell, but
its grid had per-causal-SNP noncentrality (nc) of about 100 (EUR) / 15 (EAS), far above a
real genome. Stage 2 (`../mvcs_diagnosis/real_ld/`) found that `mvcs` beats PRS-CSx at
realistic nc on real chr22 LD. Does that gain survive against PRSxtra, which stacks MTAG
and PRS-CSx scores with ridge?

## Design

- Real-LD mode of `compare_prsxtra.py` (commit `52fbba8`): the simulation of
  `real_ld/`. True LD is 1000 Genomes EUR/EAS chr22 (14,425 SNPs, PRS-CSx blocks, ridge
  0.05). The reference is a 500-person sample panel. GWAS are summary statistics, and
  h2 = h2_genome × m / 10⁶.
- Scoring is analytic at genome scale: the genome is K = 10⁶ / 14,425 = 69.3 copies of
  chr22. Every stack's ridge is fit on one tuning sample of 2,500 people per ancestry,
  drawn from the joint normal law of (all candidate scores, y); validation accuracy is
  the population value.
- 12 scenarios: GWAS N {EUR 20k / EAS 3k, EUR 300k / EAS 50k} × {h2 0.5 at 1% causal,
  h2 0.1 at 10% causal} × (rg, frac_shared_causal) {(0.8, 1), (0.8, 0.5), (0, 0)}.
  (0, 0) is an unrelated-traits control: the traits share no causal SNPs.
- φ auto, `n_iter` 5000 / `n_burnin` 2000, seeds 1–10, ψ cap kept for both methods,
  `--cross_trait mult,mvcs`. 120/120 replicates.

## Results

Full tables are in `report.md` and `contrasts_by_cell.csv`. Unit = seed, traits averaged
within seed.

**1. Pooled over the 12 scenarios, `mvcs` + ridge beats PRSxtra in EUR and ties it in
EAS.** This reverses v3. Metric: corr(PRS, y).

| pooled | EUR | EAS |
|---|---|---|
| PRSxtra | 0.2746 | 0.2206 |
| `mult` + ridge | 0.2726 | 0.2195 |
| `mvcs` + ridge | 0.2785 | 0.2202 |
| `mvcs`, untuned | 0.2728 | 0.1824 |
| PRS-CSx | 0.2653 | 0.1843 |

| paired Δ, pooled | EUR | EAS | v3 (EUR / EAS) |
|---|---|---|---|
| `mvcs` + ridge − PRSxtra | +0.0039 [+0.0013, +0.0066], 90% of seeds | −0.0005 [−0.0027, +0.0017], 40% | −0.0050 / −0.0096 |
| `mult` + ridge − PRSxtra | −0.0020 [−0.0045, +0.0006], 20% | −0.0011 [−0.0031, +0.0009], 40% | +0.0035 / +0.0069 |
| `mvcs` + ridge − `mult` + ridge | +0.0059 [+0.0042, +0.0075], 100% | +0.0007 [−0.0016, +0.0029], 60% | −0.0085 / −0.0164 |
| `mvcs` − `mult`, untuned | +0.0071 [+0.0056, +0.0087], 100% | −0.0023 [−0.0045, −0.0001], 30% | −0.0097 / −0.0282 |

The pooled mean averages cells whose accuracy differs more than 10-fold, and a third of them are
null controls, so it depends on the design. The per-cell table below is the better guide.

In share-of-ceiling units (as in the slides), `mvcs` + ridge − PRSxtra pooled per seed is:

| pooled, share of ceiling | EUR | EAS |
|---|---|---|
| all 12 scenarios | +0.007 [+0.003, +0.011], 10/10 seeds | +0.000 [−0.003, +0.004], 4/10 |
| the 8 rg 0.8 scenarios | +0.011 [+0.007, +0.015], 10/10 | +0.004 [−0.002, +0.010], 7/10 |
| the 4 rg 0 / f 0 controls | −0.000 [−0.007, +0.007], 4/10 | −0.007 [−0.012, −0.002], 2/10 |

**2. By scenario.** Units: share of the accuracy ceiling √h2_genome (as in `real_ld/`).
Mean over 10 seeds; \* = paired 95% CI excludes 0 (uncorrected).

| pop | N | h2, causal | nc | rg, f | `mvcs` − PRS-CSx (untuned) | `mvcs` + ridge − PRSxtra | `mvcs` + ridge − `mult` + ridge | PRSxtra − PRSxa (MTAG's part) |
|---|---|---|---|---|---|---|---|---|
| EUR | 20k | 0.5, 1% | 1.0 | 0.8, 1 | +0.085\* | +0.015\* | +0.031\* | +0.081\* |
| | | | | 0.8, 0.5 | +0.016 | +0.019\* | +0.016 | +0.015\* |
| | | | | 0, 0 | −0.019\* | +0.002 | −0.004 | −0.014 |
| EUR | 20k | 0.1, 10% | 0.02 | 0.8, 1 | +0.001 | −0.001 | −0.011\* | +0.038\* |
| | | | | 0.8, 0.5 | −0.011 | +0.007 | −0.005 | −0.002 |
| | | | | 0, 0 | −0.002 | −0.008 | −0.005 | +0.003 |
| EUR | 300k | 0.5, 1% | 15 | 0.8, 1 | +0.018\* | +0.013\* | +0.015\* | +0.020\* |
| | | | | 0.8, 0.5 | +0.000 | +0.008\* | +0.011\* | +0.002 |
| | | | | 0, 0 | −0.009\* | −0.007\* | +0.009\* | +0.000 |
| EUR | 300k | 0.1, 10% | 0.3 | 0.8, 1 | +0.068\* | +0.020\* | +0.036\* | +0.047\* |
| | | | | 0.8, 0.5 | +0.022\* | +0.007 | +0.022\* | +0.017\* |
| | | | | 0, 0 | +0.004 | +0.012 | +0.013\* | −0.007 |
| EAS | 3k | 0.5, 1% | 0.15 | 0.8, 1 | +0.007 | +0.005 | +0.016 | +0.075\* |
| | | | | 0.8, 0.5 | +0.003 | +0.012 | +0.011 | +0.016 |
| | | | | 0, 0 | −0.018\* | −0.012\* | −0.001 | −0.002 |
| EAS | 3k | 0.1, 10% | 0.003 | 0.8, 1 | −0.000 | +0.001 | −0.019\* | +0.016 |
| | | | | 0.8, 0.5 | −0.004 | −0.001 | −0.005 | +0.009 |
| | | | | 0, 0 | −0.005 | +0.002 | −0.004 | +0.002 |
| EAS | 50k | 0.5, 1% | 2.5 | 0.8, 1 | +0.038\* | +0.006 | −0.000 | +0.036\* |
| | | | | 0.8, 0.5 | −0.017\* | −0.004 | −0.002 | +0.011\* |
| | | | | 0, 0 | −0.056\* | −0.025\* | −0.005\* | −0.001 |
| EAS | 50k | 0.1, 10% | 0.05 | 0.8, 1 | +0.040\* | +0.004 | +0.005 | +0.045\* |
| | | | | 0.8, 0.5 | +0.003 | +0.010 | +0.007 | +0.014\* |
| | | | | 0, 0 | −0.010 | +0.007 | −0.000 | −0.015\* |

**3. In EUR, `mvcs` + ridge beats PRSxtra where there is something to borrow.** It wins in
5 of the 8 rg 0.8 cells, by +0.008 to +0.020 of the ceiling, and loses in none. The
other three are +0.007, +0.007 and −0.001; the last two are EUR 20k at h2 0.1 / 10%
causal (nc 0.02), where untuned `mvcs` gains nothing on PRS-CSx.

**4. In EAS, `mvcs` + ridge ties PRSxtra wherever rg is 0.8.** No rg 0.8 cell differs from
0 (−0.004 to +0.012). Untuned `mvcs` still gains on PRS-CSx at 50k (+0.038, +0.040), but
MTAG adds as much to PRSxtra's stack (+0.036, +0.045).

**5. With unrelated traits, `mvcs` pays, mostly at high nc.** At rg 0 / f 0, untuned
`mvcs` − PRS-CSx is −0.019 (EUR) / −0.018 (EAS) at 20k / 3k, h2 0.5, and −0.009 /
−0.056 at 300k / 50k, h2 0.5. `mult` pays too (−0.011 / −0.014 and −0.017 / −0.024).
Ridge recovers part of it, but `mvcs` + ridge still trails PRSxtra by 0.012 (EAS 3k) and
by 0.007 (EUR) / 0.025 (EAS) at 300k / 50k. Half-shared causal sets also cost in EAS at
50k, h2 0.5 (−0.017 untuned).

**6. `mult` + ridge no longer beats PRSxtra.** Pooled it ties in both ancestries, and
`mvcs` + ridge beats it in EUR (+0.0059, every seed). v3's `mult` advantage was also a
high-signal result.

## Interpretation (not tested here)

- **v3's regime hypothesis holds.** At realistic nc, `mvcs` + ridge goes from losing to
  PRSxtra everywhere to beating it in EUR and tying in EAS.
- **The shared ψ costs when causal sets differ.** Stage 2's rg 0 controls shared every
  causal SNP, and there `mvcs` gained (+0.025 EUR / +0.010 EAS at 300k / 50k, h2 0.5,
  1%). Here, with no shared causal SNPs, the same tier loses −0.009 / −0.056. The likely
  cause is that the shared local shrinkage imposes one sparsity pattern on two traits that
  don't share it. `mult` shares ψ too, so it pays as well. `../mvcs_diagnosis/shared_causal/`
  was set up to separate location sharing from effect borrowing; this run answers its
  f = 0 question at both N tiers.
- **In EAS at 50k, MTAG and `mvcs` seem to borrow the same signal.** MTAG's contribution
  to the stack (+0.036, +0.045 at rg 0.8, f 1) matches `mvcs`'s untuned gain (+0.038,
  +0.040), which would explain the tie. At 3k, MTAG adds far more than untuned `mvcs`
  (+0.075 vs +0.007 at h2 0.5), yet `mvcs` + ridge still ties PRSxtra, so there the
  ridge on the EUR-trained scores carries most of the gain.

## Checks

- **Reproduces stage 2.** In the 8 (rg 0.8, f 1) cells, untuned PRS-CSx and `mvcs` match
  `../mvcs_diagnosis/real_ld/summary.txt` (φ auto) to the third decimal. For example,
  EUR 20k, h2 0.5, 1%: 0.377 / 0.462, Δ +0.085 (SE 0.008) in both. So real-LD mode
  simulates and fits exactly as `real_ld/` does.
- **Sampler commits are now recorded** (the Snakefile fix in `ed705b8`): PRScsx_mt
  `a60d130` and PRScsx `29711ce` in every row. These are the stage 2 commits; their
  defaults keep the ψ cap and match the fixed `mvcs` (`3fb1b99`).
- 3,840 rows; `scoring` = analytic and `genome_k` = 69.32 in every row.
- `contrasts_by_frac.csv` and `contrasts_by_rg.csv` are header-only: this group isn't an
  rg × frac grid. No figures: matplotlib isn't installed on the cluster.
- Mean fit time per replicate: `mvcs` 58 min, `mult` 66 min, PRS-CSx 87 min.

## Next

- **Slides:** replace the v3 take-home. At realistic per-SNP signal, `mvcs` + ridge beats
  PRSxtra in EUR (+0.004 pooled; +0.008 to +0.020 of the ceiling where rg is 0.8) and ties
  it in EAS. It pays when the traits share no causal SNPs.
- **`shared_causal/`** still adds what this run lacks: f 1 at rg 0.4 against f 0.5 at
  rg 0.8 (the same realised rg), and f 0.5 at rg 0. Its arms are 300k / 50k only, with
  no PRSxtra.
- **All of Us:** run both couplings. Real trait pairs share only some causal SNPs, so
  result 5 applies there.
- More seeds would help EAS, where per-cell SEs are about 0.005 of the ceiling.
