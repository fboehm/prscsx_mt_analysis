# PRS-CSx-MT: multi-trait, multi-ancestry polygenic risk scores — 15-minute talk outline

**Length:** 16 main slides, about 15 minutes, plus backup slides. Slides 1a and 1b were added later, which uses up the slack.
**Accuracy metric throughout:** corr(PRS, y) in held-out data. In the genome-scale results it is reported as a share of its ceiling √h2.
**Source:** each slide names where its numbers come from, so figures can be rebuilt.

---

## Part 1 — Motivation and method (about 6 min)

### Slide 1. Title (0:20)
- PRS-CSx-MT: borrowing strength across traits *and* ancestries for polygenic prediction
- Name, affiliation, date

### Slide 1a. Polygenic scores may widen health disparities (1:00)
- Headline quote: "Clinical use of current polygenic risk scores may exacerbate health disparities" (Martin et al., *Nat Genet* 51:584–591, 2019).
- *Visual 1:* who is in GWAS, from the GWAS Diversity Monitor (Mills & Rahal 2020; gwasdiversitymonitor.com; discovery stage, data checked 2026-11-27):

| ancestry | share of GWAS participants |
|---|---|
| European | 92.04% |
| Asian | 4.15% |
| African American or Afro-Caribbean | 1.85% |
| Other / mixed | 0.91% |
| Hispanic or Latin American | 0.86% |
| African | 0.20% |

- *Visual 2:* PRS accuracy relative to European ancestry is about 2× lower in East Asian and 4.5× lower in African ancestry (Martin et al. 2019).
- Takeaway: Europeans are about 16% of the world's population but more than 90% of GWAS participants.

### Slide 1b. Why accuracy drops, and what we can do (0:45)
- Why scores transfer poorly: smaller GWAS, LD differences, allele-frequency differences.
- Two remedies: collect more diverse data (essential, slow), and statistical methods that borrow strength across ancestries (PRS-CSx) and across related traits (this work).

### Slide 2. The problem (1:00)
- PRS accuracy falls sharply outside European ancestry, because non-EUR GWAS are much smaller.
- Two places to borrow information from:
  - **other ancestries** for the same trait (PRS-CSx does this);
  - **related traits** in the same ancestry (comorbid diseases, correlated biomarkers).
- Current practice chains the two: MTAG within each ancestry, then PRS-CSx, then ridge stacking. This is "PRSxtra" (He et al. 2026, *Nat Genet*).
- **Question:** does one joint model beat the chained pipeline?
- *Visual:* a trait × ancestry grid of GWAS, with box size proportional to N. The EAS and AFR boxes are small.

### Slide 3. Background: PRS-CSx (0:45)
- Bayesian continuous shrinkage on GWAS summary statistics plus LD reference panels.
- Effects are β_pop,j ~ N(0, σ/n · ψ_j), with a local scale ψ_j **shared across populations** and a global scale φ.
- The shared ψ lets a SNP that is clearly causal in EUR keep its effect in EAS.

### Slide 4. PRS-CSx-MT: the model (1:30)
- Extends the grid to T traits × K ancestries, fit jointly on raw GWAS (no MTAG step, so nothing is counted twice).
- Two ways to couple traits:
  - **`mult` (default):** variance modulator ψ · ψ_trait. Sign-agnostic: it shares *which* SNPs are causal, not the direction of their effects.
  - **`mvcs`:** a signed per-ancestry T×T correlation matrix R (LKJ prior). It shares effect *direction*, so it should gain as rg rises.
- MCMC (Gibbs with GIG draws). The ψ ≤ 1 cap is inherited from PRS-CS.
- *Visual:* a plate diagram, with `mult` and `mvcs` side by side.

### Slide 5. Simulation design (1:00)
- **Realistic simulator:**
  - each population has its own LD;
  - the reference panel is a mismatched 500-person *sample* LD;
  - out-of-sample prediction in held-out test cohorts.
- **Main sweep:** rg × fraction of shared causal SNPs (f) grid, plus h2, N and number of populations; EUR plus EAS; 30 seeds per cell; 1,470 replicates.
- **Fair comparison:** the sparsity prior `a` is tuned on held-out data for *both* methods (library default `a` = 1 was never selected).
- **Statistical unit:** the seed, with paired differences and a seed-clustered 95% CI.
- **Genome scale:** a 10k-SNP region standing in for 1% of a 1M-SNP genome; then real 1000 Genomes chr22 LD (14,425 SNPs) at biobank N.

---

## Part 2 — Results (about 8 min)

### Slide 6. Result 1 — the multi-trait model beats PRS-CSx, but tuning halves the gain (1:00)
| arm | MT − PRS-CSx | 95% CI | cells won |
|---|---|---|---|
| auto φ, tuned `a` | **+0.0033** | [+0.0031, +0.0035] | 77/90 |
| fixed φ, `a` = 1 (defaults) | +0.0055 | [+0.0053, +0.0058] | 93/98 |
- Message: the gain is consistent but small. Comparing at untuned defaults would overstate it about 2×.
- *Source:* `PROJECT_NOTES_prscsx_mt.md`, "Sweep v4 RESULTS"; `results_v4/deltas_pred_dedup.csv`.

### Slide 7. Result 2 — the gain is driven by shared causal SNPs, and `mult` is sign-blind (1:15)
- Dose-response over the fraction of shared causal SNPs (tuned, auto φ):

| f | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|
| EAS | −0.0074 | −0.0022 | +0.0004 | +0.0048 | +0.0089 |
| EUR | −0.0024 | −0.0005 | +0.0008 | +0.0019 | +0.0033 |

- MT loses only in low-sharing cells, where f ≤ 0.5.
- In EUR, rising rg *erases 44%* of the gain at f = 1. This is the signature of a sign-agnostic prior: correlated traits are near-duplicates.
- EAS is flat in rg (+0.008 to +0.009). That gain comes through the cross-ancestry channel.
- *Visual:* a line plot of Δ against f, one line per population; an inset of the EUR slope on rg.
- **Takeaway, which motivates the next slides:** to profit from genetic correlation we need a *signed* coupling, which is `mvcs`.

### Slide 8. Result 3 — head to head with PRSxtra (1:00)
- Fair design:
  - same number of candidate scores, same tuning participants, same CV folds;
  - PRS-CSx-MT gets raw GWAS, and PRSxtra gets MTAG output.

| contrast | EUR | EAS | seeds won |
|---|---|---|---|
| PRS-CSx-MT + ridge − PRSxtra | **+0.0035** | **+0.0069** | 100% |
| PRS-CSx-MT (untuned) − PRSxtra | −0.0010 | −0.0168 | 20% / 0% |
| MTAG's contribution to PRSxtra | +0.0000 | +0.0013 | — |

- The win needs stacking. A single untuned score is not a matched comparison, so present it as an ablation.
- MTAG adds almost nothing on top of PRS-CSx in this setting.
- The gain grows with sharing: EAS goes from +0.0038 at f = 0 to +0.0097 at f = 1.
- *Caveat on the slide:* `a` = 1, `mult` coupling.
- *Source:* `sim_sweep/analysis_prsxtra_v2/report.md`.

### Slide 9. Result 4 — making signed coupling (`mvcs`) work (1:00)
- First runs: the learned R was stuck at about 0.95–0.98 whatever the true rg.
  - Diagnosis found **two sampler defects**: the R update was not the conditional of a correlation matrix, and the σ update dropped a cross-trait term.
  - After the fix, R tracks the truth. Posterior-mean r at rg 0 / 0.4 / 0.8 was EUR 0.02 / 0.39 / 0.82.
- Per-step exact-conditional tests pass, and positive controls (the old bugs) fail decisively.
- `mvcs` against `mult`, on identical data (h2 = 0.1): in EAS `mvcs` wins at high rg (+0.0073 at rg 0.8) and loses at low rg (−0.0041 at rg 0). The crossover is near rg 0.4.
- *Visual:* learned r against true rg, before and after the fix (a 45° line).
- *Source:* `sim_sweep/mvcs_diagnosis/README.md`, `.../conditionals/`, `sim_sweep/summary_h0.1/mvcs_vs_mult.txt`.

### Slide 10. Result 5 — the ψ ≤ 1 cap: a cost at small scale, a guard at genome scale (1:00)
- In small simulated regions (p < n), removing the cap fixed the r overshoot and lifted accuracy. But PRS-CSx gains just as much uncapped, so that is not a method gain.
- At realistic per-SNP signal with p > n (10k SNPs against N 20k / 3k), uncapped fits **over-fit** for both methods:
  - accuracy falls by up to −0.10 rel;
  - mvcs σ collapses to 0.125 in EAS;
  - 83% of SNPs have ψ > 1.
- **Decision:** keep the cap and compare the methods capped.
- *Source:* `sim_sweep/mvcs_diagnosis/{psi_cap,prscsx_uncapped,cap_realism,genome_scale}/README.md`.

### Slide 11. Result 6 — at biobank N with real LD, `mvcs` gains a lot (1:30) ★ headline slide
- Setting: real 1000 Genomes chr22 LD, a 500-person sample reference, summary-statistic GWAS, cap kept, rg 0.8, auto φ.
- mvcs − PRS-CSx, as a share of the ceiling:

| h2, % causal | EUR 300k | EAS 50k |
|---|---|---|
| 0.1, 1% | **+0.117** (0.575 → 0.692) | **+0.104** (0.387 → 0.490) |
| 0.1, 10% | +0.068 | +0.040 |
| 0.5, 1% | +0.018 | +0.038 |
| 0.5, 10% | +0.062 | +0.066 |

- Every gain is positive and many standard errors from zero.
- At small N: EUR 20k gains +0.085 at h2 0.5 / 1%; EAS 3k gains about 0. There is little to borrow until each causal SNP carries some signal.
- Learned R is identifiable from a whole chromosome at biobank N, and r is about 0 at rg 0.
- *Visual:* paired dot plot of PRS-CSx against mvcs per arm, faceted by population.
- *Source:* `sim_sweep/mvcs_diagnosis/real_ld/summary.txt`.

### Slide 12. Result 7 — is it really borrowing? (0:45)
- rg 0 controls (nothing to borrow): mvcs − PRS-CSx is −0.007 to +0.012 at low per-SNP signal.
- Borrowing, measured as the rg 0.8 gain minus the rg 0 gain, is **+0.03 to +0.10 in 7 of 8 arms**.
- Honest caveat: the controls share *all* causal SNPs (f = 1). Shared ψ still buys +0.02 to +0.03 at high signal, from location sharing rather than effect direction.
- That leads to the next experiment (slide 13).

---

## Part 3 — Wrap-up (about 1.5 min)

### Slide 13. Limitations and next steps (0:45)
- **Running next:** the shared-vs-private causal SNP experiment (f ∈ {0, 0.5, 1}; `sim_sweep/mvcs_diagnosis/shared_causal/`). It separates location sharing from effect borrowing. Results are pending.
- The tuned `a` often sits at the grid edge (about 90% of cells choose the two smallest values).
- `kron` coupling is still unfixed. The `mvcs` fix is on a fork branch and not yet merged.
- **Real data, All of Us:**
  - compare PRS-CSx-MT (± ridge) against PRSxtra for lipids (LDL, HDL, TG; Pan-UKBB GWAS) and respiratory diseases (asthma, COPD, lung cancer; He et al.'s trait set);
  - four ancestries (AFR, AMR, EAS, EUR);
  - stage A (fitting on summary statistics) is built; stage B (scoring and stacking in the Workbench) is under way.

### Slide 14. Take-home messages (0:30)
1. A joint multi-trait, multi-ancestry model beats PRS-CSx and the MTAG → PRS-CSx → ridge pipeline in simulation. The gains are small but consistent at moderate N.
2. The default coupling (`mult`) shares *where* effects are, not their direction, so it can't exploit genetic correlation. Its gain is flat in rg in EAS and declines modestly in EUR.
3. The signed coupling (`mvcs`), after the sampler fixes, gains up to about +0.12 of the accuracy ceiling at biobank N with real LD, mostly through real cross-trait borrowing.
4. Keep PRS-CS's ψ cap: it prevents over-fitting when p ≫ n.
5. Next: the All of Us validation.

---

## Backup slides (for questions)

- **B1. Statistical unit:** seed clustering against row-level sem (about 1.5× inflation); the sign test over cells.
- **B2. The rg × f grid, full tables:** MT + ridge − PRSxtra by cell, for EUR and EAS (`analysis_prsxtra_v2/report.md`).
- **B3. The two `mvcs` defects** in more detail, with the before and after traces (`mvcs_diagnosis/before_fix/`, `after_fix/`).
- **B4. Where the r overshoot comes from:** n_swap shows it follows each population's own GWAS N; the psi_cap test shows the cap causes it at large N.
- **B5. Per-SNP noncentrality table:** why the cap's effect flips with N and architecture (`genome_scale/README.md`).
- **B6. Genome-scale stage 1 against stage 2:** synthetic against real LD gains. PRS-CSx is stronger with real LD.
- **B7. Prior bug history:** the improper Gamma(0, λ) prior on ψ_trait gave a spurious +0.06 EAS gain; fixed by learning λ_t.
- **B8. All of Us pipeline diagram:** HM3 range fetch → variant matching → plink2 scoring → ridge → evaluation, with how we depart from He et al.

---

### Timing summary
| part | slides | time |
|---|---|---|
| Motivation and method | 1–5 (incl. 1a, 1b) | 6:20 |
| Results | 6–12 | 7:30 |
| Wrap-up | 13–14 | 1:15 |
| **Total** | 16 | **15:05** (trim slide 2 or slide 12 if running long) |
