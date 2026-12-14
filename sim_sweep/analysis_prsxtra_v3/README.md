# PRSxtra v3: does `mvcs` + ridge beat PRSxtra? (2026-12-14)

## Question

The v2 PRSxtra run (`../analysis_prsxtra_v2/`) fitted PRS-CSx-MT only with the default
`mult` coupling, so it said nothing about `mvcs`, the coupling the talk now leads with.
How does `mvcs` + ridge compare with PRSxtra on the same grid? And once ridge can weight
the other trait's score with either sign, does `mvcs`'s signed coupling still add
anything over `mult`?

## Design

- Same grid, data and settings as v2: the 25 `rg_frac_grid` cells (rg 0–0.8 ×
  `frac_shared_causal` 0–1), seeds 1–30, φ auto, 2000 SNPs, 200 causal, h2 0.5, GWAS N
  EUR 20k / EAS 3k, 5000 target people per ancestry split half tuning, half validation,
  `n_iter` 5000 / `n_burnin` 2000.
- `compare_prsxtra.py --cross_trait mult,mvcs` (commit `a7a4924`). Both couplings are fit
  on the same data and scored on the same validation people; both get the same PRSxtra.
  The new stack draws its CV folds from its own seed, so the `mult` rows are unchanged.
- Sampler: PRScsx_mt at `3fb1b99` or later (the fixed `mvcs`). The run's start-up check
  passed, and `3fb1b99` was confirmed on the cluster checkout. The exact commit isn't in
  the rows: see Checks.
- Run with `snakemake ... prsxtra --config prsxtra_cross_trait=mult,mvcs
  prsxtra_results_dir=results_prsxtra_v3`; 750/750 replicates, about an hour.

## Results

Full tables in `report.md`. Metric: corr(PRS, y) in validation, unit = seed, traits
averaged within seed.

**1. `mvcs` + ridge loses to PRSxtra in every cell; `mult` + ridge still beats it.**

| pooled over the grid | EUR | EAS |
|---|---|---|
| PRSxtra | 0.6433 | 0.6080 |
| `mult` + ridge | 0.6468 | 0.6149 |
| `mvcs` + ridge | 0.6384 | 0.5985 |
| `mvcs`, untuned | 0.6326 | 0.5631 |
| PRS-CSx | 0.6388 | 0.5784 |

| paired Δ, pooled | EUR | EAS | seeds won |
|---|---|---|---|
| `mvcs` + ridge − PRSxtra | −0.0050 [−0.0053, −0.0046] | −0.0096 [−0.0101, −0.0091] | 0% |
| `mvcs` + ridge − `mult` + ridge | −0.0085 [−0.0090, −0.0079] | −0.0164 [−0.0172, −0.0156] | 0% |
| `mvcs` − `mult`, untuned | −0.0097 [−0.0103, −0.0091] | −0.0282 [−0.0295, −0.0268] | 0% |

Untuned `mvcs` scores below plain PRS-CSx in both ancestries.

**2. The gap narrows as realized rg rises, but `mvcs` never overtakes PRSxtra.**
`mvcs` + ridge − PRSxtra goes from −0.0069 (EUR) / −0.0134 (EAS) at rg × frac = 0 to
−0.0001 [−0.0010, +0.0007] (EUR) / −0.0049 (EAS) at rg 0.8, frac 1. The EUR corner is the
only cell whose CI includes 0.

**3. `mvcs` pays a large fixed cost even with nothing to borrow.** At frac 0, the traits
share no causal SNPs, and untuned `mvcs` − `mult` is −0.0093 (EUR) and −0.0311 (EAS).
Against that cost, the gain from borrowing (the trend in result 2) is small.

**4. Ridge recovers about half of `mvcs`'s loss** (EAS −0.028 untuned → −0.016 stacked).
The worry that ridge would absorb an `mvcs` advantage doesn't arise here: there was none
to absorb.

## Interpretation (not tested here)

This grid has very high per-causal-SNP signal. N·h2_SNP/σ = N × (0.5/200) / 0.5 is about
100 for EUR at 20k and 15 for EAS at 3k. That is about 10× the h2 0.1 runs, where `mvcs`
beat `mult` at high rg (EAS +0.007 at rg 0.8, `../summary_h0.1/mvcs_vs_mult.txt`), and
far above a real genome. Earlier diagnoses place `mvcs`'s trouble in this regime:
- `../mvcs_diagnosis/psi_cap/`: the ψ cap causes `mvcs`'s r overshoot at large N, and
  removing the cap improved `mvcs` prediction in every cell;
- `../mvcs_diagnosis/genome_scale/` and `real_ld/`: at realistic per-SNP signal, `mvcs`
  beats PRS-CSx and the cap should stay.

So v3 shows that `mvcs` isn't competitive at unrealistically high per-SNP signal. It
doesn't test the regime the `mvcs` headline comes from.

## Checks

- **The `mult` arm reproduces v2 exactly.** All 18,000 rows shared with
  `all_results_prsxtra_v2.csv` match, with zero difference in `corr_pred`, so the arms
  are paired and nothing else changed.
- **Sampler commit not recorded.** `prscsx_mt_sha` is `unknown` in every row: compute
  nodes have no git, and the Snakefile didn't forward the login node's SHA the way
  `launch_sweep.sh` does. It is fixed now; the Snakefile hands both SHAs to the jobs.
- `mvcs` fits took 106 s on average against 177 s for `mult`.

## Next

- **Slides:** the simulation supports "at high per-SNP signal, `mult` + ridge beats
  PRSxtra; `mvcs` + ridge does not." It doesn't support "`mvcs` beats PRSxtra."
- **All of Us:** run both couplings, not `mvcs` alone. Real data has the realistic
  per-SNP signal where `mvcs` has done well.
- **PRSxtra at realistic per-SNP signal (whole chr22).** `real_ld/` found, at these same
  N (EUR 20k / EAS 3k) with real chr22 LD and region-scaled h2: `mvcs` − PRS-CSx of
  +0.085 of the accuracy ceiling (EUR, h2 0.5, 1% causal, nc ≈ 1) and +0.036 (10%
  causal), and about 0 in EAS at 3k and in the h2 0.1 arms. That is against PRS-CSx, not
  `mult` or PRSxtra. A PRSxtra comparison there needs two design changes:
  - Scale h2 to the region (genome h2 × m / 10⁶) and don't put h2 0.5 on one chromosome.
    Otherwise per-SNP signal stays high: with 10% of 14k SNPs causal, EUR nc ≈ 14.
  - Ridge needs a tuning sample, and `real_ld/` has none (`gwas_mode: "sumstat"`, analytic
    scoring). A one-chromosome score has a ceiling of √0.0072 ≈ 0.085, so a 2500-person
    validation half can't resolve differences (SE ≈ 0.02). Ridge weights fit to a
    chromosome-only signal would also be mostly noise, unlike a real genome-wide tuning
    step. Score at the level of the candidate scores instead: they and y are linear in
    genotypes, so their joint covariance follows from the true LD. Draw the tuning sample
    from that small normal vector, scaled to genome-wide signal, run the same ridge CV, and
    score validation analytically.
