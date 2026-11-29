# Genome scale, stage 2: real chr22 LD, cap kept (2026-11-28)

## Question

Stage 1 (`../genome_scale/`) found, on one synthetic-LD region:
- keep the `psi` cap (it stops p > n over-fitting);
- mvcs beats PRS-CSx by up to +0.17 of the accuracy ceiling at biobank N and is
  neutral at 20k / 3k;
- learned R is unidentifiable from 10k SNPs at small N.

Do these hold with real LD structure, and with R learned from a whole chromosome?
And how much of mvcs's gain is borrowing across traits, rather than something mvcs
would do even for unrelated traits?

## Design

- **True LD:** the 1000 Genomes EUR and EAS chr22 blocks from the PRS-CSx panel
  (`ldblk_1kg_{eur,eas}/ldblk_1kg_chr22.hdf5`). Restricted to SNPs in both
  populations' blocks and polymorphic in both; each block shrunk by ridge 0.05 (the
  panel's ~500-person blocks are often singular). Each population keeps its own
  block boundaries.
- **Reference given to the methods:** a 500-person sample panel drawn from that
  truth (the usual `ld_ref: "sample"`).
- **GWAS:** summary statistics (`gwas_mode: "sumstat"`).
- **Heritability:** region h2 = genome h2 × n_snp / 10⁶, as in stage 1. Real SNP IDs,
  alleles and frequencies.
- **Cap:** kept (clamp) for both methods, per stage 1.
- **Arms:** 12 arms, seeds 1–10, 120 jobs.

| factor | levels |
|---|---|
| GWAS N tier | EUR 20k / EAS 3k; EUR 300k / EAS 50k |
| genome h2 | 0.1, 0.5 |
| causal fraction | 1%, 10% |
| rg | 0.8; plus **rg 0 controls** in the 300k tier (4 arms) |

With rg = 0 there is nothing to borrow. Whatever mvcs gains there comes from
elsewhere, such as joint φ or the shared ψ. `summarize.py` subtracts it from the rg
0.8 gain to estimate pure borrowing. These pairs are different data, so the
comparison is unpaired.

### Runner additions

- `simulate_realistic.load_ld_panel()`, and `ld_panel=` in the simulator.
- Scenario keys `ld_panel`, `causal_frac` and `genome_m` / `h2_genome` in
  `run_one_replicate.py`.
- The panel directory is `$LD_PANEL_DIR`, else `<repo>/data/ld_ref`. That's where
  `Snakefile_real` downloads the 1000 Genomes panels.

Synthetic-LD runs are unchanged: re-running a cap-realism replicate gives
byte-identical data and `pred_analytic.csv`, and `result.csv` differs only in
`time_s`.

### Local checks (fake PRS-CSx-format panel)

The fake panel had different EUR/EAS block boundaries, an EUR-only SNP, a SNP
monomorphic in EAS, and singular 300-person blocks.
- The loader drops exactly those two SNPs and keeps each population's blocks.
  Ridge 0.05 suffices.
- A full replicate runs.
- Both methods read population-specific blocks.
- Analytic accuracy is sensible (EUR ≈ 0.8 of the ceiling at nc 15).

## Running (cluster)

```bash
# from the repo root; same fork checkouts as before (a60d130 / 29711ce)
git pull
cd sim_sweep/mvcs_diagnosis/real_ld
LD_PANEL_DIR=/path/to/ld_ref python3 check_panel.py   # files present? SNP count, blocks, runtime
LD_PANEL_DIR=/path/to/ld_ref ./launch.sh -p <partition>
python3 summarize.py > summary.txt
```

Leave out `LD_PANEL_DIR` if the panel is in `<repo>/data/ld_ref`. Run
`check_panel.py` first. It confirms that the three panel files exist and prints the
chr22 SNP count and block sizes, plus a rough runtime per task. The 16 h / 6 GB
request assumes the projection is about 5 h; raise it if `check_panel.py` says more.

## Reading the result

- **Accuracy table:** does mvcs − PRS-CSx at rg 0.8 match stage 1? That was a large
  gain at 300k / 50k and about 0 at 20k / 3k.
- **Borrowing table:** how much of the gain survives subtracting the rg 0 gain?
- **Learned r:** is R identifiable from a whole chromosome? At rg 0, r should be
  about 0.
- **Psi at cap:** how often the cap binds with real LD.

## Result (2026-11-28)

120/120 replicates, no failures; 14,425 chr22 SNPs. Full output in `summary.txt`.
"rel" = accuracy as a share of the ceiling √h2_region; differences paired by seed.
Read auto φ first. The cap is kept for both methods throughout.

**1. mvcs still beats PRS-CSx at biobank N with real LD, by less than in stage 1.**
mvcs − PRS-CSx at rg 0.8, auto φ:

| arm (h2, causal) | EUR 300k | stage 1 | EAS 50k | stage 1 |
|---|---|---|---|---|
| 0.1, 1% | +0.117 | +0.174 | +0.104 | +0.150 |
| 0.1, 10% | +0.068 | +0.045 | +0.040 | +0.005 |
| 0.5, 1% | +0.018 | +0.035 | +0.038 | +0.051 |
| 0.5, 10% | +0.062 | +0.141 | +0.066 | +0.120 |

All are positive and many standard errors from zero. Stage 2's PRS-CSx is
stronger to begin with: for example, EUR h2 0.1 / 1% scores 0.575 here against
0.426 in stage 1. That leaves mvcs less to gain.

**2. Small N is no longer neutral for EUR.** At EUR 20k, mvcs gains +0.085 (0.008)
at h2 0.5 / 1% and +0.036 at h2 0.5 / 10%; the h2 0.1 arms are about 0. EAS 3k is
about 0 everywhere (−0.000 to +0.012). Learned R improves too. At EUR 20k with
h2 0.5, r is 0.38–0.44, against about 0 from stage 1's 10k-SNP region. A whole
chromosome carries enough signal for R to start being identifiable.

**3. Most of the gain is borrowing across traits.** In the rg 0 controls, mvcs −
PRS-CSx is −0.007 to +0.012 at low noncentrality. Borrowing (the rg 0.8 gain minus
the rg 0 gain) is +0.03 to +0.10 in 7 of 8 auto rows. The exception is EUR
h2 0.5 / 1% (nc 15), where borrowing is −0.006: EUR already estimates those SNPs
well alone.
- **Caveat:** at rg 0, mvcs still gains +0.022 to +0.030 at EUR nc ≥ 1.5. Every arm
  uses `frac_shared_causal = 1`, so the two traits have the *same* causal SNPs even
  at rg 0. Shared ψ exploits that. This is borrowing of causal locations, not of
  effect direction. Real uncorrelated traits rarely share all their causal SNPs, so
  the rg 0 gain is optimistic for mvcs.
- **Cost when there is nothing to share:** small but real at low nc. For example,
  fixed EAS h2 0.1 / 10% is −0.016 (0.005).

**4. Learned r: no overshoot with real LD, and r ≈ 0 at rg 0.**
- At rg 0.8 (300k tier), r is 0.30–0.96 and mostly undershoots. EUR h2 0.5 / 10%
  (nc 1.5) gives 0.959, near stage 1's overshoot. At nc 15 it gives 0.891, not
  stage 1's 0.96–0.97. With a 500-person LD panel and real LD, the overshoot shrinks.
- At rg 0, r ranges from −0.09 to +0.01 (auto). A few arms are slightly but
  significantly negative, such as auto EUR h2 0.5 / 10% at −0.053 (0.015). That is a
  small negative bias and doesn't matter for prediction.

**5. Sigma and the cap.** Auto φ: σ is 0.98–1.00 in every arm, and ψ sits at the cap
for only 0.1–1% of SNPs. Fixed φ = 10⁻²: σ falls to 0.72 for EAS 3k, and about 2.5%
of SNPs sit at the cap. That fits the stage 1 note that fixed φ is mis-set at this
scale.

**Conclusions.**
- mvcs's advantage at biobank N survives real chr22 LD and a sample LD panel. It
  is mostly true borrowing across correlated traits.
- With a whole chromosome, mvcs also helps EUR at 20k when per-SNP signal is
  moderate. EAS at 3k gains nothing.
- The rg 0 control overstates mvcs's no-correlation case, because causal sets were
  fully shared. A `frac_shared_causal < 1` arm would show the gain on traits that
  share only some causal SNPs.
- Report learned R only at biobank N.
