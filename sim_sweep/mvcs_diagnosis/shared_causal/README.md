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
