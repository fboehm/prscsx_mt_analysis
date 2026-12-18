# PRS-CSx-MT vs PRSxtra — simulation results

Metric: **corr(PRS, y)**, analytic, at genome scale: population accuracy from the true LD with the genome taken as `genome_k` copies of the simulated chromosome; ridge weights fit on a simulated tuning sample. Unit of replication: seed (the two traits averaged within seed). Δ = paired difference within seed; CI = 95% t-interval over seeds; p = paired t-test; win = share of seeds with Δ > 0.

PRS-CSx-MT without a coupling label uses the default `mult` coupling; `mvcs` rows use the signed coupling on the same data, split and PRSxtra.

## Completeness

- Scenarios in group `prsxtra_chr22`: 12; seeds 1..10; phi values found: auto
- Replicates present: **120 / 120**

## Results — phi=auto

### Method accuracy, pooled over the 12 scenarios

| ancestry | method | mean | SE | vs PRSxtra |
|---|---|---|---|---|
| EUR | PRS-CSx | 0.2653 | 0.0024 | -3.4% |
| EUR | MTAG → PRS-CSx | 0.2698 | 0.0034 | -1.8% |
| EUR | PRSxa (PRS-CSx + ridge) | 0.2659 | 0.0021 | -3.2% |
| EUR | PRSxtra | 0.2746 | 0.0023 | — |
| EUR | PRS-CSx-MT | 0.2657 | 0.0025 | -3.2% |
| EUR | PRS-CSx-MT + ridge | 0.2726 | 0.0018 | -0.7% |
| EUR | PRS-CSx-MT, mvcs | 0.2728 | 0.0023 | -0.6% |
| EUR | PRS-CSx-MT, mvcs + ridge | 0.2785 | 0.0017 | +1.4% |
| EAS | PRS-CSx | 0.1843 | 0.0029 | -16.5% |
| EAS | MTAG → PRS-CSx | 0.1874 | 0.0030 | -15.1% |
| EAS | PRSxa (PRS-CSx + ridge) | 0.2109 | 0.0021 | -4.4% |
| EAS | PRSxtra | 0.2206 | 0.0026 | — |
| EAS | PRS-CSx-MT | 0.1847 | 0.0029 | -16.3% |
| EAS | PRS-CSx-MT + ridge | 0.2195 | 0.0023 | -0.5% |
| EAS | PRS-CSx-MT, mvcs | 0.1824 | 0.0027 | -17.3% |
| EAS | PRS-CSx-MT, mvcs + ridge | 0.2202 | 0.0024 | -0.2% |

### Paired contrasts, pooled over the scenarios

| ancestry | contrast | Δ | 95% CI | p | win |
|---|---|---|---|---|---|
| EUR | PRS-CSx-MT + ridge − PRSxtra | -0.0020 | [-0.0045, +0.0006] | 0.121 | 20% |
| EUR | PRS-CSx-MT (untuned) − PRSxtra | -0.0089 | [-0.0114, -0.0063] | <1e-4 | 0% |
| EUR | PRSxtra − PRSxa (MTAG in stack) | +0.0087 | [+0.0072, +0.0101] | <1e-4 | 100% |
| EUR | MTAG→PRS-CSx − PRS-CSx | +0.0045 | [+0.0007, +0.0083] | 0.0256 | 80% |
| EUR | PRS-CSx-MT − PRS-CSx | +0.0005 | [-0.0011, +0.0020] | 0.519 | 70% |
| EUR | PRS-CSx-MT + ridge − PRS-CSx-MT | +0.0069 | [+0.0047, +0.0091] | <1e-4 | 100% |
| EUR | PRS-CSx-MT, mvcs + ridge − PRSxtra | +0.0039 | [+0.0013, +0.0066] | 0.00872 | 90% |
| EUR | mvcs + ridge − mult + ridge | +0.0059 | [+0.0042, +0.0075] | <1e-4 | 100% |
| EUR | mvcs − mult (untuned) | +0.0071 | [+0.0056, +0.0087] | <1e-4 | 100% |
| EAS | PRS-CSx-MT + ridge − PRSxtra | -0.0011 | [-0.0031, +0.0009] | 0.238 | 40% |
| EAS | PRS-CSx-MT (untuned) − PRSxtra | -0.0359 | [-0.0394, -0.0324] | <1e-4 | 0% |
| EAS | PRSxtra − PRSxa (MTAG in stack) | +0.0098 | [+0.0071, +0.0124] | <1e-4 | 100% |
| EAS | MTAG→PRS-CSx − PRS-CSx | +0.0031 | [+0.0003, +0.0059] | 0.035 | 90% |
| EAS | PRS-CSx-MT − PRS-CSx | +0.0004 | [-0.0007, +0.0015] | 0.45 | 60% |
| EAS | PRS-CSx-MT + ridge − PRS-CSx-MT | +0.0348 | [+0.0317, +0.0379] | <1e-4 | 100% |
| EAS | PRS-CSx-MT, mvcs + ridge − PRSxtra | -0.0005 | [-0.0027, +0.0017] | 0.646 | 40% |
| EAS | mvcs + ridge − mult + ridge | +0.0007 | [-0.0016, +0.0029] | 0.518 | 60% |
| EAS | mvcs − mult (untuned) | -0.0023 | [-0.0045, -0.0001] | 0.0434 | 30% |

### Key contrasts by scenario

\* = 95% CI excludes 0. Every contrast, with CIs, is in `contrasts_by_cell.csv`.

**EUR**

| scenario | PRS-CSx-MT + ridge − PRSxtra | PRS-CSx-MT (untuned) − PRSxtra | PRS-CSx-MT, mvcs + ridge − PRSxtra | mvcs + ridge − mult + ridge |
|---|---|---|---|---|
| px22_N20k_h0.1_pi10_rg0.0_f0.00 | -0.0010 | +0.0020 | -0.0025 | -0.0015 |
| px22_N20k_h0.5_pi1_rg0.0_f0.00 | +0.0046 | -0.0016 | +0.0016 | -0.0030 |
| px22_N300k_h0.1_pi10_rg0.0_f0.00 | -0.0005 | +0.0018 | +0.0037 | +0.0042\* |
| px22_N300k_h0.5_pi1_rg0.0_f0.00 | -0.0114\* | -0.0129\* | -0.0052\* | +0.0063\* |
| px22_N20k_h0.1_pi10_rg0.8_f0.50 | +0.0039 | +0.0040 | +0.0022 | -0.0017 |
| px22_N20k_h0.5_pi1_rg0.8_f0.50 | +0.0025 | -0.0136\* | +0.0137\* | +0.0112 |
| px22_N300k_h0.1_pi10_rg0.8_f0.50 | -0.0046\* | -0.0058\* | +0.0024 | +0.0069\* |
| px22_N300k_h0.5_pi1_rg0.8_f0.50 | -0.0024\* | -0.0044\* | +0.0054\* | +0.0078\* |
| px22_N20k_h0.1_pi10_rg0.8_f1.00 | +0.0033 | -0.0079\* | -0.0003 | -0.0035\* |
| px22_N20k_h0.5_pi1_rg0.8_f1.00 | -0.0108 | -0.0507\* | +0.0107\* | +0.0216\* |
| px22_N300k_h0.1_pi10_rg0.8_f1.00 | -0.0051\* | -0.0126\* | +0.0063\* | +0.0114\* |
| px22_N300k_h0.5_pi1_rg0.8_f1.00 | -0.0018 | -0.0049\* | +0.0090\* | +0.0108\* |

**EAS**

| scenario | PRS-CSx-MT + ridge − PRSxtra | PRS-CSx-MT (untuned) − PRSxtra | PRS-CSx-MT, mvcs + ridge − PRSxtra | mvcs + ridge − mult + ridge |
|---|---|---|---|---|
| px22_N20k_h0.1_pi10_rg0.0_f0.00 | +0.0017 | -0.0091\* | +0.0006 | -0.0012 |
| px22_N20k_h0.5_pi1_rg0.0_f0.00 | -0.0078 | -0.0639\* | -0.0086\* | -0.0009 |
| px22_N300k_h0.1_pi10_rg0.0_f0.00 | +0.0023 | -0.0143\* | +0.0022 | -0.0001 |
| px22_N300k_h0.5_pi1_rg0.0_f0.00 | -0.0136\* | -0.0333\* | -0.0174\* | -0.0038\* |
| px22_N20k_h0.1_pi10_rg0.8_f0.50 | +0.0014 | -0.0048 | -0.0002 | -0.0016 |
| px22_N20k_h0.5_pi1_rg0.8_f0.50 | +0.0005 | -0.0822\* | +0.0083 | +0.0078 |
| px22_N300k_h0.1_pi10_rg0.8_f0.50 | +0.0010 | -0.0189\* | +0.0032 | +0.0021 |
| px22_N300k_h0.5_pi1_rg0.8_f0.50 | -0.0017 | -0.0240\* | -0.0029 | -0.0012 |
| px22_N20k_h0.1_pi10_rg0.8_f1.00 | +0.0064 | -0.0120\* | +0.0004 | -0.0060\* |
| px22_N20k_h0.5_pi1_rg0.8_f1.00 | -0.0078 | -0.1150\* | +0.0035 | +0.0113 |
| px22_N300k_h0.1_pi10_rg0.8_f1.00 | -0.0003 | -0.0285\* | +0.0011 | +0.0015 |
| px22_N300k_h0.5_pi1_rg0.8_f1.00 | +0.0044\* | -0.0252\* | +0.0044 | -0.0000 |

