#!/usr/bin/env python3
"""
Compare PRS-CSx-MT to PRSxtra (He et al., Nat Genet) on one simulated replicate.

PRSxtra, as described in He et al. (Methods, "PRSxtra construction"):
  1. MTAG across traits, separately within each ancestry (falling back to the
     original GWAS for a trait whose MTAG input is too weak: mean chi2 <= 1.02).
  2. PRS-CSx per trait on the ancestry-specific MTAG summary statistics, giving
     n_pop x n_trait candidate posterior-effect vectors.
  3. Ridge regression (10-fold CV, lambda.min) of the target phenotype on the
     n_pop x n_trait standardized candidate scores, fit in a tuning sample of
     target-ancestry individuals, evaluated in a held-out validation sample.

Steps 1-2 need only summary statistics; step 3 needs individual-level data, so
this uses simulate_realistic (whose held-out test cohort is split here into a
tuning half and a validation half). Every method is scored on the SAME
validation individuals: corr(score, y) for each target (ancestry, trait).

Methods (the `method` column):
  prscsx          PRS-CSx on raw GWAS, ancestry/trait-matched posterior, no tuning
  prscsx_mt       PRS-CSx-MT, ancestry/trait-matched posterior, no tuning
  mtag_prscsx     MTAG -> PRS-CSx, ancestry/trait-matched posterior, no tuning
  prsxa           PRS-CSx on raw GWAS, ridge over the n_pop ancestry scores of
                  the target trait (He et al.'s cross-ancestry benchmark)
  prsxtra         MTAG -> PRS-CSx -> ridge over all n_pop x n_trait scores
  prscsx_mt_ridge PRS-CSx-MT -> ridge over all n_pop x n_trait scores

prsxtra and prscsx_mt_ridge get identical tuning data and candidate counts, so
their difference isolates MTAG+PRS-CSx versus the joint PRS-CSx-MT model. The
untuned PRS-CSx-MT vs PRSxtra comparison additionally credits PRSxtra with the
tuning sample.

--cross_trait picks the PRS-CSx-MT coupling(s), comma-separated (default 'mult',
the only one the v2 run used). 'mult' keeps the names above; any other coupling
adds its own pair, e.g. --cross_trait mult,mvcs adds
  prscsx_mt_mvcs        PRS-CSx-MT with the signed mvcs coupling, no tuning
  prscsx_mt_mvcs_ridge  the same -> ridge over all n_pop x n_trait scores
on the same data, tuning/validation split and PRSxtra, so mvcs + ridge vs PRSxtra
and vs mult + ridge are both paired within the replicate. The mult rows match a
mult-only run exactly: the extra stacks draw their CV folds from their own seed,
not the shared stream that sets the split. Leaving mult out shifts that stream,
so the split, and every row, then differs from a mult-only run of the same seed.

Real-LD mode (scenarios_prsxtra_chr22.json). A scenario with `ld_panel` simulates
one chromosome with real LD as `real_ld/` does: `gwas_mode: "sumstat"`, h2 =
h2_genome x n_snp / genome_m, `causal_frac`; same keys and meaning as in
run_one_replicate.py. With summary-statistic GWAS there is no test cohort, and a
one-chromosome score is too weak for a real tuning sample, so scoring changes.
Fits are per chromosome, as PRS-CSx and PRS-CSx-MT run in practice, so the genome
is taken to be K = genome_m / n_snp copies of this chromosome:
  - every candidate score's covariances with the others and with y come from the
    true LD and true effects (standardized genotypes, var(y) = 1), times K;
  - untuned methods: corr = cov(s, y) / sd(s), exactly;
  - stacks: a tuning sample of round(tune_frac x n_test) people is drawn from the
    joint normal law of (all candidate scores, y), the same people for every stack,
    ridge is fit to it exactly as above, and the fitted weights are scored on the
    population law, so validation adds no sampling noise.
K copies of one chromosome repeat its estimation noise, so seed-to-seed spread
is overstated and CIs come out conservative. The `scoring` column says
'analytic' (with `genome_k`) for these rows and 'empirical' for the usual ones.

MTAG here is a self-contained re-implementation of the Turley et al. (2018)
estimator on standardized effects (beta_std = Z / sqrt(N)), with Omega from the
method of moments over all SNPs and Sigma = diag(1/N) (+ the scenario's oracle
residual correlation when sample overlap is specified). Real MTAG estimates
Sigma's off-diagonals with LDSC intercepts; simulate_realistic draws an
independent cohort per (ancestry, trait), so the true off-diagonals are 0.

Usage (one replicate; same scenario file / seeds as run_one_replicate.py, so
the data and the prscsx / prscsx_mt fits match the main sweep):
    python compare_prsxtra.py --scenario_name rgfrac_rg0.4_f0.50 --seed 1 \\
        --out_dir results_prsxtra

Summarize finished replicates (writes RESULTS_DIR/all_results_prsxtra.csv, or
the --collect_out path):
    python compare_prsxtra.py --collect results_prsxtra --collect_out all_results_prsxtra.csv
"""

import argparse
import csv
import glob
import json
import os
import shutil
import sys
import time
from collections import defaultdict

import numpy as np

_script_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _script_dir)

import run_one_replicate as ror   # sets up sibling-repo paths; reuses runners
import simulate_realistic

_RESULT_FIELDS = [
    'scenario', 'group', 'seed', 'pop', 'trait', 'n_gwas',
    'rg', 'frac_shared_causal', 'n_pop', 'n_trait', 'h2', 'phi',
    'method', 'n_candidates', 'ridge_lambda', 'corr_pred', 'r2_pred', 'time_s',
    'prscsx_mt_sha', 'prscsx_sha', 'scoring', 'genome_k',
]
_RIDGE_FOLDS = 10
_MTAG_MIN_MEAN_CHI2 = 1.02   # He et al.: weaker traits keep their raw GWAS


def _mt_family(cross_trait):
    """Method/fit-dir name for a PRS-CSx-MT coupling: 'mult' keeps the v2 name."""
    return 'prscsx_mt' if cross_trait == 'mult' else 'prscsx_mt_' + cross_trait


def _check_cross_trait(modes):
    """Validate the couplings before any fitting starts."""
    if not modes:
        sys.exit('--cross_trait needs at least one coupling')
    bad = [m for m in modes if m not in ror._CROSS_TRAIT_MODES]
    if bad:
        # mcmc_gtb_mt branches on equality, so an unknown value would run as
        # plain shared-psi and look like a null result.
        sys.exit('--cross_trait: %s not in %s'
                 % (', '.join(bad), ', '.join(ror._CROSS_TRAIT_MODES)))
    # Before fork commit 3fb1b99, mvcs's learned R saturates at |R| ~ 0.985 for
    # any rg (sim_sweep/mvcs_diagnosis/). The fix added _sample_corr_exact.
    if 'mvcs' in modes and not hasattr(ror.mcmc_gtb_mt, '_sample_corr_exact'):
        sys.exit('--cross_trait mvcs needs the fixed sampler (PRScsx_mt commit 3fb1b99 '
                 'or later, branch fix/mvcs-exact-conditionals); %s is at %s'
                 % (ror._mt_dir, ror.PRSCSX_MT_SHA))


# ── MTAG ─────────────────────────────────────────────────────────────────────
def _read_sst(path):
    snps, a1, a2, beta, se = [], [], [], [], []
    with open(path) as fh:
        next(fh)
        for line in fh:
            p = line.split()
            snps.append(p[0]); a1.append(p[1]); a2.append(p[2])
            beta.append(float(p[3])); se.append(float(p[4]))
    return snps, a1, a2, np.array(beta), np.array(se)


def _nearest_psd(M, eps=1e-12):
    w, V = np.linalg.eigh((M + M.T) / 2.0)
    return (V * np.clip(w, eps, None)) @ V.T


def mtag_one_pop(sst_paths, n_gwas, rho_e=None):
    """MTAG across traits within one ancestry.

    sst_paths : list (per trait) of SNP/A1/A2/BETA/SE files on the same SNPs.
    n_gwas    : list (per trait) of GWAS sample sizes.
    rho_e     : optional (n_trait, n_trait) residual correlation of the GWAS
                estimates (sample overlap); identity when None.

    Returns (snps, a1, a2, B_mtag, se_mtag, used_mtag) where B_mtag is
    (n_snp, n_trait) standardized MTAG effects, se_mtag (n_trait,) their SEs,
    and used_mtag (n_trait,) bools (False => raw GWAS passed through).
    """
    n_trait = len(sst_paths)
    cols = [_read_sst(p) for p in sst_paths]
    snps, a1, a2 = cols[0][0], cols[0][1], cols[0][2]
    for c in cols[1:]:
        if c[0] != snps:
            raise ValueError('MTAG inputs must list the same SNPs in the same order')
    Z = np.column_stack([c[3] / c[4] for c in cols])
    N = np.asarray(n_gwas, dtype=float)
    B = Z / np.sqrt(N)                                  # standardized effects

    R = np.eye(n_trait) if rho_e is None else np.asarray(rho_e, dtype=float)
    Sigma = R / np.sqrt(np.outer(N, N))                 # sampling cov of B rows

    used = np.array([np.mean(Z[:, t] ** 2) > _MTAG_MIN_MEAN_CHI2
                     for t in range(n_trait)])
    B_out = B.copy()
    se_out = 1.0 / np.sqrt(N)
    idx = np.where(used)[0]
    if len(idx) < 2:              # nothing to borrow from: all traits pass through
        return snps, a1, a2, B_out, se_out, np.zeros(n_trait, dtype=bool)

    Bs, Ss = B[:, idx], Sigma[np.ix_(idx, idx)]
    Omega = _nearest_psd(Bs.T @ Bs / Bs.shape[0] - Ss)
    for k, t in enumerate(idx):
        w = Omega[:, k] / Omega[k, k]                   # omega_t / omega_tt
        A = np.linalg.inv(Omega - np.outer(Omega[:, k], Omega[:, k]) / Omega[k, k] + Ss)
        var = 1.0 / float(w @ A @ w)
        B_out[:, t] = var * (Bs @ (A @ w))
        se_out[t] = np.sqrt(var)
    return snps, a1, a2, B_out, se_out, used


def write_mtag_sst(data_dir, pop_labels, n_trait, n_gwas_list, rho_e=None):
    """Run MTAG per ancestry; write sst_mtag_<POP>_trait<t>.txt next to the GWAS
    files. Returns (paths {(pp, tt): path}, n_eff {(pp, tt): N}, used {(pp, tt): bool}).

    BETA is the standardized MTAG effect and SE its standard error, with
    N_eff = 1/SE^2, so PRS-CSx's BETA/SE/sqrt(N) recovers the MTAG effect."""
    paths, n_eff, used_map = {}, {}, {}
    for pp, pop in enumerate(pop_labels):
        srcs = [os.path.join(data_dir, 'sst_%s_trait%d.txt' % (pop, tt))
                for tt in range(n_trait)]
        snps, a1, a2, B, se, used = mtag_one_pop(
            srcs, n_gwas_list[pp], None if rho_e is None else rho_e[pp])
        for tt in range(n_trait):
            path = os.path.join(data_dir, 'sst_mtag_%s_trait%d.txt' % (pop, tt))
            with open(path, 'w') as fh:
                fh.write('SNP\tA1\tA2\tBETA\tSE\n')
                for i in range(len(snps)):
                    fh.write('%s\t%s\t%s\t%.6e\t%.6e\n'
                             % (snps[i], a1[i], a2[i], B[i, tt], se[tt]))
            paths[(pp, tt)] = path
            n_eff[(pp, tt)] = int(round(1.0 / se[tt] ** 2))
            used_map[(pp, tt)] = bool(used[tt])
    return paths, n_eff, used_map


# ── ridge stacking ───────────────────────────────────────────────────────────
def _ridge_fit(X, y, lam):
    """Ridge on centered X, y (no intercept penalty). Returns coefficients."""
    p = X.shape[1]
    return np.linalg.solve(X.T @ X + lam * X.shape[0] * np.eye(p), X.T @ y)


def ridge_cv(X_tune, y_tune, rng, n_folds=_RIDGE_FOLDS):
    """glmnet-style ridge: standardize candidates on the tuning set, choose
    lambda by K-fold CV (min MSE), refit on the full tuning set.

    Returns (predict_fn, lambda_min)."""
    mu, sd = X_tune.mean(0), X_tune.std(0)
    sd[sd == 0] = 1.0
    Xs = (X_tune - mu) / sd
    lams = np.logspace(-4, 2, 40)
    folds = rng.permutation(len(y_tune)) % n_folds
    mse = np.zeros(len(lams))
    for f in range(n_folds):
        tr, te = folds != f, folds == f
        xm, ym = Xs[tr].mean(0), y_tune[tr].mean()
        for i, lam in enumerate(lams):
            b = _ridge_fit(Xs[tr] - xm, y_tune[tr] - ym, lam)
            mse[i] += np.sum((y_tune[te] - ym - (Xs[te] - xm) @ b) ** 2)
    lam = lams[int(np.argmin(mse))]
    xm, ym = Xs.mean(0), y_tune.mean()
    b = _ridge_fit(Xs - xm, y_tune - ym, lam)
    return (lambda X: ym + ((X - mu) / sd - xm) @ b), float(lam)


# ── scoring ──────────────────────────────────────────────────────────────────
def _posterior(out_dir, out_name, pop, tt, is_mt):
    """Posterior effects aligned to the test-genotype columns (zeros elsewhere)."""
    path = ror._find_posterior(out_dir, out_name, pop, tt, is_mt)
    if path is None:
        raise FileNotFoundError('no posterior for %s %s trait%d in %s'
                                % (out_name, pop, tt, out_dir))
    return ror._read_effects(path)


def _score(X, name2col, beta, snps):
    cols = np.array([name2col.get(s, -1) for s in snps])
    keep = cols >= 0
    return X[:, cols[keep]] @ beta[keep]


# ── real-LD mode: setup and analytic scoring ─────────────────────────────────
def _real_ld_setup(scenario, pop_labels, n_trait):
    """Panel, n_snp, region h2, n_causal and K for a scenario with `ld_panel`,
    computed as run_one_replicate.py does so the data match `real_ld/`."""
    name = scenario['name']
    if scenario.get('gwas_mode') != 'sumstat':
        raise ValueError('scenario %r: ld_panel needs gwas_mode "sumstat" here (a '
                         'chromosome-wide test cohort is not simulated)' % name)
    if scenario.get('ld_ref', 'sample') not in ('sample', 'true'):
        raise ValueError('scenario %r: ld_ref must be "sample" or "true"' % name)
    if 'n_causal' in scenario and 'causal_frac' in scenario:
        raise ValueError('scenario %r: give n_causal or causal_frac, not both' % name)
    lp = scenario['ld_panel']
    panel = simulate_realistic.load_ld_panel(
        os.environ.get('LD_PANEL_DIR') or os.path.join(ror._repo_root, 'data', 'ld_ref'),
        pop_labels, int(lp['chrom']), ridge=float(lp.get('ridge', 0.05)),
        ref_type=lp.get('ref_type', '1kg'), max_snps=lp.get('max_snps'))
    n_snp = len(panel['snps'])
    if 'genome_m' in scenario:
        k = float(scenario['genome_m']) / n_snp
        if k < 1:
            raise ValueError('scenario %r: genome_m < the panel\'s %d SNPs' % (name, n_snp))
        h2 = [float(scenario['h2_genome']) * n_snp / float(scenario['genome_m'])] * n_trait
    else:
        k, h2 = 1.0, scenario.get('h2', [0.5] * n_trait)
    if 'causal_frac' in scenario:
        n_causal = max(1, int(round(float(scenario['causal_frac']) * n_snp)))
    else:
        n_causal = int(scenario.get('n_causal', max(n_snp // 10, 5)))
    return panel, n_snp, h2, n_causal, k


def _candidate_moments(post, data_dir, tpop, blocks, n_trait):
    """Population moments, in target ancestry `tpop`, of every candidate score.

    Returns (keys, G, Gy): keys = [(family, (pp, tt))]; G[j, k] = cov(s_j, s_k) and
    Gy[j, t] = cov(s_j, y_t), for standardized genotypes with true LD `blocks` and
    var(y) = 1. Posterior files hold per-allele effects, so a score's weight on a
    standardized target genotype is effect x the TARGET's sqrt(2f(1-f)), whichever
    ancestry the posterior came from."""
    het = ror._snp_het(data_dir, tpop)
    snps_all, cols = None, []
    for t in range(n_trait):
        tmap = ror._read_true_effects(os.path.join(
            data_dir, 'true_effects_%s_trait%d.txt' % (tpop, t)))
        if snps_all is None:
            snps_all = list(tmap)            # file order = SNP order of the blocks
        elif list(tmap) != snps_all:
            raise ValueError('true-effect files for %s list SNPs differently' % tpop)
        cols.append([tmap[s] for s in snps_all])
    B = np.array(cols).T
    pos = {s: i for i, s in enumerate(snps_all)}
    keys = [(fam, k) for fam in sorted(post) for k in sorted(post[fam])]
    W = np.zeros((len(snps_all), len(keys)))
    for j, (fam, k) in enumerate(keys):
        for e, s in zip(*post[fam][k]):
            i = pos.get(s)
            if i is not None:
                W[i, j] = e * het[s]
    G = np.zeros((len(keys), len(keys)))
    Gy = np.zeros((len(keys), n_trait))
    sh = 0
    for blk in blocks:
        m = blk.shape[0]
        DW = blk @ W[sh:sh + m]
        G += W[sh:sh + m].T @ DW
        Gy += DW.T @ B[sh:sh + m]
        sh += m
    if sh != len(snps_all):
        raise ValueError('true LD for %s covers %d SNPs, effects %d' % (tpop, sh, len(snps_all)))
    return keys, G, Gy


def _draw_tuning(S, c, n, rng):
    """n rows of (scores, y) ~ N(0, [[S, c], [c', 1]])."""
    k = len(c)
    M = np.empty((k + 1, k + 1))
    M[:k, :k], M[:k, k], M[k, :k], M[k, k] = S, c, c, 1.0
    w, V = np.linalg.eigh(M)
    return rng.standard_normal((n, k + 1)) @ (V * np.sqrt(np.clip(w, 0.0, None))).T


def _analytic_scores(post, mt_fams, data_dir, pop_labels, n_trait, seed, genome_k, n_tune):
    """Real-LD mode scoring (see the module docstring). Returns
    [(tp, tt, method, family, n_candidates, lambda, corr)]."""
    true_ld = ror._load_true_ld(data_dir, pop_labels)
    if true_ld is None:
        raise FileNotFoundError('no true_ld_<POP>.npz in %s' % data_dir)
    n_pop = len(pop_labels)
    out = []
    for tp, tpop in enumerate(pop_labels):
        keys, G, Gy = _candidate_moments(post, data_dir, tpop, true_ld[tpop], n_trait)
        col = {k: j for j, k in enumerate(keys)}
        S = genome_k * G
        for tt in range(n_trait):
            c = genome_k * Gy[:, tt]
            for fam in ['prscsx'] + mt_fams + ['mtag_prscsx']:
                j = col[(fam, (tp, tt))]
                out.append((tp, tt, fam, fam, 1, '', float(c[j] / np.sqrt(S[j, j]))))
            # one tuning sample (the same people) for every stack, and the same folds
            T = _draw_tuning(S, c, n_tune, np.random.RandomState(ror._derive_seed(seed, 6, tp, tt)))
            stacks = {'prsxa':   ('prscsx',      [(pp, tt) for pp in range(n_pop)]),
                      'prsxtra': ('mtag_prscsx', sorted(post['mtag_prscsx']))}
            for fam in mt_fams:
                stacks[fam + '_ridge'] = (fam, sorted(post[fam]))
            for method, (fam, ks) in stacks.items():
                idx = [col[(fam, k)] for k in ks]
                predict, lam = ridge_cv(T[:, idx], T[:, -1],
                                        np.random.RandomState(ror._derive_seed(seed, 7, tp, tt)))
                a = predict(np.eye(len(idx))) - predict(np.zeros((1, len(idx))))
                r = float(a @ c[idx] / np.sqrt(a @ S[np.ix_(idx, idx)] @ a))
                out.append((tp, tt, method, fam, len(idx), lam, r))
    return out


# ── one replicate ────────────────────────────────────────────────────────────
def run_replicate(scenario, seed, n_snp, n_iter, n_burnin, base_out_dir,
                  phi=None, n_ref=500, n_test=5000, ld_hetero=0.15, tune_frac=0.5,
                  cross_trait=('mult',), keep_data=False):
    _check_cross_trait(cross_trait)
    mt_fams = [_mt_family(m) for m in cross_trait]
    name      = scenario['name']
    n_pop     = scenario['n_pop']
    n_trait   = scenario['n_trait']
    rg        = scenario['rg']
    rho_pop   = scenario.get('rho_pop', 0.8)
    h2        = scenario.get('h2', [0.5] * n_trait)
    rho_pheno = scenario.get('rho_pheno', 0.0)
    n_overlap = scenario.get('n_overlap', None)
    group     = scenario.get('group', 'ungrouped')
    frac      = scenario.get('frac_shared_causal', 1.0)
    n_gwas_list = (scenario['n_gwas'] if 'n_gwas' in scenario
                   else ror._build_n_gwas(n_pop, n_trait, scenario['n_gwas_pattern']))
    pop_labels = ror._POP_LABELS[:n_pop]
    n_causal   = max(n_snp // 10, 5)
    phi_tag    = 'auto' if phi is None else '%g' % phi

    rep_dir  = os.path.join(base_out_dir, name, 'seed_%d' % seed)
    data_dir = os.path.join(rep_dir, 'data')
    fit_dir  = os.path.join(rep_dir, 'phi_' + phi_tag)
    os.makedirs(data_dir, exist_ok=True)

    real_ld, sim_extra, genome_k, h2_row = 'ld_panel' in scenario, {}, 1.0, h2
    if real_ld:
        panel, n_snp, h2, n_causal, genome_k = _real_ld_setup(scenario, pop_labels, n_trait)
        sim_extra = dict(ld_panel=panel, gwas_mode='sumstat',
                         true_ld_ref=(scenario.get('ld_ref', 'sample') == 'true'))
        h2_row = ([float(scenario['h2_genome'])] * n_trait if 'genome_m' in scenario else h2)
        print('real-LD mode: chr%s, %d SNPs, %d causal, region h2 %.3g, K = %.1f, '
              'tuning n = %d' % (panel['chrom'], n_snp, n_causal, h2[0], genome_k,
                                 int(round(tune_frac * n_test))))

    simulate_realistic.simulate_realistic(
        n_snp=n_snp, n_causal=n_causal, n_pop=n_pop, n_trait=n_trait,
        n_gwas=n_gwas_list, block_size=ror._BLOCK_SIZE, ld_decay=0.5,
        rg=rg, frac_shared_causal=frac, rho_pop=rho_pop, h2=h2,
        rho_pheno=rho_pheno, n_overlap=n_overlap,
        n_ref=n_ref, n_test=n_test, ld_hetero=ld_hetero,
        pop=pop_labels, out_dir=data_dir, chrom=1, seed=ror._derive_seed(seed, 0),
        **sim_extra)

    n_gwas_dict = {(pp, tt): n_gwas_list[pp][tt]
                   for pp in range(n_pop) for tt in range(n_trait)}
    rho_e = None
    if rho_pheno != 0.0 and n_overlap is not None:
        rho_e = ror._build_rho_e(rho_pheno, n_overlap, n_gwas_dict, n_pop, n_trait)
    bim = os.path.join(data_dir, 'sim_data')
    times = {}

    # ── fits: PRS-CSx (raw GWAS), MTAG -> PRS-CSx, PRS-CSx-MT ─────────────────
    t0 = time.time()
    for tt in range(n_trait):
        ror._run_prscsx(
            data_dir, bim,
            [os.path.join(data_dir, 'sst_%s_trait%d.txt' % (p, tt)) for p in pop_labels],
            [n_gwas_list[pp][tt] for pp in range(n_pop)], pop_labels,
            os.path.join(fit_dir, 'prscsx_t%d' % tt), 'prs_t%d' % tt,
            n_iter, n_burnin, ror._derive_seed(seed, 1, tt), phi=phi)
    times['prscsx'] = time.time() - t0

    t0 = time.time()
    mtag_paths, mtag_n, mtag_used = write_mtag_sst(
        data_dir, pop_labels, n_trait, n_gwas_list, rho_e)
    for tt in range(n_trait):
        ror._run_prscsx(
            data_dir, bim, [mtag_paths[(pp, tt)] for pp in range(n_pop)],
            [mtag_n[(pp, tt)] for pp in range(n_pop)], pop_labels,
            os.path.join(fit_dir, 'mtag_prscsx_t%d' % tt), 'mtag_t%d' % tt,
            n_iter, n_burnin, ror._derive_seed(seed, 3, tt), phi=phi)
    times['mtag_prscsx'] = time.time() - t0

    sst_mt = {(pp, tt): os.path.join(data_dir, 'sst_%s_trait%d.txt' % (pop_labels[pp], tt))
              for pp in range(n_pop) for tt in range(n_trait)}
    for mode, fam in zip(cross_trait, mt_fams):
        # same sampler seed for every coupling, as in the main sweep's mvcs cells
        t0 = time.time()
        ror._run_prscsx_mt(data_dir, bim, sst_mt, n_gwas_dict, pop_labels,
                           os.path.join(fit_dir, fam), 'prs_mt', n_trait,
                           rho_e, n_iter, n_burnin, ror._derive_seed(seed, 2), phi=phi,
                           cross_trait=mode)
        times[fam] = time.time() - t0

    # Posterior effects: post[family][(score_pop_idx, trait)] = (beta, snps)
    post = defaultdict(dict)
    for pp, pop in enumerate(pop_labels):
        for tt in range(n_trait):
            post['prscsx'][(pp, tt)] = _posterior(
                os.path.join(fit_dir, 'prscsx_t%d' % tt), 'prs_t%d' % tt, pop, 0, False)
            post['mtag_prscsx'][(pp, tt)] = _posterior(
                os.path.join(fit_dir, 'mtag_prscsx_t%d' % tt), 'mtag_t%d' % tt, pop, 0, False)
            for fam in mt_fams:
                post[fam][(pp, tt)] = _posterior(
                    os.path.join(fit_dir, fam), 'prs_mt', pop, tt, True)

    def _row(tp, tt, method, fam, n_cand, lam, r):
        return {
            'scenario': name, 'group': group, 'seed': seed,
            'pop': pop_labels[tp], 'trait': tt, 'n_gwas': n_gwas_list[tp][tt],
            'rg': rg, 'frac_shared_causal': frac,
            'n_pop': n_pop, 'n_trait': n_trait,
            'h2': h2_row[tt] if tt < len(h2_row) else h2_row[-1], 'phi': phi_tag,
            'method': method, 'n_candidates': n_cand,
            'ridge_lambda': lam, 'corr_pred': r, 'r2_pred': r * r,
            'time_s': round(times[fam], 1),
            'prscsx_mt_sha': ror.PRSCSX_MT_SHA,
            'prscsx_sha': ror.PRSCSX_SHA,
            'scoring': 'analytic' if real_ld else 'empirical',
            'genome_k': ('%.4g' % genome_k) if real_ld else '',
        }

    if real_ld:
        rows = [_row(*x) for x in _analytic_scores(
            post, mt_fams, data_dir, pop_labels, n_trait, seed, genome_k,
            int(round(tune_frac * n_test)))]
        if not keep_data:       # true LD and reference blocks: ~100s of MB per replicate
            shutil.rmtree(data_dir, ignore_errors=True)
        return rows

    # ── evaluate in each target ancestry: tuning / validation split ──────────
    test = ror._load_test_data(data_dir, pop_labels)
    rng = np.random.RandomState(ror._derive_seed(seed, 4))
    rows = []
    for tp, tpop in enumerate(pop_labels):
        X, Y = test['geno'][tpop], test['pheno'][tpop]
        perm = rng.permutation(X.shape[0])
        n_tune = int(round(tune_frac * X.shape[0]))
        tune, val = perm[:n_tune], perm[n_tune:]

        # candidate scores for every (score ancestry, score trait), per family
        cand = {fam: {k: _score(X, test['name2col'], *bs) for k, bs in d.items()}
                for fam, d in post.items()}

        for tt in range(n_trait):
            y = Y[:, tt]
            res = {}   # method -> (score vector over all test indiv, n_cand, lambda)

            for fam in ['prscsx'] + mt_fams + ['mtag_prscsx']:
                res[fam] = (cand[fam][(tp, tt)], 1, '')

            stacks = {
                'prsxa':           ('prscsx',      [(pp, tt) for pp in range(n_pop)]),
                'prsxtra':         ('mtag_prscsx', sorted(cand['mtag_prscsx'])),
            }
            for fam in mt_fams:
                stacks[fam + '_ridge'] = (fam, sorted(cand[fam]))
            for method, (fam, keys) in stacks.items():
                C = np.column_stack([cand[fam][k] for k in keys])
                # v2's three stacks share `rng`, which also draws the next split;
                # the other couplings' stacks get their own seed so adding one
                # leaves the split and the v2 rows unchanged.
                cv_rng = (rng if fam in ('prscsx', 'mtag_prscsx', 'prscsx_mt') else
                          np.random.RandomState(ror._derive_seed(seed, 5, tp, tt)))
                predict, lam = ridge_cv(C[tune], y[tune], cv_rng)
                res[method] = (predict(C), len(keys), lam)

            for method, (s, n_cand, lam) in res.items():
                r = ror._pearson(s[val], y[val])
                fam = method if method in times else stacks[method][0]
                rows.append(_row(tp, tt, method, fam, n_cand, lam, r))

    n_fallback = sum(not u for u in mtag_used.values())
    if n_fallback:
        print('NOTE: %d (pop, trait) MTAG inputs had mean chi2 <= %.2f; raw GWAS used'
              % (n_fallback, _MTAG_MIN_MEAN_CHI2))
    return rows


# ── collect / summarize ──────────────────────────────────────────────────────
def collect(results_dir, out=None, ref_method='prsxtra'):
    rows = []
    for path in sorted(glob.glob(os.path.join(results_dir, '*', 'seed_*', 'result_prsxtra*.csv'))):
        with open(path) as fh:
            rows.extend(csv.DictReader(fh))
    if not rows:
        sys.exit('No result_prsxtra*.csv files under %s' % results_dir)
    out = out or os.path.join(results_dir, 'all_results_prsxtra.csv')
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=_RESULT_FIELDS)
        w.writeheader()
        w.writerows(rows)
    print('Collected %d rows -> %s\n' % (len(rows), out))

    # paired difference vs ref_method within (scenario, seed, pop, trait, phi)
    by_cell = defaultdict(dict)
    for r in rows:
        by_cell[(r['scenario'], r['phi'], r['pop'], r['trait'], r['seed'])][r['method']] = float(r['corr_pred'])
    methods = sorted({r['method'] for r in rows})
    agg = defaultdict(lambda: defaultdict(list))
    for (sc, phi, pop, tt, _), m in by_cell.items():
        for meth, v in m.items():
            agg[(sc, phi, pop, tt)][meth].append(v)
            if ref_method in m:
                agg[(sc, phi, pop, tt)]['d_' + meth].append(v - m[ref_method])

    print('Mean corr(PRS, y) in validation; [paired diff vs %s +/- SE]' % ref_method)
    for key in sorted(agg):
        g = agg[key]
        n = len(g[methods[0]])
        print('\n%s  phi=%s  %s trait%s  (n=%d)' % (*key, n))
        for meth in methods:
            d = np.array(g['d_' + meth])
            diff = ('' if meth == ref_method or len(d) < 2 else
                    '  [%+.4f +/- %.4f]' % (d.mean(), d.std(ddof=1) / np.sqrt(len(d))))
            print('  %-16s %.4f%s' % (meth, np.mean(g[meth]), diff))


# ── CLI ──────────────────────────────────────────────────────────────────────
def _parse_args():
    p = argparse.ArgumentParser(description='PRS-CSx-MT vs PRSxtra on one simulated replicate.')
    p.add_argument('--collect', metavar='RESULTS_DIR',
                   help='Summarize finished replicates under RESULTS_DIR and exit.')
    p.add_argument('--collect_out', metavar='CSV',
                   help='Where --collect writes the combined CSV '
                        '(default RESULTS_DIR/all_results_prsxtra.csv).')
    p.add_argument('--scenario_name')
    p.add_argument('--seed', type=int)
    p.add_argument('--scenarios_file', default=os.path.join(_script_dir, 'scenarios.json'))
    p.add_argument('--out_dir')
    p.add_argument('--phi', default='auto',
                   help="Global shrinkage for every PRS-CSx/-MT fit: 'auto' (default, "
                        "as in He et al.) or a number such as 1e-2.")
    p.add_argument('--n_snp', type=int, default=2000)
    p.add_argument('--n_iter', type=int, default=1000)
    p.add_argument('--n_burnin', type=int, default=500)
    p.add_argument('--n_ref', type=int, default=500)
    p.add_argument('--n_test', type=int, default=5000,
                   help='Target individuals per ancestry, split into tuning + validation.')
    p.add_argument('--tune_frac', type=float, default=0.5,
                   help='Fraction of the target individuals used to fit ridge weights.')
    p.add_argument('--ld_hetero', type=float, default=0.15)
    p.add_argument('--cross_trait', default='mult',
                   help="PRS-CSx-MT coupling(s), comma-separated: 'mult' (default, as in "
                        "v2), or e.g. 'mult,mvcs' to add the prscsx_mt_mvcs(_ridge) arm.")
    p.add_argument('--keep_data', action='store_true',
                   help='Real-LD mode: keep the replicate\'s data/ (deleted by default).')
    return p.parse_args()


def main():
    args = _parse_args()
    if args.collect:
        collect(args.collect, args.collect_out)
        return
    if args.scenario_name is None or args.seed is None or args.out_dir is None:
        sys.exit('--scenario_name, --seed and --out_dir are required (or use --collect)')

    with open(args.scenarios_file) as fh:
        scenario_map = {s['name']: s for s in json.load(fh)}
    if args.scenario_name not in scenario_map:
        sys.exit('ERROR: scenario "%s" not found in %s'
                 % (args.scenario_name, args.scenarios_file))
    phi = None if args.phi == 'auto' else float(args.phi)
    cross_trait = tuple(dict.fromkeys(m.strip() for m in args.cross_trait.split(',')
                                      if m.strip()))
    _check_cross_trait(cross_trait)

    rows = run_replicate(
        scenario_map[args.scenario_name], args.seed, args.n_snp, args.n_iter,
        args.n_burnin, args.out_dir, phi=phi, n_ref=args.n_ref,
        n_test=args.n_test, ld_hetero=args.ld_hetero, tune_frac=args.tune_frac,
        cross_trait=cross_trait, keep_data=args.keep_data)

    phi_tag = 'auto' if phi is None else '%g' % phi
    csv_path = os.path.join(args.out_dir, args.scenario_name, 'seed_%d' % args.seed,
                            'result_prsxtra_phi%s.csv' % phi_tag)
    with open(csv_path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=_RESULT_FIELDS)
        w.writeheader()
        w.writerows(rows)
    print('Saved %d rows -> %s' % (len(rows), csv_path))


if __name__ == '__main__':
    main()
