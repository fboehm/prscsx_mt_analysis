"""Summarise the shared-causal arm (standard library only).

  python3 summarize.py [runs_dir] [real_ld_runs_dir]

Real chr22 LD, EUR 300k / EAS 50k, cap kept, as in ../real_ld. Each trait has
the same number of causal SNPs; a fraction f of them is shared by both traits,
with effects correlated at rg; the rest are private to each trait. The realised
genetic correlation is therefore f x rg. Arms here: f 1 rg 0.4, f 0.5 (rg 0.8
and 0) and f 0. The f = 1 arms at rg 0.8 and 0 come from ../real_ld/runs.

f 1 rg 0.4 and f 0.5 rg 0.8 have the same realised correlation (0.4); the
difference between them is purely how many causal SNPs the traits share.

'rel' = analytic corr(PRS, y) / sqrt(h2_region), mean over the two traits.
'gain' = mvcs - PRS-CSx in rel, paired by seed within an arm. Comparisons
between arms are unpaired (different data).

Decomposition, at each f:
  location sharing = gain(f, rg 0) - gain(f 0)      shared psi, no correlation
  effect borrowing = gain(f, rg 0.8) - gain(f, rg 0) correlated effects on top
"""
import csv, glob, json, math, os, re, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'runs')
RL_RUNS = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, '..', 'real_ld', 'runs')
POPS, PHIS = ['EUR', 'EAS'], ['auto', 'fixed']
CONFIGS = [(1.0, 0.8), (1.0, 0.4), (0.5, 0.8), (1.0, 0.0), (0.5, 0.0), (0.0, 0.0)]   # (f, rg)


def arm_key(sc):
    m = re.match(r'sc_h([\d.]+)_pi(\d+)_f([\d.]+)_rg([\d.]+)$', sc)
    if m:
        return float(m.group(1)), int(m.group(2)), float(m.group(3)), float(m.group(4))
    m = re.match(r'rl_h([\d.]+)_pi(\d+)_N300k_rg([\d.]+)$', sc)
    if m:
        return float(m.group(1)), int(m.group(2)), 1.0, float(m.group(3))
    return None


rel = defaultdict(dict)      # (h2, pi, f, rg, phi, pop, method) -> seed -> rel
trace = defaultdict(dict)    # (h2, pi, f, rg, phi) -> seed -> record
src = {}
for runs, pat, tpat in ((RUNS, 'sc_*', 'trace_sc_*_seed*.json'),
                        (RL_RUNS, 'rl_*_N300k_*', 'trace_rl_*_N300k_*_seed*.json')):
    for fn in glob.glob(os.path.join(runs, pat, 'seed_*', 'pred_analytic.csv')):
        k = arm_key(fn.split(os.sep)[-3])
        if k is None:
            continue
        seed = int(fn.split('seed_')[1].split(os.sep)[0])
        acc = defaultdict(list)
        for row in csv.DictReader(open(fn)):
            acc[(row['phi_mode'], row['pop'], row['method'])].append(
                float(row['corr_pred_analytic']) / math.sqrt(float(row['h2'])))
        for (phi, pop, m), v in acc.items():
            rel[k + (phi, pop, m)][seed] = sum(v) / len(v)
        src[k] = runs
    for fn in glob.glob(os.path.join(runs, tpat)):
        mo = re.search(r'trace_(.+)_seed(\d+)\.json$', fn)
        k = arm_key(mo.group(1)) if mo else None
        if k is None:
            continue
        for rec in json.load(open(fn)):
            trace[k + ('auto' if rec['phi'] is None else 'fixed',)][int(mo.group(2))] = rec
if not rel:
    sys.exit('no pred_analytic.csv under %s' % RUNS)


def ms(x):
    x = list(x.values()) if isinstance(x, dict) else list(x)
    n = len(x)
    if n == 0:
        return float('nan'), float('nan'), 0
    m = sum(x) / n
    return m, (math.sqrt(sum((v - m) ** 2 for v in x) / (n - 1) / n) if n > 1 else float('nan')), n


def fmt(x, f='%+.3f'):
    m, s, n = ms(x)
    return (f + ' (%.3f)%s') % (m, s, '' if n == 10 else ' n=%d' % n) if n else '      -        '


def gain(h2, pi, f, rg, phi, pop):
    a, b = rel[(h2, pi, f, rg, phi, pop, 'prscsx_mt')], rel[(h2, pi, f, rg, phi, pop, 'prscsx')]
    return {s: a[s] - b[s] for s in a if s in b}


def r_of(h2, pi, f, rg, phi, pop):
    return {s: rec['r'][pop] for s, rec in trace[(h2, pi, f, rg, phi)].items()}


def dfmt(a, b):
    (ma, sa, na), (mb, sb, nb) = ms(a), ms(b)
    if not (na and nb):
        return '      -        '
    return '%+.3f (%.3f)' % (ma - mb, math.sqrt(sa ** 2 + sb ** 2))


shas = {'PRScsx_mt %s, PRScsx %s' % (r['prscsx_mt_sha'][:7], r['prscsx_sha'][:7])
        for v in trace.values() for r in v.values()}
print('samplers: ' + '; '.join(sorted(shas)))
print('f = 1 arms read from %s' % os.path.normpath(RL_RUNS))
print('\n=== replicates done per arm, of 10 ===')
for h2 in (0.1, 0.5):
    for pi in (1, 10):
        for f, rg in CONFIGS:
            got = rel[(h2, pi, f, rg, 'auto', 'EUR', 'prscsx')]
            print('  h2 %-3g pi %2d%%  f %-3g rg %-3g  %2d%s' % (
                h2, pi, f, rg, len(got), '' if len(got) == 10 else
                '  missing %s' % sorted(set(range(1, 11)) - set(got))))

cols = ['f%g rg%g (rg_eff %.1f)' % (f, rg, f * rg) for f, rg in CONFIGS]
for title, fn in (('mvcs - PRS-CSx, share of ceiling (paired within arm)', gain),
                  ('mvcs learned r (realised genetic correlation = f x rg)', r_of)):
    print('\n=== %s ===' % title)
    print('%-5s %-3s %-4s %-4s  %s' % ('phi', 'pop', 'h2', 'pi%', '  '.join('%-22s' % c for c in cols)))
    for phi in PHIS:
        for pop in POPS:
            for h2 in (0.1, 0.5):
                for pi in (1, 10):
                    print('%-5s %-3s %-4g %-4d  %s' % (phi, pop, h2, pi, '  '.join(
                        '%-22s' % fmt(fn(h2, pi, f, rg, phi, pop)) for f, rg in CONFIGS)))
            print()

print('=== same realised rg 0.4: all causal SNPs shared (f1 rg0.4) minus half shared (f0.5 rg0.8) ===')
for phi in PHIS:
    for pop in POPS:
        for h2 in (0.1, 0.5):
            for pi in (1, 10):
                print('%-5s %-3s h2 %-3g pi %2d%%  f1 rg0.4 %s  f0.5 rg0.8 %s  difference %s' % (
                    phi, pop, h2, pi, fmt(gain(h2, pi, 1.0, 0.4, phi, pop)),
                    fmt(gain(h2, pi, 0.5, 0.8, phi, pop)),
                    dfmt(gain(h2, pi, 1.0, 0.4, phi, pop), gain(h2, pi, 0.5, 0.8, phi, pop))))
        print()

print('=== decomposition of the gain (unpaired across arms) ===')
print('%-5s %-3s %-4s %-4s  %-19s %-19s %-19s %-19s' % (
    'phi', 'pop', 'h2', 'pi%', 'location f1', 'location f0.5', 'effects f1', 'effects f0.5'))
for phi in PHIS:
    for pop in POPS:
        for h2 in (0.1, 0.5):
            for pi in (1, 10):
                g = {c: gain(h2, pi, c[0], c[1], phi, pop) for c in CONFIGS}
                print('%-5s %-3s %-4g %-4d  %-19s %-19s %-19s %-19s' % (
                    phi, pop, h2, pi,
                    dfmt(g[(1.0, 0.0)], g[(0.0, 0.0)]), dfmt(g[(0.5, 0.0)], g[(0.0, 0.0)]),
                    dfmt(g[(1.0, 0.8)], g[(1.0, 0.0)]), dfmt(g[(0.5, 0.8)], g[(0.5, 0.0)])))
        print()
