"""xv-mobility round 2: summary tables from runs/xv-mobility/<sample>/<variant>/ and routea2_*.csv.
usage: .venv/bin/python src/xv-mobility/summarise_r2.py  -> runs/xv-mobility/summary_r2.txt"""
import csv, glob, os, math, statistics as st
R = os.path.join(os.path.dirname(__file__), '..', '..', 'runs', 'xv-mobility')
out = []
def P(*a): out.append(' '.join(str(x) for x in a))
def rd(f):
    rows = [r for r in csv.reader(open(f)) if r and not r[0].startswith('#')]
    return [dict(zip(rows[0], r)) for r in rows[1:]]
V = ['tf_att', 'tf_rep', 'rpa_att', 'rpa_rep']
central = {'csathy-711': ('281.095', '5.0500e+10'), 'chung-2021-n1.0': ('284.395', '5.0000e+10')}
for s in ['csathy-711', 'chung-2021-n1.0']:
    P(f'== {s}')
    for v in V:
        f = f'{R}/{s}/{v}/scan.csv'
        if not os.path.exists(f): P(v, 'missing'); continue
        D = rd(f); zd, nd = central[s]
        def pick(mech, Nw):
            return [x for x in D if x['z_d_nm'] == zd and x['nd_side_cm2'] == nd and x['N_well_cm3'] == Nw and x['mechanism'] == mech][0]
        c = pick('total', '1.2500e+13'); lo = pick('total', '1.0000e+13')
        bw = pick('bg_well', '1.2500e+13'); bb = pick('bg_barrier', '1.2500e+13')
        # fixed-ratio limit: transport rate ratio of the background (well + barrier) alone
        rb = 1/float(bw['tau_t_born_ps']) + 1/float(bb['tau_t_born_ps']); re = 1/float(bw['tau_t_exact_ps']) + 1/float(bb['tau_t_exact_ps'])
        tot = [x for x in D if x['mechanism'] == 'total' and float(x['N_well_cm3']) > 0]
        rem = [x for x in D if x['mechanism'] == 'total' and float(x['N_well_cm3']) == 0]
        P(f"{v:8s} central: mu {float(c['mu_born_cm2Vs'])/1e6:.3f} -> {float(c['mu_exact_cm2Vs'])/1e6:.3f}e6 (x{float(c['ratio_mu_exact_over_born']):.4f}); "
          f"tau_q {float(c['tau_q_born_ps']):.4f} -> {float(c['tau_q_exact_ps']):.4f} ps (x{float(c['ratio_tau_q_exact_over_born']):.4f}); "
          f"low pair mu {float(lo['mu_exact_cm2Vs'])/1e6:.3f}e6 (x{float(lo['ratio_mu_exact_over_born']):.4f}); well-only mu x{float(bw['ratio_mu_exact_over_born']):.4f}, barrier x{float(bb['ratio_mu_exact_over_born']):.4f}; fixed-ratio limit x{rb/re:.4f}")
        P(f"{'':8s} sweep (bg>0, {len(tot)} pts): mu x{min(float(x['ratio_mu_exact_over_born']) for x in tot):.4f}-{max(float(x['ratio_mu_exact_over_born']) for x in tot):.4f}, "
          f"tau_q x{min(float(x['ratio_tau_q_exact_over_born']) for x in tot):.4f}-{max(float(x['ratio_tau_q_exact_over_born']) for x in tot):.4f}; remote-only mu x{min(float(x['ratio_mu_exact_over_born']) for x in rem):.5f}-{max(float(x['ratio_mu_exact_over_born']) for x in rem):.5f}")
        cal = f'{R}/{s}/{v}/calibration.csv'
        if os.path.exists(cal):
            C = rd(cal); P(f"{'':8s} calibration N_well: " + ', '.join(f"{x['route']} {float(x['N_well_cm3'])/1e12:.3f}e12" for x in C))
        sz = rd(f'{R}/{s}/{v}/sigma_z.csv')
        inw = [x for x in sz if float(x['z_nm']) <= 24.5 + 1e-9]
        P(f"{'':8s} in-well sigma_tr ratio {min(float(x['ratio_tr']) for x in inw):.4f}-{max(float(x['ratio_tr']) for x in inw):.4f}; sigma_tot {min(float(x['ratio_tot']) for x in inw):.4f}-{max(float(x['ratio_tot']) for x in inw):.4f}; "
          f"Friedel in-well {min(float(x['friedel']) for x in inw):+.4f}..{max(float(x['friedel']) for x in inw):+.4f}; centre U(1nm) {float(sz[0]['U1nm_meV']):+.2f} meV, ratio_tr(0) {float(sz[0]['ratio_tr']):.4f}, delta0 {float(sz[0]['delta0']):+.4f}")
# route (a) ensembles
P('== route (a) round 2 ensembles (ratios to the same-config second order; T = same-config single-site exact-T prediction)')
for f in sorted(glob.glob(f'{R}/routea2_ens_*.csv')):
    D = rd(f); tag = D[0]['tag']
    for (t1, t2) in sorted(set((x['t1'], x['t2']) for x in D), key=lambda w: (float(w[0]), float(w[1]))):
        W = [x for x in D if x['t1'] == t1 and x['t2'] == t2]
        rt = [float(x['t_x'])/float(x['t_2']) for x in W]; rT = [float(x['t_T'])/float(x['t_2']) for x in W]
        rq = [float(x['q_x'])/float(x['q_2']) for x in W]; rqT = [float(x['q_T'])/float(x['q_2']) for x in W]
        # ratio of ensemble-summed rates (estimator of the disorder-averaged rate)
        Rt = sum(float(x['t_x']) for x in W)/sum(float(x['t_T']) for x in W); Rq = sum(float(x['q_x']) for x in W)/sum(float(x['q_T']) for x in W)
        se = lambda a: st.stdev(a)/math.sqrt(len(a)) if len(a) > 1 else float('nan')
        P(f"{tag} z={W[0]['z_nm']} n={W[0]['ni_cm2']} Z={W[0]['Z']} N={W[0]['N']} L={W[0]['L_nm']} runs={len(W)} seeds={len(set(x['seed'] for x in W))} win[{t1},{t2}]: "
          f"t: x/2 {st.mean(rt):.4f}+-{se(rt):.4f} (sd {st.stdev(rt):.3f}), T/2 {st.mean(rT):.4f}, sum x/sum T {Rt:.4f} | q: x/2 {st.mean(rq):.4f}+-{se(rq):.4f}, T/2 {st.mean(rqT):.4f}, sum x/sum T {Rq:.4f}")
# disorder-averaged correlators: average p(t) and |a(t)|^2 over all runs of an ensemble, then fit -ln<p>, -ln<|a|^2>
P('== route (a): slopes of -ln<p> and -ln<|a|^2> (ensemble-averaged correlators) vs ensemble-averaged predictions')
def slope(t, y, t1, t2):
    sel = [(a, b) for a, b in zip(t, y) if t1 - 1e-9 <= a <= t2 + 1e-9]
    xm = sum(a for a, _ in sel)/len(sel); ym = sum(b for _, b in sel)/len(sel)
    return sum((a-xm)*(b-ym) for a, b in sel)/sum((a-xm)**2 for a, _ in sel)
for tag in sorted(set(os.path.basename(f).split('_z')[0] for f in glob.glob(f'{R}/series2/ens_*.csv'))):
    fs = sorted(glob.glob(f'{R}/series2/{tag}_z*.csv'))
    S = [rd(f) for f in fs]; n = min(len(x) for x in S); t = [float(S[0][i]['t_ps']) for i in range(n)]
    avg = lambda key, fn=lambda v: v: [sum(fn(float(x[i][key])) for x in S)/len(S) for i in range(n)]
    p = avg('p'); a2 = avg('mlog_abs2_a', lambda v: math.exp(-v))
    ST = avg('ST_mom'); S2 = avg('S2_mom'); STq = avg('ST_surv'); S2q = avg('S2_surv')
    for (t1, t2) in [(3, 5), (5, 10), (10, 15), (3, 15)] + ([(3, t[-1]), (15, t[-1])] if t[-1] > 15 else []):
        if t2 > t[-1] + 1e-9: continue
        sp = slope(t, [-math.log(v) for v in p], t1, t2); sa = slope(t, [-math.log(v) for v in a2], t1, t2)
        P(f"{tag} runs={len(S)} win[{t1},{t2}]: -ln<p> slope / <S_T> slope {sp/slope(t, ST, t1, t2):.4f}, / <S_2> {sp/slope(t, S2, t1, t2):.4f} | -ln<|a|^2> / <S_T> {sa/slope(t, STq, t1, t2):.4f}, / <S_2> {sa/slope(t, S2q, t1, t2):.4f}")
open(f'{R}/summary_r2.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
