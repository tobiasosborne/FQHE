"""Compare runs/cl-ed-sphere-b/benchmark.csv with ground-truth/ed-energies.csv
(Fano-Ortolani-Colombo 1986 only; refs/fano-1986-configuration/paper.pdf).
Validation only: reads ground truth, never feeds it into the ED code, and
does not change any benchmark number. Tracked copy of the comparison
(originally a scratch script) so the comparison regenerates from a fresh
checkout:  bin/light -- .venv/bin/python src/cl-ed-sphere-b/compare_groundtruth.py

Conventions per compared quantity (also written into the CSV header):
* eps_exact (Fano Tables I, V and the nu=2/5 Table IX row): ground-state
  energy per particle including the uniform +Ne background, total shift
  -N^2/(2R) with R = sqrt(Q0) of the parent sector (electron-background
  -N^2/R plus background self-energy +N^2/(2R); Fano text following
  Eq. (22)), in that sector's E_C unit. Parent flux 2Q0, L=0 ground state;
  this code's minimal-|Lz| block has the same dimension Fano tabulate.
* neutral_gap_Delta_exc (Fano Tables IV, VIII): exciton (neutral) gap,
  a total-energy difference at fixed (N, 2Q0) above the L=0 ground state,
  so the background terms cancel; interaction-only LLL energies.
* eps_tilde_quasihole / eps_tilde_quasiparticle (Fano Tables II, III):
  constant-radius proper energies in the PARENT sector's magnetic-length
  unit (R = sqrt(Q0) lB fixed, so sqrt(Q'/Q0) converts the charged
  sector's interaction energy to the parent unit). The charged sector
  carries the adjusted background charge (N -/+ 1/m)e, i.e. shift
  -(N^2 - 1/m^2)/(2R) instead of -N^2/(2R), m=3:
    eps~ = sqrt(Q'/Q0) E_int(N,Q') - E_int(N,Q0) + 1/(2 m^2 sqrt(Q0)),
  Q' = Q0 +/- 1/2, E_int the interaction-only LLL ground energy of the
  sector. Sector selection differs: Fano's Eq. (48) starting vectors
  select the L = N/2 multiplet in |Lz| = N/2 blocks (their tabulated CI
  dimensions), whereas this code diagonalises the full minimal-|Lz|
  block (larger, e.g. at N=5 hole/particle 102/49 here vs 98/46 in Fano)
  and finds the same L = N/2 ground multiplet. n_def = +1 (hole) / -1
  (particle) in dictionary notation.
* Delta_tilde_finiteN (Fano Table IV, Delta column): the finite-N sum
  eps~_- + eps~_+ in the parent unit. It is a finite-size charge-gap
  estimator, NOT the dictionary bulk Delta_c, which is its
  thermodynamic limit (th-gaps); no extrapolation is made here.

Printed precision: Fano print eps to 6 decimals and the exciton gaps of
Tables IV/VIII to 5 decimals, so residuals are expected at the
rounding level of those tables (for gaps formed from per-particle
energies, N times the 6th-decimal rounding). This script reports the
residuals as they are; agreement "to the last printed decimal" is not
claimed where it does not hold.
Output: runs/cl-ed-sphere-b/comparison_groundtruth.csv
"""
import csv, os, re
import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")

def load(p):
    lines = [l for l in open(os.path.join(ROOT, p)) if not l.startswith('#')]
    return list(csv.DictReader(lines))

ours = {(r['kind'], r['nu'], int(r['N'])): r for r in load('runs/cl-ed-sphere-b/benchmark.csv')}
gt = list(csv.DictReader(open(os.path.join(ROOT, 'ground-truth/ed-energies.csv'))))

def getN(r):
    m = re.search(r'\bN=(\d+)', r['system'])
    return int(m.group(1)) if m else None

out = []
def add(id_, what, nu, N, ours_v, gt_v, extra=''):
    out.append(dict(gt_id=id_, quantity=what, nu=nu, N=N, ours=f"{ours_v:.8f}",
                    ground_truth=f"{gt_v:.8f}", diff=f"{ours_v-gt_v:+.3e}", note=extra))

for r in gt:
    q, N, v = r['quantity'], getN(r), float(r['value'])
    if N is None:
        continue
    if q.startswith('ground-state energy per particle E(1/3), exact') and ('main','1/3',N) in ours:
        add(r['id'],'eps_exact','1/3',N,float(ours[('main','1/3',N)]['eps_incl_bg']),v)
    elif q.startswith('ground-state energy per particle E(1/5), exact') and ('main','1/5',N) in ours:
        add(r['id'],'eps_exact','1/5',N,float(ours[('main','1/5',N)]['eps_incl_bg']),v)
    elif q.startswith('ground-state energy per particle E(nu)') and 'nu=2/5' in r['system'] and ('main','2/5',N) in ours:
        add(r['id'],'eps_exact','2/5',N,float(ours[('main','2/5',N)]['eps_incl_bg']),v)
    elif q.startswith('exciton (neutral) energy') and ('main','1/3',N) in ours:
        o = ours[('main','1/3',N)]
        add(r['id'],'neutral_gap_Delta_exc','1/3',N,float(o['neutral_gap']),v,
            f"L ours={o['L_mult_2']} GT system: {r['system'].split(',')[-1].strip()}")
    elif q.strip() == 'exciton energy Delta_exc' and ('main','1/5',N) in ours:
        o = ours[('main','1/5',N)]
        add(r['id'],'neutral_gap_Delta_exc','1/5',N,float(o['neutral_gap']),v,
            f"L ours={o['L_mult_2']} GT system: {r['system'].split(',')[-1].strip()}")

# proper energies at 1/3 from raw sector energies
m = 3
proper = {}
for N in range(4, 11):
    main = ours.get(('main','1/3',N))
    if not main: continue
    Q0 = int(main['twoQ'])/2; E0 = float(main['E0_int'])
    for kind in ('quasihole','quasiparticle'):
        s = ours.get((kind,'1/3',N))
        if not s: continue
        Qp = int(s['twoQ'])/2
        proper[(kind,N)] = np.sqrt(Qp/Q0)*float(s['E0_int']) - E0 + 1.0/(2*m*m*np.sqrt(Q0))

for r in gt:
    q, N, v = r['quantity'], getN(r), float(r['value'])
    if N is None: continue
    if q.startswith('quasihole energy eps~_-(1/3) (proper') and ('quasihole',N) in proper:
        add(r['id'],'eps_tilde_quasihole','1/3',N,proper[('quasihole',N)],v)
    elif q.startswith('quasiparticle energy eps~_+(1/3) (proper') and ('quasiparticle',N) in proper:
        add(r['id'],'eps_tilde_quasiparticle','1/3',N,proper[('quasiparticle',N)],v)
    elif q.startswith('charge (quasiparticle+quasihole)') and ('quasihole',N) in proper and ('quasiparticle',N) in proper:
        add(r['id'],'Delta_tilde_finiteN','1/3',N,proper[('quasihole',N)]+proper[('quasiparticle',N)],v)

out.sort(key=lambda d: (d['quantity'], d['nu'], d['N']))
with open(os.path.join(ROOT, 'runs/cl-ed-sphere-b/comparison_groundtruth.csv'),'w',newline='') as f:
    f.write('# cl-ed-sphere-b vs ground-truth/ed-energies.csv (Fano-Ortolani-Colombo 1986, refs/fano-1986-configuration/paper.pdf); energies E_C\n')
    f.write('# produced by src/cl-ed-sphere-b/compare_groundtruth.py (tracked) from runs/cl-ed-sphere-b/benchmark.csv; ground truth is read only here, never by the ED code\n')
    f.write('# eps_exact: Fano Tables I/V (+2/5 Table IX), per-particle energy incl. uniform +Ne background (total -N^2/(2R), R=sqrt(Q0)), parent-sector unit, L=0 ground state, minimal-|Lz| block of Fano tabulated dimension\n')
    f.write('# neutral_gap_Delta_exc: Fano Tables IV/VIII exciton gap, total-energy difference at fixed (N,2Q0) above L=0 ground state, background cancels, interaction-only LLL; excitation L in note\n')
    f.write('# eps_tilde_*: Fano Tables II/III constant-R proper energies in the PARENT magnetic-length unit; charged background (N-/+1/3)e, i.e. eps~=sqrt(Qp/Q0)E_int(Qp)-E_int(Q0)+1/(18 sqrt(Q0)); Fano select L=N/2 via Eq. (48) starting vectors in |Lz|=N/2 blocks, this code uses the full minimal-|Lz| block and finds the same L0=N/2 multiplet (n_def=+1 hole, -1 particle)\n')
    f.write('# Delta_tilde_finiteN: finite-N sum eps~-+eps~+ (Fano Table IV); a finite-size estimator, not the dictionary bulk Delta_c (thermodynamic limit, th-gaps)\n')
    f.write('# printed precision: eps 6 decimals, exciton gaps 5 decimals; residuals at that rounding level are expected and reported as-is\n')
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), lineterminator="\n")
    w.writeheader(); w.writerows(out)
mx = {}
for d in out:
    mx[d['quantity']] = max(mx.get(d['quantity'],0), abs(float(d['diff'])))
print(f"{len(out)} comparisons")
for k,v in sorted(mx.items()): print(f"  {k}: max|diff| = {v:.3e}  (n={sum(1 for d in out if d['quantity']==k)})")
for d in out:
    if abs(float(d['diff'])) > 2e-5: print('  LARGE:', d)
