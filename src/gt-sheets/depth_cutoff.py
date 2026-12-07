"""Depth cutoff of the AlGaAs background slabs (hypothesis H_background_regions, params.barrier_depth_nm): convergence of the dis-donors TRANSPORT
rate (mobility) and QUANTUM rate (tau_q) with the barrier depth on each side, for the CENTRAL hypotheses of each sheet.

C22 Sec. V.1 (p. 5) says contributions from layers with z >~ 200 nm 'have minimal impact on the scattering rate' (transport); this script tests it
for the model used here and, separately, for the quantum lifetime.  The reference is the 3200 nm barrier depth (the table reports every depth
relative to it).

SHEET-DRIVEN: the sample list is the four sheets; for each sheet every choosable hypothesis is set to its "central" value through
`disorder.load_sheet` (so the central donor sheet, donor distance, background pair, density and temperature are the sheet's, and a changed sheet
changes the cases); only the barrier depth is varied, the slabs being rebuilt from the sheet's own two background densities.  Nothing about a
sample is typed in this file.   Run: bin/light -- .venv/bin/python -I src/gt-sheets/depth_cutoff.py [out.csv]
"""
import dataclasses, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import hashlib
import sheets, disorder

SAMPLES = ["csathy-711", "chung-2021-n1.0", "pan-2003-n1.0", "nakamura-2020"]
DEPTHS = (100.0, 200.0, 400.0, 800.0, 1600.0, 3200.0)
REFERENCE_NM = 3200.0


def central_choices(sp):
    """Every choosable hypothesis of the sheet at its central value (a calculated distance and a calibrated background are not choices)."""
    names = [sp.density[0], sp.temperature[0], sp.donor_sheet[0], sp.distance[0] if sp.distance[1] is not None else None]
    if sp.bg_names: names += list(sp.bg_names)
    return {n: "central" for n in names if n}


def central_model(sample):
    sh = sheets.load(ROOT / f"data/samples/{sample}/sheet.toml")
    return disorder.load_sheet(sh, central_choices(disorder.spec(sh)))


def study(sample, depths=DEPTHS):
    m = central_model(sample)
    n_gaas, n_algaas = m.bg_regions[0][1], m.bg_regions[1][1]       # m^-3, from the sheet's central pair
    out = []
    for L in depths:
        mL = dataclasses.replace(m, bg_regions=disorder.background_regions(m.sheet.width, L * 1e-9, n_gaas, n_algaas))
        r = disorder.rates(mL)
        out.append((L, r["mu_total"], r["tau_q_ps"]))
    return m, out


if __name__ == "__main__":
    SHA = hashlib.sha256((ROOT / "src/dis-donors/dis_donors.py").read_bytes()).hexdigest()
    out = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "scratch/gt-sheets/depth_cutoff.csv")
    lines = [f"# dis_donors.py sha256 {SHA}; reference depth {REFERENCE_NM:g} nm; central hypotheses read from the sheets through disorder.load_sheet",
             "sample,d_s_nm,N_d_cm2,GaAs_cm3,AlGaAs_cm3,barrier_depth_nm,mu_cm2Vs,tau_q_ps,mu_rel_to_3200,tauq_rel_to_3200"]
    for s in SAMPLES:
        m, res = study(s); ref = [r for r in res if r[0] == REFERENCE_NM][0]
        for L, mu, tq in res:
            lines.append(f"{s},{m.sheet.d_s*1e9:.6g},{m.sheet.n_d/1e4:.6g},{m.bg_regions[0][1]/1e6:.6g},{m.bg_regions[1][1]/1e6:.6g},{L:g},{mu:.6g},{tq:.6g},{mu/ref[1] - 1:+.3e},{tq/ref[2] - 1:+.3e}")
            print(lines[-1])
    Path(out).write_text("\n".join(lines) + "\n")
    print("wrote", out)
