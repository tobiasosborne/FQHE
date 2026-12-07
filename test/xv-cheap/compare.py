"""Compare frozen xv-cheap outputs with other routes and published checks."""
import csv
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src/xv-cheap"))

from analyze import OUT
from sphere import ROOT, write_csv


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(line for line in stream if not line.startswith("#")))


def finite_ed(path, energy_column, gap_column, l_column):
    return {
        (int(row["nu"][-1]), int(row["N"]), int(row["twoQ"])):
            (float(row[energy_column]), float(row[gap_column]), float(row[l_column]))
        for row in read(path) if row["kind"] == "main" and row["nu"] in ("1/3","1/5")
    }


def compare():
    mc = {(int(r["m"]),int(r["N"]),int(r["2Q"])): (float(r["energy"]),float(r["se"]))
          for r in read(OUT/"energies.csv")}
    literature = {r["id"]:float(r["value"]) for r in read(ROOT/"ground-truth/ed-energies.csv")}
    ed_b = finite_ed(ROOT/"runs/cl-ed-sphere-b/benchmark.csv",
                     "eps_incl_bg","neutral_gap","L_mult_2")
    ed_a = finite_ed(ROOT/"runs/cl-ed-sphere-b/comparison_main.csv",
                     "eps_main_unscaled","gap_main","L_main_2")
    rows = []

    def add(quantity, m, n, flux, source, check, value, se, reference, reference_se=None):
        rows.append((quantity,m,n,flux,source,check,value,se,reference,reference_se,value-reference))

    for route, table in (("cl-ed-sphere",ed_a),("cl-ed-sphere-b",ed_b)):
        for (m,n,flux), (e,_,_) in table.items():
            value, se = mc[m,n,flux]
            add("finite_energy",m,n,flux,route,"Coulomb ground energy",value,se,e)

    fano_labels = {
        3: ("ED002 ED005 ED008 ED011 ED014 ED017 ED020",
            "ED001 ED004 ED007 ED010 ED013 ED016 ED019 ED022", "ED023", "ED024", "ED056"),
        5: ("ED058 ED060 ED062 ED064 ED066", "ED057 ED059 ED061 ED063 ED065",
            "ED067", "ED068", "ED092"),
    }
    energy_fits = {int(r["m"]):(float(r["intercept"]),float(r["se"]))
                   for r in read(OUT/"energy_fits.csv") if r["density_rescaled"] == "False"
                   and r["degree"] == "2" and r["N_min"] == "16"}
    dispersion = read(OUT/"sma_dispersion.csv")
    minima = {int(r["m"]):(float(r["gap_min"]),float(r["gap_min_se"]))
              for r in read(OUT/"sma_minima.csv") if r["model"] == "0"}
    for m, (fano_trial,fano_ed,bulk_trial,bulk_ed,bulk_roton) in fano_labels.items():
        small_window = []
        for kind, labels in (("Laughlin expectation",fano_trial),("Coulomb ground energy",fano_ed)):
            for n, label in enumerate(labels.split(),start=3):
                flux = m*(n-1)
                value, se = mc[m,n,flux]
                add("finite_energy",m,n,flux,"Fano 1986",label+" "+kind,value,se,literature[label])
                if kind == "Laughlin expectation":
                    small_window.append((n,value,se))
        n, value, se = np.array(small_window).T
        # The source used ordinary least squares. Evaluate the matching window
        # only as a check of the effect of extrapolating such small spheres.
        w = np.linalg.pinv(np.column_stack([np.ones(len(n)),1/n,1/n**2]))[0]
        add("energy_small_window_fit",m,None,None,"Fano 1986",bulk_trial+" matching window",
            w@value,np.linalg.norm(w*se),literature[bulk_trial])
        for label in (bulk_trial,bulk_ed):
            add("energy_infinite",m,None,None,"Fano 1986",label,*energy_fits[m],literature[label])
        add("SMA_min_vs_neutral_min_infinite",m,None,None,"Fano 1986",bulk_roton,
            *minima[m],literature[bulk_roton],0.002 if m==3 else 0.005)

        d = np.array([(float(r["k"]),float(r["gap"]),float(r["gap_se"]))
                      for r in dispersion if r["m"]==str(m) and r["model"]=="0"]).T
        for (ed_m,n,flux), (_,gap,l) in ed_b.items():
            if ed_m != m:
                continue
            k = l/math.sqrt(flux/2)
            add("planar_SMA_vs_finite_neutral_at_k",m,n,flux,"cl-ed-sphere-b",
                f"L/R={k:.10g}", np.interp(k,d[0],d[1]),np.interp(k,d[0],d[2]),gap)

    for n, reference in [(4,-0.4748149),(5,-0.4594024),(6,-0.4499537)]:
        flux = 3*(n-1)
        add("finite_energy",3,n,flux,"cl-cf-mc.md","exact Laughlin expectation",
            *mc[3,n,flux],reference)
    add("energy_infinite",3,None,None,"GMP 1986 Sec. V","quoted MC energy of Laughlin state",
        *energy_fits[3],-0.4100,0.0001)

    write_csv(OUT/"comparisons.csv","test/xv-cheap/compare.py",
              "post-production checks only; see source, observable and matching flux for each row",
              "energy E_C/electron; gap E_C; L/R in 1/ell_B",
              ["observable","m","N","2Q","reference","check","xv","xv_stat_se",
               "reference_value","reference_se","xv_minus_reference"],rows)
    for row in rows:
        print(",".join(str(x) for x in row))


if __name__ == "__main__":
    compare()
