"""Convert the Zenodo xlsx files (doi:10.5281/zenodo.16236508, CC-BY-4.0) to rxx.csv / rxy.csv.  Run: .venv/bin/python -I data/samples/csathy-711/convert.py
Unit conversions: R_xx kOhm -> Ohm (x1000); R_xy h/e^2 -> Ohm with h/e^2 = 25812.80745... Ohm (exact SI 2019). No other processing (no smoothing, no offset removal)."""
import openpyxl, numpy as np, os
here=os.path.dirname(os.path.abspath(__file__)); RK=25812.80745
ws=openpyxl.load_workbook(os.path.join(here,'raw','Fig1.xlsx'),data_only=True).active
a=np.array([r[:3] for r in ws.iter_rows(min_row=2,values_only=True) if r[0] is not None],float)
a=a[np.argsort(a[:,0])]
B=a[:,0]; Rxx=a[:,1]*1e3; Rxy_h=a[:,2]; Rxy=Rxy_h*RK
src="""# Source: W. Hussain, H. Huang, L.N. Pfeiffer, K.W. West, K.W. Baldwin, G.A. Csathy, PNAS Nexus 4, pgaf254 (2025), doi:10.1093/pnasnexus/pgaf254,
#   Fig. 1; same data in Zenodo record 10.5281/zenodo.16236508 (file raw/Fig1.xlsx, CC-BY-4.0). Sample = the sample of Huang et al., Nat. Commun. 15, 1461 (2024).
# Open dataset, NOT digitised. Temperature T = 7.6 mK (He-3 immersion cell, carbon thermometer calibrated against a quartz-fork viscometer). Sample cooled in the dark.
# van der Pauw geometry (square), 3 nA excitation, 13 Hz lock-in. R_xx is the van der Pauw-configuration resistance, NOT rho_xx*L/W of a Hall bar.
# Range 2.000-8.000 T, 6001 points, 1 mT step (decreasing sweep in the file; sorted ascending here). The dataset does NOT reach nu = 1/3 (12.4 T) nor low B (<2 T).
# Zenodo description: lowest-T data were rescaled by 0.5% in density (to align two thermal cycles) -- the stated rescaling applies to B of this trace;
#   a small B-dependent offset was subtracted from R_xx only in the paper's Figs 3-4 (not in Fig. 1 data, per the Zenodo description). R_xx is slightly negative near 2 T (offset)."""
with open(os.path.join(here,'rxx.csv'),'w') as f:
    f.write(src+"\n# Column R_ohm = R_xx in Ohm (file column 'Rxx(kohms)' x 1000).\nB_T,R_ohm\n")
    for b,r in zip(B,Rxx): f.write(f"{b:.4f},{r:.3f}\n")
with open(os.path.join(here,'rxy.csv'),'w') as f:
    f.write(src+f"\n# Column R_ohm = R_xy in Ohm = (file column 'Rxy(h/e^2)') x {RK} Ohm. Values are positive in the file for B>0 (consistent with dictionary sign convention rho_xy=+B/(ne);\n#   whether the lab sign was flipped is not stated by the source). Column Rxy_h_over_e2 repeats the source value.\nB_T,R_ohm,Rxy_h_over_e2\n")
    for b,r,h in zip(B,Rxy,Rxy_h): f.write(f"{b:.4f},{r:.3f},{h:.5f}\n")
# self-check (not fed anywhere): density from nu=1 Hall plateau Rxy=h/e^2 and nu=2: crude estimate
m=np.abs(Rxy_h-1.0)<2e-4; Bc=B[m]; print('nu=1 plateau window (|Rxy-h/e2|<2e-4): ',Bc.min(),Bc.max(), ' n(mid)=',(1*Bc.mean()*1.602176634e-19/6.62607015e-34)/1e4,'cm^-2')
