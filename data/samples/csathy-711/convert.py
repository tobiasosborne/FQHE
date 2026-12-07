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
# van der Pauw wiring [Huang 2024 Methods]; sample shape and size, contact positions and the contact configuration of R_xx and R_xy are NOT stated. R_xx is a van der Pauw-configuration
#   resistance, NOT rho_xx*L/W of a Hall bar.
# Range 2.000-8.000 T, 6001 points, 1 mT step (decreasing sweep in the file; sorted ascending here). The dataset does NOT reach nu = 1/3 (about 12.5 T) nor B < 2 T.
# B axis: exactly as in Fig1.xlsx. NO rescaling is applied here. (Hussain et al. rescale by 0.5% in density only the 7.6 mK panel of their Fig. 2 (= fig2.xlsx column 'T=7.6mK-d')
#   to align two cooldowns: the same 7/11 point sits at 6.590 T here (Fig. 1) and at 6.555 T in Fig. 2d; whether Fig. 1 itself is rescaled is not stated in the paper or the Zenodo description.)
# Zenodo description: 'in our analysis of Rxx data in Fig. 3 and Fig. 4, a small magnetic field dependent offset was subtracted'; whether Fig. 1/2 data carry an offset subtraction is not stated.
#   R_xx is slightly negative near 2 T; kept as published (cause not stated by the source)."""
with open(os.path.join(here,'rxx.csv'),'w') as f:
    f.write(src+"\n# Column R_ohm = R_xx in Ohm (file column 'Rxx(kohms)' x 1000).\nB_T,R_ohm\n")
    for b,r in zip(B,Rxx): f.write(f"{b:.4f},{r:.3f}\n")
with open(os.path.join(here,'rxy.csv'),'w') as f:
    f.write(src+f"\n# Column R_ohm = R_xy in Ohm = (file column 'Rxy(h/e^2)') x {RK} Ohm. Values are positive in the file for B>0 (the sign of the dictionary convention rho_xy=+B/(ne); the\n#   laboratory voltage-lead polarity is not stated by the source). Column Rxy_h_over_e2 repeats the source value.\nB_T,R_ohm,Rxy_h_over_e2\n")
    for b,r,h in zip(B,Rxy,Rxy_h): f.write(f"{b:.4f},{r:.3f},{h:.5f}\n")
# ---- consistency checks (printed only; never fed anywhere). Fields are those of the Fig. 1 file, unscaled. ----
h=6.62607015e-34; e=1.602176634e-19; n_stated=1.01e15           # m^-2, stated density [Hussain Methods]
nhe=n_stated*h/e                                                 # T, field of nu = 1
print('n h/e = %.6f T;  nu=1/3 at %.3f T (outside the data range)'%(nhe,3*nhe))
i0=np.argmin(abs(B-nhe)); m=np.abs(Rxy_h-1.0)<2e-4
lo=hi=i0
while lo>0 and m[lo-1]: lo-=1
while hi<len(B)-1 and m[hi+1]: hi+=1
print('nu=1: contiguous window |Rxy/R_K - 1|<2e-4 around n h/e: %.3f-%.3f T (midpoint %.4f T -> n = %.4fe11 cm^-2); the full set of such points is not contiguous (%d points, Rxx up to %.1f Ohm) and is NOT used'%(
    B[lo],B[hi],0.5*(B[lo]+B[hi]),0.5*(B[lo]+B[hi])*e/h/1e15,m.sum(),Rxx[m].max()))
w=(B>=4.1)&(B<=4.3)
print('R_xx noise window 4.1-4.3 T (central nu=1 plateau): min %.2f, max %.2f Ohm; Rxy/(h/e2) in %.5f..%.5f'%(Rxx[w].min(),Rxx[w].max(),Rxy_h[w].min(),Rxy_h[w].max()))
print('downward steps of R_xy between consecutive points: %d of %d (R_xy increases overall, not monotonically)'%((np.diff(Rxy_h)<0).sum(),len(B)-1))
for lab,nu,Bc in (('2',2,2.089),('1',1,4.177),('2/3',2/3,6.259),('7/11',7/11,6.590),('3/5',3/5,6.981)):
    i=np.argmin(abs(B-Bc)); print('nu=%-5s nominal %.5f T | read at B=%.3f T: nh/(eB)=%.5f, Rxy/RK=%.5f (1/nu=%.5f), Rxx=%.2f Ohm'%(lab,nhe/nu,B[i],nhe/B[i],Rxy_h[i],1/nu,Rxx[i]))
