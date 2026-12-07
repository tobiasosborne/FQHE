"""Convert Nature Materials Source Data (MOESM4: Source Data Fig. 3) to rxx.csv.  Run: .venv/bin/python -I data/samples/chung-2021-n1.0/convert.py
Columns used: 'Fig 3(a)' B (T), R (ohm). No processing except sorting by B ascending and dropping B<0 points."""
import csv, numpy as np, os
here=os.path.dirname(os.path.abspath(__file__))
rows=list(csv.reader(open(os.path.join(here,'raw','moesm4.csv'))))
a=np.array([(float(r[0]),float(r[1])) for r in rows[2:] if r[0] not in ('','--') and r[1] not in ('','--')],float)
n_all=len(a); a=a[a[:,0]>=0]; a=a[np.argsort(a[:,0])]
hdr=f"""# Source: Y.J. Chung, K.A. Villegas Rosales, K.W. Baldwin, P.T. Madathil, K.W. West, M. Shayegan, L.N. Pfeiffer, Nature Materials 20, 632-637 (2021),
#   doi:10.1038/s41563-021-00942-3, Fig. 3(a); numbers from the journal's Source Data file 41563_2021_942_MOESM4_ESM.csv (local copy raw/moesm4.csv). Open data, NOT digitised.
# Sample: n ~ 1.0e11 cm^-2 doping-well sample (main text points to SI Table 1 for this sample's layer structure; the table row matching n~1.0e11 is n=1.00e11, mu=36e6, s1=136, s2=120, w=50.0 nm -- matched by density only; see sheet.toml).
# Temperature T ~ 30 mK (dilution refrigerator; the paper says T ~ 30 mK). Sample illuminated with red LED at 4 K before cooldown.
# van der Pauw configuration, typical sample size 4 mm x 4 mm (stated for the samples of the paper, [C21 Methods]); contacts and the contact configuration of THIS trace are NOT stated. R_xx is a four-terminal resistance, not rho_xx L/W.
# NO R_xy in this source. Range B = {a[:,0].min():.4f} .. {a[:,0].max():.4f} T, {len(a)} points (file has {n_all} incl. B<0 points: {n_all-len(a)} dropped).
# R_xx values can be slightly negative (min {a[:,1].min():.2f} Ohm) = instrument offset, kept as in source.
B_T,R_ohm"""
with open(os.path.join(here,'rxx.csv'),'w') as f:
    f.write(hdr+'\n')
    for b,r in a: f.write(f"{b:.5f},{r:.4f}\n")
print(len(a),a[:,0].min(),a[:,0].max())
# self-check: find minima positions -> n from nu=2/5, 1/3 etc.  (printed only)
m=a[:,0]>11.8; i=np.argmin(a[m,1]); print('min R in B>11.8 at', a[m,0][i], a[m,1][i])
