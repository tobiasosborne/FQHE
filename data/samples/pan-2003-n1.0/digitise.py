"""Vector-path digitisation of the R_xx curve of Pan et al., arXiv:cond-mat/0303429, Fig. 1 (page 5 of the arXiv PDF).
Run:  .venv/bin/python -I data/samples/pan-2003-n1.0/digitise.py
The figure is a vector graphic: axis ticks and the data polyline are PDF path objects, so the pixel->value
transform has no rasterisation or pixel error; its accuracy is set by the tick coordinates stored in the PDF (the fit residual below is that scatter, 1.7e-4 kOhm in R: larger than numerical roundoff).
Axis calibration (PDF user-space points, y downward) read from the tick paths on the same page:
  x major ticks (long, 8.3 pt) at 131.4, 182.2, 232.9, ... = 6, 7, 8, ... T   (tick spacing 50.76 pt/T)
  y major ticks at 513.2 (0.0), 407.1 (0.5), 301.2 (1.0), 195.1 (1.5) kOhm  (212.1 pt/kOhm)
They are re-derived from the page below, not hard-coded."""
import pymupdf, numpy as np, sys, os
here=os.path.dirname(os.path.abspath(__file__))
pdf=os.path.join(here,'raw','pan2003_cond-mat0303429.pdf')
d=pymupdf.open(pdf); p=d[4]
dr=p.get_drawings()
# ---- axis ticks: single 'l' items, vertical (x ticks) or horizontal (y ticks)
xt=[];yt=[]
for x in dr:
    if len(x['items'])==1 and x['items'][0][0]=='l':
        a,b=x['items'][0][1],x['items'][0][2]
        if abs(a.x-b.x)<1e-6 and abs(a.y-b.y)>8 and a.y>500 and a.x<545: xt.append(a.x)     # long x ticks (bottom axis)
        if abs(a.y-b.y)<1e-6 and abs(a.x-b.x)>8 and a.x<130: yt.append(a.y)    # long y ticks (left axis)
xt=sorted(set(round(v,2) for v in xt)); yt=sorted(set(round(v,2) for v in yt),reverse=True)
assert len(xt)==9 and len(yt)==4,(xt,yt)
# labelled values: x ticks = 6..14 T ; y ticks = 0.0,0.5,1.0,1.5 kOhm
xB=np.arange(6,15.0); yR=np.array([0.0,0.5,1.0,1.5])
ax,bx=np.polyfit(xt,xB,1); ay,by=np.polyfit(yt,yR,1)
res_x=np.abs(ax*np.array(xt)+bx-xB).max(); res_y=np.abs(ay*np.array(yt)+by-yR).max()
# ---- data curve: the solid, undashed, black paths with many items inside the plot frame
curves=[]
for x in dr:
    if len(x['items'])>300 and not x.get('dashes','[] 0').startswith('[ '):
        pts=[]
        for it in x['items']:
            if it[0]=='l': pts.append((it[1].x,it[1].y)); last=(it[2].x,it[2].y)
        pts.append(last); curves.append(np.array(pts))
curves=[c for c in curves if c[:,0].min()>131 and c[:,0].max()<570]
c=np.vstack(sorted(curves,key=lambda c:c[0,0]))
B=ax*c[:,0]+bx; R=1000*(ay*c[:,1]+by)   # Ohm
o=np.argsort(B); B,R=B[o],R[o]
hdr=f"""# R_xx(B), digitised from the vector paths (vector-path digitisation: no pixel error) of Fig. 1 of W. Pan, H.L. Stormer, D.C. Tsui, L.N. Pfeiffer, K.W. Baldwin, K.W. West,
#   Phys. Rev. Lett. 90, 016801 (2003) = arXiv:cond-mat/0303429 (page 5 of the arXiv PDF, local copy raw/pan2003_cond-mat0303429.pdf)
# Quantity: longitudinal resistance R_xx in Ohm (source axis is in kOhm). Magnetic field B in tesla, ascending. B>0.
# Temperature: T ~ 35 mK (as stated in the figure and caption). Sample illuminated (red LED) at low T. About 5 mm x 5 mm piece, indium-bead contacts annealed along the edge (wiring not stated).
# Source states no contact configuration for R_xx (van der Pauw vs. Hall bar not stated).
# Method: pymupdf get_drawings(); axis calibration by linear least squares through the 9 x major ticks (6..14 T) and 4 y major ticks (0..1.5 kOhm)
#   of the same page; max calibration residual {res_x:.2e} T and {res_y:.2e} kOhm. Curve = {len(B)} path vertices. The residuals reflect the tick coordinates stored in the PDF, not roundoff of the fit;
#   error is the printer's/author's plotting (the author's own downsampling is unknown, the curve has ~{len(B)} vertices over {B.max()-B.min():.2f} T).
# Only the range ~6.0-14.6 T is published ("very low and very high field data are omitted", per the paper); no R_xy in absolute units (short unlabelled dashed R_xy segments near 2/3, 3/5, 7/11 and 4/11 are on an unlabelled axis and are NOT extracted).
# Script: digitise.py in this directory (copy of scratch/gt-experiment/digitise_pan.py); calibration points printed on run.
B_T,R_ohm"""
out=os.path.join(here,'rxx.csv')
with open(out,'w') as f:
    f.write(hdr+'\n')
    for b,r in zip(B,R): f.write(f"{b:.5f},{r:.3f}\n")
print('x ticks',xt,'y ticks',yt); print('res',res_x,res_y); print(len(B),B.min(),B.max(),R.min(),R.max())
# self-check (not a result): B of nu=1/3 for n=1.0e11 -> 12.4 T; find R_xx there
