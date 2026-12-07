"""Summarise runs/tr-kubo/iqhe_*.csv: gaps = contiguous energy windows with DOS < thr (per site per t);
σxy plateau value in each gap; σxx peak (max over the band) between consecutive gaps.
usage: .venv/bin/python iqhe_summary.py thr file..."""
import sys, numpy as np, pandas as pd
thr = float(sys.argv[1])
for f in sys.argv[2:]:
    d = pd.read_csv(f, comment="#"); E = d.E_t.values; low = d.dos.values < thr
    gaps = []; i = 0
    while i < len(E):
        if low[i]:
            j = i
            while j + 1 < len(E) and low[j + 1]: j += 1
            gaps.append((i, j)); i = j + 1
        else: i += 1
    print("==", f, f"(gaps: DOS < {thr})")
    for k, (i, j) in enumerate(gaps):
        s = d.sxy_T0.values[i:j + 1]
        print(f"gap {k}: E in [{E[i]:.3f},{E[j]:.3f}] ({j-i+1} pts): sxy mean {s.mean():.4f} range [{s.min():.4f},{s.max():.4f}]; max|sxx| {np.abs(d.sxx_T0.values[i:j+1]).max():.4f}")
        if k + 1 < len(gaps):
            a, b = j + 1, gaps[k + 1][0]
            m = a + np.argmax(d.sxx_T0.values[a:b])
            print(f"   band {k}: sxx peak T0 {d.sxx_T0.values[m]:.3f} at E={E[m]:.3f}; T1 {d.sxx_T1.values[a:b].max():.3f}; T2 {d.sxx_T2.values[a:b].max():.3f}")
