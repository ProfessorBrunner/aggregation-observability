"""Sensitivity of the Sec. 5 results to the sample size of the two laboratory datasets (ds 70, 71).

The per-order size recovered from the published QQ chi-square is about 112 for both; their published
totals (116 and 118 across both orders) imply about 58 per order. This script halves the adopted n for
those two datasets and reports, at both sizes: the detectability statistics and the count of datasets
exceeding the critical value (as implied_covariances.py), the QQ likelihood-ratio statistic (linear in
n; the published value corresponds to the recovered n), and the projective likelihood-ratio bound
Lambda = 2(l_QQ - l_cand) from region_exact.Lambda. The other 70 datasets are unchanged.
Output: ../../data/region_test_v2/lab_n_sensitivity.csv. A few seconds.
"""
import numpy as np, pandas as pd
from scipy.stats import norm, chi2
from common import D, cells_from_row, schuman_counts, load
from region_exact import Lambda
LAB = (70, 71)
d = load(); d = d[d.ds <= 72]
za = norm.ppf(1 - 0.05/12)
def stats(r, n):
    c = schuman_counts() if r.ds == 72 else n*cells_from_row(r)
    nAB, nBA = c[:4], c[4:]
    Q = (nAB[0]+nAB[1])/nAB.sum(); R = (nBA[0]+nBA[1])/nBA.sum()
    G2 = nAB[0]/(nAB[0]+nAB[1]) - nAB[3]/(nAB[2]+nAB[3]); G5 = nBA[0]/(nBA[0]+nBA[1]) - nBA[3]/(nBA[2]+nBA[3])
    s = ((nAB[0]+nAB[3])/nAB.sum() + (nBA[0]+nBA[3])/nBA.sum())/2; N = nAB.sum() + nBA.sum()
    Cq = G2*Q*(1-Q); Cr = G5*R*(1-R)
    return Cq, Cr, abs(Cq)*np.sqrt(N)/np.sqrt(2*s*(1-s)*Q*(1-Q)), abs(Cr)*np.sqrt(N)/np.sqrt(2*s*(1-s)*R*(1-R))
def count(halve):
    k = 0
    for _, r in d.iterrows():
        _, _, t2, t5 = stats(r, r.n/2 if (halve and r.ds in LAB) else r.n); k += int(t2 > za or t5 > za)
    return k
rows = []
for _, r in d[d.ds.isin(LAB)].iterrows():
    for n in (r.n, r.n/2):
        Cq, Cr, t2, t5 = stats(r, n)
        L, twogap, _, _ = Lambda(n*cells_from_row(r), tol=5e-6)
        qq = r.QQchi2*n/r.n_rec
        rows.append(dict(ds=int(r.ds), n_per_order=n, Cq=Cq, Cr=Cr, theta2=t2, theta5=t5,
                         detectable=bool(t2 > za or t5 > za), QQ_LR=qq, QQ_p=float(chi2.sf(qq, 1)),
                         Lambda=L, twogap=twogap))
o = pd.DataFrame(rows); o.to_csv(D + 'lab_n_sensitivity.csv', index=False)
print("critical value z_alpha = %.3f" % za)
print("individually detectable at the recovered n: %d of %d" % (count(False), len(d)))
print("individually detectable with the laboratory n halved: %d of %d" % (count(True), len(d)))
print(o.to_string(index=False, float_format=lambda v: "%.4g" % v))
