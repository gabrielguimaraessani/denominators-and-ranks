"""Search for rational points with U>0. Python standard library."""
import csv
from math import isqrt, gcd
from pathlib import Path
from collections import Counter
from time import perf_counter

OUT = Path(__file__).resolve().parent / "data"
TMAX = 500
MMAX = 5000
BMAX = 40
CUTS = (1, 2, 4, 8, 12, 16, 20, 24, 28, 32, 36, 40)

def scan():
    basis = {t: [] for t in range(1,TMAX+1)}
    products = {t: [1] for t in basis}
    fourc = [(t, 80*t*t-4) for t in basis]
    counts = []
    candidates = 0
    hits = 0
    # U=m/b², V=v/b³. Points are sorted by b, then by m.
    with (OUT/"points.csv").open("w",newline="") as file:
        f = csv.writer(file)
        f.writerow(("t","c","b","m","v","class_m_plus_b2","selected"))
        for b in range(1,BMAX+1):
            bb=b*b
            targets = [(t,k*bb) for t,k in fourc]
            for m in range(1,MMAX+1):
                if gcd(m,b)!=1:
                    continue
                candidates += TMAX
                s = m+bb
                h = m*s
                for t,kbb in targets:
                    n = h*(m+kbb)
                    v = isqrt(n)
                    if v*v!=n:
                        continue
                    hits += 1
                    new = [s*j for j in products[t]]
                    choose = not any(isqrt(j)**2==j for j in new)
                    if choose:
                        products[t].extend(new)
                        basis[t].append((m,b,v,s))
                    f.writerow((t,20*t*t-1,b,m,v,s,int(choose)))
            if b in CUTS:
                rk = [len(l) for l in basis.values()]
                row = [b,candidates,hits]+[sum(r>=j for r in rk) for j in range(1,6)]
                counts.append(row)
                print(row,flush=True)
    with (OUT/"thresholds.csv").open("w",newline="") as file:
        f=csv.writer(file)
        f.writerow(["B","candidates","points"]+["at_least_"+str(j) for j in range(1,6)])
        f.writerows(counts)
    with (OUT/"curves.csv").open("w",newline="") as file:
        f=csv.writer(file)
        f.writerow(["t","c","rank_min"])
        f.writerows((t,20*t*t-1,len(l)) for t,l in basis.items())
    hist=Counter(map(len,basis.values()))
    print(hist)
    for t,l in basis.items():
        if len(l)==max(hist) or t in (1,2,3,16,40):
            print(t,20*t*t-1,l)
if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    start=perf_counter()
    scan()
    print(round(perf_counter()-start,2),"s")
