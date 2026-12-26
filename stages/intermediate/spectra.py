"""Apply the finite square-class test to the results of check.py."""
import csv
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
root=Path(__file__).resolve().parent/'data'

def require(ok,why):
    if not ok:
        raise ValueError(why)

def val(a):
    def exponent(n):
        return (n&-n).bit_length()-1
    require(a!=0,'valuation at zero')
    return exponent(abs(a.numerator))-exponent(a.denominator)

def check(c,P):
    u,v=P
    require(u>0 and v*v==u*(u+1)*(u+4*c),('point',c,P))
    require(val(u)==2 or (val(u)<0 and val(u)%2==0),('K',c,P))
    return P

def normal(c,u,v):
    if val(u)==0 or val(u)>2:
        # Translation by (0,0) preserves the class of U+1.
        u,v=4*c/u,-4*c*v/u**2
    return check(c,(u,v))

def add(c,P,Q):
    if P is None:
        return Q
    u,v=P
    a,b=Q
    # Only representatives of disjoint subsets of independent classes
    # are added. Neither a tangent nor a vertical line can occur.
    require(a!=u,('repeated abscissa',P,Q))
    slope=(b-v)/(a-u)
    w=slope**2-(4*c+1)-u-a
    return check(c,(w,slope*(u-w)-v))

def main():
    gens=defaultdict(list)
    with (root/'witnesses.csv').open() as f:
        for row in csv.DictReader(f):
            t,c,m,b,d,h,k,used=map(int,row.values())
            if used:
                gens[t].append(normal(c,F(m*m,b*b),F(m*d*h*k,b**3)))
    rows=[];checks=[];counts=Counter()
    with (root/'ranks.csv').open() as f:
        for row in csv.DictReader(f):
            t,c,r,bound,full=[int(row[key]) for key in ('t','c','lower','upper','exact')]
            require(len(gens[t])==r and (r==bound)==bool(full),('rank',t))
            hs=[]
            for sz in range(1,r+1):
                for inds in combinations(range(r),sz):
                    P=None
                    for ind in inds:
                        P=add(c,P,gens[t][ind])
                    u,v=P
                    h=val(v/u)
                    x=(abs(v/u)-1)/2
                    e=-val(x)
                    require(x>0 and x*x>c and e>=1,('branch',t))
                    if val(u)==2:
                        hs.append(h)
                        require(e==1 and h>=1,('A',t))
                    else:
                        require(e>=3 and e==1-h,('B',t))
                    checks.append((t,'+'.join(str(i+1) for i in inds),str(u),str(v),e,h))
            require(len(hs)==2**(r-1) and 1+val(t) in hs,('classes',t))
            if full:
                E=min(hs)+(2 if len(set(hs))==1 else 1)
                why='base'
            elif t%2:
                E=3
                why='odd_t'
            elif len(set(hs))>1 and min(hs)==2:
                E=3
                why='exponent_3'
            else:
                E=None
                why='unresolved'
            if E is not None:
                require(3<=E<=3+val(t),('bounds',t,E))
            if t%2:require(E==3,'odd')
            counts[E]+=1
            rows.append((t,c,r,bound,' '.join(map(str,sorted(hs))),E,why))
    require(counts=={3:93,4:15,5:2,6:5,7:1,8:1,None:47},counts)
    for name,cols,values in [('spectra','t c lower upper h_in_A second_exponent reason',rows),
                            ('classes','t indices U V e v2_V_over_U',checks)]:
        with (root/(name+'.csv')).open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow(cols.split())
            w.writerows(values)
    print('Second exponent (None = unresolved):',dict(counts))
    print('Criteria:',dict(Counter(r[-1] for r in rows)))
    print('Nonzero classes verified:',len(checks))

if __name__=='__main__':
    main()
