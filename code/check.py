"""Recompute rank and exponent bounds with exact arithmetic."""
from pathlib import Path
from fractions import Fraction as F
from math import gcd, isqrt
from collections import defaultdict,Counter
from itertools import combinations
import csv
import tangents as tg
root=Path(__file__).resolve().parents[1]/'data'
def read(name): return tg.read(name+'.csv')
def save(name,cols,rows):tg.write(name+'.csv',cols,rows)
def check(test,tag):
    if not test:raise ValueError(tag)
def val(a):
    def v(n):return (n&-n).bit_length()-1
    check(a!=0,'zero')
    return v(abs(a.numerator))-v(a.denominator)
def verify(c,P):
    u,v=P
    check(u>0 and v*v==u*(u+1)*(u+4*c),('cubic',c))
    x,z=(abs(v/u)-1)/2,(4*c/u-u)/4
    check(x>0 and x*x>c and z*z==(x*x-c)*((x+1)**2-c),('quartic',c))
    return x,z
def add(c,P,Q):
    if P is None:return Q
    u,v=P;w,y=Q
    check(u!=w,'disjoint classes')
    slope=(v-y)/(u-w)
    x=slope*slope-4*c-1-u-w
    return x,slope*(u-x)-v
def square(x):return isqrt(x)**2==x
def prime(n):return n>=2 and all(n%i for i in range(2,isqrt(n)+1))
def span_add(span,d):
    if any(square(w*d) for w in span):return False
    span.extend([w*d for w in span])
    return True
def main():
    initial=read('ranks')
    params=[t for t in range(1,501) if prime(20*t*t-1)]
    check([int(row['t']) for row in initial]==params,'sample')
    for r in initial:
        t,c=int(r['t']),int(r['c'])
        check(c==20*t*t-1,'c')
        # 4c-1 = 5(4t-1)(4t+1)
        primes=[p for p in range(5,4*t+2,4) if (4*c-1)%p==0 and prime(p)]
        check(list(map(int,r['bound_primes'].split()))==primes and len(primes)==int(r['upper']),t)
    tg.main()
    points=defaultdict(list)
    seen=set()
    for name in ('witnesses','new'):
        for r in read(name):
            t,c,m,b,d,h,k=(int(r[key]) for key in 't c m b d h k'.split())
            check(t in params and c==20*t*t-1 and (t,m,b) not in seen,'key')
            seen.add((t,m,b))
            check(min(m,b,d,h,k)>0 and gcd(m,b)==1,'reduction')
            check(m*m+b*b==d*h*h and m*m+4*c*b*b==d*k*k,('forms',t,d))
            u,v=F(m*m,b*b),F(m*d*h*k,b**3)
            verify(c,(u,v))
            check(val(u)==2 or val(u)<0,('outside K',t,u))
            points[t].append((d,u,v,m,b,h,k,name))
    old={int(r['t']):r['second_exponent'] for r in read('spectra')}
    residue={(int(r['t']),int(r['d'])):r for r in read('tangents')}
    final=[];basis=[];cosets=[];interval=Counter();freq=Counter()
    for row in read('tangent_bounds'):
        t,c,lo0,hi0,hi,a,bound=(int(row[k]) for k in 't c lower previous_upper upper e_min e_max'.split())
        span=[1];gens=[]
        for d,u,v,m,b,h,k,name in points[t]:
            if span_add(span,d):
                gens.append((u,v))
                x,z=verify(c,(u,v))
                basis.append((t,c,len(gens),m,b,d,h,k,u,v,x,z,name))
        lo=len(gens)
        check(lo0<=lo<=hi<=hi0,('rank',t))
        hs=[];exps=[]
        surv=list(map(int,row['surviving_classes'].split()))
        for i in range(1,lo+1):
            for ind in combinations(range(lo),i):
                P=None
                for j in ind:P=add(c,P,gens[j])
                u,v=P
                x,z=verify(c,P); e=-val(x)
                check(e>=1 and e!=2 and (val(u)==2 or val(u)<0),('e',t,e))
                h=val(v/u)
                w=(u+1).numerator*(u+1).denominator
                classes=[d for d in surv if square(w*d) or square(5*w*d)]
                check(len(classes)==1,('excluded class',t))
                d=classes[0]
                if e==1:
                    hs.append(h)
                    check(square(w*d*5) and h>=1,('A',t))
                else:
                    exps.append(e)
                    check(square(w*d) and d>1 and e==1-h,('B',t,e))
                    if t%2==0:
                        check(int(residue[t,d]['level_at_two'])==min(4,e),('test at 2',t,d,e))
                cosets.append((t,'+'.join(str(j+1) for j in ind),u,v,e,h,d))
        check(len(hs)==2**(lo-1),'size')
        if exps:bound=min(bound,min(exps))
        if lo==hi:
            exact=min(hs)+(1 if len(set(hs))>1 else 2)
            check(a<=exact<=bound,('spectrum',t,a,bound,exact))
            a=bound=exact
        check(a<=bound and (not old[t] or a==bound==int(old[t])),('comparison',t))
        interval[lo,hi]+=1;freq[a,bound]+=1
        final.append((t,c,lo0,hi0,lo,hi,a,bound,old[t],int(lo==hi),int(a==bound)))
    save('results','t c r0_min r0_max r_min r_max e_min e_max e_previous rank_exact spectrum_exact',final)
    save('independent','t c index m b d h k U V x z source',basis)
    save('combinations','t indices U V e h normalized_class',cosets)
    print('Points, independent representatives and combinations:',len(seen),len(basis),len(cosets))
    print('Ranks:',dict(sorted(interval.items())))
    print('Second exponent:',dict(sorted(freq.items())))
    print('Exact counts (rank, spectrum):',sum(r[-2] for r in final),sum(r[-1] for r in final))
    print('Rank 3:',[r[0] for r in final if r[4]==r[5]==3])
    print('Undetermined spectra:',[r[0] for r in final if not r[-1]])
if __name__=='__main__':main()
