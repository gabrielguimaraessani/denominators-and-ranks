"""Verify the intermediate data without importing or running the search."""
import csv
from itertools import combinations
from math import gcd, isqrt, prod
from fractions import Fraction as F
from collections import Counter,defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parent/'data'

def check(ok,label):
    if not ok:raise ValueError(label)
def save(name,cols,rows):
    with (ROOT/name).open('w',newline='') as file:
        w=csv.writer(file)
        w.writerow(cols.split())
        w.writerows(rows)

def verify(c,u,v):
    check(u>0 and v*v==u*(u+1)*(u+4*c),('curve',c,u,v))
    x=(abs(v/u)-1)/2
    z=(4*c/u-u)/4
    check(x>0 and x*x>c and z*z==(x*x-c)*((x+1)**2-c),('quartic',c))
    check(x.denominator%2==0 and z.denominator==x.denominator**2,('denominators',c))
    return x,z

def nu(n):
    return (n&(-n)).bit_length()-1

def main():
    # Independent sieve to check c and the primes dividing 4c-1 in the sample.
    n=80*500**2
    prime=bytearray([1])*(n+1)
    prime[:2]=bytes(2)
    for p in range(2,isqrt(n)+1):
        if prime[p]:
            prime[p*p::p]=bytes((n-p*p)//p+1)
    selected=defaultdict(list)
    seen=set()
    with (ROOT/'witnesses.csv').open() as stream:
        for r in csv.DictReader(stream):
            t,c,m,b,d,h,k,used=map(int,r.values())
            check(1<=t<=500 and c==20*t*t-1 and prime[c],('parameter',t,c))
            check(all(i>0 for i in (m,b,d,h,k)) and gcd(m,b)==1 and m*m+b*b<=10**12,('fraction',t))
            check(m*m+b*b==d*h*h and m*m+4*c*b*b==d*k*k,('identity',t,m,b))
            u,v=F(m*m,b*b),F(m*d*h*k,b**3)
            x,z=verify(c,u,v)
            check((t,m,b) not in seen and used in (0,1),('repetition',t,m,b))
            seen.add((t,m,b))
            if used:selected[t].append((m,b,d,h,k,str(u),str(v),str(x),str(z)))
    check(set(selected)=={t for t in range(1,501) if prime[20*t*t-1]},'sample')
    report=[];certs=[]
    for t in sorted(selected):
        c=20*t*t-1;N=4*c-1
        primes=sorted({p for j in range(1,isqrt(N)+1) if N%j==0
                       for p in (j,N//j) if p%4==1 and prime[p]})
        pts=selected[t]
        classes=[r[2] for r in pts]
        for size in range(1,len(pts)+1):
            for subset in combinations(classes,size):
                d=prod(subset)
                check(isqrt(d)**2!=d,('dependent classes',t,subset))
        r=len(pts)
        check(1<=r<=len(primes),('bounds',t))
        report.append((t,c,r,len(primes),int(r==len(primes)),' '.join(map(str,primes))))
        if r==3:certs.extend([(t,c,*p) for p in pts])
    save('ranks.csv','t c lower upper exact bound_primes',report)
    save('rank3.csv','t c m b d h k U V x z',certs)
    hist=Counter((r[2],r[3]) for r in report)
    print('Verified points:',len(seen),'Curves:',len(report))
    print('Bounds (lower, upper):',dict(sorted(hist.items())))
    print('Exact ranks:',sum(row[4] for row in report))
    print('Rank three:',[(t,c) for t,c,r,u,*_ in report if r==u==3])
    check(len(report)==164 and hist[3,3]==7 and sum(row[4] for row in report)==67,'totals')
    pell=[]
    w,r=3,0
    for i in range(1,8):
        w,r=9*w+80*r,w+9*r
        if i%2==0:continue
        D=(20*r*r+1)*(16*r*r+1);M=2*r*w
        check(w*w-80*r*r==9 and D==M*M+1,('norm',i))
        a,b=M,1
        for j in range(4):
            check(a*a+1==D*b*b,('Pell',i,j))
            t=r*a;c=20*t*t-1
            u,v=F(4),F(40*t)
            U,V=F(4*(20*r*r+1)),F(40*r*D*b)
            verify(c,u,v);verify(c,U,V)
            zeta=(V-v)/(U-u)
            X=zeta*zeta-(4*c+1)-u-U;Y=zeta*(u-X)-v
            x,z=verify(c,X,Y)
            check(nu(x.denominator)==2,('exponent',i,j))
            if (i,j)==(1,0):
                check((x,z)==(F(443453,204),F(120179915,41616)),'example')
            pell.append((i,j,w,r,D,a,b,t,c))
            a,b=(2*M*M+1)*a+2*M*D*b,2*M*a+(2*M*M+1)*b
    save('pell.csv','i j w r D a b t c',pell)
    doubles=[]
    for t,u,v in [(1,4,40),(2,4,80),(16,324,46800),(486,F(52309,36),-F(1364818735,216))]:
        c=20*t*t-1;u=F(u);v=F(v)
        for j in range(5):
            x,z=verify(c,u,v)
            e=nu(x.denominator)
            check(e==({1:j+2,2:j+3,16:j+3,486:j+2}[t] if j else (2 if t==486 else 1)),('doubling',t,j))
            doubles.append((t,c,j,str(x),e))
            slope=(3*u*u+2*(4*c+1)*u+4*c)/(2*v)
            w=slope*slope-(4*c+1)-2*u
            check(w==(u*u-4*c)**2/(4*v*v),'tangent')
            v=slope*(u-w)-v;u=w
    save('doublings.csv','t c j x exponent',doubles)
    print(len(pell),'double-family examples and',len(doubles),'points from doubling sequences checked.')

if __name__=='__main__':main()
