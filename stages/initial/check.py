"""Check the initial certificates, small denominators and examples in exact arithmetic."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path

D=Path(__file__).resolve().parent/"data"

def read(name):
    with (D/name).open() as stream:
        return [tuple(map(int,row.values())) for row in csv.DictReader(stream)]

def write(name,header,rows):
    with (D/name).open("w",newline="") as stream:
        w=csv.writer(stream)
        w.writerow(header.split())
        w.writerows(rows)

def check(cond):
    if not cond:
        raise ValueError("Verification failed")

def primes_to(n):
    flag=bytearray([1])*(n+1)
    flag[:2]=bytes(2)
    for k in range(2,isqrt(n)+1):
        if flag[k]:
            flag[k*k::k]=bytes((n-k*k)//k+1)
    return flag

def nu2(n):
    return (n & -n).bit_length()-1

def curve(t,u,v):
    c=20*t*t-1
    check(v*v==u*(u+1)*(u+4*c))
    x=(v/u-1)/2
    z=(4*c/u-u)/4
    check(x>0 and x*x>c and (x*x-c)*((x+1)**2-c)==z*z)
    check(z.denominator==x.denominator**2 and x.denominator%2==0)
    check(2*(x*(x+1)-c-z)==u and (2*x+1)*u==v)
    return x,z

def certify():
    rows=read("points.csv")
    check(len(set((t,b,m) for t,c,b,m,v,s,a in rows))==len(rows))
    for t,c,b,m,v,s,a in rows:
        check(0<t<=500 and c==20*t*t-1 and 0<b<=40 and 0<m<=5000 and gcd(m,b)==1)
        check(v>0 and s==m+b*b and a in (0,1))
        curve(t,F(m,b*b),F(v,b**3))
    # Check all subset products independently of the search filter.
    ranks={}
    for t,c,r in read("curves.csv"):
        ss=[s for h,_,b,m,v,s,a in rows if a and h==t]
        check(c==20*t*t-1 and r==len(ss) and r>=1)
        for k in range(1,r+1):
            for subset in combinations(ss,k):
                n=prod(subset)
                check(isqrt(n)**2!=n)
        ranks[t]=r
    check(sorted(ranks)==list(range(1,501)))
    for bound,tests,hits,*counts in read("thresholds.csv"):
        check(tests==500*sum(1 for b in range(1,bound+1) for m in range(1,5001) if gcd(b,m)==1))
        check(hits==sum(b<=bound for t,c,b,*_ in rows))
        sizes=[sum(a for h,c,b,m,v,s,a in rows if t==h and b<=bound) for t in ranks]
        check(counts==[sum(r>=k for r in sizes) for k in range(1,6)])
    # Sieve for small constants in the sample. Only primes congruent to 1 mod 4 count.
    primes=primes_to(80*500**2)
    upper=[]
    for t,r in ranks.items():
        c=20*t*t-1
        if not primes[c]:
            continue
        N=4*c-1
        qs=set()
        for i in range(1,isqrt(N)+1):
            if N%i==0:
                for q in (i,N//i):
                    if q%4==1 and primes[q]:
                        qs.add(q)
        check(r<=len(qs))
        upper.append((t,c,r,len(qs)," ".join(map(str,sorted(qs))),int(r==len(qs))))
    write("primes.csv","t c lower upper primes_1_mod_4 exact",upper)
    from collections import Counter
    print("Curves with prime c",len(upper),Counter((r,u) for _,_,r,u,_,_ in upper))
    print("Exact rank > 1", [row for row in upper if row[2]==row[3]>1])

def denominators():
    flag=primes_to(5000)
    rows=[]
    # For d<=4 and c<=5000, M<= (cd^4+1)/2, so a<=900 suffices.
    for c in range(3,5001,2):
        if not flag[c]:
            continue
        for d in range(1,5):
            found=set()
            for a in range(isqrt(c*d*d)+1,901):
                if gcd(a,d)>1:continue
                n=(a*a-c*d*d)*((a+d)**2-c*d*d)
                z=isqrt(n)
                if z*z==n:
                    found.add((a,z))
            predicted=set()
            for j in range(1,101):
                cc,aa=((6*j*(j+1)+1,3*j+1),(20*j*j-1,10*j-1),
                       ((19*j*j-9)//2,(19*j-3)//2),(17*j*j-4,17*j-2))[d-1]
                if (d==3 and gcd(j,6)!=1) or (d==4 and j%2==0):continue
                if cc==c:
                    m=aa*(aa+d)-c*d*d
                    predicted.add((aa,isqrt(m*m-c*d**4)))
            check(predicted==found)
            for a,z in sorted(found):
                rows.append((c,d,a,z,str(F(a,d)),str(F(z,d*d))))
    write("denominators.csv","c d a Z x z_abs",rows)
    from collections import Counter
    print("Pairs (c,d) tested",4*(sum(flag)-1),"solutions",Counter(row[1] for row in rows))

def examples():
    a,b=8,1
    pell=[]
    for j in range(8):
        check(a*a-65*b*b==-1)
        t=2*a
        c=20*t*t-1
        curve(t,F(4),F(80*a))
        curve(t,F(324),F(46800*b))
        pell.append((j,a,b,t,c))
        a,b=129*a+1040*b,16*a+129*b
    write("pell.csv","j a b t c",pell)
    doubles=[]
    for t in (1,2,3,16):
        c=20*t*t-1
        u,v=F(4),F(40*t)
        for n in range(7 if t==1 else 6):
            x,z=curve(t,u,abs(v))
            val=nu2(x.denominator)
            check(val==(n+2+nu2(t) if n else 1))
            doubles.append((t,c,n,x.numerator,x.denominator,val,len(str(x.denominator)),float(x)))
            slope=(3*u*u+2*(4*c+1)*u+4*c)/(2*v)
            w=slope*slope-(4*c+1)-2*u
            check(w==(u*u-4*c)**2/(4*v*v))
            v=slope*(u-w)-v
            u=w
    write("doublings.csv","t c n numerator denominator exponent_2 digits x_approx",doubles)
if __name__=="__main__":
    certify()
    denominators()
    examples()
    print("OK")
