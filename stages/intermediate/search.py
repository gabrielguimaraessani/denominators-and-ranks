"""Find witnesses for c = 20 t² - 1. A failed search gives no rank bound."""
from math import gcd, isqrt, prod
from pathlib import Path
from itertools import combinations
import csv

OUT=Path(__file__).resolve().parent / "data"
LIMIT=10**6
def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))

def carriers(t):
    # 4c−1 = 5(4t−1)(4t+1). All relevant primes are below 2002.
    return [p for p in range(5,max(5,4*t+1)+1,4) if (80*t*t-5)%p==0 and prime(p)]

def pairs(d):
    for y in range(1,isqrt(d//2)+1):
        x=isqrt(d-y*y)
        if x*x+y*y==d:
            yield x,y

def found(t,c,d):
    # m+i b = (r+i k)(i0+i j)^2, allowing sign changes and coordinate swaps.
    # Here i denotes the imaginary unit.
    bound=isqrt(LIMIT*LIMIT//d)
    for r,k in pairs(d):
        for i0 in range(1,isqrt(bound)+1):
            last=min(i0,isqrt(bound-i0*i0))
            for j in range(1-i0%2,last+1,2):
                if gcd(i0,j)!=1:
                    continue
                u=i0*i0-j*j
                v=2*i0*j
                for sign in ([1,-1] if j else [1]):
                    h=abs(r*u-sign*k*v)
                    l=abs(k*u+sign*r*v)
                    if h==0 or l==0 or gcd(h,l)!=1:
                        continue
                    for m,b in ((h,l),(l,h)):
                        n=(m*m+4*c*b*b)
                        if n%d:continue
                        y=isqrt(n//d)
                        if d*y*y==n:
                            yield m,b,d, isqrt((m*m+b*b)//d),y

def search(t):
    c=20*t*t-1
    cs=carriers(t)
    yield 2,1,5,1,4*t
    for size in range(1,len(cs)+1):
        for part in combinations(cs,size):
            d=prod(part)
            if d!=5:
                yield from found(t,c,d)

def main():
    OUT.mkdir(exist_ok=True)
    with (OUT/'witnesses.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['t','c','m','b','d','h','k','selected'])
        for t in range(1,501):
            c=20*t*t-1
            if not prime(c):continue
            products=[1]
            for m,b,d,h,k in sorted(set(search(t)),key=lambda row:(row[0]**2+row[1]**2,row)):
                if d*h*h!=m*m+b*b or d*k*k!=m*m+4*c*b*b:
                    raise ValueError((t,m,b,d,h,k))
                new=[n*d for n in products]
                selected=not any(isqrt(n)**2==n for n in new)
                if selected:products+=new
                w.writerow([t,c,m,b,d,h,k,int(selected)])

if __name__=="__main__":main()
