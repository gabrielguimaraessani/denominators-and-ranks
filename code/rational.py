"""Eight triples for the rational construction. Density is proved in the paper."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import csv
def check(test,msg):
    if not test:raise ValueError(msg)
def square(z):
    return z>=0 and isqrt(z.numerator)**2==z.numerator and isqrt(z.denominator)**2==z.denominator
def root(z):
    check(square(z),'square')
    return F(isqrt(z.numerator),isqrt(z.denominator))
A=F(1156); B=F(1237**2,584**2)
D=65*584**2; J=80*D; a=D*(A-4); b=D*(B-4)
x0=F(J*289**2); y0=root(x0*(x0+a)*(x0+b)); R=(x0,y0)
def verified(P):
    x,y=P
    check(x>0 and y*y==x*(x+a)*(x+b),'auxiliary')
    return P
def add(P,Q):
    x,y=P;u,v=Q
    l=(3*x*x+2*(a+b)*x+a*b)/(2*y) if P==Q else (y-v)/(x-u)
    w=l*l-a-b-x-u
    return verified((w,l*(x-w)-y))

def tau(P):
    x,y=P
    g=(x*x-a*b)/(2*y)
    vx,vy=add(P,P)
    check(g*g==vx,'doubling')
    L=y0-x0*(vy-y0)/(vx-x0)
    return -289*L/(x0*g)

def main():
    verified(R)
    check((a,b,x0,y0)==(25538273280,10786425,148123758515200,1802912029131814016000),'data')
    check(add(R,R)[0]==F(1143336583399854156915839679376,30880496222911729),'order')
    for p in (5,1157,89,5*1157,5*89,1157*89,5*1157*89):
        check(not square(F(p)),'dependence')
    check(square((B+1)/89),'class')
    P=None;out=[]
    for j in range(8):
        if j==0:
            X,Y=R;t=F(289)
        else:
            P=R if j==1 else add(P,R)
            X,Y=add(R,add(P,P));t=tau(P)
        check(X==J*t*t,'parameter')
        c=20*t*t-1
        check(c>0 and 4*c!=1 and not square(c),'torsion')
        for u in [F(4),A,B]:
            v=root(u*(u+1)*(u+4*c))
            x=(v/u-1)/2;z=(4*c/u-u)/4
            check(x>0 and x*x>c and z*z==(x*x-c)*((x+1)**2-c),'inverse map')
            out.append((j,2*j+1,t,abs(t),u,v,x,z))
    with (Path(__file__).resolve().parents[1]/'data'/'rational.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['j','multiple','tau','positive_t','U','V','x','z'])
        w.writerows(out)
    print('Checked R, 2R and eight triples. First parameter after 289:',out[3][2])
if __name__=='__main__':main()
