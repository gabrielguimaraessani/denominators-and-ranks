"""Check the three Pell families and finite levels of the 2-adic construction."""
from fractions import Fraction as F
import csv
from pathlib import Path

# (name, D, A, B, z0, t0, u, f, g, scaling exponent)
ROWS = [
    ("I", 707840, 1268254270081, 1507435653, 1659, 2, None, None, None, 0),
    ("II", 104980, 52489, 162, 157470, 486, 181, 5249, 5, 2),
    ("III", 10125140, 8109463280009924169, 2548540814776502,
     11137654, 3496, 588069, 506257, 1653, 2),
]

def check(ok, message):
    if not ok:
        raise ArithmeticError(message)

def nu(x):
    check(x != 0, "valuation of zero")
    def val(n):
        return (n & -n).bit_length()-1
    return val(x.numerator)-val(x.denominator)

def tests(row):
    name,D,A,B,z0,t0,u,f,g,e = row
    odd = (name=="I")
    check(A*A-D*B*B == 1 and A%4==1 and A>1 and B>0, "unit")
    check(nu(B)==(0 if odd else 1) and nu(z0)==nu(B), "parities")
    check(nu(D)+2*nu(B)-1>=3 and t0%4==(0 if name=="III" else 2), "scale")
    if odd:
        check(D==1280*553 and z0*z0-D*t0*t0==-553*143, "norm I")
    else:
        check(D==20*f and u*(4*u+1)==f*g*g, "product")
        check(z0*z0-D*t0*t0==f*(u-1) and u*g%2==1, "even norm")
    z,t=z0,t0
    for j in range(12):
        c=20*t*t-1
        if odd:
            check(z*z==553*(64*c-79), "norm along orbit I")
            U=F(252*c,64*c-79)
            V=U*F(316*(4*c-1),3*z)
        else:
            check(z*z==f*(u-1+20*t*t), "norm along even orbit")
            U,V=F(4*u),F(4*g*z)
        check(U>0 and nu(U)==2 and V*V==U*(U+1)*(U+4*c), "curve")
        check(nu(V/U)==(2 if odd else 1),"h value of Q")
        if not odd or j%2:
            check(U!=4 and nu(V/U)!=nu(10*t), "independence")
            slope=(V-40*t)/(U-4)
            X=slope*slope-4*c-1-U-4
            Y=slope*(4-X)-40*t
            x=(abs(Y/X)-1)/2
            w=(4*c/X-X)/4
            check(nu(X)==-2 and -nu(x)==2, "exponent 2")
            check(x>0 and x*x>c and w*w==(x*x-c)*((x+1)**2-c), "quartic")
        if j<4:
            yield name,j,t,t%16,nu(t),nu(V/U),int(not odd or j%2)
        z,t=A*z+D*B*t,B*z+A*t
    # Supplementary finite check. The proof for all levels is in the paper.
    for k in range(1,15):
        n=1<<k
        modulus=n<<e
        seen=set()
        z,t=z0%modulus,t0%modulus
        for j in range(n):
            check((t-t0)%(1<<e)==0,"initial class")
            seen.add(((t-t0)>>e)%n)
            z,t=(A*z+D*B*t)%modulus,(B*z+A*t)%modulus
        check(len(seen)==n and (t-t0)%modulus==0, "permutation")

def main():
    rows=[data for row in ROWS for data in tests(row)]
    out=Path(__file__).resolve().parents[1]/"data"/"pell_examples.csv"
    with out.open('w',newline='',encoding='utf-8') as stream:
        w=csv.writer(stream)
        w.writerow(["family","j","t","t_mod16","v2_t","h_Q","criterion_used"])
        w.writerows(rows)
    print("Checked three norm identities and three units.")
    print("Checked 36 points Q and 30 sums P+Q using exact fractions.")
    print("Checked permutations at the first 14 levels of all three families.")

if __name__=="__main__":
    main()
