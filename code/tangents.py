"""Verify tangent certificates with the standard library. Use --generate with SymPy 1.14.0 to regenerate triples."""
from pathlib import Path
from math import gcd,prod
from itertools import combinations
from collections import Counter
import argparse
import csv

DATA=Path(__file__).resolve().parents[1]/'data'

def require(condition,why):
    if not condition:
        raise ValueError(why)

def read(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f))

def write(name,fields,rows):
    with (DATA/name).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(fields.split())
        w.writerows(rows)

def search(j,d):
    from sympy import symbols
    from sympy.solvers.diophantine.diophantine import diop_ternary_quadratic
    x,y,z=symbols('x y z')
    a,b,l=map(lambda v:abs(int(v)),diop_ternary_quadratic(x*x+j*y*y-d*z*z))
    if j==1 and a%2:
        a,b=b,a
    return a,b,l

def validate(j,d,P):
    x,y,z=P
    require(gcd(*P)==1 and x*x+j*y*y==d*z*z,('triple',j,d,P))

def leg(n,p):
    a=pow(n%p,(p-1)//2,p)
    require(a in (1,p-1),('unit',p,n))
    return 1 if a==1 else -1

def obstruction(c,d,A,B,ps):
    validate(1,d,A)
    validate(4*c,d,B)
    r,s,l=A
    u,v,w=B
    require(r%4==0 and s*l%2==1,('parities',d,A))
    D=prod(p for p in ps if d%p==0 and (r*v-s*u)%p)
    # Symbol of LM/D after removing the even valuation.
    symbols=[]
    for p in ps:
        require((4*c-1)%p==0 and p%4==1,('prime',c,p))
        if d%p==0:
            require(r*s*u*v%p!=0,('orientation',p))
            # The factors (4c)^i are quadratic residues.
            if D%p==0:
                z=s*v*(d//p)*(D//p)
            else:
                z=s*v*D
        else:
            F=r*u+s*v-d*l*w
            if F%p:
                z=-2*d*F*D
            else:
                # B=lambda*A after reduction. Recover the class of lambda.
                z=(u*r if r%p else v*s)*D
        symbols.append(leg(z,p))
    require(ps[0]==5,ps)
    exponent=int(symbols[0]==-1)
    contradictions=[p for p,sym in zip(ps,symbols) if sym!=leg(2,p)**exponent]
    return D,symbols,exponent,contradictions

def at_two(c,d,A,B,D):
    require(d%8==1 and c%8==7 and d>1,('local',c,d))
    r,s,l=A
    u,v,w=B
    h=next(i for i in range(1,16,2) if (d*i*i-1)%16==0)
    k=next(i for i in range(1,64,2) if (d*i*i-1)%64==0 and (u-d*w*i)%4==2)
    F=(r-d*l*h)*((u-d*w*k)//2)*D%8
    require(F%2==1,('unit at 2',F))
    return F,3 if F in (3,5) else 4

def classes(ps):
    for j in range(1,len(ps)):
        for ds in combinations(ps[1:],j):
            d=prod(ds)
            yield d*(1 if d%8==1 else 5)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate',action='store_true')
    args=parser.parse_args()
    if not args.generate:
        existing=read('tangents.csv')
        labels='r s l u v w'.split()
        lookup={(int(z['t']),int(z['d'])):tuple(int(z[label]) for label in labels) for z in existing}
        require(len(lookup)==len(existing),'repeated rows')
    certs=[]
    rows=[]
    count=Counter()
    for row in read('ranks.csv'):
        t,c,r0,u0=(int(row[key]) for key in ('t','c','lower','upper'))
        ps=list(map(int,row['bound_primes'].split()))
        require(c==20*t*t-1 and len(ps)==u0 and ps[0]==5,(t,c,ps))
        candidates=[1]
        levels=[]
        for d in classes(ps):
            if args.generate:
                A,B=search(1,d),search(4*c,d)
            else:
                pair=lookup.pop((t,d))
                A,B=pair[:3],pair[3:]
            D,signs,exponent,fail=obstruction(c,d,A,B,ps)
            residue=level=''
            if not fail:
                candidates.append(d)
                if not t%2:
                    residue,level=at_two(c,d,A,B,D)
                    levels.append(level)
            certs.append((t,d,*A,*B,D,' '.join(map(str,signs)),exponent,' '.join(map(str,fail)),residue,level))
        u1=len(candidates).bit_length()
        require(r0<=u1<=u0,(t,r0,u0,u1))
        count[r0,u0,u1]+=1
        n=(t&-t).bit_length()-1
        lower,upper=3,3+n
        if u1==1:
            lower=upper
        elif not t%2:
            if 3 not in levels:
                lower=4
            elif len(candidates)==1<<(r0-1):
                upper=3
        rows.append((t,c,r0,u0,u1,' '.join(map(str,candidates)),lower,upper))
    fields='t d r s l u v w D symbols power_of_two contradictions residue_at_two level_at_two'
    if args.generate:
        write('tangents.csv',fields,certs)
    else:
        require(not lookup,'unused rows')
        for data,expected in zip(existing,certs):
            require(tuple(data[k] for k in fields.split())==tuple(map(str,expected)),('output',expected))
    write('tangent_bounds.csv','t c lower previous_upper upper surviving_classes e_min e_max',rows)
    print('Pairs of triples:',len(certs))
    print('Bounds (lower, previous upper, new upper):',dict(sorted(count.items())))
    print('Ranks determined:',sum(z[2]==z[4] for z in rows))
    print('Spectra determined by these criteria alone:',sum(z[-1]==z[-2] for z in rows))
    print('Exponent ranges:',Counter((z[-2],z[-1]) for z in rows))

if __name__=='__main__':
    main()
