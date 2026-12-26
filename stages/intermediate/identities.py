"""Symbolic checks over function fields. Requires SymPy."""
from sympy import symbols, cancel, factor, diff
def zero(name,expr):
    val=cancel(expr)
    if val!=0:
        raise ValueError((name,factor(val)))
    print("OK",name)

x,c,U,V,W,R=symbols('x c U V W R')
T=x*(x+1)-c
zero('Quartic to hyperbola', T**2-c-(x**2-c)*((x+1)**2-c))
def F(u):
    return u*(u+1)*(u+4*c)
zero('Doubling', (diff(F(U),U)**2/(4*F(U))-4*c-1-2*U)-(U*U-4*c)**2/(4*F(U)))
lhs=(F(U)+F(W)-2*V*R)/(U-W)**2-(4*c+1)-U-W
rhs=((U+W)*(U*W+4*c)+2*(4*c+1)*U*W-2*V*R)/(U-W)**2
zero('Point addition',lhs-rhs)
a,b,s,h=symbols('a b s h')
D=h*(h+1)*(s+h)
zero('Section with prescribed abscissa',(h*D)*(h*D+D)*(h*D+s*D)-D**4)

d,u,z=symbols('d u z')
A=(a+1/a-2)/4
B=(d+1/d-2)/4
l1,l2=d*a,d/a
s=(A-B*u)/(u-1)
T=d*u*(u-1)**2
zero('Base parameter',(s+A)/(s+B)-u)
zero('Difference of abscissas',(1-l1)*(1-l2)-4*d*(B-A))
def cubic(X,T,s):
    return X*(X+T)*(X+s*T)
S,L=symbols('S L')
C=(1-2*S)*L
E=S*(S-1)*L**2
zero('Root translation',cubic(z-S*L,L,S)-z*(z*z+C*z+E))
y2=z*(z*z+C*z+E)
X=y2/z**2
zero('Isogeny',y2*(E-z*z)**2/z**4-X*(X**2-2*C*X+C**2-4*E))
zero('Coefficient after the isogeny',C*C-4*E-L**2)
zero('J7, quadratic term',2*(2*s-1)*T+u*(u-1)*((l1*l2+1)*u-l1-l2))
zero('J7, linear term',T*T-l1*l2*u**2*(u-1)**4)
p=2*(2*S-1)*L
q=L**2
zero('Discriminant',16*q*q*(p*p-4*q)-256*L**6*S*(S-1))
zero('Invariant c4',16*(p*p-3*q)-16*L**2*((4*S-2)**2-3))

# Kuwata and Shioda's Kummer model, Section 4.2. Divide both sides
# by X^2 to keep intermediate polynomials small.
l1,l2,v,w=symbols('lambda1 lambda2 x1 x2')
u=(w-l2)*(v-w)/((w-1)*(l2*v-w))
X=l2*u*(u-1)**2*v/w
t2=w*(w-1)*(w-l2)/(v*(v-1)*(v-l1))
Y2=l2**2*(l2-1)**2*u**4*(u-1)**4/t2
zero('J7, birational model',factor(Y2/X**2)-X+u*(u-1)*((l1*l2+1)*u-l1-l2)-factor(l1*l2*u**2*(u-1)**4/X))
r=cancel(X/(l2*u*(u-1)**2))
sigma=cancel(u*(l2*r-1)/(r-1))
zero('Inverse map, second coordinate',(sigma-l2)/(sigma-1)-w)
zero('Inverse map, first coordinate',r*w-v)

