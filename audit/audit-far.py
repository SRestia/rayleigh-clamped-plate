"""Reconstruction with independent exact polynomial and tensor transforms."""
import sympy as sp
from math import comb,lcm
from collections import defaultdict
def require(condition):
    if not condition:raise ArithmeticError()
W,S,D,a,n=sp.symbols('W S D a n')
def dot(g):
    return sp.expand(sum(sp.diff(g,v)*u for v,u in zip([W,S,D,a],[W**2-n*W+a*D,W*S-a,S+(W-n)*D,2*a])))
Z=W+1+S*D
Y=W**2+a*D
V=W**2-(n+1)*W+1+2*a*D+S**2-(n-1)*S*D
N=sp.expand(Z*(dot(Y)-Y)-Y*dot(Z))
# Cross derivative from L'=V/(r^2 f^2) and y'=N/(r^2 Z^2) directly
K=sp.Poly(sp.expand((Z*dot(V)+2*V*(dot(Z)+Y-(W-1)*Z))*N-Z*V*dot(N)),W,S,D,a,n)
B,I,Q,z=sp.symbols('B I Q z')
U=[sp.Poly(g,B,I,Q,n,z,domain=sp.QQ) for g in [B+z*(B+I)/2,n-B+z*(n+(I-B)/2),1+z,B*(n-B+2+Q),n]]
target=sum(c*sp.prod(p**e for p,e in zip(U,M)) for M,c in K.terms())
C=n-B
base=-2*B**2*(Q+1)*(n+1)*(2*(C+B*(Q+2))*(C*Q-B*(Q+2))+C*(Q-3)-5*B*Q-9*B-Q-3)
require(target.as_expr().subs(z,0).expand()==base.expand())
print('Unscaled K and constant term',len(target.terms()),'terms')
x,y,u,v,t,zz=sp.symbols('x y u v t zz')
def normalized(M,c):
    i,j,d,k,h=M
    require(i+j>=2 and h>=1 and i+j+d+k<=8)
    return c*x**(i+j-2)*y**j*u**(8-i-j-d-k)*v**d*zz**(h-1)
F=sum(normalized(M,c) for M,c in target.terms() if M[-1])
F0=F.subs({u:0,v:0})
T=sp.cancel(F0/(x*(1+y*y)-1+y))
require(T.is_polynomial())
F=(F-F0+T*(2*u+v-y*(2*u-t))).expand()
print('Normalized remainder terms',len(sp.Poly(F,x,y,u,v,t,zz).terms()))

def bern(root,lo,hi,ymax,vmax):
    # Integer common denominator for each variable; all intervals except x start at 0.
    bounds=[(lo,hi,100),(0,ymax,100),(0,1,1500),(0,vmax,100),(0,1,1),(0,8,25)]
    f=sp.Poly(root.subs({v:u*x+(x*v if lo==0 else v),t:u*t}),x,y,u,v,t,zz)
    den,f=f.clear_denoms(convert=True)
    deg=f.degree_list()
    require(deg==(6,7,6,3,1,7))
    data={M:int(co) for M,co in f.terms()}
    for i in [0,5,3,1,2,4]:
        a,b,d=bounds[i]
        e=deg[i]
        # Standard Bernstein basis coefficient of x^j at degree e via affine expansion
        # x=(a+(b-a)w)/d, w^q maps to binom(k,q)/binom(e,q) at control point k.
        L=lcm(*(comb(e,j) for j in range(e+1)))
        C=[[sum(comb(j,q)*a**(j-q)*(b-a)**q*comb(k,q)*(L//comb(e,q))
            for q in range(min(k,j)+1))*d**(e-j) for k in range(e+1)] for j in range(e+1)]
        new=defaultdict(int)
        for multi,c in data.items():
            for k,h in enumerate(C[multi[i]]):
                if h:new[multi[:i]+(k,)+multi[i+1:]]+=c*h
        data=new
    require(min(data.values())>=0)
    pos=sum(v>0 for v in data.values())
    require(pos==(23360 if lo==0 else 24192))
    print('Box',lo,hi,'positive',pos,'verified')
for box in [(0,10,100,100),(10,50,100,3),(50,69,50,10),(69,73,35,11)]:
    bern(F,*box)

