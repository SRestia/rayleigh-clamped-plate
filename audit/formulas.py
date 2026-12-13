"""Compare finite.polys with formal derivatives in the t=r² coordinate."""
from pathlib import Path
import sys,re
from sympy import symbols, Rational, diff, expand, Expr
base=Path(__file__).resolve().parent.parent/'checks'
sys.path.insert(0,str(base))
import finite
t,n,P,P1,P2,P3,Q,Q1,Q2,U=symbols('t n P P1 P2 P3 Q Q1 Q2 U')
M=-2*P1
def d(F):
 return diff(F,t)+diff(F,P)*P1+diff(F,P1)*P2+diff(F,P2)*P3+diff(F,Q)*Q1+diff(F,Q1)*Q2-diff(F,U)*P/2
# z=1-t/R, take R=1 for formal derivatives in t.
finite.arb_poly=lambda x:t
finite.arb=Rational
Expr.derivative=lambda self:-d(self)
actual=finite.polys(n,Rational(1),P,Q,U)
del Expr.derivative
Z=P**2+t*M*P+U*Q
Y=t*M**2+Q*P
V=P**2+t**2*M**2-(n+1)*t*M*P+U**2+2*t*Q*P-(n-1)*U*Q
W=Z*Y+2*t*(d(Y)*Z-Y*d(Z))
N=P*Z-U*Y
H=t*P**2+U*P-t*U*M
# After cancellation of P and t factors from log(L'/y') and log(g).
k=d(V)*Z*W+2*d(Z)*V*W-d(W)*V*Z+Y*V*W
g=(Z-t*Y)*N*H+2*t*(d(N)*Z*H-N*d(Z)*H-N*Z*d(H))
expect=dict(P=P,Q=Q,Z=Z,Y=Y,V=V,W=W,N=N,H=H,k=k,g=g)
assert actual.keys()==expect.keys()
for tag,f in expect.items():
 assert expand(f-actual[tag])==0,tag
print("All ten signs and derivative terms verified symbolically.")
