"""Additional audit for n=1..6 with normalized series only.

No Bessel or root calls. Enclose 0F1( ; d/2 ; +/- R/4) by a
finite sum and twice the first omitted term. The cross equation,
with positive factors removed, is F_{n+2}(R) F_n(-R) +
F_n(R) F_{n+2}(-R) = 0. Use independent zero brackets, then direct
shifted Bessel series for both profile Taylor coefficients.
Uses the same ten algebraic tests as checks/finite.py.
"""
import sys
from pathlib import Path
from flint import arb, arb_poly, ctx
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'checks'))
from finite import require, orders, polys

def F(d,R):
    v=arb(1)
    ans=arb(0)
    for j in range(96):
        ans+=v
        v=-R*v/((2*j+2)*(d+2*j))
    require(2*abs(R)<194*(d+192))
    return ans+arb(0,2*abs(v))

def cross(n,R):
    return F(n+2,R)*F(n,-R)+F(n,R)*F(n+2,-R)

def check(n):
    lo=arb([0,5,10,15,21,27,34][n])
    hi=lo+1
    require(cross(n,lo)>0 and cross(n,hi)<0)
    for _ in range(150):
        m=(lo+hi)/2
        u=cross(n,m)
        if u>0:lo=m
        elif u<0:hi=m
        else:raise ArithmeticError("unclear midpoint")
    R=arb((lo+hi)/2,(hi-lo)/2)
    d=n+2
    j0=F(d,R)
    i0=F(d,-R)
    require(j0>0 and i0>0)
    P,Q=[],[]
    scale=arb(1)
    N=56
    for h in range(N):
        j=scale*F(d+2*h,R)/j0
        i=(-1)**h*scale*F(d+2*h,-R)/i0
        P.append(j-i)
        Q.append(j+i)
        scale*=R/((2*h+2)*(d+2*h))
    require(2*R<(2*N-4)*(d+2*N))
    # For |R|<=36 and d+2N>=115, the exponential factor is below 2.
    require(R<36 and 2*R<d+2*N)
    tail=arb(0,4*scale*(1/j0+1/i0))
    p,q=arb_poly(P+[tail]),arb_poly(Q+[tail])
    # Integrate explicitly, without arb_poly.integral.
    u=arb_poly([0]+[R*c/(2*h+2) for h,c in enumerate(P+[tail])])
    for name,f in polys(n,R,p,q,u).items():
        h=orders[name]
        require(all(f[i].contains(0) for i in range(h)))
        loss=sum((abs(c) for c in f.coeffs()[h+1:] if not c>=0),arb(0))
        require(f[h]>3*loss,n,name)
    print("PASS",n,"k squared",R,"loss ratio < 1/3")

ctx.prec=280
for n in range(1,7):
    check(n)

