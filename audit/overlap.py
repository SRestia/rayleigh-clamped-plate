"""Optional interface test. Compare Bessel jets at n=1500, t=2.

The comparison uses full ball precision. Displayed intervals are rounded
for readability. Run from the repository root with python audit/overlap.py.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"checks"))
from finite import root, arb, ctx
from flint import arb_series as AS
ctx.prec=5500
ctx.cap=8
n=1500
v=n//2-1
m=n-1
R,c,norm=root(n,3631)
k=R.sqrt()
r0=(R-4*k).sqrt()
r=AS([r0,1])
def B(sgn):
    def phi(x,v):
        return x.bessel_j(v) if sgn<0 else x.bessel_i(v)
    # Expansion in squared radius around r0.
    D=(r*r-r0*r0)/2
    S=0
    T=AS([1])
    for j in range(8):
        S+= T*phi(r0,v+j)
        T*=D*sgn/(r0*(j+1))
    return S*(k/r0)**v/(2*phi(k,v))
F=B(1);J=B(-1)
u=F-J; T=F+J
d=lambda z:z.derivative()
p=-d(u)
A=-d(p)/p
D=d(T)/p
s=u/p
Y=(A+1/r)**2+D
Z=A+2/r+s*D
V=d(A)+s*s+D-m*s*D/r
y=Y/Z
Kp=((d(V)-2*(A-y)*V)*d(y)-V*d(d(y)))
gp=(A-y)+d(((1-s*y)/(1-s*A)).log())
def value(key,v):
    if isinstance(v,AS):v=v[0]
    print(key,v.str(22))
    return v
def check(l,r):
    h=(l/r)[0]
    if not (h.contains(1) and h.rad()<arb('1e-180') and h>0):
        raise ArithmeticError(h)
    print('ratio encloses 1, radius below 1e-180')
for (key,x) in [('k',k),('r at t=2',r0),('alpha',n/k),('b',1/k),('eta',k*c),('gamma',(2*k-n)/k**(arb(1)/3)),('finite z',4/k),('gprime/g',gp),('yprime',d(y)),('f^2(L\'\'y\'-L\'y\'\')',Kp)]:
    if not value(key,x)>0: raise ArithmeticError(key)
# Finite profile, t=r^2
t=r*r
dd=lambda y:d(y)/(2*r)
P=p/r; Q=d(T)/r; M=-2*dd(P)
ZF=P*P+t*M*P+u*Q
YF=t*M*M+Q*P
VF=P*P+t*t*M*M-(n+1)*t*M*P+u*u+2*t*Q*P-m*u*Q
WF=ZF*YF+2*t*(dd(YF)*ZF-YF*dd(ZF))
NF=P*ZF-u*YF
HF=t*P*P+u*P-t*u*M
KF=dd(VF)*ZF*WF+2*dd(ZF)*VF*WF-dd(WF)*VF*ZF+YF*VF*WF
GF=(ZF-t*YF)*NF*HF+2*t*(dd(NF)*ZF*HF-NF*dd(ZF)*HF-NF*ZF*dd(HF))
check(GF/(r*ZF*NF*HF), gp)
check(2*r*KF/(VF*ZF*WF)*V*d(y), Kp)
# Boundary layer, dot=d/dt with t=(k²-r²)/(2k)
G=t/R
dot=lambda y:-k*d(y)/r
P=dot(u); Q=-dot(T); alpha=n/k; b=1/k; J=T+alpha*P
Z0=(J+b*P)*P+u*Q;Y0=J*J+G*Q*P
V0=b*b*P*P+J*J-(alpha+b)*J*P+u*u+2*G*Q*P-(alpha-b)*u*Q
W0=G*(Y0*dot(Z0)-Z0*dot(Y0))-b*Y0*Z0
K0=G*(V0*Z0*dot(W0)-dot(V0)*Z0*W0-2*V0*W0*dot(Z0))+2*(Y0+b*Z0)*V0*W0
check(K0/(G**2*G.sqrt()*Z0**3*P**2), Kp)
value('K0/t^3',K0/8)
# Interior
dot=lambda y:r*d(y)
W=1+r*A;S=r*s
ZF=W+1+S*D
YF=W*W+t*D
VF=dot(ZF)-ZF+2*YF-2*(W-1)*ZF
N=(dot(YF)-YF)*ZF-YF*dot(ZF)
KK=((2*YF+(2-m)*ZF+2*dot(ZF))*VF+m*ZF**2)*N-VF*ZF*dot(N)
check(KK/(r**5*ZF**3), Kp)
B=r0*r0.bessel_j(v+2)/r0.bessel_j(v+1)
I=r0*r0.bessel_i(v+2)/r0.bessel_i(v+1)
q=B-(n+2)+r0*r0/B
qI=I+(n+2)-r0*r0/I
for key,j in [('x',B/n),('y1',I/B),('z',D-1),('u1',arb(1)/n),('v',q/n-B/(n*n)),('tau',qI)]:
    value(key,j)
