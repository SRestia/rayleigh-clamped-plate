"""Exact rational polynomial certificate on the inner interval.
Requires python-flint. Run with python far.py. No data files.
"""
from flint import fmpq, fmpq_mpoly_ctx

def require(value):
    if not value:
        raise ArithmeticError("Failed certificate")

def unscaled():
    R = fmpq_mpoly_ctx.get(("W", "S", "D", "a", "n"))
    W, S, D, a, n = R.gens()
    m = n - 1
    vector = (W**2-n*W+a*D, W*S-a, S+(W-n)*D, 2*a)
    def dot(f):
        return sum(r*f.derivative(j) for j,r in enumerate(vector))
    Z = W + 1 + S*D
    Y = W**2 + a*D
    V = dot(Z)-Z+2*Y-2*(W-1)*Z
    N = (dot(Y)-Y)*Z-Y*dot(Z)
    K = ((2*Y+(2-m)*Z+2*dot(Z))*V+m*Z**2)*N-V*Z*dot(N)

    B,I,q,n,z = fmpq_mpoly_ctx.get(("B","I","q","n","z")).gens()
    ans = K.compose(B+z*(B+I)/2, n-B+z*(n+(I-B)/2), 1+z,
                    B*(n-B+2+q), n)
    C = n-B
    base = -2*B**2*(q+1)*(n+1)*(
        2*(C+B*(q+2))*(C*q-B*(q+2))+C*(q-3)-5*B*q-9*B-q-3)
    require(ans.subs({"z":0}) == base)
    print("Constant term identity verified")
    return ans-base

R = fmpq_mpoly_ctx.get(("x","y","u","v","t","z"))
x,y,u,v,t,z = R.gens()

def normalized(K):
    # Scale by 1/(z B^2 n^6).
    F = R.constant(0)
    for (i,j,k,l,h),coeff in K.terms():
        require(i+j>=2 and i+j+k+l<=8 and h>=1)
        F += coeff*x**(i+j-2)*y**j*v**k*u**(8-i-j-k-l)*z**(h-1)
    F0 = F.subs({"u":0,"v":0})
    A = x*y**2+x-1+y
    T = F0//A
    require(T*A == F0)
    return F-F0+T*(2*u+v-y*(2*u-t))

def remap(P,j,lo,hi):
    # Substitute (lo+hi*X)/(1+X) and clear (1+X)^degree.
    X = R.gens()[j]
    d = P.degrees()[j]
    by_degree = [{} for k in range(d+1)]
    for M,c in P.terms():
        by_degree[M[j]][M[:j]+(0,)+M[j+1:]] = c
    return sum(R.from_dict(Q)*(lo+hi*X)**k*(1+X)**(d-k)
               for k,Q in enumerate(by_degree) if Q)

boxes = (
    (0,10,100,100),
    (10,50,100,3),
    (50,69,50,10),
    (69,73,35,11),
)

def verify(F,box):
    xa,xb,yb,vb = box
    P = F.compose(x,y,u,u*x+(x*v if xa==0 else v),t*u,z)
    for j,lo,hi in ((4,0,1),(3,0,fmpq(vb,100)),
                     (0,fmpq(xa,100),fmpq(xb,100)),(1,0,fmpq(yb,100)),
                     (2,0,fmpq(1,1500)),(5,0,fmpq(32,100))):
        P = remap(P,j,lo,hi)
    require(len(P)>0 and all(c>0 for c in P.coeffs()))
    print("PASS",box,"degrees",P.degrees(),"positive terms",len(P))

if __name__ == "__main__":
    F = normalized(unscaled())
    for box in boxes:
        verify(F,box)
