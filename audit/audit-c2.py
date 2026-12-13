"""Independent reconstruction of the Taylor/interpolation check for t<=2."""
from flint import arb, arb_poly, arb_mat, ctx

def require(x):
    if not x: raise ArithmeticError
def ode(A,b,e,s,N):
    # The two Helmholtz factors X=T+/-U solve GX''=A X'+s X.
    Y=[arb(1),-e]
    for j in range(N+2):
        Y.append(((A+2*j*b)*Y[-1]+s*Y[-2]/(j+1))/(j+2))
    return arb_poly(Y)

def c2(A,b,N=190):
    # Forward continuants [0;A,A+2b,...]
    a,d,v,w=arb(0),arb(1),arb(1),arb(0)
    for i in range(120):
        c=A+2*i*b
        a,d,v,w=c*a+v,c*d+w,a,d
    e=a/d
    X=ode(A,b,e,1,N)
    Y=ode(A,b,e,-1,N)
    U=(X-Y)*arb('0.5')
    P=U.derivative()
    Q=-(X+Y).derivative()*arb('0.5')
    G=arb_poly([1,-2*b])
    H=G*P.derivative()
    def cut(t):return t.truncate(N+3)
    Z=cut(P*(H+b*P)+U*Q)
    L=cut(H**2+G*P*Q)
    V=cut(2*L+b*Z-G*Z.derivative())
    W=cut(L*(2*L-V)-G*Z*L.derivative())
    K=cut(G*cut(V*Z)*W.derivative()+2*cut((V-L)*V)*W-(A-b)*cut((V-b*Z)*Z)*W)
    require(all(K[i].contains(0) for i in range(3)))
    return [K[j] for j in range(3,N+1)]

def verify(n=64,N=190):
    ctx.prec=246
    theta=[arb(2*i+1)/(2*n) for i in range(n)]
    nodes=[(1+x.cos_pi())/2 for x in theta]
    # Unnormalized DCT and explicit endpoint weights in both indices
    A=arb_mat([[arb(1)/n if not i else (i*x).cos_pi()*2/n for x in theta] for i in range(n)])
    data=[]
    for x in nodes:
        ymat=arb_mat([c2(2-x/20,arb(137)*y/100000,N) for y in nodes])
        data.append((A*ymat).entries())
    ctx.prec=148
    aa=A*arb_mat(data)
    E=arb(0)
    C=arb(0)
    hr=arb(2).sqrt()
    for j in range(N-3,-1,-1):
        rem=arb(0)
        sr=arb(0)
        for i in range(n):
            for k in range(n):
                if i+k==0: continue
                coeff=abs(aa[i,k*(N-2)+j])
                rem+=coeff
                sr+=coeff if i*k else hr*coeff
        C=aa[0,j]-sr+C.min(0)*2
        E=aa[0,j]-rem+E.min(0)*2
    print('Original coefficient penalties',C)
    print('Exact weight penalties',E)
    require(C>arb('.10') and E>arb('.10'))

if __name__=='__main__':
    verify()

