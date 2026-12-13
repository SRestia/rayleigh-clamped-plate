"""Rigorous finite-dimensional sign certificate for the Rayleigh profiles.

Only python-flint is required. Run e.g. python finite.py 6, or python finite.py 4 200.
See ../finite.tex for the proof of the error bounds and the low-order cancellations.
"""
import math, sys, time
from flint import arb, arb_poly, ctx

def require(condition, *message):
    if not condition:
        raise ArithmeticError(*message)

def root(n,digits):
    v=arb(n-2)/2
    def W(k):
        J=k.bessel_j(v)
        I=k.bessel_i(v)
        j=k.bessel_j(v+1)
        i=k.bessel_i(v+1)
        return J*i+I*j,J*I
    # This estimate is only a seed. Only the final bracket is used.
    a=(n-2)/2
    k=arb([0,2.36,3.20,3.93][n] if n<=3 else a+1.855757*a**(1/3)+1.1)
    for _ in range(digits.bit_length()+4):
        value,ji=W(k)
        mid=(k-value/(2*ji-value/k)).mid()
        if abs(mid-k)<arb(2)**(-digits-5):
            k=mid
            break
        k=mid
    eps=arb(2)**(-digits)
    require(k>eps and W(k-eps)[0]>0 and W(k+eps)[0]<0,'bracket',n)
    k=arb(k,eps)
    r=k*k
    c=k.bessel_i(v+1)/k.bessel_i(v)/k
    nu=v+1
    scale=(nu+1).gamma()*(2/k)**nu
    j=scale*k.bessel_j(nu)
    i=scale*k.bessel_i(nu)
    require(j>0 and i>0 and c>0,'normalization',n)
    return r,c,1/j+1/i

def profiles(n,N,R,c,norm):
    a,b=-1/c,1/c
    j,i=arb(1),arb(1)
    p=[];q=[];scale=arb(1)
    major=norm
    for l in range(N):
        p.append((j-(-1)**l*i)*scale)
        q.append((j+(-1)**l*i)*scale)
        j,i,a,b=((n+2*l)*j-a)/R,(b-(n+2*l)*i)/R,j,i
        scale*=R/(2*l+2)
        major*=R/((2*l+2)*(n+2+2*l))
    require(N>=4 and R/((2*N-4)*(n+2+2*N))<arb(1)/2,'ratio')
    err=2*major*(R/(2*(n+2+2*N))).exp()
    tail=arb(0,err)
    P=arb_poly(p+[tail])
    Q=arb_poly(q+[tail])
    U=P.integral()*(R/2)
    return P,Q,U

def polys(n,R,P,Q,U):
    m=n-1
    t=arb_poly([R,-R])
    def d(x):return x.derivative()*(-1/R)
    A=d(P); B=d(Q); A2=d(A); B2=d(B)
    M=-2*A; M1=-2*A2; M2=-2*d(A2)
    U1=-P*(arb(1)/2); U2=-A*(arb(1)/2)
    S=M*P
    S1=M1*P+M*A
    S2=M2*P+2*M1*A+M*A2
    J=U*Q
    J1=U1*Q+U*B
    J2=U2*Q+2*U1*B+U*B2
    F=M*M; F1=2*M*M1; F2=2*(M1*M1+M*M2)
    G=Q*P; G1=B*P+Q*A; G2=B2*P+2*B*A+Q*A2
    Z=P*P+t*S+J
    Z1=2*P*A+S+t*S1+J1
    Z2=2*(A*A+P*A2)+2*S1+t*S2+J2
    Y=t*F+G
    Y1=F+t*F1+G1
    Y2=2*F1+t*F2+G2
    V=P*P+t*t*F-(n+1)*t*S+U*U+2*t*G-m*J
    V1=2*P*A+2*t*F+t*t*F1-(n+1)*(S+t*S1)+2*U*U1+2*(G+t*G1)-m*J1
    W=Z*Y+2*t*(Y1*Z-Y*Z1)
    W1=3*Z*Y1-Z1*Y+2*t*(Y2*Z-Y*Z2)
    N=P*Z-U*Y
    N1=A*Z+P*Z1-U1*Y-U*Y1
    H=t*P*P+U*P-t*U*M
    H1=P*P+2*t*P*A+U1*P+U*A-U*M-t*(U1*M+U*M1)
    k=V1*Z*W+2*Z1*V*W-W1*V*Z+Y*V*W
    g=(Z-t*Y)*N*H+2*t*(N1*Z*H-N*Z1*H-N*Z*H1)
    return dict(P=P,Q=Q,Z=Z,Y=Y,V=V,W=W,N=N,H=H,k=k,g=g)

orders=dict(P=1,Q=0,Z=1,Y=0,V=0,W=0,N=2,H=2,k=3,g=6)
def certify(n):
    N=3*n//4+72
    bits=9*n//4+256
    ctx.prec=bits+n+128
    R,c,norm=root(n,bits)
    ctx.prec=bits
    pp=polys(n,R,*profiles(n,N,R,c,norm))
    margin=arb(0)
    for key,f in pp.items():
        j=orders[key]
        require(f[j]>0,n,key,'leading',f[j])
        for i in range(j):
            require(f[i].contains(0),n,key,'vanishing',i,f[i])
        rem=arb(0)
        for v in f.coeffs()[j+1:]:
            if not v>=0:
                rem+=abs(v)
        require(f[j]>2*rem,n,key,'tail',rem,f[j])
        margin=margin.max(rem/f[j])
    # Report an exponent bound via exact dyadic comparison.
    if n<=2:
        require(margin<arb(1)/3)
        return 'n=%d N=%d bits=%d k=%.10f error-ratio<1/3 PASS'%(n,N,bits,float(R.sqrt()))
    j=0
    while margin<arb(2)**(-j-16):
        j+=16
        if j>4096:
            break
    return 'n=%d N=%d bits=%d k=%.10f error-ratio<2^(-%d) PASS'%(n,N,bits,float(R.sqrt()),j)

if __name__=='__main__':
    a=int(sys.argv[1]) if len(sys.argv)>1 else 6
    b=int(sys.argv[2]) if len(sys.argv)>2 else a
    require(1<=a<=b)
    start=time.monotonic()
    workers=int(sys.argv[3]) if len(sys.argv)>3 else 1
    if workers==1:
        for n in range(a,b+1):
            print(certify(n),flush=True)
    else:
        from multiprocessing import Pool
        with Pool(processes=workers) as pool:
            for line in pool.imap(certify,range(a,b+1)):
                print(line,flush=True)
    print('Elapsed %.2fs'%(time.monotonic()-start))

