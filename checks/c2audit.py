from flint import fmpq_mpoly_ctx
from fractions import Fraction as Qr
from math import prod, factorial
R=fmpq_mpoly_ctx.get(('t','a','b','e','X','U','P','Q','G'))
t,a,b,e,X,U,P,Q,G=R.gens()
def data(X,U,P,Q,G,Dt):
    J=X+a*P
    Z=(J+b*P)*P+U*Q
    Y=J**2+G*Q*P
    V=b*b*P*P+J*J-(a+b)*J*P+U*U+2*G*Q*P-(a-b)*U*Q
    W=Y*Dt(Z)-Z*Dt(Y)-b*Y*Z
    K=(V*Z*Dt(W)-Dt(V)*Z*W-2*V*W*Dt(Z))+2*(Y+b*Z)*V*W
    return J,Z,Y,V,W,K
def d(x):
    return -2*b*G*x.derivative('G')-Q*G*x.derivative('X')+P*G*x.derivative('U')+(X+a*P)*x.derivative('P')+(a*Q-U)*x.derivative('Q')
J,Z,Y,V,W,K=data(X,U,P,Q,G,d)
# radial K converted to scaled variables
W1,S1,D1,A1,N1 = fmpq_mpoly_ctx.get(('W','S','D','A','n')).gens()
def dot(f):
    return f.derivative(0)*(W1**2-N1*W1+A1*D1)+f.derivative(1)*(W1*S1-A1)+f.derivative(2)*(S1+(W1-N1)*D1)+2*A1*f.derivative(3)
Z1=W1+1+S1*D1
Y1=W1*W1+A1*D1
V1=dot(Z1)+Z1+2*Y1-2*W1*Z1
M1=Z1*dot(Y1)-Y1*(Z1+dot(Z1))
K1=((2*Y1+(3-N1)*Z1+2*dot(Z1))*V1+(N1-1)*Z1**2)*M1-V1*Z1*dot(M1)
def convert(f,i,j):
    return sum(c*b**(i-w-s-2*h-n)*P**(j-w-s-d)*J**w*U**s*Q**d*G**h*a**n for (w,s,d,h,n),c in f.terms())
for j,f,g,i,l in [('Z',Z1,Z,1,2),('Y',Y1,Y,2,2),('V',V1,V,2,2),('W',M1,W,4,4),('K',K1,K,8,8)]:
    assert convert(f,i,l)==g
    print('scaled',j,'verified')
X0,U0,P0,Q0=[R.constant(1)],[R.constant(0)],[R.constant(0)],[e]
for i in range(4):
    X0.append(-Q0[i]/(i+1))
    U0.append(P0[i]/(i+1))
    P0.append((X0[i]+(a+2*i*b)*P0[i])/(i+1))
    Q0.append(((a+2*i*b)*Q0[i]-U0[i])/(i+1))
xx,uu,pp,qq=[sum(c*t**i for i,c in enumerate(F)) for F in (X0,U0,P0,Q0)]
def mod3(f):
    return R.from_dict({M:c for M,c in f.terms() if M[0]<3})
K0=R.constant(0)
for (t0,i,j,k,h,l,m,o,g),c in K.terms():
    F=c*a**i*b**j*e**k
    for u,n in [(xx,h),(uu,l),(pp,m),(qq,o),(1-2*b*t,g)]:
        for _ in range(n):
            F=mod3(F*u)
    K0+=F
assert not K0
print('Zero coefficients at radial boundary: 0,1,2')
M2=10**10*Qr(11,4)**52
M5=10**10*Qr(11,4)**128
for err in [Qr(188,8)*36*M2/(1+Qr(195,100)**2)**120,M5/8*Qr(2,5)**191/Qr(3,5),Qr(188,8)*16*M2/6**64/Qr(5,6)**2]:
    assert err<Qr(1,10**8)
    print('error budget',float(err))
