"""Boundary comparison, cancellations and constants in exact rational arithmetic."""
import sympy as s
from math import comb, factorial
R=s.Rational
def require(c):
    if not c: raise ArithmeticError()
a,b,t,e=s.symbols('a b t e')
def cut(x):return sum(co*t**i for (i,),co in s.Poly(x,t).terms() if i<6)
def X(v):
    q=[s.Integer(1),-e]
    for j in range(5):q.append(((a+2*j*b)*q[-1]+v*q[-2]/(j+1))/(j+2))
    return sum(k*t**i for i,k in enumerate(q))
T=(X(1)+X(-1))/2
U=(X(1)-X(-1))/2
d=lambda p:s.diff(p,t)
P=d(U)
Q=-d(T)
G=1-2*b*t
J=T+a*P
Z=cut((J+b*P)*P+U*Q)
Y=cut(J**2+G*Q*P)
V=cut(b*b*P*P+J**2-(a+b)*J*P+U**2+2*G*Q*P-(a-b)*U*Q)
def vanishes(p,k):
    require(s.expand(p).series(t,0,k).removeO().expand()==0)
vanishes(G*d(Z)-2*Y-b*Z+V,4)
vanishes(G*d(V)-(a-b)*(V-b*Z),4)
W=cut(G*(Y*d(Z)-Z*d(Y))-b*Y*Z)
K=cut(G*cut(V*Z)*d(W)+2*cut((V-Y)*V)*W-(a-b)*cut((V-b*Z)*Z)*W)
vanishes(K,3)
print('K0 vanishing confirmed. Cubic leading term:',s.factor(K.coeff(t,3)))
x,y=s.symbols('x y')
L=R(11,6)
p=y*(1+R(7,2)*y)
q=(R(77,20)*(1-x*y)**2-2*y+x*y*y+x*x/4)*p**2-((1-x*y)*s.diff(p,y)-L*p)**2
beta=s.expand(7290*sum(co*factorial(i)*s.prod((2*L+j*x) for j in range(i,6)) for (i,),co in s.Poly(q,y).terms()))
print('Gamma majorant test',beta)
require(s.Poly(beta,x).all_coeffs()==[437400,6650910,10279710,-80013555,-256675383,-252968082,5312296])
require(750**2>80**3)
require(5312296>80013555*R(1,80)**3+256675383*R(1,80)**2+252968082*R(1,80))
require(750*R(111,1000)**3>1 and R(111,1000)**3<R('0.00137') and R('3.85')*R(111,1000)**2<R('0.05'))
require(1500**2*R('0.04')**3>R('3.85')**3*R('0.52'))
require(3**3*R(25,64)>R('2.19')**3)
require(500*R('0.126')**3>1)
require((2*R('0.996'))**2>R('1.57')**3)
require(R('2.19')*R('1.57')-2*R('0.126')>R('3.18'))
require(R('3.18')>R('3.12')+R('1.56')**2*R('0.126')**2)
require(R('3.12')**3>R('3.09')**3*(1+R('1.56')*R('0.126')**2))
print('Outer and inner boxes overlap at n=1500')
M2=10**10*R(11,4)**52
M5=10**10*R(11,4)**128
ex=[R(188,8)*36*M2/(1+R('1.95')**2)**120,R(1,8)*M5*R(2,5)**191/R(3,5),R(188,8)*16*M2/(6**64*R(5,6)**2)]
require(max(ex)<R(1,10**8))
print('C2 global errors (ball arithmetic excluded) under', [float(v) for v in ex])
require(2*R(750,1502)*2>R('1.99'))
require(sum(R('1.99')**j/factorial(j) for j in range(7))>R('7.25'))
require(R(2)/R('.52')+1/R('1.73')>1/R('.23'))
require(R('.23')**2+R('.23')>R('.52')**2)
for left,right,ymax,vmax in [('0.5','.69','.5','.10'),('.69','.73','.35','.11')]:
    require(R('.23')/R(left)<R(ymax))
    for c in (R(left),R(right)): require(c-1+R('.52')**2/c<R(vmax))
print('Far bounds verified')

