"""Optional exact verification of the three barriers in Section 4.1."""
import sympy as s
W,H,C,b,n,P,E,e,a=s.symbols('W H C b n P E e a')
ep=C+W-n
p=ep-C*(1-b)
W1=W*ep+C*H
C1=C*(p-H)
H1=(W+H)*(2+H)-W1
b1=-2*b*p
def d(g):
    return s.cancel(sum(s.diff(g,x)*y for x,y in [(W,W1),(H,H1),(C,C1),(b,b1)]))
E1=1+H-ep
J=1+C*(E1+b-1)
F=C*H-W
for f in [d(E1)-((2*W+H)*E1-(n-1)*H-C*p), d(F)-(C*H*J+((C+1)*ep-C*(H+2))*F)]:
    assert s.expand(f)==0
Jd=d(J).subs({H:(C+1)*E+P,W:n+1-C+C*E+P,b:1-1/C-E}).expand()
assert (Jd-(E*(C*(3*C+1)*E-(n+1)*C**2+(n+4)*C+1)+P*(5*C*E-(n+1)*C-C**2+2))).expand()==0
j=1/(1+H)
Z=W+1+C
K=W*W+C*(W+H)
U=W+1-j
R=s.cancel((W-1-K/Z+d(U)/U-d(Z)/Z)*Z*U/j**2)
red=s.cancel((((1-j**2)*(W*e+C*H)+j**2*(W+H)*(2+H))*Z-(1+C+W*e+C*H+C*P)*U)/j**2)
assert s.cancel(R-red.subs({e:ep,P:p}))==0
red=red.subs(P,e)
assert s.expand(s.diff(red,e)-(-C*(H*H+H+W)+W*(H-W)))==0
red=s.factor(red.subs({e:1+H,C:a*W/H}))
assert s.cancel(red-H-W*(1+H)-(a-1)*W*(W*(a*H+2*a-1)-H*(H+1)))==0
print('All barrier identities and strict multiplier reduction passed')
