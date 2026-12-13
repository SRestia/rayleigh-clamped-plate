"""Optional exact checks of the local identities and parameter bounds."""
from sympy import symbols, diff, cancel, Rational as R, factorial

def same(tag, l, r):
    if cancel(l-r)!=0:
        raise ArithmeticError(tag)
    print("PASS",tag)

s,A,C,D,m,f=symbols('s A C D m f')
ds=s*A-1
dA=A**2+m*C*A-m*C**2+D
Z=A-2*C+s*D
Y=(A-C)**2+D
V=dA+s*s+D+m*C*s*D
y=Y/Z
def d(x):
    return (ds*diff(x,s)+dA*diff(x,A)+C**2*diff(x,C)
            +(s+(A+m*C)*D)*diff(x,D)+(A-y)*f*diff(x,f))
L=Z/f**2
Lp=V/f**2
same("L derivative",d(L),Lp)
same("V derivative",d(V),(2*A+m*C)*V+m*C**2*Z)
same("L second derivative",d(Lp),(2*y+m*C)*Lp+m*C**2*L)
H=(2*y+m*C)*L-Lp
same("energy derivative",d(H),2*L*d(y))
fs=d(f)/ds
g=f-s*fs
same("g",g,f*(1-s*y)/(1-s*A))
same("model gradient",fs+A*g,y*f)
b=-2*C
bs=d(b)/ds
P,X,R2,tr,T2=symbols('P X R2 tr T2')
div=bs*P**2+(2*b-s*bs)*P*X+b*P*tr
energy=X**2+2*R2+T2-P**2*s**2+div
tangent=(f*P)**2*H+2*L*f*P*g*(X-A*P)
same("Hessian remainder",energy-tangent,
     (X-A*P)**2+2*R2+T2-2*C*P*tr+m*(C*P)**2)
l=80
norm=R(2,(2*l+1)*(2*l+2)*(2*l+3))
kin=R(l*l,2*l-1)-(l+1)+R((l+1)**2,2*l+1)
pot=R(2,(2*l-1)*2*l*(2*l+1))
same("test kinetic energy",kin,R(l,(2*l-1)*(2*l+1)))
def check(x):
    if not x: raise ArithmeticError()
check((kin+(750**2-R(1,4))*pot)/(norm*750**2)<R(2781921,2650000)<R(40,39)**2)
check(R(1,750)<R('0.00137'))
check(R(1)/R('1.95')<R('.52'))
print("PASS trial and parameter rectangle")

check(2*R(750,1502)*2>R('1.99'))
check(sum(R('1.99')**j/factorial(j) for j in range(7))>R('7.25'))
check(R(2)/R('.52')+1/R('1.73')>1/R('.23'))
check(R('.23')**2+R('.23')>R('.52')**2)
for left,right,ymax,vmax in [('0.5','.69','.5','.10'),('.69','.73','.35','.11')]:
    check(R('.23')/R(left)<R(ymax))
    for c in (R(left),R(right)): check(c-1+R('.52')**2/c<R(vmax))
print('Far bounds verified')

