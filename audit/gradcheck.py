from sympy import *
n,W,C,E,P,b,H,e,a=symbols('n W C E P b H e a')
Wdot=W*e+C*H; Hdot=(W+H)*(2+H)-Wdot
Edot=(2*W+H)*E-(n-1)*H-C*P
Jdot=(H-P)+C*(Edot-2*b*P)
j0={b:1-E-1/C, H:(C+1)*E+P,W:n+1-C+C*E+P}
jx=E*(C*(3*C+1)*E-(n+1)*C**2+(n+4)*C+1)+P*(5*C*E-(n+1)*C-C**2+2)
print('J0',factor(Jdot.subs(j0)-jx))
for s in [E,P]:
 t=factor(expand(jx).coeff(s,1).subs({E:0,P:0})+expand(jx).coeff(E*s)*E)
 print('at max',factor(t.subs(E,1-1/C)))
Fdot=C*H*(P-H)+C*Hdot-Wdot
J=1+C*(E+b-1)
Fx=C*H*J+((C+1)*e-C*(H+2))*(C*H-W)
print("F",factor((Fdot-Fx).subs({E:1+H-e,P:e-C*(1-b)})))
Z=W+1+C;K=W**2+C*(W+H);j=1/(1+H)
R_orig=((W-1)*Z-K-Wdot-C*(P-H))*(W+1-j)*(1+H)**2 + (Wdot+Hdot*j*j)*Z*(1+H)**2
R=((1-j*j)*Wdot+j*j*(W+H)*(2+H))*Z*(1+H)**2-(1+C+Wdot+C*P)*(W+1-j)*(1+H)**2
print('R',factor(R-R_orig))
print('coeff',factor(diff(R.subs(P,e),e)+C*(H**2+H+W)-W*(H-W)))
print('last',factor(R.subs(P,e).subs(e,1+H).subs(C,a*W/H)-H-W*(H+1)-(a-1)*W*(W*(a*H+2*a-1)-H*(H+1))))

