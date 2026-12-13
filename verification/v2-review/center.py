import sympy as sp
# symbolic: radial U=u(r), r=|x-a|, n=3; check D^2U = P(A e e^T - Pi/r), with P=-u', A=-p'/p, e=grad U/P
x=sp.symbols('x1:4',real=True); a=sp.symbols('a1:4',real=True)
u=sp.Function('u')
r=sp.sqrt(sum((xi-ai)**2 for xi,ai in zip(x,a)))
U=u(r)
grad=sp.Matrix([sp.diff(U,xi) for xi in x])
H=sp.Matrix(3,3,lambda i,j: sp.diff(U,x[i],x[j]))
R=sp.Symbol('R',positive=True)
p=-sp.diff(u(R),R); A=-sp.diff(p,R)/p
P=p.subs(R,r)
e=grad/P
Pi=sp.eye(3)-e*e.T
rhs=P*(A.subs(R,r)*e*e.T-Pi/r)
print(sp.simplify(H-rhs))
# check grad rho=-e with rho=r and x+rho e = a
print(sp.simplify(sp.Matrix(x)+r*e-sp.Matrix(a)).applyfunc(lambda t: sp.simplify(t.subs(sp.Derivative(u(r),r),-sp.Symbol('q',positive=True)))))
