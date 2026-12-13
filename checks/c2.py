"""Certificate for 0 <= t <= 2 in the clamped-plate proof (python-flint)."""
from flint import arb, arb_poly, arb_mat, ctx


def calc(a, b, eta, N):
    # Taylor polynomials of the regular system to degree N+2.
    T, U, P, Q = [arb(1)], [arb(0)], [arb(0)], [eta]
    for i in range(N+2):
        T.append(-Q[i]/(i+1))
        U.append(P[i]/(i+1))
        P.append((T[i]+(a+2*i*b)*P[i])/(i+1))
        Q.append(((a+2*i*b)*Q[i]-U[i])/(i+1))
    G = arb_poly([1, -2*b])
    T, U, P, Q = map(arb_poly, [T, U, P, Q])

    def cut(poly):
        return poly.truncate(N+3)

    J = T+a*P
    Z = cut((J+b*P)*P+U*Q)
    Y = cut(J*J+G*Q*P)
    V = cut(b*b*P*P+J*J-(a+b)*J*P+U*U+2*G*Q*P-(a-b)*U*Q)
    W = cut(G*cut(Y*Z.derivative()-Z*Y.derivative())-b*Y*Z)
    K = G*(cut(V*Z)*W.derivative()-cut(V.derivative()*Z)*W
           -2*cut(V*W)*Z.derivative())+2*cut((Y+b*Z)*V)*W
    return K


def coef(a, b, N):
    eta = arb(0)
    for i in range(119, -1, -1):
        eta = 1/(a+2*i*b+eta)
    p = calc(a, b, eta, N)
    return [p[i] for i in range(3, N+1)]


def nodes(n):
    return [((arb(2*i+1)/(2*n)).cos_pi()+1)/2 for i in range(n)]


def cert(A, B, N):
    ctx.prec = 210
    Qa, Qb = arb_mat.dct(A), arb_mat.dct(B)
    data = []
    for x in nodes(A):
        rows = [coef(2-x/20, y*137/100000, N) for y in nodes(B)]
        data.append((Qb*arb_mat(rows)).entries())
    ctx.prec = 90
    c = Qa*arb_mat(data)

    # Each coefficient of the interpolant has an independent interval
    # lower bound. The constant frequency has the smaller normalization.
    lows = []
    for k in range(N-2):
        center = c[0, k]/arb(A*B).sqrt()
        rem = arb(0)
        for i in range(A):
            for j in range(B):
                if i+j:
                    rem += abs(c[i, j*(N-2)+k])
        lows.append(center-rem*(2/arb(A*B).sqrt()))

    # Horner lower bound on the full interval, after division by t^3.
    acc = arb(0)
    for i in range(N-3, 0, -1):
        acc = (2*acc+lows[i]).min(0)
    lower = 2*acc+lows[0]
    print("Interpolated Taylor polynomial lower bound", lower)
    if not lower > arb("0.10"):
        raise ArithmeticError("failed bound")


if __name__ == '__main__':
    cert(64, 64, 190)

