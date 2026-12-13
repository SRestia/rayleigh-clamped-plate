# Independent check of the large-dimension certificates

14 December 2026. This internal AI review concerns the Rayleigh manuscript only. I developed the separate finite-dimensional certificate and have excluded it from this review. I did not write the boundary or interior certificates under review.

**Finding.** I found no unresolved sign, interval, or coverage error in the large-dimension curvature tests. My separate implementations give the advertised signs. This report does not establish the remaining analytic parts of the paper or constitute external review.

## Interfaces and region coverage

The quantities compared in both regions are multiples of $L''y'-L'y''$. It is important to avoid assuming that $y'$ has one sign before the test. In the interior one has
\[
 r^5 f^2 Z_*^3(L''y'-L'y'')=
 [Z_*\dot V_*+2V_*(\dot Z_*+Y_*-(W-1)Z_*)]N-Z_*V_*\dot N .
\]
This follows by the product rule from the displayed expressions for $L'$ and $y'$, with dot meaning $r\,d/dr$. Substituting $\dot V_*=(2W-m)V_*+mZ_*$ gives the printed numerator. In the outer region with dots meaning $d/dt$, one has $d/dr=-\sqrt G\,d/dt$, $L'=V_0/(G P^2 f^2)$, $y'=W_0/(G Z_0^2)$ and
\[
 G^{5/2}Z_0^3 P^2 f^2 (L''y'-L'y'')=K_0 .
\]
Here the two terms obtained by differentiating the common $1/G$ cancel. The remaining terms involving $P$ and $f$ give the factor $2(Y_0+b Z_0)$ in $K_0$. This derivation works through a possible zero of $W_0$. Since $p>0$ and $1+rA>0$ give $Z>0$, neither prefactor changes the sign. The positivity of $V$ in the main text follows separately from the integrating factor $r^m p^2$ and its zero limit after multiplication by $V$ at the origin. Thus one can use the decreasing ratio $y'/L'$ up to the endpoint, whose limiting value is one.

I recomputed the Rayleigh upper estimate on $j_{n/2,1}^2$ from the trial function. Dividing each weighted monomial integral by the zeroth weighted integral gives $j!/\prod_{i=0}^{j-1}(2L+ix)$. The resulting degree-six numerator agrees term for term with boundary.tex after multiplication by 7290. The lower estimate from the half-line test follows by minimizing $5/(2\sqrt{2x})+x/2$. The rational numerical comparisons on both sides are in audit-interfaces.py. In particular $n\ge1500$ implies $k>750$, $k/n<0.52$, $\ell<0.111$, $\alpha\in[1.95,2]$ and $b<0.00137$. The two regions use exactly the same squared radial distance coordinate and both include $t=2$.

## Boundary check

I derived and implemented an alternative coefficient recurrence. For $X_\pm=T\pm U$ one has
\[
 G\ddot X_\pm=\alpha\dot X_\pm\pm X_\pm,\qquad
 X_\pm(0)=1,\quad \dot X_\pm(0)=-\eta .
\]
The continued fraction was evaluated with forward continuants in place of backward substitution. With $J=G\dot P$, I used
\[
 V_0=2Y_0+bZ_0-G\dot Z_0,\qquad
 G\dot V_0=(\alpha-b)(V_0-bZ_0),\qquad
 W_0=Y_0(2Y_0-V_0)-G Z_0\dot Y_0
\]
by the radial equations. The expression checked was
\[
 K_0=G V_0 Z_0\dot W_0+2(V_0-Y_0)V_0W_0
             -(\alpha-b)(V_0-bZ_0)Z_0W_0.
\]
The separate script audit-c2.py retains $X_\pm$ to degree 193. This suffices even for the extra differentiations because the derivative of $W_0$ is multiplied by $Z_0=O(t)$. I used a cosine matrix built entry by entry with shifted Chebyshev coefficient weights, independent of the library DCT convention. The once-normalized array uses penalty $\sqrt 2$ on modes with exactly one zero index to reproduce the paper's uniform weight. I get a lower bound in $0.1787433449625902763805643423390294381213013\pm 3\cdot10^{-44}$. Keeping the exact smaller coefficient penalties gives a lower bound greater than $0.17919$. Both estimates comfortably exceed $0.10$. The full program checks each coefficient of order 3 through 190 across both grids. The Horner lower update uses $\min(0,\cdot)$ because $t$ may equal zero. The paper's DCT flattening order and endpoint factors therefore pass an independent check.

The low-degree cancellations in $K_0$ were verified symbolically in audit-interfaces.py. Its first three coefficients are identically zero for arbitrary initial value $e$, and its cubic coefficient is
\[
 (2b-e)(3\alpha b-2\alpha e-3b^2-4be+2e^2)/3.
\]

### Error budget

A pair of reciprocal maps has derivative at most $(1+1.95^2)^{-2}$ on $[0,1]$. Sixty pairs yield the exponent $-120$. The ellipse of parameter 6 has real extremes $-25/24,49/24$ in each shifted coordinate. In particular even the crude estimate $1.897-238(0.0028)>1.2$ keeps all finite continued-fraction denominators in the right half-plane, by induction. Analytic interpolation concerns the approximating continued fraction only. It needs no analytic extension of the true Bessel ratio.

For the ODE on the complex disk of radius five, $|G|\ge0.972$ and $(1+2.053)/0.972<3.2$. The derivative bounds $4F,11F$ follow from this and the differentiated equations. For $J$ they give $4F,10F,28F$ using $\ddot T=-\dot Q$. Applying the product rule gives the manuscript's bounds $40,400,4000$ in units of $F^2$ for each quadratic profile. The derivative of $Y_0\dot Z_0-Z_0\dot Y_0$ cancels its mixed terms. With the resulting bounds $40000,400000$ in units of $F^4$ for $W_0,\dot W_0$, the constant in the estimate on $K_0/F^8$ is below $3\cdot10^9$. The value $10^{10}$ in the text is sufficient.

The dependence of each retained coefficient on the initial value has degree at most eight since $V_0,Y_0,Z_0$ are quadratic and $W_0$ quartic. Thus the unit-circle derivative estimate costs $1+\cdots+8=36$. A tensor mode with a frequency outside the grid aliases to one other signed mode or to zero. Its interpolation error is at most two. The two omitted strips, allowing their overlap, have total geometric weight at most $2\cdot6^{-64}/(1-1/6)^2$. These facts give the stated errors after division by $t^3$, with 188 retained coefficients. Using the rational upper bounds on the exponentials, the three errors in order are less than $10^{-46}$, $3.53\cdot10^{-11}$ and $6.0\cdot10^{-15}$. The sign remains strict up to the open endpoint. In particular the smallest margin among the three stated $10^{-8}$ tests is the Taylor tail.

## Interior check

The logarithmic derivatives of the Bessel ratios yield $\dot b_i=2b_i+b_i^2$ and $\dot i_i=2i_i-i_i^2$. The expression $q=\dot B/B-2$ gives the manuscript's equation for $\dot q$ directly. Under the probability weights $b_i/B$, the second moment is at least $q^2$. Hence $\dot q\ge q(2+q)$ and $q/B$ is nondecreasing with lower limit $2/(n+4)$. This suffices for the substitution $v_1\ge u_1x$. Writing $C_0=n-B$, the bound $C_0q-B(q+2)\le-2q(q+2)$ makes the constant term strictly positive, since $C_0+B(q+2)=n+B(q+1)>0$. It is essential to keep the constant term separate as some coefficients of the remainder vanish.

For coverage I checked the inequality $2k\xi/(n+2)>1.99$ and its exponential comparison, the first-contact argument at $B=n/2$, the clamped endpoint $B(k)=2n+I(k)$, and the reciprocal integral comparison for $B>n/2$. In particular $2/0.52+1/1.73>1/0.23$. For $x\ge0.50$ the ratio $y_1<0.23/x$ fits both upper subdivisions. The convex function $x-1+0.52^2/x$ has maximum below $0.10$ on $[0.50,0.69]$ and below $0.11$ on $[0.69,0.73]$. The bound for $x\le0.50$ is $v_1\le\sqrt{0.5/1500}<0.03$. In the first box the free variable is $(v_1-u_1x)/x$ for $x>0$, within $[0,1]$. Thus the overlaps contain no omission or interval-direction reversal.

In audit-far.py I expanded $\mathcal K$ by direct differentiation of
$V_*=W^2-(n+1)W+1+2aD+S^2-(n-1)SD$ and the cross expression at the start of this review. I used SymPy for exact rational polynomials. I obtained 1457 terms after unscaled substitution, verified the constant term and the divisibility of $F_0$, and obtained 1363 terms after the replacement. The replacement is valid on the true parameter set since
$x(1+y_1^2)-1+y_1=2u_1+v_1-y_1(2u_1-t_1)$.
For each coordinate I performed the affine change to the unit interval and used the monomial-to-Bernstein coefficient formula $\binom{k}{j}/\binom{d}{j}$ for the $k$th coefficient of $w^j$ in degree $d$. This independent transform with Python integers and common positive denominators gave degree vector $(6,7,6,3,1,7)$ and positive counts $23360,24192,24192,24192$ with no negative coefficient. Bernstein nonnegativity holds on the closed boxes.

## Records and potential failure points

The most sensitive interfaces are the derivative direction in the decreasing boundary coordinate, the exact triple zero that permits division by $t^3$, and the use of an algebraic relation in the interior before extending the certificate to a larger box. Each was checked above. The original scripts were also rerun successfully. The review scripts use SymPy or python-flint for algebra and share the latter arithmetic library with the boundary implementation. This is independent formula and implementation checking, not independent verification of the numerical library.

The accompanying records are replay-c2.log and replay-far.log for the submitted scripts, and audit-c2.log, audit-far.log, audit-interfaces.log for the additional scripts of the same names. SHA-256 digests of the reviewed computations follow.

| Script | SHA-256 |
|---|---|
| c2.py | 001D6685EA7E6E087226B20B4F6293EDF9748AC44F5AB1BEC35EF4973ADF1815 |
| far.py | 2C9E1707ECA2F562CE2C00759C5E6CFFFE0D3521FCE9074BFABA170F7A16B6FC |

