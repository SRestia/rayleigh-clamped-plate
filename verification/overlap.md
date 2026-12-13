# Check of strictness, certificate overlap and polarization in v1

I examined the local release checkout at commit c8f5d1e493d1e59f736d768ace91a797bde20e58. I found no gap in these three interfaces. The strict conclusion is $0<g(r)<1$ for $0<r<k$. At the endpoints the continuous values are $g(0)=0$ and $g(k)=1$. There is no uniform gap from one on the entire interval.

I developed the original finite-dimensional program. This check independently reconstructs the overlap by Bessel jets and checks the analytic multiplier by symbolic differentiation. It is an internal check by a contributor, without human refereeing.

## 1. Why the multiplier is strictly below one

For $1\le n\le1500$, local.tex states only the weak inequality needed there. However, the ten tests in finite.tex are strict after removing the stated powers of $z=1-r^2/k^2$. In particular the leading coefficient test and the summed error comparison yield strict positivity of $P,Z_*,N_*,H_*,G_*$ for every $0<z\le1$. The derivative identity uses $t=r^2$ and reads
\[
 g=\frac{ftP N_*}{Z_*H_*},\qquad
 (\log g)'=\frac{G_*}{rZ_*N_*H_*}.
\]
For $0<r<k$ every factor in these expressions is positive. Since $g=f-sf_s=1+O((k-r)^2)$ at the clamped end, $g$ increases strictly up to one. At the center $f=\kappa s+O(s^{-1})$ with a differentiable convergent expansion, so $g=O(s^{-1})$. I checked the archived log for one ordered passing record for every integer $1$ through $1500$, including the two smaller-dimensional tests with error ratios below $1/3$. I reran only dimension 1500 in this review.

For $n\ge1500$ the multiplier proof in gradient.tex is independent of the curvature tests. I reconstructed the three barrier derivatives from the displayed differential system using symbolic differentiation. Log concavity and strict convexity of the positive radial factor give $0<H<W$ by integrating the tangent exponential and the positive part of the tangent line. The terminal limit $E_1\to(n-1)/3+k\lambda/6>1$ and the strictly negative derivative at any zero give $E_1>0$. At a zero of $J_1$, replacing $E_1$ by $1-1/C_1$ in its two derivative coefficients gives the strict upper bounds
\[
 C_1[(n+2)-(n-2)C_1],\qquad -C_1^2-(n-4)C_1-3 .
\]
These imply the printed upper estimate for $n\ge6$. The negative $P_1$ term dominates even for $1<C_1<2$ by the stated lower bound on $P_1$. Positivity of $F_1=C_1H-W$ then follows from the positive forcing term and the negative limiting homogeneous coefficient in logarithmic time. Explicitly, the term propagated from time $\log\epsilon$ vanishes as $\epsilon\downarrow0$ and the forcing integrated over any fixed final subinterval is strictly positive.

Finally, in $\mathcal R$, replacing $P_1$ by $e$ decreases the expression. The resulting coefficient of $e$ is $-C_1(H^2+H+W)+W(H-W)<0$. Substitution of $1+H$ and then $C_1=a_1W/H$ gives exactly the printed lower bound. Its last bracket is larger than $(W-H)(H+1)>0$ because $a_1>1$. Thus $g'>0$ independently of the finite certificate.

For a possible rigidity proof, $r=k$ corresponds to $U=0$ and $|\nabla U|>0$, which is negligible by Sobolev locality. For $|\nabla U|=0$ the proof uses the separate plateau inequality. For the other points strictness is pointwise and suffices when a nonnegative integral vanishes. A proof requiring a uniform lower bound on $1-g^2$ up to the outer endpoint would fail.

## 2. Overlap, enclosures and replay

The release uses $k>n/2$ and the simple trial $r^{80}(1-r)$ to bound the first Bessel zero from above. Reintegrating gives the quoted factor
\[
 \frac{(2l+2)(2l+3)}{(2l-1)2l}\left(1+\frac{l^2-1/4}{a^2}\right),\qquad a=n/2,\quad l=80 .
\]
Its maximum for $a\ge750$ is $1112767911/1060000000$. The text's next larger rational is $2781921/2650000$, larger by $489/1060000000$. This remains strictly below $(40/39)^2$. Hence $1.95<\alpha<2$ and $b<1/750<0.00137$ throughout the large-dimensional range. The interior requirement $k/n<0.52$ follows from $1/1.95<0.52$. Both certificates cover $t=(k^2-r^2)/(2k)=2$.

I copied the three requested release programs into a scratch directory, compared the SHA-256 digests of each copy with its original, and ran Python 3.13.9 with python-flint 0.9.0. The successful commands used Python's safe-path flag and disabled bytecode output. Fully isolated Python mode hid the installed user-site package, so the scripts ran in a separate directory with the installed package visible. No source or log from the release was modified.

    python -P -B finite.py 1500
    python -P -B c2.py
    python -P -B far.py

All exited successfully. The finite test used $N=1197$ with 3631 bits and reported a maximum error ratio below $2^{-1392}$. The boundary polynomial lower bound was $0.17874334496259027638056434\pm9.25\cdot10^{-27}$. The three analytic errors together cost less than $3\cdot10^{-8}$ under the printed estimates. The interior test verified the constant term and found 23360, 24192, 24192 and 24192 positive terms with no negative terms. The interior remainder alone need only be nonnegative, since its separate constant term is positive for the actual interior data.


### A direct check at the common point

I used the finite solver only to enclose the root. In 5500-bit Arb arithmetic I reconstructed degree-seven jets about $r_0=\sqrt{k^2-4k}$ from derivatives of the regular Bessel modes with respect to squared radius. More explicitly, for either normalized mode one sums
\[
 \frac{(k/r_0)^\nu}{2 B_\nu(k)}
 \sum_{j=0}^7 \frac{B_{\nu+j}(r_0)}{j!}
  \left(\frac{\sigma(r^2-r_0^2)}{2r_0}\right)^j
\]
modulo $(r-r_0)^8$, with $\sigma=-1$ for $J$ and $+1$ for $I$. Their difference in the order $I-J$ gives $u$, and their sum gives $\Delta u$. This bypasses the coefficient recurrences in the three sign programs.

These jets use the normalization $\Delta u(k)=1$. The finite program rescales the modes to $Q(k)=2$. The two ratios below involving starred finite expressions are homogeneous of degree zero in the profile and unchanged by this rescaling.

The direct quantities were $A-y+\partial_r\log[(1-sy)/(1-sA)]$ and
\[
 f^2(L''y'-L'y'')=(V'-2(A-y)V)y'-Vy''.
\]
The former agreed with the finite expression for $g'/g$. For the latter I tested three other expressions in their respective local notations,
\[
 \frac{2rK_*}{V_* Z_* W_*}Vy',\qquad
 \frac{K_0}{G^{5/2} Z_0^3 P^2},\qquad
 \frac{\mathcal K}{r^5 Z_*^3}.
\]
All four comparison ratios enclosed one with radius below $10^{-180}$. This point check detects sign or normalization mismatches. The domain-wide sign arguments still require the analytic bounds and the complete certificates.

| Quantity at $n=1500$ and boundary variable $t=2$ | Approximate value |
|---|---:|
| $k$ | 766.676645569710 |
| $r_0$ | 764.674030080625 |
| $\alpha$ | 1.95649627345 |
| $b$ | 0.001304330849 |
| finite $z=4/k$ | 0.005217323396 |
| $g'/g$ | 0.040557133987 |
| $y'$ | 0.271373221044 |
| $f^2(L''y'-L'y'')$ | 0.009234796764 |
| boundary $K_0/t^3$ | 2084722.619049 |

The interior coordinates $(x,y_1,z,u_1,v,\tau)$ at the same point are approximately $(0.706294,0.302831,0.0163824,1/1500,0.0724362,0.299206)$. They lie in the fourth box with $x\in[0.69,0.73]$ and successive upper bounds $0.35,0.32,1/1500,0.11,1$. The coordinate $u_1$ sits at its included upper endpoint.

## 3. Polarization and the boundary

For compactly supported smooth real $U$, the transformed function $F$ is nonnegative, Lipschitz and supported in a fixed closed centered ball. A polarization toward a half-space containing the origin in its interior sends the larger value to the strictly nearer member of each pair off the plane. If that member lies outside the ball, both original values vanish. If the farther member alone lies outside, its new minimum vanishes. This preserves the ball bound, with no requirement that the polarized support remain in the initial domain.

The Lipschitz constant cannot grow on either side, since reflection is an isometry and the maximum and minimum preserve a common Lipschitz constant. For points on opposite sides split the segment at the plane, where the two definitions agree. The hyperplane is a null set also when $n=1$. Ties of the two functions away from the plane may have positive measure. Sobolev locality on the set of ties gives equal gradients there in reflected coordinates, so the integral identities remain valid.

Each fixed polarization contracts the sup norm of differences. Thus the compact uniform closure of finite iterates is stable under polarization. Testing continuous functions of the values on the common ball preserves their distribution, including a possible atom at zero. Any strict inversion between different radii makes the weighted integral strictly increase on polarizing in the perpendicular bisector, since strictness persists on a neighborhood. Continuity gives equality along each sphere by taking limits from unequal radii, including the two points in dimension one.

The supporting-plane argument passes to the limit because the derivative in the gradient variable is continuous up to $a=0$, with value $2\xi$ there and norm bounded by $2|\xi|$. For a fixed limiting gradient this gives strong $L^2$ convergence of the coefficient against weak $L^2$ convergence of the moving gradient. At equality of the support volume with the volume of the ball, continuity and monotonicity still force the rearrangement to vanish on and outside the sphere. Dilation to a smaller ball followed by mollification gives the required $H_0^1$ approximation. The inner flux is $O(r^n)$ since $L=O(r)$. The singular outer coefficient is used only on compactly supported tests, followed by strong continuity of the energy. No unproved trace of the singular flux at $k$ is needed.

### Consequence for equality arguments

The polarization proof alone provides energy decrease under rearrangement. Every finite polarization preserves energy exactly, so no inference of a unique center follows merely from equality in this step. For a minimizer on a rough or unbounded domain one can instead use $H_0^2$ approximation by compactly supported smooth tests. Their total deficits bound the integrals of the nonnegative local remainders from above. Pass to an almost everywhere convergent subsequence of values, gradients and Hessians, then use Fatou on $\{U\ne0,\ |\nabla U|>0\}$ where all coefficients are continuous. Zero deficit forces zero local remainder there, with pointwise strictness of the multiplier sufficient. The set where the gradient vanishes requires a separate argument. This check concerns the v1 inequality and its strict multiplier input, and makes no claim of a full verification of the new global classification.
