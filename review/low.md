# Low-dimensional extension audit

I examined whether the ball model, scalar energy, divergence, polarization, and finite certificate arguments in the manuscript can also cover n = 1, 2, 3. I found no mathematical obstruction. The review concerns the low-dimensional extension of the argument. Statements of ranges, counts and run commands in the manuscript were being updated during the check.

## Ball and endpoints

At n = 1 the order is −1/2, within the product and interlacing range ν > −1. One can also avoid these facts at this order altogether. The functions r^(1/2) J_(−1/2)(r) and r^(1/2) I_(−1/2)(r) are positive constant multiples of cos r and cosh r. The next orders similarly give sin r and sinh r. The cross-product equation reduces to tan k = −tanh k with π/2 < k < π, and the displayed normalization gives u(r) = (cosh r / cosh k − cos r / cos k)/2. This is an even analytic clamped solution on the full interval, including at its center. Its derivative has the required sign by the strict increase of sinh r / sin r, or the order-1/2 product. The formula u''(k) = 1 and the ratio λ = tanh k follow directly. At orders 0 and 1/2 the regular products likewise apply. No use of a spherical integral representation at ν = −1/2 is needed.

The center limit for (Δu)'' is u(0)/n by even regularity in all three cases. The cancellation of the simple poles in A−y at the boundary is independent of m=n−1. At m=0 the ODE L''=2yL' still forces L₁=y₁ in the displayed Laurent expansions. The proof of V>0 using strict positivity of the derivative of r^m p² V is specific to the large-dimensional section and would fail at m=0. It is unused here because finite.py verifies V_* directly.

## Zero tangential dimension and volume argument

At m=0 use the empty tangent vector, the 0-by-0 tangent matrix and trace zero. No displayed local identity divides by m. The relation Lfg=A+b−s b_s/2 follows directly from Z−sY=(1−sA)(A−2C)−sC². In one dimension there is only a radial second derivative for the scalar function of the gradient, with the two sides joined at zero by H'(0)=0. The nodal integration by parts with the regularized sign has the same nonpositive sign for one derivative. The weak derivative locality and uniform Lipschitz arguments apply on the line. A polarization in dimension one is reflection about a point, and ordering smaller absolute values first still forces evenness by continuity. The inner boundary flux at ±ε vanishes because L=O(ε), even without any surface-area decay. Dilation, endpoint cutoff and H² density work on intervals. Neither connectedness nor a positive first mode on an arbitrary comparison domain is needed.

## Finite proof and replay

The Bessel derivatives in finite.tex use orders μ=n/2>0 and the single preceding order μ−1>−1. The recurrence and absolute series bound remain valid. The use of a sign bracket instead of a prescribed index is justified by the subsequent certificate P>0 and positivity of the normalization on the bracket. I checked the product rules against separate direct polynomial differentiation of Z,Y,V,W,N,H,K,G in the low-dimensional run. Every resulting interval coefficient overlapped the corresponding interval from the supplied program. The proof of the independent differentiated tail enclosures still uses the product rules as written in finite.py, not differentiation of a point-dependent remainder function.

Ran python checks/finite.py 1 3 1 from the manuscript directory with python-flint 0.9.0. Script SHA-256 at review was 945CE57E26269C31F9C0C7D5C3A4FDDAE68B3C4A08B6FB7198673D088E5B42F8.

| n | N | bits | k (display only) | rigorous listed bound | outcome |
|---:|---:|---:|---:|---:|---|
| 1 | 72 | 258 | 2.3650203724 | 1/3 | PASS |
| 2 | 73 | 260 | 3.1962206166 | 1/3 | PASS |
| 3 | 74 | 262 | 3.9266023120 | 2^(-208) | PASS |

The largest loss ratio in dimension one is about 0.318030 for H_*, and in dimension two about 0.321083 for K_*. Both are below 1/3 and the required 1/2, but neither satisfies the much smaller bound used in the previous statement covering n≥4. The text and logs should explicitly separate these two low-dimensional cases. This was a code replay with a formula cross-check and an analytical audit, not a formal proof.
