# Verification record (14 December 2026)

## Version 2

The new result is [Theorem 2](../rigidity.tex) in Section 6 of the [paper](../rayleigh.pdf). Its proof uses the nonnegative local remainder from Section 2, the comparison in Section 3 and strict positivity of 1 − g² on the open radial interval from Sections 4 and 5. No new numerical hypothesis or change to the sign certificates is needed.

* [Internal AI review of the equality proof](rigidity.md) covers attainment for unbounded sets of finite volume, localization, the center identity, the first eigenspace and exact cutoffs for arbitrary relatively closed holes. The review identified no substantive gap. The recorded draft hash predates a few explanatory additions.
* [Strictness and overlap](overlap.md) records the dimension-1500 and high-dimensional replays, bounds on the parameter rectangle, and the treatment of the boundary in polarization. The local loss proof in the manuscript keeps the test functions fixed on the patch.
* To repeat the supplementary checks from the repository root, run `python audit/overlap.py`, `python audit/barriers.py` and `python audit/logs.py` with assertions enabled. The first uses python-flint 0.9.0, the second uses SymPy 1.14.0. The printed decimal values in [the overlap log](../logs/overlap.txt) are rounded for display. The four interval comparisons use 5500-bit working precision.

These version 2 checks used GPT sessions within the same project. The two Claude reports below concern version 1 only. There has been no human expert review or proof-assistant verification of the addition.

## Version 1

**Author-side checks.** GPT-6.3 sessions not involved in the writing reviewed the argument and reran the computations; their reports are in [../review/](../review/).

**Independent review 1: analytic argument (Claude Opus 5.5).** Verdict: closed, no gap. The reviewer rederived symbolically (sympy, exact rational substitution) the ball profile and its cross-product equation, the differential system for the reconstructed energy, the local square identity including the absorption of the −U² term, the plateau margin −1 − κ²H(0) = n/v² > 0 (which is why the six-dimensional centre obstruction of the earlier same-domain comparisons does not apply), the gradient-section identities, the endpoint expansions at r → 0 and r → k, and the identities linking each certificate (finite, boundary, far-field) to the profile signs the proof needs. It checked that the weaker curvature condition (0 < L′ ≤ y′, |g| ≤ 1) suffices for both the local upper support and the rearrangement, with no hidden use of monotonicity of L/y; that polarization preserves the energy and the volume constraint enters only through F* ∈ H¹₀(B_k); and that sign changes, critical sets, unbounded and disconnected Ω are covered. All constants for n ≥ 1500 are explicit. Numerical spot checks at 40–50 digits (n = 1, 2, 3, 4, 6, 7, 50, 1500) satisfied every sign condition. Minor suggestions only: heavy local reuse of letters across sections, and three one-line justifications to add.

**Independent review 2: computer-assisted part (Claude Opus 5.5).** Verdict: rigorous and complete. The reviewer mapped every inequality the analysis needs to the program that certifies it, checked that all rigorous steps use Arb balls or exact rationals, verified tail bounds, root isolation and the error budgets, and confirmed that dimensions 1–1500 and the two large-dimension certificates cover every n and every radius including both endpoints. All SHA-256 sums matched; `finite.py 1 1500` (≈300 s), `c2.py`, `c2audit.py`, `far.py` and all audit scripts reproduced the recorded logs line by line. An independent 60-digit mpmath implementation sharing no code with the authors agreed with the certified enclosures to better than 10⁻⁴² at n = 1, 2, 3, 6, 7, 20, 100, 1500 and confirmed the sign conditions at n = 1501 and 5000. The low-order boundary coefficients of the c2 certificate vanish as an exact symbolic identity (checked in `checks/c2audit.py`). Minor: `c2audit.py` uses bare `assert`, so it must not be run with `python -O`; the tightest margins are in dimensions 1 and 2 (ratio 0.32 against the required 0.5).

**Literature search (14 December 2026).** arXiv math.SP/AP/FA/DG listings through 11 December, citations of the two 2026 papers where accessible, AI-mathematics platforms and GitHub: no earlier or concurrent claim for any n ≥ 6. Some citation databases were rate-limited.

**Not done.** No peer review, no review by a human specialist, no formal proof-assistant verification.
