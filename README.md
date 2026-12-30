# Rayleigh's clamped plate conjecture in every dimension

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25223605.svg)](https://doi.org/10.5281/zenodo.25223605)

> [Project difficulty · v2](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md)　 5-low ── **89.2** ── 5-medium　 ·　 Near the 88 boundary · filed under **5-medium**

[Version 3 (PDF)](rayleigh.pdf) · [Zenodo v3](https://doi.org/10.5281/zenodo.25223605) · [Zenodo v2](https://doi.org/10.5281/zenodo.25166087) · [all versions](https://doi.org/10.5281/zenodo.25164963) · [Equality proof](rigidity.tex) · [LaTeX source](rayleigh.tex) · [Verification record](verification/README.md)

> **Priority.** Dai, Sun and Zhang proved the inequality for all n ≥ 6, with equality, in [arXiv:2612.19965](https://arxiv.org/abs/2612.19965) (submitted 12 December 2026). Our proof was found independently and released one day later, before their preprint was public. It is an **independent rediscovery**; we claim no priority for n ≥ 6. The two proofs use closely related nonlinear energies.

**Version 3 · 15 December 2026.** This computer-assisted preprint gives an independent proof of the volume inequality and characterizes all equality cases in every dimension n ≥ 2. It has not undergone peer review or formal verification. Version 3 only adds the priority note and restricts the statement to n ≥ 2; the mathematics is unchanged from version 2.

For every integer n ≥ 2 and open set Ω ⊂ ℝⁿ of positive finite volume, the first clamped plate eigenvalue Γ₁(Ω) = inf ∫|ΔU|²/∫|U|² over nonzero U in H²₀(Ω) is at least its value on the ball of the same volume. We define H²₀ by closure of smooth compactly supported tests with zero extension.

### Equality and uniqueness

**Theorem 2, Section 6.** Equality holds exactly when Ω is an open ball B with a relatively closed set of zero Sobolev (2,2)-capacity removed. Equivalently, Ω is contained in an equal-volume ball B with the same zero-extended H²₀ space. The ball is unique, and its radial profile spans the first eigenspace on Ω.

* For locally Lipschitz domains only balls give equality. In dimensions 2–3 this holds for all open sets.
* In dimensions 4 and higher, deleting a single interior point preserves equality. Zero volume alone does not guarantee removability.

The proof retains the three nonnegative squares from the local comparison on a small region where the eigenfunction and its gradient are nonzero. Their vanishing fixes a center. Analytic continuation and the zero-extension condition recover the ball. This argument uses the strict multiplier bound already established in Sections 4 and 5. All version 1 sign certificates are unchanged.

### Background and review scope

Rayleigh posed the planar question in 1877. The paper discusses earlier work in dimensions 2 and 3 by Nadirashvili and Ashbaugh–Benguria, and in dimensions 4 and 5 by [Suragan](https://arxiv.org/abs/2611.11250) and [Dai–Sun–Zhang](https://arxiv.org/abs/2611.29957). The two latter works already discuss equality in those dimensions. We reprove the cases n ≤ 5 and claim no novelty there. The case n ≥ 6, including equality, was first proved by [Dai–Sun–Zhang](https://arxiv.org/abs/2612.19965); see also their [buckling paper](https://arxiv.org/abs/2612.19973). The method builds on the nonlinear energy of the [buckling paper](https://doi.org/10.5281/zenodo.25163131).

GPT wrote the proof and certificates. Two adversarial Claude reviews covered the [version 1 comparison](verification/README.md#version-1). The equality argument has an [internal GPT review](verification/rigidity.md), a [check of strictness and overlap](verification/overlap.md), and a third independent Claude review (verdict: closed, no gap; see [verification/README.md](verification/README.md#version-2)). There is no human expert review.

## Reproduce the principal checks

Run from this directory with Python 3.13.9 and python-flint 0.9.0 as in the recorded runs. Use normal Python with assertions enabled. Change 12 to a smaller worker count if desired. Passing commands exit with status zero.

```sh
python -m pip install -r requirements.txt
python checks/finite.py 1 1500 12
python checks/c2.py
python checks/c2audit.py
python checks/far.py
pdflatex -no-shell-escape -halt-on-error rayleigh.tex
pdflatex -no-shell-escape -halt-on-error rayleigh.tex
```

| Range | Argument | Expected record |
|---|---|---|
| 1–1500 inclusive (n = 1 is elementary and outside the conjecture) | Section 5, ten analytic signs for the entire radial range | logs/all.txt contains 1500 PASS lines |
| All n ≥ 1500 | Section 4.1–4.2, analytic control of the gradient multiplier and reduction to one sign | Check by reading the proof |
| Outer region, 0 < t ≤ 2 | Section 4.3, interpolation and Taylor bounds | logs/c2.txt gives a lower bound above 0.1787 before approximation errors. logs/c2audit.txt checks the three error budgets, changes of variables and exact cancellations |
| Inner region, t ≥ 2 and r > 0 | Section 4.4, rational coefficients | logs/far.txt gives positive counts 23360, 24192, 24192, 24192 |

Here t = (k²−r²)/(2k). At the center and boundary use the analytic limits in the text. The finite and uniform arguments overlap in dimension 1500. In the finite log the displayed k is rounded for orientation. The loss ratio bounds the sum of absolute values of all coefficients above the leading term whose signs were not certified nonnegative, divided by the leading coefficient. It is neither a probability nor a relative error on the eigenvalue. The logs low.txt and finite.txt are separate earlier runs over 1–3 and 4–1500. No log is used as input by the sign certificates.

## Extra internal audits

These are supplementary checks. For symbolic scripts install sympy==1.14.0. Run the scripts in separate Python processes. 

* [audit/overlap.py](audit/overlap.py) compares four expressions with direct Bessel expansions at n = 1500 and t = 2. See [logs/overlap.txt](logs/overlap.txt). [audit/barriers.py](audit/barriers.py) checks the identities behind strict monotonicity in Section 4.1. These supplementary checks do not replace the uniform sign proofs.
* audit/direct.py brackets k² by bisection for dimensions 1–6 using the defining power series and geometric tail bounds. It constructs the Taylor coefficients directly without the main Bessel evaluations or order recurrence. It shares Arb and the ten sign expressions with the primary program.
* audit/core.py verifies the local square, the differential identities, the fixed trial function and interior bounds. audit/formulas.py checks the ten implemented sign polynomials by symbolic differentiation. audit/gradcheck.py prints the two barrier coefficients and zeros for the stated identities.
* audit/audit-c2.py reconstructs the boundary test via two scalar equations, forward continuants and explicit cosine weights. audit/audit-far.py uses SymPy and a Bernstein expansion over integers. The separate implementations also appear in the review directory.
* audit/logs.py verifies continuity of the dimension list, truncation orders, precision and agreement with the separate earlier runs. Run it on the supplied logs. It does not rerun the proof.
* See the review directory for the internal referee report, the low-dimensional review and additional records. The second-check report includes an earlier bound for the ball radius, since replaced by a shorter trial-function estimate checked in final-referee.md and audit/core.py.

The proof requires checking the reductions and the error estimates as well as the computations. In particular, the equality of the first vanishing coefficients follows analytically. Numerical containment of zero alone would not prove it. The codes use Python, FLINT and Arb as trusted computation tools.

## Difficulty in our project

**[v2 · S15](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md#收藏册怎样读) · 2026-12-30**　**89.2 · 5-medium** · Claude 92.1 · GPT 86.4. Within two points of the 88 boundary.

The rating covers the all-dimensional clamped plate problem, including equality. The earlier classification below describes the collection at the time of release.

The rating estimates the difficulty of the full original problem before a solution. It does not certify the proof or establish priority. Scores on the two scales are not directly comparable.

### Original rating and scale (v1, historical)

In our project this problem is rated **103/120, layer 6-low** (independent estimates: GPT 104, Claude 103). It is the first layer-6 problem we have completed.

**How we score.** The score rates the difficulty of the problem itself, as it stood before it was solved; it is not lowered by later tools (including our own methods) or by how quickly we solved it. It is subjective, with an error of about ±10. One AI model proposes the score and a model from another vendor challenges and adjusts it. The scale runs from 1 to 120 in six layers of 20 points, each split into low, medium and high thirds, with Millennium Prize problems at 120. Effort grows roughly by an order of magnitude per layer. Calibration points: Elizalde's Conjecture 6.2 ≈ 52 and Chen–Lin's Problem 6.2 ≈ 58.

| Layer | Score | Typical effort | Reference examples |
| --- | --- | --- | --- |
| 1 | 1–20 | Textbook exercises | — |
| 2 | 21–40 | Hours to days for a strong competitor | Hard olympiad problems |
| 3 (low / medium / high) | 41–47 / 48–53 / 54–60 | Weeks to months for a strong PhD student or an expert | Problems posed at the end of papers; problem-column and Kourovka-type problems |
| 4 (low / medium / high) | 61–67 / 68–73 / 74–80 | Months to years for experts, or large computations | R(4,5) = 25; nonexistence of a projective plane of order 10 |
| 5 (low / medium / high) | 81–87 / 88–93 / 94–100 | Open for decades; breakthroughs by top teams | Sensitivity conjecture; four colour theorem; bounded prime gaps |
| 6 (low / medium / high) | 101–107 / 108–113 / 114–120 | Central problems open for 50–100+ years up to Millennium level | Mordell conjecture; Fermat's Last Theorem; Poincaré conjecture |
