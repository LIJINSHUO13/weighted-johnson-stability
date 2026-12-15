# Sharp quadratic stability for product-weighted Johnson graphs

Jinshuo Li · Discussion draft · 15 December 2026

[Read the paper](weighted-johnson.pdf) · [LaTeX source](weighted-johnson.tex) · [Original question](https://mathoverflow.net/q/501495)

[中文讲解报告](Johnson-Guide-ZH.pdf) · [English presentation guide](Johnson-Guide-EN.pdf)

## Disclaimer · AI for Mathematics

I undertook this project to explore how well AI can assist with mathematical research. I used OpenAI’s ChatGPT to develop proof arguments, search the literature, draft the manuscript and guides, and write and run numerical checks.

This is a discussion draft. The proofs, numerical results, and claims of originality still need independent verification. Numerical agreement alone cannot establish a theorem. Any errors or omissions are unintentional. I welcome corrections, counterexamples, and references to relevant prior work.

**Contact** — Email Jinshuo Li at [ttpdforever@163.com](mailto:ttpdforever@163.com) for private feedback, or open a [GitHub issue](https://github.com/LIJINSHUO13/weighted-johnson-stability/issues) for public discussion.

## Problem

An exchange of sites $i,j$ has weight $\lambda_i\lambda_j$, with nonnegative weights of unit Euclidean norm. Write $m=\min(k,n-k)$, $M=m(n-m)/n$ and $e=(1,\dots,1)/\sqrt n$.

## Results

Theorem 1 gives the largest constant in the global inequality

$$
M-\lambda_{\max}(L_\lambda)\ge C_*\|\lambda-e\|_2^2.
$$

It suffices to test weights uniform on one, two or $n-1$ sites, excluding full support. All three cases occur. Theorem 5 gives the local coefficient $4M^2/(n-1)$. Theorem 6 computes the optimal real-form constant for each dimension.

The unpenalized value also follows from [Tennie, Vedral and Schilling, Theorem 1](https://doi.org/10.1103/PhysRevB.96.064502). The geometric application uses the conventions of [Broder et al., Propositions 4.3–4.6 and Remark 4.7](https://arxiv.org/abs/2503.06870v3).

## Reproduce

Run `pdflatex weighted-johnson.tex` twice with booktabs and PGFPlots 1.17 or later available. The references and plot coordinates are included in the source.

Run `python examples.py` with Python 3 and NumPy for Tables 1 and 2 and Figure 1. Table 3 is printed by `python verify.py` under Exterior example (N, p, q, overlap, theoretical constant, observed ratio).

Run `python verify.py` with Python 3 and NumPy. It tests 2,148 graph inequalities, 108 local expansions and 540 exterior-action examples. These deterministic checks supplement the proofs.
