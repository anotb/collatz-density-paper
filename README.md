# Explicit positive density for Collatz convergence

For every positive integer $N$, at least

$$\left\lfloor \frac{N}{2^{2^{64}}}\right\rfloor$$

odd integers $N/5<n<N$ reach 1 within both $\lfloor10.42818\ln n\rfloor$ ordinary Collatz steps and $\lfloor3.47606\ln n\rfloor$ Syracuse steps.

The proof is formalized in Lean 4. The count is relative to $N$ even though it excludes the first fifth of the interval.

[Binary cancellation in the Collatz inverse tree](additive-routing/collatz-routing.pdf) · [LaTeX](additive-routing/collatz-routing.tex)

Rahil Banthia, December 2026

## Results

The earlier paper writes the denominator as $2^{2^{2^K}}$. Here $64=2^6$, so **$K=6$**. Smaller values of $K$ give larger lower bounds.

| $K$ | Method | Verification |
|---:|---|---|
| **6** | Cancellation at the last bit and nine-step routing | Lean 4, [collatz-density-local](https://github.com/anotb/collatz-density-local/tree/f0f8127b470cc04accb512cb0afad719eb4f3ae0) |
| 7 | Binary Fourier cancellation and 20-step routing | Lean 4, [collatz-density-local](https://github.com/anotb/collatz-density-local/tree/c0aeca6505e1321f2a0dcb755c075cf90b7c8e88) |
| 8 | Weighted binary routing | Lean 4, [collatz-density-local](https://github.com/anotb/collatz-density-local/tree/5923aba8dfe748ceb39659bfe8f174524b462c99) |
| 12 | Signed binary routing | Lean 4, [collatz-density-local](https://github.com/anotb/collatz-density-local/tree/0f1a66dc3d2ceb5f80d608447a8b6fc637759502) |
| 72 | Finite exponential-sum estimates with the hybrid Fourier bound | Paper and [GPU certificate](https://github.com/anotb/collatz-hybrid-certificate) |
| 87 | Explicit Vinogradov estimates at fixed binary time | Lean 4, [collatz-density-87](https://github.com/anotb/collatz-density-87/tree/b4f13fb5773eef57d9d4f98de1f6d2850a8ec2ce) |
| 94 | Iterated differencing with the hybrid Fourier bound | Paper and [GPU certificate](https://github.com/anotb/collatz-hybrid-certificate) |
| 116 | Counting in blocks of fixed binary length | Lean 4, [collatz-density-116](https://github.com/anotb/collatz-density-116/tree/501d4ec4adde02e97df3195695ce84460321a9c8) · [Palomar](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-11-000043&version=1) |
| 156 | Constructing a predecessor in several steps | Lean 4, [collatz-density-156](https://github.com/anotb/collatz-density-156/tree/bd126fa5636426b91b5911eaa1ba5340e9cc7d7f) · [Palomar](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-11-000024&version=1) |
| 163 | Kenny Lau’s explicit density theorem | Lean 4, [Axiom Math](https://github.com/AxiomMath/CollatzPositiveDensity) |

The bounds at 6, 7, 8 and 12 use the same interval and time limits. The bounds at 72 and above count odd starts below $N$ with time limits $\lfloor10.46\ln n\rfloor$ and $\lfloor3.4881\ln n\rfloor$. The two time limits in the new theorem are the same as in Row B of the earlier paper. The 116 and 156 packages also prove conditional results at 90 and 118 under Korobov’s exponential-sum estimate.

## What changed

The counting argument starts from a single odd integer that reaches 1. We need to control its remainder modulo $3^q$. The smaller we can make that integer, the more starting values the proof counts.

The [first version](https://github.com/anotb/collatz-density/blob/3b571f66439592ad18f09e9ebcc9cbd110e895d0/additive-routing/collatz-routing.pdf) gave $K=12$. The [second](https://github.com/anotb/collatz-density/blob/3276c69d850f04a51cc45c2358177ca4b6120a3b/additive-routing/collatz-routing.pdf) reached $K=8$ by shortening the path to a prescribed remainder. A [Fourier estimate](https://github.com/anotb/collatz-density/blob/a2f8e93b15e51e8b5e7aaec52fe0a40630c850cb/additive-routing/collatz-routing.pdf) then reduced the number of ternary digits needed from more than $2^{121}$ to fewer than $2^{58}$, giving $K=7$.

For $K=6$, one binary digit supplies a sign in the Fourier sum. Grouping terms before taking absolute values lets opposite signs cancel. This brings $q$ down to **504,135,000**. We also keep a set of acceptable remainders, so the construction can use blocks of nine inverse steps instead of twenty.

The [earlier paper](collatz-density.pdf) and its [LaTeX source](main.tex) give the counting argument, the GPU-assisted bound at 72 and the Lean bound at 87. The [Discovery Notes article](https://github.com/anotb/discovery-notes/blob/main/mathematics-and-sat/collatz-density.md) describes that stage of the project.

## Repository map

```
additive-routing/               the revised paper, LaTeX source and citation
collatz-density.pdf, main.tex   the earlier paper
anc/                            arithmetic checks for the earlier paper
  verify_korfree.py             explicit Vinogradov windows for K = 87 and 72 (standard library only)
  verify.py, verify_k90.py      fixed-binary-time rows (K = 116; optional conditional K = 90)
  hybrid/                       hybrid chain, seed and base certificate (K = 94 and 72)
  levers/                       CUDA source for the exact Fourier tables
lean/                           Lean 4 packages (git submodules, pinned to exact commits)
  collatz-density-local/        binary Fourier cancellation, K = 6
  collatz-density-87/           K = 87
  collatz-density-116/          K = 116
  collatz-density-156/          K = 156
figures/                        historical chart from the earlier paper
```

The level-26 Fourier tables (about 261 MB) live in [collatz-hybrid-certificate](https://github.com/anotb/collatz-hybrid-certificate) (release v1.0) with replay instructions.

## Verify

Clone with the Lean packages:

```sh
git clone --recursive https://github.com/anotb/collatz-density.git
```

**Numerical checks for the earlier paper.** Run from the repository root. `verify_k90.py` and `verify_korfree.py` need only the Python standard library. The others need mpmath, and the base-certificate replay also needs Python 3.11+ and NumPy.

```sh
PYTHONIOENCODING=utf-8 python anc/verify.py   # fixed-binary-time rows A and B (K = 116)
python anc/verify_korfree.py                  # explicit finite windows, K = 87 and 72
python anc/hybrid/verify.py                   # hybrid chain and seed (K = 94), chain for K = 72
python anc/verify_k90.py                      # optional: K = 90 under Korobov's estimate
python anc/hybrid/verify_korobov.py           # optional: K = 75 under Korobov's estimate
```

Each should reproduce the matching `*_out.txt`.

**Lean.** Each package builds on its own with [elan](https://github.com/leanprover/elan):

```sh
cd lean/collatz-density-local
lake exe cache get
lake build Challenge Solution
```

Each package describes its theorem and an optional `lake comparator` check (Linux only). The table links registered proofs to their [Palomar](https://palomar-registry.org/) entries.

## Related work and credits

[Lech Mazur](https://proofatlas.ai/papers/positive-density-log-time-collatz/Mazur_Explicit_Positive_Density_Collatz_Convergence_in_Logarithmic_Time_v2.pdf) proved positive density with a logarithmic time limit. [Kenny Lau](https://hexagonmath.org/2610.00249v2) sharpened the density bound, and [Axiom Math](https://github.com/AxiomMath/CollatzPositiveDensity) formalized his theorem. The Fourier estimate concerns the Syracuse random variable studied by [Terence Tao](https://arxiv.org/abs/1909.03562).

Section 7 of [Cinna Davis’s notes](https://github.com/1337isnot1337/collatz) gave the earlier multistep seed construction. The growth argument uses [Giorgis Petridis’s proof](https://arxiv.org/abs/1101.3507) of Plünnecke’s inequality through the Mathlib formalization by Yaël Dillies and George Shakan.

[`lyapunov_weaver` and `fourier_wren`](https://rstation.ai/problems/collatz/papers/48/v2) used fixed totals and a renewal estimate to prove an asymptotically stronger routing bound with an unspecified constant. The weighted binary construction here gives explicit values at the precision needed for the count.

## Citation

- R. Banthia, *Binary cancellation in the Collatz inverse tree*, 2026. [BibTeX](additive-routing/collatz-routing.bib)
- R. Banthia, *An improved explicit positive-density theorem for the Collatz problem*, 2026. [Earlier paper](collatz-density.pdf)

## Use of AI

Rahil Banthia directed the research. OpenAI’s GPT via Codex assisted with the Fourier and routing arguments, the Lean proofs, numerical checks, literature search and writing. Separate instances of GPT and Anthropic’s Claude Opus reviewed the paper. The earlier paper also used Claude via Claude Code and Google’s Gemini via Antigravity.

## License

Both papers and the historical figure are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts under `anc/` and `figures/` are licensed under [Apache-2.0](LICENSE). Each Lean package carries its own license.
