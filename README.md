# Explicit positive density for Collatz convergence

For every integer N ≥ 1, at least ⌊N / 2^2^2^72⌋ odd positive integers n < N reach 1 within ⌊10.46 log n⌋ Collatz steps (and within ⌊3.4881 log n⌋ Syracuse steps).

Kenny Lau proved the original explicit bound with exponent 163. Axiom Math formalized it in Lean. The exponent 72 uses a paper proof and a finite computation.

## A local bound in Lean

The [new proof](https://github.com/anotb/collatz-density-local/tree/14ccd3c647765f466add8bc22948a60ce4a3c3f9) puts the starts in a specific interval. For every natural number $N$, at least

$\left\lfloor N/2^{2^e}\right\rfloor,\qquad e=139\cdot10^{24},$

odd integers $N/5<n<N$ reach 1 within both $\lfloor10.42818\ln n\rfloor$ ordinary steps and $\lfloor3.47606\ln n\rfloor$ Syracuse steps. The earlier Lean count allowed any start below $N$ and used $e=2^{87}$. The new exponent lies strictly between $2^{86}$ and $2^{87}$. The proof uses no GPU data.

[Theorem](https://github.com/anotb/collatz-density-local/blob/14ccd3c647765f466add8bc22948a60ce4a3c3f9/Solution.lean) · [Lean source and build instructions](https://github.com/anotb/collatz-density-local/tree/14ccd3c647765f466add8bc22948a60ce4a3c3f9) · [Palomar preflight](https://github.com/anotb/collatz-density-local/actions/runs/48874903275)

A [separate Lean module](https://github.com/anotb/collatz-density-local/blob/14ccd3c647765f466add8bc22948a60ce4a3c3f9/Level/Advance/Gpu.lean) checks all 137 intervals in the final level-26 calculation. The GPU sweep and the convolution estimates that supply its inputs remain external.

## The first paper

For a plain-language account of how the exponent came down, see [the Collatz note in Discovery Notes](https://github.com/anotb/discovery-notes/blob/main/mathematics-and-sat/collatz-density.md).

![Explicit Collatz density bounds: 163 (Lau), 156, 116 and 87 in Lean 4, 72 by paper proof and GPU certificate](figures/bounds.png)

**Paper:** [collatz-density.pdf](collatz-density.pdf) · [LaTeX source](main.tex)
*An improved explicit positive-density theorem for the Collatz problem*, Rahil Banthia, December 2026.

## Results

| K in 1/2^2^2^K | What it adds | Verified by |
|---|---|---|
| 163 | Lau's theorem: 3-adic density chain with conductor q ≈ 2^162.11 and a one-step seed | Lean 4 (Axiom Math) |
| **156** | a multi-step backward seed, built by Fourier covering modulo powers of 3 and 145 levels of iterated 3-adic van der Corput differencing; Lau's conductor | Lean 4, [collatz-density-156](https://github.com/anotb/collatz-density-156/tree/bd126fa5636426b91b5911eaa1ba5340e9cc7d7f) · [Palomar](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-11-000024&version=1) |
| **116** | the chain run on binary words in blocks of fixed length (fixed binary time), which lowers the conductor to q ≈ 2^121.58 | Lean 4, [collatz-density-116](https://github.com/anotb/collatz-density-116/tree/501d4ec4adde02e97df3195695ce84460321a9c8) · [Palomar](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-11-000043&version=1) |
| 94 | the hybrid profile: Lau's triangle geometry, reward collection stopped thirteen pair steps early, and the base case of the Fourier induction closed by exact computation through level 26; q ≈ 2^98.37 | paper proof + [GPU certificate](https://github.com/anotb/collatz-hybrid-certificate) |
| **87** | explicit window estimates from the classical Vinogradov mean-value method, on the fixed-binary-time chain | Lean 4, [collatz-density-87](https://github.com/anotb/collatz-density-87/tree/b4f13fb5773eef57d9d4f98de1f6d2850a8ec2ce) · [verified build](https://github.com/anotb/collatz-density-87/actions/runs/48803514182) (Palomar review in progress) |
| **72** | the same Vinogradov windows on the hybrid profile | paper proof + [GPU certificate](https://github.com/anotb/collatz-hybrid-certificate) |

The 116 and 156 packages also prove 90 and 118 under Korobov's 1972 exponential-sum estimate, stated as an explicit hypothesis. The unconditional bounds above don't use it.

## How the exponent comes down

Lau's chain pushes a 3-adic density backward along Syracuse trajectories. It needs a *seed*: an odd number in a prescribed residue class modulo 3^q that reaches 1. Three things set the tower exponent: the conductor q, the height of the seed, and the length of the exponential-sum windows the seed construction needs. Each step above shrinks one of them.

- **Seed height (156).** Lau's one-step seed has height about 3^q. A multi-step backward seed reaches every residue class much lower down, once every window sum of e(a·2^x/3^t) of a given length is small. Iterated 3-adic van der Corput differencing proves that with windows of length about q^θ for some θ < 1.
- **Conductor (116, 94).** Running the chain on fixed-length binary blocks makes its histogram depend only on the odd-step count, so q drops from 2^162.1 to 2^121.6. The hybrid profile, closed by an exact level-26 Fourier computation, takes it to 2^98.37.
- **Window length (87, 72).** An explicit, fully worked version of the classical Vinogradov mean-value method (Linnik–Karatsuba lifting, Korobov's double-sum inequality and Bertrand's postulate) bounds the windows at a much shorter length than van der Corput differencing does. Section 9 of the paper gives the proof, and the 87 package formalizes it in Lean.

## Repository map

```
collatz-density.pdf, main.tex   the paper
anc/                            scripts that certify every numerical claim, with captured outputs
  verify_korfree.py             explicit Vinogradov windows for K = 87 and 72 (standard library only)
  verify.py, verify_k90.py      fixed-binary-time rows (K = 116; optional conditional K = 90)
  hybrid/                       hybrid chain, seed and base certificate (K = 94 and 72)
  levers/                       CUDA source for the exact Fourier tables
lean/                           Lean 4 packages (git submodules pinned to exact commits)
  collatz-density-local/        local count with e = 139 × 10^24
  collatz-density-87/           1/2^2^2^87
  collatz-density-116/          1/2^2^2^116
  collatz-density-156/          1/2^2^2^156
figures/                        the figure above and the script that draws it
```

The level-26 Fourier tables (about 261 MB) live in [collatz-hybrid-certificate](https://github.com/anotb/collatz-hybrid-certificate) (release v1.0) with replay instructions.

## Verify

Clone with the Lean packages:

```sh
git clone --recursive https://github.com/anotb/collatz-density.git
```

**Numbers in the paper.** Run from the repository root. `verify_k90.py` and `verify_korfree.py` need only the Python standard library. The others need mpmath, and the base-certificate replay also needs Python 3.11+ and NumPy.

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
cd lean/collatz-density-87
lake exe cache get
lake build Challenge Solution
```

Each package's README describes its statement, its proof layout and an optional `lake comparator` check (Linux only).

## Open directions

- **A Lean proof of 72.** This needs the level-26 base certificate checked inside Lean.
- **Removing a level of the tower.** The triple exponential comes from three nested levels: density, seed height and window length. Collapsing one of them would need a covering estimate that is currently open.

## Related work and credits

- Kenny Lau, *Explicit positive lower density for the Collatz conjecture* (2026), and Axiom Math's [Lean formalization](https://github.com/AxiomMath/CollatzPositiveDensity) of it. Every Lean package here builds on that formalization.
- The hybrid descent follows Lech Mazur and Lau.
- Cinna Davis's [public notes](https://github.com/1337isnot1337/collatz): the multi-step backward seed is taken from Section 7, and his small-height Fourier tables prompted closing Lau's base case by exact computation. Davis is also hill-climbing K in parallel along a somewhat different route, and his notes report smaller exponents.

## Citation

See [CITATION.cff](CITATION.cff), or:

```
R. Banthia, An improved explicit positive-density theorem for the Collatz problem, 2026.
https://github.com/anotb/collatz-density
```

## AI declaration

Rahil Banthia directed the investigation. Anthropic's Claude (via Claude Code), OpenAI's GPT (via Codex) and Google's Gemini (via Antigravity) were used to propose and develop the proofs, compute and certify the constants, search the literature, referee the arguments, draft and revise the manuscript, and write and check the Lean formalization.

## License

The paper (`main.tex`, `collatz-density.pdf`) and the figure are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts under `anc/` and `figures/` are licensed under [Apache-2.0](LICENSE). Each Lean package carries its own license.
