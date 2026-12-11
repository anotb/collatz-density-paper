# An improved explicit positive-density theorem for the Collatz problem

Rahil Banthia, December 2026. [PDF](collatz-density.pdf) · [LaTeX source](main.tex)

## Main result

For every integer N ≥ 1, at least ⌊N / 2^2^2^72⌋ odd positive integers n < N reach 1 within ⌊10.46 log n⌋ ordinary Collatz steps and ⌊3.4881 log n⌋ Syracuse steps.

This improves, with the same clocks, the exponent 163 in Kenny Lau's theorem (formalized in Lean by Axiom Math). The exponent is governed by the 3-adic conductor q of Lau's density chain and the height of a backward seed modulo 3^q, and the paper reduces both:

1. Running the chain on binary words of the shortcut map in blocks of fixed length rather than renewal length, so the histogram depends only on the odd-step count. With Lau's bootstrap profile this lowers q from about 2^162.1 to 2^121.6.
2. Keeping Lau's triangle geometry, stopping the reward collection thirteen pair steps early, and closing the base case of his Fourier induction by certified computations through level 26. This lowers q to about 2^98.37.
3. Building a multi-step backward seed from 1 in any class modulo 3^q by Fourier covering modulo powers of 3 and iterated 3-adic van der Corput differencing.

With this elementary seed the hybrid chain gives exponent 94. An explicit form of the classical Vinogradov mean-value method, combined with finite Fourier analysis, then lowers the exponents to 72 (hybrid) and 87 (Lau's profile, fixed binary time). This removes the dependence on Korobov's 1972 exponential-sum estimate that the earlier bounds 75 and 90 assumed.

## All results in the paper

| Exponent K in 1/2^2^2^K | Conductor | Assumptions | Status |
|---|---|---|---|
| 72 (Theorem 1.1) | hybrid, q ≈ 2^98.37 | none | written proof; certificate below |
| 87 (Theorem 1.2) | fixed binary time, q ≈ 2^121.58 | none | written proof; certificate below |
| 94 | hybrid | none | written proof (elementary seed); certificate below |
| 116 | fixed binary time, q ≈ 2^121.58 | none | formally verified in Lean 4 ([collatz-density-116](https://github.com/anotb/collatz-density-116)) |
| 156 | Lau's, q ≈ 2^162.11 | none | formally verified in Lean 4 ([collatz-density-156](https://github.com/anotb/collatz-density-156)) |
| 75 | hybrid | Korobov's bound (base-2, p = 3 case) | written proof; superseded by 72 |
| 90 | fixed binary time | Korobov's bound (base-2, p = 3 case) | formally verified in Lean 4, with Korobov's bound as a hypothesis ([collatz-density-116](https://github.com/anotb/collatz-density-116)); superseded on paper by 87 |
| 118 | Lau's | Korobov's bound (base-2, p = 3 case) | formally verified in Lean 4, with Korobov's bound as a hypothesis ([collatz-density-156](https://github.com/anotb/collatz-density-156)) |

## Verification

`anc/` holds the scripts that certify every numerical assertion, with their captured outputs. Section 10 of the paper describes each one. `anc/verify_k90.py` and `anc/verify_korfree.py` use only the Python standard library; the others need mpmath, and the base-certificate replay also needs Python 3.11 or later and NumPy. Run them from the repository root.

```
PYTHONIOENCODING=utf-8 python anc/verify.py       # fixed-binary-time rows A and B (K = 116)
python anc/verify_k90.py                          # Korobov exponent 90
python anc/verify_korfree.py                      # Korobov-free windows, exponents 87 and 72
python anc/hybrid/verify.py                       # hybrid chain and seed (K = 94, and the chain for K = 72)
python anc/hybrid/verify_korobov.py               # Korobov exponent 75
```

Each should reproduce the matching `*_out.txt`. The level-26 block-sum tables used by `anc/hybrid/base_certificate.py` are about 261 MB and live in the companion repository [collatz-hybrid-certificate](https://github.com/anotb/collatz-hybrid-certificate) (release v1.0), with replay instructions there.

To rebuild the PDF: `tectonic -X compile main.tex` (or `pdflatex` twice).

## AI declaration

Rahil Banthia directed the investigation. Anthropic's Claude (via Claude Code), OpenAI's GPT (via Codex) and Google's Gemini (via Antigravity) were used to propose and develop the proofs, compute and certify the constants, search the literature, referee the arguments, draft and revise the manuscript, and write and check the Lean formalization.

## License

The paper (`main.tex`, `collatz-density.pdf`) is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts under `anc/` are licensed under [Apache-2.0](LICENSE).
