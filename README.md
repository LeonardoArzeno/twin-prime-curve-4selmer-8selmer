# Explicit 4-Selmer and 8-Selmer Descent on the Twin-Prime Elliptic Curve y^2 = x(x - 2)(x - p): Barrucand?Cohn Reciprocity, Non-Trivial Sha[2^?], and Certificates up to 200,897-Digit Conductors

**Author:** Leonardo Arzeno ([ORCID 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Date:** December 26, 2026 (`v1.1.0`)  
**MSC 2020:** `Primary 11G05; Secondary 11G40, 11R11, 11Y50`  
**Repository:** https://github.com/LeonardoArzeno/twin-prime-curve-4selmer-8selmer  
**Zenodo DOI:** [10.5281/zenodo.25649329](https://doi.org/10.5281/zenodo.25649329) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25649329.svg)](https://doi.org/10.5281/zenodo.25649329)

## Overview

Resolves the p = 1 (mod 8) open boundary of the Beers?Joshi conjecture and Section 4 of Chen (arXiv:2610.09370) for the twin-prime elliptic curve E_p : y^2 = x(x - 2)(x - p) of conductor N(E_p) = 32pq (q = p - 2). Proves unconditionally that the 4-Selmer Cassels?Tate pairing equals (-4/p)_8 = +1 iff p = x^2 + 32y^2 iff 8 | h(-4p) (Barrucand?Cohn), certifying rank 0 and Sha[2^inf] = (Z/2Z)^2 (a = 1) whenever p != x^2 + 32y^2 and explaining Joshi's counterexample E_73 in one line. For p = x^2 + 32y^2, descends to 8-Selmer via the 2-isogenous curve E'_p : Y^2 = X(X^2 + 2(p+2)X + q^2), proves local solubility of the explicit 2-coverings D_1 and D_2 (including a universal conic-free binary quartic g_2(u, v)), and derives closed-form Sel_2(E'_p) generators over K = Q(sqrt(2p)) that decouple Fisher's binary-quartic pairing (Res. Number Theory 8 (2022), art. 74) into two independent O(p) diagonal Legendre conics without computing Cl(K) or assuming GRH. Proves rank 0 unconditionally on 125/165 (75.76%) twin primes p = 1 (mod 8) <= 50,000 (raising resolved curves across all 704 twins <= 50,000 from 76.56% to 94.32%, matching 27/27 L-function ground-truth orders and surviving all 14/14 rank-2 pairs of Joshi Table 5.2.2), extends censuses to 700,000 (8-Selmer), 300 pairs above 10^8 (168/300 = 56.00%), and 10^7 (4-Selmer), and certifies unconditional rank 0 up to 50-digit conductors (8-Selmer, p > 10^24, 1.8?5.0s) and 200,897-digit conductors (4-Selmer, T5K #7 twin prime 15898321815*2^333645 + 1, alongside T5K #8 at 200,710 digits), while determining the exact 4-Selmer rank of T5K #1, #2, and #3. Also proves a strong-BSD 2-adic twin-prime characterization on squarefree pairs (n, n+2) with n = 5 (mod 8).

## Scope and Dependencies

Companion to Artigo 7 (doi:10.5281/zenodo.25648943), building on Qiu?Zhang (Sci. China Ser. A 45 (2002)), Bastien (1915), Barrucand?Cohn (1969), Hatley (arXiv:0909.1614), Fisher (Res. Number Theory 8 (2022), art. 74), Joshi (arXiv:2508.12340), and Chen (arXiv:2610.09370). Standalone script scripts/verify_beers_joshi_chen_8selmer.py reproduces all default <= 50,000 checks (including 83/83 Prop. 3.2 decoupled O(p) vs Fisher and local solubility Jacobi checks), with optional flags --records, --censuses, and --giants --pfgw PATH.

## Repository Contents & MD5 Checksums (`v1.1.0`)

| File | Size (bytes) | MD5 |
|---|---:|---|
| `paper/Artigo8_Twin_Prime_Curve_4Selmer_8Selmer_Beers_Joshi_Chen.pdf` | 613,289 | `CFCF58410CEA8A10BC2C570D56EBBA0C` |
| `paper/Artigo8_Twin_Prime_Curve_4Selmer_8Selmer_Beers_Joshi_Chen.tex` | 60,071 | `AF9E240DE120EAB025BEFE95E9FB7709` |
| `scripts/verify_beers_joshi_chen_8selmer.py` | 31,020 | `FE0F75BB17EC519E9715B79989C33FA4` |

## Reproducing Verification & PDF

```bash
python scripts/verify_beers_joshi_chen_8selmer.py
python scripts/verify_beers_joshi_chen_8selmer.py --records
python scripts/verify_beers_joshi_chen_8selmer.py --censuses
python scripts/verify_beers_joshi_chen_8selmer.py --giants --pfgw path/to/pfgw64.exe
pdflatex -interaction=nonstopmode paper/Artigo8_Twin_Prime_Curve_4Selmer_8Selmer_Beers_Joshi_Chen.tex
pdflatex -interaction=nonstopmode paper/Artigo8_Twin_Prime_Curve_4Selmer_8Selmer_Beers_Joshi_Chen.tex
```

## Changelog (`v1.1.0`)

- Completed local solubility proofs of $\mathcal{D}_1$ and $\mathcal{D}_2$ at $\mathbb{R}$ and $\mathbb{Q}_q$ via explicit Jacobi reciprocity identities.
- Fixed Lemma 3.1 cohomological surjectivity diagram via $M = \{P \in E_p[4] : 2P \in \ker\phi\}$.
- Fixed Proposition 3.2 embedding ($\theta = -(p+2) - 2\sqrt{2p}$), removed $\tilde{y} = (-1)^y y$, proved $(q, \alpha_1^-) \in \mathrm{Sel}_2(E'_p/\mathbb{Q})$, fixed $-W_1 = (p - 8y) + (4y - 1)(a + b) > 0$, and moved $D_4$/$M$ experiments to Remark 3.3.
- Updated T5K rankings (adding T5K #7 at $200{,}897$-digit conductor and T5K #3 at $289{,}308$-digit conductor; relabeling T5K #8), corrected $704$-pair counts ($76.56\% \to 94.32\%$), expanded $p > 10^8$ sample to $300$ pairs ($168/300 = 56.00\%$), corrected Remark 1.2 ($y^2 = x^3 - p^2 x$, Bastien 1915) and Proposition 1.6 squarefreeness hypothesis, added PARI/GP `ellrank` comparison, and corrected bibliographic entries.
- Extended `scripts/verify_beers_joshi_chen_8selmer.py` with Proposition 3.2 decoupled $O(p)$ solver and `--records`, `--censuses`, and `--giants` CLI modes.

## License

Preprint and accompanying documentation are released under **CC BY 4.0**; verification scripts are released under **MIT**.
