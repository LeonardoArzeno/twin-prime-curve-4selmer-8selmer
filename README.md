# Explicit 4-Selmer and 8-Selmer Descent on the Twin-Prime Elliptic Curve y^2 = x(x - 2)(x - p): Barrucand?Cohn Reciprocity, Non-Trivial Sha[2^?], and Certificates up to 200,710-Digit Conductors

**Author:** Leonardo Arzeno ([ORCID 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Date:** December 26, 2026 (`v1.0.0`)  
**MSC 2020:** `Primary 11G05; Secondary 11G40, 11R11, 11Y50`  
**Repository:** https://github.com/LeonardoArzeno/twin-prime-curve-4selmer-8selmer  
**Zenodo DOI:** [10.5281/zenodo.25648969](https://doi.org/10.5281/zenodo.25648969) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25648969.svg)](https://doi.org/10.5281/zenodo.25648969)

## Overview

Resolves the p = 1 (mod 8) open boundary of the Beers?Joshi conjecture and Section 4 of Chen (arXiv:2610.09370) for the twin-prime elliptic curve E_p : y^2 = x(x - 2)(x - p) of conductor N(E_p) = 32pq (q = p - 2). Proves unconditionally that the 4-Selmer Cassels?Tate pairing equals (-4/p)_8 = +1 iff p = x^2 + 32y^2 iff 8 | h(-4p) (Barrucand?Cohn), immediately certifying rank 0 and Sha[2^inf] = (Z/2Z)^2 (a = 1) whenever p != x^2 + 32y^2 and explaining Joshi's counterexample E_73 in one line. For p = x^2 + 32y^2, descends to 8-Selmer via the 2-isogenous curve E'_p : Y^2 = X(X^2 + 2(p+2)X + q^2), constructs explicit Sel_2(E'_p) generators over K = Q(sqrt(2p)) including a universal conic-free binary quartic g_2(u, v), evaluates Fisher's binary-quartic Cassels?Tate pairing (arXiv:2208.14977), and decouples the pairing algebraically into two independent O(p) diagonal Legendre conics. Proves rank 0 unconditionally on 125/165 (75.76%) twin primes p = 1 (mod 8) <= 50,000 (82 with a = 1, 43 with a = 2, matching 27/27 L-function ground-truth orders and surviving all 14/14 rank-2 pairs of Joshi Table 5.2.2), extends censuses to 700,000 (8-Selmer) and 10^7 (4-Selmer), and certifies unconditional rank 0 up to 50-digit conductors (8-Selmer, p > 10^24) and 200,710-digit conductors (4-Selmer, T5K #3 world-record twin prime), while determining the exact 4-Selmer rank of T5K #1 (776,684-digit conductor) and #2. Also proves a converse strong-BSD 2-adic twin-prime characterization on n = 5 (mod 8).

## Scope and Dependencies

Companion to Artigo 7 (github.com/LeonardoArzeno/thick-frey-4selmer-sha-corank1), building on Qiu?Zhang (2001), Barrucand?Cohn (1969), Fisher (arXiv:2208.14977), Joshi (arXiv:2508.12340), and Chen (arXiv:2610.09370). Standalone Python certificate scripts/verify_beers_joshi_chen_8selmer.py reproduces all 165 twin primes p = 1 (mod 8) <= 50,000, 27/27 L-function ground-truth checks, and 14/14 Joshi Table 5.2.2 checks.

## Repository Contents & MD5 Checksums

| File | Size (bytes) | MD5 |
|---|---:|---|
| `paper/Artigo8_Twin_Prime_Curve_4Selmer_8Selmer_Beers_Joshi_Chen.pdf` | 593,537 | `FDB2F238A61E74E610CC5B7F3B833226` |
| `paper/Artigo8_Twin_Prime_Curve_4Selmer_8Selmer_Beers_Joshi_Chen.tex` | 48,349 | `EA94AF999FBE224BF7436751FF55F396` |
| `scripts/verify_beers_joshi_chen_8selmer.py` | 18,050 | `FE8F77DD0EDE79C19B035ABBB7EE055A` |

## Reproducing Verification & PDF

```bash
python scripts/verify_beers_joshi_chen_8selmer.py
pdflatex -interaction=nonstopmode paper/Artigo8_Twin_Prime_Curve_4Selmer_8Selmer_Beers_Joshi_Chen.tex
pdflatex -interaction=nonstopmode paper/Artigo8_Twin_Prime_Curve_4Selmer_8Selmer_Beers_Joshi_Chen.tex
```

## License

Preprint and accompanying documentation are released under **CC BY 4.0**; verification scripts are released under **MIT**.
