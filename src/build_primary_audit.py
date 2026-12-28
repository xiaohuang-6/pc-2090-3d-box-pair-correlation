#!/usr/bin/env python3
"""Build data/primary_sources_audit.json for PC-2090.

Strictly splits references into `checked_by_calculation` vs `manual_reading_only`.
Contains zero hardcoded `verified`/`confirmed` boolean keys.
Refuses python3 -O / -OO (exit code 2).
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

if not __debug__:
    print("ERROR: build_primary_audit.py refuses execution under python -O / -OO.", file=sys.stderr)
    raise SystemExit(2)


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    out = repo / "data" / "primary_sources_audit.json"

    audit = {
        "schema": "pc-primary-sources-audit/1",
        "problem": "PC-2090",
        "title": "Diophantine conditions for Poisson pair correlation in a three-dimensional Dirichlet box",
        "checked_by_calculation": [
            {
                "id": "KMW26-Eq-1.8-1.9",
                "source": "arXiv:2601.03209v2 (Kim, Marklof, Welsh, 2026; to appear in Invent. Math.)",
                "url": "https://arxiv.org/abs/2601.03209",
                "pdf_location": "p. 4, Eqs. (1.8)-(1.9), Theorem 1.2",
                "method": "SymPy exact integration (diagonal D_{2h} term) + 80-dps mpmath.quad (off-diagonal term) + C++17 lattice sum N_{M,L}(F,psi)",
                "result": "Diagonal difference = 0 symbolically; off-diagonal |Eq.(1.8)-Eq.(1.9)| < 1e-35; exact C++17 lattice sum agrees with Eq.(1.9) at L=M."
            },
            {
                "id": "KMW26-Eq-3.4-3.6-3.9-3.13",
                "source": "arXiv:2601.03209v2 (Kim, Marklof, Welsh, 2026)",
                "url": "https://arxiv.org/abs/2601.03209",
                "pdf_location": "pp. 12-13, Eqs. (3.4)-(3.6), (3.9), (3.13), Proposition 3.1",
                "method": "SymPy exact 2x2 matrix algebra for J g_0 n(xi) a(t) Iwasawa decomposition",
                "result": "Exact zero matrix difference with u_j = -xi*e^{2t}/x_j; cos^2+sin^2-1 = 0; det = 1."
            },
            {
                "id": "KMW26-Eq-4.14",
                "source": "arXiv:2601.03209v2 (Kim, Marklof, Welsh, 2026)",
                "url": "https://arxiv.org/abs/2601.03209",
                "pdf_location": "p. 18, Eq. (4.14), Lemma 4.3",
                "method": "Numerical verification of all three piecewise scaling regimes of Delta_3(g n(xi) a(s))^{-1} Delta_3(g)",
                "result": "Exact agreement across all 3 regimes within floating-point rounding (< 1e-13)."
            },
            {
                "id": "KMW26-Eq-5.5-5.17-5.26-5.28",
                "source": "arXiv:2601.03209v2 (Kim, Marklof, Welsh, 2026)",
                "url": "https://arxiv.org/abs/2601.03209",
                "pdf_location": "pp. 27-31, Lemma 5.3 Eq. (5.5), Prop. 5.2 Eqs. (5.3), (5.15)-(5.17), Sec. 5.2 Eqs. (5.22)-(5.28)",
                "method": "Exact algebraic audit + 80-dps mpmath.iv interval arithmetic + SymPy closed-form crossover + exhaustive integer grid test of strengthened Lemma 5.3",
                "result": "Identified Eq. (5.3) missing s<=t/(1+delta) restriction (falsified at s=t, L=2, x=(1,sqrt(2)), gamma1=gamma2=S giving LHS=2), Eq. (5.16) non-shortest gap witness mismatch (resolved via det-1 bound alpha_1<=rho^{-1}+rho, loss<=9), Eq. (5.23)-(5.27) uncapped K1,K2 prefactor sum (resolved via finite partition I_0,...,I_K, total loss<=13 independent of K,D), Eq. (5.17) sign typo (1-2/kappa^2 printed vs 1+2/kappa^2 required), Eq. (5.26) K1>=0 omission, and Eq. (5.15) smooth majorant Sobolev bound; proved strengthened Lemma 5.3 exponent 1/kappa and 4-factor Holder optimization with strictly subcritical orders improving explicit kappa_0 to 4/3."
            },
            {
                "id": "Rev1-Restricted-Prop52-Subcritical-Witnesses",
                "source": "Self-contained derivation for PC-2090 revision-1 (citing 2601.03209v2 Eqs. (3.15), (4.39), (4.41)-(4.50), (5.3), (5.15)-(5.16), (5.23)-(5.27))",
                "url": "https://arxiv.org/abs/2601.03209",
                "pdf_location": "pp. 14-15 Eq. (3.15), pp. 23-26 Eqs. (4.39)-(4.50), pp. 27-31 Eqs. (5.3)-(5.27)",
                "method": "SymPy exact rational arithmetic + 80-dps mpmath.iv enclosures + Ford-circle horocycle quadrature + discrete (K,K1,K2) check for K<=40",
                "result": "Certified s=t counterexample (slope diff 0, max norm/e^t < 2.66 < 10, LHS=2 at beta=0), Ford horocycle bound (max ratio <= 1.0, exact 1.0 at beta=0), smooth height overlap count 4 (h2 < 3*alpha_2), Gamma_inf multiplicity <= 3*R^2, angular bound 2*arcsin(eps)/pi <= eps, exponent losses 5/9/13, 3 strictly subcritical rational witnesses (kappa=1 at theta=0 and 9/20, kappa=133/100 at theta=1/10) with margins in (4.44), (4.46), (4.48), (4.39), and (3.15), plus 9-point grid covering [1, 1.333]."
            },
            {
                "id": "KMW26-Lemma-2.7-Theorem-1.3",
                "source": "arXiv:2601.03209v2 (Kim, Marklof, Welsh, 2026)",
                "url": "https://arxiv.org/abs/2601.03209",
                "pdf_location": "p. 5 Eq. (1.14) and pp. 10-11 Lemma 2.7",
                "method": "Exact 2D Lagrange-Gauss lattice reduction computing alpha_3(g_0 n(xi) a(log M)) along M^{-1-eta} < xi <= M in ISO C++17",
                "result": "Quadratic-surd kappa=1 box stays strictly below M^{3/2} and exhibits bounded beta=1.05 average; rational cube violates the non-resonant growth regime."
            },
            {
                "id": "QuadSurd-vs-Cubic-Examples",
                "source": "arXiv:2601.03209v2 p. 1-2 & Bennett (1997) J. Austral. Math. Soc.",
                "url": "https://arxiv.org/abs/2601.03209",
                "pdf_location": "KMW26 p. 1 abstract & p. 2 Theorem 1.1; effective conjugate bound",
                "method": "80-dps mpmath.iv verification of elementary quadratic-conjugate constants C_{ij} for (1, 2^{1/4}, 3^{1/4}) vs (1, sqrt(2), sqrt(3)) defect l2^2/l3^2=2/3",
                "result": "All 6 ordered ratios of (1, 2^{1/4}, 3^{1/4}) satisfy |x - r/q| >= C_{ij} q^{-2} (effective kappa=1); (1, sqrt(2), sqrt(3)) has rational ratio 2/3; (1, 2^{1/3}, 2^{-1/3}) effective Bennett bound 1.45 > 4/3 still relies on Roth."
            }
        ],
        "manual_reading_only": [
            {
                "id": "KMW26-full-v2-vs-v1",
                "source": "arXiv:2601.03209v2 (5 Nov 2026; revised 5 Oct 2026 in tex date line) & v1 (6 Jan 2026), to appear in Inventiones Mathematicae",
                "url": "https://arxiv.org/abs/2601.03209",
                "scope": "Read all 33 pages of v2 PDF and diffed v1 vs v2; verified PDF-printed equation numbers Eqs. (1.1)-(5.28); noted Eq. (1.5) typo lim_{xi->infty} for lim_{T->infty}, Eq. (1.10)<->(3.1) 2*xi rescaling, and Eq. (3.15)-(3.16) L <= M^{1+theta} coverage gap relative to Theorem 1.2 statement for arbitrarily large L."
            },
            {
                "id": "Kim24-Margulis",
                "source": "W. Kim, Moments of Margulis functions and indefinite ternary quadratic forms, arXiv:2403.16563 (2024)",
                "url": "https://arxiv.org/abs/2403.16563",
                "scope": "Checked arXiv abstract metadata; cited as [Kim25] in KMW26 for the modified Margulis function strategy capturing distance between roots."
            },
            {
                "id": "LMW22-LMW23b",
                "source": "E. Lindenstrauss, A. Mohammadi, Z. Wang, Effective equidistribution for some one parameter unipotent flows (arXiv:2211.11099) & Quantitative equidistribution and the local statistics of the spectrum of a flat torus (arXiv:2305.18261; J. Anal. Math. 151, 2023)",
                "url": "https://arxiv.org/abs/2211.11099",
                "scope": "Checked arXiv abstract metadata; KMW26 relies on [LMW23a, Theorem 1] (C. R. Math. Acad. Sci. Paris 361, 2023, 507-520) for Proposition 2.9."
            },
            {
                "id": "BL23-RandomDiag",
                "source": "V. Blomer and J. Li, Correlations of values of random diagonal forms, arXiv:2211.02469 (IMRN 2023, no. 23, 20296-20336)",
                "url": "https://arxiv.org/abs/2211.02469",
                "scope": "Checked arXiv abstract metadata; almost-all benchmark superseded deterministically in d=3 by KMW26."
            },
            {
                "id": "BGHM22-QuadForms",
                "source": "P. Buterus, F. Gotze, T. Hille, G. Margulis, Distribution of values of quadratic forms at integral points, arXiv:1004.5123 (Invent. Math. 227, 2022, 857-961)",
                "url": "https://arxiv.org/abs/1004.5123",
                "scope": "Checked arXiv abstract metadata; gives M^{3*beta-2} unipotent moment bounds for >=5 variables without sharp shrinking-interval control at L=M."
            },
            {
                "id": "Mar02-Mar03-Inhomog",
                "source": "J. Marklof, Pair correlation densities of inhomogeneous quadratic forms (arXiv:math/0210197; Ann. of Math. 158, 2003, 419-471) & II (arXiv:math/0210198; Duke Math. J. 115, 2002, 409-434)",
                "url": "https://arxiv.org/abs/math/0210197",
                "scope": "Checked arXiv abstract metadata; source of theta-sum / unipotent-orbit framework and approximation argument [Mar02, Sec. 2] connecting Theorem 1.2 to Theorem 1.1."
            },
            {
                "id": "BT77-BerryTabor",
                "source": "M. V. Berry and M. Tabor, Level clustering in the regular spectrum, Proc. Roy. Soc. London Ser. A 356 (1977), 375-394, doi:10.1098/rspa.1977.0140",
                "url": "https://doi.org/10.1098/rspa.1977.0140",
                "scope": "Checked publisher bibliographic record; foundational conjecture motivating Poisson pair correlation for integrable spectra."
            },
            {
                "id": "Bennett97-Effective",
                "source": "M. A. Bennett, Effective measures of irrationality for certain algebraic numbers, J. Austral. Math. Soc. (Ser. A) 62 (1997), no. 3, 329-344, doi:10.1017/S144678870000104X",
                "url": "https://doi.org/10.1017/S144678870000104X",
                "scope": "Checked Cambridge Core publisher record and search summary citing effective |2^{1/3} - p/q| > (1/4) q^{-2.45} (effective kappa=1.45, noted via secondary bibliographic reference; not independently re-proved here)."
            }
        ]
    }

    out.write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"WROTE {out}: checked_by_calculation={len(audit['checked_by_calculation'])}, "
          f"manual_reading_only={len(audit['manual_reading_only'])}")


if __name__ == "__main__":
    main()
