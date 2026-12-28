# PC-2090: Explicit Diophantine Threshold ($\kappa < 4/3$), Proof Audit, Non-Poisson Counterexamples, and Spectral Benchmarks for the 3D Dirichlet Box

**Scope:** **Partial result** for Physics Commons problem **PC-2090** (`PC-002090`): *"Diophantine conditions for Poisson pair correlation in a three-dimensional Dirichlet box"*.  
**Author:** Xiao Huang (Duke University, ORCID [`0000-0002-8680-7029`](https://orcid.org/0000-0002-8680-7029), `xiaohuang-6`).  
**Primary source:** W. Kim, J. Marklof, and M. Welsh, *"Values of ternary quadratic forms at integers and the Berry-Tabor conjecture for 3-tori"*, [`arXiv:2601.03209v2`](https://arxiv.org/abs/2601.03209) (5 Nov 2026; 33 pp., to appear in *Inventiones Mathematicae*). All equation numbers below cite the **PDF-printed** numbering of `2601.03209v2`.

---

## 1. Summary of Results

Consider a particle in the 3D Dirichlet box $[0,\ell_1]\times[0,\ell_2]\times[0,\ell_3]$ with spectrum $Q_0(m) = \sum_{j=1}^3 x_j m_j^2$, $x_j = \pi^2/\ell_j^2$, $m \in \mathbb{Z}_{\ge 1}^3$, unfolded by $\xi_j = c_3 \lambda_j^{3/2}$ with $c_3 = (2\pi)^{-3}\ell_1\ell_2\ell_3\omega_3 = \frac{\ell_1\ell_2\ell_3}{6\pi^2}$ (`2601.03209v2` Eqs. (1.1)–(1.3)). A real number $x$ is $\kappa$-Diophantine ($\kappa \ge 1$) if $|x - r/q| \ge C q^{-\kappa-1}$ for some $C>0$ and all $r\in\mathbb{Z}, q\in\mathbb{Z}_{\ge 1}$.

Kim–Marklof–Welsh (`2601.03209v2`, Theorem 1.1) proved that the unfolded pair correlation measure $\mathcal{R}_T(A)$ (`2601.03209v2` Eq. (1.4)) is Poissonian ($\lim_{T\to\infty} \mathcal{R}_T(A)/T = |A|$) whenever all pairwise ratios $\ell_i^2/\ell_j^2 = x_j/x_i$ ($i\neq j$) are $\kappa$-Diophantine with $\kappa$ *sufficiently close to $1$*, without giving an explicit $\kappa_0$.

This submission contributes four rigorously proved, independently verified results:

1. **Main Theorem 1 (Explicit Sharpened Threshold $\kappa_0 = 4/3$):** Within the Kim–Marklof–Welsh framework, Poisson pair correlation (Theorem 1.1) and the uniform signature-$(3,3)$ Oppenheim asymptotic (Theorem 1.2 for $1 \le L \le M^{1+\theta}$, $0 \le \theta < \frac{3}{2\kappa}-1$, any $\tau < \frac{1}{\kappa+1}$) hold for **all**
   $$1 \le \kappa < \frac{4}{3} \qquad \bigl(\text{irrationality measure } \mu = \kappa + 1 < \tfrac{7}{3}\bigr),$$
   strictly improving the implicit unmodified `2601.03209v2` Section 5.2 threshold $\sqrt{(\sqrt{13}-1)/2} \approx 1.14139197$. This follows from two self-contained improvements:
   - **Strengthened Lemma 5.3 ($\kappa^{-2} \to \kappa^{-1}$):** An elementary Dirichlet-localization bound improves the counting exponent in `2601.03209v2` Eq. (5.5) from $\kappa^{-2}$ to $\kappa^{-1}$, enlarging Proposition 5.2's moment range to $0 \le \beta < 1 + \kappa^{-1}$ and decay exponent to $\mathrm{e}^{-(\kappa^{-1}K + O(1))s}$.
   - **Exact 4-Factor Hölder Optimization:** Combining Eq. (5.24) on $K_2 \le r^* K$ with a 4-factor Hölder inequality using the uniform $\Gamma^1\backslash G$ moment bound ($\beta_1 < 2$, independent of $\kappa$) yields the exact closed-form exponent $\mu^*(\kappa) = \frac{1}{3\kappa - 1} - \varepsilon > \frac{1}{3}$ for all $\kappa < \frac{4}{3}$ (certified by 80-dps `mpmath.iv` and an exact rational witness at $\kappa = 133/100$).

2. **Primary-Source Technical Audit & Gap Closure (`2601.03209v2`):**
   - **Eq. (5.17) sign typo (p. 29):** prints $\mathrm{e}^{-(1-2\kappa^{-2})t}$ instead of $\mathrm{e}^{-(1+2\kappa^{-2})t}$ (the next line's $\mathrm{e}^{2\epsilon_2 t}$ uses the true sign).
   - **Eq. (5.26) $K_1 \ge 0$ omission (p. 31):** yields $(\frac{1}{\kappa^2 p} - \frac{A}{\kappa^2}(\frac{2}{p}-1))K$, which becomes negative for $A > \frac{1}{2-p}$; retaining $K_1 \ge 0$ yields $\frac{1}{\kappa^2}(1 - \frac{1}{p})K$ uniformly for all $A \ge 1$.
   - **Eq. (5.15) $\alpha_2(g)^\beta$ separation (p. 29):** unfolding over $\Gamma^2/\Gamma_\infty^2$ and using $\mathrm{SO}(2)^2$-invariance of $\alpha_2$ gives the rigorous bound $\int_{\Gamma^2\backslash G^2} \alpha_2(g)^\beta \mathbf{1}_{\mathcal{E}'_{s,K}}(g)\,\mathrm{d}\mu(g) \ll_\beta \mathrm{e}^{-(K-4)s}$, closing the small-$s/t$ gap.
   - **Eq. (1.5) typo (p. 2):** $\lim_{\xi\to\infty}$ printed for $\lim_{T\to\infty}$.
   - **Theorem 1.2 vs Theorem 1.3 window-length restriction:** Eqs. (3.15)–(3.16) invoke Theorem 1.3, which requires $1 \le L \le M^{1+\theta}$ ($\theta < \frac{3}{2\kappa}-1$), covering the critical Berry–Tabor scaling $L=M$ (with $\theta_{\max} = 1/2$ at $\kappa=1$ and $\theta_{\max} \to 1/8$ as $\kappa \to 4/3^-$), while leaving $L \gg M^{1+\theta}$ outside Theorem 1.3's stated hypothesis.
   - **Eq. (5.19) projection check:** verified that $\frac{1}{10}\mathrm{e}^{-s} \le \rho(\gamma_k g_k) \le 10\mathrm{e}^s$ implies $\alpha_1(g_k) \le 10\mathrm{e}^s$ unconditionally by determinant $1$.

3. **Explicit Effective $\kappa = 1$ Box vs Roth-Dependent Cubic Box:**
   - The box $(\ell_1,\ell_2,\ell_3) = (1, 2^{1/4}, 3^{1/4})$ has all six ordered pairwise squared-length ratios $\sqrt{2}^{\pm 1}, \sqrt{3}^{\pm 1}, \sqrt{3/2}^{\pm 1}$ strictly **1-Diophantine** with elementary conjugate constants $C_{ij} \ge 0.1265986$ (no Roth's theorem needed, giving $\theta_{\max} = \frac{1}{2}$, $\tau_{\max} = \frac{1}{2}$).
   - Contrast: $(1, \sqrt{2}, \sqrt{3})$ **fails** because $\ell_2^2/\ell_3^2 = 2/3 \in \mathbb{Q}$.
   - Contrast: KMW's cubic example $(1, 2^{1/3}, 2^{-1/3})$ has cited effective bound $\mu_{\mathrm{eff}}(2^{1/3}) \le 2.45$ (Bennett 1997, $\kappa_{\mathrm{eff}} \le 1.45 > \frac{4}{3}$), so it still relies on Roth's ineffective theorem.

4. **Theorems 2, 3a, 3b (Exact Necessary / Divergent Counterexamples):**
   - **Theorem 2 (rational pairs):** If even one ratio $x_1/x_2 = a/b \in \mathbb{Q}$ ($\gcd(a,b)=1$, **any** $\ell_3 > 0$), then $\mathcal{R}_T(\{0\})/T \ge c_{a,b}\log T - O_{a,b}(1) \to +\infty$ via an elementary injective 4-parameter identity. If all three ratios are rational, Cauchy–Schwarz gives $\mathcal{R}_T(\{0\})/T \gg_{a,b,c} T^{1/3}$.
   - **Theorem 3a (simultaneous approximation):** If $\max(|x_2/x_1 - p_2/q|, |x_3/x_1 - p_3/q|) = \varepsilon = o(q^{-3})$ along infinitely many $q_k \to \infty$, then $\mathcal{R}_{T_k}([-\delta,\delta])/T_k \ge c\delta^{1/3}(q_k^3\varepsilon_k)^{-1/3} - O(1) \to +\infty$ for every $\delta > 0$. This set is comeager (dense $G_\delta$) in $\mathbb{R}_{>0}^2$ with Hausdorff dimension $3/(1+2) = 1$.
   - **Theorem 3b (single-pair super-exponential Liouville):** If a single pair satisfies $q_k^{-1}\log(1/(q_k^3\varepsilon_k)) \to +\infty$, then $\limsup_{T\to\infty} \mathcal{R}_T([-\delta,\delta])/T = +\infty$ for every $\delta > 0$ and every $\ell_3 > 0$.

---

## 2. Self-Contained Proofs of New Theorems

### 2.1 Strengthened Lemma 5.3 ($\kappa^{-2} \to \kappa^{-1}$)

**Lemma A.** Let $x \in \mathbb{R}$ satisfy $|x - r/q| \ge C q^{-\kappa-1}$ for some $\kappa \ge 1, C > 0$ and all $r \in \mathbb{Z}, q \in \mathbb{Z}_{\ge 1}$. Then for all $X \ge 1$ and $\delta > 0$,
$$\#\{(c, d) \in \mathbb{Z}^2 : 1 \le |c| \le X,\; |cx - d| \le \delta\} \le 32\delta X + 4 C^{-1/\kappa} \delta^{1/\kappa} X.$$

*Proof.* By symmetry $(c,d) \mapsto (-c,-d)$, count $1 \le c \le X$ and double. By Dirichlet's approximation theorem, pick coprime $r \in \mathbb{Z}$ and $1 \le q \le X$ such that $\Delta := |x - r/q| \le (qX)^{-1}$. Then $h := cr - dq \in \mathbb{Z}$ satisfies $|h| \le q|cx-d| + qc\Delta \le q\delta + 1$.

- **Case 1 ($q\delta \ge \frac{1}{2}$):** Then $|h| \le 3q\delta$, giving at most $6q\delta + 1 \le 8q\delta$ integers $h$. For each $h$, $c \equiv h\bar r \pmod q$ in $[1, X]$ gives at most $\lfloor X/q\rfloor + 1 \le 2X/q$ values of $c$ (each fixing $d = (cr-h)/q$), for at most $16\delta X$ pairs.
- **Case 2 ($q\delta < \frac{1}{2}$):** Then $|h| < \frac{3}{2}$, so $h \in \{-1, 0, 1\}$.
  - *Subcase 2a ($h = 0$):* $c = kq$, $d = kr$, $1 \le k \le X/q$. Then $\delta \ge kq\Delta \ge C q^{-\kappa}$, so $q \ge C^{1/\kappa}\delta^{-1/\kappa}$ and the count is at most $X/q \le C^{-1/\kappa}\delta^{1/\kappa} X$.
  - *Subcase 2b ($h = \pm 1$):* Write $cx - d = h/q + c(x - r/q)$. If $\mathrm{sgn}(h) = \mathrm{sgn}(x - r/q)$, then $|cx-d| > 1/q > 2\delta$, impossible. For the single opposite sign, $|c\Delta - 1/q| \le \delta$, so $c$ lies in a single residue class mod $q$ inside an interval of length $2\delta/\Delta$. If a solution exists in $[1, X]$, then (i) $X \ge (1/q - \delta)/\Delta > (2q\Delta)^{-1}$, hence $2\delta/(q\Delta) < 4\delta X$, so the count is at most $1 + 4\delta X$; and (ii) $\delta \ge |cx - d| \ge C c^{-\kappa} \ge C X^{-\kappa}$, so $1 \le C^{-1/\kappa}\delta^{1/\kappa} X$.

Combining both cases and doubling for $c < 0$ yields $32\delta X + 4 C^{-1/\kappa}\delta^{1/\kappa} X$. $\square$

Applying Lemma A with $x = x_1/x_2$, $c = c_1 d_2$, $d = c_2 d_1$, $X = 4 x_2 L C_1 C_2$, $\delta = 4 x_1 \eta C_1 C_2 \mathrm{e}^{-2t}$, and divisor multiplicity $\ll_\epsilon (LC_1C_2)^\epsilon$ gives
$$|\mathcal{C}_{t,\eta,L}(C_1, C_2)| \ll_{\epsilon, x, C} \bigl(\eta C_1 C_2 \mathrm{e}^{-2t} + (\eta C_1 C_2 \mathrm{e}^{-2t})^{1/\kappa}\bigr)(LC_1C_2)^{1+\epsilon}.$$
Every $\kappa^{-2}$ in Lemma 5.4, Proposition 5.2, and Section 5.2 of `2601.03209v2` is therefore replaced by $\kappa^{-1}$, giving Proposition 5.2 for all $0 \le \beta < 1 + \kappa^{-1}$ with decay $\mathrm{e}^{-(\kappa^{-1}K + O(1))s}$. (In the small-$s/t$ regime, unfolding `2601.03209v2` Eq. (5.15) over $\Gamma^2/\Gamma_\infty^2$, using $\mathrm{SO}(2)^2$-invariance of $\alpha_2$, $\Delta_2(g) = \min(1, |\cot\theta_1 - \cot\theta_2|)$, and $\frac{1}{\pi^2}\iint_{|\cot\theta_1-\cot\theta_2|\le\varepsilon}\,\mathrm{d}\theta_1\mathrm{d}\theta_2 \le \frac{2\varepsilon}{\pi}$ yields $\int_{\Gamma^2\backslash G^2} \alpha_2(g)^\beta \mathbf{1}_{\mathcal{E}'_{s,K}}(g)\,\mathrm{d}\mu(g) \ll_\beta \mathrm{e}^{-(K-4)s}$.)

### 2.2 Exact 4-Factor Hölder Optimization ($\kappa_0 = 4/3$)

Let $u = \kappa^{-1} \in (0, 1]$, $M = 1 + u$, and $\beta \in (1, M)$. In `2601.03209v2` Section 5.2, the $k = 1$ case gives $\mu_1 = \frac{u}{2} > \frac{1}{3}$ for all $\kappa < \frac{3}{2}$. For $k = 2$, write $K_1 \ge 0$, $K_2 \ge K_1 - 1$, $K_1 + K_2 \ge K - 1$, and set a split threshold $r^* \in (\frac{1}{2}, 1)$:

- **Region $K_2 \le r^* K$:** `2601.03209v2` Eq. (5.24) with $p \to M/\beta$ and $K_1 \ge 0$ gives exponent coefficient
  $$f_1(r; \beta) = u\left(\frac{(1-r)\beta}{M} + r\left(1 - \frac{\beta}{M}\right)\right) \xrightarrow{\beta\to 1^+} \frac{u(1 + (u-1)r)}{1+u},$$
  which is strictly decreasing in $r$ for $u < 1$.
- **Region $K_2 \ge r^* K$:** Factor the integrand in Eq. (5.27) as
  $$\alpha_1(g_1)^{\beta - c} \cdot \bigl[\alpha_1(g_3)^{\beta - c}\tilde\chi_{K_2}(\pi_1)\bigr] \cdot \bigl[\alpha_2(g_1, g_3)^c \tilde\chi_{K_1}(\pi_2)\bigr]$$
  with Hölder weights $(w_1, w_3, w_4)$ summing to $1$. On the first factor, periodicity of $\alpha_1(n(x_1\xi)a(t_1))$ and Proposition 4.8 ($d=1$) give $\int_{1\le|\xi|\le L} \alpha_1(g_1 n(\xi)a(t))^{\beta_1}\,\mathrm{d}\xi \ll_{\beta_1} L$ uniformly in $L, t$ for **all** $\beta_1 < 2$ (independent of $\kappa$). Enforcing $2w_1 = \beta - c$, $Mw_3 = \beta - c$, $Mw_4 = c$ gives the unique closed-form solution
  $$c = \beta - 2 + \frac{2\beta}{M}, \quad w_1 = \frac{\beta - c}{2}, \quad w_3 = \frac{\beta - c}{M}, \quad w_4 = \frac{c}{M},$$
  yielding exponent coefficient (with $w_3 > w_4 > 0$ for $u > 1/3$ and $\beta$ near $1$)
  $$f_2(r; \beta) = u\bigl((1-r)w_4 + r w_3\bigr) \xrightarrow{\beta\to 1^+} \frac{u(1 - u + (3u - 1)r)}{(1+u)^2},$$
  which is strictly increasing in $r$ for $u > \frac{1}{3}$.

Equating $f_1(r^*; 1) = f_2(r^*; 1)$ gives the exact crossover $r^* = \frac{2}{3-u} \in [\frac{2}{3}, 1]$ and
$$\mu^*(u) = \frac{u}{3 - u} = \frac{1}{3\kappa - 1}.$$
Thus $\mu^*(\kappa) > \frac{1}{3} \iff u > \frac{3}{4} \iff \kappa < \frac{4}{3}$. For every $\kappa \in [1, \frac{4}{3})$, choosing $\beta > 1$ sufficiently close to $1$ keeps both $f_1(r^*;\beta)$ and $f_2(r^*;\beta)$ strictly above $\frac{1}{3}$ (and $\frac{3}{2\kappa}-1 > \frac{1}{8} > 0$, satisfying `2601.03209v2` Eq. (4.48) and Lemma 4.9). An 8-factor LP allowing both $g_1, g_3$ on $\Gamma^1$ and separate indicators matches this optimum identically.

| Method | Exponent $u(\kappa)$ | Exact algebraic $\kappa_0$ | 80-dps `mpmath.iv` enclosure |
|---|---|---|---|
| KMW `2601.03209v2` Sec. 5.2 ($K_1\ge 0$ fix) | $\kappa^{-2}$ | $\sqrt{(\sqrt{13}-1)/2}$ | `[1.1413919737460898..., 1.1413919737460898...]` |
| KMW Lemma 5.3 + 4-factor $\Gamma^1$ Hölder | $\kappa^{-2}$ | $2/\sqrt{3}$ | `[1.1547005383792515..., 1.1547005383792515...]` |
| Strengthened Lemma 5.3 + KMW Sec. 5.2 | $\kappa^{-1}$ | $(\sqrt{13}-1)/2$ | `[1.3027756377319946..., 1.3027756377319946...]` |
| **Strengthened Lemma 5.3 + 4-factor $\Gamma^1$ Hölder** | $\kappa^{-1}$ | **$4/3$** | **`[1.3333333333333333..., 1.3333333333333333...]`** |

Certified rational witness (`data/analytic_certs.json`): at $\kappa = \frac{133}{100}$, $\beta = \frac{10001}{10000}$, $\theta = \frac{1}{10}$, $r^* = \frac{266}{299}$, we have $w_1 = \frac{999867}{2330000}$, $w_3 = \frac{132982311}{271445000}$, $w_4 = \frac{43956367}{542890000}$, $\mu = \frac{9999}{29900} \approx 0.3344147 > \frac{1}{3}$ (margin $+0.0010814$), and Eq. (4.48) LHS $= 2.991196 < 2.9997 =$ RHS.

### 2.3 Non-Poisson Theorems (Theorems 2, 3a, 3b)

- **Theorem 2 (Rational pairs):** Suppose $x_1/x_2 = a/b \in \mathbb{Q}$ ($\gcd(a,b)=1$). Define for positive integers $d_1, d_2, e_1, e_2$ with $\gcd(e_1,e_2)=1$, $e_1 \le e_2 \le 2e_1$, $2\max(a,b)d_1 < d_2 \le Y/e_2$:
  $$m_1 = d_2 e_2 + b d_1 e_1,\quad n_1 = d_2 e_2 - b d_1 e_1,\quad n_2 = d_2 e_1 + a d_1 e_2,\quad m_2 = d_2 e_1 - a d_1 e_2.$$
  Then $a(m_1^2 - n_1^2) = 4abd_1d_2e_1e_2 = b(n_2^2 - m_2^2)$ identically, all entries are positive with $m_1 \neq n_1$, and $(d_1, e_1, e_2, d_2)$ is uniquely recovered via $d_1 = \gcd((m_1-n_1)/(2b), (n_2-m_2)/(2a))$, $e_1 = (m_1-n_1)/(2bd_1)$, $e_2 = (n_2-m_2)/(2ad_1)$, $d_2 = (m_1+n_1)/(2e_2)$. Summing over $d_1, d_2, e_1, e_2$ yields $\gg_{a,b} Y^2 \log Y$ distinct off-diagonal 2D degeneracies; pairing with identical $m_3 = n_3 \le c_2 T^{1/3}$ gives $\mathcal{R}_T(\{0\})/T \ge c_{a,b}\log T - O_{a,b}(1)$ for **any** $\ell_3 > 0$. If all three ratios are rational ($a:b:c$), Cauchy–Schwarz over $\le (a+b+c)M^2$ integer values gives $\mathcal{R}_T(\{0\})/T \gg_{a,b,c} T^{1/3}$.
- **Theorem 3a (Simultaneous approximation):** If $\max(|x_2/x_1 - p_2/q|, |x_3/x_1 - p_3/q|) \le \varepsilon$ with $p_j/q \to x_j/x_1$, every pair $m, n \in [1, M]^3$ solving $qm_1^2 + p_2 m_2^2 + p_3 m_3^2 = qn_1^2 + p_2 n_2^2 + p_3 n_3^2$ satisfies $|\xi(m) - \xi(n)| \le 3 c_3 x_1 (x_1+x_2+x_3)^{1/2} \varepsilon M^3$ by MVT. Choosing $M = (\delta/(C''\varepsilon))^{1/3}$ and applying Cauchy–Schwarz yields $\mathcal{R}_T([-\delta,\delta])/T \ge c\delta^{1/3}(q^3\varepsilon)^{-1/3} - O(1) \to +\infty$ whenever $\varepsilon = o(q^{-3})$. By Jarník–Besicovitch in $\mathbb{R}^2$, this dense $G_\delta$ set has Hausdorff dimension $3/(1+2) = 1$ (and Lebesgue measure $0$).
- **Theorem 3b (Single-pair Liouville):** Applying the 4-parameter family with $(a,b) = (p, q)$ and $m_3 = n_3 \in [1, M]$ at $M = (c'\delta/\varepsilon)^{1/3}$ yields $\mathcal{R}_T([-\delta,\delta])/T \gg q^{-1}\log(1/(q^3\varepsilon)) - O(q^{-1}) \to +\infty$ whenever $q_k^{-1}\log(1/(q_k^3\varepsilon_k)) \to +\infty$, for any $\ell_3 > 0$.

---

## 3. ISO C++17 Numerical Benchmarks (`T = 400,000`, `2,731,148` Eigenvalues)

Zero-dependency ISO C++17 (`src/box3d_paircorr.cpp`, compiled with `-O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, 80-bit `long double` with 64-bit mantissa, single-threaded deterministic execution, **7/7 byte-identical** double-run in `6.16s`).

### 3.1 Seven-Class Spectral Pair Correlation at $T = 400{,}000$ (`data/box_ensemble_stats.csv`)

| Box (`a_j = 1/\ell_j^2`) | Class | `exact_ties/T` | `R([-0.005,0.005])/(2wT)` | `R([-1e-4,1e-4])/(2wT)` | `R_2 MAE` | `P(s)` KS |
|---|---|---:|---:|---:|---:|---:|
| `cube_rational_111` `(1, 1, 1)` | All rational | `79.8216` | `7982.16` | `399107.9` | `27.5405` | `0.9823` |
| `one_rat_pair_cubic` `(1, 2, 2^{1/3})` | One rational pair | `1.3428` | `134.95` | `6713.88` | `0.6954` | `0.4411` |
| `sim_liouville_thm3a` `(1, \alpha_L, \beta_L)` | Sim. Liouville ($q_2=16$) | `0.0051` | `692.69` | `34634.35` | `1.8272` | `0.7791` |
| `single_liouville_thm3b` `(1, \alpha_L, 2^{1/3})` | Single-pair Liouville | `0` | `35.71` | `1750.18` | `0.1558` | `0.1609` |
| `kmw_cubic_1_2cbrt_2mcbrt` `(1, 2^{-2/3}, 2^{2/3})` | Cubic (Roth $\kappa=1^+$) | `0` | `0.878` | `1.275` | `0.0494` | `0.0091` |
| `quad_surd_eff_k1` `(1, 2^{-1/2}, 3^{-1/2})` | Quad. surd ($\kappa=1$ eff.) | `0` | `0.855` | `0.825` | `0.0544` | `0.0119` |
| `transcendental_pi_e` `(1, 3/\pi, 2/e)` | Generic control | `0` | `1.124` | `0.625` | `0.0562` | `0.0117` |

Here $\alpha_L = 1 + \sum_{k=2}^\infty 2^{-(k!)^2} = \frac{17}{16} + 2^{-36} + \cdots$ and $\beta_L = 1 + \frac{3}{16} + \sum_{k=3}^\infty 2^{-(k!)^2-k} = \frac{19}{16} + 2^{-39} + \cdots$ (80-dps `mpmath.iv` worst-case unfolded shift at $T=400{,}000$: $9.82\times 10^{-6}$, collapsing cleanly inside $\delta=10^{-4}$). At finite $T=400{,}000$, the Dirichlet surface term shifts $N(T)/T$ to `0.9754` (`-2.46%`) and `R_2 MAE` scales cleanly as $T^{-1/3}$ (`0.223 -> 0.146 -> 0.091 -> 0.067 -> 0.054`). For `one_rat_pair_cubic`, `exact_ties/T` grows as `0.157 * log(T)` (`0.653 -> 0.871 -> 1.090 -> 1.234 -> 1.343`).

### 3.2 Exact Margulis $\alpha_3$ Scan (`data/margulis_alpha3_scan.csv`) & Oppenheim $\mathcal{N}_{M,L}$ (`data/oppenheim_nml_test.csv`)

- **Exact 2D Lagrange–Gauss $\alpha_3(g_0 n(\xi) a(\log M))$ at $M = L = 120$:**
  - `quad_surd_eff_k1` ($\kappa=1$): $\max \alpha_3 = 473.0$ ($\log\alpha_3/\log M = 1.286 < 1.500$), $\langle\alpha_3^{1.05}\rangle = 8.22$ (bounded across $M = 10, 25, 60, 120$: `6.54, 7.65, 9.15, 8.22`).
  - `kmw_cubic_1_2cbrt_2mcbrt`: $\max \alpha_3 = 769.1$ ($\log\alpha_3/\log M = 1.388 < 1.500$), $\langle\alpha_3^{1.05}\rangle = 8.23$ (`6.32, 7.45, 8.73, 8.23`).
  - `cube_rational_111`: $\max \alpha_3 = 1{,}728{,}000 = 120^3$ (`log_ratio = 3.000`), $\langle\alpha_3^{1.05}\rangle = 997.4$ (diverging).
  - `sim_liouville_thm3a`: $\max \alpha_3 = 1{,}538{,}376$ (`log_ratio = 2.976` at $q_2=16$), $\langle\alpha_3^{1.05}\rangle = 42.44$ (diverging).
- **Signature-$(3,3)$ Gaussian $\mathcal{N}_{M,L}(F, \psi)$ vs `2601.03209v2` Eq. (1.9) at $L = M = 18$:**
  - `kmw_cubic_1_2cbrt_2mcbrt`: rel. err `-19.6% -> -11.4% -> -6.54% -> -3.57%` ($M = 6, 10, 14, 18$).
  - `quad_surd_eff_k1`: rel. err `-15.5% -> -9.62% -> -6.77% -> -5.53%`.
  - `cube_rational_111`: rel. err `+235.6% -> +476.6% -> +717.6% -> +958.6%` (exact $+241.0\%$ per $\Delta M = 4$, i.e. $+O(M)$ divergence).
- **Exact 4-parameter injective family check:** `2,975` tuples for $a=1, b=2, Y=120$: `0` collisions, `0` identity/inverse errors.

---

## 4. Verification & Repository Layout

```
.
├── LICENSE                          # Apache-2.0 (code) / CC BY 4.0 (text & data)
├── README.md                        # This file
├── log.md                           # Full chronological derivation & catch log
├── manifest.json                    # SHA-256 manifest (schema pc-manifest/1)
├── verify.sh                        # Recompiles C++17, diffs 7/7 outputs, runs verify.py
├── verify.py                        # Strict verifier (refuses python3 -O) + 24 tamper tests
├── check_output.txt                 # Captured Slurm verification output
├── src/
│   ├── box3d_paircorr.cpp           # Zero-dep ISO C++17 high-precision benchmark engine
│   ├── build_analytic_certs.py      # SymPy + 80-dps mpmath.iv analytic certificate builder
│   └── build_primary_audit.py       # Primary-source audit builder (calc vs manual split)
├── data/
│   ├── analytic_certs.json          # Certified identities, kappa_0 table, witness, Lemma A
│   ├── primary_sources_audit.json   # 6 checked_by_calculation / 8 manual_reading_only
│   ├── box_ensemble_stats.csv       # 7-box summary at T=400,000
│   ├── pair_correlation_curves.csv  # 210 binned R_2(s; T) rows on [0, 3)
│   ├── scaling_convergence.csv      # 35 rows across T in {5k, 20k, 80k, 200k, 400k}
│   ├── margulis_alpha3_scan.csv     # 20 exact Lagrange-Gauss alpha_3 rows
│   ├── oppenheim_nml_test.csv       # 12 Gaussian N_{M,L}(F,psi) vs Eq. (1.9) rows
│   ├── unit_cube_exact_mult.csv     # 10 exact r_3^+ / r_{1,2}^+ Cauchy-Schwarz rows
│   └── sim_summary.json             # Deterministic summary invariants
└── trace/
    └── events.jsonl                 # Redacted provenance log (schema pc-trace/1)
```

To reproduce independently (requires GCC $\ge 11$ and Python 3 with `sympy`, `mpmath`):
```bash
bash verify.sh --run-tamper
```
No third-party PDFs, `.tex` sources, or checker files are redistributed.
