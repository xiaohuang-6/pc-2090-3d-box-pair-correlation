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
   strictly improving the implicit unmodified `2601.03209v2` Section 5.2 threshold $\sqrt{(\sqrt{13}-1)/2} \approx 1.14139197$. This follows from two self-contained improvements, with all technical gaps in the avoidance and Hölder steps closed rigorously:
   - **Strengthened Lemma 5.3 ($\kappa^{-2} \to \kappa^{-1}$) and Restricted Proposition 5.2$'$:** An elementary Dirichlet-localization bound improves `2601.03209v2` Eq. (5.5) from $\kappa^{-2}$ to $\kappa^{-1}$, yielding a restricted Proposition 5.2$'$ on $0 \le s \le t/(1+\delta)$ (the exact range used in Eq. (4.42)) for all $0 \le \beta < 1 + \kappa^{-1}$ with explicit smooth majorant Sobolev bounds in Eq. (5.15), a determinant-1 non-shortest witness bound in Eq. (5.16) (loss $\le 9$, $\le 5$ at $\beta = 0$), and a finite capped bucket sum over $I_0,\dots,I_K$ in Eq. (5.23) (total loss $\le 13$, independent of $K$ and $D$).
   - **Strictly Subcritical 4-Factor Hölder Optimization:** Pairing Eq. (5.24) on $K_2 \le r^* K$ with a 4-factor Hölder split on $r^* K < K_2 \le K$ using strictly subcritical moment orders $B_1 = 2 - \sigma < 2$ and $M_\sigma = 1 + \kappa^{-1} - \sigma < 1 + \kappa^{-1}$ ($\sigma > 0$) yields decay $\mu(\kappa, \beta, \sigma) \to \frac{1}{3\kappa - 1} > \frac{1}{3}$ as $(\beta, \sigma) \to (1^+, 0^+)$, leaving strict margins in Eqs. (4.41)–(4.48), Eq. (4.39), and the extra dyadic windows of Eq. (3.15) across all $1 \le \kappa < \frac{4}{3}$ including $\kappa = 1$ (certified by exact SymPy rational witnesses and 80-dps `mpmath.iv`).

2. **Primary-Source Technical Audit & Gap Closure (`2601.03209v2`):**
   - **Eq. (5.3) missing $s \le t/(1+\delta)$ restriction (p. 27):** stated for all $K, s \ge 0$, which is **false** at $s = t, L = 2, x = (1, \sqrt{2})$ with $\gamma_1 = \gamma_2 = S = \begin{pmatrix}0&-1\\1&0\end{pmatrix}$ (identical transformed slopes and $\max_j \rho(Sg_j) < 2.66\,\mathrm{e}^t < 10\,\mathrm{e}^s$, giving LHS $= 2$ at $\beta = 0$ vs RHS $\to 0$ as $t \to \infty$ for fixed large $K$). Fixed by restricting Proposition 5.2$'$ to $0 \le s \le t/(1+\delta)$, $t \ge t_0(x,\delta)$, matching Eq. (4.42) where $s_{m+1} \le s_m'/(1+\delta)$.
   - **Eq. (5.15) smooth majorant & Sobolev bound (p. 29):** constructed explicit $C_c^\infty(\Gamma^2\backslash G^2)$ majorant $\varphi = \varphi_1\varphi_2$ with $\cS_m(\varphi) \ll_{m,\beta} \mathrm{e}^{(\beta+m_0)\epsilon_1 t + (mK+4)s}$ and proved $\int_{\Gamma^2\backslash G^2}\varphi\,\mathrm{d}\mu \ll_\beta \mathrm{e}^{-(K-4)s}$ via an elementary Ford-circle uniform horocycle integral.
   - **Eq. (5.16) non-shortest gap witnesses (p. 29):** gap witnesses $\gamma$ need not minimize $\rho(\gamma_j g_j)$; resolved via the universal determinant-1 inequality $\alpha_1(g_j) \le \rho(\gamma_j g_j)^{-1} + \rho(\gamma_j g_j)$ with explicit $K, D$-independent loss $\le 9$ ($\le 5$ at $\beta = 0$).
   - **Eq. (5.17) sign typo (p. 29):** prints $\mathrm{e}^{-(1-2\kappa^{-2})t}$ instead of $\mathrm{e}^{-(1+2\kappa^{-2})t}$ (required to cancel $\mathrm{e}^{(1+2u)t}$ from the $C_j$-sum).
   - **Eq. (5.23)–(5.27) uncapped gap indices (pp. 30–31):** summing over unbounded $K_1, K_2$ fails to control the $K_i$-dependent prefactor of Proposition 5.2; fixed via the finite partition $(0,1] = \bigsqcup_{m=0}^K I_m$ with uniform $c_{\mathrm{split}}/K$ and $\epsilon_2 = c_{\mathrm{split}}/((D+4)K)$, absorbing $(K+1)^2$ into $\ll_{D,K}$ with total exponent loss $\le 13$ independent of $K, D$ (including $k=3$ via $\Delta_{12} \le \Delta_{13}+\Delta_{23}$).
   - **Eq. (5.26) $K_1 \ge 0$ omission (p. 31):** yields $(\frac{1}{\kappa^2 p} - \frac{A}{\kappa^2}(\frac{2}{p}-1))K$, which becomes negative for $A > \frac{1}{2-p}$; retaining $K_1\ge 0$ yields $\frac{1}{\kappa^2}(1-\frac{1}{p})K$ uniformly for all $A\ge 1$.
   - **Eq. (1.5) typo (p. 2):** $\lim_{\xi\to\infty}$ printed for $\lim_{T\to\infty}$.
   - **Theorem 1.2 vs Theorem 1.3 window-length restriction & Eq. (3.15) dyadic windows:** Eqs. (3.15)–(3.16) invoke Theorem 1.3 on $2^k L \le |\xi| \le 2^{k+1} L$ ($2^k \le \mathrm{e}^{\theta_0 t}$). Setting $\theta' = \frac{1}{2}(\theta + \frac{3}{2\kappa}-1)$ and $\theta_0 = \frac{1}{2}(\theta'-\theta) > 0$ keeps every dyadic window $L_k \le 2M^{1+\theta+\theta_0} \le M^{1+\theta'}$ strictly inside Theorem 1.3 for all large $M$, covering $1 \le L \le M^{1+\theta}$ (including $L=M$ with $\theta_{\max} = \frac{1}{2}$ at $\kappa=1$ and $\frac{1}{8}$ as $\kappa\to\frac{4}{3}^-$), while leaving $L \gg M^{1+\theta}$ outside Theorem 1.3's stated hypothesis.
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

### 2.1 Strengthened Lemma 5.3, Restricted Proposition 5.2$'$, and Capped Eq. (5.23) Sum

**Lemma A.** Let $x \in \mathbb{R}$ satisfy $|x - r/q| \ge C q^{-\kappa-1}$ for some $\kappa \ge 1, C > 0$ and all $r \in \mathbb{Z}, q \in \mathbb{Z}_{\ge 1}$. Then for all $X \ge 1$ and $\delta > 0$,
$$\#\{(c, d) \in \mathbb{Z}^2 : 1 \le |c| \le X,\; |cx - d| \le \delta\} \le 32\delta X + 4 C^{-1/\kappa} \delta^{1/\kappa} X.$$

*Proof.* By symmetry $(c,d) \mapsto (-c,-d)$, count $1 \le c \le X$ and double. By Dirichlet's approximation theorem, pick coprime $r \in \mathbb{Z}$ and $1 \le q \le \lfloor X \rfloor \le X$ such that $\Delta := |x - r/q| \le (qX)^{-1}$ (and $\Delta > 0$ since $x \notin \mathbb{Q}$). Then $h := cr - dq \in \mathbb{Z}$ satisfies $|h| \le q|cx-d| + qc\Delta \le q\delta + 1$.

- **Case 1 ($q\delta \ge \frac{1}{2}$):** Then $|h| \le 3q\delta$, giving at most $6q\delta + 1 \le 8q\delta$ integers $h$. For each $h$, $c \equiv h\bar r \pmod q$ in $[1, X]$ gives at most $\lfloor X/q\rfloor + 1 \le 2X/q$ values of $c$ (each fixing $d = (cr-h)/q$), for at most $16\delta X$ pairs.
- **Case 2 ($q\delta < \frac{1}{2}$):** Then $|h| < \frac{3}{2}$, so $h \in \{-1, 0, 1\}$.
  - *Subcase 2a ($h = 0$):* $c = kq$, $d = kr$, $1 \le k \le X/q$. Then $\delta \ge kq\Delta \ge C q^{-\kappa}$, so $q \ge C^{1/\kappa}\delta^{-1/\kappa}$ and the count is at most $X/q \le C^{-1/\kappa}\delta^{1/\kappa} X$.
  - *Subcase 2b ($h = \pm 1$):* Write $cx - d = h/q + c(x - r/q)$. If $\mathrm{sgn}(h) = \mathrm{sgn}(x - r/q)$, then $|cx-d| > 1/q > 2\delta$, impossible. For the single opposite sign, $|c\Delta - 1/q| \le \delta$, so $c$ lies in a single residue class mod $q$ inside an interval of length $2\delta/\Delta$. If a solution exists in $[1, X]$, then (i) $X \ge (1/q - \delta)/\Delta > (2q\Delta)^{-1}$, hence $2\delta/(q\Delta) < 4\delta X$, so the count is at most $1 + 4\delta X$; and (ii) $\delta \ge |cx - d| \ge C c^{-\kappa} \ge C X^{-\kappa}$, so $1 \le C^{-1/\kappa}\delta^{1/\kappa} X$.

Combining both mutually exclusive cases and doubling for $c < 0$ yields $32\delta X + 4 C^{-1/\kappa}\delta^{1/\kappa} X$. $\square$

Applying Lemma A with $x = x_1/x_2$, $c = c_1 d_2$, $d = c_2 d_1$, $X = 4 x_2 L C_1 C_2$, $\delta_{\mathrm{LA}} = 4 x_1 \eta C_1 C_2 \mathrm{e}^{-2t}$, and divisor multiplicity $4\tau(|c|)\tau(|d|) \ll_{\epsilon, x} (LC_1C_2)^\epsilon$ gives, for **all** $C_1, C_2 \ge 1$, $L \ge 1$, $t \ge 0$, $\eta > 0$, $\epsilon > 0$,
$$|\mathcal{C}_{t,\eta,L}(C_1, C_2)| \ll_{\epsilon, x, C} \bigl(\eta C_1 C_2 \mathrm{e}^{-2t} + (\eta C_1 C_2 \mathrm{e}^{-2t})^u\bigr)(LC_1C_2)^{1+\epsilon}, \qquad u := \kappa^{-1} \in (0, 1].$$
(No restriction $C_j \ll \mathrm{e}^t$ is needed.)

**Elementary uniform horocycle bound (Lemma H).** For any $y \in (0, 1]$ and $0 \le \beta < 2$,
$$\int_0^1 \alpha_1(x + iy)^\beta\,\mathrm{d}x \le \frac{2 + \beta}{2 - \beta}.$$
*Proof.* For $y = 1$, $\alpha_1(x + i) = 1 \le \frac{2+\beta}{2-\beta}$. For $y \in (0, 1)$ and $H \ge 1$, $\alpha_1(x+iy) > H^{1/2}$ means $(cx+d)^2 + c^2 y^2 < y/H$ for some primitive $(c,d)$, which forces $1 \le |c| < (yH)^{-1/2}$ (since $y < 1 \le H$) and $|x + d/c| < c^{-1}\sqrt{y/H}$. Modulo $1$, taking $c \ge 1$ and summing over the $c$ residue classes of $d \bmod c$ yields $\mathrm{meas}\{x \in [0, 1) : \alpha_1(x+iy) > H^{1/2}\} \le \sum_{1\le c < (yH)^{-1/2}} c \cdot \frac{2}{c}\sqrt{y/H} \le 2/H$. Integrating by the layer-cake formula gives $1 + \frac{\beta}{2}\int_1^\infty H^{\beta/2 - 1} \frac{2}{H}\,\mathrm{d}H = 1 + \frac{2\beta}{2-\beta} = \frac{2+\beta}{2-\beta}$. $\square$

In particular, for $x_1 \ge 1$, $t \ge 0$, $L \ge 1$, and $0 \le \beta_1 < 2$, periodicity of $\alpha_1(g_{1,0} n(\xi) a(t))$ with period $x_1^{-1}$ and height $y = x_1^{-1}\mathrm{e}^{-2t} \le 1$ gives the uniform $\Gamma^1\backslash G$ bound $\int_{1\le|\xi|\le L} \alpha_1(g_{1,0} n(\xi) a(t))^{\beta_1}\,\mathrm{d}\xi \le 3\frac{2+\beta_1}{2-\beta_1} L \ll_{\beta_1} L$.

**Counterexample showing unrestricted Proposition 5.2 Eq. (5.3) fails.** Take $s = t$, $L = 2$, $x = (1, \sqrt{2})$, and $\gamma_1 = \gamma_2 = S = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$ (bottom rows $(1, 0)$). For every $1 \le |\xi| \le 2$ and $t \ge 0$, the bottom row of $S g_j$ is $(x_j^{1/2}\mathrm{e}^{-t},\; x_j^{1/2}\xi\mathrm{e}^t)$, giving identical transformed slopes $v_1/u_1 = v_2/u_2 = \xi\mathrm{e}^{2t}$ ($\Delta_2(Sg) = 0$) and $\max_{j=1,2} \rho(Sg_j) = 2^{1/4}\sqrt{\mathrm{e}^{-2t} + 4\mathrm{e}^{2t}} \le 2^{1/4}\sqrt{5}\,\mathrm{e}^t < 2.66\,\mathrm{e}^t < 10\,\mathrm{e}^s$. Thus Eq. (5.3) at $\beta = 0$ has LHS $= \int_{1\le|\xi|\le 2} 1\,\mathrm{d}\xi = 2$, contradicting RHS $\ll_{D,K} 2\,\mathrm{e}^{-(\kappa^{-1}K + O(1))t} \to 0$ as $t \to \infty$ for fixed large $K$.

**Proposition 5.2$'$ (Restricted Strengthened Rank-2 Avoidance).** Let $\kappa \ge 1$, $u = \kappa^{-1}$, $g_0 = (\mathrm{diag}(x_j^{1/2}, x_j^{-1/2}))_{j=1,2}$ with $x_1/x_2$ $\kappa$-Diophantine (constant $C > 0$) and $\min x_j \ge 1$. Redefine $\mathcal{E}'_{s,m}$ with $\max_{j=1,2}\rho(\gamma_j g_j) \le 11\mathrm{e}^s$ (which contains both Eq. (5.2) and all projections of Eq. (5.25)). Fix $D \ge 1$, $\delta_0 > 0$, $0 \le \beta < 1 + u$, and $K \ge 0$. Set $t_0(x, \delta_0) := \frac{1+\delta_0}{\delta_0}\log(11\max(x_1, x_2)^{1/2}) + 1$. Then for all $t \ge t_0(x, \delta_0)$, all $0 \le s \le \frac{t}{1+\delta_0}$, all $1 \le L \le \mathrm{e}^{Dt}$, and all $0 \le m \le K$,
$$\int_{1 \le |\xi| \le L} \alpha_2(g_0 n(\xi) a(t))^\beta \mathbf{1}_{\mathcal{E}'_{s,m}}(\Gamma^2 g_0 n(\xi) a(t))\,\mathrm{d}\xi \ll_{D, K, \kappa, \beta, x, C} L\,\mathrm{e}^{-(u m - 9) s},$$
with the sharper exponent $-(u m - 5) s$ when $\beta = 0$; the implied constant is uniform in $s, t, L, m$ in the stated range, and the losses $9$ and $5$ are independent of $D, K, \delta_0, \kappa, \beta$.

*Proof.*
1. **Strengthened Lemma 5.4 ($\beta < 1 + u$):** Fix a smooth nondecreasing $\rho_0 \in C^\infty(\mathbb{R})$ with $\rho_0 = 0$ on $(-\infty, \frac{3}{4}]$ and $\rho_0 = 1$ on $[1, \infty)$, and define the $\Gamma$-invariant, $\mathrm{SO}(2)$-invariant smooth height
   $$h_1(g_j) := \left(1 + \tfrac{1}{2}\sum_{\substack{(c,d)\in\mathbb{Z}^2 \\ \gcd(c,d)=1}} \rho_0\bigl(\rho(\gamma_{c,d} g_j)^{-2}\bigr)\,\rho(\gamma_{c,d} g_j)^{-4}\right)^{\!1/4}.$$
   For $z = x + iy \in \mathcal{D}$ ($|x| \le \frac{1}{2}$, $y \ge \frac{\sqrt{3}}{2}$), $\mathrm{Im}(\gamma_{c,d} z) \ge \frac{3}{4}$ forces $c \in \{0, \pm 1\}$ and, when $|c| = 1$, $d \in \{-1, 0, 1\}$, i.e., at most $4$ primitive pairs up to sign. Hence $\alpha_1(g_j) \le h_1(g_j) \le (16/3)^{1/4}\alpha_1(g_j)$, so $h_2(g) := h_1(g_1)h_1(g_2)$ satisfies $\alpha_2(g) \le h_2(g) \le \frac{4}{\sqrt{3}}\alpha_2(g) < 3\alpha_2(g)$ and $|D h_2| \ll_d h_2$ for every left-invariant $D \in \mathcal{U}(\mathfrak{g}^2)$ of order $\le d$. Choosing $\psi_1 \in C^\infty(\mathbb{R})$ with $\mathbf{1}_{(-\infty, 3]} \le \psi_1 \le \mathbf{1}_{(-\infty, 6]}$ and setting $\varphi_1(g) := h_2(g)^\beta \psi_1(\mathrm{e}^{-\epsilon_1 t} h_2(g)) \in C_c^\infty(\Gamma^2\backslash G^2)$ yields
   $$\alpha_2(g)^\beta \mathbf{1}_{\{\alpha_2(g)\le\mathrm{e}^{\epsilon_1 t}\}} \le \varphi_1(g) \le 3^\beta \alpha_2(g)^\beta, \qquad \mathrm{supp}(\varphi_1) \subset \{\alpha_2(g) \le 6\mathrm{e}^{\epsilon_1 t}\},$$
   with $\|D\varphi_1\|_{L^\infty} \ll_{d,\beta} \mathrm{e}^{\beta\epsilon_1 t}$ and weighted Sobolev norm $\mathcal{S}_d(\varphi_1) \ll_{d,\beta} \mathrm{e}^{(\beta + m_0)\epsilon_1 t}$ (for any height-weight exponent $m_0 \ge 0$ in `[LMW23a, Theorem 1]`). Applying Proposition 2.9 on unit intervals covering $[-L, -1] \cup [1, L]$ bounds $\{\alpha_2 \le \mathrm{e}^{\epsilon_1 t}\}$ by $\ll_\beta L$ for small $\epsilon_1$ (since $\int_{\Gamma^2\backslash G^2}\alpha_2^\beta\,\mathrm{d}\mu \ll_\beta 1$ for $\beta < 2$). On $\{\alpha_2 > \mathrm{e}^{\epsilon_1 t}\}$, substituting our Lemma A bound into `2601.03209v2` Eq. (5.14) (with $u$ in place of $\kappa^{-2}$) cancels $\mathrm{e}^{-(1+u)t}\mathrm{e}^{(1+u)t} = 1$, leaving $L^{1+\epsilon_2}\mathrm{e}^{2\epsilon_2 t}\sum_{\delta_1\delta_2\ll\mathrm{e}^{-\epsilon_1 t}}(\delta_1\delta_2)^{1+u-\beta+\epsilon_2} \ll_{D,\kappa,\beta} L$ for $0 \le \beta < 1 + u$ and sufficiently small $\epsilon_2$.
2. **Trivial range ($m \le 9$ or $s = 0$):** Lemma 5.4 gives $\ll_{D,\kappa,\beta,x,C} L \le L\,\mathrm{e}^{-(um - 9)s}$ directly.
3. **Small-$s/t$ branch ($m > 9$, $0 < s \le \min(\frac{c_{\mathrm{split}}}{K}, \frac{1}{1+\delta_0}) t$):** Let $c_{\mathrm{LMW}} > 0$, $d_{\mathrm{S}} \ge 1$, $m_0 \ge 0$ be the fixed exponent, Sobolev order, and height-weight exponent in Proposition 2.9 (`[LMW23a, Theorem 1]`). Set $\epsilon_1 := \frac{c_{\mathrm{LMW}}}{2(\beta + m_0 + 1)}$, $\beta' := \frac{1}{2}(1 + u - \beta) > 0$, and $c_{\mathrm{split}} := \min(\frac{c_{\mathrm{LMW}}}{4(d_{\mathrm{S}}+1)}, \beta'\epsilon_1)$. On $\{\alpha_2 > \mathrm{e}^{\epsilon_1 t}\}$, Markov's inequality and Lemma 5.4 at $\beta + \beta' < 1 + u$ give $\ll_{D,\kappa,\beta} L\,\mathrm{e}^{-\beta'\epsilon_1 t} \le L\,\mathrm{e}^{-Ks} \le L\,\mathrm{e}^{-ms}$. On $\{\alpha_2 \le \mathrm{e}^{\epsilon_1 t}\} \cap \mathcal{E}'_{s,m}$, note that $\Delta_2(g) = \min(1, |\cot\theta_1 - \cot\theta_2|) \ge |\sin(\theta_1 - \theta_2)|$ unconditionally, where $\sin(\theta_1 - \theta_2) = (c_1 d_2 - c_2 d_1)/(\rho(g_1)\rho(g_2))$ is smooth and $\Gamma_\infty^2$-invariant in magnitude. Pick even $\eta_0 \in C_c^\infty(\mathbb{R})$ with $\mathbf{1}_{[-1,1]} \le \eta_0 \le \mathbf{1}_{[-2,2]}$ and $\eta_1 \in C_c^\infty((0,\infty))$ with $\mathbf{1}_{(0,1]} \le \eta_1 \le \mathbf{1}_{(0,2]}$, and define
   $$\varphi_2(\Gamma^2 g) := \sum_{\gamma \in \Gamma^2/\Gamma_\infty^2} \eta_0\!\bigl(\mathrm{e}^{ms}\sin(\theta_1(\gamma_1 g_1) - \theta_2(\gamma_2 g_2))\bigr)\prod_{j=1}^2 \eta_1\!\left(\frac{\rho(\gamma_j g_j)}{11\mathrm{e}^s}\right).$$
   For any $g_j \in G$ (mapped to $\mathcal{D}$ with $y \ge \sqrt{3}/2$) and $R = 22\mathrm{e}^s \ge 22$, the coset count $\#\{\gamma_j \in \Gamma_\infty\backslash\Gamma : \rho(\gamma_j g_j) < R\}$ is at most $1 + \sum_{1 \le c < R y^{-1/2}} (2R y^{1/2} + 1) \le 1 + 2R^2 + (2/\sqrt{3})^{1/2} R \le 3R^2$ uniformly in $g_j$, so $\varphi_2$ has at most $9R^4 \ll \mathrm{e}^{4s}$ nonzero terms. Since $|D\sin(\theta_1 - \theta_2)| \ll_d 1$ and $|D\rho(g_j)| \ll_d \rho(g_j)$, we obtain $\|D\varphi_2\|_{L^\infty} \ll_d \mathrm{e}^{(d m + 4)s}$, and hence for $\varphi := \varphi_1 \varphi_2 \in C_c^\infty(\Gamma^2\backslash G^2)$,
   $$\mathcal{S}_{d_{\mathrm{S}}}(\varphi) \ll_{d_{\mathrm{S}}, \beta} \mathrm{e}^{(\beta + m_0)\epsilon_1 t + (d_{\mathrm{S}} m + 4)s}.$$
   Unfolding over $\Gamma^2/\Gamma_\infty^2$ (using $\alpha_2(\gamma g) = \alpha_2(g)$, $\mathrm{SO}(2)^2$-invariance of $\alpha_2$, $y_0' := (22\mathrm{e}^s)^{-2} = \frac{1}{484}\mathrm{e}^{-2s} < 1$, Lemma H on $(y_0', 1)$, $\int_1^\infty y^{\beta/2-2}\,\mathrm{d}y = \frac{2}{2-\beta}$, and $\frac{1}{\pi^2}\iint_{[0,\pi)^2} \mathbf{1}_{\{|\sin(\theta_1-\theta_2)| \le \varepsilon\}}\,\mathrm{d}\theta_1\mathrm{d}\theta_2 = \frac{2\arcsin\varepsilon}{\pi} \le \varepsilon$ for $\varepsilon = 2\mathrm{e}^{-ms}$) gives
   $$\int_{\Gamma^2\backslash G^2} \varphi(g)\,\mathrm{d}\mu(g) \le 3^\beta \left(\frac{3}{\pi}\cdot\frac{2+\beta}{2-\beta}\cdot 484\mathrm{e}^{2s}\right)^{\!2} \cdot 2\mathrm{e}^{-ms} \ll_\beta \mathrm{e}^{-(m - 4)s}.$$
   Since $m \le K$ and $s \le \frac{c_{\mathrm{split}}}{K} t$, Proposition 2.9 bounds the error by $L\,\mathrm{e}^{-\frac{1}{2}c_{\mathrm{LMW}} t + (d_{\mathrm{S}} + 1)Ks} \le L\,\mathrm{e}^{-Ks} \le L\,\mathrm{e}^{-ms}$, yielding $\ll_{D,\kappa,\beta,x,C} L\,\mathrm{e}^{-(m - 4)s} \le L\,\mathrm{e}^{-(um - 9)s}$.
4. **Large-$s/t$ branch ($m > 9$, $\frac{c_{\mathrm{split}}}{K} t < s \le \frac{t}{1+\delta_0}$):** Let $\gamma \in \Gamma^2$ be a gap witness with $\rho(\gamma_j g_j) \le 11\mathrm{e}^s$ and $\Delta_2(\gamma g) \le \mathrm{e}^{-ms}$. Because $s \le \frac{t}{1+\delta_0}$ and $t \ge t_0(x, \delta_0)$, we have $\mathrm{e}^{t - s} > 11\max(x_1, x_2)^{1/2}$, which rules out both $c_j = 0$ ($\rho = x_j^{-1/2}\mathrm{e}^t$) and $d_j = 0$ ($\rho \ge x_j^{1/2}|\xi|\mathrm{e}^t \ge \mathrm{e}^t$), and gives $|d_j| \le 2 x_j L |c_j|$. Moreover, $\Delta_2(\gamma g) \le \mathrm{e}^{-ms} < 1$ implies $\left|\frac{d_1}{c_1 x_1} - \frac{d_2}{c_2 x_2}\right| \le \mathrm{e}^{-ms}\mathrm{e}^{-2t}$.
   - **Cost of non-shortest gap witnesses:** For any $\gamma_j \in \Gamma$ and $g_j \in G$, let $\tilde{\gamma}_j = \gamma_j(g)$ minimize $\rho(\tilde{\gamma}_j g_j) = \alpha_1(g_j)^{-1}$. Either $\tilde{\gamma}_j \in \Gamma_\infty \gamma_j$ (so $\alpha_1(g_j) = \rho(\gamma_j g_j)^{-1}$), or their primitive bottom rows are linearly independent, giving $1 \le |\det| \le \rho(\gamma_j g_j)\rho(\tilde{\gamma}_j g_j) = \rho(\gamma_j g_j)/\alpha_1(g_j)$, i.e., $\alpha_1(g_j) \le \rho(\gamma_j g_j)$. Hence unconditionally
     $$\alpha_1(g_j) \le \rho(\gamma_j g_j)^{-1} + \rho(\gamma_j g_j).$$
   - **Dyadic sum:** Decomposing $\frac{1}{2}\delta_j < \rho(\gamma_j g_j) \le \delta_j$ ($\mathrm{e}^{-t} \le \delta_j < 22\mathrm{e}^s$) and $C_j \le |c_j| < 2C_j$ ($1 \le C_j \le \delta_j \mathrm{e}^t$) gives $\alpha_2(g)^\beta \ll_\beta (\delta_1^{-\beta} + \delta_1^\beta)(\delta_2^{-\beta} + \delta_2^\beta)$ and $\xi$-measure $\le 2\mathrm{e}^{-t}\min(\delta_1/C_1, \delta_2/C_2) \le 2\mathrm{e}^{-t}(\delta_1\delta_2)^{1/2}(C_1 C_2)^{-1/2}$. Inserting our Lemma A bound for $|\mathcal{C}_{t, \mathrm{e}^{-ms}, L}(C_1, C_2)|$ (noting $\mathrm{e}^{-(1+2u)t}$ cancels $\mathrm{e}^{(1+2u)t}$ from the $C_j$-sum, correcting the sign typo in Eq. (5.17)) gives
     $$\ll_{\epsilon_2, \beta, x, C} \mathrm{e}^{-ums} L^{1+\epsilon_2} \mathrm{e}^{2\epsilon_2 t} \left(\sum_{\mathrm{e}^{-t}\le\delta_j<22\mathrm{e}^s}\!\bigl(\delta_j^{1+u-\beta+\epsilon_2} + \delta_j^{1+u+\beta+\epsilon_2}\bigr)\right)^{\!2} + (\text{same with } u \mapsto 1).$$
     Since $1 + u - \beta > 0$, the squared $\delta_j$-sum is $\ll_{\kappa,\beta} \mathrm{e}^{(2 + 2u + 2\beta + 2\epsilon_2)s}$. Choosing $\epsilon_2 := \frac{c_{\mathrm{split}}}{(D+4)K}$ (using the **outer** $K$, uniform across all $0 \le m \le K$) ensures $L^{\epsilon_2}\mathrm{e}^{2\epsilon_2(t+s)} \le \mathrm{e}^{\epsilon_2(D+4)t} = \mathrm{e}^{(c_{\mathrm{split}}/K)t} < \mathrm{e}^s$. Thus the exponent loss is at most $3 + 2u + 2\beta \le 9$ (since $u \le 1$, $\beta < 2$); for $\beta = 0$, the factor $(\delta_j^{-\beta} + \delta_j^\beta)$ drops to $1$, giving loss at most $3 + 2u \le 5$. $\square$

**Finite capped sum in Eq. (5.23) (Proposition 5.1$'$).** Restrict to $0 \le s \le \frac{t}{1+\delta_0}$, $t \ge t_0(x, \delta_0)$, $1 \le L \le \mathrm{e}^{Dt}$, $K \ge 1$. For $\mathcal{E}_{s,K}(2, 3, 1)$, Proposition 5.2$'$ with $m = K/2$ gives $\ll_{D,K} L\,\mathrm{e}^{-(\frac{u}{2}K - 11)s}$. For $\mathcal{E}_{s,K}(2, 3, 2)$, partition $(0, 1] = \bigsqcup_{m=0}^{K} I_m$ with $I_m := (\mathrm{e}^{-(m+1)s}, \mathrm{e}^{-ms}]$ for $0 \le m < K$ and tail bucket $I_K := (0, \mathrm{e}^{-Ks}]$. Every pair $(K_1, K_2)$ with $\Delta_{i3}(\gamma g) \in I_{K_i}$ and $\Delta_{23} \le \Delta_{13}$, $\Delta_{13}\Delta_{23} < \mathrm{e}^{-Ks}$ satisfies $0 \le K_1 \le K_2 \le K$ and $K_1 + K_2 \ge K - 1$. Applying Proposition 5.2$'$ with the **same** outer $K$ yields a uniform prefactor $C(D, K, \kappa, \beta, x, C)$ for all $0 \le m \le K$; summing over at most $(K+1)^2$ pairs absorbs $(K+1)^2$ into $\ll_{D,K}$ with **zero** exponent loss. Including $(10\mathrm{e}^s)^\beta \le 100\mathrm{e}^{2s}$ and $K_1 + K_2 \ge K - 1$ ($\le +u \le +1$) yields total loss $\le 9 + 2 + 1 = 12$. For $\mathcal{E}_{s,K}(2, 3, 3)$, the triangle inequality $\Delta_{12} \le \min(1, \Delta_{13} + \Delta_{23}) \le \min(1, 2\mathrm{e}^{-K_1 s}) \le \mathrm{e}^{-\max(0, K_1-1)s}$ holds for $s \ge \log 2$ (adding at most $+u \le +1$, total loss $\le 13$ independent of $K$ and $D$; for $0 \le s < \log 2$, Lemma 5.4 gives $\ll_K L\,\mathrm{e}^{-\mu K s}$ directly). All $18$ triples $(i, j, k)$ in Eq. (5.18) obey the same bound.

### 2.2 Strictly Subcritical 4-Factor Hölder Optimization & Full Eq. (4.41)–(4.48), (3.15) Margins

Let $u = \kappa^{-1} \in (\frac{3}{4}, 1]$ and pick a small subcriticality parameter $\sigma \in (0, \frac{1}{4})$. Set the **strictly subcritical** moment caps
$$B_1 := 2 - \sigma < 2, \qquad M_\sigma := 1 + u - \sigma < 1 + u.$$
For $\beta \in (1, M_\sigma)$ close to $1$ and any split threshold $r^* \in [\frac{1}{2}, 1]$:

- **Region 1 ($K_2 \le r^* K$, Eq. (5.24)):** Set $p := M_\sigma / \beta \in (1, 2)$, so $p\beta = M_\sigma < 1 + u$ (strictly subcritical) and the second factor has order $0 < 1 + u$. Retaining $K_1 \ge 0$, $K_1 + K_2 \ge K - 1$, $K_2 \le r^* K$ gives exponent coefficient (since $1 - \frac{2}{p} < 0$)
  $$f_1(r; \beta, \sigma) := u\left(\frac{(1 - r)\beta}{M_\sigma} + r\left(1 - \frac{\beta}{M_\sigma}\right)\right),$$
  which is strictly decreasing in $r$ for **all** $u \in (\frac{3}{4}, 1]$ (including $\kappa = 1$, since $2\beta > 2 - \sigma = M_\sigma$).
- **Region 2 ($r^* K < K_2 \le K$, Eq. (5.27)):** Factor $\alpha_2(\pi_2(g))^\beta = \alpha_1(g_1)^{\beta - c} \cdot [\alpha_1(g_3)^{\beta - c}] \cdot [\alpha_2(\pi_2(g))^c]$ with Hölder weights $(w_1, w_3, w_4)$ enforcing $\frac{\beta - c}{w_1} = B_1 < 2$, $\frac{\beta - c}{w_3} = M_\sigma < 1 + u$, and $\frac{c}{w_4} = M_\sigma < 1 + u$. Solving $w_1 + w_3 + w_4 = 1$ gives
  $$w_1 = 1 - \frac{\beta}{M_\sigma}, \qquad w_3 = \frac{B_1}{M_\sigma}\left(1 - \frac{\beta}{M_\sigma}\right), \qquad w_4 = \frac{\beta}{M_\sigma} - w_3, \qquad c = M_\sigma w_4.$$
  For all $u \in (\frac{3}{4}, 1]$, $\sigma > 0$ small, and $\beta > 1$ close to $1$: (i) $w_1, w_3 > 0$ since $\beta < M_\sigma$; (ii) $w_4 > 0$ since $\frac{B_1 M_\sigma}{B_1 + M_\sigma} \le \frac{B_1}{2} = 1 - \frac{\sigma}{2} < 1 < \beta$ (even at $\kappa = 1$!); and (iii) $w_3 \ge w_4$ since $2 B_1 M_\sigma - \beta(2B_1 + M_\sigma) \to 3u - 1 > \frac{5}{4} > 0$. Using Lemma H on $g_1$ (order $B_1 < 2$) and Proposition 5.2$'$ on $\pi_1(g)$ (with $\alpha_1(g_3) \le (2/\sqrt{3})^{1/2}\alpha_2(\pi_1(g))$, order $M_\sigma < 1 + u$) and $\pi_2(g)$ (order $M_\sigma < 1 + u$) gives
  $$f_2(r; \beta, \sigma) := u\bigl((1 - r)w_4 + r w_3\bigr),$$
  which is nondecreasing (strictly increasing for $\kappa > 1$) in $r$.

At $\kappa = 1$ ($u = 1$), $B_1 = M_\sigma = 2 - \sigma$ gives $r^* = 1$ and $\mu(1, \beta, \sigma) = 1 - \frac{\beta}{2-\sigma} \to \frac{1}{2} > \frac{1}{3}$ (Region 1 already covers all $0 \le K_2 \le K$). For $\kappa \in (1, \frac{4}{3})$, $f_1(\frac{1}{2}) > f_2(\frac{1}{2})$ and $f_1(1) < f_2(1)$ give a unique crossover $r^*(\kappa, \beta, \sigma) \in (\frac{1}{2}, 1)$ with common value $\mu(\kappa, \beta, \sigma) = f_1(r^*) = f_2(r^*) \le \frac{u}{2}$ (so $k = 1$ is dominated too). As $(\beta, \sigma) \to (1^+, 0^+)$, $r^* \to \frac{2}{3-u}$ and
$$\mu(\kappa, \beta, \sigma) \longrightarrow \mu^*(u) = \frac{u}{3 - u} = \frac{1}{3\kappa - 1} > \frac{1}{3} \qquad \forall\, \kappa \in \left[1, \tfrac{4}{3}\right).$$

**Margins in Eqs. (4.41)–(4.48), Eq. (4.39), and the extra dyadic windows of Eq. (3.15).** Given any $\kappa \in [1, \frac{4}{3})$, $0 \le \theta < \frac{3}{2\kappa} - 1$, and $0 < \tau < \frac{1}{\kappa+1}$:
1. **Eq. (3.15) dyadic windows:** Set $\theta' := \frac{1}{2}\bigl(\theta + (\frac{3}{2\kappa} - 1)\bigr)$ and $\theta_0 := \frac{1}{2}(\theta' - \theta) > 0$. Then $\theta + \theta_0 < \theta' < \frac{3}{2\kappa} - 1$, so for all sufficiently large $M$ every dyadic window $2^k L \le |\xi| \le 2^{k+1} L$ ($2^k \le \mathrm{e}^{\theta_0 t}$) satisfies $1 \le L_k := 2^{k+1} L \le 2 M^{1+\theta+\theta_0} \le M^{1+\theta'}$ and is covered by Theorem 1.3 at $\theta'$; the tail $|\xi| > L\mathrm{e}^{\theta_0 t}$ is controlled by $\alpha_3(g_0 n(\xi) a(t)) \ll \mathrm{e}^{3t}$ and Schwartz decay $|\hat\psi(\frac{\xi}{2L})| \ll (1 + |\xi|/L)^{-A}$ with $A > 3\beta/\theta_0 + 2$.
2. **Eq. (4.41)–(4.43):** In Eq. (4.41), iterating Eq. (4.20) (or Eq. (4.37) with $+\epsilon$ retained) yields exponent $\bigl((3\beta - 2 + \epsilon)\delta^{-1} + (3\beta + \epsilon)\bigr) s_{m+1}$. In Eq. (4.42), $t' := s_m' = s_1 + \cdots + s_m \ge s_m = (1+\delta) s_{m+1}$ gives $s_{m+1} \le t'/(1+\delta)$, and $s_m' \ge s_1 > \frac{\delta}{1+\delta}\log M \ge t_0(x, \delta)$ for sufficiently large $M$, with $10L_k \le \mathrm{e}^{D' t'}$ for $D' = (1+\theta')(\delta^{-1}+1)+2$. Restricted Proposition 5.1$'$ therefore applies with total loss $\le 13 + 3\beta + \epsilon \le 18$, independent of $K, \delta, D'$.
3. **Eqs. (4.44)–(4.48) and (4.39):** At $(\beta, \sigma, \epsilon, \eta, \epsilon') = (1, 0, 0, 0, 0)$, all three gaps are strictly positive: $3 - (3\kappa - 1) = 4 - 3\kappa > 0$, $3 - 2(1+\theta')\kappa = \frac{3}{2} - (1+\theta)\kappa > 0$, and $(1-\tau) - \frac{\kappa}{\kappa+1} = \frac{1}{\kappa+1} - \tau > 0$. By continuity, choosing $\sigma, \epsilon, \eta, \epsilon' > 0$ small and $\beta > 1$ close to $1$ gives simultaneously
   $$\max\!\left\{\frac{3\beta - 2 + \epsilon}{\mu(\kappa, \beta, \sigma)},\; 2(1+\theta')\kappa\right\} < 3(1-\epsilon)(2-\beta) \qquad\text{and}\qquad (3\beta-2)\!\left(\frac{\kappa}{\kappa+1}+\eta\right)+\epsilon' \le 1-\tau.$$
   Picking $c$ strictly between the LHS and RHS (satisfying Eq. (4.44), Lemma 4.9 / Eq. (4.46), and Eq. (4.48)), setting $\delta = c/K$, and choosing $K$ sufficiently large beats the $K$-independent loss $13$ (and $18$) in Eqs. (4.45) and (4.49).

| Method | Exponent $u(\kappa)$ | Exact algebraic $\kappa_0$ | 80-dps `mpmath.iv` enclosure |
|---|---|---|---|
| KMW `2601.03209v2` Sec. 5.2 ($K_1\ge 0$ fix) | $\kappa^{-2}$ | $\sqrt{(\sqrt{13}-1)/2}$ | `[1.1413919737460898..., 1.1413919737460898...]` |
| KMW Lemma 5.3 + 4-factor $\Gamma^1$ Hölder | $\kappa^{-2}$ | $2/\sqrt{3}$ | `[1.1547005383792515..., 1.1547005383792515...]` |
| Strengthened Lemma 5.3 + KMW Sec. 5.2 | $\kappa^{-1}$ | $(\sqrt{13}-1)/2$ | `[1.3027756377319946..., 1.3027756377319946...]` |
| **Strengthened Lemma 5.3 + 4-factor $\Gamma^1$ Hölder** | $\kappa^{-1}$ | **$4/3$** | **`[1.3333333333333333..., 1.3333333333333333...]`** |

Certified strictly subcritical rational witnesses (`data/analytic_certs.json`, schema `pc2090-analytic-certs/2`):

| Witness | $\kappa$ | $\sigma$ | $\beta$ | $B_1<2$ | $M_\sigma<1+u$ | $\theta,\theta_0,\theta'$ ($\theta_{\max}$) | $\mu$ (`>1/3`) | `(4.44)`/`(4.46)` LHS | `(4.48)` RHS | $K_{\min}$ (loss $13$) | `(4.39)` $\le 1-\tau$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `k1_th0` | $1$ | $1/100$ | $101/100$ | $1.99$ | $1.99$ | $0, 1/8, 1/4$ ($1/2$) | $98/199\approx 0.4925$ | $2.1118 / 2.5000$ | $2.9403$ | $45$ | $0.5353 \le 0.55$ |
| `k1_th9_20` | $1$ | $1/1000$ | $1001/1000$ | $1.999$ | $1.999$ | $9/20, 1/80, 19/40$ ($1/2$) | $998/1999\approx 0.4992$ | $2.0110 / 2.9500$ | $2.9940$ | $29$ | $0.5035 \le 0.51$ |
| `k133_th1_10` | $133/100$ | $1/10000$ | $10001/10000$ | $1.9999$ | $1.75178$ | $1/10, 9/1330, 151/1330$ ($17/133$) | $999800/2989867\approx 0.3344$ | $2.9917 / 2.9620$ | $2.9994$ | $10049$ | $0.5730 \le 0.58$ |

A 9-point exact rational feasibility grid across $\kappa \in [1, 1.333]$ with $\theta = 0.9\,\theta_{\max}$ and $\tau = 0.9/(\kappa+1)$ passes every strict inequality with positive margin.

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
├── verify.py                        # Strict verifier (refuses python3 -O) + 28 tamper tests
├── check_output.txt                 # Captured Slurm verification output
├── src/
│   ├── box3d_paircorr.cpp           # Zero-dep ISO C++17 high-precision benchmark engine
│   ├── build_analytic_certs.py      # SymPy + 80-dps mpmath.iv analytic certificate builder
│   └── build_primary_audit.py       # Primary-source audit builder (calc vs manual split)
├── data/
│   ├── analytic_certs.json          # Certified identities, Prop. 5.2', subcritical witnesses
│   ├── primary_sources_audit.json   # 7 checked_by_calculation / 8 manual_reading_only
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
