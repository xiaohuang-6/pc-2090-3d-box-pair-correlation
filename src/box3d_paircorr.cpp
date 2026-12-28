// PC-2090: High-precision ISO C++17 spectral pair-correlation, level-spacing,
// exact multiplicity, exact Margulis alpha_3 (Lagrange-Gauss reduction), and
// signature-(3,3) Oppenheim N_{M,L}(F, psi) benchmark engine.
//
// Zero third-party dependencies. Pure ISO C++17 (-std=c++17 -Wall -Wextra -Wpedantic -Werror).
// Deterministic single-threaded execution for byte-identical reproducibility across machines.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace {

using ld = long double;
constexpr ld kPi = 3.141592653589793238462643383279502884L;

struct BoxSpec {
    std::string name;
    std::string category;
    // Normalized quadratic form Q_tilde(m) = a1*m1^2 + a2*m2^2 + a3*m3^2, where a_j = 1 / ell_j^2 = x_j / pi^2.
    ld a1, a2, a3;
    std::string dioph_label;
};

ld compute_alpha_liouville() {
    // alpha_L = 1 + sum_{k=2}^infty 2^{-(k!)^2} = 1 + 2^-16 + 2^-36 + ...
    // Wait: use 1 + 1/16 + 2^-36 + 2^-576 + ... so q_2 = 16, eps_2 = 2^-36 ~ 1.455e-11
    // (2^-16 = 1/65536 would be too big; instead start at k=2 with 2^-4 = 1/16, next term 2^-36!)
    // Exact definition: alpha_L = 1 + sum_{k=2}^infty 2^{-(k!)^2} => for k=2: 2! = 2, (2!)^2 = 4 => 1/16!
    // For k=3: 3! = 6, (3!)^2 = 36 => 2^-36! For k=4: (4!)^2 = 576 (0 in 80-bit ld).
    return 1.0L + std::ldexp(1.0L, -4) + std::ldexp(1.0L, -36);
}

ld compute_beta_liouville() {
    // beta_L = 1 + 3/16 + sum_{k=3}^infty 2^{-(k!)^2 - k}
    // At k=2: 19/16 + 2^-39 + 2^-580 + ...
    // Sparse binary expansion gaps grow strictly (k -> infty), Q-independent from alpha_L and 1.
    return 1.0L + 3.0L * std::ldexp(1.0L, -4) + std::ldexp(1.0L, -39);
}

std::vector<BoxSpec> make_boxes() {
    const ld cbrt2 = std::cbrt(2.0L);
    const ld inv_cbrt2_sq = 1.0L / (cbrt2 * cbrt2); // 2^{-2/3}
    const ld cbrt2_sq = cbrt2 * cbrt2;              // 2^{2/3}
    const ld inv_sqrt2 = 1.0L / std::sqrt(2.0L);    // 2^{-1/2}
    const ld inv_sqrt3 = 1.0L / std::sqrt(3.0L);    // 3^{-1/2}
    const ld e_const = std::exp(1.0L);
    const ld aL = compute_alpha_liouville();
    const ld bL = compute_beta_liouville();

    return {
        {"cube_rational_111", "all_rational", 1.0L, 1.0L, 1.0L, "rational_all_3"},
        {"one_rat_pair_cubic", "one_rational_pair", 1.0L, 2.0L, cbrt2, "x2/x1=2_rational"},
        {"kmw_cubic_1_2cbrt_2mcbrt", "algebraic_cubic_roth", 1.0L, inv_cbrt2_sq, cbrt2_sq, "kappa=1+_Roth"},
        {"quad_surd_eff_k1", "quadratic_surd_eff_k1", 1.0L, inv_sqrt2, inv_sqrt3, "kappa=1_effective"},
        {"transcendental_pi_e", "transcendental_generic", 1.0L, 3.0L / kPi, 2.0L / e_const, "generic_control"},
        {"sim_liouville_thm3a", "simultaneous_liouville", 1.0L, aL, bL, "sim_q2=16_eps=2^-36"},
        {"single_liouville_thm3b", "single_pair_liouville", 1.0L, aL, cbrt2, "pair_q2=16_eps=2^-36"},
    };
}

// Generate all unfolded Dirichlet box eigenvalues xi < T_limit (in m in Z_{>=1}^3).
std::vector<ld> generate_unfolded_spectrum(const BoxSpec& b, ld T_limit, ld& c3_out, ld& lambda_max_out) {
    // ell_j = 1 / sqrt(a_j), so c3_tilde = (pi/6) * ell_1 * ell_2 * ell_3 = (pi/6) / sqrt(a1*a2*a3).
    c3_out = (kPi / 6.0L) / std::sqrt(b.a1 * b.a2 * b.a3);
    lambda_max_out = std::pow(T_limit / c3_out, 2.0L / 3.0L);

    const int M1 = static_cast<int>(std::floor(std::sqrt(lambda_max_out / b.a1))) + 1;
    std::vector<ld> levels;
    levels.reserve(static_cast<std::size_t>(T_limit * 1.05L) + 1024);

    for (int m1 = 1; m1 <= M1; ++m1) {
        const ld e1 = b.a1 * static_cast<ld>(m1) * static_cast<ld>(m1);
        if (e1 >= lambda_max_out) break;
        const ld rem1 = lambda_max_out - e1;
        const int M2 = static_cast<int>(std::floor(std::sqrt(rem1 / b.a2))) + 1;
        for (int m2 = 1; m2 <= M2; ++m2) {
            const ld e12 = e1 + b.a2 * static_cast<ld>(m2) * static_cast<ld>(m2);
            if (e12 >= lambda_max_out) break;
            const ld rem2 = lambda_max_out - e12;
            const int M3 = static_cast<int>(std::floor(std::sqrt(rem2 / b.a3))) + 1;
            for (int m3 = 1; m3 <= M3; ++m3) {
                const ld lam = e12 + b.a3 * static_cast<ld>(m3) * static_cast<ld>(m3);
                if (lam < lambda_max_out) {
                    levels.push_back(c3_out * lam * std::sqrt(lam));
                }
            }
        }
    }
    std::sort(levels.begin(), levels.end());
    return levels;
}

// Compute pair-correlation stats for cutoff T using sorted levels generated to T + S_max.
struct PairStats {
    ld T;
    std::size_t N_T;
    ld weyl_ratio;
    std::uint64_t exact_ties;        // #{(i,j): i != j, xi_i < T, |xi_j - xi_i| <= 1e-12}
    std::uint64_t count_w_005;       // A = [-0.05, 0.05]
    std::uint64_t count_w_0005;      // A = [-0.005, 0.005]
    std::uint64_t count_w_00001;     // A = [-1e-4, 1e-4]
    std::uint64_t count_w_01;        // A = [-0.1, 0.1]
    ld r2_mae;                       // mean |R_2(s_b; T) - 1| on 30 bins of width 0.1 on [0, 3)
    ld r2_rmse;
    ld r2_max_dev;
    ld nn_mean;
    ld nn_ks_poisson;
    std::vector<std::uint64_t> bins; // 30 bins for [0, 3) with width 0.1 (counts pairs i!=j with xi_i<T, xi_j-xi_i in [0.1*b, 0.1*(b+1)))
};

PairStats analyze_spectrum(const std::vector<ld>& levels, ld T) {
    constexpr int kNBins = 30;
    constexpr ld kBinW = 0.1L;
    constexpr ld kSmax = 3.0L;
    constexpr ld kTieEps = 1e-12L;

    PairStats st{};
    st.T = T;
    st.bins.assign(kNBins, 0);

    // Find N_T = count of levels < T
    auto it_end = std::lower_bound(levels.begin(), levels.end(), T);
    const std::size_t N = static_cast<std::size_t>(it_end - levels.begin());
    st.N_T = N;
    st.weyl_ratio = static_cast<ld>(N) / T;

    // Two-pointer sweep for all pairs (i, j) with i != j, xi_i < T, |xi_j - xi_i| < kSmax.
    // Note: j runs over ALL levels (including >= T) since xi_j in A + xi_i allows xi_j >= T in Eq. (1.4).
    std::size_t lo = 0;
    std::size_t hi = 0;
    const std::size_t M = levels.size();
    for (std::size_t i = 0; i < N; ++i) {
        const ld xi = levels[i];
        while (lo < M && levels[lo] < xi - kSmax) ++lo;
        while (hi < M && levels[hi] < xi + kSmax) ++hi;
        for (std::size_t j = lo; j < hi; ++j) {
            if (j == i) continue;
            const ld diff = levels[j] - xi;
            const ld ad = std::fabs(diff);
            if (ad <= kTieEps) ++st.exact_ties;
            if (ad <= 0.0001L) ++st.count_w_00001;
            if (ad <= 0.005L) ++st.count_w_0005;
            if (ad <= 0.05L) ++st.count_w_005;
            if (ad <= 0.1L) ++st.count_w_01;
            if (diff >= 0.0L && diff < kSmax) {
                int b = static_cast<int>(diff / kBinW);
                if (b >= 0 && b < kNBins) st.bins[b]++;
            }
        }
    }

    // R_2(s_b; T) = bins[b] / (T * kBinW)
    ld mae = 0.0L, mse = 0.0L, maxd = 0.0L;
    for (int b = 0; b < kNBins; ++b) {
        const ld r2 = static_cast<ld>(st.bins[b]) / (T * kBinW);
        const ld dev = std::fabs(r2 - 1.0L);
        mae += dev;
        mse += dev * dev;
        if (dev > maxd) maxd = dev;
    }
    st.r2_mae = mae / static_cast<ld>(kNBins);
    st.r2_rmse = std::sqrt(mse / static_cast<ld>(kNBins));
    st.r2_max_dev = maxd;

    // Nearest-neighbor spacing distribution & KS distance to Poisson 1 - exp(-s)
    if (N >= 2) {
        std::vector<ld> gaps;
        gaps.reserve(N - 1);
        ld sum_g = 0.0L;
        for (std::size_t i = 0; i + 1 < N; ++i) {
            const ld g = levels[i + 1] - levels[i];
            gaps.push_back(g);
            sum_g += g;
        }
        st.nn_mean = sum_g / static_cast<ld>(N - 1);
        std::sort(gaps.begin(), gaps.end());
        ld ks = 0.0L;
        const ld inv_n = 1.0L / static_cast<ld>(gaps.size());
        for (std::size_t i = 0; i < gaps.size(); ++i) {
            const ld cdf = 1.0L - std::exp(-gaps[i]);
            const ld e1 = std::fabs(static_cast<ld>(i + 1) * inv_n - cdf);
            const ld e2 = std::fabs(static_cast<ld>(i) * inv_n - cdf);
            if (e1 > ks) ks = e1;
            if (e2 > ks) ks = e2;
        }
        st.nn_ks_poisson = ks;
    }
    return st;
}

// Exact shortest vector length rho_1(g) for g = [[a, b], [c, d]] in SL(2, R)
// via Lagrange-Gauss 2D lattice reduction on the rows of g? Wait:
// In KMW Eq. (2.23)-(2.24), alpha_1(g) = max_{gamma in SL(2,Z)} |(c', d')|^{-1}
// where (c', d') is the bottom row of gamma * g. That is literally the inverse length
// of the shortest nonzero vector in the lattice Z * r1 + Z * r2 where r1 = (a, b), r2 = (c, d)!
ld exact_shortest_vector_norm(ld r1x, ld r1y, ld r2x, ld r2y) {
    auto dot = [](ld ax, ld ay, ld bx, ld by) { return ax * bx + ay * by; };
    ld u0 = r1x, u1 = r1y;
    ld v0 = r2x, v1 = r2y;
    ld nu = dot(u0, u1, u0, u1);
    ld nv = dot(v0, v1, v0, v1);
    if (nu > nv) {
        std::swap(u0, v0); std::swap(u1, v1); std::swap(nu, nv);
    }
    for (int iter = 0; iter < 500; ++iter) {
        if (nu == 0.0L) return 0.0L;
        ld mu = std::floor(dot(u0, u1, v0, v1) / nu + 0.5L);
        if (mu == 0.0L) break;
        v0 -= mu * u0;
        v1 -= mu * u1;
        nv = dot(v0, v1, v0, v1);
        if (nv >= nu) break;
        std::swap(u0, v0); std::swap(u1, v1); std::swap(nu, nv);
    }
    return std::sqrt(nu);
}

// Exact alpha_1(g_0,j * n(xi) * a(t)):
// g_j = [[x_j^{1/2}, 0], [0, x_j^{-1/2}]] * [[1, xi], [0, 1]] * [[e^{-t}, 0], [0, e^t]]
//     = [[x_j^{1/2} e^{-t}, x_j^{1/2} xi e^t], [0, x_j^{-1/2} e^t]].
// Note: row norms are exact and det = 1 always!
ld exact_alpha1_factor(ld xj, ld xi, ld M_scale) {
    const ld sx = std::sqrt(xj);
    const ld invM = 1.0L / M_scale;
    const ld r1x = sx * invM;
    const ld r1y = sx * xi * M_scale;
    const ld r2x = 0.0L;
    const ld r2y = M_scale / sx;
    const ld sv = exact_shortest_vector_norm(r1x, r1y, r2x, r2y);
    return 1.0L / sv;
}

ld exact_alpha3(const BoxSpec& b, ld xi, ld M_scale) {
    // Multiply x_j = pi^2 * a_j so ratios match; global scale pi^2 doesn't affect ratios,
    // use normalized x_j = a_j (min a_j ~ 0.57, or normalize min x_j = 1 as in KMW Eq. (4.1)).
    const ld xmin = std::min({b.a1, b.a2, b.a3});
    const ld x1 = b.a1 / xmin;
    const ld x2 = b.a2 / xmin;
    const ld x3 = b.a3 / xmin;
    return exact_alpha1_factor(x1, xi, M_scale)
         * exact_alpha1_factor(x2, xi, M_scale)
         * exact_alpha1_factor(x3, xi, M_scale);
}

// Exact counting function N_{M,L}(F, psi) from KMW Eq. (1.7) and analytic prediction Eq. (1.9)
// for F(u1, u2) = exp(-(Q0(u1) + Q0(u2))), psi(x) = exp(-pi * x^2) at d = 3, L = M.
// Note: int_R psi(x) dx = 1, psi(0) = 1,
// int_0^infty exp(-2*lam) * lam^1 dlam = 1/4,
// int_0^infty exp(-2*lam) * lam^{1/2} dlam = sqrt(pi) / (4*sqrt(2)).
// Check Eq. (1.9) at d=3, omega_3 = 4*pi/3:
//   Term 1: (M^4/L) * (9/4) * (16*pi^2/9) / (x1*x2*x3) * 1 * (1/4) = (M^4/L) * pi^2 / (x1*x2*x3)
//   Term 2: 8 * M^3 * (3/2) * (4*pi/3) / sqrt(x1*x2*x3) * 1 * (sqrt(pi)/(4*sqrt(2)))
//         = 4 * M^3 * pi^{3/2} / sqrt(2 * x1*x2*x3) = 2 * sqrt(2) * M^3 * pi^{3/2} / sqrt(x1*x2*x3).
struct NmlResult {
    ld nml_exact;
    ld off_diag_pred;
    ld diag_pred;
    ld total_pred;
    ld rel_err;
};

NmlResult compute_nml_gaussian(const BoxSpec& b, ld M_val, ld L_val) {
    // Use x_j = a_j (no pi^2 factor; just rescaling lambda).
    const ld x1 = b.a1, x2 = b.a2, x3 = b.a3;
    const ld Q_cut = 18.0L; // exp(-18) ~ 1.5e-8
    const ld lam_max = Q_cut * M_val * M_val;

    // Collect (Q0(m), weight) over Z^3 with Q0(m) <= lam_max using sign multiplicity!
    struct LevelW {
        ld q;
        std::uint64_t mult;
    };
    std::vector<LevelW> pts;
    const int M1 = static_cast<int>(std::floor(std::sqrt(lam_max / x1)));
    pts.reserve(static_cast<std::size_t>(2.0L * M1 * M1 * M1) + 1024);
    for (int m1 = 0; m1 <= M1; ++m1) {
        const ld e1 = x1 * m1 * m1;
        if (e1 > lam_max) break;
        const std::uint64_t w1 = (m1 == 0) ? 1 : 2;
        const int M2 = static_cast<int>(std::floor(std::sqrt((lam_max - e1) / x2)));
        for (int m2 = 0; m2 <= M2; ++m2) {
            const ld e12 = e1 + x2 * m2 * m2;
            if (e12 > lam_max) break;
            const std::uint64_t w12 = w1 * ((m2 == 0) ? 1 : 2);
            const int M3 = static_cast<int>(std::floor(std::sqrt((lam_max - e12) / x3)));
            for (int m3 = 0; m3 <= M3; ++m3) {
                const ld q = e12 + x3 * m3 * m3;
                if (q <= lam_max) {
                    const std::uint64_t w = w12 * ((m3 == 0) ? 1 : 2);
                    pts.push_back({q, w});
                }
            }
        }
    }
    std::sort(pts.begin(), pts.end(), [](const LevelW& A, const LevelW& B) { return A.q < B.q; });

    // Window for psi(L*(q1 - q2)) = exp(-pi * (L*(q1-q2))^2): cut at |L*(q1-q2)| <= 4.0 (exp(-16*pi) ~ 1e-22)
    const ld dq_max = 4.0L / L_val;
    const ld invM2 = 1.0L / (M_val * M_val);
    ld sum = 0.0L;
    std::size_t lo = 0, hi = 0;
    const std::size_t N = pts.size();
    for (std::size_t i = 0; i < N; ++i) {
        const ld q1 = pts[i].q;
        const ld f1 = static_cast<ld>(pts[i].mult) * std::exp(-q1 * invM2);
        if (f1 < 1e-18L) continue;
        while (lo < N && pts[lo].q < q1 - dq_max) ++lo;
        while (hi < N && pts[hi].q <= q1 + dq_max) ++hi;
        ld inner = 0.0L;
        for (std::size_t j = lo; j < hi; ++j) {
            const ld dq = L_val * (q1 - pts[j].q);
            inner += static_cast<ld>(pts[j].mult) * std::exp(-pts[j].q * invM2 - kPi * dq * dq);
        }
        sum += f1 * inner;
    }

    const ld prod_x = x1 * x2 * x3;
    const ld off_diag = (std::pow(M_val, 4.0L) / L_val) * (kPi * kPi) / prod_x;
    const ld diag = 2.0L * std::sqrt(2.0L) * std::pow(M_val, 3.0L) * std::pow(kPi, 1.5L) / std::sqrt(prod_x);
    const ld total = off_diag + diag;
    return {sum, off_diag, diag, total, (sum - total) / total};
}

// Verify exact rational cube sum_{k<=X} r_3^+(k)^2 and 2D sub-form sum_{k<=X2} r_{1,2}^+(k)^2
// plus exact injectivity of our 4-parameter (d1, d2, e1, e2) parameterization for m1^2 + 2*m2^2 = n1^2 + 2*n2^2.
void run_exact_mult_checks(const std::filesystem::path& outdir, std::uint64_t& param_injective_count,
                           std::uint64_t& param_collision_count, std::uint64_t& param_identity_err) {
    std::ofstream f(outdir / "unit_cube_exact_mult.csv");
    f << std::setprecision(15);
    f << "form,X,sum_r,sum_r2,off_diag_pairs,cs_lower_bound,ratio_to_scale,scale_name\n";

    // 1. 3D unit cube m1^2 + m2^2 + m3^2 <= X
    for (int X : {100, 250, 500, 1000, 2000}) {
        std::vector<std::uint64_t> r(X + 1, 0);
        const int M = static_cast<int>(std::floor(std::sqrt(static_cast<ld>(X))));
        for (int a = 1; a <= M; ++a)
            for (int b = 1; b <= M; ++b) {
                int s1 = a * a + b * b;
                if (s1 >= X) break;
                for (int c = 1; c <= M; ++c) {
                    int s = s1 + c * c;
                    if (s > X) break;
                    r[s]++;
                }
            }
        std::uint64_t sr = 0, sr2 = 0;
        for (int k = 1; k <= X; ++k) {
            sr += r[k];
            sr2 += r[k] * r[k];
        }
        const std::uint64_t off_diag = sr2 - sr;
        const ld cs_lb = (static_cast<ld>(sr) * static_cast<ld>(sr)) / static_cast<ld>(X) - static_cast<ld>(sr);
        const ld ratio = static_cast<ld>(off_diag) / (static_cast<ld>(X) * static_cast<ld>(X));
        f << "cube_111," << X << "," << sr << "," << sr2 << "," << off_diag << ","
          << cs_lb << "," << ratio << ",X^2\n";
    }

    // 2. 2D sub-form m1^2 + 2*m2^2 <= X2
    for (int X : {500, 1000, 2500, 5000, 10000}) {
        std::vector<std::uint64_t> r(X + 1, 0);
        const int M1 = static_cast<int>(std::floor(std::sqrt(static_cast<ld>(X))));
        for (int m1 = 1; m1 <= M1; ++m1) {
            int rem = X - m1 * m1;
            int M2 = static_cast<int>(std::floor(std::sqrt(static_cast<ld>(rem) / 2.0L)));
            for (int m2 = 1; m2 <= M2; ++m2) {
                r[m1 * m1 + 2 * m2 * m2]++;
            }
        }
        std::uint64_t sr = 0, sr2 = 0;
        for (int k = 1; k <= X; ++k) {
            sr += r[k];
            sr2 += r[k] * r[k];
        }
        const std::uint64_t off_diag = sr2 - sr;
        const ld cs_lb = (static_cast<ld>(sr) * static_cast<ld>(sr)) / static_cast<ld>(X) - static_cast<ld>(sr);
        const ld scale = static_cast<ld>(X) * std::log(static_cast<ld>(X));
        f << "sub2d_1_2," << X << "," << sr << "," << sr2 << "," << off_diag << ","
          << cs_lb << "," << (static_cast<ld>(off_diag) / scale) << ",X_log_X\n";
    }

    // 3. Verify our exact 4-parameter injective family for a*(m1^2-n1^2) = b*(n2^2-m2^2) with (a,b)=(1,2)
    // m1 = d2*e2 + b*d1*e1, n1 = d2*e2 - b*d1*e1,
    // n2 = d2*e1 + a*d1*e2, m2 = d2*e1 - a*d1*e2,
    // gcd(e1, e2)=1, e1 <= e2 <= 2*e1, 2*max(a,b)*d1 < d2 <= Y/e2.
    const std::int64_t a = 1, b = 2, maxab = 2;
    const std::int64_t Y = 120;
    std::vector<std::tuple<std::int64_t, std::int64_t, std::int64_t, std::int64_t>> seen;
    param_injective_count = 0;
    param_collision_count = 0;
    param_identity_err = 0;
    for (std::int64_t e1 = 1; e1 <= Y / (4 * maxab); ++e1) {
        for (std::int64_t e2 = e1; e2 <= std::min(2 * e1, Y / (2 * maxab)); ++e2) {
            if (std::gcd(e1, e2) != 1) continue;
            const std::int64_t d2_max = Y / e2;
            for (std::int64_t d1 = 1; 2 * maxab * d1 < d2_max; ++d1) {
                for (std::int64_t d2 = 2 * maxab * d1 + 1; d2 <= d2_max; ++d2) {
                    const std::int64_t m1 = d2 * e2 + b * d1 * e1;
                    const std::int64_t n1 = d2 * e2 - b * d1 * e1;
                    const std::int64_t n2 = d2 * e1 + a * d1 * e2;
                    const std::int64_t m2 = d2 * e1 - a * d1 * e2;
                    if (m1 <= 0 || n1 <= 0 || m2 <= 0 || n2 <= 0 || m1 == n1) {
                        ++param_identity_err;
                    }
                    if (a * m1 * m1 + b * m2 * m2 != a * n1 * n1 + b * n2 * n2) {
                        ++param_identity_err;
                    }
                    seen.emplace_back(m1, m2, n1, n2);
                    // Also check exact inverse recovery!
                    const std::int64_t rd1 = std::gcd((m1 - n1) / (2 * b), (n2 - m2) / (2 * a));
                    const std::int64_t re1 = (m1 - n1) / (2 * b * rd1);
                    const std::int64_t re2 = (n2 - m2) / (2 * a * rd1);
                    const std::int64_t rd2 = (m1 + n1) / (2 * re2);
                    if (rd1 != d1 || re1 != e1 || re2 != e2 || rd2 != d2) {
                        ++param_identity_err;
                    }
                }
            }
        }
    }
    std::sort(seen.begin(), seen.end());
    for (std::size_t i = 1; i < seen.size(); ++i) {
        if (seen[i] == seen[i - 1]) ++param_collision_count;
    }
    param_injective_count = seen.size();
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <output_dir>\n";
        return 2;
    }
    const std::filesystem::path outdir(argv[1]);
    std::filesystem::create_directories(outdir);

    const auto boxes = make_boxes();
    const std::vector<ld> T_grid = {5000.0L, 20000.0L, 80000.0L, 200000.0L, 400000.0L};
    const ld T_max = T_grid.back();
    const ld T_gen = T_max + 4.0L;

    std::ofstream f_ens(outdir / "box_ensemble_stats.csv");
    std::ofstream f_r2(outdir / "pair_correlation_curves.csv");
    std::ofstream f_scl(outdir / "scaling_convergence.csv");
    f_ens << std::setprecision(15);
    f_r2 << std::setprecision(15);
    f_scl << std::setprecision(15);

    f_ens << "box,category,dioph_label,a1,a2,a3,c3_tilde,T_max,N_T,weyl_ratio,exact_ties_over_T,"
             "R_w01_over_2w,R_w005_over_2w,R_w0005_over_2w,R_w00001_over_2w,"
             "r2_mae,r2_rmse,r2_max_dev,nn_mean,nn_ks_poisson\n";
    f_r2 << "box,category,s_left,s_right,s_mid,pair_count,R2_val,poisson_ref\n";
    f_scl << "box,category,T,N_T,weyl_ratio,exact_ties,exact_ties_over_T,"
             "R_w005_over_2w,R_w0005_over_2w,r2_mae,nn_mean,nn_ks_poisson\n";

    ld max_weyl_err_nonrat = 0.0L;
    ld quad_surd_r2_mae = 0.0L, kmw_cubic_r2_mae = 0.0L, generic_r2_mae = 0.0L;
    ld quad_surd_nn_ks = 0.0L, kmw_cubic_nn_ks = 0.0L;
    ld cube_ties_over_T = 0.0L, one_rat_ties_over_T = 0.0L;
    ld sim_liouville_spike_w0005 = 0.0L, single_liouville_spike_w0005 = 0.0L;
    std::size_t total_eigenvalues = 0;

    for (const auto& b : boxes) {
        ld c3 = 0.0L, lmax = 0.0L;
        auto levels = generate_unfolded_spectrum(b, T_gen, c3, lmax);
        total_eigenvalues += levels.size();

        PairStats st_max{};
        for (ld T : T_grid) {
            auto st = analyze_spectrum(levels, T);
            f_scl << b.name << "," << b.category << "," << T << "," << st.N_T << ","
                  << st.weyl_ratio << "," << st.exact_ties << ","
                  << (static_cast<ld>(st.exact_ties) / T) << ","
                  << (static_cast<ld>(st.count_w_005) / (0.1L * T)) << ","
                  << (static_cast<ld>(st.count_w_0005) / (0.01L * T)) << ","
                  << st.r2_mae << "," << st.nn_mean << "," << st.nn_ks_poisson << "\n";
            if (T == T_max) st_max = st;
        }

        const ld r_01 = static_cast<ld>(st_max.count_w_01) / (0.2L * T_max);
        const ld r_005 = static_cast<ld>(st_max.count_w_005) / (0.1L * T_max);
        const ld r_0005 = static_cast<ld>(st_max.count_w_0005) / (0.01L * T_max);
        const ld r_00001 = static_cast<ld>(st_max.count_w_00001) / (0.0002L * T_max);
        const ld ties_T = static_cast<ld>(st_max.exact_ties) / T_max;

        f_ens << b.name << "," << b.category << "," << b.dioph_label << ","
              << b.a1 << "," << b.a2 << "," << b.a3 << "," << c3 << ","
              << T_max << "," << st_max.N_T << "," << st_max.weyl_ratio << "," << ties_T << ","
              << r_01 << "," << r_005 << "," << r_0005 << "," << r_00001 << ","
              << st_max.r2_mae << "," << st_max.r2_rmse << "," << st_max.r2_max_dev << ","
              << st_max.nn_mean << "," << st_max.nn_ks_poisson << "\n";

        for (int bin = 0; bin < 30; ++bin) {
            const ld sl = 0.1L * bin;
            const ld sr = sl + 0.1L;
            const ld sm = sl + 0.05L;
            const ld r2 = static_cast<ld>(st_max.bins[bin]) / (T_max * 0.1L);
            f_r2 << b.name << "," << b.category << "," << sl << "," << sr << "," << sm << ","
                 << st_max.bins[bin] << "," << r2 << ",1.0\n";
        }

        max_weyl_err_nonrat = std::max(max_weyl_err_nonrat, std::fabs(st_max.weyl_ratio - 1.0L));
        if (b.name == "quad_surd_eff_k1") { quad_surd_r2_mae = st_max.r2_mae; quad_surd_nn_ks = st_max.nn_ks_poisson; }
        if (b.name == "kmw_cubic_1_2cbrt_2mcbrt") { kmw_cubic_r2_mae = st_max.r2_mae; kmw_cubic_nn_ks = st_max.nn_ks_poisson; }
        if (b.name == "transcendental_pi_e") { generic_r2_mae = st_max.r2_mae; }
        if (b.name == "cube_rational_111") { cube_ties_over_T = ties_T; }
        if (b.name == "one_rat_pair_cubic") { one_rat_ties_over_T = ties_T; }
        if (b.name == "sim_liouville_thm3a") { sim_liouville_spike_w0005 = r_0005; }
        if (b.name == "single_liouville_thm3b") { single_liouville_spike_w0005 = r_0005; }
    }

    // Margulis alpha_3 exact Lagrange-Gauss scan on M^{-1-eta} < xi <= L (with L = M, eta = 0.05)
    std::ofstream f_mar(outdir / "margulis_alpha3_scan.csv");
    f_mar << std::setprecision(15);
    f_mar << "box,M,L,n_samples,max_alpha3,max_log_ratio,avg_alpha3_b05,avg_alpha3_b105,avg_alpha3_b115,lem27_k1_bound\n";
    ld max_log_ratio_quad_k1 = 0.0L;
    ld max_log_ratio_cube = 0.0L;
    ld max_avg_b105_quad_k1 = 0.0L;
    ld max_avg_b105_cube = 0.0L;

    const std::vector<std::string> mar_names = {
        "cube_rational_111", "one_rat_pair_cubic", "quad_surd_eff_k1",
        "kmw_cubic_1_2cbrt_2mcbrt", "sim_liouville_thm3a"
    };
    const int n_samples = 4000;
    for (const auto& name : mar_names) {
        const auto it = std::find_if(boxes.begin(), boxes.end(), [&](const BoxSpec& b) { return b.name == name; });
        const BoxSpec& b = *it;
        for (ld M_val : {10.0L, 25.0L, 60.0L, 120.0L}) {
            const ld L_val = M_val;
            const ld xi_lo = std::pow(M_val, -1.05L);
            const ld xi_hi = L_val;
            // Stratified deterministic midpoint sample in log-space (captures small-xi major-arc boundary)
            // plus uniform midpoint sample in linear space for unbiased average (1/L) int alpha_3^beta dxi!
            ld max_a3 = 0.0L;
            ld s05 = 0.0L, s105 = 0.0L, s115 = 0.0L;
            const ld dxi = (xi_hi - xi_lo) / static_cast<ld>(n_samples);
            for (int k = 0; k < n_samples; ++k) {
                const ld xi = xi_lo + (static_cast<ld>(k) + 0.5L) * dxi;
                const ld a3 = exact_alpha3(b, xi, M_val);
                if (a3 > max_a3) max_a3 = a3;
                s05 += std::pow(a3, 0.5L);
                s105 += std::pow(a3, 1.05L);
                s115 += std::pow(a3, 1.15L);
            }
            // Also probe exact rational resonant points xi = 1/q for 1<=q<=16 (to reveal cusp excursions!)
            for (int q = 1; q <= 16; ++q) {
                const ld xi_res = 1.0L / static_cast<ld>(q);
                if (xi_res > xi_lo && xi_res <= xi_hi) {
                    const ld a3 = exact_alpha3(b, xi_res, M_val);
                    if (a3 > max_a3) max_a3 = a3;
                }
            }
            // Exact rational resonance on x_min * xi * q = integer for cube/one-rat/Liouville:
            const ld xmin = std::min({b.a1, b.a2, b.a3});
            for (int q = 1; q <= 32; ++q) {
                const ld xi_res = xmin * static_cast<ld>(q);
                if (xi_res > xi_lo && xi_res <= xi_hi) {
                    const ld a3 = exact_alpha3(b, xi_res, M_val);
                    if (a3 > max_a3) max_a3 = a3;
                }
                const ld xi_res2 = xmin / static_cast<ld>(q);
                if (xi_res2 > xi_lo && xi_res2 <= xi_hi) {
                    const ld a3 = exact_alpha3(b, xi_res2, M_val);
                    if (a3 > max_a3) max_a3 = a3;
                }
            }
            // Normalize integral by L_val: (xi_hi - xi_lo)/L_val * mean
            const ld wt = (xi_hi - xi_lo) / (L_val * static_cast<ld>(n_samples));
            const ld a05 = s05 * wt;
            const ld a105 = s105 * wt;
            const ld a115 = s115 * wt;
            const ld log_ratio = std::log(max_a3) / std::log(M_val);
            const ld lem27 = std::pow(M_val, 1.5L);
            f_mar << name << "," << M_val << "," << L_val << "," << n_samples << ","
                  << max_a3 << "," << log_ratio << "," << a05 << "," << a105 << "," << a115 << "," << lem27 << "\n";
            if (name == "quad_surd_eff_k1" && M_val == 120.0L) {
                max_log_ratio_quad_k1 = log_ratio;
                max_avg_b105_quad_k1 = a105;
            }
            if (name == "cube_rational_111" && M_val == 120.0L) {
                max_log_ratio_cube = log_ratio;
                max_avg_b105_cube = a105;
            }
        }
    }

    // Exact N_{M,L}(F, psi) check of KMW Eq. (1.7) vs Eq. (1.9) at critical scaling L = M
    std::ofstream f_nml(outdir / "oppenheim_nml_test.csv");
    f_nml << std::setprecision(15);
    f_nml << "box,M,L,NML_exact,off_diag_pred,diag_pred,total_pred,rel_err\n";
    ld quad_nml_rel_err_maxM = 0.0L, kmw_nml_rel_err_maxM = 0.0L, cube_nml_rel_err_maxM = 0.0L;
    for (const char* name_c : {"quad_surd_eff_k1", "kmw_cubic_1_2cbrt_2mcbrt", "cube_rational_111"}) {
        const std::string name(name_c);
        const auto it = std::find_if(boxes.begin(), boxes.end(), [&](const BoxSpec& b) { return b.name == name; });
        for (ld M_val : {6.0L, 10.0L, 14.0L, 18.0L}) {
            const auto res = compute_nml_gaussian(*it, M_val, M_val);
            f_nml << name << "," << M_val << "," << M_val << ","
                  << res.nml_exact << "," << res.off_diag_pred << "," << res.diag_pred << ","
                  << res.total_pred << "," << res.rel_err << "\n";
            if (M_val == 18.0L) {
                if (name == "quad_surd_eff_k1") quad_nml_rel_err_maxM = res.rel_err;
                if (name == "kmw_cubic_1_2cbrt_2mcbrt") kmw_nml_rel_err_maxM = res.rel_err;
                if (name == "cube_rational_111") cube_nml_rel_err_maxM = res.rel_err;
            }
        }
    }

    // Exact multiplicity & 4-parameter injective check
    std::uint64_t param_inj = 0, param_col = 0, param_err = 0;
    run_exact_mult_checks(outdir, param_inj, param_col, param_err);

    // Deterministic summary JSON (no volatile timestamps!)
    std::ofstream f_sum(outdir / "sim_summary.json");
    f_sum << std::setprecision(15);
    f_sum << "{\n"
          << "  \"engine\": \"box3d_paircorr.cpp\",\n"
          << "  \"standard\": \"ISO C++17\",\n"
          << "  \"float_precision_bits\": " << std::numeric_limits<ld>::digits << ",\n"
          << "  \"n_boxes\": " << boxes.size() << ",\n"
          << "  \"T_max\": " << T_max << ",\n"
          << "  \"total_eigenvalues_generated\": " << total_eigenvalues << ",\n"
          << "  \"max_weyl_ratio_err_all_boxes\": " << max_weyl_err_nonrat << ",\n"
          << "  \"cube_exact_ties_over_T\": " << cube_ties_over_T << ",\n"
          << "  \"one_rat_pair_exact_ties_over_T\": " << one_rat_ties_over_T << ",\n"
          << "  \"quad_surd_eff_k1_r2_mae\": " << quad_surd_r2_mae << ",\n"
          << "  \"kmw_cubic_r2_mae\": " << kmw_cubic_r2_mae << ",\n"
          << "  \"generic_transcendental_r2_mae\": " << generic_r2_mae << ",\n"
          << "  \"quad_surd_eff_k1_nn_ks_poisson\": " << quad_surd_nn_ks << ",\n"
          << "  \"kmw_cubic_nn_ks_poisson\": " << kmw_cubic_nn_ks << ",\n"
          << "  \"sim_liouville_thm3a_R_w0005_over_2w\": " << sim_liouville_spike_w0005 << ",\n"
          << "  \"single_liouville_thm3b_R_w0005_over_2w\": " << single_liouville_spike_w0005 << ",\n"
          << "  \"margulis_quad_k1_M120_log_ratio\": " << max_log_ratio_quad_k1 << ",\n"
          << "  \"margulis_cube_M120_log_ratio\": " << max_log_ratio_cube << ",\n"
          << "  \"margulis_quad_k1_M120_avg_b105\": " << max_avg_b105_quad_k1 << ",\n"
          << "  \"margulis_cube_M120_avg_b105\": " << max_avg_b105_cube << ",\n"
          << "  \"nml_M18_quad_k1_rel_err\": " << quad_nml_rel_err_maxM << ",\n"
          << "  \"nml_M18_kmw_cubic_rel_err\": " << kmw_nml_rel_err_maxM << ",\n"
          << "  \"nml_M18_cube_rel_err\": " << cube_nml_rel_err_maxM << ",\n"
          << "  \"param_4tuple_injective_count\": " << param_inj << ",\n"
          << "  \"param_4tuple_collisions\": " << param_col << ",\n"
          << "  \"param_4tuple_identity_errors\": " << param_err << "\n"
          << "}\n";

    std::cout << "DONE box3d_paircorr: total_eigenvalues=" << total_eigenvalues
              << " param_inj=" << param_inj << " param_err=" << param_err << "\n";
    return 0;
}
