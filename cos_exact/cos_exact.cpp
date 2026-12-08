#include <iostream>
#include <vector>
#include <string>
#include <memory>
#include <numeric>
#include <cmath>
#include <cassert>
#include <cstdio>
#include <unordered_map>
#include <stdexcept>
#include <zlib.h>
#include <gmpxx.h>
#include <mpfr.h>
#include <mpc.h>

std::string get_zeta_from_cache(int m) {
    static std::unordered_map<int, std::string> memo;
    auto it = memo.find(m);
    if (it != memo.end()) return it->second;

    char path[256];
    std::snprintf(path, sizeof(path), "../cache_gz/res_%03d.txt.gz", m);

    gzFile file = gzopen(path, "rb");
    if (!file) {
        std::snprintf(path, sizeof(path), "cache_gz/res_%03d.txt.gz", m);
        file = gzopen(path, "rb");
    }
    if (!file) {
        throw std::runtime_error("Impossible d'ouvrir le fichier cache pour m = " + std::to_string(m));
    }

    std::string content;
    char buf[8192];
    int bytes_read = 0;
    while ((bytes_read = gzread(file, buf, sizeof(buf))) > 0) {
        content.append(buf, bytes_read);
    }
    gzclose(file);

    while (!content.empty() && (content.back() == '\n' || content.back() == '\r' || content.back() == ' ')) {
        content.pop_back();
    }

    memo[m] = content;
    return content;
}

int euler_phi(int n) {
    int res = n;
    for (int p = 2; p * p <= n; ++p) {
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            res -= res / p;
        }
    }
    if (n > 1) res -= res / n;
    return res;
}

std::vector<int> prime_factors_list(int m) {
    std::vector<int> factors;
    for (int d = 2; d * d <= m; ++d) {
        while (m % d == 0) {
            factors.push_back(d);
            m /= d;
        }
    }
    if (m > 1) factors.push_back(m);
    return factors;
}

std::vector<int> prime_power_factors(int n) {
    std::vector<int> res;
    for (int p = 2; p * p <= n; ++p) {
        if (n % p == 0) {
            int pe = 1;
            while (n % p == 0) {
                n /= p;
                pe *= p;
            }
            res.push_back(pe);
        }
    }
    if (n > 1) res.push_back(n);
    return res;
}

long long ext_gcd(long long a, long long b, long long& x, long long& y) {
    if (b == 0) { x = 1; y = 0; return a; }
    long long x1, y1;
    long long g = ext_gcd(b, a % b, x1, y1);
    x = y1;
    y = x1 - (a / b) * y1;
    return g;
}

std::vector<mpz_class> cyclotomic_poly(int n) {
    std::vector<std::vector<mpz_class>> phis(n + 1);
    for (int d = 1; d <= n; ++d) {
        if (n % d != 0) continue;
        std::vector<mpz_class> num(d + 1, 0);
        num[0] = -1;
        num[d] = 1;
        for (int k = 1; k < d; ++k) {
            if (d % k != 0) continue;
            const auto& den = phis[k];
            int deg_num = (int)num.size() - 1;
            int deg_den = (int)den.size() - 1;
            std::vector<mpz_class> quot(deg_num - deg_den + 1, 0);
            for (int i = deg_num; i >= deg_den; --i) {
                mpz_class q = num[i] / den[deg_den];
                quot[i - deg_den] = q;
                for (int j = 0; j <= deg_den; ++j) {
                    num[i - deg_den + j] -= q * den[j];
                }
            }
            num = std::move(quot);
        }
        phis[d] = std::move(num);
    }
    return phis[n];
}

int find_half_generator(int n, int m) {
    for (int g = 2; g < n; ++g) {
        if (std::gcd(g, n) != 1) continue;
        std::vector<bool> seen(n, false);
        int cur = 1;
        bool ok = true;
        for (int j = 0; j < m; ++j) {
            int rep = std::min(cur, n - cur);
            if (seen[rep]) { ok = false; break; }
            seen[rep] = true;
            cur = (cur * g) % n;
        }
        if (ok) return g;
    }
    return -1;
}

struct CycloElem {
    int m, n;
    std::vector<std::vector<mpz_class>> c;

    CycloElem(int m_, int n_) : m(m_), n(n_), c(m_, std::vector<mpz_class>(n_, 0)) {}

    static CycloElem one(int m, int n) {
        CycloElem res(m, n);
        res.c[0][0] = 1;
        return res;
    }

    CycloElem operator+(const CycloElem& o) const {
        CycloElem res(m, n);
        for (int r = 0; r < m; ++r)
            for (int s = 0; s < n; ++s)
                res.c[r][s] = c[r][s] + o.c[r][s];
        return res;
    }

    CycloElem operator*(const CycloElem& o) const {
        CycloElem res(m, n);
        for (int r1 = 0; r1 < m; ++r1) {
            for (int s1 = 0; s1 < n; ++s1) {
                if (c[r1][s1] == 0) continue;
                for (int r2 = 0; r2 < m; ++r2) {
                    int r = (r1 + r2) % m;
                    for (int s2 = 0; s2 < n; ++s2) {
                        if (o.c[r2][s2] == 0) continue;
                        int s = (s1 + s2) % n;
                        res.c[r][s] += c[r1][s1] * o.c[r2][s2];
                    }
                }
            }
        }
        return res;
    }

    CycloElem pow(int exp) const {
        CycloElem res = one(m, n);
        CycloElem base = *this;
        while (exp > 0) {
            if (exp & 1) res = res * base;
            base = base * base;
            exp >>= 1;
        }
        return res;
    }

    void reduce_zeta(const std::vector<mpz_class>& phi_n) {
        int deg = (int)phi_n.size() - 1;
        for (int r = 0; r < m; ++r) {
            for (int s = n - 1; s >= deg; --s) {
                mpz_class coef = c[r][s];
                if (coef == 0) continue;
                for (int j = 0; j <= deg; ++j) {
                    c[r][s - deg + j] -= coef * phi_n[j];
                }
            }
        }
    }
};

struct Expr {
    virtual ~Expr() = default;
    virtual void eval(mpc_t out, mpfr_prec_t prec) const = 0;
    virtual std::string to_str() const = 0;
};
using ExprPtr = std::shared_ptr<Expr>;

struct IntExpr : Expr {
    mpz_class val;
    explicit IntExpr(mpz_class v) : val(std::move(v)) {}
    void eval(mpc_t out, mpfr_prec_t) const override {
        mpc_set_z(out, val.get_mpz_t(), MPC_RNDNN);
    }
    std::string to_str() const override { return val.get_str(); }
};

struct RatExpr : Expr {
    mpz_class num, den;
    RatExpr(mpz_class n_, mpz_class d_) : num(std::move(n_)), den(std::move(d_)) {
        if (den < 0) { num = -num; den = -den; }
        mpz_class g;
        mpz_gcd(g.get_mpz_t(), num.get_mpz_t(), den.get_mpz_t());
        if (g > 1) { num /= g; den /= g; }
    }
    void eval(mpc_t out, mpfr_prec_t prec) const override {
        mpfr_t fn, fd, fq;
        mpfr_inits2(prec, fn, fd, fq, (mpfr_ptr)0);
        mpfr_set_z(fn, num.get_mpz_t(), MPFR_RNDN);
        mpfr_set_z(fd, den.get_mpz_t(), MPFR_RNDN);
        mpfr_div(fq, fn, fd, MPFR_RNDN);
        mpc_set_fr(out, fq, MPC_RNDNN);
        mpfr_clears(fn, fd, fq, (mpfr_ptr)0);
    }
    std::string to_str() const override {
        if (den == 1) return num.get_str();
        return "(" + num.get_str() + "/" + den.get_str() + ")";
    }
};

struct OmegaExpr : Expr {
    int m, r;
    OmegaExpr(int m_, int r_) : m(m_), r(((r_ % m_) + m_) % m_) {}
    void eval(mpc_t out, mpfr_prec_t prec) const override {
        if (r == 0) { mpc_set_ui(out, 1, MPC_RNDNN); return; }
        mpfr_t pi, angle, c, s;
        mpfr_inits2(prec, pi, angle, c, s, (mpfr_ptr)0);
        mpfr_const_pi(pi, MPFR_RNDN);
        mpfr_mul_ui(angle, pi, 2 * (unsigned long)r, MPFR_RNDN);
        mpfr_div_ui(angle, angle, (unsigned long)m, MPFR_RNDN);
        mpfr_sin_cos(s, c, angle, MPFR_RNDN);
        mpc_set_fr_fr(out, c, s, MPC_RNDNN);
        mpfr_clears(pi, angle, c, s, (mpfr_ptr)0);
    }
    std::string to_str() const override {
        if (r == 0) return "1";
        if (2 * r == m) return "-1";
        int d = std::gcd(m, r);
        int m_red = m / d;
        int r_red = r / d;
        std::string base = get_zeta_from_cache(m_red);
        if (r_red == 1) return "(" + base + ")";
        return "((" + base + ")**" + std::to_string(r_red) + ")";
    }
};

struct AddExpr : Expr {
    std::vector<ExprPtr> terms;
    explicit AddExpr(std::vector<ExprPtr> t) : terms(std::move(t)) {}
    void eval(mpc_t out, mpfr_prec_t prec) const override {
        mpc_set_ui(out, 0, MPC_RNDNN);
        mpc_t tmp;
        mpc_init2(tmp, prec);
        for (const auto& t : terms) {
            t->eval(tmp, prec);
            mpc_add(out, out, tmp, MPC_RNDNN);
        }
        mpc_clear(tmp);
    }
    std::string to_str() const override {
        std::vector<std::string> non_zero;
        for (const auto& t : terms) {
            std::string s = t->to_str();
            if (s != "0") non_zero.push_back(std::move(s));
        }
        if (non_zero.empty()) return "0";
        if (non_zero.size() == 1) return non_zero[0];
        std::string out = "(";
        for (size_t i = 0; i < non_zero.size(); ++i) {
            if (i > 0) out += " + ";
            out += non_zero[i];
        }
        return out + ")";
    }
};

struct MulExpr : Expr {
    ExprPtr a, b;
    MulExpr(ExprPtr a_, ExprPtr b_) : a(std::move(a_)), b(std::move(b_)) {}
    void eval(mpc_t out, mpfr_prec_t prec) const override {
        mpc_t va, vb;
        mpc_init2(va, prec);
        mpc_init2(vb, prec);
        a->eval(va, prec);
        b->eval(vb, prec);
        mpc_mul(out, va, vb, MPC_RNDNN);
        mpc_clear(va);
        mpc_clear(vb);
    }
    std::string to_str() const override {
        std::string sa = a->to_str();
        std::string sb = b->to_str();
        if (sa == "0" || sb == "0") return "0";
        if (sa == "1") return sb;
        if (sb == "1") return sa;
        return "(" + sa + " * " + sb + ")";
    }
};

struct SubExpr : Expr {
    ExprPtr a, b;
    SubExpr(ExprPtr a_, ExprPtr b_) : a(std::move(a_)), b(std::move(b_)) {}
    void eval(mpc_t out, mpfr_prec_t prec) const override {
        mpc_t va, vb;
        mpc_init2(va, prec);
        mpc_init2(vb, prec);
        a->eval(va, prec);
        b->eval(vb, prec);
        mpc_sub(out, va, vb, MPC_RNDNN);
        mpc_clear(va);
        mpc_clear(vb);
    }
    std::string to_str() const override {
        std::string sa = a->to_str();
        std::string sb = b->to_str();
        if (sb == "0") return sa;
        return "(" + sa + " - " + sb + ")";
    }
};

struct RootExpr : Expr {
    ExprPtr base;
    int k;
    RootExpr(ExprPtr b, int k_) : base(std::move(b)), k(k_) {}
    void eval(mpc_t out, mpfr_prec_t prec) const override {
        mpc_t vb, exp;
        mpc_init2(vb, prec);
        mpc_init2(exp, prec);
        base->eval(vb, prec);
        mpfr_t inv_k;
        mpfr_init2(inv_k, prec);
        mpfr_set_ui(inv_k, 1, MPFR_RNDN);
        mpfr_div_ui(inv_k, inv_k, (unsigned long)k, MPFR_RNDN);
        mpc_set_fr(exp, inv_k, MPC_RNDNN);
        mpc_pow(out, vb, exp, MPC_RNDNN);
        mpfr_clear(inv_k);
        mpc_clear(vb);
        mpc_clear(exp);
    }
    std::string to_str() const override {
        mpc_t v;
        mpc_init2(v, 256);
        base->eval(v, 256);
        mpfr_t mag;
        mpfr_init2(mag, 256);
        mpc_abs(mag, v, MPFR_RNDN);
        double dmag = mpfr_get_d(mag, MPFR_RNDN);
        mpfr_clear(mag);
        mpc_clear(v);
        if (dmag < 1e-70) return "0";
        return "(" + base->to_str() + ")**(1/" + std::to_string(k) + ")";
    }
};

ExprPtr extract_nth_root_staged(
    const ExprPtr& Zk_expr,
    int m,
    const mpc_t Gk_num,
    mpfr_prec_t prec,
    int k_idx,
    bool verbose
) {
    std::vector<int> factors = prime_factors_list(m);
    ExprPtr cur = Zk_expr;
    int rem_power = m;

    mpc_t target_num, cand, diff;
    mpc_init2(target_num, prec);
    mpc_init2(cand, prec);
    mpc_init2(diff, prec);

    mpfr_t dist, best_dist;
    mpfr_inits2(prec, dist, best_dist, (mpfr_ptr)0);

    for (size_t stage = 0; stage < factors.size(); ++stage) {
        int f = factors[stage];
        rem_power /= f;

        mpc_pow_ui(target_num, Gk_num, (unsigned long)rem_power, MPC_RNDNN);
        ExprPtr root_f = std::make_shared<RootExpr>(cur, f);

        int best_t = 0;
        mpfr_set_inf(best_dist, 1);
        for (int t = 0; t < f; ++t) {
            ExprPtr candidate = (t == 0)
                ? root_f
                : std::make_shared<MulExpr>(std::make_shared<OmegaExpr>(f, t), root_f);
            candidate->eval(cand, prec);
            mpc_sub(diff, cand, target_num, MPC_RNDNN);
            mpc_abs(dist, diff, MPFR_RNDN);
            if (mpfr_cmp(dist, best_dist) < 0) {
                mpfr_set(best_dist, dist, MPFR_RNDN);
                best_t = t;
            }
        }

        cur = (best_t == 0)
            ? root_f
            : std::make_shared<MulExpr>(std::make_shared<OmegaExpr>(f, best_t), root_f);

        if (verbose) {
            std::cout << "  [k=" << k_idx << ", etage " << (stage + 1) << "/" << factors.size()
                      << "] racine " << f << "-ieme -> branche t=" << best_t
                      << " (err=" << mpfr_get_d(best_dist, MPFR_RNDN) << ")\n";
        }
    }

    mpc_clear(target_num);
    mpc_clear(cand);
    mpc_clear(diff);
    mpfr_clears(dist, best_dist, (mpfr_ptr)0);

    return cur;
}

ExprPtr solve_prime_power_cos2pi(int c, int N, mpfr_prec_t prec, bool verbose) {
    c = ((c % N) + N) % N;
    if (c == 0 || c * 2 == N) {
        return std::make_shared<IntExpr>(c == 0 ? 1 : -1);
    }
    int g = std::gcd(c, N);
    c /= g;
    N /= g;
    if (c == 0 || c * 2 == N) {
        return std::make_shared<IntExpr>(c == 0 ? 1 : -1);
    }

    int tmpN = N;
    while (tmpN % 2 == 0) tmpN /= 2;
    if (tmpN == 1) {
        int pow2 = N / 2;
        int two_p = 2 * pow2;
        long long c_mod = ((long long)c % two_p + two_p) % two_p;
        if (c_mod > pow2) c_mod = two_p - c_mod;

        if (c_mod == 0) return std::make_shared<IntExpr>(1);
        if (c_mod == pow2) return std::make_shared<IntExpr>(-1);
        if (2 * c_mod == pow2) return std::make_shared<IntExpr>(0);

        ExprPtr s2_half = std::make_shared<MulExpr>(
            std::make_shared<RatExpr>(1, 2),
            std::make_shared<RootExpr>(std::make_shared<IntExpr>(2), 2)
        );
        if (pow2 == 4) {
            return (c_mod == 1) ? s2_half : std::make_shared<MulExpr>(std::make_shared<IntExpr>(-1), s2_half);
        }

        long long k4 = ((c_mod % 8) + 8) % 8;
        ExprPtr cur_cos;
        if (k4 == 0) cur_cos = std::make_shared<IntExpr>(1);
        else if (k4 == 4) cur_cos = std::make_shared<IntExpr>(-1);
        else if (k4 == 2 || k4 == 6) cur_cos = std::make_shared<IntExpr>(0);
        else {
            cur_cos = (k4 == 1 || k4 == 7)
                ? s2_half
                : std::make_shared<MulExpr>(std::make_shared<IntExpr>(-1), s2_half);
        }

        int cur_d = 4;
        mpfr_t target_ang, ref_c, err_pos, err_neg, pi_mp;
        mpfr_inits2(prec, target_ang, ref_c, err_pos, err_neg, pi_mp, (mpfr_ptr)0);
        mpfr_const_pi(pi_mp, MPFR_RNDN);
        mpc_t tmp_eval;
        mpc_init2(tmp_eval, prec);

        while (cur_d < pow2) {
            cur_d *= 2;
            mpfr_mul_ui(target_ang, pi_mp, (unsigned long)c_mod, MPFR_RNDN);
            mpfr_div_ui(target_ang, target_ang, (unsigned long)cur_d, MPFR_RNDN);
            mpfr_cos(ref_c, target_ang, MPFR_RNDN);

            ExprPtr one_plus_c = std::make_shared<AddExpr>(std::vector<ExprPtr>{
                std::make_shared<IntExpr>(1), cur_cos
            });
            ExprPtr mag = std::make_shared<RootExpr>(
                std::make_shared<MulExpr>(std::make_shared<RatExpr>(1, 2), one_plus_c),
                2
            );

            mag->eval(tmp_eval, prec);
            mpfr_sub(err_pos, mpc_realref(tmp_eval), ref_c, MPFR_RNDN);
            mpfr_abs(err_pos, err_pos, MPFR_RNDN);

            ExprPtr neg_mag = std::make_shared<MulExpr>(std::make_shared<IntExpr>(-1), mag);
            neg_mag->eval(tmp_eval, prec);
            mpfr_sub(err_neg, mpc_realref(tmp_eval), ref_c, MPFR_RNDN);
            mpfr_abs(err_neg, err_neg, MPFR_RNDN);

            cur_cos = (mpfr_cmp(err_pos, err_neg) <= 0) ? mag : neg_mag;
        }

        mpc_clear(tmp_eval);
        mpfr_clears(target_ang, ref_c, err_pos, err_neg, pi_mp, (mpfr_ptr)0);
        return cur_cos;
    }

    int phi = euler_phi(N);
    int m = phi / 2;
    int gen = find_half_generator(N, m);
    assert(gen != -1);

    std::vector<int> a(m);
    int cur = 1;
    int target_j = -1;
    int c_rep = std::min(c, N - c);
    for (int j = 0; j < m; ++j) {
        a[j] = cur;
        if (std::min(cur, N - cur) == c_rep) target_j = j;
        cur = (cur * gen) % N;
    }

    auto phi_N = cyclotomic_poly(N);
    std::vector<mpfr_t> y_num(m);
    mpfr_t pi, ang;
    mpfr_inits2(prec, pi, ang, (mpfr_ptr)0);
    mpfr_const_pi(pi, MPFR_RNDN);
    for (int j = 0; j < m; ++j) {
        mpfr_init2(y_num[j], prec);
        mpfr_mul_ui(ang, pi, 2 * (unsigned long)a[j], MPFR_RNDN);
        mpfr_div_ui(ang, ang, (unsigned long)N, MPFR_RNDN);
        mpfr_cos(y_num[j], ang, MPFR_RNDN);
        mpfr_mul_ui(y_num[j], y_num[j], 2, MPFR_RNDN);
    }

    std::vector<ExprPtr> G_exact(m);
    mpc_t Gk_num, term_tmp;
    mpc_init2(Gk_num, prec);
    mpc_init2(term_tmp, prec);

    for (int k = 0; k < m; ++k) {
        CycloElem Gk_poly(m, N);
        for (int j = 0; j < m; ++j) {
            int r = ((-k * j) % m + m) % m;
            int s1 = a[j] % N;
            int s2 = (N - a[j]) % N;
            Gk_poly.c[r][s1] += 1;
            Gk_poly.c[r][s2] += 1;
        }
        CycloElem Zk_poly = Gk_poly.pow(m);
        Zk_poly.reduce_zeta(phi_N);
        for (int r = 0; r < m; ++r)
            for (int s = 1; s < N; ++s)
                assert(Zk_poly.c[r][s] == 0);

        std::vector<ExprPtr> z_terms;
        for (int r = 0; r < m; ++r) {
            mpz_class coef = Zk_poly.c[r][0];
            if (coef == 0) continue;
            auto c_expr = std::make_shared<IntExpr>(coef);
            if (r == 0) z_terms.push_back(c_expr);
            else z_terms.push_back(std::make_shared<MulExpr>(c_expr, std::make_shared<OmegaExpr>(m, r)));
        }
        ExprPtr Zk_expr = z_terms.empty()
            ? std::static_pointer_cast<Expr>(std::make_shared<IntExpr>(0))
            : std::make_shared<AddExpr>(z_terms);

        if (k == 0) {
            mpfr_t sum_y;
            mpfr_init2(sum_y, prec);
            mpfr_set_ui(sum_y, 0, MPFR_RNDN);
            for (int j = 0; j < m; ++j) mpfr_add(sum_y, sum_y, y_num[j], MPFR_RNDN);
            long g0_int = std::lround(mpfr_get_d(sum_y, MPFR_RNDN));
            G_exact[0] = std::make_shared<IntExpr>(g0_int);
            mpfr_clear(sum_y);
            continue;
        }

        mpc_set_ui(Gk_num, 0, MPC_RNDNN);
        for (int j = 0; j < m; ++j) {
            int r = ((-k * j) % m + m) % m;
            OmegaExpr w_rk(m, r);
            w_rk.eval(term_tmp, prec);
            mpc_mul_fr(term_tmp, term_tmp, y_num[j], MPC_RNDNN);
            mpc_add(Gk_num, Gk_num, term_tmp, MPC_RNDNN);
        }

        G_exact[k] = extract_nth_root_staged(Zk_expr, m, Gk_num, prec, k, verbose);
    }

    std::vector<ExprPtr> inv_terms;
    for (int k = 0; k < m; ++k) {
        int r = (k * target_j) % m;
        if (r == 0) inv_terms.push_back(G_exact[k]);
        else inv_terms.push_back(std::make_shared<MulExpr>(std::make_shared<OmegaExpr>(m, r), G_exact[k]));
    }
    ExprPtr y_target_expr = std::make_shared<AddExpr>(inv_terms);

    mpc_clear(Gk_num);
    mpc_clear(term_tmp);
    mpfr_clears(pi, ang, (mpfr_ptr)0);
    for (int j = 0; j < m; ++j) mpfr_clear(y_num[j]);

    return std::make_shared<MulExpr>(std::make_shared<RatExpr>(1, 2 * m), y_target_expr);
}

ExprPtr build_sin2pi_from_cos(int c, int N, const ExprPtr& cos_expr, mpfr_prec_t prec) {
    c = ((c % N) + N) % N;
    if (c == 0 || c * 2 == N) {
        return std::make_shared<IntExpr>(0);
    }
    int g = std::gcd(c, N);
    c /= g;
    N /= g;
    if (c * 4 == N) return std::make_shared<IntExpr>(1);
    if (c * 4 == 3 * N) return std::make_shared<IntExpr>(-1);

    ExprPtr cos_sq = std::make_shared<MulExpr>(cos_expr, cos_expr);
    ExprPtr one_minus_cos_sq = std::make_shared<SubExpr>(std::make_shared<IntExpr>(1), cos_sq);
    ExprPtr mag = std::make_shared<RootExpr>(one_minus_cos_sq, 2);

    mpfr_t pi, ang, ref_s, err_pos, err_neg;
    mpfr_inits2(prec, pi, ang, ref_s, err_pos, err_neg, (mpfr_ptr)0);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_mul_ui(ang, pi, 2 * (unsigned long)c, MPFR_RNDN);
    mpfr_div_ui(ang, ang, (unsigned long)N, MPFR_RNDN);
    mpfr_sin(ref_s, ang, MPFR_RNDN);

    mpc_t ev;
    mpc_init2(ev, prec);
    mag->eval(ev, prec);
    mpfr_sub(err_pos, mpc_realref(ev), ref_s, MPFR_RNDN);
    mpfr_abs(err_pos, err_pos, MPFR_RNDN);

    ExprPtr neg_mag = std::make_shared<MulExpr>(std::make_shared<IntExpr>(-1), mag);
    neg_mag->eval(ev, prec);
    mpfr_sub(err_neg, mpc_realref(ev), ref_s, MPFR_RNDN);
    mpfr_abs(err_neg, err_neg, MPFR_RNDN);

    ExprPtr res = (mpfr_cmp(err_pos, err_neg) <= 0) ? mag : neg_mag;

    mpc_clear(ev);
    mpfr_clears(pi, ang, ref_s, err_pos, err_neg, (mpfr_ptr)0);
    return res;
}

ExprPtr solve_non_cyclic_real_cos(int p, int q, int n, mpfr_prec_t prec) {
    std::vector<int> pp = prime_power_factors(n);
    std::cout << "Decomposition de n = " << n << " en puissances de premiers : ";
    for (int f : pp) std::cout << f << " ";
    std::cout << "\n\n";

    ExprPtr re_acc = std::make_shared<IntExpr>(1);
    ExprPtr im_acc = std::make_shared<IntExpr>(0);

    for (int N_i : pp) {
        long long M_i = n / N_i;
        long long u_i = 0, v_i = 0;
        ext_gcd(M_i, N_i, u_i, v_i);
        long long c_i = (((u_i * (long long)p) % N_i) + N_i) % N_i;

        ExprPtr ck = solve_prime_power_cos2pi((int)c_i, N_i, prec, false);
        ExprPtr sk = build_sin2pi_from_cos((int)c_i, N_i, ck, prec);

        ExprPtr next_re = std::make_shared<SubExpr>(
            std::make_shared<MulExpr>(re_acc, ck),
            std::make_shared<MulExpr>(im_acc, sk)
        );
        ExprPtr next_im = std::make_shared<AddExpr>(std::vector<ExprPtr>{
            std::make_shared<MulExpr>(re_acc, sk),
            std::make_shared<MulExpr>(im_acc, ck)
        });
        re_acc = next_re;
        im_acc = next_im;
    }

    return re_acc;
}


#include <utility>

#include <utility>

double eval_cos_err(int p_in, int q_in, mpfr_prec_t prec, bool print_expr, std::string& out_expr) {
    int p = p_in;
    int q = q_in;
    int g_pq = std::gcd(p, q);
    p /= g_pq;
    q /= g_pq;

    int n = 2 * q;
    int phi = euler_phi(n);
    int m = phi / 2;

    mpfr_t pi, ang, ref_cos, err_cos;
    mpfr_inits2(prec, pi, ang, ref_cos, err_cos, (mpfr_ptr)0);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_mul_ui(ang, pi, (unsigned long)p, MPFR_RNDN);
    mpfr_div_ui(ang, ang, (unsigned long)q, MPFR_RNDN);
    mpfr_cos(ref_cos, ang, MPFR_RNDN);

    mpc_t final_val;
    mpc_init2(final_val, prec);

    int gen = find_half_generator(n, m);
    if (gen != -1) {
        ExprPtr cos_expr = solve_prime_power_cos2pi(p, n, prec, false);
        cos_expr->eval(final_val, prec);
        mpfr_sub(err_cos, mpc_realref(final_val), ref_cos, MPFR_RNDN);
        mpfr_abs(err_cos, err_cos, MPFR_RNDN);
        if (print_expr) out_expr = cos_expr->to_str();
    } else {
        ExprPtr real_cos_expr = solve_non_cyclic_real_cos(p, q, n, prec);
        real_cos_expr->eval(final_val, prec);
        mpfr_sub(err_cos, mpc_realref(final_val), ref_cos, MPFR_RNDN);
        mpfr_abs(err_cos, err_cos, MPFR_RNDN);
        if (print_expr) out_expr = real_cos_expr->to_str();
    }

    double err_d = mpfr_get_d(err_cos, MPFR_RNDN);
    mpc_clear(final_val);
    mpfr_clears(pi, ang, ref_cos, err_cos, (mpfr_ptr)0);
    return err_d;
}

int run_batch(mpfr_prec_t PREC) {
    std::vector<std::pair<int, int>> cases = {
        {1, 3}, {1, 4}, {1, 5}, {1, 6}, {1, 7}, {1, 8}, {1, 9}, {1, 10},
        {1, 11}, {1, 12}, {1, 13}, {1, 14}, {1, 15}, {1, 16}, {1, 17}, {1, 18},
        {1, 20}, {1, 21}, {1, 24}, {1, 25}, {1, 27}, {1, 30}, {1, 32}, {1, 34},
        {1, 36}, {1, 40}, {1, 42}, {1, 45}, {1, 48}, {1, 51}, {1, 60}, {1, 64},
        {2, 7}, {3, 8}, {4, 15}, {5, 12}, {5, 18}, {5, 24}, {7, 18}, {7, 24},
        {8, 21}, {9, 20}, {11, 24}, {13, 30}, {17, 36}, {19, 40}, {23, 48}, {29, 60}
    };

    int passed = 0;
    int total = (int)cases.size();
    for (const auto& pq : cases) {
        std::string dummy;
        double err = eval_cos_err(pq.first, pq.second, PREC, false, dummy);
        bool ok = (err < 1e-75);
        if (ok) ++passed;
        std::cout << "[" << pq.first << "*pi/" << pq.second << "] err=" << err << " -> ";
        if (ok) {
            std::cout << "\033[32mTEST PASSÉ\033[0m\n";
        } else {
            std::cout << "\033[31mTEST ÉCHOUÉ\033[0m\n";
        }
    }
    std::cout << "\nBilan : " << passed << " / " << total << " tests passés (seuil < 1e-75).\n";
    return (passed == total) ? 0 : 1;
}

int main(int argc, char** argv) {
    mpfr_prec_t PREC = 256;
    if (argc >= 2 && std::string(argv[1]) == "batch") {
        return run_batch(PREC);
    }

    int p = (argc >= 3) ? std::stoi(argv[1]) : 1;
    int q = (argc >= 3) ? std::stoi(argv[2]) : 24;

    int g_pq = std::gcd(p, q);
    p /= g_pq;
    q /= g_pq;

    int n = 2 * q;
    int phi = euler_phi(n);
    int m = phi / 2;

    std::cout << "=== Calcul exact de cos(" << p << "*pi/" << q << ") ===\n";
    std::cout << "n = " << n << ", phi(n) = " << phi << ", m = " << m << "\n\n";

    mpfr_t pi, ang, ref_cos, err_cos;
    mpfr_inits2(PREC, pi, ang, ref_cos, err_cos, (mpfr_ptr)0);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_mul_ui(ang, pi, (unsigned long)p, MPFR_RNDN);
    mpfr_div_ui(ang, ang, (unsigned long)q, MPFR_RNDN);
    mpfr_cos(ref_cos, ang, MPFR_RNDN);

    mpc_t final_val;
    mpc_init2(final_val, PREC);

    int gen = find_half_generator(n, m);
    if (gen != -1) {
        ExprPtr cos_expr = solve_prime_power_cos2pi(p, n, PREC, true);
        cos_expr->eval(final_val, PREC);
        mpfr_sub(err_cos, mpc_realref(final_val), ref_cos, MPFR_RNDN);
        mpfr_abs(err_cos, err_cos, MPFR_RNDN);

        std::cout << "=== RESULTAT EXACT (CYCLIQUE) ===\n";
        std::cout << "cos(" << p << "*pi/" << q << ") = " << cos_expr->to_str() << "\n\n";
    } else {
        ExprPtr real_cos_expr = solve_non_cyclic_real_cos(p, q, n, PREC);
        real_cos_expr->eval(final_val, PREC);
        mpfr_sub(err_cos, mpc_realref(final_val), ref_cos, MPFR_RNDN);
        mpfr_abs(err_cos, err_cos, MPFR_RNDN);

        std::cout << "=== RESULTAT EXACT (NON CYCLIQUE - PARTIE REELLE) ===\n";
        std::cout << "cos(" << p << "*pi/" << q << ") = " << real_cos_expr->to_str() << "\n\n";
    }

    std::cout << "Partie reelle reconstruite : ";
    mpfr_out_str(stdout, 10, 40, mpc_realref(final_val), MPFR_RNDN);
    std::cout << "\nPartie imaginaire residuelle : ";
    mpfr_out_str(stdout, 10, 10, mpc_imagref(final_val), MPFR_RNDN);
    std::cout << "\nValeur de reference cos(...) : ";
    mpfr_out_str(stdout, 10, 40, ref_cos, MPFR_RNDN);
    std::cout << "\nErreur absolue (256 bits)    : " << mpfr_get_d(err_cos, MPFR_RNDN) << "\n";

    mpc_clear(final_val);
    mpfr_clears(pi, ang, ref_cos, err_cos, (mpfr_ptr)0);
    return 0;
}
