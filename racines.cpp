#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <vector>
#include <string>
#include <regex>
#include <complex>
#include <cmath>
#include <chrono>
#include <cstdlib>
#include <map>
#include <unordered_map>
#include <symengine/expression.h>
#include <symengine/symbol.h>
#include <symengine/add.h>
#include <symengine/mul.h>
#include <symengine/pow.h>
#include <symengine/functions.h>
#include <symengine/eval_mpfr.h>
#include <symengine/eval_mpc.h>
#include <symengine/subs.h>
#include <symengine/parser.h>

using namespace SymEngine;

std::map<int, Expression> cache_premiers;
std::map<int, Expression> cache_generale;

using PolyCyclo = std::vector<integer_class>;

bool fichier_existe(const std::string& nom) {
    std::ifstream f(nom);
    return f.good();
}

bool charger_depuis_zip(int n, Expression& out) {
    std::string chemin_gz = ([](int x){ char b[64]; snprintf(b, sizeof(b), "cache_gz/res_%03d.txt.gz", x); return std::string(b); })(n);
    if (!fichier_existe(chemin_gz)) return false;

    std::cout << "  [Cache Zip] Chargement de " << chemin_gz << "..." << std::endl;
    std::string cmd = "gzip -dc " + chemin_gz + " > temp_unzip.txt";
    if (std::system(cmd.c_str()) != 0) return false;

    std::ifstream f("temp_unzip.txt");
    std::string contenu;
    std::getline(f, contenu);
    f.close();
    std::remove("temp_unzip.txt");

    if (contenu.empty()) return false;
    contenu = std::regex_replace(contenu, std::regex(R"(\*\*(-?[0-9]+/[0-9]+))"), "**($1)");
    out = Expression(parse(contenu));
    return true;
}

PolyCyclo cyclo_add(const PolyCyclo& a, const PolyCyclo& b, int q) {
    PolyCyclo res(q);
    for (int i = 0; i < q; ++i) res[i] = a[i] + b[i];
    return res;
}

PolyCyclo cyclo_mul(const PolyCyclo& a, const PolyCyclo& b, int q) {
    PolyCyclo res(q, integer_class(0));
    for (int i = 0; i < q; ++i) {
        if (a[i] != 0) {
            for (int j = 0; j < q; ++j) {
                if (b[j] != 0) {
                    res[(i + j) % q] += a[i] * b[j];
                }
            }
        }
    }
    return res;
}

std::vector<PolyCyclo> poly_mul_mod(const std::vector<PolyCyclo>& A, const std::vector<PolyCyclo>& B, int p, int q) {
    std::vector<PolyCyclo> res(p, PolyCyclo(q, integer_class(0)));
    for (int i = 0; i < p; ++i) {
        bool non_nul_A = false;
        for (int k = 0; k < q; ++k) if (A[i][k] != 0) { non_nul_A = true; break; }
        if (!non_nul_A) continue;

        for (int j = 0; j < p; ++j) {
            bool non_nul_B = false;
            for (int k = 0; k < q; ++k) if (B[j][k] != 0) { non_nul_B = true; break; }
            if (!non_nul_B) continue;

            res[(i + j) % p] = cyclo_add(res[(i + j) % p], cyclo_mul(A[i], B[j], q), q);
        }
    }
    return res;
}

std::vector<PolyCyclo> poly_pow_mod(std::vector<PolyCyclo> base, int exp, int p, int q) {
    std::vector<PolyCyclo> res(p, PolyCyclo(q, integer_class(0)));
    res[0][0] = integer_class(1);
    while (exp > 0) {
        if (exp % 2 == 1) res = poly_mul_mod(res, base, p, q);
        base = poly_mul_mod(base, base, p, q);
        exp /= 2;
    }
    return res;
}

Expression cyclo_to_expr(const PolyCyclo& c, const Expression& zeta_q, int q) {
    Expression res(0);
    for (int k = 0; k < q; ++k) {
        if (c[k] != 0) {
            Expression coeff = Expression(integer(c[k]));
            if (k == 0) res += coeff;
            else if (q == 2) res -= coeff;
            else res += coeff * pow(zeta_q, Expression(k));
        }
    }
    return res;
}

unsigned long long estimer_taille_texte(const RCP<const Basic>& noeud, std::unordered_map<const Basic*, unsigned long long>& memo, unsigned long long limite) {
    const Basic* ptr = noeud.get();
    if (memo.count(ptr)) return memo[ptr];

    vec_basic enfants = noeud->get_args();
    if (enfants.empty()) {
        memo[ptr] = 4;
        return 4;
    }

    unsigned long long total = 3;
    for (const auto& enfant : enfants) {
        unsigned long long taille_enfant = estimer_taille_texte(enfant, memo, limite);
        if (taille_enfant > limite || total > limite - taille_enfant) {
            memo[ptr] = limite + 1;
            return limite + 1;
        }
        total += taille_enfant + 3;
    }

    memo[ptr] = total;
    return total;
}

void ecrire_rapide(std::ostream& out, const RCP<const Basic>& noeud) {
    if (is_a<Integer>(*noeud)) {
        out << down_cast<const Integer&>(*noeud).as_integer_class();
    } else if (is_a<Rational>(*noeud)) {
        out << down_cast<const Rational&>(*noeud).as_rational_class();
    } else if (is_a<Symbol>(*noeud)) {
        out << down_cast<const Symbol&>(*noeud).get_name();
    } else if (is_a<Constant>(*noeud)) {
        out << down_cast<const Constant&>(*noeud).get_name();
    } else if (is_a<Complex>(*noeud)) {
        const auto& c = down_cast<const Complex&>(*noeud);
        out << "(" << *c.real_part() << " + " << *c.imaginary_part() << "*I)";
    } else if (is_a<Add>(*noeud)) {
        const auto& args = noeud->get_args();
        out << "(";
        for (size_t i = 0; i < args.size(); ++i) {
            if (i > 0) out << " + ";
            ecrire_rapide(out, args[i]);
        }
        out << ")";
    } else if (is_a<Mul>(*noeud)) {
        const auto& args = noeud->get_args();
        out << "(";
        for (size_t i = 0; i < args.size(); ++i) {
            if (i > 0) out << "*";
            ecrire_rapide(out, args[i]);
        }
        out << ")";
    } else if (is_a<Pow>(*noeud)) {
        const auto& p = down_cast<const Pow&>(*noeud);
        out << "(";
        ecrire_rapide(out, p.get_base());
        out << "**(";
        ecrire_rapide(out, p.get_exp());
        out << ")";
        out << ")";
    } else {
        out << *noeud;
    }
}
int primitive_root(int p) {
    for (int g = 2; g < p; ++g) {
        std::vector<bool> vu(p, false);
        int count = 0, val = 1;
        for (int k = 1; k < p; ++k) {
            val = (val * g) % p;
            if (!vu[val]) { vu[val] = true; count++; }
        }
        if (count == p - 1) return g;
    }
    return 1;
}

std::complex<double> eval_haute_precision(const Expression& expr, const map_basic_basic& subs_num) {
    RCP<const Basic> subbed = expr.get_basic()->subs(subs_num);
    mpc_t val;
    mpc_init2(val, 256);
    eval_mpc(val, *subbed, MPFR_RNDN);
    double re = mpfr_get_d(mpc_realref(val), MPFR_RNDN);
    double im = mpfr_get_d(mpc_imagref(val), MPFR_RNDN);
    mpc_clear(val);
    return std::complex<double>(re, im);
}

long long gcdex(long long a, long long b, long long& u, long long& v) {
    if (b == 0) { u = 1; v = 0; return a; }
    long long u1, v1;
    long long d = gcdex(b, a % b, u1, v1);
    u = v1;
    v = u1 - (a / b) * v1;
    return d;
}

Expression racine_premier_cpp(int p) {
    if (p == 2) return Expression(-1);
    if (cache_premiers.count(p)) return cache_premiers[p];

    Expression depuis_zip;
    if (charger_depuis_zip(p, depuis_zip)) {
        cache_premiers[p] = depuis_zip;
        return depuis_zip;
    }

    int g = primitive_root(p);
    std::vector<int> exps(p - 1);
    int val = 1;
    for (int k = 0; k < p - 1; ++k) {
        exps[k] = val;
        val = (val * g) % p;
    }

    std::vector<int> facteurs;
    int temp = p - 1;
    for (int d = 2; d * d <= temp; ++d) {
        while (temp % d == 0) {
            facteurs.push_back(d);
            temp /= d;
        }
    }
    if (temp > 1) facteurs.push_back(temp);

    std::vector<Expression> periodes_val = { Expression(-1) };
    int taille_bloc = p - 1;
    int nb_blocs = 1;

    map_basic_basic subs_exact;
    map_basic_basic subs_num;

    for (int q : facteurs) {
        int nouvelle_taille = taille_bloc / q;
        int nouveau_nb = nb_blocs * q;

        Expression zeta_q;
        if (q == 2) {
            zeta_q = Expression(-1);
        } else {
            RCP<const Symbol> sym_q = symbol("z_" + std::to_string(q));
            zeta_q = Expression(sym_q);
            Expression val_q = racine_premier_cpp(q);
            subs_exact[sym_q] = val_q.get_basic();
            subs_num[sym_q] = exp(div(mul(Expression(2).get_basic(), mul(pi, I)), Expression(q).get_basic()));
        }

        std::complex<double> zeta_q_num = std::polar(1.0, 2.0 * M_PI / q);
        std::vector<Expression> nouvelles_periodes_val;

        for (int b = 0; b < nb_blocs; ++b) {
            std::vector<std::vector<int>> sous_blocs(q, std::vector<int>(p, 0));
            for (int j = 0; j < q; ++j) {
                for (int k = 0; k < nouvelle_taille; ++k) {
                    sous_blocs[j][exps[b + nb_blocs * (j + q * k)]] = 1;
                }
            }

            std::vector<Expression> resolvantes_val = { periodes_val[b] };

            for (int m = 1; m < q; ++m) {
                std::vector<PolyCyclo> R_m_poly(p, PolyCyclo(q, integer_class(0)));
                for (int j = 0; j < q; ++j) {
                    int exp_z = (m * j) % q;
                    for (int idx = 0; idx < p; ++idx) {
                        if (sous_blocs[j][idx] != 0) {
                            R_m_poly[idx][exp_z] += integer_class(1);
                        }
                    }
                }

                std::vector<PolyCyclo> coeffs_z = poly_pow_mod(R_m_poly, q, p, q);
                PolyCyclo c0 = coeffs_z[0];

                Expression R_m_puiss_exact(0);
                for (int i = 0; i < nb_blocs; ++i) {
                    PolyCyclo diff(q);
                    for (int k = 0; k < q; ++k) diff[k] = coeffs_z[exps[i]][k] - c0[k];
                    Expression coeff_expr = cyclo_to_expr(diff, zeta_q, q);
                    if (coeff_expr != Expression(0)) {
                        R_m_puiss_exact += coeff_expr * periodes_val[i];
                    }
                }

                Expression racine_principale = pow(R_m_puiss_exact, Expression(1) / Expression(q));

                std::complex<double> z_num = std::polar(1.0, 2.0 * M_PI / p);
                std::complex<double> cible_num(0, 0);
                for (int j = 0; j < q; ++j) {
                    std::complex<double> somme_bloc(0, 0);
                    for (int k = 0; k < nouvelle_taille; ++k) {
                        somme_bloc += std::pow(z_num, exps[b + nb_blocs * (j + q * k)]);
                    }
                    cible_num += std::pow(zeta_q_num, m * j) * somme_bloc;
                }

                std::complex<double> racine_num = eval_haute_precision(racine_principale, subs_num);

                int meilleur_k = 0;
                double min_dist = 1e9;
                for (int k = 0; k < q; ++k) {
                    double dist = std::abs(racine_num * std::pow(zeta_q_num, k) - cible_num);
                    if (dist < min_dist) {
                        min_dist = dist;
                        meilleur_k = k;
                    }
                }
                Expression coeff_final = (q == 2) ? Expression(meilleur_k % 2 == 0 ? 1 : -1)
                                                  : pow(zeta_q, Expression(meilleur_k));
                resolvantes_val.push_back(racine_principale * coeff_final);
            }

            for (int j = 0; j < q; ++j) {
                Expression val_p(0);
                for (int m = 0; m < q; ++m) {
                    int exp_neg = (q - ((m * j) % q)) % q;
                    Expression coeff_inv = (q == 2) ? Expression(exp_neg % 2 == 0 ? 1 : -1)
                                                    : pow(zeta_q, Expression(exp_neg));
                    val_p += coeff_inv * resolvantes_val[m];
                }
                nouvelles_periodes_val.push_back(val_p / Expression(q));
            }
        }
        periodes_val = nouvelles_periodes_val;
        taille_bloc = nouvelle_taille;
        nb_blocs = nouveau_nb;
    }

    Expression final_res(periodes_val[0].get_basic()->subs(subs_exact));
    cache_premiers[p] = final_res;
    return final_res;
}
Expression racine_unite_cpp(int n) {
    if (n == 1) return Expression(1);
    if (n == 2) return Expression(-1);
    if (cache_generale.count(n)) return cache_generale[n];

    Expression depuis_zip;
    if (charger_depuis_zip(n, depuis_zip)) {
        cache_generale[n] = depuis_zip;
        return depuis_zip;
    }

    std::map<int, int> facteurs;
    int temp = n;
    for (int d = 2; d * d <= temp; ++d) {
        while (temp % d == 0) {
            facteurs[d]++;
            temp /= d;
        }
    }
    if (temp > 1) facteurs[temp]++;

    Expression resultat;

    if (facteurs.size() == 1) {
        int p = facteurs.begin()->first;
        int k = facteurs.begin()->second;
        Expression base = racine_premier_cpp(p);
        if (k == 1) {
            resultat = base;
        } else {
            int puiss = std::pow(p, k - 1);
            Expression racine = pow(base, Expression(1) / Expression(puiss));
            std::complex<double> cible = std::polar(1.0, 2.0 * M_PI / n);
            Expression ajustement = racine_unite_cpp(puiss);

            map_basic_basic vide;
            std::complex<double> racine_num = eval_haute_precision(racine, vide);
            std::complex<double> ajustement_num = std::polar(1.0, 2.0 * M_PI / puiss);

            int meilleur_j = 0;
            double min_dist = 1e9;
            for (int j = 0; j < puiss; ++j) {
                double dist = std::abs(racine_num * std::pow(ajustement_num, j) - cible);
                if (dist < min_dist) {
                    min_dist = dist;
                    meilleur_j = j;
                }
            }
            resultat = racine * pow(ajustement, Expression(meilleur_j));
        }
    } else {
        int p = facteurs.begin()->first;
        int k = facteurs.begin()->second;
        int a = std::pow(p, k);
        int b = n / a;

        long long u, v;
        gcdex(a, b, u, v);

        Expression racine_a = racine_unite_cpp(a);
        Expression racine_b = racine_unite_cpp(b);

        resultat = pow(racine_a, Expression((int)v)) * pow(racine_b, Expression((int)u));
    }

    cache_generale[n] = resultat;
    return resultat;
}

double predire_octets_premier(int p) {
    if (p == 2 || p == 3) return 56.0;
    if (p == 5) return 167.0;
    if (p == 7) return 657.0;
    if (p == 11) return 6940.0;
    if (p == 13) return 1566.0;
    if (p == 17) return 2324.0;
    if (p == 19) return 6973.0;
    if (p == 23) return 133160.0;
    if (p == 29) return 17448.0;
    if (p == 31) return 7424.0;
    if (p == 37) return 17786.0;
    if (p == 41) return 19773.0;
    if (p == 43) return 32010.0;
    if (p == 47) return 49943000.0;
    if (p == 53) return 158965.0;
    if (p == 59) return 13862000.0;
    if (p == 61) return 52449.0;
    if (p == 67) return 898324.0;
    if (p == 71) return 38584.0;
    if (p == 73) return 46991.0;
    if (p == 79) return 317624.0;
    if (p == 83) return 14438000.0;
    if (p == 89) return 283484.0;
    if (p == 97) return 84162.0;
    if (p == 103) return 720896.0;
    if (p == 107) return 27860000.0;
    if (p == 137) return 1247800.0;
    if (p == 139) return 99614720.0;
    if (p == 149) return 14166000.0;
    if (p == 163) return 3407872.0;
    if (p == 173) return 39573000.0;
    if (p == 179) return 553100000.0;
    if (p == 191) return 882606.0;
    if (p == 193) return 7497318.0;

    std::vector<int> facteurs;
    int temp = p - 1;
    for (int d = 2; d * d <= temp; ++d) {
        while (temp % d == 0) { facteurs.push_back(d); temp /= d; }
    }
    if (temp > 1) facteurs.push_back(temp);

    double taille = 20.0;
    for (int q : facteurs) {
        double sous_taille = (q == 2) ? 4.0 : predire_octets_premier(q);
        taille = taille * (q * 1.4) + sous_taille * (q * q * 0.15);
        if (taille > 1e13) return 1e13;
    }
    return taille;
}

double estimer_temps_premier(int p) {
    if (p <= 150) return 10.0;
    int t = p - 1, nb_blocs_avant = 1;
    std::vector<int> facs;
    for (int f = 2; f * f <= t; ++f) {
        while (t % f == 0) { facs.push_back(f); t /= f; }
    }
    if (t > 1) facs.push_back(t);

    double temps_total = 0.0;
    for (int q : facs) {
        temps_total += nb_blocs_avant * std::pow(q, 3.3) * 0.0028;
        nb_blocs_avant *= q;
    }
    return temps_total;
}

void analyser_n(int n, double& taille_max, double& temps_max) {
    taille_max = 0.0;
    temps_max = 0.0;
    int temp = n;
    for (int d = 2; d * d <= temp; ++d) {
        if (temp % d == 0) {
            int k = 0;
            while (temp % d == 0) { k++; temp /= d; }
            if (!fichier_existe(([](int x){ char b[64]; snprintf(b, sizeof(b), "cache_gz/res_%03d.txt.gz", x); return std::string(b); })(d))) {
                double t = estimer_temps_premier(d);
                if (t > temps_max) temps_max = t;
            }
            double base = predire_octets_premier(d);
            for (int i = 1; i < k; ++i) base *= d;
            taille_max += base;
        }
    }
    if (temp > 1) {
        if (!fichier_existe(([](int x){ char b[64]; snprintf(b, sizeof(b), "cache_gz/res_%03d.txt.gz", x); return std::string(b); })(temp))) {
            double t = estimer_temps_premier(temp);
            if (t > temps_max) temps_max = t;
        }
        taille_max += predire_octets_premier(temp);
    }
}

std::string formater_taille(unsigned long long octets, unsigned long long limite) {
    if (octets > limite) return "NON (> 50 Go)";
    if (octets < 1024) return std::to_string(octets) + " o";
    if (octets < 1024 * 1024) {
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(2) << (octets / 1024.0) << " Ko";
        return oss.str();
    }
    if (octets < 1024ULL * 1024ULL * 1024ULL) {
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(2) << (octets / (1024.0 * 1024.0)) << " Mo";
        return oss.str();
    }
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(2) << (octets / (1024.0 * 1024.0 * 1024.0)) << " Go";
    return oss.str();
}

int main(int argc, char* argv[]) {
    const unsigned long long LIMITE_50GO = 50ULL * 1024ULL * 1024ULL * 1024ULL;
    // dossier deja cree

    if (argc < 2) {
        std::cout << "Usage:\n  ./racines.exe <nb1> [a <nb2>] <petit|gros>\n";
        return 1;
    }

    int nb1 = std::stoi(argv[1]);
    int nb2 = nb1;
    std::string mode = "petit";

    std::vector<std::string> args;
    for (int i = 2; i < argc; ++i) args.push_back(argv[i]);

    for (size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "a" || args[i] == "à") continue;
        if (args[i].find("petit") != std::string::npos) mode = "petit";
        else if (args[i].find("gros") != std::string::npos) mode = "gros";
        else nb2 = std::stoi(args[i]);
    }

    std::ofstream bilan("bilan_tests.txt", std::ios::app);
    auto log = [&](const std::string& s) { std::cout << s << "\n"; bilan << s << "\n" << std::flush; };

    log("+-----+--------------+-------------------+---------------+");
    log("|  n  | Temps calcul |  Taille deployee  |    Statut     |");
    log("+-----+--------------+-------------------+---------------+");

    for (int n = nb1; n <= nb2; ++n) {
        double taille_est, temps_est;
        analyser_n(n, taille_est, temps_est);

        if (taille_est > (double)LIMITE_50GO) {
            std::ostringstream oss;
            oss << "| " << std::setw(3) << n << " |     0.0000 s |      NON (> 50 Go) |  NON (Skip)   |";
            log(oss.str());
            continue;
        }

        // Filtrage uniquement si plage (nb1 != nb2)
        if (true) {
            if (mode == "petit" && temps_est > 1800.0) {
                std::ostringstream oss;
                oss << "| " << std::setw(3) << n << " |     0.0000 s |    SKIP (> 30 min) |  Gros (Skip)  |";
                log(oss.str());
                continue;
            }
            if (mode == "gros" && temps_est <= 1800.0) {
                continue;
            }
        }

        auto t1 = std::chrono::high_resolution_clock::now();
        Expression res = racine_unite_cpp(n);
        auto t2 = std::chrono::high_resolution_clock::now();
        double sec = std::chrono::duration<double>(t2 - t1).count();

        std::unordered_map<const Basic*, unsigned long long> memo;
        unsigned long long taille = estimer_taille_texte(res.get_basic(), memo, LIMITE_50GO);

        if (taille > LIMITE_50GO) {
            std::ostringstream oss;
            oss << "| " << std::setw(3) << n << " | " << std::setw(10) << std::fixed << std::setprecision(4) << sec << " s |      NON (> 50 Go) |      NON      |";
            log(oss.str());
            continue;
        }

        std::ofstream f("resultat.txt");
        ecrire_rapide(f, res.get_basic());
        f << "\n";
        f.close();

        std::string statut = "OK (resultat)";
        if (true) {
            std::string cmd_gz = "gzip -c resultat.txt > resultat.txt.gz && cp resultat.txt.gz cache_gz/res_" + std::to_string(n) + ".txt.gz";
            std::system(cmd_gz.c_str());
            statut = "OK (Zippé)";
        }

        std::ostringstream oss;
        oss << "| " << std::setw(3) << n << " | "
            << std::setw(10) << std::fixed << std::setprecision(4) << sec << " s | "
            << std::setw(17) << formater_taille(taille, LIMITE_50GO) << " | "
            << std::setw(13) << statut << " |";
        log(oss.str());
    }
    log("+-----+--------------+-------------------+---------------+");
    return 0;
}
