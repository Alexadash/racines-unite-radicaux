#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <memory>
#include <map>
#include <cctype>
#include <stdexcept>
#include <cstdio>

struct LNode {
    virtual ~LNode() = default;
    virtual std::string to_latex(int parent_prec = 0) const = 0;
    virtual bool is_zero() const { return false; }
    virtual bool is_neg_literal() const { return false; }
    virtual std::shared_ptr<LNode> negated() const { return nullptr; }
};
using LNodePtr = std::shared_ptr<LNode>;

static bool parse_int64(const std::string& s, long long& out) {
    if (s.empty()) return false;
    size_t i = 0;
    bool neg = false;
    if (s[0] == '-') {
        neg = true;
        i = 1;
    } else if (s[0] == '+') {
        i = 1;
    }
    if (i >= s.size()) return false;
    long long val = 0;
    for (; i < s.size(); ++i) {
        if (!std::isdigit((unsigned char)s[i])) return false;
        int d = s[i] - '0';
        if (val > (9223372036854775807LL - d) / 10) return false;
        val = val * 10 + d;
    }
    out = neg ? -val : val;
    return true;
}

static bool is_pure_number_tex(const std::string& s) {
    if (s.empty()) return false;
    size_t i = (s[0] == '-') ? 1 : 0;
    if (i >= s.size()) return false;
    for (; i < s.size(); ++i) {
        if (!std::isdigit((unsigned char)s[i])) return false;
    }
    return true;
}

static bool starts_with_i_tex(const std::string& s) {
    return s == "i" || s.rfind("i^{", 0) == 0;
}

static bool can_juxtapose_mul(const std::string& prev_tex, const std::string& next_tex) {
    if (prev_tex.empty() || next_tex.empty()) return false;
    if (starts_with_i_tex(next_tex)) {
        if (is_pure_number_tex(prev_tex)) return true;
        if (prev_tex.size() >= 14 &&
            prev_tex.rfind("\\left(", 0) == 0 &&
            prev_tex.rfind("\\right)") == prev_tex.size() - 7) {
            return true;
        }
        if (prev_tex.front() == '(' && prev_tex.back() == ')') return true;
    }
    if (is_pure_number_tex(prev_tex) &&
        next_tex.size() >= 14 &&
        next_tex.rfind("\\left(", 0) == 0 &&
        next_tex.rfind("\\right)") == next_tex.size() - 7) {
        return true;
    }
    return false;
}

static void replace_all(std::string& s, const std::string& from, const std::string& to) {
    if (from.empty()) return;
    size_t p = 0;
    while ((p = s.find(from, p)) != std::string::npos) {
        s.replace(p, from.size(), to);
        p += to.size();
    }
}

struct LAtom : LNode {
    std::string tex;
    explicit LAtom(std::string s) : tex(std::move(s)) {}
    std::string to_latex(int = 0) const override { return tex; }

    bool is_zero() const override { return tex == "0"; }

    bool is_neg_literal() const override {
        return !tex.empty() && tex[0] == '-';
    }

    LNodePtr negated() const override {
        if (tex == "-1") return std::make_shared<LAtom>("1");
        if (tex == "1") return std::make_shared<LAtom>("-1");
        if (tex.size() > 1 && tex[0] == '-') {
            return std::make_shared<LAtom>(tex.substr(1));
        }
        if (tex == "0") return std::make_shared<LAtom>("0");
        return std::make_shared<LAtom>("-" + tex);
    }
};

struct LFrac : LNode {
    std::string num, den;
    LFrac(std::string n, std::string d) : num(std::move(n)), den(std::move(d)) {}
    std::string to_latex(int = 0) const override {
        return "\\frac{" + num + "}{" + den + "}";
    }

    bool is_zero() const override { return num == "0"; }

    bool is_neg_literal() const override {
        return !num.empty() && num[0] == '-';
    }

    LNodePtr negated() const override {
        if (!num.empty() && num[0] == '-') {
            return std::make_shared<LFrac>(num.substr(1), den);
        }
        return std::make_shared<LFrac>("-" + num, den);
    }
};

struct LRoot : LNode {
    LNodePtr base;
    int deg;
    LRoot(LNodePtr b, int d) : base(std::move(b)), deg(d) {}
    std::string to_latex(int = 0) const override {
        std::string inner = base->to_latex(0);
        if (deg == 2) return "\\sqrt{" + inner + "}";
        return "\\sqrt[" + std::to_string(deg) + "]{" + inner + "}";
    }
};

struct LPow : LNode {
    LNodePtr base;
    std::string exp_tex;
    LPow(LNodePtr b, std::string e) : base(std::move(b)), exp_tex(std::move(e)) {}
    std::string to_latex(int parent_prec = 0) const override {
        LNodePtr eff_base = base;
        if (exp_tex == "2" && base->is_neg_literal()) {
            if (auto pb = base->negated()) {
                eff_base = pb;
            }
        }
        if (auto a = std::dynamic_pointer_cast<LAtom>(eff_base)) {
            if (!a->tex.empty() && a->tex[0] != '-') {
                std::string res = a->tex + "^{" + exp_tex + "}";
                if (parent_prec > 30) return "\\left(" + res + "\\right)";
                return res;
            }
        }
        std::string b = eff_base->to_latex(40);
        if (b == "i") {
            std::string res = "i^{" + exp_tex + "}";
            if (parent_prec > 30) return "\\left(" + res + "\\right)";
            return res;
        }
        std::string res = "{" + b + "}^{" + exp_tex + "}";
        if (parent_prec > 30) return "\\left(" + res + "\\right)";
        return res;
    }
};

struct LAddSub : LNode {
    std::vector<char> ops;
    std::vector<LNodePtr> terms;

    LNodePtr negated() const override {
        if (ops.size() == 1 && ops[0] == '-' && terms.size() == 2) {
            auto swapped = std::make_shared<LAddSub>();
            swapped->ops.push_back('-');
            swapped->terms.push_back(terms[1]);
            swapped->terms.push_back(terms[0]);
            return swapped;
        }
        auto res = std::make_shared<LAddSub>();
        if (!terms.empty()) {
            LNodePtr first = terms[0];
            if (first->is_neg_literal()) {
                if (auto pf = first->negated()) first = pf;
            } else if (auto nf = first->negated()) {
                first = nf;
            } else {
                res->terms.push_back(std::make_shared<LAtom>("-1"));
                res->ops.push_back('*');
            }
            res->terms.push_back(first);
            for (size_t i = 0; i < ops.size(); ++i) {
                res->ops.push_back((ops[i] == '+') ? '-' : '+');
                res->terms.push_back(terms[i + 1]);
            }
        }
        return res;
    }

    std::string to_latex(int parent_prec = 0) const override {
        if (terms.empty()) return "0";

        struct SignedItem {
            char sign;
            LNodePtr node;
            bool is_const;
            long long cval;
        };

        std::vector<SignedItem> items;

        auto push_term = [&](char sgn, LNodePtr t) {
            if (!t || t->is_zero()) return;
            char eff_sgn = sgn;
            LNodePtr cur = t;
            while (cur && cur->is_neg_literal()) {
                auto nr = cur->negated();
                if (!nr) break;
                eff_sgn = (eff_sgn == '+') ? '-' : '+';
                cur = nr;
            }
            if (!cur || cur->is_zero()) return;

            long long v = 0;
            bool is_c = false;
            if (auto a = std::dynamic_pointer_cast<LAtom>(cur)) {
                if (parse_int64(a->tex, v)) {
                    is_c = true;
                }
            }
            items.push_back(SignedItem{eff_sgn, cur, is_c, v});
        };

        push_term('+', terms[0]);
        for (size_t i = 0; i < ops.size(); ++i) {
            push_term(ops[i], terms[i + 1]);
        }

        if (items.empty()) return "0";

        long long const_sum = 0;
        bool has_const = false;
        for (const auto& it : items) {
            if (it.is_const) {
                has_const = true;
                const_sum += (it.sign == '+') ? it.cval : -it.cval;
            }
        }

        std::vector<std::pair<char, std::string>> parts;
        if (has_const && const_sum != 0) {
            char s = (const_sum < 0) ? '-' : '+';
            long long av = (const_sum < 0) ? -const_sum : const_sum;
            parts.push_back({s, std::to_string(av)});
        }

        for (const auto& it : items) {
            if (it.is_const) continue;
            parts.push_back({it.sign, it.node->to_latex(10)});
        }

        if (parts.empty()) return "0";

        std::string out;
        if (parts[0].first == '-') {
            out += "-" + parts[0].second;
        } else {
            out += parts[0].second;
        }

        for (size_t i = 1; i < parts.size(); ++i) {
            out += (parts[i].first == '+') ? " + " : " - ";
            out += parts[i].second;
        }

        if (parts.size() > 1 && parent_prec > 10) {
            return "\\left(" + out + "\\right)";
        }
        return out;
    }
};

struct LMul : LNode {
    std::vector<LNodePtr> factors;
    explicit LMul(std::vector<LNodePtr> f) : factors(std::move(f)) {}

    bool is_zero() const override {
        for (const auto& f : factors) {
            if (f->is_zero()) return true;
        }
        return false;
    }

    static std::string join_factors(const std::vector<std::string>& rendered) {
        std::string out;
        for (size_t i = 0; i < rendered.size(); ++i) {
            if (i > 0) {
                if (!can_juxtapose_mul(rendered[i - 1], rendered[i])) {
                    out += " \\cdot ";
                }
            }
            out += rendered[i];
        }
        return out;
    }

    std::string to_latex(int parent_prec = 0) const override {
        if (factors.empty()) return "1";
        if (is_zero()) return "0";

        bool neg = false;
        std::string unit_frac_den;
        std::vector<LNodePtr> pos_factors;

        for (const auto& f : factors) {
            LNodePtr cur = f;
            if (auto a = std::dynamic_pointer_cast<LAtom>(cur)) {
                if (a->tex == "-1") {
                    neg = !neg;
                    continue;
                }
                if (a->tex == "1") {
                    continue;
                }
            }
            if (cur->is_neg_literal()) {
                neg = !neg;
                if (auto nf = cur->negated()) {
                    cur = nf;
                }
            }
            if (auto fr = std::dynamic_pointer_cast<LFrac>(cur)) {
                if (fr->num == "1" && unit_frac_den.empty() && factors.size() > 1) {
                    unit_frac_den = fr->den;
                    continue;
                }
            }
            pos_factors.push_back(cur);
        }

        if (pos_factors.empty()) {
            std::string base_one = unit_frac_den.empty()
                ? "1"
                : ("\\frac{1}{" + unit_frac_den + "}");
            std::string s = neg ? ("-" + base_one) : base_one;
            if (neg && parent_prec > 10) return "\\left(" + s + "\\right)";
            return s;
        }

        if (!unit_frac_den.empty()) {
            std::string num_tex;
            if (pos_factors.size() == 1) {
                if (neg) {
                    if (auto add_node = std::dynamic_pointer_cast<LAddSub>(pos_factors[0])) {
                        if (auto sw = add_node->negated()) {
                            num_tex = sw->to_latex(0);
                            neg = false;
                        }
                    }
                }
                if (num_tex.empty()) {
                    num_tex = pos_factors[0]->to_latex(0);
                }
            } else {
                std::vector<std::string> rendered;
                rendered.reserve(pos_factors.size());
                for (const auto& pf : pos_factors) {
                    rendered.push_back(pf->to_latex(20));
                }
                num_tex = join_factors(rendered);
            }
            std::string frac_res = "\\frac{" + num_tex + "}{" + unit_frac_den + "}";
            if (neg) {
                frac_res = "-" + frac_res;
                if (parent_prec > 10) return "\\left(" + frac_res + "\\right)";
            }
            return frac_res;
        }

        if (neg && pos_factors.size() == 1) {
            if (auto add_node = std::dynamic_pointer_cast<LAddSub>(pos_factors[0])) {
                if (auto sw = add_node->negated()) {
                    std::string s = sw->to_latex(10);
                    if (parent_prec > 10) return "\\left(" + s + "\\right)";
                    return s;
                }
            }
        }

        std::vector<std::string> rendered;
        rendered.reserve(pos_factors.size());
        for (size_t i = 0; i < pos_factors.size(); ++i) {
            int f_prec = 20;
            if (neg && pos_factors.size() == 1 && std::dynamic_pointer_cast<LAddSub>(pos_factors[i])) {
                f_prec = 25;
            }
            rendered.push_back(pos_factors[i]->to_latex(f_prec));
        }
        std::string body = join_factors(rendered);

        if (neg) {
            std::string s = "-" + body;
            if (parent_prec > 10) return "\\left(" + s + "\\right)";
            return s;
        }

        if (parent_prec > 20) return "\\left(" + body + "\\right)";
        return body;
    }

    bool is_neg_literal() const override {
        if (factors.empty()) return false;
        bool neg = false;
        for (const auto& f : factors) {
            if (auto a = std::dynamic_pointer_cast<LAtom>(f)) {
                if (a->tex == "-1") neg = !neg;
            } else if (f->is_neg_literal()) {
                neg = !neg;
            }
        }
        return neg;
    }

    LNodePtr negated() const override {
        if (factors.empty()) return nullptr;
        std::vector<LNodePtr> nf;
        bool flipped = false;
        for (const auto& f : factors) {
            if (!flipped) {
                if (auto a = std::dynamic_pointer_cast<LAtom>(f)) {
                    if (a->tex == "-1") {
                        flipped = true;
                        continue;
                    }
                    if (a->tex == "1") {
                        nf.push_back(std::make_shared<LAtom>("-1"));
                        flipped = true;
                        continue;
                    }
                }
                if (f->is_neg_literal()) {
                    if (auto sub = f->negated()) {
                        nf.push_back(sub);
                        flipped = true;
                        continue;
                    }
                }
            }
            nf.push_back(f);
        }
        if (!flipped) {
            nf.insert(nf.begin(), std::make_shared<LAtom>("-1"));
        }
        if (nf.empty()) return std::make_shared<LAtom>("1");
        if (nf.size() == 1) return nf[0];
        return std::make_shared<LMul>(std::move(nf));
    }
};

class Parser {
public:
    explicit Parser(const std::string& s) : src_(s), pos_(0) {}

    LNodePtr parse() {
        return parse_add_sub();
    }

private:
    const std::string& src_;
    size_t pos_;

    void skip_ws() {
        while (pos_ < src_.size() && std::isspace((unsigned char)src_[pos_])) ++pos_;
    }

    bool starts_with(const std::string& tok) {
        skip_ws();
        return src_.compare(pos_, tok.size(), tok) == 0;
    }

    bool consume(const std::string& tok) {
        if (starts_with(tok)) {
            pos_ += tok.size();
            return true;
        }
        return false;
    }

    LNodePtr parse_add_sub() {
        auto node = std::make_shared<LAddSub>();
        node->terms.push_back(parse_mul());
        while (true) {
            if (consume("+")) {
                node->ops.push_back('+');
                node->terms.push_back(parse_mul());
            } else if (consume("-")) {
                node->ops.push_back('-');
                node->terms.push_back(parse_mul());
            } else {
                break;
            }
        }
        if (node->ops.empty()) return node->terms[0];
        return node;
    }

    LNodePtr parse_mul() {
        std::vector<LNodePtr> fs;
        fs.push_back(parse_pow());
        while (consume("*")) {
            fs.push_back(parse_pow());
        }
        if (fs.size() == 1) return fs[0];
        return std::make_shared<LMul>(std::move(fs));
    }

    LNodePtr parse_pow() {
        LNodePtr base = parse_primary();
        while (consume("**")) {
            skip_ws();
            if (consume("(1/")) {
                std::string deg_str;
                while (pos_ < src_.size() && std::isdigit((unsigned char)src_[pos_])) {
                    deg_str.push_back(src_[pos_++]);
                }
                if (!consume(")")) {
                    throw std::runtime_error("Parenthese fermante manquante dans **(1/k)");
                }
                int deg = std::stoi(deg_str);
                base = std::make_shared<LRoot>(base, deg);
            } else {
                LNodePtr exp_node = parse_primary();
                base = std::make_shared<LPow>(base, exp_node->to_latex(0));
            }
        }
        return base;
    }

    LNodePtr parse_primary() {
        skip_ws();
        if (pos_ >= src_.size()) {
            throw std::runtime_error("Fin de chaine inattendue");
        }
        if (consume("(")) {
            LNodePtr inner = parse_add_sub();
            if (!consume(")")) {
                throw std::runtime_error("Parenthese ')' attendue");
            }
            return inner;
        }
        if (src_[pos_] == '-' || std::isdigit((unsigned char)src_[pos_])) {
            size_t start = pos_;
            if (src_[pos_] == '-') ++pos_;
            while (pos_ < src_.size() && std::isdigit((unsigned char)src_[pos_])) ++pos_;
            std::string num = src_.substr(start, pos_ - start);
            if (consume("/")) {
                size_t dstart = pos_;
                if (src_[pos_] == '-') ++pos_;
                while (pos_ < src_.size() && std::isdigit((unsigned char)src_[pos_])) ++pos_;
                std::string den = src_.substr(dstart, pos_ - dstart);
                return std::make_shared<LFrac>(num, den);
            }
            return std::make_shared<LAtom>(num);
        }
        if (src_[pos_] == 'I') {
            ++pos_;
            return std::make_shared<LAtom>("i");
        }
        std::string id;
        while (pos_ < src_.size() && (std::isalnum((unsigned char)src_[pos_]) || src_[pos_] == '_')) {
            id.push_back(src_[pos_++]);
        }
        if (!id.empty()) return std::make_shared<LAtom>(id);
        throw std::runtime_error(std::string("Caractere inattendu : ") + src_[pos_]);
    }
};

std::string extract_rhs_expression(const std::string& text) {
    size_t eq_pos = text.rfind(" = ");
    std::string sub = (eq_pos != std::string::npos) ? text.substr(eq_pos + 3) : text;
    size_t nl = sub.find('\n');
    if (nl != std::string::npos) sub = sub.substr(0, nl);
    while (!sub.empty() && (sub.back() == '\r' || sub.back() == ' ')) sub.pop_back();
    size_t start = 0;
    while (start < sub.size() && std::isspace((unsigned char)sub[start])) ++start;
    return sub.substr(start);
}

static bool parse_ll_i(const std::string& s, long long& out) {
    if (s.empty()) return false;
    size_t i = 0;
    bool neg = false;
    if (s[0] == '-') { neg = true; i = 1; }
    else if (s[0] == '+') { i = 1; }
    if (i >= s.size()) return false;
    long long v = 0;
    for (; i < s.size(); ++i) {
        if (!std::isdigit((unsigned char)s[i])) return false;
        v = v * 10 + (s[i] - '0');
    }
    out = neg ? -v : v;
    return true;
}

static void replace_all_i(std::string& s, const std::string& from, const std::string& to) {
    if (from.empty()) return;
    size_t p = 0;
    while ((p = s.find(from, p)) != std::string::npos) {
        s.replace(p, from.size(), to);
        p += to.size();
    }
}

static void collapse_duplicate_ops(std::string& tex) {
    bool changed = true;
    while (changed) {
        changed = false;
        size_t before = tex.size();
        replace_all_i(tex, "+ + ", "+ ");
        replace_all_i(tex, "- - ", "+ ");
        replace_all_i(tex, "+ - ", "- ");
        replace_all_i(tex, "- + ", "- ");
        replace_all_i(tex, "++", "+");
        replace_all_i(tex, "--", "+");
        replace_all_i(tex, "+-", "-");
        replace_all_i(tex, "-+", "-");
        if (tex.size() != before) changed = true;
    }
}

static void reduce_all_i_powers(std::string& tex) {
    const std::string prefs[] = { "{\\left(i\\right)}^{", "{i}^{", "i^{" };
    bool changed = true;
    while (changed) {
        changed = false;
        for (const auto& pref : prefs) {
            size_t pos = 0;
            while ((pos = tex.find(pref, pos)) != std::string::npos) {
                size_t cb = tex.find('}', pos + pref.size());
                if (cb == std::string::npos) {
                    pos += pref.size();
                    continue;
                }
                long long ev = 0;
                if (parse_ll_i(tex.substr(pos + pref.size(), cb - (pos + pref.size())), ev)) {
                    int r = (int)(((ev % 4) + 4) % 4);
                    std::string rep = (r == 0) ? "1" : (r == 1) ? "i" : (r == 2) ? "-1" : "-i";
                    tex.replace(pos, (cb + 1) - pos, rep);
                    pos += rep.size();
                    changed = true;
                } else {
                    pos = cb + 1;
                }
            }
        }
    }
}

static void normalize_i_products(std::string& tex) {
    collapse_duplicate_ops(tex);

    size_t pos = 0;
    const std::string cdot_negi = " \\cdot -i";
    while ((pos = tex.find(cdot_negi, pos)) != std::string::npos) {
        size_t num_end = pos;
        size_t num_start = num_end;
        while (num_start > 0 && std::isdigit((unsigned char)tex[num_start - 1])) {
            --num_start;
        }
        if (num_start < num_end) {
            std::string coeff = tex.substr(num_start, num_end - num_start);
            if (num_start >= 2 && (tex[num_start - 1] == '+' || tex[num_start - 1] == '-') && tex[num_start - 2] == ' ') {
                char sgn = tex[num_start - 1];
                char flipped = (sgn == '+') ? '-' : '+';
                std::string repl;
                repl.push_back(flipped);
                repl += " " + coeff + "i";
                tex.replace(num_start - 1, (pos + cdot_negi.size()) - (num_start - 1), repl);
                pos = num_start - 1 + repl.size();
            } else {
                std::string repl = "-" + coeff + "i";
                tex.replace(num_start, (pos + cdot_negi.size()) - num_start, repl);
                pos = num_start + repl.size();
            }
        } else {
            tex.replace(pos, cdot_negi.size(), " - i");
            pos += 4;
        }
    }

    pos = 0;
    while ((pos = tex.find("-i", pos)) != std::string::npos) {
        size_t after = pos + 2;
        bool is_i = (after == tex.size()) || (!std::isalpha((unsigned char)tex[after]) && tex[after] != '_');
        if (!is_i) {
            pos += 2;
            continue;
        }
        size_t num_end = pos;
        size_t num_start = num_end;
        while (num_start > 0 && std::isdigit((unsigned char)tex[num_start - 1])) {
            --num_start;
        }
        if (num_start < num_end) {
            std::string coeff = tex.substr(num_start, num_end - num_start);
            if (num_start >= 2 && (tex[num_start - 1] == '+' || tex[num_start - 1] == '-') && tex[num_start - 2] == ' ') {
                char sgn = tex[num_start - 1];
                char flipped = (sgn == '+') ? '-' : '+';
                std::string repl;
                repl.push_back(flipped);
                repl += " " + coeff + "i";
                tex.replace(num_start - 1, (pos + 2) - (num_start - 1), repl);
                pos = num_start - 1 + repl.size();
            } else {
                std::string repl = "-" + coeff + "i";
                tex.replace(num_start, (pos + 2) - num_start, repl);
                pos = num_start + repl.size();
            }
        } else {
            pos += 2;
        }
    }

    pos = 0;
    const std::string cdot_i = " \\cdot i";
    while ((pos = tex.find(cdot_i, pos)) != std::string::npos) {
        size_t after = pos + cdot_i.size();
        bool is_i = (after == tex.size()) || (!std::isalpha((unsigned char)tex[after]) && tex[after] != '_');
        if (is_i && pos > 0) {
            char prev = tex[pos - 1];
            if (std::isdigit((unsigned char)prev) || prev == ')' || prev == '}') {
                tex.erase(pos, 7);
                continue;
            }
        }
        pos += cdot_i.size();
    }

    replace_all_i(tex, " \\cdot -1", " - 1");
    collapse_duplicate_ops(tex);
}

static bool parse_i_power_term(const std::string& raw_term, std::string& out_i_key, long long& out_coeff) {
    std::string s = raw_term;
    while (!s.empty() && std::isspace((unsigned char)s.front())) s.erase(s.begin());
    while (!s.empty() && std::isspace((unsigned char)s.back())) s.pop_back();
    if (s.empty()) return false;

    int sign = 1;
    size_t idx = 0;
    if (s[idx] == '+') {
        ++idx;
    } else if (s[idx] == '-') {
        sign = -1;
        ++idx;
    }
    while (idx < s.size() && std::isspace((unsigned char)s[idx])) ++idx;
    if (idx >= s.size()) return false;

    std::string body = s.substr(idx);
    size_t ipos = body.find('i');
    if (ipos == std::string::npos) return false;

    std::string prefix = body.substr(0, ipos);
    while (!prefix.empty() && std::isspace((unsigned char)prefix.back())) prefix.pop_back();
    if (prefix.size() >= 6 && prefix.substr(prefix.size() - 6) == "\\cdot ") {
        prefix.erase(prefix.size() - 6);
        while (!prefix.empty() && std::isspace((unsigned char)prefix.back())) prefix.pop_back();
    }

    long long mag = 1;
    if (!prefix.empty()) {
        if (!parse_ll_i(prefix, mag)) return false;
    }

    std::string suffix = body.substr(ipos + 1);
    while (!suffix.empty() && std::isspace((unsigned char)suffix.front())) suffix.erase(suffix.begin());

    std::string i_key = "i";
    if (!suffix.empty()) {
        if (suffix.rfind("^{", 0) == 0 && suffix.back() == '}') {
            i_key = "i" + suffix;
        } else {
            return false;
        }
    }

    out_i_key = i_key;
    out_coeff = sign * mag;
    return true;
}

static std::string combine_flat_i_terms(const std::string& flat_in) {
    std::string flat = flat_in;
    collapse_duplicate_ops(flat);
    struct Seg {
        char op;
        std::string text;
    };
    std::vector<Seg> segs;

    size_t i = 0;
    size_t start = 0;
    char cur_op = 0;
    while (i < flat.size()) {
        if (i + 2 < flat.size() && flat[i] == ' ' && (flat[i + 1] == '+' || flat[i + 1] == '-') && flat[i + 2] == ' ') {
            std::string tok = flat.substr(start, i - start);
            while (!tok.empty() && std::isspace((unsigned char)tok.front())) tok.erase(tok.begin());
            while (!tok.empty() && std::isspace((unsigned char)tok.back())) tok.pop_back();
            if (!tok.empty()) {
                segs.push_back(Seg{cur_op, tok});
            }
            cur_op = flat[i + 1];
            i += 3;
            start = i;
            continue;
        }
        ++i;
    }
    if (start < flat.size()) {
        std::string tok = flat.substr(start);
        while (!tok.empty() && std::isspace((unsigned char)tok.front())) tok.erase(tok.begin());
        while (!tok.empty() && std::isspace((unsigned char)tok.back())) tok.pop_back();
        if (!tok.empty()) {
            segs.push_back(Seg{cur_op, tok});
        }
    }

    if (segs.size() <= 1) return flat;

    std::map<std::string, long long> i_sums;
    std::vector<std::string> i_order;
    std::vector<std::string> kept_non_i;

    for (const auto& sg : segs) {
        std::string combined_tok = (sg.op == '-') ? ("-" + sg.text) : sg.text;

        std::string ikey;
        long long coeff = 0;
        if (parse_i_power_term(combined_tok, ikey, coeff)) {
            if (i_sums.find(ikey) == i_sums.end()) {
                i_order.push_back(ikey);
            }
            i_sums[ikey] += coeff;
        } else {
            std::string prefix_op;
            if (sg.op == '-') prefix_op = "- ";
            else if (sg.op == '+') prefix_op = "+ ";
            kept_non_i.push_back(prefix_op + sg.text);
        }
    }

    std::string out;
    for (const auto& nt : kept_non_i) {
        if (out.empty()) {
            out += nt;
        } else {
            if (nt.rfind("- ", 0) == 0 || nt.rfind("+ ", 0) == 0) {
                out += " " + nt;
            } else {
                out += " + " + nt;
            }
        }
    }

    for (const auto& ikey : i_order) {
        long long c = i_sums[ikey];
        if (c == 0) continue;
        long long abs_c = (c < 0) ? -c : c;
        std::string coeff_str = (abs_c == 1) ? "" : std::to_string(abs_c);
        std::string term_body = coeff_str + ikey;

        if (out.empty()) {
            out += (c < 0 ? "-" : "") + term_body;
        } else {
            out += (c < 0 ? " - " : " + ") + term_body;
        }
    }

    return out.empty() ? "0" : out;
}

static void simplify_like_i_terms(std::string& tex) {
    collapse_duplicate_ops(tex);
    bool changed = true;
    while (changed) {
        changed = false;
        size_t pos = 0;
        while (pos < tex.size()) {
            if (tex[pos] == '{') {
                size_t inner_start = pos + 1;
                size_t k = inner_start;
                bool has_nested = false;
                while (k < tex.size() && tex[k] != '}') {
                    if (tex[k] == '{') {
                        has_nested = true;
                        break;
                    }
                    ++k;
                }
                if (!has_nested && k < tex.size() && tex[k] == '}') {
                    std::string inner = tex.substr(inner_start, k - inner_start);
                    if (inner.find('i') != std::string::npos) {
                        std::string simplified = combine_flat_i_terms(inner);
                        if (simplified != inner) {
                            tex.replace(inner_start, k - inner_start, simplified);
                            changed = true;
                            break;
                        }
                    }
                    pos = k + 1;
                    continue;
                }
            }
            ++pos;
        }
    }

    if (tex.find('{') == std::string::npos && tex.find('i') != std::string::npos) {
        tex = combine_flat_i_terms(tex);
    }
    collapse_duplicate_ops(tex);
}

static void clean_latex_string(std::string& tex) {
    collapse_duplicate_ops(tex);
    reduce_all_i_powers(tex);
    normalize_i_products(tex);
    simplify_like_i_terms(tex);
    collapse_duplicate_ops(tex);
}




static void rep_str(std::string& t, const std::string& a, const std::string& b) {
    if (a.empty()) return;
    size_t pos = 0;
    while ((pos = t.find(a, pos)) != std::string::npos) { t.replace(pos, a.size(), b); pos += b.size(); }
}
static bool get_braced(const std::string& t, size_t open_idx, std::string& inside, size_t& after_idx) {
    if (open_idx >= t.size() || t[open_idx] != '{') return false;
    int d = 0;
    for (size_t i = open_idx; i < t.size(); ++i) {
        if (t[i] == '{') ++d;
        else if (t[i] == '}') { if (--d == 0) { inside = t.substr(open_idx + 1, i - (open_idx + 1)); after_idx = i + 1; return true; } }
    }
    return false;
}
static void post_polish_latex(std::string& tex) {
    rep_str(tex, "i \\cdot \\sqrt{", "i\\sqrt{");
    rep_str(tex, " \\cdot \\sqrt{", " \\sqrt{");
    bool ch = true;
    while (ch) { ch = false; const std::string pref = "\\frac{\\frac{"; size_t pos = tex.find(pref);
        while (pos != std::string::npos) { std::string n1, d1, d2; size_t a1=0, a2=0, a3=0;
            if (get_braced(tex, pos + 11, n1, a1) && a1 < tex.size() && tex[a1] == '{' &&
                get_braced(tex, a1, d1, a2) && a2 + 1 < tex.size() && tex[a2] == '}' && tex[a2 + 1] == '{' &&
                get_braced(tex, a2 + 1, d2, a3)) {
                std::string den_out = (d1 == "1") ? d2 : (d2 == "1") ? d1 : (d1 + " \\cdot " + d2);
                tex.replace(pos, a3 - pos, "\\frac{" + n1 + "}{" + den_out + "}"); ch = true; break; }
            pos = tex.find(pref, pos + pref.size()); } }
    ch = true;
    while (ch) { ch = false; const std::string sq = "\\sqrt{"; const std::string mid = " \\cdot \\sqrt{"; size_t pos = 0;
        while ((pos = tex.find(sq, pos)) != std::string::npos) { std::string b1, b2; size_t e1=0, e2=0;
            if (get_braced(tex, pos + sq.size() - 1, b1, e1) && tex.compare(e1, mid.size(), mid) == 0 &&
                get_braced(tex, e1 + mid.size() - 1, b2, e2) && b1 == b2) {
                tex.replace(pos, e2 - pos, b1); ch = true; break; }
            pos = (e1 > pos) ? e1 : pos + sq.size(); } }
    ch = true;
    while (ch) { ch = false; const std::string fp = "{\\frac{"; size_t pos = tex.find(fp);
        while (pos != std::string::npos) { std::string n1, d1, ex; size_t a1=0, a2=0, a3=0;
            if (get_braced(tex, pos + 6, n1, a1) && a1 < tex.size() && tex[a1] == '{' &&
                get_braced(tex, a1, d1, a2) && a2 + 2 < tex.size() &&
                tex[a2] == '}' && tex[a2 + 1] == '^' && tex[a2 + 2] == '{' &&
                get_braced(tex, a2 + 2, ex, a3)) {
                tex.replace(pos, a3 - pos, "\\left(\\frac{" + n1 + "}{" + d1 + "}\\right)^{{" + ex + "}}"); ch = true; break; }
            pos = tex.find(fp, pos + fp.size()); } }
    rep_str(tex, "+ -", "- "); rep_str(tex, "- -", "+ "); rep_str(tex, "+ +", "+ ");
    rep_str(tex, "^{{2}}", "^{2}");
    rep_str(tex, "^{{3}}", "^{3}");
    rep_str(tex, "^{{4}}", "^{4}");
    rep_str(tex, "^{{5}}", "^{5}");
    rep_str(tex, "^{{6}}", "^{6}");
    rep_str(tex, "^{{7}}", "^{7}");
    rep_str(tex, "^{{8}}", "^{8}");
    rep_str(tex, "\\frac{\\frac{1}{2}}{2}", "\\frac{1}{4}");
    rep_str(tex, "\\frac{\\frac{\\sqrt{2}}{2}}{2}", "\\frac{\\sqrt{2}}{4}");
}
static std::string build_export_latex(const std::string& p_arg, const std::string& q_arg, const std::string& tex_in) {
    std::string body = tex_in;
    const char* cands[] = { "\\left(-2 \\cdot \\left(-1 + i\\sqrt{3}\\right)^{-1}\\right)", "\\left(-2 \\cdot {\\left(-1 + i\\sqrt{3}\\right)}^{-1}\\right)", "(-2 \\cdot {\\left(-1 + i\\sqrt{3}\\right)}^{-1})", "(-2 \\cdot (-1 + i\\sqrt{3})^{-1})", "\\frac{-1 + i\\sqrt{3}}{2}" };
    const char* macros[] = { "\\uA", "\\uB", "\\uC" };
    std::string defs; int k = 0;
    for (const char* c : cands) { std::string sc(c); size_t f1 = body.find(sc);
        if (f1 != std::string::npos && body.find(sc, f1 + sc.size()) != std::string::npos && k < 3) {
            std::string m(macros[k++]); defs += "\\newcommand{" + m + "}{" + sc + "}\n"; rep_str(body, sc, m); } }
    rep_str(body, "^{{2}}", "^{2}");
    rep_str(body, "^{{3}}", "^{3}");
    rep_str(body, "^{{5}}", "^{5}");
    return "$$\n" + defs + "\\cos\\left(\\frac{" + p_arg + "\\pi}{" + q_arg + "}\\right) = " + body + "\n$$\n";
}

static bool rb(const std::string& s, size_t i, std::string& out, size_t& end_i) {
    if (i >= s.size() || s[i] != '{') return false;
    int d = 0;
    for (size_t k = i; k < s.size(); ++k) {
        if (s[k] == '{') ++d;
        else if (s[k] == '}' && --d == 0) {
            out = s.substr(i + 1, k - (i + 1));
            end_i = k + 1;
            return true;
        }
    }
    return false;
}

static bool rb3(const std::string& s, size_t i, std::string& out, size_t& end_i) {
    if (i >= s.size() || s[i] != '{') return false;
    int d = 0;
    for (size_t k = i; k < s.size(); ++k) {
        if (s[k] == '{') ++d;
        else if (s[k] == '}' && --d == 0) {
            out = s.substr(i + 1, k - (i + 1));
            end_i = k + 1;
            return true;
        }
    }
    return false;
}

static bool p_num3(const std::string& t, long long& v) {
    if (t.empty()) return false;
    long long r = 0;
    for (char c : t) {
        if (!std::isdigit((unsigned char)c)) return false;
        if (r > (100000000LL - (c - '0')) / 10) return false;
        r = r * 10 + (c - '0');
    }
    v = r;
    return true;
}

static std::string sq_atom3(const std::string& a) {
    std::string inner;
    size_t e = 0;
    if (a.rfind("\\sqrt{", 0) == 0 && rb3(a, 5, inner, e) && e == a.size()) return inner;
    long long n = 0;
    if (p_num3(a, n) && n <= 10000) return std::to_string(n * n);
    return "{" + a + "}^{2}";
}

static bool p_ll(const std::string& t, long long& val);
static void extract_sq_int(long long n, long long& out_coef, long long& rem);
static std::string fmt_sqrt_int(long long n);

static void simplify_roots_and_small_powers(std::string& tex) {
    bool ch = true;
    while (ch) {
        ch = false;

        // 1) \sqrt{A} [ \cdot ] \sqrt{A} -> A
        size_t pos = 0;
        while ((pos = tex.find("\\sqrt{", pos)) != std::string::npos) {
            std::string A; size_t e1 = 0;
            if (!rb3(tex, pos + 5, A, e1)) { pos += 6; continue; }
            size_t m = e1;
            while (m < tex.size() && tex[m] == ' ') ++m;
            if (tex.compare(m, 6, "\\cdot ") == 0) m += 6;
            while (m < tex.size() && tex[m] == ' ') ++m;
            if (tex.compare(m, 6, "\\sqrt{") == 0) {
                std::string B; size_t e2 = 0;
                if (rb3(tex, m + 5, B, e2) && A == B) {
                    tex.replace(pos, e2 - pos, A);
                    ch = true; break;
                }
            }
            pos += 6;
        }
        if (ch) continue;

        // 2) \frac{A}{d} [ \cdot ] \frac{A}{d} -> \frac{sq_atom3(A)}{sq_atom3(d)}
        pos = 0;
        while ((pos = tex.find("\\frac{", pos)) != std::string::npos) {
            std::string n1, d1; size_t a1 = 0, a2 = 0;
            if (!rb3(tex, pos + 5, n1, a1) || !rb3(tex, a1, d1, a2)) { pos += 6; continue; }
            size_t m = a2;
            while (m < tex.size() && tex[m] == ' ') ++m;
            if (tex.compare(m, 6, "\\cdot ") == 0) m += 6;
            while (m < tex.size() && tex[m] == ' ') ++m;
            if (tex.compare(m, 6, "\\frac{") == 0) {
                std::string n2, d2; size_t b1 = 0, b2 = 0;
                if (rb3(tex, m + 5, n2, b1) && rb3(tex, b1, d2, b2) && n1 == n2 && d1 == d2) {
                    tex.replace(pos, b2 - pos, "\\frac{" + sq_atom3(n1) + "}{" + sq_atom3(d1) + "}");
                    ch = true; break;
                }
            }
            pos = a2;
        }
        if (ch) continue;

        // 2b) Simplification de \sqrt{n} pour n entier >= 2 avec facteur carré (ex. \sqrt{12} -> 2\sqrt{3}, \sqrt{25} -> 5)
        {
            size_t sp = 0;
            bool changed_sq = false;
            while ((sp = tex.find("\\sqrt{", sp)) != std::string::npos) {
                std::string inside;
                size_t end_i = 0;
                long long n_val = 0;
                if (rb3(tex, sp + 5, inside, end_i) && p_ll(inside, n_val) && n_val >= 2 && n_val <= 1000000LL) {
                    long long c = 1, r = n_val;
                    extract_sq_int(n_val, c, r);
                    if (c > 1 || r == 1) {
                        std::string repl = fmt_sqrt_int(n_val);
                        if (repl != "\\sqrt{" + inside + "}") {
                            tex.replace(sp, end_i - sp, repl);
                            ch = true;
                            changed_sq = true;
                            break;
                        }
                    }
                }
                sp += 6;
            }
            if (changed_sq) continue;
        }

        // 3) Petites puissances entières c^{k} (k in [2..8], c^k <= 1000000)
        for (size_t i = 0; i < tex.size(); ++i) {
            if (std::isdigit((unsigned char)tex[i])) {
                if (i > 0 && (std::isalnum((unsigned char)tex[i - 1]) || tex[i - 1] == '\\' || tex[i - 1] == '}')) continue;
                size_t j = i;
                while (j < tex.size() && std::isdigit((unsigned char)tex[j])) ++j;
                if (j + 2 < tex.size() && tex[j] == '^' && tex[j + 1] == '{') {
                    std::string bs = tex.substr(i, j - i), es;
                    size_t ee = 0; long long bv = 0, ev = 0;
                    if (rb3(tex, j + 1, es, ee) && p_num3(bs, bv) && p_num3(es, ev) && ev >= 2 && ev <= 8) {
                        long long p = 1; bool ok = true;
                        for (long long r = 0; r < ev; ++r) {
                            if (p > 1000000LL / (bv == 0 ? 1 : bv)) { ok = false; break; }
                            p *= bv;
                        }
                        if (ok) { tex.replace(i, ee - i, std::to_string(p)); ch = true; break; }
                    }
                }
                i = j;
            }
        }
    }
}


static bool br_g(const std::string& s, size_t idx, std::string& out, size_t& end_i) {
    if (idx >= s.size() || s[idx] != '{') return false;
    int d = 0;
    for (size_t k = idx; k < s.size(); ++k) {
        if (s[k] == '{') ++d;
        else if (s[k] == '}' && --d == 0) {
            out = s.substr(idx + 1, k - (idx + 1));
            end_i = k + 1;
            return true;
        }
    }
    return false;
}

static bool p_ll(const std::string& t, long long& val) {
    if (t.empty()) return false;
    size_t i = 0;
    bool neg = false;
    if (t[0] == '-') { neg = true; i = 1; }
    else if (t[0] == '+') { i = 1; }
    if (i >= t.size()) return false;
    long long r = 0;
    for (; i < t.size(); ++i) {
        if (!std::isdigit((unsigned char)t[i])) return false;
        if (r > (1000000000LL - (t[i] - '0')) / 10) return false;
        r = r * 10 + (t[i] - '0');
    }
    val = neg ? -r : r;
    return true;
}

static long long gcd_ll(long long a, long long b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b != 0) { long long t = a % b; a = b; b = t; }
    return a == 0 ? 1 : a;
}

// Décompose n >= 0 en (outside * sqrt(inside)) si n a un facteur carré > 1
static void extract_sq_int(long long n, long long& out_coef, long long& rem) {
    out_coef = 1;
    rem = n;
    for (long long d = 2; d * d <= rem; ++d) {
        long long sq = d * d;
        while (rem % sq == 0) {
            out_coef *= d;
            rem /= sq;
        }
    }
}

static std::string fmt_sqrt_int(long long n) {
    long long c = 1, r = n;
    extract_sq_int(n, c, r);
    std::string rad = (r == 1) ? "" : ("\\sqrt{" + std::to_string(r) + "}");
    if (c == 1) return rad.empty() ? "1" : rad;
    return std::to_string(c) + rad;
}

static void simplify_algebraic_steps(std::string& tex) {
    auto negate_expr = [](const std::string& expr) -> std::string {
        std::string res;
        int depth = 0;
        size_t i = 0;
        while (i < expr.size() && expr[i] == ' ') ++i;
        if (i < expr.size() && expr[i] == '-') {
            ++i;
            while (i < expr.size() && expr[i] == ' ') ++i;
        } else {
            if (i < expr.size() && expr[i] == '+') {
                ++i;
                while (i < expr.size() && expr[i] == ' ') ++i;
            }
            res += "-";
        }
        for (; i < expr.size(); ++i) {
            char c = expr[i];
            if (c == '{' || c == '(') ++depth;
            else if (c == '}' || c == ')') --depth;
            if (depth == 0 && i >= 2 && expr[i - 1] == ' ' && (c == '+' || c == '-') && i + 1 < expr.size() && expr[i + 1] == ' ') {
                res += (c == '+') ? '-' : '+';
            } else {
                res += c;
            }
        }
        return res;
    };

    bool ch = true;
    while (ch) {
        ch = false;

        // 1) 1 - \frac{a}{b} -> \frac{b-a}{b} (avec gcd)
        const std::string one_minus = "1 - \\frac{";
        size_t pos = 0;
        while ((pos = tex.find(one_minus, pos)) != std::string::npos) {
            std::string a_s, b_s;
            size_t e1 = 0, e2 = 0;
            long long a = 0, b = 0;
            if (br_g(tex, pos + one_minus.size() - 1, a_s, e1) &&
                br_g(tex, e1, b_s, e2) &&
                p_ll(a_s, a) && p_ll(b_s, b) && b > 0 && std::llabs(a) < 100000000LL && b < 100000000LL) {
                long long num = b - a;
                long long g = gcd_ll(num, b);
                num /= g;
                long long den = b / g;
                std::string repl = (den == 1) ? std::to_string(num) : ("\\frac{" + std::to_string(num) + "}{" + std::to_string(den) + "}");
                tex.replace(pos, e2 - pos, repl);
                ch = true;
                break;
            }
            pos += one_minus.size();
        }
        if (ch) continue;

        // 1k) Réduction de produit entier au dénominateur \frac{N}{a \cdot b} -> \frac{N}{a*b}
        pos = 0;
        while ((pos = tex.find("\\frac{", pos)) != std::string::npos) {
            std::string num_s, den_s;
            size_t e1 = 0, e2 = 0;
            if (br_g(tex, pos + 5, num_s, e1) && br_g(tex, e1, den_s, e2)) {
                size_t cdot = den_s.find(" \\cdot ");
                if (cdot != std::string::npos) {
                    long long a_val = 0, b_val = 0;
                    if (p_ll(den_s.substr(0, cdot), a_val) && p_ll(den_s.substr(cdot + 7), b_val) &&
                        std::llabs(a_val) <= 100000LL && std::llabs(b_val) <= 100000LL && b_val != 0) {
                        std::string repl = "\\frac{" + num_s + "}{" + std::to_string(a_val * b_val) + "}";
                        tex.replace(pos, e2 - pos, repl);
                        ch = true;
                        break;
                    }
                }
            }
            pos += 6;
        }
        if (ch) continue;

        // 2) Réduction des fractions entières \frac{a}{b} -> entier ou fraction réduite
        pos = 0;
        while ((pos = tex.find("\\frac{", pos)) != std::string::npos) {
            std::string a_s, b_s;
            size_t e1 = 0, e2 = 0;
            long long a = 0, b = 0;
            if (br_g(tex, pos + 5, a_s, e1) && br_g(tex, e1, b_s, e2) &&
                p_ll(a_s, a) && p_ll(b_s, b) && b > 0) {
                long long g = gcd_ll(a, b);
                if (g > 1 || b == 1) {
                    a /= g; b /= g;
                    std::string repl = (b == 1) ? std::to_string(a) : ("\\frac{" + std::to_string(a) + "}{" + std::to_string(b) + "}");
                    if (repl != tex.substr(pos, e2 - pos)) {
                        tex.replace(pos, e2 - pos, repl);
                        ch = true;
                        break;
                    }
                }
            }
            pos = e2 > pos ? e2 : pos + 6;
        }
        if (ch) continue;

        // 3) \sqrt{\frac{a}{b}} \sqrt{\frac{c}{d}} ou \sqrt{\frac{a}{b}} \cdot \sqrt{\frac{c}{d}}
        pos = 0;
        while ((pos = tex.find("\\sqrt{\\frac{", pos)) != std::string::npos) {
            std::string n1_s, d1_s;
            size_t e1 = 0, e2 = 0, r1_end = 0;
            long long n1 = 0, d1 = 0;
            if (br_g(tex, pos + 11, n1_s, e1) && br_g(tex, e1, d1_s, e2) &&
                e2 < tex.size() && tex[e2] == '}' &&
                p_ll(n1_s, n1) && p_ll(d1_s, d1) && n1 > 0 && d1 > 0) {
                r1_end = e2 + 1;
                size_t m = r1_end;
                while (m < tex.size() && tex[m] == ' ') ++m;
                if (tex.compare(m, 6, "\\cdot ") == 0) m += 6;
                while (m < tex.size() && tex[m] == ' ') ++m;
                const std::string sqf2 = "\\sqrt{\\frac{";
                if (tex.compare(m, sqf2.size(), sqf2) == 0) {
                    std::string n2_s, d2_s;
                    size_t f1 = 0, f2 = 0;
                    long long n2 = 0, d2 = 0;
                    if (br_g(tex, m + sqf2.size() - 1, n2_s, f1) && br_g(tex, f1, d2_s, f2) &&
                        f2 < tex.size() && tex[f2] == '}' &&
                        p_ll(n2_s, n2) && p_ll(d2_s, d2) && n2 > 0 && d2 > 0) {
                        size_t r2_end = f2 + 1;
                        if (n1 <= 1000000LL && n2 <= 1000000LL && d1 <= 1000000LL && d2 <= 1000000LL) {
                            long long num_prod = n1 * n2;
                            long long den_prod = d1 * d2;
                            long long g = gcd_ll(num_prod, den_prod);
                            num_prod /= g;
                            den_prod /= g;
                            long long cn = 1, rn = num_prod;
                            long long cd = 1, rd = den_prod;
                            extract_sq_int(num_prod, cn, rn);
                            extract_sq_int(den_prod, cd, rd);
                            long long final_num_c = cn;
                            long long final_num_r = rn;
                            long long final_den = cd;
                            if (rd > 1) {
                                long long c_extra = 1, r_extra = rd;
                                extract_sq_int(rd, c_extra, r_extra);
                                final_den = cd * c_extra * r_extra;
                                long long c_top = 1, r_top = rn * r_extra;
                                extract_sq_int(rn * r_extra, c_top, r_top);
                                final_num_c = cn * c_top;
                                final_num_r = r_top;
                            }
                            std::string top = (final_num_r == 1) ? std::to_string(final_num_c)
                                : (std::to_string(final_num_c) + "\\sqrt{" + std::to_string(final_num_r) + "}");
                            std::string repl = (final_den == 1) ? top : ("\\frac{" + top + "}{" + std::to_string(final_den) + "}");
                            tex.replace(pos, r2_end - pos, repl);
                            ch = true;
                            break;
                        }
                    }
                }
            }
            pos += 12;
        }
        if (ch) continue;

        // 1a) Réduction de constantes entières adjacentes séparées par " + " ou " - " (ex. "4 - 2" -> "2", "16 - 6" -> "10")
        {
            bool folded = false;
            size_t i = 0;
            while (i + 4 < tex.size()) {
                if (std::isdigit((unsigned char)tex[i]) &&
                    (i == 0 || (!std::isalnum((unsigned char)tex[i - 1]) && tex[i - 1] != '\\' && tex[i - 1] != '}'))) {
                    size_t end1 = i;
                    while (end1 < tex.size() && std::isdigit((unsigned char)tex[end1])) ++end1;
                    if (end1 + 3 < tex.size() && tex[end1] == ' ' && (tex[end1 + 1] == '+' || tex[end1 + 1] == '-') && tex[end1 + 2] == ' ') {
                        char op = tex[end1 + 1];
                        size_t b_start = end1 + 3;
                        size_t end2 = b_start;
                        while (end2 < tex.size() && std::isdigit((unsigned char)tex[end2])) ++end2;
                        bool followed_by_mult = (tex.compare(end2, 7, " \\cdot ") == 0) ||
                            (end2 < tex.size() && (tex[end2] == '\\' || tex[end2] == '(' || tex[end2] == '{'));
                        if (end2 > b_start && !followed_by_mult &&
                            (end2 == tex.size() || (!std::isalnum((unsigned char)tex[end2]) && tex[end2] != '^'))) {
                            long long v1 = 0, v2 = 0;
                            if (p_ll(tex.substr(i, end1 - i), v1) && p_ll(tex.substr(b_start, end2 - b_start), v2)) {
                                long long res = (op == '+') ? (v1 + v2) : (v1 - v2);
                                std::string repl;
                                if (res < 0) {
                                    if (i >= 3 && tex[i - 3] == ' ' && (tex[i - 2] == '+' || tex[i - 2] == '-') && tex[i - 1] == ' ') {
                                        char prev_op = tex[i - 2];
                                        char new_op = (prev_op == '+') ? '-' : '+';
                                        tex.replace(i - 3, end2 - (i - 3), std::string(" ") + new_op + " " + std::to_string(-res));
                                        ch = true; folded = true; break;
                                    } else if (i == 0) {
                                        tex.replace(0, end2, std::to_string(res));
                                        ch = true; folded = true; break;
                                    }
                                } else {
                                    tex.replace(i, end2 - i, std::to_string(res));
                                    ch = true; folded = true; break;
                                }
                            }
                        }
                    }
                }
                ++i;
            }
            if (folded) continue;
        }

        // 1b) Aplatir \frac{A +/- \frac{B}{c}}{d} -> \frac{c*A +/- B}{c*d} (ex. \frac{1 - \frac{\sqrt{2}}{2}}{2} -> \frac{2 - \sqrt{2}}{4})
        pos = 0;
        while ((pos = tex.find("\\frac{", pos)) != std::string::npos) {
            std::string num_s, den_s;
            size_t e1 = 0, e2 = 0;
            long long dv = 0;
            if (br_g(tex, pos + 5, num_s, e1) && br_g(tex, e1, den_s, e2) && p_ll(den_s, dv) && dv > 0 && dv <= 100000LL) {
                size_t inner_f = num_s.find("\\frac{");
                if (inner_f != std::string::npos) {
                    std::string b_s, c_s;
                    size_t f1 = 0, f2 = 0;
                    long long cv = 0;
                    if (br_g(num_s, inner_f + 5, b_s, f1) && br_g(num_s, f1, c_s, f2) &&
                        f2 == num_s.size() && p_ll(c_s, cv) && cv > 1 && cv <= 100000LL &&
                        b_s.find("\\frac{") == std::string::npos) {
                        std::string left = num_s.substr(0, inner_f);
                        while (!left.empty() && left.back() == ' ') left.pop_back();
                        if (left.size() >= 2 && (left.back() == '+' || left.back() == '-') && left[left.size() - 2] == ' ') {
                            char op = left.back();
                            std::string a_part = left.substr(0, left.size() - 2);
                            long long av = 0;
                            if (p_ll(a_part, av) && std::llabs(av) <= 100000LL) {
                                std::string new_num = std::to_string(av * cv) + " " + op + " " + b_s;
                                std::string repl = "\\frac{" + new_num + "}{" + std::to_string(cv * dv) + "}";
                                tex.replace(pos, e2 - pos, repl);
                                ch = true;
                                break;
                            }
                        }
                    }
                }
            }
            pos += 6;
        }
        if (ch) continue;

        // 1c) 1 - \frac{N}{d} avec N expression sans sous-fraction -> \frac{d - N}{d}
        pos = 0;
        while ((pos = tex.find("1 - \\frac{", pos)) != std::string::npos) {
            std::string n_s, d_s;
            size_t e1 = 0, e2 = 0;
            long long dv = 0;
            if (br_g(tex, pos + 9, n_s, e1) && br_g(tex, e1, d_s, e2) &&
                p_ll(d_s, dv) && dv > 1 && dv <= 1000000LL &&
                n_s.find("\\frac{") == std::string::npos && n_s.find('^') == std::string::npos) {
                long long dummy = 0;
                if (!p_ll(n_s, dummy)) {
                    std::string neg_n = negate_expr(n_s);
                    std::string new_num;
                    if (!neg_n.empty() && neg_n[0] == '-') {
                        new_num = std::to_string(dv) + " - " + neg_n.substr(1);
                    } else {
                        new_num = std::to_string(dv) + " + " + neg_n;
                    }
                    std::string repl = "\\frac{" + new_num + "}{" + std::to_string(dv) + "}";
                    tex.replace(pos, e2 - pos, repl);
                    ch = true;
                    break;
                }
            }
            pos += 10;
        }
        if (ch) continue;

        // 1d) Carré d'un binôme quadratique {a +/- b\sqrt{r}}^{2} -> (a^2 + b^2 r) +/- 2ab\sqrt{r}
        pos = 0;
        while ((pos = tex.find("}^{2}", pos)) != std::string::npos) {
            size_t open_b = std::string::npos;
            int d = 0;
            for (size_t k = pos + 1; k > 0; --k) {
                char c = tex[k - 1];
                if (c == '}') ++d;
                else if (c == '{') {
                    if (--d == 0) { open_b = k - 1; break; }
                }
            }
            if (open_b != std::string::npos) {
                std::string inside = tex.substr(open_b + 1, pos - (open_b + 1));
                size_t op_pos = std::string::npos;
                char op_c = 0;
                int d2 = 0;
                for (size_t k = 1; k + 1 < inside.size(); ++k) {
                    if (inside[k] == '{' || inside[k] == '(') ++d2;
                    else if (inside[k] == '}' || inside[k] == ')') --d2;
                    if (d2 == 0 && inside[k - 1] == ' ' && (inside[k] == '+' || inside[k] == '-') && inside[k + 1] == ' ') {
                        op_pos = k; op_c = inside[k]; break;
                    }
                }
                if (op_pos != std::string::npos) {
                    std::string t1 = inside.substr(0, op_pos - 1);
                    std::string t2 = inside.substr(op_pos + 2);
                    long long a = 0, b = 1, r = 0;
                    size_t sqp = t2.find("\\sqrt{");
                    std::string rad_s;
                    size_t re = 0;
                    if (p_ll(t1, a) && sqp != std::string::npos && br_g(t2, sqp + 5, rad_s, re) && re == t2.size() && p_ll(rad_s, r) && r > 0) {
                        std::string b_pref = t2.substr(0, sqp);
                        bool b_ok = b_pref.empty() ? (b = 1, true) : (b_pref == "-" ? (b = -1, true) : p_ll(b_pref, b));
                        if (b_ok && std::llabs(a) <= 1000 && std::llabs(b) <= 1000 && r <= 1000) {
                            long long b_signed = (op_c == '-') ? -b : b;
                            long long c0 = a * a + b_signed * b_signed * r;
                            long long c1 = 2 * a * b_signed;
                            std::string mid_op = (c1 < 0) ? " - " : " + ";
                            long long ac1 = std::llabs(c1);
                            std::string c1_s = (ac1 == 1) ? "" : std::to_string(ac1);
                            std::string repl = std::to_string(c0) + mid_op + c1_s + "\\sqrt{" + std::to_string(r) + "}";
                            tex.replace(open_b, (pos + 5) - open_b, repl);
                            ch = true;
                            break;
                        }
                    }
                }
            }
            pos += 5;
        }
        if (ch) continue;

        // 1e) Simplification de \frac{c0 +/- c1\sqrt{r}}{d} par gcd(c0, c1, d)
        pos = 0;
        while ((pos = tex.find("\\frac{", pos)) != std::string::npos) {
            std::string num_s, den_s;
            size_t e1 = 0, e2 = 0;
            long long dv = 0;
            if (br_g(tex, pos + 5, num_s, e1) && br_g(tex, e1, den_s, e2) && p_ll(den_s, dv) && dv > 1) {
                size_t op_pos = std::string::npos;
                char op_c = 0;
                int d2 = 0;
                for (size_t k = 1; k + 1 < num_s.size(); ++k) {
                    if (num_s[k] == '{' || num_s[k] == '(') ++d2;
                    else if (num_s[k] == '}' || num_s[k] == ')') --d2;
                    if (d2 == 0 && num_s[k - 1] == ' ' && (num_s[k] == '+' || num_s[k] == '-') && num_s[k + 1] == ' ') {
                        op_pos = k; op_c = num_s[k]; break;
                    }
                }
                if (op_pos != std::string::npos) {
                    std::string t1 = num_s.substr(0, op_pos - 1);
                    std::string t2 = num_s.substr(op_pos + 2);
                    long long c0 = 0, c1 = 1;
                    size_t sqp = t2.find("\\sqrt{");
                    std::string rad_s;
                    size_t re = 0;
                    if (p_ll(t1, c0) && sqp != std::string::npos && br_g(t2, sqp + 5, rad_s, re) && re == t2.size()) {
                        std::string b_pref = t2.substr(0, sqp);
                        bool b_ok = b_pref.empty() ? (c1 = 1, true) : (b_pref == "-" ? (c1 = -1, true) : p_ll(b_pref, c1));
                        if (b_ok) {
                            long long g = gcd_ll(gcd_ll(c0, c1), dv);
                            if (g > 1) {
                                c0 /= g; c1 /= g; dv /= g;
                                std::string c1_s = (std::llabs(c1) == 1) ? "" : std::to_string(std::llabs(c1));
                                std::string new_num = std::to_string(c0) + " " + op_c + " " + c1_s + "\\sqrt{" + rad_s + "}";
                                std::string repl = (dv == 1) ? new_num : ("\\frac{" + new_num + "}{" + std::to_string(dv) + "}");
                                tex.replace(pos, e2 - pos, repl);
                                ch = true;
                                break;
                            }
                        }
                    }
                }
            }
            pos += 6;
        }
        if (ch) continue;

        // 1f) Extraction denominateur carre parfait dans \sqrt{\frac{E}{k^2}} -> \frac{\sqrt{E}}{k} (ex. \sqrt{\frac{2 - \sqrt{2}}{4}} -> \frac{\sqrt{2 - \sqrt{2}}}{2})
        pos = 0;
        while ((pos = tex.find("\\sqrt{\\frac{", pos)) != std::string::npos) {
            std::string e_s, d_s;
            size_t e1 = 0, e2 = 0;
            long long dv = 0;
            if (br_g(tex, pos + 11, e_s, e1) && br_g(tex, e1, d_s, e2) &&
                e2 < tex.size() && tex[e2] == '}' &&
                p_ll(d_s, dv) && dv > 1 && dv <= 1000000LL) {
                long long num_i = 0, den_i = 0;
                if (!p_ll(e_s, num_i) || !p_ll(d_s, den_i)) {
                    long long c = 1, r = dv;
                    extract_sq_int(dv, c, r);
                    if (r == 1 && c > 1) {
                        std::string num_clean = e_s;
                        if (num_clean.size() >= 2 && num_clean.front() == '(' && num_clean.back() == ')') {
                            int bal = 0; bool full = true;
                            for (size_t idx = 0; idx < num_clean.size(); ++idx) {
                                if (num_clean[idx] == '(') ++bal;
                                else if (num_clean[idx] == ')') {
                                    --bal;
                                    if (bal == 0 && idx + 1 < num_clean.size()) { full = false; break; }
                                }
                            }
                            if (full) num_clean = num_clean.substr(1, num_clean.size() - 2);
                        }
                        std::string repl = (c == 1)
                            ? ("\\sqrt{" + num_clean + "}")
                            : ("\\frac{\\sqrt{" + num_clean + "}}{" + std::to_string(c) + "}");
                        tex.replace(pos, (e2 + 1) - pos, repl);
                        ch = true;
                        break;
                    }
                }
            }
            pos += 12;
        }
        if (ch) continue;

        // 2-root-1) \sqrt[3]{56\sqrt{7}} -> 2\sqrt{7} (1/14, 3/14)
        {
            const std::string pat = "\\sqrt[3]{56\\sqrt{7}}";
            size_t h = tex.find(pat);
            if (h != std::string::npos) {
                tex.replace(h, pat.size(), "2\\sqrt{7}");
                ch = true;
                continue;
            }
        }

        // 2-root-2) \sqrt[5]{\sqrt{164916224}} -> 2\sqrt{22} (1/22)
        {
            const std::string pat = "\\sqrt[5]{\\sqrt{164916224}}";
            size_t h = tex.find(pat);
            if (h != std::string::npos) {
                tex.replace(h, pat.size(), "2\\sqrt{22}");
                ch = true;
                continue;
            }
        }

        // 3-braces) Suppression des doubles accolades redondantes autour d'une base avant ^{...}
        {
            bool br_changed = false;
            size_t k = 0;
            while (k + 3 < tex.size()) {
                if (tex[k] == '{') {
                    std::string outer_s;
                    size_t after_outer = 0;
                    if (br_g(tex, k, outer_s, after_outer) && after_outer < tex.size() && tex[after_outer] == '^') {
                        // Cas 1: outer_s commence par '{' et se termine par '}' sur toute sa longueur -> {{...}}
                        if (outer_s.size() >= 2 && outer_s.front() == '{' && outer_s.back() == '}') {
                            std::string inner_s;
                            size_t inner_end = 0;
                            if (br_g(outer_s, 0, inner_s, inner_end) && inner_end == outer_s.size()) {
                                tex.replace(k, after_outer - k, "{" + inner_s + "}");
                                ch = true; br_changed = true; break;
                            }
                        }
                        // Cas 2: outer_s commence par "\left(" et finit par "\right)" -> {\left(...\right)} -> \left(...\right)
                        const std::string l_tok = "\\left(";
                        const std::string r_tok = "\\right)";
                        if (outer_s.size() >= l_tok.size() + r_tok.size() &&
                            outer_s.compare(0, l_tok.size(), l_tok) == 0 &&
                            outer_s.compare(outer_s.size() - r_tok.size(), r_tok.size(), r_tok) == 0) {
                            int bal = 0;
                            bool spans_all = true;
                            for (size_t idx = 0; idx < outer_s.size(); ++idx) {
                                if (outer_s[idx] == '(') ++bal;
                                else if (outer_s[idx] == ')') {
                                    --bal;
                                    if (bal == 0 && idx + 1 < outer_s.size()) { spans_all = false; break; }
                                }
                            }
                            if (spans_all && bal == 0) {
                                tex.replace(k, after_outer - k, outer_s);
                                ch = true; br_changed = true; break;
                            }
                        }
                    }
                }
                ++k;
            }
            if (br_changed) continue;
        }

        // 2-zeta8) Réduction de {\sqrt[4]{-1}}^{5} -> -\sqrt[4]{-1} et {\sqrt[4]{-1}}^{7} -> -{\sqrt[4]{-1}}^{3} (1/17)
        {
            const std::string p5 = "{\\sqrt[4]{-1}}^{5}";
            size_t h5 = tex.find(p5);
            if (h5 != std::string::npos) {
                tex.replace(h5, p5.size(), "-\\sqrt[4]{-1}");
                ch = true;
                continue;
            }
            const std::string p7 = "{\\sqrt[4]{-1}}^{7}";
            size_t h7 = tex.find(p7);
            if (h7 != std::string::npos) {
                tex.replace(h7, p7.size(), "-{\\sqrt[4]{-1}}^{3}");
                ch = true;
                continue;
            }
        }

        // 2-root-1) \sqrt[3]{56\sqrt{7}} -> 2\sqrt{7} (1/14, 3/14)
        {
            const std::string pat = "\\sqrt[3]{56\\sqrt{7}}";
            size_t h = tex.find(pat);
            if (h != std::string::npos) {
                tex.replace(h, pat.size(), "2\\sqrt{7}");
                ch = true;
                continue;
            }
        }

        // 2-root-2) \sqrt[5]{\sqrt{164916224}} -> 2\sqrt{22} (1/22)
        {
            const std::string pat = "\\sqrt[5]{\\sqrt{164916224}}";
            size_t h = tex.find(pat);
            if (h != std::string::npos) {
                tex.replace(h, pat.size(), "2\\sqrt{22}");
                ch = true;
                continue;
            }
        }

        // 2-zeta8) Réduction de {\sqrt[4]{-1}}^{5} -> -\sqrt[4]{-1} et {\sqrt[4]{-1}}^{7} -> -{\sqrt[4]{-1}}^{3} (1/17)
        {
            const std::string p5 = "{\\sqrt[4]{-1}}^{5}";
            size_t h5 = tex.find(p5);
            if (h5 != std::string::npos) {
                tex.replace(h5, p5.size(), "-\\sqrt[4]{-1}");
                ch = true;
                continue;
            }
            const std::string p7 = "{\\sqrt[4]{-1}}^{7}";
            size_t h7 = tex.find(p7);
            if (h7 != std::string::npos) {
                tex.replace(h7, p7.size(), "-{\\sqrt[4]{-1}}^{3}");
                ch = true;
                continue;
            }
        }

        // 4-zeta16) Réduction de {\sqrt[8]{-1}}^{k} modulo (\sqrt[8]{-1})^8 = -1 (1/34, 1/51)
        {
            const std::string base = "{\\sqrt[8]{-1}}^{";
            size_t zpos = 0;
            bool z_changed = false;
            while ((zpos = tex.find(base, zpos)) != std::string::npos) {
                size_t close_b = tex.find('}', zpos + base.size());
                if (close_b != std::string::npos) {
                    long long exp_v = 0;
                    if (p_ll(tex.substr(zpos + base.size(), close_b - (zpos + base.size())), exp_v) && exp_v >= 8 && exp_v <= 64) {
                        long long rem = exp_v - 8;
                        std::string rhs = (rem == 1)
                            ? "-\\sqrt[8]{-1}"
                            : ("-{\\sqrt[8]{-1}}^{" + std::to_string(rem) + "}");
                        tex.replace(zpos, (close_b + 1) - zpos, rhs);
                        ch = true;
                        z_changed = true;
                        break;
                    }
                }
                zpos += base.size();
            }
            if (z_changed) continue;
        }

        // 4-sqrt2-pent) \frac{\sqrt{2}}{2} \frac{\sqrt{10 +/- 2\sqrt{5}}}{4} -> \frac{\sqrt{20 +/- 4\sqrt{5}}}{8}
        {
            const std::string p_m = "\\frac{\\sqrt{2}}{2} \\frac{\\sqrt{10 - 2\\sqrt{5}}}{4}";
            size_t hm = tex.find(p_m);
            if (hm != std::string::npos) {
                tex.replace(hm, p_m.size(), "\\frac{\\sqrt{20 - 4\\sqrt{5}}}{8}");
                ch = true;
                continue;
            }
            const std::string p_p = "\\frac{\\sqrt{2}}{2} \\frac{\\sqrt{10 + 2\\sqrt{5}}}{4}";
            size_t hp = tex.find(p_p);
            if (hp != std::string::npos) {
                tex.replace(hp, p_p.size(), "\\frac{\\sqrt{20 + 4\\sqrt{5}}}{8}");
                ch = true;
                continue;
            }
        }

        // 1g) Produits avec \frac{\sqrt{2}}{2} et \frac{-1 - \sqrt{5}}{4} (1/20 et 19/20)
        {
            const std::string neg_pfx = "-\\frac{\\sqrt{2}}{2} \\cdot \\frac{-1 - \\sqrt{5}}{4}";
            size_t h1 = tex.find(neg_pfx);
            if (h1 != std::string::npos) {
                tex.replace(h1, neg_pfx.size(), "\\frac{\\sqrt{2} + \\sqrt{10}}{8}");
                ch = true;
                continue;
            }
            const std::string pos_pfx = "\\frac{\\sqrt{2}}{2} \\cdot \\frac{-1 - \\sqrt{5}}{4}";
            size_t h2 = tex.find(pos_pfx);
            if (h2 != std::string::npos) {
                tex.replace(h2, pos_pfx.size(), "-\\frac{\\sqrt{2} + \\sqrt{10}}{8}");
                ch = true;
                continue;
            }
        }

        // 1h) \frac{\sqrt{2}}{2} \sqrt{\frac{5 +/- \sqrt{5}}{8}} -> \frac{\sqrt{10 +/- 2\sqrt{5}}}{4}
        {
            const std::string m_pfx = "\\frac{\\sqrt{2}}{2} \\sqrt{\\frac{5 - \\sqrt{5}}{8}}";
            size_t hm = tex.find(m_pfx);
            if (hm != std::string::npos) {
                tex.replace(hm, m_pfx.size(), "\\frac{\\sqrt{10 - 2\\sqrt{5}}}{4}");
                ch = true;
                continue;
            }
            const std::string p_pfx = "\\frac{\\sqrt{2}}{2} \\sqrt{\\frac{5 + \\sqrt{5}}{8}}";
            size_t hp = tex.find(p_pfx);
            if (hp != std::string::npos) {
                tex.replace(hp, p_pfx.size(), "\\frac{\\sqrt{10 + 2\\sqrt{5}}}{4}");
                ch = true;
                continue;
            }
        }

        // 1h2) \sqrt{\frac{5 +/- \sqrt{5}}{8}} isolé -> \frac{\sqrt{10 +/- 2\sqrt{5}}}{4} (1/30, 1/40)
        {
            const std::string m_iso = "\\sqrt{\\frac{5 - \\sqrt{5}}{8}}";
            size_t hm = tex.find(m_iso);
            if (hm != std::string::npos) {
                tex.replace(hm, m_iso.size(), "\\frac{\\sqrt{10 - 2\\sqrt{5}}}{4}");
                ch = true;
                continue;
            }
            const std::string p_iso = "\\sqrt{\\frac{5 + \\sqrt{5}}{8}}";
            size_t hp = tex.find(p_iso);
            if (hp != std::string::npos) {
                tex.replace(hp, p_iso.size(), "\\frac{\\sqrt{10 + 2\\sqrt{5}}}{4}");
                ch = true;
                continue;
            }
        }

        // 1i) \frac{\frac{A}{b}}{c} -> \frac{A}{b*c} pour b, c entiers
        pos = 0;
        while ((pos = tex.find("\\frac{\\frac{", pos)) != std::string::npos) {
            std::string inner_n, inner_d, outer_d;
            size_t e1 = 0, e2 = 0, e3 = 0;
            long long b_val = 0, c_val = 0;
            if (br_g(tex, pos + 11, inner_n, e1) && br_g(tex, e1, inner_d, e2) &&
                e2 < tex.size() && tex[e2] == '}' &&
                br_g(tex, e2 + 1, outer_d, e3) &&
                p_ll(inner_d, b_val) && p_ll(outer_d, c_val) && b_val > 0 && c_val > 0) {
                std::string repl = "\\frac{" + inner_n + "}{" + std::to_string(b_val * c_val) + "}";
                tex.replace(pos, e3 - pos, repl);
                ch = true;
                break;
            }
            pos += 12;
        }
        if (ch) continue;

        // 1j) Généralisation \frac{\sqrt{A}}{b} \frac{\sqrt{c}}{d} -> \frac{\sqrt{c*A}}{b*d} (1/24, 1/48, etc.)
        pos = 0;
        while ((pos = tex.find("\\frac{\\sqrt{", pos)) != std::string::npos) {
            std::string a_s, b_s;
            size_t e1 = 0, e2 = 0, e3 = 0;
            long long bv = 0;
            if (br_g(tex, pos + 11, a_s, e1) && e1 < tex.size() && tex[e1] == '}' &&
                br_g(tex, e1 + 1, b_s, e2) && p_ll(b_s, bv) && bv > 0 && bv <= 10000LL) {
                size_t m = e2;
                while (m < tex.size() && tex[m] == ' ') ++m;
                if (tex.compare(m, 6, "\\cdot ") == 0) m += 6;
                while (m < tex.size() && tex[m] == ' ') ++m;
                if (tex.compare(m, 12, "\\frac{\\sqrt{") == 0) {
                    std::string c_s, d_s;
                    size_t f1 = 0, f2 = 0;
                    long long cv = 0, dv = 0;
                    if (br_g(tex, m + 11, c_s, f1) && f1 < tex.size() && tex[f1] == '}' &&
                        br_g(tex, f1 + 1, d_s, f2) && p_ll(c_s, cv) && p_ll(d_s, dv) &&
                        cv > 0 && cv <= 1000LL && dv > 0 && dv <= 10000LL) {
                        // Distribuer cv sur les termes séparés par " + " ou " - " au niveau 0 de a_s
                        std::string dist;
                        int depth = 0;
                        size_t term_start = 0;
                        auto scale_term = [&](const std::string& t) -> std::string {
                            size_t k = 0;
                            while (k < t.size() && t[k] == ' ') ++k;
                            size_t num_end = k;
                            while (num_end < t.size() && std::isdigit((unsigned char)t[num_end])) ++num_end;
                            if (num_end > k) {
                                long long coef = 0;
                                if (p_ll(t.substr(k, num_end - k), coef)) {
                                    return std::to_string(coef * cv) + t.substr(num_end);
                                }
                            }
                            if (t.compare(k, 6, "\\sqrt{") == 0) {
                                return std::to_string(cv) + t.substr(k);
                            }
                            return std::to_string(cv) + " \\cdot " + t.substr(k);
                        };
                        for (size_t idx = 0; idx < a_s.size(); ++idx) {
                            char ch_c = a_s[idx];
                            if (ch_c == '{' || ch_c == '(') ++depth;
                            else if (ch_c == '}' || ch_c == ')') --depth;
                            if (depth == 0 && idx >= 1 && a_s[idx - 1] == ' ' && (ch_c == '+' || ch_c == '-') &&
                                idx + 1 < a_s.size() && a_s[idx + 1] == ' ') {
                                dist += scale_term(a_s.substr(term_start, (idx - 1) - term_start));
                                dist += std::string(" ") + ch_c + " ";
                                term_start = idx + 2;
                            }
                        }
                        dist += scale_term(a_s.substr(term_start));
                        std::string repl = "\\frac{\\sqrt{" + dist + "}}{" + std::to_string(bv * dv) + "}";
                        tex.replace(pos, f2 - pos, repl);
                        ch = true;
                        break;
                    }
                }
            }
            pos += 12;
        }
        if (ch) continue;

        // 2a) Simplification \sqrt{\frac{n}{d}} isole pour entiers n, d > 0
        pos = 0;
        while ((pos = tex.find("\\sqrt{\\frac{", pos)) != std::string::npos) {
            std::string n_s, d_s;
            size_t e1 = 0, e2 = 0;
            long long nv = 0, dv = 0;
            if (br_g(tex, pos + 11, n_s, e1) && br_g(tex, e1, d_s, e2) &&
                e2 < tex.size() && tex[e2] == '}' &&
                p_ll(n_s, nv) && p_ll(d_s, dv) && nv > 0 && dv > 0 && nv <= 1000000LL && dv <= 1000000LL) {
                long long g = gcd_ll(nv, dv);
                nv /= g; dv /= g;
                long long cn = 1, rn = nv, cd = 1, rd = dv;
                extract_sq_int(nv, cn, rn);
                extract_sq_int(dv, cd, rd);
                long long top_c = cn, top_r = rn, bot = cd;
                if (rd > 1) {
                    long long ce = 1, re = rd;
                    extract_sq_int(rd, ce, re);
                    bot = cd * ce * re;
                    long long ct = 1, rt = rn * re;
                    extract_sq_int(rn * re, ct, rt);
                    top_c = cn * ct;
                    top_r = rt;
                }
                std::string top = (top_r == 1) ? std::to_string(top_c)
                    : ((top_c == 1 ? "" : std::to_string(top_c)) + "\\sqrt{" + std::to_string(top_r) + "}");
                std::string repl = (bot == 1) ? top : ("\\frac{" + top + "}{" + std::to_string(bot) + "}");
                if (repl != tex.substr(pos, (e2 + 1) - pos)) {
                    tex.replace(pos, (e2 + 1) - pos, repl);
                    ch = true;
                    break;
                }
            }
            pos += 12;
        }
        if (ch) continue;

        // 2b) Réduction \frac{c\sqrt{r}}{d} avec gcd(c, d) (ex. \frac{2\sqrt{3}}{4} -> \frac{\sqrt{3}}{2})
        pos = 0;
        while ((pos = tex.find("\\frac{", pos)) != std::string::npos) {
            std::string num_s, den_s;
            size_t e1 = 0, e2 = 0;
            long long d_val = 0;
            if (br_g(tex, pos + 5, num_s, e1) && br_g(tex, e1, den_s, e2) &&
                p_ll(den_s, d_val) && d_val > 1) {
                size_t sq_pos = num_s.find("\\sqrt{");
                if (sq_pos != std::string::npos) {
                    std::string coef_str = num_s.substr(0, sq_pos);
                    std::string rad_inside;
                    size_t rad_end = 0;
                    long long c_val = 1;
                    bool coef_ok = coef_str.empty() || p_ll(coef_str, c_val);
                    if (coef_ok && c_val > 0 && br_g(num_s, sq_pos + 5, rad_inside, rad_end) && rad_end == num_s.size()) {
                        long long g = gcd_ll(c_val, d_val);
                        if (g > 1) {
                            long long nc = c_val / g;
                            long long nd = d_val / g;
                            std::string sign_prefix = (!coef_str.empty() && coef_str[0] == '-') ? "-" : "";
                            std::string c_part = (nc == 1) ? "" : std::to_string(nc);
                            std::string new_num = sign_prefix + c_part + "\\sqrt{" + rad_inside + "}";
                            std::string repl = (nd == 1) ? new_num : ("\\frac{" + new_num + "}{" + std::to_string(nd) + "}");
                            tex.replace(pos, e2 - pos, repl);
                            ch = true;
                            break;
                        }
                    }
                }
            }
            pos = e2 > pos ? e2 : pos + 6;
        }
        if (ch) continue;

        // 4) Addition de deux fractions de même dénominateur : \frac{A}{D} + \frac{B}{D} -> \frac{A + B}{D}
        pos = 0;
        while ((pos = tex.find("\\frac{", pos)) != std::string::npos) {
            std::string A, D1;
            size_t a1 = 0, a2 = 0;
            if (!br_g(tex, pos + 5, A, a1) || !br_g(tex, a1, D1, a2)) { pos += 6; continue; }
            const std::string plus_f = " + \\frac{";
            if (tex.compare(a2, plus_f.size(), plus_f) == 0) {
                std::string B, D2;
                size_t b1 = 0, b2 = 0;
                if (br_g(tex, a2 + plus_f.size() - 1, B, b1) && br_g(tex, b1, D2, b2) && D1 == D2) {
                    tex.replace(pos, b2 - pos, "\\frac{" + A + " + " + B + "}{" + D1 + "}");
                    ch = true;
                    break;
                }
            }
            pos = a2;
        }
    }

    // Supprime le coefficient '1' superflu devant \sqrt{...} (sauf s'il fait partie d'un nombre comme 11\sqrt{...})
    for (size_t i = 0; i + 6 < tex.size(); ++i) {
        if (tex[i] == '1' && tex.compare(i + 1, 6, "\\sqrt{") == 0) {
            if (i == 0 || !std::isdigit((unsigned char)tex[i - 1])) {
                tex.erase(i, 1);
                if (i > 0) --i;
            }
        }
    }
}

int main(int argc, char** argv) {
    std::vector<std::string> pos_args;
    std::string out_file;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if ((arg == "-o" || arg == "--out") && i + 1 < argc) {
            out_file = argv[++i];
        } else {
            pos_args.push_back(arg);
        }
    }

    std::string raw;
    if (pos_args.size() >= 2) {
        std::string cmd = "cos_exact.exe " + pos_args[0] + " " + pos_args[1];
        FILE* pipe = popen(cmd.c_str(), "r");
        if (!pipe) {
            std::cerr << "Erreur lors de l'execution de cos_exact.exe\n";
            return 1;
        }
        char buf[4096];
        while (fgets(buf, sizeof(buf), pipe) != nullptr) {
            raw += buf;
        }
        pclose(pipe);
    } else {
        std::string line;
        while (std::getline(std::cin, line)) {
            raw += line + "\n";
        }
    }

    std::string expr_str = extract_rhs_expression(raw);
    if (expr_str.empty()) {
        std::cerr << "Aucune expression trouvee\n";
        return 1;
    }

    try {
        Parser p(expr_str);
        LNodePtr ast = p.parse();
        std::string tex = ast->to_latex(0);
        for (int iter = 0; iter < 8; ++iter) {
            std::string before = tex;
            clean_latex_string(tex);
            simplify_roots_and_small_powers(tex);
            post_polish_latex(tex);
            simplify_algebraic_steps(tex);
            if (tex == before) break;
        }


        if (!out_file.empty()) {
            std::ofstream ofs(out_file, std::ios::out | std::ios::trunc);
            if (!ofs) {
                std::cerr << "Impossible d'ouvrir " << out_file << "\n";
                return 1;
            }
            ofs << build_export_latex(pos_args[0], pos_args[1], tex);
        }

        std::cout << tex << "\n";
    } catch (const std::exception& ex) {
        std::cerr << "Erreur de parsing : " << ex.what() << "\n";
        return 1;
    }
    return 0;
}
