/std::string LPow::to_latex/ { in_lpow = 1 }
in_lpow && /if \(auto a = std::dynamic_pointer_cast<LAtom>\(eff_base\)\)/ {
    print "        if (auto a = std::dynamic_pointer_cast<LAtom>(eff_base)) {"
    print "            if (a->tex == \"i\") {"
    print "                long long e = 0;"
    print "                if (parse_int64(exp_tex, e)) {"
    print "                    int m = (int)(((e % 4) + 4) % 4);"
    print "                    std::string r;"
    print "                    if (m == 0) r = \"1\";"
    print "                    else if (m == 1) r = \"i\";"
    print "                    else if (m == 2) r = \"-1\";"
    print "                    else r = \"-i\";"
    print "                    if (parent_prec > 10 && r[0] == '\''-'\'') return \"\\\\left(\" + r + \"\\\\right)\";"
    print "                    return r;"
    print "                }"
    print "            }"
    print "            if (!a->tex.empty() && a->tex[0] != '\''-'\'') {"
    print "                std::string res = a->tex + \"^{" + "\" + exp_tex + \"}\";"
    print "                if (parent_prec > 30) return \"\\\\left(\" + res + \"\\\\right)\";"
    print "                return res;"
    print "            }"
    print "        }"
    skip_atom = 1
    next
}
skip_atom {
    if ($0 ~ /\}/) {
        braces += gsub(/\{/, "{") - gsub(/\}/, "}")
        if (braces <= 0) { skip_atom = 0; braces = 0 }
    }
    next
}
{ print }
