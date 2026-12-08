# Racines de l'unité en radicaux & $\cos(p\pi/q)$ exact

Ce dépôt rassemble mes travaux sur l'expression fermée exacte des racines primitives $n$-ièmes de l'unité ($\zeta_n = e^{2\pi i / n}$) par théorie de Galois, périodes de Gauss et résolvantes de Lagrange, ainsi que l'extension `cos_exact` pour formater et simplifier $\cos(p\pi/q)$ en LaTeX.

## Architecture du dépôt

* `racines.cpp` : moteur C++ de calcul symbolique et numérique utilisant l'arithmétique cyclotomique native (`PolyCyclo`) sur entiers multiprécision GMP, la sélection des branches complexes en haute précision (MPFR/MPC) et le chargement depuis le cache compressé.
* `cache_gz/` : archive persistante compressée (`gzip`) couvrant `n = 001` à `150` avec parenthésage explicite des exposants pour une réutilisation rapide entre les sessions.
* `cos_exact/to_latex.cpp` : formateur LaTeX itératif en C++20 pour les expressions exactes de $\cos(p\pi/q)$, incluant la simplification des tours de radicaux ($\pi/2^k$), la réduction des puissances de racines de l'unité ($\sqrt[4]{-1}$, $\sqrt[8]{-1}$), l'extraction des facteurs carrés et le nettoyage des accolades superflues.
* `bilan_163_240.txt` & `bilan_tests.txt` : journaux de tests et bilans d'exploration.

## Points marquants

* Couverture complète de `n = 1` à `150` archivée de manière compacte dans `cache_gz/` tout en respectant la limite de taille de fichier de GitHub.
* Explorations et benchmarks poussés jusqu'à des ordres élevés (`n = 107`, `139`, `149`, `179`, `223`).
* Validation de `cos_exact/to_latex.cpp` sur un large éventail d'angles (constructibles, multiples de $\pi/8$, $\pi/12$, $\pi/20$, $\pi/24$, tours de racines jusqu'à `1/64`, angles négatifs ou hors $[0, 2\pi]$ et résolvantes plus profondes) avec contrôle strict de la parité des accolades `{}` et parenthèses `()`.

## Compilation rapide (MSYS2 UCRT64)

```bash
# Moteur racines de l'unité
g++ -O3 -std=c++20 racines.cpp -o racines.exe

# Formateur LaTeX cos(p*pi/q)
cd cos_exact && g++ -O3 -std=c++20 to_latex.cpp -o to_latex.exe
./to_latex.exe 1 24