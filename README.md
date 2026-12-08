# Racines de l'unité en radicaux exacts ($\zeta_n = e^{2\pi i / n}$)

Calcul symbolique exact et haute performance des **racines primitives $n$-ièmes de l'unité** sous forme fermée en radicaux imbriqués ($\sqrt[q]{\cdot}$), pour tout entier $n \ge 1$.

Ce dépôt contient le moteur C++ haute performance (`racines.cpp`) ainsi que l'archive compressée complète des **150 premières racines de l'unité** (`cache_gz/res_1.txt.gz` à `res_150.txt.gz`).

---

## Principe mathématique

Par le théorème de Gauss–Wantzel et la théorie de Galois des corps cyclotomiques $\mathbb{Q}(\zeta_n)$, toute racine de l'unité est résoluble par radicaux :

1. **Décomposition en facteurs premiers ($n = \prod p_i^{k_i}$) :**
   * On utilise l'identité de Bézout ($u \cdot a + v \cdot b = 1$) pour combiner des entiers premiers entre eux :
     $$\zeta_{ab} = \zeta_a^v \cdot \zeta_b^u$$
   * Pour les puissances de nombres premiers $p^k$, on extrait la racine $(p^{k-1})$-ième principale de $\zeta_p$ en sélectionnant la branche complexe exacte via une évaluation haute précision (256 bits).

2. **Périodes de Gauss et résolvantes de Lagrange ($n = p$ premier) :**
   * On détermine une racine primitive $g$ modulo $p$ afin d'obtenir le groupe cyclique $(\mathbb{Z}/p\mathbb{Z})^\times \cong \mathbb{Z}/(p-1)\mathbb{Z}$.
   * On descend la tour d'extensions selon la factorisation de $p - 1 = q_1 q_2 \cdots q_r$ en calculant les résolvantes de Lagrange $R_m$ dans l'anneau cyclotomique $\mathbb{Z}[\zeta_q][X]/(X^p - 1)$ :
     $$R_m = \sum_{j=0}^{q-1} \zeta_q^{mj} \eta_j$$
   * L'élévation $R_m^q$ s'exprime exactement comme combinaison linéaire des périodes de l'étage précédent, permettant d'extraire $\zeta_p$ par inversion de Fourier discrète.

---

## Architecture et optimisations

* **Arithmétique cyclotomique native (`PolyCyclo`) :** Les produits et puissances dans $\mathbb{Z}[\zeta_q][X]/(X^p - 1)$ sont exécutés directement sur des vecteurs d'entiers multiprécision GMP avant toute construction d'arbre symbolique.
* **Sélection de branche haute précision :** Évaluation numérique à **256 bits** (`MPFR` / `MPC`) pour garantir le choix exact de la racine $q$-ième complexe sans erreur d'arrondi.
* **Cache persistant compressé (`cache_gz/`) :** Chaque formule calculée est sérialisée avec parenthésage explicite des exposants (`**(a/b)`) et compressée à la volée via `gzip`, permettant le rechargement instantané des facteurs premiers et multiples entre les sessions.

---

## Compilation et utilisation (MSYS2 / UCRT64)

### Dépendances
* Compilateur C++17 (`g++`)
* `SymEngine`, `GMP`, `MPFR`, `MPC`

```bash
pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-symengine mingw-w64-ucrt-x86_64-gmp mingw-w64-ucrt-x86_64-mpfr mingw-w64-ucrt-x86_64-mpc
```

### Compilation
```bash
g++ -O2 racines.cpp -lsymengine -lmpc -lmpfr -lgmp -o racines
```

### Exécution
```bash
# Calculer un entier précis (ex: n = 47)
./racines.exe 47 gros

# Balayer une plage en mode rapide (< 30 min par entier)
./racines.exe 1 a 150 petit
```

---

## Performances et records ($n = 1$ à $150$)

Benchmarks réalisés sur **Apple M2 (16 Go RAM)** — l'intégralité de la plage $1 \le n \le 150$ (**150 / 150 entiers**) tient dans **136 Mo compressés** (`cache_gz/`).

| Entier $n$ | Factorisation de $n - 1$ | Temps de calcul | Taille décompressée | Archive `.txt.gz` |
| :---: | :---: | :---: | :---: | :---: |
| **5** | $2^2$ | 0,001 s | 81 o | 89 o |
| **17** | $2^4$ | 0,012 s | 2,27 Ko | 512 o |
| **47** | $2 \times 23$ | 21,36 s | 47,63 Mo | 11 Mo |
| **59** | $2 \times 29$ | 59,53 s | 13,22 Mo | 2,0 Mo |
| **83** | $2 \times 41$ | 413,43 s (~6,9 min) | 13,77 Mo | 1,4 Mo |
| **103** | $2 \times 3 \times 17$ | 79,12 s | 704 Ko | 180 Ko |
| **107** | $2 \times 53$ | 1 679,76 s (~28 min) | **3,70 Go** ($3,98 \times 10^9$ car.) | **66 Mo** |
| **137** | $2^3 \times 17$ | 151,04 s | 1,19 Mo | 290 Ko |
| **139** | $2 \times 3 \times 23$ | 466,15 s (~7,8 min) | ~1,4 Go | **31 Mo** |
| **149** | $2^2 \times 37$ | **1 732,08 s (~28,9 min)** | ~180 Mo | **3,4 Mo** |

---

## Inspecter une formule de l'archive

Les formules les plus complexes (comme `res_107.txt.gz` ou `res_139.txt.gz`) tiennent sur une seule ligne de plusieurs milliards de caractères. Utilisez `gzip` en flux plutôt qu'un éditeur de texte graphique :

```bash
# Afficher les 300 premiers caractères de zeta_107
gzip -dc cache_gz/res_107.txt.gz | head -c 300

# Vérifier le nombre exact de caractères de zeta_107
gzip -dc cache_gz/res_107.txt.gz | wc -c
```
