# Side-Channel Attack on Classic McEliece — Gaussian ML Decoding & FFT Key Recovery

[![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![galois 0.4.11](https://img.shields.io/badge/galois-0.4.11-blue.svg)](https://mhostetter.github.io/galois/latest/)

Implémentation et vérifications numériques de l'article *A Side-Channel Attack on
Classic McEliece via Gaussian Maximum-Likelihood Decoding and FFT-Based Key
Recovery* (A. Sarr, M. Bulois, P.-L. Cayrel, B. Colombier, V.-F. Drăgoi, V. Grosso).
Travail de stage de fin d'études M2 au **Laboratoire Hubert Curien** (Saint-Étienne),
encadré par P.-L. Cayrel, B. Colombier, M. Bulois, V. Grosso et V.-F. Drăgoi.

## Contexte

À partir de fuites bruitées de poids de Hamming pendant la décapsulation,

$$y_{i,j} = \mathrm{wt}(\alpha_i^{\,j}\,\beta_i) + \varepsilon_{i,j},\qquad
\beta_i = g(\alpha_i)^{-2},\qquad \varepsilon_{i,j}\sim\mathcal N(0,\sigma^2),$$

l'attaquant reconstruit la clé secrète $(g,\mathcal L)$ : le polynôme de Goppa $g$
et le support $\mathcal L=(\alpha_0,\dots,\alpha_{n-1})$.

## Pipeline d'attaque

1. **Décodage ML par FFT** (§5) — score
   $S(\alpha,\beta)=\langle y,w^{(\alpha,\beta)}\rangle-\tfrac12\lVert w^{(\alpha,\beta)}\rVert_2^2$
   évalué par corrélation circulaire ; coût $\mathcal O(p^2\log p)$ par position, $p=2^m-1$.
2. **Reconstruction de $g$** (§6) — interpolation avec erreurs (Reed–Solomon, Bernstein 2024) ;
   $\mathcal O(n_{\mathrm{pairs}}^2)$.
3. **Reconstruction de $\mathcal L$** (§6) — changement de base sur $H_{\mathrm{pub}}$ par
   pivot des colonnes publiques ; $\mathcal O((mt)^3+n(mt)^2)$.

## Paramètres

| Paramètre | m | t | n | π | γ | ordre de X |
|---|---|---|---|---|---|---|
| `mceliece348864` | 12 | 64 | 3488 | X¹²+X³+1 | X+1 | 45 (non primitif) |
| `mceliece6688128` | 13 | 128 | 6688 | X¹³+X⁴+X³+X+1 | X | 8191 (primitif) |

## Résultats expérimentaux (simulation, run unique, `e_max` aveugle)

**`mceliece348864`** (n_pairs = 968, mt = 768)

| σ | ρ̂ | erreurs | e_max | attaque |
|---|---|---|---|---|
| 0.50 | 0.9969 | 3 | 10 | succès |
| 1.00 | 0.9959 | 4 | 10 | succès |
| 1.50 | 0.9845 | 15 | 20 | succès |
| 2.00 | 0.9618 | 37 | 40 | succès |
| 2.30 | 0.9008 | 96 | 160 | succès |
| 2.40 | 0.8791 | 117 | 160 | succès |
| 2.50 | 0.8605 | 135 | 160 | succès |
| 3.00 | 0.6364 | 352 | 429 | échec |
| 3.50 | 0.3502 | 629 | 418 | échec |

**`mceliece6688128`** (n_pairs = 1864, mt = 1664)

| σ | ρ̂ | erreurs | e_max | attaque |
|---|---|---|---|---|
| 0.50 | 0.9995 | 1 | 10 | succès |
| 1.50 | 0.9995 | 1 | 10 | succès |
| 2.50 | 0.9995 | 1 | 10 | succès |
| 3.00 | 0.9989 | 2 | 10 | succès |
| 3.50 | 0.9802 | 37 | 40 | succès |
| 4.00 | 0.8766 | 230 | 844 | échec |
| 4.50 | 0.6883 | 581 | 812 | échec |
| 5.00 | 0.4796 | 970 | 787 | échec |

Derniers succès / premiers échecs : **2.5 / 3.0** (m = 12) et **3.5 / 4.0** (m = 13).
Les deux premiers échecs surviennent quand le nombre de couples corrects passe sous
mt (968 − 352 = 616 < 768 ; 1864 − 230 = 1634 < 1664). `e_max` est choisi **en aveugle**
($\lfloor(n_{\mathrm{pairs}}-t)/2\rfloor$), jamais à partir du vrai nombre d'erreurs.

### Validation structurelle (Table 2 de l'article)

| Jeu | ℓ | Paires testées | Collisions C_ℓ | Interprétation |
|---|---|---|---|---|
| `mceliece348864` | 18 | 7 076 160 | 0 | ℓ₀ ≤ 24 |
| `mceliece6688128` | 18 | 67 084 290 | 27 | non séparé |
| `mceliece6688128` | 25 | 67 084 290 | 0 | ℓ₀ ≤ 25 |
| Φ₁₃ (m = 12) | 256 | 7 076 160 | 6 486 480 | classes de taille 12 |

## Structure du dépôt

```text
.
├── src/                          # implémentation de l'attaque (§3, §5, §6)
│   ├── Classic_McEliece.py       # cryptosystème + paramètres
│   ├── FFT_decoder.py            # décodeur ML par FFT (§5)
│   ├── GoppaReconstructor.py     # reconstruction de g et L (§6)
│   └── diagnostics_sigma0.py     # diagnostic des erreurs à σ = 0
├── tests/
│   └── tests.py                  # pipeline complet = expériences §7
├── verification/                 # vérifications théoriques (§4) et structurelles (§7)
│   ├── field_tools.py
│   ├── check_stabilizers.py      # Lemme 1, Prop. 2, Ex. 1-2, Cor. 2/4
│   ├── check_l0_bounds.py        # Remarque 4 : ℓ₀ ≤ 24 / ℓ₀ ≤ 25
│   ├── check_lemma4_cor1.py      # Lemme 4, Cor. 1, Remarque 5
│   ├── check_collisions.py       # validation structurelle (Table 2)
│   ├── check_profile_distance.py # séparation des profils (§7)
│   ├── normal_basis_remark6.py   # Remarque 6 (interprétation base normale)
│   └── README.md
├── legacy/
│   └── theoreme1_identifiabilite.py   # ancien cadre C1/C2/C3 (archivé)
├── paper/                        # sources de l'article
│   ├── main.tex
│   ├── biblio.bib
│   └── PQCrypto.pdf
├── results/
├── docs/                         # manuels de référence (non versionnés ici)
├── requirements.txt
└── LICENSE
```

## Correspondance article ↔ code

| Article | Code |
|---|---|
| §3 Modèle + score ML (Prop. 1) | `src/FFT_decoder.py` |
| §5 Décodage FFT (Th. 2-3, Alg. 4) | `src/FFT_decoder.py` |
| §6 Reconstruction g, L (Alg. 5-6, Prop. 4-7) | `src/GoppaReconstructor.py` |
| §7 Expériences (Table 1) | `tests/tests.py`, `src/diagnostics_sigma0.py` |
| Lemme 1, Prop. 2, Ex. 1-2, Cor. 2/4 | `verification/check_stabilizers.py` |
| Remarque 4 (ℓ₀ ≤ 24 / 25) | `verification/check_l0_bounds.py` |
| Lemme 4, Cor. 1, Remarque 5 | `verification/check_lemma4_cor1.py` |
| Validation structurelle (Table 2) | `verification/check_collisions.py` |
| Séparation des profils (§7) | `verification/check_profile_distance.py` |
| Remarque 6 (base normale) | `verification/normal_basis_remark6.py` |

## Installation & exécution

```bash
pip install -r requirements.txt

# Attaque complète (expériences §7) — à lancer depuis la racine du dépôt
python tests/tests.py mceliece348864
python tests/tests.py mceliece6688128

# Vérifications théoriques (§4) et structurelles (§7)
python verification/check_stabilizers.py
python verification/check_l0_bounds.py m12
python verification/check_l0_bounds.py m13
python verification/check_lemma4_cor1.py small
python verification/check_collisions.py
python verification/check_profile_distance.py
python verification/normal_basis_remark6.py
```

## Comparaison avec l'état de l'art (Table 3 de l'article)

| | Drăgoi et al. | Vallet et al. | Bulois et al. | Ce travail |
|---|---|---|---|---|
| Entrée | poids entiers classés | poids entiers bruités | parité + vérif. entière | échantillons réels calibrés |
| Bruit | erreurs de classification | surtout {−1,0,1} | parité bruitée | Gaussien indépendant |
| Décodeur | lookup précalculé | filtrage + correction | récurrences + algèbre | ML Gaussien exhaustif par FFT |
| Identifiabilité | conjecture + exp. | analyse de collisions | condition suffisante | caractérisation par stabilisateur |
| Support | changement de base | g connu + colonnes | algébrique | changement de base + checks complets |
| Preuve | μC (réel) | profilage matériel | simulation | simulation ; validation physique ouverte |

## Auteur & licence

**Adya Sarr** — M2 MIC, Université Paris Cité ; stagiaire au Laboratoire Hubert Curien,
Université Jean-Monnet, Saint-Étienne. Code distribué sous licence MIT (voir `LICENSE`).
