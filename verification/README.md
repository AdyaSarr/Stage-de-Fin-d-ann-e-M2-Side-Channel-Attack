# Vérifications numériques (Section 4 + validation structurelle Section 7)

Python 3 avec `numpy` (et `galois` pour `normal_basis_remark6.py`).
Lancer chaque script **depuis la racine du dépôt**.

| Script | Ce qui est vérifié | Temps / mémoire |
|---|---|---|
| `check_stabilizers.py` | Lemme 1, Prop. 2, Exemples 1-2, `mceliece348864`, Φ₁₃ (Cor. 2/4) | ~1 min |
| `check_l0_bounds.py m12` | ℓ₀ ≤ 24 pour `mceliece348864` (Cor. 1 + check direct) | ~20 s, < 2 Go |
| `check_l0_bounds.py m13` | ℓ₀ ≤ 25 pour m = 13 (Remarque 5 + check direct) | ~1 min, ~4 Go |
| `check_lemma4_cor1.py small` | Lemme 4, optimalité de 2m, récurrence de parité, Rem. 5, Cor. 1 (m = 2..8) | ~1 min |
| `check_lemma4_cor1.py big` | Lemme 4 à taille réelle (m = 12), récurrence (m = 12, 13), Rem. 5 sur 67 084 290 paires (m = 13) | qq min, ~4 Go |
| `check_collisions.py` | Excès de collisions C_ℓ et histogramme des classes (Table 2) | ~1 min |
| `check_profile_distance.py` | Minima échantillonnés d_prim et d_prim→all (§7, séparation des profils) | ~1-2 min |
| `normal_basis_remark6.py` | Remarque 6 : X engendre-t-il une base normale ? (det M_X) | < 10 s |

Conventions : un élément de F₂[X]/(π) est un entier dont le bit k est le coefficient
de Xᵏ, donc wt = popcount. Les profils sont empaquetés exactement (4 bits par poids),
donc deux paires sont dans la même classe ssi leurs profils sont égaux. Les résultats
ne dépendent pas de l'élément primitif choisi (Appendice B, Étape 1).

Résultats attendus :

- **Stabilisateurs** : tailles 2, 1, 1, 12, 1 ; tous les multiplicateurs inversibles.
- **m12** : C₁₈ = 0 (donc ℓ₀ ≤ 24 par Cor. 1) ; check direct à ℓ = 24 : toute paire
  primitive est seule parmi les paires à α ≠ 0.
- **m13** : C₂₅ = 0 sur 67 084 290 paires primitives (donc ℓ₀ ≤ 25 par Rem. 5) ;
  check direct confirmé. C₁₈ = 27 (27 classes de taille 2).
- **Lemme 4** : OK pour chaque corps ; à ℓ = 2m − 1 certains corps ont encore des
  compétiteurs non conjugués (p.ex. X⁴+X+1, Φ₅, X⁶+X³+1), donc 2m est nécessaire.
- **Cor. 1 / Rem. 5** : le ℓ₀ exact ne dépasse jamais la borne.
- **Collisions** : C₁₈ = 0 (m=12) ; C₁₈ = 27 et C₂₅ = 0 (m=13) ; C₂₅₆ = 6 486 480 (Φ₁₃).
- **Base normale (Rem. 6)** : OUI pour Φ₁₃, NON pour les polynômes de définition des
  jeux officiels — cohérent avec la Cor. 4 (stabilisateur non trivial pour Φ₁₃).

> `normal_basis_remark6.py` importe depuis `src/` (`Classic_McEliece.py`). Dans
> l'article final, la **Proposition 3** désigne le Frobenius mis à l'échelle
> T(z)=Xz² (vérifié ici par `check_stabilizers.py` sur Φ₁₃) ; la base normale
> relève de la **Remarque 6**.
