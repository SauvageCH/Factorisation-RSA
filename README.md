# Factorisation : Fermat, rho de Pollard, p-1 de Pollard

Cours : *Protocoles de Sécurité et Cryptanalyse* (Dr EL GAABOURI Ismail) 
Objectif : implémenter et **comparer trois algorithmes de factorisation** (le troisième choisi : **Fermat**), selon la taille de N (40 à 120 bits) et selon la **structure** de N = p·q.

## 1. Contenu du dossier

| Fichier | Rôle | Partie |
|---|---|---|
| `algos.py` | Fermat, rho de Pollard (Brent), p-1 de Pollard, Miller-Rabin, crible, reconstruction de la clé privée RSA | A |
| `generateur.py` | Génère 4 familles de modules « faciles pour l'un, difficiles pour les autres » | B |
| `benchmark.py` | Mesure les temps (40 → 120 bits), écrit `results.csv` | B |
| `exp_borne_B.py` | Approfondissement : choix de la borne B dans p-1 → `results_B.csv` | B |
| `plots.py` | Courbes en échelle log, pentes, `summary.md` | B |
| `tests.py` | Validation sur les exemples du cours (N = 7599016027, e = 65537 et 17) | A |

Exécution : `python3 tests.py` puis `python3 benchmark.py`, `python3 exp_borne_B.py`, `python3 plots.py` 

## 2. Partie A — Les trois algorithmes

### 2.1 Fermat
**Idée.** Si N = p·q (impairs), alors N = a² − b² avec a = (p+q)/2, b = (q−p)/2, donc N = (a−b)(a+b).
**Algorithme.** a ← ⌈√N⌉ ; tant que a² − N n'est pas un carré parfait : a ← a + 1. Puis p = a − b, q = a + b.
**Implémentation.** On met à jour b² = a² − N incrémentalement (b² += 2a+1), un seul `isqrt` par pas.
**Coût.** ≈ (q − p)² / (8√N) itérations : quasi nul si p ≈ q, ≈ N^(1/2) pour p, q aléatoires, pire encore si p ≪ q.
**Lien avec le cours.** C'est exactement le « Weak prime factors problem » (diapo 24) : RSA est cassé si p et q sont proches.

### 2.2 rho de Pollard (variante de Brent)
**Idée.** On itère x ← x² + c mod N. Modulo un facteur p inconnu, la suite se répète après ≈ √p termes (paradoxe des anniversaires), alors que modulo N elle ne se répète pas encore. Quand x_i ≡ x_j (mod p) mais x_i ≢ x_j (mod N), alors gcd(x_i − x_j, N) est un multiple de p.
**Implémentation.** Détection de cycle de Brent (comparaison à x figé, longueur de cycle doublée à chaque étape) et **un seul gcd pour 128 itérations** (on multiplie les |x − y| modulo N). Si le gcd vaut N (on a « dépassé » le facteur), on rejoue le dernier lot pas à pas. Si on obtient quand même N, on change c et le point de départ (jusqu'à 20 essais).
**Coût.** ≈ 1,25·√p itérations, soit **O(N^(1/4))** au pire (p ≈ √N). Ne dépend **pas** de la structure de p−1 ni de la proximité de p et q : c'est l'algorithme « généraliste » du trio.

### 2.3 p-1 de Pollard
**Idée.** Si p−1 divise M = ppcm(1,…,B) (p−1 est **B-friable** : tous ses facteurs premiers puissances ≤ B), alors pour tout a premier avec p, a^M ≡ 1 (mod p) (petit théorème de Fermat). Donc gcd(a^M − 1, N) est un multiple de p. Si q−1 ne divise pas M, c'est un facteur non trivial.
**Implémentation (étape 1).** a = 2 ; pour chaque premier ℓ ≤ B : a ← a^(ℓ^k) mod N, avec ℓ^k la plus grande puissance ≤ B. gcd tous les 64 premiers ; si gcd = N, on rejoue le lot premier par premier. Option B fixé, ou **B adaptatif** (B = 2⁸, 2⁹, … jusqu'à 2²², on double en cas d'échec).
**Coût.** ≈ π(B) ≈ B/ln B exponentiations modulaires. Réussit **seulement** si p−1 (ou q−1) est friable : d'où l'intérêt des **premiers sûrs** (p = 2r+1) comme défense.

### 2.4 Outils
`est_premier` (Miller-Rabin), `crible` (Ératosthène), `cle_rsa_depuis_facteurs(p, q, e)` : à partir de p, q → φ(N) = (p−1)(q−1) puis d = e⁻¹ mod φ(N) (inverse modulaire, algorithme d'Euclide étendu, diapos 33-34). **Vérifié** : on retrouve d = 1962176633 (e = 65537) et d = 2234952953 (e = 17) pour N = 7599016027.
Chaque algorithme renvoie p, q, le **nombre d'itérations** (mesure indépendante de la machine) et le temps, avec un **temps limite** (`deadline`).

## 3. Partie B — Générateur de modules

Quatre familles de N = p·q de `bits` bits (à 1 bit près) :

| Famille | Facile pour | Difficile pour | Construction |
|---|---|---|---|
| `fermat` | Fermat | — (rho / p-1 : cas de référence) | p aléatoire, q = premier suivant p + ≈2^(bits/4) |
| `p1` | p-1 | Fermat (p, q éloignés) | p−1 = 2 × produit de premiers ≤ 2¹² ; q premier sûr |
| `rho` | rho | Fermat, p-1 | p ≈ N^(1/3) (premier sûr), q premier sûr |
| `generic` | personne | les trois | p, q premiers sûrs équilibrés |

(Premier sûr : p = 2r+1 avec r premier → p−1 = 2r contient un très grand facteur premier, donc p-1 échoue.)

## 4. Évaluation

Protocole : tailles 40, 48, …, 120 bits ; 3 modules par case ; **temps limite 2 s** par factorisation (Python pur, 1 cœur). Un ✕ signifie « pas résolu en 2 s » (pas « impossible »). Détails dans `summary.md` et `results.csv`.

![temps](fig_temps_par_famille.png)

Lecture :
- **Famille fermat** : Fermat ≈ 10⁻⁶ s à toutes les tailles (courbe plate), alors que rho et p-1 explosent (✕ dès 96–104 bits).
- **Famille p1** : p-1 ≈ 2 ms à toutes les tailles (plat) ; Fermat échoue dès 64 bits ; rho échoue à 96 bits.
- **Famille rho** : rho résout 120 bits en ≈ 0,2 s (il ne travaille que sur le petit facteur ≈ 40 bits) ; Fermat échoue partout, p-1 dès 72 bits.
- **Famille générique** : personne ne résiste longtemps ; rho tient jusqu'à 88 bits, Fermat jusqu'à 64, p-1 presque jamais.

### Pentes en échelle log (log₂ des itérations en fonction du nombre de bits de N)

![pente](fig_pente_rho.png)

| Cas | Pente mesurée | Pente théorique |
|---|---:|---:|
| rho, N générique (p ≈ √N) | **0,254** | 1/4 = 0,25 (coût √p = N^(1/4)) |
| rho, famille p1 | 0,255 | 0,25 |
| rho, famille « petit facteur » (p ≈ N^(1/3)) | 0,155 | 1/6 ≈ 0,167 |
| Fermat, N générique (3 points seulement) | 0,53 | ≈ 0,5 (N^(1/2)) |
| p-1, famille p1 | 0,018 | ≈ 0 (indépendant de N) |

Interprétation : chaque **+4 bits** sur N double le coût de rho ; chaque **+2 bits** double celui de Fermat sur modules génériques. Rho est donc exponentiellement meilleur que Fermat sauf quand p ≈ q.

## 5. Approfondissement

### 5.1 Choix de la borne B dans p-1
Expérience (`exp_borne_B.py`) : 20 modules de 64 bits dont p−1 est 4096-friable.

![B](fig_borne_B.png)

| B | 2⁴…2¹⁰ | 2¹¹ | 2¹² | ≥ 2¹³ |
|---|---:|---:|---:|---:|
| taux de succès | 0 % | 30 % | 100 % | 100 % |
| temps moyen | 0,01–0,2 ms | 0,5 ms | 0,6 ms | 0,6–0,8 ms |

Règle : **succès ⇔ B ≥ plus grand facteur premier (puissance) de p−1**. Trop petit : échec garanti ; trop grand : coût ∝ B/ln B inutile (et risque que q−1 soit aussi friable → gcd = N). Pratique : **B croissant (doublement)** comme dans `pollard_p1(n)` par défaut, puis étape 2 (non implémentée) qui autorise un unique grand premier jusqu'à B₂ ≈ 100·B.

### 5.2 Crible quadratique (mentionné, non implémenté)
Le crible quadratique (Pomerance, 1981) cherche des x tels que x² − N est friable, collecte assez de relations, puis résout un système linéaire modulo 2 pour obtenir une congruence de carrés X² ≡ Y² (mod N) → gcd(X−Y, N). Complexité **sous-exponentielle** L_N[1/2, 1] = exp((1+o(1))√(ln N · ln ln N)), **indépendante de la structure de p et q**. C'est la bonne méthode pour des N de ≈ 100 à 350 bits ; au-delà, le crible algébrique (GNFS). Il casserait aussi nos modules « génériques » de 120 bits en quelques secondes.

## 6. Limites honnêtes
- Python pur : les temps absolus sont quelques fois plus lents qu'en C ; les **pentes** restent valables.
- 3 modules par case et limite de 2 s : courbes en escalier, médianes bruitées (surtout rho, algorithme probabiliste). Quand un algo échoue sur tous les essais d'une taille, on le marque échec aux tailles suivantes sans le relancer (`timeout(extrapole)` dans le CSV).
- Dans la famille « fermat », p n'est pas un premier sûr : p-1 peut réussir « par chance » (ex. 80–96 bits).
- Taille réelle de N à ±1 bit de la valeur nominale.

## 7. Références
- J. M. Pollard, *Theorems on factorization and primality testing*, Proc. Cambridge Phil. Soc. 76 (1974) — p-1.
- J. M. Pollard, *A Monte Carlo method for factorization*, BIT 15 (1975) — rho.
- R. Brent, *An improved Monte Carlo factorization algorithm*, BIT 20 (1980).
- R. Crandall, C. Pomerance, *Prime Numbers: A Computational Perspective*, Springer (chap. 5).
