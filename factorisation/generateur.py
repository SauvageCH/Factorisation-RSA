"""
generateur.py -- Partie B : générateur de modules RSA adaptés à chaque attaque.

Quatre familles de modules N = p * q (N de `bits` bits) :

  famille    facile pour     difficile pour      construction
  ---------  --------------  ------------------  -------------------------------------
  "fermat"   Fermat          (rho = référence)   q = premier suivant p + ~2^(bits/4)
  "p1"       p-1 de Pollard  Fermat              p-1 est B-friable ; q = premier sûr
  "rho"      rho de Pollard  Fermat, p-1         p petit (~N^(1/3)), p et q sûrs
  "generic"  (personne)      les trois           p, q premiers sûrs et équilibrés

Un premier sûr (safe prime) est p = 2r + 1 avec r premier : p-1 = 2r contient
un grand facteur premier, donc p-1 de Pollard ne peut pas le casser.
"""
import random
from algos import est_premier, crible

_PETITS = crible(2000)


def premier_aleatoire(bits: int, rng: random.Random) -> int:
    while True:
        c = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if est_premier(c):
            return c


def premier_sur(bits: int, rng: random.Random) -> int:
    """p = 2r+1, avec r et p premiers ; p a exactement `bits` bits."""
    while True:
        r = rng.getrandbits(bits - 1) | (1 << (bits - 2)) | 1
        if any(r % s == 0 for s in _PETITS[:60]) or any((2 * r + 1) % s == 0 for s in _PETITS[:60]):
            continue
        if est_premier(r) and est_premier(2 * r + 1):
            return 2 * r + 1


def premier_suivant(n: int) -> int:
    n += 1 if n % 2 == 0 else 2          # prochain entier impair > n
    while not est_premier(n):
        n += 2
    return n


def premier_friable(bits: int, B: int, rng: random.Random) -> int:
    """Premier p de `bits` bits tel que p-1 = 2 * (produit de premiers <= B)."""
    petits = [s for s in crible(B) if s > 2]
    while True:
        m = 2
        while m.bit_length() < bits - 1:
            m *= rng.choice(petits)
        if m.bit_length() == bits - 1 and est_premier(m + 1):
            return m + 1


def generer(famille: str, bits: int, seed: int | None = None, B_friable: int = 1 << 12):
    """Renvoie (n, p, q) avec n de `bits` bits (à 1 bit près)."""
    rng = random.Random(seed)
    h = bits // 2
    while True:
        if famille == "fermat":
            p = premier_aleatoire(h, rng)
            q = premier_suivant(p + (1 << max(1, bits // 4)) + rng.getrandbits(max(1, bits // 4)))
        elif famille == "p1":
            p = premier_friable(h, B_friable, rng)
            q = premier_sur(bits - h, rng)
        elif famille == "rho":
            tp = max(12, bits // 3)
            p = premier_sur(tp, rng)
            q = premier_sur(bits - tp, rng)
        elif famille == "generic":
            p = premier_sur(h, rng)
            q = premier_sur(bits - h, rng)
        else:
            raise ValueError(famille)
        if p != q and abs((p * q).bit_length() - bits) <= 1:
            p, q = sorted((p, q))
            return p * q, p, q


FAMILLES = ["fermat", "p1", "rho", "generic"]

if __name__ == "__main__":
    for f in FAMILLES:
        n, p, q = generer(f, 64, seed=1)
        print(f"{f:8s} n={n} ({n.bit_length()} bits)  p={p}  q={q}")
