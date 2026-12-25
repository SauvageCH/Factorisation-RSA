"""
algos.py -- Partie A : implémentation de trois algorithmes de factorisation.

    1. Fermat            (efficace si p et q sont proches)
    2. rho de Pollard    (variante de Brent, complexité ~ N^(1/4))
    3. p-1 de Pollard    (efficace si p-1 est friable / B-smooth)

Chaque algorithme renvoie un objet `Resultat` (p, q, nb d'itérations, temps).
Si l'algorithme échoue (ou dépasse le temps limite), p = q = None.

"""
from dataclasses import dataclass
from math import gcd, isqrt
import random
import time


# --------------------------------------------------------------------------
#  Outils communs
# --------------------------------------------------------------------------
@dataclass
class Resultat:
    algo: str
    n: int
    p: int | None          # facteur trouvé (le plus petit des deux)
    q: int | None          # cofacteur n // p
    iterations: int        # mesure indépendante de la machine
    temps: float           # secondes
    raison: str = "ok"     # "ok", "timeout", "echec"

    @property
    def succes(self) -> bool:
        return self.p is not None


class Timeout(Exception):
    pass


def _verif(deadline):
    if deadline is not None and time.perf_counter() > deadline:
        raise Timeout


def _ordonne(n, f):
    """Retourne (p, q) avec p <= q si f est un vrai facteur non trivial de n."""
    if f is None or f in (1, n):
        return None, None
    p, q = sorted((f, n // f))
    return p, q


def est_premier(n: int) -> bool:
    """Miller-Rabin ; déterministe pour n < 3.3e24, probabiliste fiable au-delà."""
    if n < 2:
        return False
    petits = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in petits:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in petits:                      # 12 bases fixes + quelques aléatoires
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def crible(limite: int) -> list[int]:
    """Crible d'Ératosthène : tous les premiers <= limite."""
    if limite < 2:
        return []
    t = bytearray([1]) * (limite + 1)
    t[0] = t[1] = 0
    for i in range(2, isqrt(limite) + 1):
        if t[i]:
            t[i * i::i] = bytearray(len(t[i * i::i]))
    return [i for i, v in enumerate(t) if v]


def cle_rsa_depuis_facteurs(p: int, q: int, e: int):
    """Cryptanalyse : à partir de (p, q, e) reconstruit phi(n) et la clé privée d."""
    phi = (p - 1) * (q - 1)
    d = pow(e, -1, phi)                  # inverse modulaire (Euclide étendu)
    return phi, d


# --------------------------------------------------------------------------
#  1. Fermat
# --------------------------------------------------------------------------
def fermat(n: int, deadline: float | None = None, max_iter: int | None = None) -> Resultat:
    """
    Cherche a, b tels que n = a^2 - b^2 = (a-b)(a+b).

    On part de a = ceil(sqrt(n)) et on incrémente a jusqu'à ce que a^2 - n
    soit un carré parfait. Le nombre d'itérations est ~ (q-p)^2 / (8 sqrt(n)) :
    très petit si p ~ q, catastrophique si p et q sont éloignés.
    """
    t0 = time.perf_counter()
    if n % 2 == 0:
        return Resultat("fermat", n, 2, n // 2, 0, 0.0)
    a = isqrt(n)
    if a * a < n:
        a += 1
    b2 = a * a - n
    it = 0
    try:
        while True:
            b = isqrt(b2)
            if b * b == b2:
                p, q = _ordonne(n, a - b)
                if p:
                    return Resultat("fermat", n, p, q, it, time.perf_counter() - t0)
                return Resultat("fermat", n, None, None, it,
                                time.perf_counter() - t0, "echec")
            b2 += 2 * a + 1             # (a+1)^2 - n = a^2 - n + 2a + 1
            a += 1
            it += 1
            if it & 0x3FF == 0:
                _verif(deadline)
                if max_iter and it >= max_iter:
                    raise Timeout
    except Timeout:
        return Resultat("fermat", n, None, None, it,
                        time.perf_counter() - t0, "timeout")


# --------------------------------------------------------------------------
#  2. rho de Pollard (variante de Brent)
# --------------------------------------------------------------------------
def pollard_rho(n: int, deadline: float | None = None,
                batch: int = 128, essais: int = 20) -> Resultat:
    """
    Suite pseudo-aléatoire x_{i+1} = x_i^2 + c mod n.
    Modulo un facteur p, la suite entre dans un cycle après ~ sqrt(p) termes
    (paradoxe des anniversaires) alors que modulo n elle ne cycle pas encore.
    Quand x_i = x_j mod p mais x_i != x_j mod n, gcd(x_i - x_j, n) donne p.

    Variante de Brent : détection de cycle par puissances de 2 et un seul gcd
    pour `batch` itérations (produit cumulé) -> beaucoup plus rapide que
    Floyd + un gcd à chaque pas. Complexité attendue O(sqrt(p)) = O(n^(1/4)).
    """
    t0 = time.perf_counter()
    if n % 2 == 0:
        return Resultat("rho", n, 2, n // 2, 0, 0.0)
    it = 0
    try:
        for _ in range(essais):                       # on change c si échec
            y = random.randrange(1, n)
            c = random.randrange(1, n)
            m = batch
            g = r = q = 1
            x = ys = y
            while g == 1:
                x = y
                for _ in range(r):
                    y = (y * y + c) % n
                it += r
                k = 0
                while k < r and g == 1:
                    ys = y
                    pas = min(m, r - k)
                    for _ in range(pas):
                        y = (y * y + c) % n
                        q = q * abs(x - y) % n
                    g = gcd(q, n)
                    k += m
                    it += pas
                    _verif(deadline)
                r *= 2
            if g == n:                                # backtrack : gcd pas à pas
                g = 1
                while g == 1:
                    ys = (ys * ys + c) % n
                    g = gcd(abs(x - ys), n)
            if g != n:
                p, q_ = _ordonne(n, g)
                if p:
                    return Resultat("rho", n, p, q_, it, time.perf_counter() - t0)
        return Resultat("rho", n, None, None, it, time.perf_counter() - t0, "echec")
    except Timeout:
        return Resultat("rho", n, None, None, it, time.perf_counter() - t0, "timeout")


# --------------------------------------------------------------------------
#  3. p-1 de Pollard
# --------------------------------------------------------------------------
_CACHE_PREMIERS: list[int] = []


def _premiers_jusqua(B: int) -> list[int]:
    global _CACHE_PREMIERS
    if not _CACHE_PREMIERS or _CACHE_PREMIERS[-1] < B:
        _CACHE_PREMIERS = crible(max(B, 2 * (_CACHE_PREMIERS[-1] if _CACHE_PREMIERS else 1024)))
    # recherche dichotomique de la borne
    from bisect import bisect_right
    return _CACHE_PREMIERS[:bisect_right(_CACHE_PREMIERS, B)]


def _p1_une_borne(n, B, deadline, a=2, batch=64):
    """Étape 1 de p-1 pour une borne B. Renvoie (facteur ou None, nb d'exp.)."""
    premiers = _premiers_jusqua(B)
    exps = 0
    a_ref = a                                   # état au début du lot
    for debut in range(0, len(premiers), batch):
        lot = premiers[debut:debut + batch]
        a_ref = a
        for q in lot:
            e = q
            while e * q <= B:                   # plus grande puissance q^k <= B
                e *= q
            a = pow(a, e, n)
            exps += 1
        _verif(deadline)
        g = gcd(a - 1, n)
        if g == n:                              # tous les facteurs d'un coup :
            a = a_ref                           # on rejoue le lot premier par premier
            for q in lot:
                e = q
                while e * q <= B:
                    e *= q
                a = pow(a, e, n)
                g = gcd(a - 1, n)
                if g != 1:
                    return (g if g != n else None), exps
            return None, exps
        if g != 1:
            return g, exps
    return None, exps


def pollard_p1(n: int, B: int | None = None, B_max: int = 1 << 22,
               deadline: float | None = None) -> Resultat:
    """
    Si p-1 divise M = ppcm(1..B) (p-1 est B-friable), alors pour tout a premier
    avec p :  a^M = 1 (mod p)  (petit théorème de Fermat).
    Donc gcd(a^M - 1, n) est un multiple de p ; c'est un facteur non trivial
    tant que q-1 ne divise pas M.

    B fixé  -> une seule tentative.
    B = None -> on double B (2^8, 2^9, ...) jusqu'à B_max : choix adaptatif.
    """
    t0 = time.perf_counter()
    if n % 2 == 0:
        return Resultat("p-1", n, 2, n // 2, 0, 0.0)
    bornes = [B] if B else [1 << k for k in range(8, 64) if (1 << k) <= B_max]
    exps = 0
    try:
        for borne in bornes:
            g, e = _p1_une_borne(n, borne, deadline)
            exps += e
            p, q = _ordonne(n, g)
            if p:
                return Resultat("p-1", n, p, q, exps, time.perf_counter() - t0)
        return Resultat("p-1", n, None, None, exps, time.perf_counter() - t0, "echec")
    except Timeout:
        return Resultat("p-1", n, None, None, exps, time.perf_counter() - t0, "timeout")


ALGOS = {"fermat": fermat, "rho": pollard_rho, "p-1": pollard_p1}
