"""tests.py -- validation sur les exemples du cours et sur les familles de modules."""
from algos import fermat, pollard_rho, pollard_p1, cle_rsa_depuis_facteurs
from generateur import generer, FAMILLES

# (n, e, p, q, d) tirés du Challenge #2 du cours
COURS = [(7599016027, 65537, 99991, 75997, 1962176633),
         (7599016027, 17, 99991, 75997, 2234952953),
         (1002682255717, 65537, 1002583, 1000099, None)]

def test_cours():
    for n, e, p, q, d in COURS:
        for algo in (fermat, pollard_rho, pollard_p1):
            r = algo(n)
            assert r.succes and (r.p, r.q) == (min(p, q), max(p, q)), (algo.__name__, n)
        phi, dd = cle_rsa_depuis_facteurs(min(p, q), max(p, q), e)
        assert phi == (p - 1) * (q - 1)
        if d: assert dd == d, (dd, d)
    print("OK cours : p, q, phi(n), d retrouvés (e=65537 et e=17)")

def test_familles():
    # chaque algo doit réussir sur sa famille "facile", à 48 bits
    attendu = {"fermat": fermat, "p1": pollard_p1, "rho": pollard_rho}
    for fam, algo in attendu.items():
        for s in range(5):
            n, p, q = generer(fam, 48, seed=s)
            r = algo(n)
            assert r.succes and r.p == p, (fam, n)
    print("OK familles : chaque attaque casse sa famille facile")

def test_tous_pareil():
    for s in range(20):
        n, p, q = generer("generic", 40, seed=s)
        assert pollard_rho(n).p == p
    print("OK rho sur 20 modules génériques de 40 bits")

if __name__ == "__main__":
    test_cours(); test_familles(); test_tous_pareil()
