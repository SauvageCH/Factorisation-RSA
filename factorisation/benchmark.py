"""
benchmark.py -- Partie B : temps de factorisation selon la taille de N et la structure.

Pour chaque (famille, taille, algo) : TRIALS modules, chacun avec un temps limite.
Optimisation : si un algo a échoué sur tous les essais à la taille précédente
pour une famille, on suppose (complexité croissante) qu'il échouera aussi aux
tailles suivantes -> marqué "timeout (extrapolé)" sans le relancer.
Résultats écrits dans results.csv (une ligne par essai).
"""
import csv, sys, time
from algos import fermat, pollard_rho, pollard_p1
from generateur import generer, FAMILLES

TAILLES = list(range(40, 121, 8))     # 40, 48, ..., 120 bits
TRIALS = 3
LIMITE = 2.0                          # secondes par factorisation

def lance(algo, n):
    dl = time.perf_counter() + LIMITE
    return {"fermat": fermat, "rho": pollard_rho, "p-1": pollard_p1}[algo](n, deadline=dl)

if __name__ == "__main__":
    abandon = set()                   # (famille, algo) déjà hors de portée
    with open("results.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["famille", "bits", "essai", "algo", "succes", "temps", "iterations", "raison", "n", "p", "q"])
        for bits in TAILLES:
            for fam in FAMILLES:
                mods = [generer(fam, bits, seed=1000 * bits + i) for i in range(TRIALS)]
                for algo in ("fermat", "rho", "p-1"):
                    if (fam, algo) in abandon:
                        for i, (n, p, q) in enumerate(mods):
                            w.writerow([fam, bits, i, algo, 0, LIMITE, 0, "timeout(extrapole)", n, p, q])
                        continue 
                    nb_echecs = 0
                    for i, (n, p, q) in enumerate(mods):
                        r = lance(algo, n)
                        ok = r.succes and r.p == p
                        nb_echecs += not ok
                        w.writerow([fam, bits, i, algo, int(ok), round(r.temps, 6) if ok else LIMITE,
                                    r.iterations, r.raison, n, p, q])
                    if nb_echecs == TRIALS:
                        abandon.add((fam, algo))
                f.flush()
                print(bits, fam, "fini", flush=True)
