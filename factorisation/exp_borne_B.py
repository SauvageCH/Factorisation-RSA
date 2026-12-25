"""
exp_borne_B.py -- Approfondissement : choix de la borne B dans p-1 de Pollard.
Pour des modules de 64 bits dont p-1 est friable (borne de construction 2^12),
on mesure : taux de succès et temps en fonction de B (étape 1 uniquement).
Théorie : succès <=> P+(p-1) <= B (plus grand facteur premier de p-1), avec
coût ~ B / ln B exponentiations modulaires.
"""
import csv, time
from algos import pollard_p1, crible
from generateur import generer

def plus_grand_facteur_premier(m):
    pf, d = 1, 2
    while d * d <= m:
        while m % d == 0:
            pf, m = d, m // d
        d += 1
    return max(pf, m) if m > 1 else pf

if __name__ == "__main__":
    N_MOD = 20
    mods = [generer("p1", 64, seed=500 + i) for i in range(N_MOD)]
    # succès <=> B >= min(P+(p-1), P+(q-1)) : le facteur friable est le premier qui tombe
    P = [min(plus_grand_facteur_premier(p - 1), plus_grand_facteur_premier(q - 1)) for _, p, q in mods]
    Bs = [1 << k for k in range(4, 17)]
    with open("results_B.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["B", "taux_succes", "temps_moyen", "P_median"])
        for B in Bs:
            ok, tt = 0, 0.0
            for (n, p, q) in mods:
                # le facteur friable est celui dont p-1 est B_friable ; on teste les deux
                t0 = time.perf_counter()
                r = pollard_p1(n, B=B)
                tt += time.perf_counter() - t0
                ok += r.succes
            w.writerow([B, ok / N_MOD, tt / N_MOD, sorted(P)[N_MOD // 2]])
            print(B, ok / N_MOD, round(tt / N_MOD, 5), flush=True)
