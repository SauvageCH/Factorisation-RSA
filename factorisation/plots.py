"""plots.py -- courbes (échelle log) et tableau récapitulatif à partir de results.csv / results_B.csv."""
import csv, statistics as st, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COUL = {"fermat": "tab:blue", "rho": "tab:green", "p-1": "tab:red"}
NOMS = {"fermat": "Fermat", "p1": "Modules p-1 friable", "rho": "Modules à petit facteur", "generic": "Modules génériques (sûrs)"}
TITRES = {"fermat": "Famille « Fermat » (p ≈ q)", "p1": "Famille « p-1 » (p-1 friable)",
          "rho": "Famille « rho » (petit facteur)", "generic": "Famille « générique » (premiers sûrs)"}

def charge():
    with open("results.csv") as f:
        return list(csv.DictReader(f))

def regroupe(rows):
    d = {}
    for r in rows:
        d.setdefault((r["famille"], r["algo"], int(r["bits"])), []).append(r)
    return d

def courbes_temps(rows, limite):
    d = regroupe(rows)
    fig, axs = plt.subplots(2, 2, figsize=(12, 8), sharey=True)
    for ax, fam in zip(axs.flat, ["fermat", "p1", "rho", "generic"]):
        for algo in ("fermat", "rho", "p-1"):
            xs, ys, xe, ye = [], [], [], []
            for bits in sorted({k[2] for k in d}):
                lot = d.get((fam, algo, bits))
                if not lot: continue
                ok = [float(r["temps"]) for r in lot if r["succes"] == "1"]
                if len(ok) >= (len(lot) + 1) // 2:             # majorité de succès
                    xs.append(bits); ys.append(max(st.median(ok), 1e-6))
                else:
                    xe.append(bits); ye.append(limite)
            ax.plot(xs, ys, "o-", color=COUL[algo], label=algo if algo != "fermat" else "Fermat")
            ax.plot(xe, ye, "x", color=COUL[algo], ms=9, mew=2)
        ax.axhline(limite, color="gray", ls=":", lw=1)
        ax.set_yscale("log"); ax.set_title(TITRES[fam]); ax.set_xlabel("taille de N (bits)")
        ax.grid(True, which="both", alpha=.3)
    axs[0, 0].set_ylabel("temps médian (s), log"); axs[1, 0].set_ylabel("temps médian (s), log")
    axs[0, 0].legend(title="✕ = échec / temps limite")
    fig.suptitle("Temps de factorisation selon la taille de N et la structure")
    fig.tight_layout(); fig.savefig("fig_temps_par_famille.png", dpi=130); plt.close(fig)

def pentes(rows):
    """Régression log2(iterations) = a*bits + b pour chaque (famille, algo) avec >= 3 points réussis."""
    d = regroupe(rows); out = []
    for fam in ["fermat", "p1", "rho", "generic"]:
        for algo in ("fermat", "rho", "p-1"):
            X, Y = [], []
            for (f, a, bits), lot in d.items():
                if f == fam and a == algo:
                    its = [float(r["iterations"]) for r in lot if r["succes"] == "1" and float(r["iterations"]) > 0]
                    if its and len(its) == len(lot):
                        X.append(bits); Y.append(math.log2(st.median(its)))
            if len(X) >= 3:
                a_, b_ = np.polyfit(X, Y, 1); out.append((fam, algo, len(X), a_, b_))
    return out

def courbe_pente_rho(rows):
    d = regroupe(rows)
    fig, ax = plt.subplots(figsize=(7, 5))
    for fam, c in (("generic", "tab:green"), ("rho", "tab:olive"), ("fermat", "tab:blue")):
        X, Y = [], []
        for bits in sorted({k[2] for k in d}):
            lot = d.get((fam, "rho", bits), [])
            its = [float(r["iterations"]) for r in lot if r["succes"] == "1" and float(r["iterations"]) > 0]
            if its and len(its) == len(lot):
                X.append(bits); Y.append(st.median(its))
        if len(X) >= 3:
            a, b = np.polyfit(X, np.log2(Y), 1)
            ax.plot(X, Y, "o", color=c); ax.plot(X, 2 ** (a * np.array(X) + b), "-", color=c, label=f"{NOMS[fam]} : pente {a:.3f}")
    xx = np.array([40, 120]); ax.plot(xx, 2 ** (xx / 4 - 2), "k--", label="théorie N^(1/4) : pente 0,25")
    ax.set_yscale("log", base=2); ax.set_xlabel("taille de N (bits)"); ax.set_ylabel("itérations de rho (log2)")
    ax.set_title("rho de Pollard : pente en échelle log"); ax.grid(True, which="both", alpha=.3); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig("fig_pente_rho.png", dpi=130); plt.close(fig)

def courbe_B():
    try:
        with open("results_B.csv") as f: r = list(csv.DictReader(f))
    except FileNotFoundError:
        return
    B = [int(x["B"]) for x in r]; s = [float(x["taux_succes"]) for x in r]; t = [float(x["temps_moyen"]) for x in r]
    fig, ax = plt.subplots(figsize=(7, 5)); ax2 = ax.twinx()
    ax.plot(B, s, "o-", color="tab:red", label="taux de succès"); ax2.plot(B, t, "s--", color="tab:gray", label="temps moyen")
    ax.set_xscale("log", base=2); ax2.set_yscale("log"); ax.set_xlabel("borne B"); ax.set_ylabel("taux de succès"); ax2.set_ylabel("temps moyen (s)")
    ax.set_title("p-1 de Pollard : choix de la borne B (modules 64 bits, p-1 4096-friable)")
    ax.grid(True, alpha=.3); fig.legend(loc="center right", bbox_to_anchor=(.85, .5), fontsize=8)
    fig.tight_layout(); fig.savefig("fig_borne_B.png", dpi=130); plt.close(fig)

def tableau(rows, limite):
    d = regroupe(rows); bits_l = sorted({k[2] for k in d})
    lignes = []
    for fam in ["fermat", "p1", "rho", "generic"]:
        lignes.append(f"\n### {TITRES[fam]}\n")
        lignes.append("| bits | Fermat | rho | p-1 |\n|---:|---:|---:|---:|")
        for bits in bits_l:
            cell = []
            for algo in ("fermat", "rho", "p-1"):
                lot = d.get((fam, algo, bits), [])
                ok = [float(r["temps"]) for r in lot if r["succes"] == "1"]
                cell.append(f"{st.median(ok):.4f} s" if len(ok) >= (len(lot) + 1) // 2 else f"> {limite:g} s ✕")
            lignes.append(f"| {bits} | " + " | ".join(cell) + " |")
    return "\n".join(lignes)

if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")   # pour que print() n'échoue pas non plus dans la console

    LIM = 2.0
    rows = charge()
    courbes_temps(rows, LIM); courbe_pente_rho(rows); courbe_B()
    p = pentes(rows)
    with open("summary.md", "w", encoding="utf-8") as f:
        f.write("## Temps médians (3 modules par case)\n" + tableau(rows, LIM) + "\n\n")
        f.write("## Pentes de log2(itérations) en fonction de la taille de N (bits)\n\n| famille | algo | points | pente |\n|---|---|---:|---:|\n")
        for fam, algo, n, a, b in p:
            f.write(f"| {fam} | {algo} | {n} | {a:.3f} |\n")
    print(open("summary.md", encoding="utf-8").read())
