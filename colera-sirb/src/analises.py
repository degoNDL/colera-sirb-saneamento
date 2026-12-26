"""Roda todas as análises do artigo e grava figuras, tabelas e números.

Uso (na raiz do projeto):  python src/analises.py
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter
from scipy.stats import qmc, rankdata

from modelo import (Parametros, equilibrio_endemico, numero_reproducao,
                    reducao_critica, simular)

RAIZ = Path(__file__).resolve().parents[1]
ART, RES = RAIZ / "artigo", RAIZ / "resultados"
FIG = ART / "figuras"            # junto do .tex: a pasta artigo/ compila sozinha
SEMENTE, AMOSTRAS, DIAS = 2026, 2000, 365

TINTA, TINTA2, GRADE = "#191919", "#666666", "#e7e7e7"
AZUL, LARANJA, VERDE, AMARELO = "#257de0", "#f47230", "#00b894", "#f2a600"
# A cor acompanha a medida em todas as figuras.
COR = {"sem": TINTA, "agua": AZUL, "esgoto": LARANJA, "ambas": VERDE}
ROTULO = {"sem": "Sem intervenção", "agua": "Só água", "esgoto": "Só esgoto",
          "ambas": "Água + esgoto"}

# Faixa de R0 por província estimada por Mukandavire et al. (2011), PNAS.
R0_ZIMBABUE = (1.11, 2.72)

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 8.5, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": TINTA2,
    "xtick.color": TINTA2, "ytick.color": TINTA2, "text.color": TINTA,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRADE, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "lines.linewidth": 1.8, "legend.frameon": False, "pdf.fonttype": 42,
})


def br(x: float, casas: int = 0) -> str:
    """Número no padrão brasileiro: 5.868,9."""
    return f"{x:,.{casas}f}".replace(",", "_").replace(".", ",").replace("_", ".")


def eixo_br(ax, x: int | None = None, y: int | None = None, fator: float = 1):
    if x is not None:
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: br(v * fator, x)))
    if y is not None:
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: br(v * fator, y)))


def painel(ax, letra: str, titulo: str):
    ax.set_title(f"$\\bf{{{letra}}}$  {titulo}", loc="left", fontsize=9, color=TINTA)


def salvar(fig, nome: str):
    fig.savefig(FIG / f"{nome}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{nome}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def gravar_csv(nome: str, cabecalho: list[str], linhas):
    with open(RES / nome, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cabecalho)
        w.writerows(linhas)


# --------------------------------------------------------------------------- 1
def cenarios(base: Parametros, x: float = 0.20):
    """Mesma redução de 20% aplicada à água, ao esgoto ou às duas."""
    ps = {"sem": base, "agua": base.com(x_a=x), "esgoto": base.com(x_e=x),
          "ambas": base.com(x_a=x, x_e=x)}
    sims = {k: simular(p, DIAS) for k, p in ps.items()}
    linhas = []
    for k, p in ps.items():
        s, i = sims[k], sims[k]["I"].argmax()
        linhas.append([ROTULO[k], p.x_a, p.x_e, round(numero_reproducao(p), 4),
                       round(s["I"][i], 2), int(s["t"][i]), round(s["C"][-1], 1),
                       round(100 * s["C"][-1] / p.H, 2)])
    gravar_csv("cenarios.csv", ["cenario", "x_a", "x_e", "Rc", "pico_I", "dia_pico",
                                "infeccoes_1ano", "taxa_ataque_pct"], linhas)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.1, 2.65), constrained_layout=True)
    for k, s in sims.items():
        est = "--" if k == "esgoto" else "-"
        larg = 1.6 if k == "esgoto" else (3.0 if k == "agua" else 1.8)
        for ax, v in ((a1, s["I"]), (a2, s["C"])):
            ax.plot(s["t"], v, est, color=COR[k], lw=larg, label=ROTULO[k])
    painel(a1, "a", "Pessoas infectadas")
    painel(a2, "b", "Infecções acumuladas")
    for ax in (a1, a2):
        ax.set(xlabel="Dias desde o primeiro caso", xlim=(0, DIAS), ylim=(0, None))
        eixo_br(ax, y=0)
    a1.set_ylabel("Pessoas")
    a1.legend(fontsize=7.5, loc="upper right")
    salvar(fig, "fig2_dinamica")
    return ps, sims, linhas


# --------------------------------------------------------------------------- 2
def limiar(base: Parametros):
    """Superfície de Rc e redução crítica em função de R0."""
    R0 = numero_reproducao(base)
    g = np.linspace(0, 0.6, 121)
    XA, XE = np.meshgrid(g, g)
    RC = R0 * (1 - XA) * (1 - XE)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.1, 2.9), constrained_layout=True)
    rampa = LinearSegmentedColormap.from_list("azul", ["#e6f1fe", "#6aabf1", "#1757ac"])
    m = a1.pcolormesh(XA, XE, RC, cmap=rampa, shading="gouraud", rasterized=True)
    cb = fig.colorbar(m, ax=a1, pad=0.02)
    cb.set_label("$R_c$", color=TINTA2)
    cb.outline.set_visible(False)
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: br(v, 1)))
    a1.contour(XA, XE, RC, levels=[1.0], colors=TINTA, linewidths=1.8)
    a1.text(0.40, 0.40, "surto\nimpedido\n($R_c$ < 1)", ha="center", va="center", fontsize=8)
    a1.text(0.085, 0.07, "surto", ha="center", va="center", fontsize=8, color="white")
    uma, cada = reducao_critica(R0)
    a1.plot([uma, 0, cada], [0, uma, cada], "o", ms=6, mfc="white", mec=TINTA, clip_on=False, zorder=5)
    a1.annotate(f"{br(100*cada)}% + {br(100*cada)}%", (cada, cada), (7, 5),
                textcoords="offset points", fontsize=7.5)
    a1.annotate(f"{br(100*uma)}%", (uma, 0), (5, 6), textcoords="offset points", fontsize=7.5)
    a1.annotate(f"{br(100*uma)}%", (0, uma), (7, 3), textcoords="offset points", fontsize=7.5)
    a1.grid(False)
    a1.set(xlabel="Redução da exposição à água, $x_a$ (%)", ylabel="Redução do despejo, $x_e$ (%)")
    eixo_br(a1, 0, 0, 100)
    painel(a1, "a", "Combinação das medidas")

    r = np.linspace(1, 4, 301)
    f1, f2 = 1 - 1 / r, 1 - 1 / np.sqrt(r)
    a2.axvspan(*R0_ZIMBABUE, color="#efefef", zorder=0)
    a2.text(np.mean(R0_ZIMBABUE), 0.785, "Zimbábue, 2008–2009", ha="center", fontsize=7.5, color=TINTA2)
    a2.plot(r, f1, color=AMARELO)
    a2.plot(r, f2, color=VERDE)
    a2.plot([R0, R0], [0, 0.76], color=TINTA2, lw=0.9, ls=":")
    a2.text(R0 + 0.04, 0.02, f"caso-base ({br(R0, 2)})", fontsize=7.5, color=TINTA2)
    a2.text(3.98, 0.785, "uma medida", ha="right", fontsize=8)
    a2.text(3.98, 0.43, "cada uma\nde duas", ha="right", fontsize=8, va="top")
    a2.set(xlabel="$R_0$ antes da intervenção", ylabel="Redução mínima (%)", xlim=(1, 4), ylim=(0, 0.84))
    eixo_br(a2, 1, 0)
    a2.yaxis.set_major_formatter(FuncFormatter(lambda v, _: br(100 * v)))
    painel(a2, "b", "Redução necessária para $R_c$ = 1")
    salvar(fig, "fig3_limiar")
    gravar_csv("reducao_critica.csv", ["R0", "uma_medida", "cada_uma_de_duas"],
               [[round(v, 2), *(round(x, 4) for x in reducao_critica(v))]
                for v in (R0_ZIMBABUE[0], R0, 2.0, R0_ZIMBABUE[1], 4.0)])


# --------------------------------------------------------------------------- 3
def importacao(base: Parametros, x: float = 0.5, phi: float = 10.0):
    """Mesma Rc < 1, com vibriões chegando de fora pela água."""
    casos = {"agua": base.com(x_a=x, phi=phi), "esgoto": base.com(x_e=x, phi=phi)}
    sims = {k: simular(p, DIAS, I0=0) for k, p in casos.items()}
    gravar_csv("importacao.csv", ["cenario", "Rc", "phi", "infeccoes_1ano"],
               [[ROTULO[k], round(numero_reproducao(casos[k]), 4), phi,
                 round(sims[k]["C"][-1], 1)] for k in casos])
    return casos, sims


def prcc(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Coeficiente de correlação parcial de postos de cada coluna de X com y."""
    XR, yr = np.apply_along_axis(rankdata, 0, X), rankdata(y)
    saida = []
    for j in range(X.shape[1]):
        Z = np.column_stack([np.ones(len(y)), np.delete(XR, j, axis=1)])
        rx = XR[:, j] - Z @ np.linalg.lstsq(Z, XR[:, j], rcond=None)[0]
        ry = yr - Z @ np.linalg.lstsq(Z, yr, rcond=None)[0]
        saida.append(np.corrcoef(rx, ry)[0, 1])
    return np.array(saida)


def sensibilidade(base: Parametros):
    """Hipercubo latino com cada parâmetro em ±50% do valor-base."""
    nomes = ["a", "e", "K", "r", "delta", "n"]
    v0 = np.array([getattr(base, k) for k in nomes])
    U = qmc.LatinHypercube(d=len(nomes), seed=SEMENTE).random(AMOSTRAS)
    X = v0 * (0.5 + U)
    ps = [base.com(**dict(zip(nomes, linha))) for linha in X]
    R0 = np.array([numero_reproducao(p) for p in ps])
    ataque = np.array([simular(p, DIAS, pontos=2)["C"][-1] / p.H for p in ps])
    coef = prcc(X, ataque)
    rng = np.random.default_rng(SEMENTE)
    idx = rng.integers(0, AMOSTRAS, (500, AMOSTRAS))
    ic = np.percentile([prcc(X[i], ataque[i]) for i in idx], [2.5, 97.5], axis=0)
    gravar_csv("sensibilidade_prcc.csv", ["parametro", "prcc", "ic95_inf", "ic95_sup"],
               [[k, *(round(float(v), 4) for v in (c, a, b))] for k, c, a, b in zip(nomes, coef, *ic)])
    gravar_csv("amostras_sensibilidade.csv", nomes + ["R0", "taxa_ataque_1ano"],
               [[*(f"{v:.6g}" for v in l), f"{r:.6g}", f"{t:.6g}"] for l, r, t in zip(X, R0, ataque)])
    return nomes, coef, ic, R0, ataque


def figura4(sims, R0s):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.1, 2.65), constrained_layout=True)
    for k, s in sims.items():
        a1.plot(s["t"], s["C"], color=COR[k])
        a1.annotate(f"{ROTULO[k]}: {br(s['C'][-1])}", (DIAS, s["C"][-1]), (-4, 5),
                    textcoords="offset points", ha="right", fontsize=8)
    a1.set(xlabel="Dias", ylabel="Infecções acumuladas", xlim=(0, DIAS),
           ylim=(0, 1.15 * max(s["C"][-1] for s in sims.values())))
    eixo_br(a1, y=0)
    painel(a1, "a", "Importação com $R_c$ igual")

    g = np.linspace(0, 0.9, 181)
    uma = [np.mean(R0s * (1 - x) < 1) for x in g]
    duas = [np.mean(R0s * (1 - x) ** 2 < 1) for x in g]
    a2.plot(g, uma, color=AMARELO)
    a2.plot(g, duas, color=VERDE)
    a2.axhline(0.95, color=TINTA2, lw=0.9, ls=":")
    a2.text(0.01, 0.965, "95%", fontsize=7.5, color=TINTA2)
    a2.text(0.60, 0.62, "uma medida", fontsize=8)
    a2.text(0.33, 0.86, "duas medidas\niguais", fontsize=8, ha="right", va="center")
    a2.set(xlabel="Redução em cada medida (%)", ylabel="Conjuntos com $R_c$ < 1 (%)",
           xlim=(0, 0.9), ylim=(0, 1.04))
    eixo_br(a2, 0, 0, 100)
    painel(a2, "b", "Robustez à incerteza dos parâmetros")
    gravar_csv("robustez.csv", ["reducao", "prob_uma_medida", "prob_duas_medidas"],
               [[round(x, 3), round(u, 4), round(d, 4)] for x, u, d in zip(g, uma, duas)])
    salvar(fig, "fig4_importacao_robustez")


# --------------------------------------------------------------------------- 4
def numeros_para_o_artigo(base, linhas, casos, sims_imp, nomes, coef, R0s, ataque):
    """Gera macros LaTeX: nenhum resultado é digitado à mão no artigo."""
    R0 = numero_reproducao(base)
    uma, cada = reducao_critica(R0)
    umaZ, cadaZ = reducao_critica(R0_ZIMBABUE[1])
    # Redução que mantém Rc < 1 em 95% das combinações de parâmetros.
    q95 = float(np.percentile(R0s, 95))
    umaQ, cadaQ = reducao_critica(q95)
    eq = equilibrio_endemico(base)
    c = dict(zip(nomes, coef))
    m = {"Rzero": br(R0, 2), "UmaBase": br(100 * uma, 1), "CadaBase": br(100 * cada, 1),
         "UmaZimb": br(100 * umaZ, 1), "CadaZimb": br(100 * cadaZ, 1),
         "RzeroQ": br(q95, 2), "UmaQ": br(100 * umaQ, 1), "CadaQ": br(100 * cadaQ, 1),
         "FracSurto": br(100 * np.mean(R0s > 1), 1),
         "EndemI": br(eq[1], 1), "EndemS": br(eq[0]),
         "ImpAgua": br(sims_imp["agua"]["C"][-1]), "ImpEsgoto": br(sims_imp["esgoto"]["C"][-1]),
         "ImpRazao": br(sims_imp["esgoto"]["C"][-1] / sims_imp["agua"]["C"][-1], 1),
         "ImpRc": br(numero_reproducao(casos["agua"]), 2),
         "CoberturaBase": br(100 * uma / 0.8, 1), "CoberturaZimb": br(100 * umaZ / 0.8, 1)}
    for nome, l in zip(("Sem", "Agua", "Esgoto", "Ambas"), linhas):
        m |= {f"Rc{nome}": br(l[3], 2), f"Pico{nome}": br(l[4]), f"Dia{nome}": br(l[5]),
              f"Inf{nome}": br(l[6]), f"Atq{nome}": br(l[7], 1)}
    for k, nome in zip(nomes, ("A", "E", "K", "R", "Delta", "N")):
        m[f"Prcc{nome}"] = br(c[k], 2)
    (ART / "numeros.tex").write_text(
        "% Gerado por src/analises.py. Não editar.\n" +
        "".join(f"\\newcommand{{\\{k}}}{{{v.replace('-', '$-$').replace(',', '{,}')}}}\n" for k, v in m.items()), encoding="utf-8")
    return m


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    RES.mkdir(exist_ok=True)
    base = Parametros()
    _, sims, linhas = cenarios(base)
    limiar(base)
    casos, sims_imp = importacao(base)
    nomes, coef, ic, R0s, ataque = sensibilidade(base)
    figura4(sims_imp, R0s)
    for k, v in numeros_para_o_artigo(base, linhas, casos, sims_imp, nomes, coef, R0s, ataque).items():
        print(f"{k:14s} {v}")


if __name__ == "__main__":
    main()
