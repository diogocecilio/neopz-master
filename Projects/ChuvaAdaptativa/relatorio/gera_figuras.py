#!/usr/bin/env python3
"""Figuras, tabelas e numeros do relatorio do ChuvaAdaptativa.

Le os pilotos do PC (~/projects/runs/chuva_adaptativa/piloto: f50 a 18 mm/h, 24 h) e, se existir, a campanha do fermi
(~/projects/runs/chuva_adaptativa/fermi, baixada com cluster/baixar.sh). Grava figs/*.pdf, tab/*.tex e numeros.tex.
Rodadas dos pilotos (prefixos):
  b24_iii, b24_i: malha do Rahardjo2007 (nivel 0) e 1 nivel, uniao das marcacoes de hora em hora, FS em 0 e 24 h
  g24_i:  malha grossa (colunas de 2,5 m) e 2 niveis, uniao, FS em 0 e 24 h
  gi24_i: malha grossa e 2 niveis, marcacao na integral no tempo, sem FS
"""
import glob
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator

AQUI = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.expanduser("~/projects/runs/chuva_adaptativa")
PIL, FERMI = os.path.join(RUNS, "piloto"), os.path.join(RUNS, "fermi")
FIGS, TAB = os.path.join(AQUI, "figs"), os.path.join(AQUI, "tab")
os.makedirs(FIGS, exist_ok=True)
os.makedirs(TAB, exist_ok=True)
TINTA, TINTA2, GRADE = "#0b0b0b", "#5c5c58", "#e4e3df"
COR = {"b24_iii": "#3a9a5b", "b24_i": "#2a78d6", "g24_i": "#e34948", "gi24_i": "#c98a1b"}
ROT = {"b24_iii": "malha base, (iii)", "b24_i": "malha base, (i)", "g24_i": "malha grossa, (i), união",
       "gi24_i": "malha grossa, (i), integral"}
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8.5})
SUP = [(0, 30), (30, 30), (40, 20), (70, 20)]  # o terreno


def estilo(ax, grade=True):
    if grade:
        ax.grid(True, color=GRADE, lw=0.7)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(TINTA2)
    ax.tick_params(labelsize=7.5, colors=TINTA2)


def virgula(x, fmt):
    return (fmt % x).replace(".", "{,}")


def arq(pre, suf):
    """O arquivo <pre>_<modelo>_f50_18_<suf> do piloto (o modelo vem do prefixo)."""
    base, mod = pre.rsplit("_", 1)
    f = os.path.join(PIL, f"{base}_{mod}_f50_18_{suf}")
    return f if os.path.exists(f) else None


def malha(f):
    m = pd.read_csv(f)
    return np.stack([m[["x1", "y1"]].values, m[["x2", "y2"]].values, m[["x3", "y3"]].values], axis=1)


def niveis_de(pre):
    return sorted(int(re.search(r"_malha_n(\d+)\.csv$", f).group(1))
                  for f in glob.glob(os.path.join(PIL, f"{pre.rsplit('_', 1)[0]}_{pre.rsplit('_', 1)[1]}_f50_18_malha_n*.csv")))


def desenha_malha(ax, tri, zoom=None, lw=0.15, titulo=""):
    ax.add_collection(PolyCollection(tri, facecolor="none", edgecolor=TINTA, linewidths=lw))
    ax.plot(*zip(*SUP), color=TINTA2, lw=0.6)
    if zoom:
        ax.set_xlim(zoom[0], zoom[1]), ax.set_ylim(zoom[2], zoom[3])
    else:
        ax.set_xlim(0, 70), ax.set_ylim(0, 30.5)
    ax.set_aspect("equal")
    ax.set_title(titulo, loc="left")
    estilo(ax, grade=False)


num = {}
pilotos = [p for p in ("b24_iii", "b24_i", "g24_i", "gi24_i") if arq(p, "malha_n0.csv")]

# ------------------------------------------------------------------ 1. a malha base e o nivel 1 (iii e i)
ZOOM = (20, 50, 12, 31)
if arq("b24_iii", "malha_n1.csv") and arq("b24_i", "malha_n1.csv"):
    t0 = malha(arq("b24_iii", "malha_n0.csv"))
    t3, t1 = malha(arq("b24_iii", "malha_n1.csv")), malha(arq("b24_i", "malha_n1.csv"))
    fig, axs = plt.subplots(2, 2, figsize=(7.4, 5.6))
    desenha_malha(axs[0, 0], t0, ZOOM, titulo=f"(a) nível 0: a malha do Rahardjo2007 ({len(t0)} triângulos)")
    desenha_malha(axs[0, 1], t3, ZOOM, titulo=f"(b) nível 1, modelo (iii) ({len(t3)} triângulos)")
    desenha_malha(axs[1, 0], t1, ZOOM, titulo=f"(c) nível 1, modelo (i) ({len(t1)} triângulos)")
    desenha_malha(axs[1, 1], t1, None, lw=0.08, titulo="(d) nível 1, modelo (i): o domínio todo")
    for ax in axs.flat:
        ax.set_xlabel("x (m)", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "malhas_base.pdf"))
    plt.close(fig)
    num["triBaseZero"], num["triBaseUmTres"] = str(len(t0)), str(len(t3))  # o (i) no nivel 1: \\triBaseUmUm

# ------------------------------------------------------------------ 2. o indicador no nivel 0 (6 e 24 h)
def campo(pre, nivel, t):
    f = arq(pre, f"campo_n{nivel}_{t}h.csv")
    return pd.read_csv(f) if f else None


cs = {(p, t): campo(p, 0, t) for p in ("b24_iii", "b24_i") for t in (6, 24)}
if all(v is not None for v in cs.values()):
    fig, axs = plt.subplots(2, 3, figsize=(7.6, 4.4))
    for i, t in enumerate((6, 24)):
        for j, (p, col, nome) in enumerate((("b24_iii", "eta2_pw", "(iii), $\\eta_K^2$ de $p_w$"),
                                            ("b24_i", "eta2_pw", "(i), $\\eta_K^2$ de $p_w$"),
                                            ("b24_i", "eta2_pa", "(i), $\\eta_K^2$ de $p_a$"))):
            c = cs[(p, t)]
            tri = np.stack([c[["x1", "y1"]].values, c[["x2", "y2"]].values, c[["x3", "y3"]].values], axis=1)
            e = c[col].values / max(c[col].max(), 1e-300)
            ax = axs[i, j]
            pc = PolyCollection(tri, array=np.maximum(e, 1e-6), cmap="magma_r", norm=LogNorm(1e-6, 1),
                                edgecolors="none")
            ax.add_collection(pc)
            # os marcados (Dorfler 0,65 deste instante): contorno
            o = np.argsort(-c[col].values)
            acc = np.cumsum(c[col].values[o])
            k = np.searchsorted(acc, 0.65 * acc[-1]) + 1
            ax.add_collection(PolyCollection(tri[o[:k]], facecolor="none", edgecolor="#2a78d6", linewidths=0.35))
            # o nivel d'agua (p_w = 0)
            pw = c[["p1", "p2", "p3"]].values.mean(axis=1)
            ax.tricontour(np.r_[c.x1, c.x2, c.x3], np.r_[c.y1, c.y2, c.y3], np.r_[c.p1, c.p2, c.p3], levels=[0],
                          colors=[TINTA2], linewidths=0.6, linestyles="--")
            ax.plot(*zip(*SUP), color=TINTA2, lw=0.6)
            ax.set_xlim(ZOOM[0], ZOOM[1]), ax.set_ylim(ZOOM[2], ZOOM[3]), ax.set_aspect("equal")
            ax.set_title(f"{t} h: {nome}; {k} marcados", loc="left", fontsize=7)
            estilo(ax, grade=False)
    cb = fig.colorbar(pc, ax=axs, shrink=0.8, pad=0.01)
    cb.set_label("$\\eta_K^2/\\max\\eta_K^2$", fontsize=7.5)
    fig.savefig(os.path.join(FIGS, "indicador.pdf"), bbox_inches="tight")
    plt.close(fig)

# ------------------------------------------------------------------ 3. a malha grossa: niveis 0 a 2 (uniao e integral)
grossas = [p for p in ("g24_i", "gi24_i") if arq(p, "malha_n0.csv")]
if grossas:
    nv = max(max(niveis_de(p)) for p in grossas) + 1
    fig, axs = plt.subplots(nv, len(grossas), figsize=(7.6, 1.45 * nv + 0.3), squeeze=False)
    for j, p in enumerate(grossas):
        for n in range(nv):
            ax = axs[n, j]
            f = arq(p, f"malha_n{n}.csv")
            if not f:
                ax.axis("off")
                continue
            t = malha(f)
            desenha_malha(ax, t, (0, 70, 9, 30.5), lw=0.1,
                          titulo=f"{'união' if p == 'g24_i' else 'integral'}, nível {n}: {len(t)} triângulos")
            ax.tick_params(labelsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "malhas_grossa.pdf"))
    plt.close(fig)
    # o detalhe da face no ultimo nivel de cada regra
    fig, axs = plt.subplots(1, len(grossas), figsize=(7.6, 3.0), squeeze=False)
    for j, p in enumerate(grossas):
        n = max(niveis_de(p))
        t = malha(arq(p, f"malha_n{n}.csv"))
        desenha_malha(axs[0, j], t, (24, 50, 14, 31), lw=0.15,
                      titulo=f"{'união' if p == 'g24_i' else 'integral'}, nível {n}: detalhe da face")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "malhas_grossa_face.pdf"))
    plt.close(fig)


# ------------------------------------------------------------------ 4. convergencia: eta, FS e nivel d'agua por nivel
def resumo(p):
    """Por nivel: triangulos, equacoes, eta(24 h), integral de eta^2, FS(0), FS(24), niveis d'agua, pa max, tempos."""
    zf, ff = arq(p, "zz.csv"), arq(p, "fs.csv")
    if not zf:
        return None
    z = pd.read_csv(zf)
    f = pd.read_csv(ff) if ff else None
    rows = []
    for n, g in z.groupby("nivel"):
        if g.t_h.max() < 24 - 1e-9:
            continue  # nivel ainda rodando
        r = {"nivel": n, "tri": int(g.elementos.iloc[0])}
        r["eta_pw24"] = g[np.isclose(g.t_h, 24)].eta_pw.iloc[0]
        r["eta_pa24"] = g[np.isclose(g.t_h, 24)].eta_pa.iloc[0]
        r["int_pw"] = np.trapezoid(g.eta_pw ** 2, g.t_h)
        r["int_pa"] = np.trapezoid(g.eta_pa ** 2, g.t_h)
        r["grad_pw24"] = g[np.isclose(g.t_h, 24)].grad_pw.iloc[0]
        if f is not None:
            h = f[f.nivel == n]
            r["neq"] = int(h.equacoes.iloc[0])
            for t in (0, 24):
                hh = h[np.isclose(h.t_h, t)]
                if len(hh):
                    r[f"FS{t}"] = hh.FS.iloc[0]
            hh = h[np.isclose(h.t_h, 24)]
            if len(hh):
                for c in ("nivel_crista", "nivel_meio", "nivel_pe", "pa_max", "infiltrado_m3m", "s_transiente",
                          "pw_min", "nos_face"):
                    r[c] = hh[c].iloc[0]
        rows.append(r)
    return pd.DataFrame(rows)


R = {p: resumo(p) for p in pilotos}
R = {p: r for p, r in R.items() if r is not None and len(r)}
if R:
    fig, axs = plt.subplots(2, 2, figsize=(7.4, 5.6))
    for p, r in R.items():
        x = r.neq if "neq" in r else r.tri * 5.1
        kw = dict(color=COR[p], marker="o", ms=3.5, lw=1.2, label=ROT[p])
        axs[0, 0].loglog(x, r.eta_pw24, **kw)
        axs[0, 0].loglog(x, np.sqrt(r.int_pw / 24), color=COR[p], marker="s", ms=3.5, lw=0.9, ls="--", mfc="none")
        if r.eta_pa24.max() > 0:
            axs[0, 1].loglog(x, r.eta_pa24, **kw)
            axs[0, 1].loglog(x, np.sqrt(r.int_pa / 24), color=COR[p], marker="s", ms=3.5, lw=0.9, ls="--",
                             mfc="none")
        # FS e nivel d'agua contra a malha mais fina do mesmo modelo (o ultimo nivel da malha base)
        ref = R.get("b24_iii" if p.endswith("_iii") else "b24_i")
        if ref is None or "FS24" not in ref or not (ref.FS24 > 0).all():
            ref = r
        if "FS24" in r and r.FS24.notna().all() and (r.FS24 > 0).all():
            axs[1, 0].semilogx(x, r.FS24 - ref.FS24.iloc[-1], **kw)
        if "nivel_crista" in r and r.nivel_crista.notna().all():
            axs[1, 1].semilogx(x, 100 * (r.nivel_crista - ref.nivel_crista.iloc[-1]), **kw)
            axs[1, 1].semilogx(x, 100 * (r.nivel_pe - ref.nivel_pe.iloc[-1]), color=COR[p], marker="^", ms=3.5,
                               lw=0.9, ls=":")
    xx = np.array([4e3, 1.2e5])
    for ax, y0 in ((axs[0, 0], 20.0), (axs[0, 1], 30.0)):
        ax.loglog(xx, y0 * (xx / xx[0]) ** -0.5, color=TINTA2, lw=0.8, ls="-.")
        ax.text(1.5e4, y0 * (1.5e4 / xx[0]) ** -0.5 * 1.15, "$N_{eq}^{-1/2}$", fontsize=6.5, color=TINTA2)
    axs[0, 0].set_ylabel("$\\eta$ de $p_w$ (kPa)")
    axs[0, 1].set_ylabel("$\\eta$ de $p_a$ (kPa)")
    axs[1, 0].set_ylabel("FS(24 h) $-$ FS da malha mais fina")
    axs[1, 1].set_ylabel("nível d'água $-$ o da malha mais fina (cm)")
    axs[0, 0].set_title("(a) $\\eta$ de $p_w$: em 24 h (cheio) e média no tempo (vazado)", loc="left", fontsize=7)
    axs[0, 1].set_title("(b) o mesmo para $p_a$ (modelo (i))", loc="left", fontsize=7)
    axs[1, 0].set_title("(c) FS em 24 h", loc="left", fontsize=7)
    axs[1, 1].set_title("(d) nível d'água em 24 h: crista (círculos) e pé (triângulos)", loc="left", fontsize=7)
    for ax in (axs[1, 0], axs[1, 1]):
        ax.axhline(0, color=TINTA2, lw=0.8)
    for ax in axs.flat:
        ax.set_xlabel("equações do transiente")
        estilo(ax)
    axs[0, 0].legend(fontsize=6.3, frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "convergencia.pdf"))
    plt.close(fig)

    # eta(t) por nivel
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.9))
    for p in R:
        z = pd.read_csv(arq(p, "zz.csv"))
        for n, g in z.groupby("nivel"):
            ls = ["-", "--", ":"][min(n, 2)]
            axs[0].plot(g.t_h, g.eta_pw, color=COR[p], lw=1.1, ls=ls, label=f"{ROT[p]}, nível {n}")
            if g.eta_pa.max() > 0:
                axs[1].plot(g.t_h, g.eta_pa, color=COR[p], lw=1.1, ls=ls)
    axs[0].set_ylabel("$\\eta$ de $p_w$ (kPa)"), axs[1].set_ylabel("$\\eta$ de $p_a$ (kPa)")
    for ax in axs:
        ax.set_xlabel("t (h)")
        ax.set_yscale("log")
        ax.set_xlim(0, 24)
        estilo(ax)
    axs[0].legend(fontsize=5.6, frameon=False, ncol=1, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "eta_tempo.pdf"))
    plt.close(fig)

    # tabela por rodada e nivel
    with open(os.path.join(TAB, "pilotos.tex"), "w") as f:
        f.write("\\begin{tabular}{lrrrrrrrrrrr}\n\\toprule\n")
        f.write("rodada & nível & triâng. & equações & $\\eta_{p_w}$ & $\\eta_{p_a}$ & "
                "$\\int\\!\\eta_{p_w}^2$ & FS(0) & FS(24) & crista & pé & transiente\\\\\n")
        f.write(" & & & & 24 h (kPa) & 24 h (kPa) & (kPa$^2$h) & & & 24 h (m) & 24 h (m) & (s)\\\\\n\\midrule\n")
        for p, r in R.items():
            for _, q in r.iterrows():
                g = lambda c, fmt: virgula(q[c], fmt) if c in q and pd.notna(q[c]) and not (
                        c.startswith("FS") and q[c] < 0) else "--"
                f.write(f"{ROT[p]} & {int(q.nivel)} & {int(q.tri)} & "
                        f"{int(q.neq) if 'neq' in q and pd.notna(q.neq) else '--'} & {g('eta_pw24', '%.2f')} & "
                        f"{g('eta_pa24', '%.2f') if q.eta_pa24 > 0 else '--'} & {g('int_pw', '%.0f')} & "
                        f"{g('FS0', '%.4f')} & {g('FS24', '%.4f')} & {g('nivel_crista', '%.3f')} & "
                        f"{g('nivel_pe', '%.3f')} & {g('s_transiente', '%.0f')}\\\\\n")
            f.write("\\addlinespace\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    PAL = ["Zero", "Um", "Dois", "Tres", "Quatro"]
    for p, r in R.items():
        tag = {"b24_iii": "BaseTres", "b24_i": "BaseUm", "g24_i": "GrossaU", "gi24_i": "GrossaI"}[p]
        num[f"niveisFeitos{tag}"] = str(len(r))
        for _, q in r.iterrows():
            N = PAL[int(q.nivel)]
            num[f"tri{tag}{N}"] = f"{int(q.tri)}"
            if "neq" in q and pd.notna(q.neq):
                num[f"neq{tag}{N}"] = f"{int(q.neq)}"
            num[f"etaPw{tag}{N}"] = virgula(q.eta_pw24, "%.2f")
            num[f"etaPa{tag}{N}"] = virgula(q.eta_pa24, "%.1f")
            num[f"intPw{tag}{N}"] = virgula(q.int_pw, "%.0f")
            num[f"intPa{tag}{N}"] = virgula(q.int_pa, "%.0f")
            if "FS24" in q and pd.notna(q.FS24) and q.FS24 > 0:
                num[f"FS{tag}{N}"] = virgula(q.FS24, "%.4f")
            if "nivel_crista" in q and pd.notna(q.nivel_crista):
                num[f"crista{tag}{N}"] = virgula(q.nivel_crista, "%.3f")
                num[f"pe{tag}{N}"] = virgula(q.nivel_pe, "%.3f")
                num[f"meio{tag}{N}"] = virgula(q.nivel_meio, "%.3f") if "nivel_meio" in q else "--"
            if "s_transiente" in q and pd.notna(q.s_transiente):
                num[f"seg{tag}{N}"] = f"{q.s_transiente:.0f}"
        if len(r) > 1 and "FS24" in r and r.FS24.notna().all() and (r.FS24 > 0).all():
            num[f"dFS{tag}"] = virgula(r.FS24.iloc[-1] - r.FS24.iloc[0], "%+.4f")
        if len(r) > 1:
            num[f"etaQueda{tag}"] = virgula(100 * (1 - r.eta_pw24.iloc[-1] / r.eta_pw24.iloc[0]), "%.0f")

# ------------------------------------------------------------------ 6. a camada da p_a sob a superficie (malha grossa, uniao)
def tri_de(c):
    return np.stack([c[["x1", "y1"]].values, c[["x2", "y2"]].values, c[["x3", "y3"]].values], axis=1)


ZA = (30, 56, 16.5, 30.8)
nvs = [n for n in range(6) if arq("g24_i", f"campo_n{n}_24h.csv")]
if nvs:
    sel = [nvs[0], nvs[-1]] if len(nvs) > 1 else nvs
    fig, axs = plt.subplots(len(sel), 2, figsize=(7.6, 2.6 * len(sel) + 0.3), squeeze=False)
    for i, n in enumerate(sel):
        c = campo("g24_i", n, 24)
        tri = tri_de(c)
        pa = c[["a1", "a2", "a3"]].values.mean(axis=1)
        ax = axs[i, 0]
        pc = PolyCollection(tri, array=pa, cmap="viridis", edgecolors=(0, 0, 0, 0.25), linewidths=0.15)
        pc.set_clim(0, 50)
        ax.add_collection(pc)
        ax.tricontour(np.r_[c.x1, c.x2, c.x3], np.r_[c.y1, c.y2, c.y3], np.r_[c.p1, c.p2, c.p3], levels=[0],
                      colors=["#e34948"], linewidths=1.0, linestyles="--")
        cb = fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.01)
        cb.set_label("$p_a$ (kPa)", fontsize=7)
        ax.set_title(f"nível {n} ({len(c)} triângulos): $p_a$ em 24 h; vermelho: $p_w = 0$", loc="left",
                     fontsize=7)
        ax = axs[i, 1]
        e = c.eta2_pa.values / c.eta2_pa.max()
        pc2 = PolyCollection(tri, array=np.maximum(e, 1e-6), cmap="magma_r", norm=LogNorm(1e-6, 1),
                             edgecolors="none")
        ax.add_collection(pc2)
        o = np.argsort(-c.eta2_pa.values)
        acc = np.cumsum(c.eta2_pa.values[o])
        k = np.searchsorted(acc, 0.65 * acc[-1]) + 1
        ax.add_collection(PolyCollection(tri[o[:k]], facecolor="none", edgecolor="#2a78d6", linewidths=0.5))
        cb = fig.colorbar(pc2, ax=ax, shrink=0.85, pad=0.01)
        cb.set_label("$\\eta_K^2/\\max$", fontsize=7)
        ax.set_title(f"$\\eta_K^2$ de $p_a$; azul: os {k} triângulos com 65 % do erro", loc="left",
                     fontsize=7)
        for ax in axs[i]:
            ax.plot(*zip(*SUP), color=TINTA2, lw=0.6)
            ax.set_xlim(ZA[0], ZA[1]), ax.set_ylim(ZA[2], ZA[3]), ax.set_aspect("equal")
            estilo(ax, grade=False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "camada_ar.pdf"))
    plt.close(fig)
    num["arNiveis"] = str(len(nvs))

# ------------------------------------------------------------------ 5. a campanha do fermi (quando houver)
camp = sorted(glob.glob(os.path.join(FERMI, "*", "rah_*_fs.csv")))
num["nFermi"] = str(len(camp))
if camp:
    linhas = []
    for f in camp:
        d = pd.read_csv(f)
        caso = os.path.basename(os.path.dirname(f))
        for n, g in d.groupby("nivel"):
            g = g[g.FS > 0]
            if len(g):
                i = g.FS.idxmin()
                linhas.append((caso, n, int(g.equacoes.iloc[0]), g.FS.min(), g.t_h[i]))
    with open(os.path.join(TAB, "fermi.tex"), "w") as f:
        f.write("\\begin{tabular}{lrrrr}\n\\toprule\ncaso & nível & equações & FS mínimo & instante (h)\\\\\n\\midrule\n")
        for c, n, e, fs, t in linhas:
            cc = c.replace('_', r'\_')
            f.write(f"{cc} & {n} & {e} & {virgula(fs, '%.4f')} & {t:g}\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    # o resumo: quanto o FS minimo muda de nivel a nivel nos quatro casos, a diferenca (i) - (iii) por nivel, a malha
    # grossa contra a base e a marcacao integral contra a uniao
    fsmin = {(c, n): (e, fs) for c, n, e, fs, t in linhas}
    casos = [("f10_I900", "$f_{10,-4}$ a 900~mm/h"), ("f50_I18", "$f_{50,-5}$ a 18~mm/h"),
             ("f50_I90", "$f_{50,-5}$ a 90~mm/h"), ("f100_I5.4", "$f_{100,-6}$ a 5,4~mm/h")]
    dniv, ddif, lin_d = {"iii": [], "i": []}, [], []
    for chave, nome in casos:
        difs = []
        for n in (0, 1, 2):
            for m in ("iii", "i"):
                if (f"{m}_{chave}", n) in fsmin and (f"{m}_{chave}", 0) in fsmin:
                    dniv[m].append(abs(fsmin[(f"{m}_{chave}", n)][1] - fsmin[(f"{m}_{chave}", 0)][1]))
            a, b = fsmin.get((f"i_{chave}", n)), fsmin.get((f"iii_{chave}", n))
            difs.append(a[1] - b[1] if a and b else None)
        ok = [d for d in difs if d is not None]
        if len(ok) > 1:
            ddif.append(max(ok) - min(ok))
        lin_d.append((nome, difs))
    with open(os.path.join(TAB, "fermi_dif.tex"), "w") as f:
        f.write("\\begin{tabular}{lrrr}\n\\toprule\ncaso & nível 0 & nível 1 & nível 2\\\\\n\\midrule\n")
        for nome, difs in lin_d:
            f.write(nome + " & " + " & ".join("--" if d is None else virgula(d, "%+.3f") for d in difs) + "\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    for m, nome in (("iii", "Tres"), ("i", "Um")):
        if dniv[m]:
            num["dNiv" + nome] = virgula(max(dniv[m]), "%.3f")
        g = [k for k in fsmin if k[0] == f"grossa_{m}_f50_I18"]
        b2 = fsmin.get((f"{m}_f50_I18", 2))
        if g and b2:
            k = max(g, key=lambda x: x[1])
            num["grossa" + nome], num["grossaEq" + nome] = virgula(fsmin[k][1], "%.4f"), f"{fsmin[k][0]:,}".replace(",", ".")
            num["baseDois" + nome], num["baseDoisEq" + nome] = virgula(b2[1], "%.4f"), f"{b2[0]:,}".replace(",", ".")
        it = fsmin.get((f"integral_{m}_f50_I18", 2))
        if it and b2:
            num["intEq" + nome], num["intDFS" + nome] = f"{it[0]:,}".replace(",", "."), virgula(abs(it[1] - b2[1]), "%.4f")
    if ddif:
        num["dDifMax"] = virgula(max(ddif), "%.3f")
    print("campanha:", {k: v for k, v in num.items() if k.startswith(("dNiv", "grossa", "baseDois", "intEq", "intDFS", "dDif"))})

with open(os.path.join(AQUI, "numeros.tex"), "w") as f:
    for k, v in num.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print("pilotos:", {p: (len(r) if r is not None else 0) for p, r in R.items()})
print("figuras:", sorted(os.listdir(FIGS)))
for p, r in R.items():
    print(p)
    print(r.to_string())
