# As figuras e a tabela do Rahardjo2007_formulation_tests, no estilo das do artigo: o desenho, a curva de retencao, o
# Phi1 e o modelo (i) do artigo rodado no fermi (em cinza, como referencia) vem do linhas_comum.py dos scripts do artigo
# (Dropbox/UnsaturatedSoil/paper/scripts; outra pasta com PAPER_SCRIPTS=).
# Grupos, cada um com o completo (preto, cheio) e tres variantes (as cores 1-3 da paleta categorica do dataviz,
# validadas em todos os pares, inclusive para daltonismo, e tracejados diferentes):
#   termos: sem_w, sem_a, sem_wa (os termos do gradiente da massa especifica, q_w . grad p_w / K_w e q_a . grad p_a / p_abs)
#   chi:    sw, sw_sem_wa, se (o chi de Bishop)
#   graos:  arenito, organico, caulinita (o K_s do grao)
# e a caulinita_21GPa (a caulinita com o K_s das Gulf clays, 21 GPa: Ks=2.1e7 rotulo=21GPa na linha de comando, fora do
# roda_todos.sh), so na figura das diferencas (na cor da caulinita, com traco cheio) e no resumo.csv
# Figuras (em <pasta>/figs, pdf e png):
#   linhas_<grupo>: FS(t) (de 6 em 6 h) e os perfis em 24 h em LC1 e LC2 (p_w, p_a, p_a - p_w, S_w, Phi1); a linhas_f50
#   pontos_<grupo>: FS(t) e as historias (de hora em hora) em P1 e P2, a 5 m de profundidade; a pontos_f50
#   linhas_tempo_completo: os perfis do completo de 6 em 6 h; a linhas_tempo_f50
#   diferencas: |FS - FS_completo|, max|p_w - p_w do completo| e max|p_a - p_a do completo| (so com ar livre nos dois)
#     nas duas verticais, no tempo, em escala log, uma linha de paineis por grupo; no FS, as linhas de 0,002 e 0,01
# Tabela: <pasta>/resumo.csv (e um resumo impresso)
# Uso: python3 figuras.py [pasta = resultados] [solo=f50|cdg|coluvio]
#   solo: a retencao da coluna S_w e do criterio do ar livre, o c' e o phi' do Phi1 e o titulo (os mesmos do main.cpp,
#   gSolos); a referencia do fermi (o (i) do artigo, em cinza) so existe no f50
import csv, os, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.environ.get("PAPER_SCRIPTS", os.path.expanduser("~/Dropbox/UnsaturatedSoil/paper/scripts")))
import linhas_comum as lc
from linhas_comum import (LCS, PONTOS, COLUNAS, INK, INK2, NOMES, perfil, perfil_mc, historia,
                          historia_mc, no_ponto, valores, desenha, grade, eixo, painel_fs, rotulos_perfis, nota_phi1)

ARGS = [a for a in sys.argv[1:] if "=" not in a]
OPC = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
PASTA = ARGS[0] if ARGS else "resultados"
FIGS = os.path.join(PASTA, "figs")
# os solos (gSolos do main.cpp): Fredlund-Xing (a, n, m), c' (kPa), phi' (graus), k_s (mm/h), nome; a chuva e 0,5 k_s
SOLOS = {
    "f50": dict(fx=(50., 1., 1.), c=10., phi=26., ks=36., nome=NOMES["f50"], ref=True),
    "cdg": dict(fx=(4.77, 6.32, 0.276), c=10., phi=38., ks=25.2, ref=False,
                nome="Hong Kong decomposed granite (CDG)"),
    "coluvio": dict(fx=(8.98, 1.00, 0.723), c=10., phi=35., ks=108., ref=False, nome="Hong Kong colluvium"),
}
SOLO = OPC.get("solo", "f50")
CFG = SOLOS[SOLO]
S = "f50"  # o nome que o linhas_comum usa (so para o fermi, a referencia do f50)
I = float(OPC.get("I", 0.5 * CFG["ks"]))
C_SOLO, PHI_SOLO = CFG["c"], np.radians(CFG["phi"])  # o Phi1 com o c' e o phi' do solo


def sw_solo(s, pc):
    """S_w de Fredlund-Xing com C = 1 do solo (no lugar do linhas_comum.sw, que e o dos solos do artigo)"""
    a, n, m = CFG["fx"]
    pc = np.asarray(pc, float)
    return np.where(pc > 0., np.log(np.e + (np.maximum(pc, 0.) / a) ** n) ** (-m), 1.)


lc.sw = sw_solo  # o valores() e o saturado() do linhas_comum passam a usar a retencao do solo
T_PERFIL = 24.
TEMPOS = list(range(0, 49, 6))  # os instantes do FS

# os graos (gGraos do main.cpp; K_s em kPa, 0: incompressivel) e as variantes (gVariantes): grao, chi, c_w, c_a, rotulo
GRAOS = {"quartzo": 3.7e7, "arenito": 8.0e6, "organico": 2.9e6, "caulinita": 1.5e6, "incompressivel": 0.}
VARIANTES = {
    "completo": ("quartzo", "1", 1, 1, "full model: quartz grains, $\\chi$ = 1, both terms"),
    "sem_w": ("quartzo", "1", 0, 1, "without $\\mathbf{q}_w\\cdot\\nabla p_w/K_w$"),
    "sem_a": ("quartzo", "1", 1, 0, "without $\\mathbf{q}_a\\cdot\\nabla p_a/p_{abs}$"),
    "sem_wa": ("quartzo", "1", 0, 0, "without both terms"),
    "sw": ("quartzo", "sw", 1, 1, "$\\chi = S_w$"),
    "sw_sem_wa": ("quartzo", "sw", 0, 0, "$\\chi = S_w$, without both terms"),
    "se": ("quartzo", "se", 1, 1, "$\\chi = S_e$"),
    "arenito": ("arenito", "1", 1, 1, "sandstone grains ($K_s$ = 8 GPa)"),
    "organico": ("organico", "1", 1, 1, "organic matter (kerogen, $K_s$ = 2.9 GPa)"),
    "caulinita": ("caulinita", "1", 1, 1, "kaolinite grains ($K_s$ = 1.5 GPa)"),
    "caulinita_21GPa": ("caulinita", "1", 1, 1, "kaolinite grains ($K_s$ = 21 GPa)"),
}
KS_VARIANTE = {"caulinita_21GPa": 2.1e7}  # o Ks= da linha de comando, no lugar do K_s do grao (kPa)
ARTIGO = ("incompressivel", "1", 0, 1, "article's model (i), fermi: incompressible grains, $\\chi$ = 1, no $q_w$ term")
GRUPOS = (("termos", "density-gradient terms", ("sem_w", "sem_a", "sem_wa")),
          ("chi", "Bishop's $\\chi$", ("sw", "sw_sem_wa", "se")),
          ("graos", "grain compressibility", ("arenito", "organico", "caulinita")))
CORES = ("#257de0", "#f47230", "#00b894")  # azul, laranja, agua: a paleta do dataviz, slots 1-3
TRACOS = ((0, (6., 2.)), (0, (5., 1.5, 1.2, 1.5)), (0, (1.6, 1.4)))
CINZA = "#a3a39e"
# as series a mais na figura das diferencas, por grupo: a caulinita de 21 GPa na cor da de 1,5 GPa (o mesmo mineral; uma 4.a
# cor da paleta, o amarelo, fica perto demais do laranja), com traco cheio
EXTRA_DIF = {"graos": (("caulinita_21GPa", CORES[2], "-", 1.0),)}
# na figura das diferencas, a legenda de cada linha de paineis fica embaixo dela, numa linha so (dentro do painel, a dos
# graos, com quatro entradas, cobria as curvas); para caber, os rotulos dos graos sao curtos
ROTULO_DIF = {"arenito": "sandstone ($K_s$ = 8 GPa)", "organico": "kerogen ($K_s$ = 2.9 GPa)",
              "caulinita": "kaolinite ($K_s$ = 1.5 GPa)", "caulinita_21GPa": "kaolinite ($K_s$ = 21 GPa)"}
PISO = 1.e-6  # o piso da escala log das diferencas (0 aparece nele)


# ---- leitura (tolera a ultima linha incompleta de uma rodada em andamento)
def tabela(arq):
    if not os.path.exists(arq) or os.path.getsize(arq) == 0:
        return None
    with open(arq) as f:
        ls = f.read().splitlines()
    cab = ls[0].split(",")
    rows = [r for r in (l.split(",") for l in ls[1:]) if len(r) == len(cab) and all(r)]
    return [dict(zip(cab, r)) for r in rows] if rows else None


def numeros(d, cols):
    return np.array([[float(r[c]) for c in cols] for r in d])


def phi1(d):
    """[t, x, y, Phi1] das tensoes efetivas (o linhas_comum.tensoes): Phi1 = (s1 - s3) + (s1 + s3) sin phi' - 2 c' cos phi'"""
    t, x, y, sxx, syy, szz, sxy = numeros(d, ("t_h", "x", "y", "sxx", "syy", "szz", "sxy")).T
    cen, raio = 0.5 * (sxx + syy), np.hypot(0.5 * (sxx - syy), sxy)
    p = np.sort(np.c_[cen + raio, cen - raio, szz], axis=1)
    f = (p[:, 2] - p[:, 0]) + (p[:, 2] + p[:, 0]) * np.sin(PHI_SOLO) - 2. * C_SOLO * np.cos(PHI_SOLO)
    return np.c_[t, x, y, f]


_cache = {}


def dados(id_):
    """o que ha de uma rodada: fs (linhas do _fs.csv), t e FS, L = [t, x, y, p_w, p_a] e Tn = [t, x, y, Phi1]"""
    if id_ in _cache:
        return _cache[id_]
    if id_ == "artigo":
        if not CFG["ref"]:
            _cache[id_] = None
            return None
        v = lc.fs(S, I, "i")
        r = None if v is None else {"t": v[0], "FS": v[1], "L": lc.linhas(S, I, "i"), "Tn": lc.tensoes(S, I, "i"),
                                    "fs": tabela(os.path.join(lc.R, "fermi_i", f"{S}_I{I:g}", f"rah_i_{S}_{I:g}_fs.csv"))}
    else:
        pre = os.path.join(PASTA, f"rft_{id_}")
        f = tabela(pre + "_fs.csv")
        if f is None:
            r = None
        else:
            tf = numeros(f, ("t_h", "FS"))
            ok = tf[:, 1] > 0
            L, T = tabela(pre + "_linhas.csv"), tabela(pre + "_tensoes.csv")
            r = {"t": tf[ok, 0], "FS": tf[ok, 1], "fs": f,
                 "L": None if L is None else numeros(L, ("t_h", "x", "y", "pw", "pa")),
                 "Tn": None if T is None else phi1(T)}
    _cache[id_] = r
    return r


def series(ids):
    """(id, cor, traco, espessura) na ordem de desenho: o artigo embaixo, o completo e as variantes por cima"""
    return ([("artigo", CINZA, "-", 2.4)] * CFG["ref"] + [("completo", INK, "-", 1.3)] +
            [(v, CORES[k], TRACOS[k], 1.25) for k, v in enumerate(ids)])


def rotulo(id_):
    return ARTIGO[4] if id_ == "artigo" else VARIANTES[id_][4]


def legenda(fig, ser, ncol=2, extra=True):
    hs = [plt.Line2D([], [], color=c, ls=ls, lw=lw, label=rotulo(v)) for v, c, ls, lw in ser]
    if extra:
        hs.append(plt.Line2D([], [], color=INK, lw=1.0, alpha=0.3, label="saturated ($S_a < 0.1\\%$): no air"))
    fig.legend(handles=hs, loc="lower center", ncol=ncol, fontsize=7, frameon=False, bbox_to_anchor=(0.5, 0.022))


def fs_curva(ax, d, id_, c, ls, lw):
    """o FS: o do artigo de hora em hora; o das rodadas de 6 em 6 h, com marcadores"""
    ax.plot(d["t"], d["FS"], color=c, ls=ls, lw=lw, zorder=2 if id_ == "artigo" else 3,
            marker=None if id_ == "artigo" else "o", ms=3.2, mfc="white" if id_ != "completo" else c, mew=0.9)


def salva(fig, nome):
    os.makedirs(FIGS, exist_ok=True)
    arq = os.path.join(FIGS, nome + ".pdf")
    fig.savefig(arq)
    fig.savefig(arq.replace(".pdf", ".png"), dpi=110)
    plt.close(fig)
    print(arq)


TITULO = f"{CFG['nome']}, $I_r$ = {I:g} mm/h ({I / CFG['ks']:g} $k_s$) for 24 h"


# ---- figuras
def figura_linhas(g, titulo, ids):
    fig, a1, ax = grade(plt, "perfil")
    ser = series(ids)
    for v, c, ls, lw in ser:
        d = dados(v)
        if d is None:
            continue
        fs_curva(a1, d, v, c, ls, lw)
        for k, (x0, _) in enumerate(LCS):
            p = None if d["L"] is None else perfil(d["L"], x0, T_PERFIL)
            if p is not None:
                z, pw, pa = p
                val = valores(S, pw, pa)
                for j, (col, _) in enumerate(COLUNAS):
                    desenha(ax[k][j], col, val[col], z, S, val, "i", c, ls, lw)
            q = None if d["Tn"] is None else perfil_mc(d["Tn"], x0, T_PERFIL)
            if q is not None:
                ax[k][4].plot(q[1], q[0], color=c, ls=ls, lw=lw)
    painel_fs(a1, f"{TITULO}: {titulo}; profiles at $t$ = {T_PERFIL:g} h")
    rotulos_perfis(ax)
    legenda(fig, ser)
    nota_phi1(fig)
    fig.tight_layout(rect=(0, 0.085, 1, 1), h_pad=0.8, w_pad=0.6)
    salva(fig, f"linhas_{g}")


def figura_pontos(g, titulo, ids):
    fig, a1, ax = grade(plt, "ponto")
    ser = series(ids)
    rot = {}
    for v, c, ls, lw in ser:
        d = dados(v)
        if d is None:
            continue
        fs_curva(a1, d, v, c, ls, lw)
        if d["L"] is None:
            continue
        for k, (nome, x0, prof) in enumerate(PONTOS):
            yn, pr = no_ponto(d["L"], x0, prof)
            rot[k] = f"{nome}: $x$ = {x0:g} m, depth {pr:.2f} m"
            t, pw, pa = historia(d["L"], x0, yn)
            val = valores(S, pw, pa)
            for j, (col, _) in enumerate(COLUNAS):
                desenha(ax[k][j], col, t, val[col], S, val, "i", c, ls, lw)
            if d["Tn"] is not None:
                tm, f = historia_mc(d["Tn"], x0, yn)
                ax[k][4].plot(tm, f, color=c, ls=ls, lw=lw)
    painel_fs(a1, f"{TITULO}: {titulo}")
    for k in range(2):
        for j, (col, r) in enumerate(COLUNAS):
            a = ax[k][j]
            eixo(a)
            a.axvline(24, color=INK2, lw=0.8, ls=(0, (4, 3)))
            if col != "sw":
                a.axhline(0., color=INK2, lw=0.6)
            a.set_xlim(0, 48.5), a.set_xticks(range(0, 49, 12))
            a.set_title(r, fontsize=8, color=INK)
            if k == 1:
                a.set_xlabel("t (h)", fontsize=8, color=INK)
        ax[k][0].text(-0.42, 0.5, rot.get(k, PONTOS[k][0]), transform=ax[k][0].transAxes, rotation=90, ha="center",
                      va="center", fontsize=8, color=INK)
    legenda(fig, ser)
    nota_phi1(fig)
    fig.tight_layout(rect=(0.02, 0.085, 1, 1), h_pad=0.8, w_pad=0.6)
    salva(fig, f"pontos_{g}")


def figura_tempo(id_="completo"):
    d = dados(id_)
    if d is None or d["L"] is None:
        return
    cores = dict(zip(TEMPOS, plt.cm.plasma(np.linspace(0., 0.9, len(TEMPOS)))))
    fig, a1, ax = grade(plt, "perfil")
    a1.plot(d["t"], d["FS"], color=INK, lw=1.3, zorder=2)
    for t in TEMPOS:
        j = np.flatnonzero(np.abs(d["t"] - t) < 1e-6)
        if len(j):
            a1.plot(d["t"][j], d["FS"][j], "o", ms=4.2, color=cores[t], mew=1.0, zorder=3)
        for k, (x0, _) in enumerate(LCS):
            p = perfil(d["L"], x0, t)
            if p is not None:
                z, pw, pa = p
                val = valores(S, pw, pa)
                for jj, (col, _) in enumerate(COLUNAS):
                    desenha(ax[k][jj], col, val[col], z, S, val, "i", cores[t], "-", 1.3)
            q = None if d["Tn"] is None else perfil_mc(d["Tn"], x0, t)
            if q is not None:
                ax[k][4].plot(q[1], q[0], color=cores[t], lw=1.3)
    painel_fs(a1, f"{TITULO}: {rotulo(id_)}")
    rotulos_perfis(ax)
    hs = [plt.Line2D([], [], color=cores[t], lw=1.8, label=f"{t} h") for t in TEMPOS]
    hs.append(plt.Line2D([], [], color=INK, lw=1.0, alpha=0.3, label="saturated ($S_a < 0.1\\%$): no air"))
    fig.legend(handles=hs, loc="lower center", ncol=5, fontsize=7, frameon=False, bbox_to_anchor=(0.5, 0.018))
    nota_phi1(fig)
    fig.tight_layout(rect=(0, 0.085, 1, 1), h_pad=0.8, w_pad=0.6)
    salva(fig, f"linhas_tempo_{id_}")


# ---- as diferencas para o completo
def dif_fs(v, ref="completo"):
    """t e |FS_v - FS_ref| nos instantes do FS das duas"""
    a, b = dados(v), dados(ref)
    if a is None or b is None:
        return None
    t = [x for x in TEMPOS if np.any(np.abs(a["t"] - x) < 1e-6) and np.any(np.abs(b["t"] - x) < 1e-6)]
    f = lambda d, x: d["FS"][np.argmin(np.abs(d["t"] - x))]
    return np.array(t, float), np.array([abs(f(a, x) - f(b, x)) for x in t])


def dif_p(v, ref="completo"):
    """t (h), max|dp_w| e max|dp_a| (so nos nos com ar livre, S_a >= 0,1 %, nas duas) em LC1 e LC2, a cada instante comum"""
    a, b = dados(v), dados(ref)
    if a is None or b is None or a["L"] is None or b["L"] is None:
        return None
    ts, dw, da = [], [], []
    for t in np.intersect1d(np.unique(a["L"][:, 0]), np.unique(b["L"][:, 0])):
        A, B = a["L"][a["L"][:, 0] == t], b["L"][b["L"][:, 0] == t]
        A, B = A[np.lexsort((A[:, 2], A[:, 1]))], B[np.lexsort((B[:, 2], B[:, 1]))]
        if len(A) != len(B) or np.abs(A[:, 1:3] - B[:, 1:3]).max() > 1e-3:
            continue
        livre = ~lc.saturado(S, A[:, 4] - A[:, 3]) & ~lc.saturado(S, B[:, 4] - B[:, 3])
        ts.append(t), dw.append(np.abs(A[:, 3] - B[:, 3]).max())
        da.append(np.abs(A[livre, 4] - B[livre, 4]).max() if livre.any() else 0.)
    return np.array(ts), np.array(dw), np.array(da)


def figura_diferencas():
    """as variantes de cada grupo (e as do EXTRA_DIF) contra o completo (uma linha de paineis por grupo; escala comum em
    cada coluna). O (i) do artigo fica so na nota: os CSV do fermi tem 6 algarismos, e a diferenca dele para o completo e
    desse tamanho"""
    fig, ax = plt.subplots(3, 3, figsize=(8.4, 7.6), sharex=True, sharey="col")
    titulos = ("$|FS - FS_{full}|$", "max $|\\Delta p_w|$ on LC1, LC2 (kPa)",
               "max $|\\Delta p_a|$ on LC1, LC2, free air (kPa)")
    legendas = []
    for r, (g, titulo, ids) in enumerate(GRUPOS):
        ser = [x for x in series(ids) if x[0] not in ("artigo", "completo")] + list(EXTRA_DIF.get(g, ()))
        for v, c, ls, lw in ser:
            q = dif_fs(v)
            if q is not None and len(q[0]):
                ax[r][0].plot(q[0], np.maximum(q[1], PISO), color=c, ls=ls, lw=lw, marker="o", ms=3, mfc="white",
                              mew=0.9)
            q = dif_p(v)
            if q is not None and len(q[0]):
                ax[r][1].plot(q[0], np.maximum(q[1], PISO), color=c, ls=ls, lw=lw)
                ax[r][2].plot(q[0], np.maximum(q[2], PISO), color=c, ls=ls, lw=lw)
        for j in range(3):
            a = ax[r][j]
            eixo(a)
            a.set_yscale("log")
            a.axvline(24, color=INK2, lw=0.8, ls=(0, (4, 3)))
            a.set_xlim(0, 48.5), a.set_xticks(range(0, 49, 12))
            if r == 0:
                a.set_title(titulos[j], fontsize=8, color=INK)
            if r == 2:
                a.set_xlabel("t (h)", fontsize=8, color=INK)
        for y in (0.002, 0.01):
            ax[r][0].axhline(y, color=INK2, lw=0.7, ls=(0, (2, 2)))
            ax[r][0].text(1., y * 1.15, f"{y:g}", ha="left", va="bottom", fontsize=6.5, color=INK2)
        ax[r][0].set_ylabel(titulo, fontsize=8, color=INK)
        legendas.append([plt.Line2D([], [], color=c, ls=ls, lw=lw, label=ROTULO_DIF.get(v, rotulo(v)))
                         for v, c, ls, lw in ser])
    ax[0][0].set_ylim(PISO * 0.7, 1.)
    for j in (1, 2):
        ax[0][j].set_ylim(bottom=PISO * 0.7)
    nota = f"differences to the full model, every 6 h (FS) and every hour (pressures); zero is drawn at {PISO:g}"
    q, p = dif_fs("artigo"), dif_p("artigo")
    if q is not None and p is not None and len(q[0]) and len(p[0]):
        nota += (f"\nthe article's model (i) (fermi, CSVs with 6 digits) differs from the full model by at most "
                 f"{q[1].max():.0e} in FS, {p[1].max():.0e} kPa in $p_w$ and {p[2].max():.0e} kPa in $p_a$")
    fig.text(0.5, 0.004, nota, ha="center", va="bottom", fontsize=6.5, color=INK2)
    fig.suptitle(f"{TITULO}: what each simplification changes", fontsize=8.5, x=0.02, ha="left", color=INK)
    fig.tight_layout(rect=(0, 0.075, 1, 0.98), h_pad=2.6, w_pad=0.8)
    # as legendas, fora do tight_layout: no vao embaixo de cada linha de paineis (na de baixo, sob o rotulo do t)
    fig.canvas.draw()
    rend, inv = fig.canvas.get_renderer(), fig.transFigure.inverted()
    for r, hs in enumerate(legendas):
        y = (ax[r][1].get_position().y0 if r < 2 else
             inv.transform((0., ax[r][1].xaxis.label.get_window_extent(rend).y0))[1]) - (0.012 if r < 2 else 0.004)
        fig.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, y), ncol=len(hs), fontsize=6.5, frameon=False,
                   handlelength=2.6, columnspacing=1.8, borderaxespad=0.)
    salva(fig, "diferencas")


# ---- a tabela
def resumo():
    cab = (["id", "grao", "Ks_GPa", "chi", "c_w", "c_a"] + [f"FS_{t}h" for t in TEMPOS] +
           ["FS_min", "t_FS_min", "dFS_max", "t_dFS_max", "dpw_max_kPa", "dpa_max_kPa", "pa_max_kPa", "infiltrado_24h",
            "infiltrado_48h", "ev_max", "s_total"])
    linhas = []
    for v in list(VARIANTES) + ["artigo"]:
        d = dados(v)
        if d is None:
            continue
        grao, chi, cw, ca, _ = ARTIGO if v == "artigo" else VARIANTES[v]
        fs6 = {t: d["FS"][np.argmin(np.abs(d["t"] - t))] for t in TEMPOS if np.any(np.abs(d["t"] - t) < 1e-6)}
        Ks = KS_VARIANTE.get(v, GRAOS[grao])
        row = {"id": v, "grao": grao, "Ks_GPa": f"{Ks * 1e-6:g}" if Ks else "inf", "chi": chi, "c_w": cw, "c_a": ca}
        for t in TEMPOS:
            row[f"FS_{t}h"] = f"{fs6[t]:.5f}" if t in fs6 else ""
        if fs6:
            tm = min(fs6, key=fs6.get)
            row["FS_min"], row["t_FS_min"] = f"{fs6[tm]:.5f}", tm
        q = dif_fs(v) if v != "completo" else None
        if q is not None and len(q[0]):
            k = int(np.argmax(q[1]))
            row["dFS_max"], row["t_dFS_max"] = f"{q[1][k]:.2e}", f"{q[0][k]:g}"
        q = dif_p(v) if v != "completo" else None
        if q is not None and len(q[0]):
            row["dpw_max_kPa"], row["dpa_max_kPa"] = f"{q[1].max():.2e}", f"{q[2].max():.2e}"
        f = {float(r["t_h"]): r for r in d["fs"]}
        sel = [f[t] for t in map(float, TEMPOS) if t in f]
        if sel:
            row["pa_max_kPa"] = f"{max(float(r['pa_max']) for r in sel):.4g}"
            if "ev_max" in sel[0]:
                row["ev_max"] = f"{max(float(r['ev_max']) for r in sel):.3e}"
            if v != "artigo":
                row["s_total"] = f"{float(sel[-1]['s_total']):.0f}"
        for t in (24., 48.):
            if t in f:
                row[f"infiltrado_{t:g}h"] = f"{float(f[t]['infiltrado_m3m']):.5g}"
        linhas.append(row)
    arq = os.path.join(PASTA, "resumo.csv")
    with open(arq, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cab)
        w.writeheader()
        for row in linhas:
            w.writerow(row)
    print(arq)
    print(f"{'id':10s} {'FS0':>8s} {'FS24':>8s} {'FS48':>8s} {'FSmin':>8s} {'max|dFS|':>9s} {'max|dpw|':>9s} "
          f"{'max|dpa|':>9s} {'pa_max':>7s} {'inf24':>7s}")
    for row in linhas:
        print(f"{row['id']:10s} {row.get('FS_0h', ''):>8s} {row.get('FS_24h', ''):>8s} {row.get('FS_48h', ''):>8s} "
              f"{row.get('FS_min', ''):>8s} {row.get('dFS_max', ''):>9s} {row.get('dpw_max_kPa', ''):>9s} "
              f"{row.get('dpa_max_kPa', ''):>9s} {row.get('pa_max_kPa', ''):>7s} {row.get('infiltrado_24h', ''):>7s}")


if __name__ == "__main__":
    faltam = [v for v in VARIANTES if dados(v) is None]
    if faltam:
        print("sem resultados:", ", ".join(faltam))
    for g, titulo, ids in GRUPOS:
        figura_linhas(g, titulo, ids)
        figura_pontos(g, titulo, ids)
    figura_tempo()
    figura_diferencas()
    resumo()
