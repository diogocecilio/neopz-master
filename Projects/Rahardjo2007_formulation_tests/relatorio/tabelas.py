# As tabelas do relatorio (LaTeX, em tabelas/), lidas dos resultados do projeto:
#   tab_taylor.tex e tab_colunas.tex: ../resultados/verificacao.log
#   tab_f50.tex: ../resultados/resumo.csv
#   tab_retencao.tex: ../retencao/curvas_livro.csv
#   tab_cdg.tex, tab_coluvio.tex: ../resultados_cdg/resumo.csv e ../resultados_coluvio/resumo.csv (so com o completo
#     ate 48 h)
#   tab_graos.tex: o efeito dos graos no f50 contra Delta r, com o FS do nivel 0 e do final do SRM, e as previsoes
#     lineares (caulinita de 21 GPa e grao incompressivel do artigo) contra as rodadas
#   tab_custos.tex: o custo de cada hipotese nos tres solos, no nivel 0 (a mesma malha em todas as rodadas) e no final
# O FS por nivel vem da coluna niveis dos _fs.csv (6 casas decimais); o (i) do artigo, do CSV do fermi (FERMI_FS)
# Uso: python3 tabelas.py (chamado pelo gera.sh)
import csv, os, re

AQUI = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(AQUI)
OUT = os.path.join(AQUI, "tabelas")
os.makedirs(OUT, exist_ok=True)

VAR = {  # id: grao, chi, c_w, c_a (a tabela gVariantes do main.cpp)
    "completo": ("quartzo", "1", 1, 1), "sem_w": ("quartzo", "1", 0, 1), "sem_a": ("quartzo", "1", 1, 0),
    "sem_wa": ("quartzo", "1", 0, 0), "sw": ("quartzo", "S_w", 1, 1), "sw_sem_wa": ("quartzo", "S_w", 0, 0),
    "se": ("quartzo", "S_e", 1, 1), "arenito": ("arenito", "1", 1, 1), "organico": ("orgânico", "1", 1, 1),
    "caulinita": ("caulinita", "1", 1, 1),
    "caulinita_21GPa": ("caulinita", "1", 1, 1),  # Ks=2.1e7 na linha de comando (o K_s das Gulf clays)
    "artigo": ("incompressível", "1", 0, 1)}
GRUPO = ("sw", "arenito", "artigo")  # as variantes que abrem um grupo nas tabelas (um espaco antes)


def tt(s):
    return "\\texttt{" + s.replace("_", "\\_") + "}"


def dec(x, nd=5):
    """numero com virgula decimal"""
    return f"{float(x):.{nd}f}".replace(".", "{,}")


def cien(x, nd=1):
    """notacao cientifica: 7{,}1\\cdot10^{-6}; 0 vira 0"""
    if x in ("", None):
        return "--"
    x = float(x)
    if x == 0.:
        return "$0$"
    m, e = f"{x:.{nd}e}".split("e")
    e = int(e)
    if -2 <= e <= 1:
        return "$" + f"{x:.{max(nd + 1 - e, 0)}f}".replace(".", "{,}") + "$"
    return f"${m.replace('.', '{,}')}\\cdot10^{{{e}}}$"


def escreve(nome, linhas):
    with open(os.path.join(OUT, nome), "w") as f:
        f.write("\n".join(linhas) + "\n")
    print(os.path.join(OUT, nome))


FERMI_FS = os.path.expanduser("~/projects/runs/rahardjo2007/fermi_i/f50_I18/rah_i_f50_18_fs.csv")
SOLOS = (("f50", "resultados"), ("CDG", "resultados_cdg"), ("colúvio", "resultados_coluvio"))


def niveis(pasta, v):
    """o FS de cada nivel do SRM de 6 em 6 h, {t: [nivel 0, ..., final]}; o (i) do artigo so existe no f50 (fermi)"""
    if v == "artigo":
        arq = FERMI_FS if pasta == "resultados" else ""
    else:
        arq = os.path.join(PROJ, pasta, f"rft_{v}_fs.csv")
    if not os.path.exists(arq):
        return None
    out = {}
    for r in csv.DictReader(open(arq)):
        t = float(r["t_h"])
        if t % 6 == 0 and r.get("niveis"):
            out[t] = [float(x) for x in r["niveis"].split(";")]
    return out or None


def dif_niveis(pasta, a, b="completo"):
    """(max_t |FS_a - FS_b| no nivel 0, idem no nivel final); None se faltar uma das rodadas"""
    A, B = niveis(pasta, a), niveis(pasta, b)
    if A is None or B is None:
        return None
    ts = [t for t in A if t in B]
    if not ts:
        return None
    return max(abs(A[t][0] - B[t][0]) for t in ts), max(abs(A[t][-1] - B[t][-1]) for t in ts)


def verificacao():
    arq = os.path.join(PROJ, "resultados", "verificacao.log")
    if not os.path.exists(arq):
        return
    tay, col = [], []
    for l in open(arq):
        m = re.match(r"\s+(-?[\d.e+-]+)\s+(-?[\d.e+-]+)\s+([\d.]+)\s+([\d.]+)\s+(ok|FALHOU)\s*$", l)
        if m:
            tay.append(m.groups())
        m = re.match(r"\s+(agua|ar)\s+([\d.]+)\s+([\d.e+-]+)\s+([\d.e+-]+)\s+([\d.]+)\s+([\d.e+-]+)\s+(ok|FALHOU.*)$", l)
        if m:
            col.append(m.groups())
    L = ["\\begin{tabular}{rrrrl}", "\\toprule", "$c_w$ & $c_a$ & ordem mínima & mediana & \\\\", "\\midrule"]
    for cw, ca, omin, omed, ok in tay:
        L.append(f"${cw}$ & ${ca}$ & {dec(omin, 4)} & {dec(omed, 4)} & {ok} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    escreve("tab_taylor.tex", L)
    L = ["\\begin{tabular}{llrrrr}", "\\toprule",
         "fase & $c$ & erro $h=0{,}2$ m & erro $h=0{,}1$ m & razão & erro nos nós, $h=0{,}1$ m \\\\",
         "& & \\multicolumn{2}{c}{(média de cada vertical, kPa)} & & (kPa) \\\\", "\\midrule"]
    for fase, c, e1, e2, raz, en, ok in col:
        exata = float(raz) < 1.5  # o erro nao cai com h: fica na tolerancia do Newton
        L.append(f"{'água' if fase == 'agua' else 'ar'} & ${c}$ & {cien(e1)} & {cien(e2)} & "
                 f"{'exata' if exata else dec(raz, 2)} & {cien(en)} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    escreve("tab_colunas.tex", L)


def tabela_resumo(arq, nome, com_artigo):
    if not os.path.exists(arq):
        return False
    rows = {r["id"]: r for r in csv.DictReader(open(arq))}
    if "completo" not in rows or not rows["completo"].get("FS_48h"):
        return False
    L = ["\\begin{tabular}{lllcc rrr rrr}", "\\toprule",
         "variante & grão & $\\chi$ & $c_w$ & $c_a$ & \\multicolumn{3}{c}{FS} & max$|\\Delta\\mathrm{FS}|$ (t) & "
         "max$|\\Delta p_w|$ & max$|\\Delta p_a|$ \\\\",
         "& & & & & 0 h & 24 h & 48 h & & (kPa) & (kPa) \\\\", "\\midrule"]
    ordem = list(VAR) if com_artigo else [v for v in VAR if v != "artigo"]
    for v in ordem:
        r = rows.get(v)
        if r is None or not r.get("FS_48h"):
            continue
        g, chi, cw, ca = VAR[v]
        if v in GRUPO:
            L.append("\\addlinespace")
        nomev = "(i) do artigo" if v == "artigo" else tt(v)
        dfs = "--" if v == "completo" else f"{cien(r['dFS_max'])} ({r['t_dFS_max']} h)"
        L.append(f"{nomev} & {g} & ${chi}$ & {cw} & {ca} & {dec(r['FS_0h'])} & {dec(r['FS_24h'])} & "
                 f"{dec(r['FS_48h'])} & {dfs} & {cien(r['dpw_max_kPa'])} & {cien(r['dpa_max_kPa'])} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    escreve(nome, L)
    return True


def retencao():
    arq = os.path.join(PROJ, "retencao", "curvas_livro.csv")
    if not os.path.exists(arq):
        return
    nomes = {"cdg": "granito decomposto (CDG), HK", "coluvio": "colúvio, HK", "turfa": "turfa (orgânico)",
             "argila_marinha": "argila marinha", "loess": "silte de loess"}
    fontes = {"cdg": "Fig.~11.83", "coluvio": "Fig.~11.83", "turfa": "Fig.~3.7", "argila_marinha": "Fig.~3.7",
              "loess": "Fig.~3.7"}
    L = ["\\begin{tabular}{lr rrrr rr r}", "\\toprule",
         "solo & $\\theta_s$ & \\multicolumn{4}{c}{Fredlund--Xing} & \\multicolumn{2}{c}{van Genuchten} & "
         "$S_w$ \\\\",
         "& & $a$ (kPa) & $n$ & $m$ & erro & $\\alpha$ (1/kPa) & $n$ & 75 kPa \\\\", "\\midrule"]
    for r in csv.DictReader(open(arq)):
        k = r["id"]
        fx = (f"{dec(r['fx_a_kPa'], 2)} & {dec(r['fx_n'], 2)} & {dec(r['fx_m'], 3)} & {dec(r['fx_erro_max_theta'], 3)}"
              if k != "turfa" else "\\multicolumn{4}{c}{ajuste instável}")
        L.append(f"{nomes.get(k, k)} ({fontes.get(k, '')}) & {dec(r['theta_s'], 3)} & {fx} & "
                 f"{dec(r['vg_alpha_1kPa'], 3)} & {dec(r['vg_n'], 2)} & {dec(r['S_75kPa'], 2)} \\\\")
    L += ["\\midrule"]
    for a, s in ((10, "0{,}43"), (50, "0{,}70"), (100, "0{,}80")):
        L.append(f"f{a} do artigo & 0{{,}}450 & {a} & 1 & 1 & -- & -- & -- & {s} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    escreve("tab_retencao.tex", L)


def graos():
    """o efeito do grao no f50 contra Delta r = r - r_quartzo, e a previsao linear das pressoes (com o coeficiente medio
    das tres rodadas dos graos) para a caulinita de 21 GPa e para o grao incompressivel do artigo, contra as rodadas. O
    FS: o maior |Delta FS| no nivel 0 do SRM (a mesma malha em todas as rodadas) e no final (malha adaptada, sujeita aos
    saltos da marcacao); as pressoes vem do transiente"""
    arq = os.path.join(PROJ, "resultados", "resumo.csv")
    if not os.path.exists(arq):
        return
    rows = {r["id"]: r for r in csv.DictReader(open(arq))}
    K = 2.e4 / (3. * (1. - 2. * 0.3))
    rq = K / 3.7e7
    L = ["\\begin{tabular}{lrr rr rr rr}", "\\toprule",
         "grão & $r=K/K_s$ & $\\Delta r$ & \\multicolumn{2}{c}{max$|\\Delta\\mathrm{FS}|$} & "
         "\\multicolumn{2}{c}{max$|\\Delta p_w|$ (kPa)} & \\multicolumn{2}{c}{max$|\\Delta p_a|$ (kPa)} \\\\",
         "& & & nível 0 & final & & $/|\\Delta r|$ & & $/|\\Delta r|$ \\\\", "\\midrule"]
    coef = []
    for g, Ks in (("arenito", 8.), ("organico", 2.9), ("caulinita", 1.5)):
        r, d = rows.get(g), dif_niveis("resultados", g)
        if r is None or not r.get("dpw_max_kPa") or d is None:
            return
        dr = K / (Ks * 1e6) - rq
        p = [float(r[k]) for k in ("dpw_max_kPa", "dpa_max_kPa")]
        coef.append([x / dr for x in p])
        L.append(f"{VAR[g][0]}{' (1,5~GPa)' if g == 'caulinita' else ''} & {cien(K / (Ks * 1e6))} & {cien(dr)} & "
                 f"{cien(d[0])} & {cien(d[1])} & "
                 f"{cien(p[0])} & {dec(p[0] / dr, 1)} & {cien(p[1])} & {dec(p[1] / dr, 1)} \\\\")
    c = [sum(x[i] for x in coef) / len(coef) for i in range(2)]
    for v, Ks, nome in (("caulinita_21GPa", 21., "caulinita (21~GPa)"), ("artigo", 0., "incompressível")):
        a, d = rows.get(v), dif_niveis("resultados", v)
        if a is None or not a.get("dpw_max_kPa") or d is None:
            continue
        r = K / (Ks * 1e6) if Ks else 0.
        dr = r - rq
        p = [float(a[k]) for k in ("dpw_max_kPa", "dpa_max_kPa")]
        L += ["\\midrule",
              f"{nome}, previsto & {cien(r)} & {cien(dr)} & -- & -- & {cien(c[0] * abs(dr))} & & "
              f"{cien(c[1] * abs(dr))} & \\\\",
              f"\\phantom{{{nome},}} medido & & & {cien(d[0])} & {cien(d[1])} & {cien(p[0])} & "
              f"{dec(p[0] / abs(dr), 1)} & {cien(p[1])} & {dec(p[1] / abs(dr), 1)} \\\\"]
    L += ["\\bottomrule", "\\end{tabular}"]
    escreve("tab_graos.tex", L)


CUSTOS = [  # (variante, referencia, rotulo)
    ("sem_w", "completo", "\\texttt{sem\\_w} (termo da água)"),
    ("sem_a", "completo", "\\texttt{sem\\_a} (termo do ar)"),
    ("sem_wa", "completo", "\\texttt{sem\\_wa} (os dois)"),
    ("sw", "completo", "\\texttt{sw} ($\\chi=S_w$; o \\texttt{se} é igual)"),
    ("sw_sem_wa", "sw", "\\texttt{sw\\_sem\\_wa} contra o \\texttt{sw}"),
    ("arenito", "completo", "\\texttt{arenito}"),
    ("organico", "completo", "\\texttt{organico}"),
    ("caulinita", "completo", "\\texttt{caulinita} ($K_s=1{,}5$~GPa)"),
    ("caulinita_21GPa", "completo", "\\texttt{caulinita\\_21GPa} ($K_s=21$~GPa)"),
    ("artigo", "completo", "(i) do artigo"),
]


def custos():
    """o custo de cada hipotese nos tres solos: max_t |FS_a - FS_b| de 0 a 48 h, no nivel 0 e no final do SRM"""
    res = {}
    for nome, pasta in SOLOS:
        arq = os.path.join(PROJ, pasta, "resumo.csv")
        if not os.path.exists(arq):
            return
        res[nome] = {r["id"]: r for r in csv.DictReader(open(arq))}
        if not res[nome].get("completo", {}).get("FS_48h"):
            return
    L = ["\\begin{tabular}{l rr rr rr}", "\\toprule",
         "& " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{n}}}" for n, _ in SOLOS) + " \\\\",
         "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
         "variante (contra o \\texttt{completo}) & " + " & ".join(["nível 0 & final"] * len(SOLOS)) + " \\\\",
         "\\midrule"]
    for a, b, rot in CUSTOS:
        cel = []
        for _, pasta in SOLOS:
            d = dif_niveis(pasta, a, b)
            cel += ["--", "--"] if d is None else [cien(d[0]), cien(d[1])]
        if all(x == "--" for x in cel):
            continue
        if a in GRUPO:
            L.append("\\addlinespace")
        L.append(f"{rot} & " + " & ".join(cel) + " \\\\")
    L.append("\\midrule")
    L.append("FS mínimo do \\texttt{completo} (em 24~h) & " +
             " & ".join(f"\\multicolumn{{2}}{{c}}{{{dec(res[n]['completo']['FS_min'], 3)}}}" for n, _ in SOLOS) +
             " \\\\")
    L.append("$p_a$ máximo do \\texttt{completo} (kPa) & " +
             " & ".join(f"\\multicolumn{{2}}{{c}}{{{dec(res[n]['completo']['pa_max_kPa'], 1)}}}" for n, _ in SOLOS) +
             " \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    escreve("tab_custos.tex", L)


if __name__ == "__main__":
    verificacao()
    tabela_resumo(os.path.join(PROJ, "resultados", "resumo.csv"), "tab_f50.tex", True)
    for so in ("cdg", "coluvio"):
        if not tabela_resumo(os.path.join(PROJ, f"resultados_{so}", "resumo.csv"), f"tab_{so}.tex", False):
            p = os.path.join(OUT, f"tab_{so}.tex")
            if os.path.exists(p):
                os.remove(p)
    retencao()
    graos()
    custos()
