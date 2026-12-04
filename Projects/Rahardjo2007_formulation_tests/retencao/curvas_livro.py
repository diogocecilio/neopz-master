# Curvas de retencao alternativas tiradas de Fredlund & Rahardjo (1993), Soil Mechanics for Unsaturated Soils,
# digitalizadas do PDF (pagina renderizada a 400 dpi, as curvas rastreadas pelos pixels escuros entre as linhas de grade;
# precisao de leitura ~0,005 em theta e ~5 % em psi), ajustadas a Fredlund-Xing sem a correcao C(psi) (a forma do
# driver: S = theta/theta_s = [ln(e + (psi/a)^n)]^-m) e a van Genuchten sem residuo (S = [1 + (alpha psi)^n]^-(1-1/n)),
# e comparadas com os solos f10, f50 e f100 do Rahardjo et al. (2007) (Fredlund-Xing com n = m = 1, theta_s = 0,45).
#   Fig. 11.83 (p. 341): solo residual de Hong Kong, exemplo do talude de 60 graus e 38 m (Ng 1988), com k_s
#     (Tab. 11.8), c', phi' e gamma (Tab. 11.9): granito completamente decomposto (CDG) e coluvio
#   Fig. 3.7 (p. 46): solos holandeses (Koorevaar et al. 1983): turfa jovem oligotrofica (organico), argila marinha e
#     silte de loess (as outras quatro, areias e francos, ficam de fora: entrada de ar de poucos kPa, como o CDG)
# Saidas: curvas_livro.csv (os parametros e o erro) e curvas_livro.pdf/png (os pontos, os ajustes e os solos do artigo)
# Uso: python3 curvas_livro.py
import csv, os
import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AQUI = os.path.dirname(os.path.abspath(__file__))

# psi (kPa), theta_w; psi = 0 vira 0,1 kPa (o inicio da escala log)
CURVAS = {
    "cdg": dict(
        nome="Hong Kong: completely decomposed granite (residual)", fig="Fig. 11.83", ks=7e-6, c=10., phi=38.,
        gama=19.6, ts=0.40,
        pts=[(0.1, 0.400), (3.0, 0.390), (3.1, 0.380), (3.9, 0.370), (5.2, 0.360), (5.9, 0.350), (6.1, 0.340),
             (6.5, 0.310), (8.0, 0.290), (8.5, 0.280), (8.9, 0.270), (9.5, 0.260), (10.4, 0.250), (12.8, 0.240),
             (15.0, 0.230), (16.9, 0.220), (21.4, 0.210), (30., 0.196), (40., 0.193), (60., 0.186), (70., 0.185),
             (80., 0.184), (90., 0.181), (120., 0.178), (140., 0.175), (160., 0.173), (200., 0.172), (220., 0.169),
             (240., 0.165), (265., 0.165)]),
    "coluvio": dict(
        nome="Hong Kong: colluvium", fig="Fig. 11.83", ks=3e-5, c=10., phi=35., gama=19.6, ts=0.41,
        pts=[(0.1, 0.410), (2., 0.385), (4., 0.360), (7., 0.345), (9.8, 0.340), (11.6, 0.330), (15.3, 0.310),
             (20., 0.291), (21.5, 0.290), (26.6, 0.280), (30., 0.268), (34.6, 0.260), (41., 0.250), (45.4, 0.240),
             (56., 0.230), (60., 0.224), (65., 0.220), (78.4, 0.210), (90., 0.207), (120., 0.195), (150., 0.190),
             (200., 0.180), (250., 0.172), (280., 0.165)]),
    "turfa": dict(
        nome="Dutch young oligotrophous peat (organic)", fig="Fig. 3.7", ks=None, c=None, phi=None, gama=None,
        ts=0.495,
        pts=[(0.18, 0.495), (0.32, 0.494), (1., 0.486), (1.78, 0.482), (3.16, 0.475), (5.62, 0.467), (10., 0.459),
             (17.8, 0.451), (31.6, 0.439), (56.2, 0.428), (100., 0.413), (178., 0.394), (316., 0.368),
             (562., 0.333), (1000., 0.294), (1780., 0.256), (3160., 0.216), (5620., 0.184), (1e4, 0.152)]),
    "argila_marinha": dict(
        nome="Dutch marine clay", fig="Fig. 3.7", ks=None, c=None, phi=None, gama=None, ts=0.575,
        pts=[(0.18, 0.573), (0.32, 0.568), (0.56, 0.562), (1., 0.555), (1.78, 0.548), (3.16, 0.540), (5.62, 0.532),
             (10., 0.522), (17.8, 0.511), (31.6, 0.500), (56.2, 0.486), (100., 0.472), (178., 0.454), (316., 0.434),
             (562., 0.413), (1000., 0.385), (1780., 0.354), (3160., 0.319), (5620., 0.280), (1e4, 0.240)]),
    "loess": dict(
        nome="Dutch silt loam derived from loess", fig="Fig. 3.7", ks=None, c=None, phi=None, gama=None, ts=0.505,
        pts=[(0.32, 0.500), (1., 0.452), (3.16, 0.443), (5.62, 0.406), (10., 0.408), (17.8, 0.382), (31.6, 0.348),
             (56.2, 0.312), (178., 0.239), (316., 0.209), (562., 0.181), (1780., 0.134), (3160., 0.114),
             (5620., 0.096), (1e4, 0.080)]),
}
PSI_MAX = 1000.  # o ajuste so ate aqui (no talude, a succao inicial vai ate 75 kPa)


def fx(psi, a, n, m):
    return np.log(np.e + (psi / a) ** n) ** (-m)


def vg(psi, alpha, n):
    return (1. + (alpha * psi) ** n) ** (-(1. - 1. / n))


def ajusta(c):
    p = np.array([q for q in c["pts"] if q[0] <= PSI_MAX])
    psi, S = p[:, 0], p[:, 1] / c["ts"]
    # limites fisicos (sem eles a turfa degenera: a e m enormes imitando uma potencia); varios pontos de partida
    lo, hi = np.log([0.5, 0.3, 0.05]), np.log([1e4, 15., 5.])
    r1 = min((least_squares(lambda q: fx(psi, *np.exp(q)) - S, np.log(x0), bounds=(lo, hi))
              for x0 in ([5., 2., 1.], [50., 1., 1.], [200., 0.7, 1.], [1000., 1., 2.])), key=lambda r: r.cost)
    r2 = min((least_squares(lambda q: vg(psi, np.exp(q[0]), 1. + np.exp(q[1])) - S, np.log(x0))
              for x0 in ([0.1, 0.5], [0.01, 0.3], [0.3, 1.5])), key=lambda r: r.cost)
    a, n, m = np.exp(r1.x)
    al, nv = np.exp(r2.x[0]), 1. + np.exp(r2.x[1])
    e1 = np.abs(fx(psi, a, n, m) - S).max() * c["ts"]
    e2 = np.abs(vg(psi, al, nv) - S).max() * c["ts"]
    return dict(a=a, n=n, m=m, erro_fx=e1, alpha=al, nvg=nv, erro_vg=e2)


def main():
    res = {k: ajusta(c) for k, c in CURVAS.items()}
    with open(os.path.join(AQUI, "curvas_livro.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "solo", "fonte", "theta_s", "fx_a_kPa", "fx_n", "fx_m", "fx_erro_max_theta", "vg_alpha_1kPa",
                    "vg_n", "vg_erro_max_theta", "S_75kPa", "ks_m_s", "c_kPa", "phi_graus", "gama_kN_m3"])
        for k, c in CURVAS.items():
            r = res[k]
            w.writerow([k, c["nome"], "Fredlund & Rahardjo (1993), " + c["fig"], c["ts"], f"{r['a']:.4g}",
                        f"{r['n']:.4g}", f"{r['m']:.4g}", f"{r['erro_fx']:.3f}", f"{r['alpha']:.4g}", f"{r['nvg']:.4g}",
                        f"{r['erro_vg']:.3f}", f"{fx(75., r['a'], r['n'], r['m']):.3f}", c["ks"] or "", c["c"] or "",
                        c["phi"] or "", c["gama"] or ""])
    print(f"{'id':15s} {'theta_s':>7s} {'FX a':>8s} {'n':>6s} {'m':>6s} {'erro':>6s} {'VG alpha':>9s} {'n':>6s} "
          f"{'erro':>6s} {'S(75)':>6s}")
    for k, c in CURVAS.items():
        r = res[k]
        print(f"{k:15s} {c['ts']:7.3f} {r['a']:8.3g} {r['n']:6.3g} {r['m']:6.3g} {r['erro_fx']:6.3f} "
              f"{r['alpha']:9.3g} {r['nvg']:6.3g} {r['erro_vg']:6.3f} {fx(75., r['a'], r['n'], r['m']):6.3f}")
    for a in (10., 50., 100.):
        print(f"{'f%g (artigo)' % a:15s} {0.45:7.3f} {a:8.3g} {1:6.3g} {1:6.3g} {'':6s} {'':9s} {'':6s} {'':6s} "
              f"{fx(75., a, 1., 1.):6.3f}")
    # figura: S_w(psi) em log, os pontos, o ajuste FX (cheio) e o VG (tracejado); os solos do artigo em cinza
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.0))
    psi = np.logspace(-1, 4, 400)
    cores = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac")
    for a, ls in zip((10., 50., 100.), ("-", "--", ":")):
        for j in range(2):
            ax[j].plot(psi, (0.45 if j else 1.) * fx(psi, a, 1., 1.), color="#a3a39e", lw=2.0, ls=ls,
                       label=f"Rahardjo (2007) f{a:g}")
    for (k, c), cor in zip(CURVAS.items(), cores):
        r = res[k]
        p = np.array(c["pts"])
        for j in range(2):
            esc = c["ts"] if j else 1.
            ax[j].plot(p[:, 0], p[:, 1] / c["ts"] * esc, "o", ms=3.2, mfc="white", color=cor)
            ax[j].plot(psi, esc * fx(psi, r["a"], r["n"], r["m"]), color=cor, lw=1.4, label=c["nome"])
            ax[j].plot(psi, esc * vg(psi, r["alpha"], r["nvg"]), color=cor, lw=0.9, ls=(0, (3, 2)))
    for j, rot in enumerate(("degree of saturation $S_w$", "volumetric water content $\\theta_w$")):
        ax[j].set_xscale("log")
        ax[j].set_xlim(0.1, 1e4)
        ax[j].axvline(75., color="#5c5c58", lw=0.7, ls=(0, (4, 3)))
        ax[j].set_xlabel("matric suction (kPa)", fontsize=8)
        ax[j].set_ylabel(rot, fontsize=8)
        ax[j].grid(True, color="#e4e3df", lw=0.6)
        ax[j].tick_params(labelsize=7.5)
    ax[0].set_ylim(0, 1.02)
    ax[0].text(80., 0.03, "75 kPa: initial suction limit", fontsize=6.5, color="#5c5c58")
    ax[1].legend(fontsize=6.3, frameon=False, loc="lower left")
    fig.suptitle("Retention curves from Fredlund & Rahardjo (1993): points read from the book, Fredlund-Xing fit "
                 "(solid) and van Genuchten fit (dashed); the article's soils in gray", fontsize=8, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(AQUI, f"curvas_livro.{ext}"), dpi=120)
    print(os.path.join(AQUI, "curvas_livro.pdf"))


if __name__ == "__main__":
    main()
