// ChuvaAdaptativa: a malha do transiente da chuva refinada por um indicador de erro, no talude da Serie B de Rahardjo
// et al. (2007) (o problema e os modelos do Rahardjo2007). Pergunta: quanto o FS e a diferenca entre o modelo (i) (ar
// ativo) e o (iii) (so a agua) dependem da malha do transiente?
//
// Niveis k = 0, 1, ..., niveis: em cada nivel o transiente roda do zero na malha G_k, com o FS (SRM, o mesmo fator do
// Rahardjo2007) nos instantes pedidos. Ao longo do transiente, a cada ind_dt horas (e nos instantes do FS), o indicador
// de Zienkiewicz-Zhu de cada triangulo K, para a p_w (e, no modelo i, tambem para a p_a), P1:
//     eta_K^2 = int_K |G*(p) - grad p_h|^2 dOmega,   G* = gradiente recuperado nos vertices (media dos gradientes dos
//     triangulos vizinhos, pesada pela area) e interpolado linearmente: eta_K^2 = |K|/12 (sum_i |e_i|^2 + |sum_i e_i|^2),
//     e_i = G*(vertice i) - grad p_h(K)
// e a marcacao de Dorfler do instante: o menor conjunto de triangulos com theta (0,65, a do TPZAdaptMesh do neopz
// antigo) da soma de eta_K^2. G_{k+1} divide (bissecao conforme do UnsatModel::RefinedGeoMesh, a do fator) a uniao dos
// conjuntos marcados em todos os instantes: a malha fica fina onde a frente passou em algum momento (a malha e uma so
// para o transiente inteiro; nao ha transferencia de solucao entre malhas). Com marca=integral, uma marcacao de Dorfler
// so, na integral no tempo de eta_K^2 (regra dos trapezios nos instantes do indicador): o erro em L2(0, T) da
// seminorma H1, que pesa pouco uma frente que passa depressa (mais economica que a uniao).
//
// Uso: ChuvaAdaptativa [opcoes do Rahardjo2007: solo, I, modelo, E, nu, tempos, horas, dt, nref, fs0, dx, eta0, r,
//                      etamax, chuva, kramin, a, ks, succao, saida, so_transiente]
//                      [niveis=2] [theta=0.65] [ind_dt=1] [ind=auto|pw|pa|pw+pa] [marca=uniao|integral]
//                      [fs_niveis=todos|ultimo] [campos=t1,t2,...]
//   niveis: os refinamentos (0: so a malha inicial); theta: a fracao de Dorfler; ind_dt: o intervalo (h) entre os
//   instantes do indicador; ind: os campos do indicador (auto: p_w no iii e no ii, p_w e p_a no i); fs_niveis: o FS em
//   todos os niveis ou so no ultimo; campos: instantes em que grava p_w, p_a e o indicador de cada triangulo
//   (<pre>_campo_n<k>_<t>h.csv); dx, eta0, r, etamax: a malha inicial (a do Rahardjo2007 por padrao; uma mais grossa
//   mostra o que o indicador refina sozinho)
// Saidas (<pre> = <saida>_<modelo>_<solo>_<I>, como no Rahardjo2007, com o modelo sempre): <pre>_fs.csv (as colunas do
//   Rahardjo2007 com o nivel, os elementos e as equacoes da malha do transiente depois do t_h), <pre>_zz.csv (o indicador global de cada
//   campo em cada instante, os marcados e a uniao) e <pre>_malha_n<k>.csv (os triangulos de cada nivel)
//
// As pecas sao as do Rahardjo2007 (copiadas de la sem mudancas: o material, as malhas, o fator, o nivel d'agua) e as do
// SlopeRandomFieldRefinement (UnsatModel, UnsatAnalysis, HPMaterial, LayerGMesh, PointLocator, RainTransient).

#include "HPMaterial.h"
#include "LayerGMesh.h"
#include "PointLocator.h"
#include "RainTransient.h"
#include "UnsatAnalysis.h"
#include "UnsatModel.h"

#include "Plasticity/TPZElasticResponse.h"
#include "Plasticity/TPZMatUnsaturatedUPwPa.h"
#include "Plasticity/TPZPlasticStepVoigt.h"
#include "Plasticity/TPZYCMohrCoulombPV2.h"
#include "TPZGeoLinear.h"
#include "TPZSpStructMatrix.h"
#include "pzgeotriangle.h"
#include "pzstepsolver.h"
#include "tpzgeoelrefpattern.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using TMC = TPZPlasticStepVoigt<TPZYCMohrCoulombPV2, TPZElasticResponse>;
using TUnsat = TPZMatUnsaturatedUPwPa<TMC, TPZUnsaturatedMem>;
using TUnsatHP = HPMaterial<TUnsat>; // regra de integracao 2 (p_u - 1) em cada elemento

/// ids de contorno (os da TriGMesh): -1 base, -2 direita, -3 terreno do pe, -4 crista, -5 esquerda, -6 face
enum EIds { matSolo = 1, base = -1, right = -2, topright = -3, topleft = -4, left = -5, face = -6 };
constexpr REAL gammaW = 9.81;

// ---- o talude da Fig. 2 do artigo (o do Rahardjo2007)
const std::vector<std::vector<REAL>> gTalude = {{0, 0}, {70, 0}, {70, 20}, {40, 20}, {30, 30}, {0, 30}};
constexpr REAL xCrista = 30., xPe = 40., yCrista = 30., yPe = 20., xFim = 70.;
static REAL Superficie(REAL x) { return x <= xCrista ? yCrista : x >= xPe ? yPe : yCrista - (x - xCrista); }

struct Solo {
    std::string nome;
    REAL a;  // kPa
    REAL ks; // m/s
};
static const std::vector<Solo> gSolos = {{"f10", 10., 1.e-4}, {"f50", 50., 1.e-5}, {"f100", 100., 1.e-6}};
struct SoloComum {
    REAL c = 10., phi = 26. * M_PI / 180.;
    REAL gamma = 20.;
    REAL E = 2.e4, nu = 0.3;
};

struct Opcoes {
    Solo solo = gSolos[1];
    REAL I = -1.;
    std::string modelo = "iii";
    REAL E = SoloComum().E, nu = SoloComum().nu;
    bool Acoplado() const { return modelo != "iii"; }
    bool ArAtivo() const { return modelo == "i"; }
    ERainModel Modelo() const {
        return ArAtivo() ? ERainModel::ECoupledActiveAir : Acoplado() ? ERainModel::ECoupledPassiveAir
                                                                      : ERainModel::EUncoupled;
    }
    std::vector<REAL> tempos;
    std::string tempos_txt = "artigo";
    REAL horas = 48., dt = 0.1;
    int nref = 4;
    REAL fs0 = 0.8;
    REAL dx = 1., eta0 = 0.003, r = 1.15, etamax = 0.025;
    std::string saida = "rah";
    bool soTransiente = false;
    REAL chuva = 24., kraMin = 1.e-4, aSolo = -1., ksSolo = -1., succao = 75.;
    // o refinamento do transiente
    int niveis = 2;
    REAL theta = 0.65, indDt = 1.;
    std::string ind = "auto";
    bool marcaIntegral = false; // marca=integral: Dorfler na integral no tempo de eta_K^2 (o padrao: a uniao)
    bool fsTodos = true;
    std::vector<REAL> campos;
    bool IndPw() const { return ind == "auto" || ind == "pw" || ind == "pw+pa"; }
    bool IndPa() const { return ArAtivo() && (ind == "auto" || ind == "pa" || ind == "pw+pa"); }
};

static std::vector<REAL> Lista(const std::string &s) {
    std::vector<REAL> v;
    std::stringstream ss(s);
    for (std::string t; std::getline(ss, t, ',');) v.push_back(std::stod(t));
    return v;
}

static Opcoes LeOpcoes(int argc, char **argv) {
    Opcoes op;
    for (int i = 1; i < argc; i++) {
        const std::string s = argv[i];
        const size_t eq = s.find('=');
        const std::string k = s.substr(0, eq), v = eq == std::string::npos ? "" : s.substr(eq + 1);
        bool ok = true;
        if (k == "solo") {
            ok = false;
            for (const Solo &so : gSolos)
                if (so.nome == v) op.solo = so, ok = true;
        } else if (k == "I") op.I = std::stod(v);
        else if (k == "modelo") op.modelo = v, ok = v == "iii" || v == "ii" || v == "i";
        else if (k == "E") op.E = std::stod(v);
        else if (k == "nu") op.nu = std::stod(v);
        else if (k == "tempos") op.tempos_txt = v;
        else if (k == "horas") op.horas = std::stod(v);
        else if (k == "dt") op.dt = std::stod(v);
        else if (k == "nref") op.nref = std::stoi(v);
        else if (k == "fs0") op.fs0 = std::stod(v);
        else if (k == "dx") op.dx = std::stod(v);
        else if (k == "eta0") op.eta0 = std::stod(v);
        else if (k == "r") op.r = std::stod(v);
        else if (k == "etamax") op.etamax = std::stod(v);
        else if (k == "saida") op.saida = v;
        else if (k == "so_transiente") op.soTransiente = std::stoi(v) != 0;
        else if (k == "chuva") op.chuva = std::stod(v), ok = op.chuva > 0.;
        else if (k == "kramin") op.kraMin = std::stod(v), ok = op.kraMin > 0. && op.kraMin < 1.;
        else if (k == "a") op.aSolo = std::stod(v), ok = op.aSolo > 0.;
        else if (k == "ks") op.ksSolo = std::stod(v), ok = op.ksSolo > 0.;
        else if (k == "succao") op.succao = std::stod(v), ok = op.succao > 0.;
        else if (k == "niveis") op.niveis = std::stoi(v), ok = op.niveis >= 0;
        else if (k == "theta") op.theta = std::stod(v), ok = op.theta > 0. && op.theta <= 1.;
        else if (k == "ind_dt") op.indDt = std::stod(v), ok = op.indDt > 0.;
        else if (k == "ind") op.ind = v, ok = v == "auto" || v == "pw" || v == "pa" || v == "pw+pa";
        else if (k == "fs_niveis") op.fsTodos = v == "todos", ok = v == "todos" || v == "ultimo";
        else if (k == "marca") op.marcaIntegral = v == "integral", ok = v == "uniao" || v == "integral";
        else if (k == "campos") op.campos = Lista(v);
        else ok = false;
        if (!ok) {
            std::fprintf(stderr, "opcao invalida: %s\n", argv[i]);
            std::exit(1);
        }
    }
    if (op.aSolo > 0. || op.ksSolo > 0.) {
        if (op.aSolo > 0.) op.solo.a = op.aSolo;
        if (op.ksSolo > 0.) op.solo.ks = op.ksSolo;
        char nm[64];
        std::snprintf(nm, sizeof nm, "a%g_ks%g", op.solo.a, op.solo.ks);
        op.solo.nome = nm;
    }
    if (op.I < 0.) op.I = op.solo.ks * 3.6e6;
    if (op.tempos_txt == "artigo") op.tempos = {0, 1, 2, 3, 6, 12, 24, 28, 32, 40, 48};
    else if (op.tempos_txt.back() == 'h') {
        const REAL k = std::stod(op.tempos_txt.substr(0, op.tempos_txt.size() - 1));
        for (int i = 0; i * k <= op.horas + 1.e-9; i++) op.tempos.push_back(i * k);
    } else op.tempos = Lista(op.tempos_txt);
    op.tempos.erase(std::remove_if(op.tempos.begin(), op.tempos.end(), [&](REAL t) { return t > op.horas + 1.e-9; }),
                    op.tempos.end());
    if (op.ind == "pa" && !op.ArAtivo()) {
        std::fprintf(stderr, "ind=pa so no modelo i\n");
        std::exit(1);
    }
    return op;
}

// ---- as malhas, o material e o fator: os do Rahardjo2007 (copiados sem mudancas)
static TPZGeoMesh *MalhaTransiente(REAL dx, REAL eta0, REAL r, REAL etamax) {
    LayerGMeshData d;
    d.superficie = {{0., yCrista}, {xCrista, yCrista}, {xPe, yPe}, {xFim, yPe}};
    d.idSuperficie = {topleft, face, topright};
    d.idMaterial = matSolo, d.idBase = base, d.idEsquerda = left, d.idDireita = right;
    for (auto [a, b] : std::vector<std::pair<REAL, REAL>>{{0., xCrista}, {xCrista, xPe}, {xPe, xFim}}) {
        const int n = std::max(1, int(std::lround((b - a) / dx)));
        for (int i = d.xs.empty() ? 0 : 1; i <= n; i++) d.xs.push_back(a + (b - a) * i / n);
    }
    d.eta = {1.};
    for (REAL q : GeometricSteps(1., eta0, r, etamax)) d.eta.push_back(d.eta.back() - q);
    d.eta.back() = 0.;
    std::reverse(d.eta.begin(), d.eta.end());
    d.quadrilateros = false;
    return LayerGMesh(d);
}

TPZGeoMesh *TriGMesh(const std::vector<std::vector<REAL>> &points, int ref);

static TUnsatHP *Material(const RainData &r, REAL kraMin = 1.e-4) {
    const SoloComum s;
    TPZElasticResponse ER;
    ER.SetEngineeringData(s.E, s.nu);
    auto *mat = new TUnsatHP(matSolo);
    mat->SetPlasticModel(TMC(TPZYCMohrCoulombPV2(s.phi, s.phi, s.c, ER), ER));
    TPZUnsaturatedHydraulics h;
    h.fRetention = TPZUnsaturatedHydraulics::EFredlundXing;
    h.fA = r.aFX, h.fN = r.nFX, h.fM = r.mFX;
    h.fKrw = TPZUnsaturatedHydraulics::EPowerLaw;
    h.fPower = r.power;
    h.fKra = TPZUnsaturatedHydraulics::EBrooksCorey;
    h.fKraMin = kraMin;
    mat->SetHydraulics(h);
    mat->SetBishop(TUnsat::EChiConstant, std::tan(r.phib) / std::tan(s.phi));
    mat->SetPorosity(r.n);
    mat->SetBiot(1., 0.);
    mat->SetWaterBulkModulus(r.Kw);
    mat->SetConductivity(r.ks, gammaW, 1.e-3 / 1.8e-5);
    mat->SetAir(1.2 * 9.81e-3, 101.325);
    mat->SetUnitWeight(s.gamma);
    mat->SetLumpedStorage(true);
    mat->SetHydroMechanicalCoupling(false);
    return mat;
}

static TUnsatHP *MaterialTransiente(const RainData &r, const Opcoes &op) {
    TUnsatHP *mat = Material(r, op.kraMin);
    if (!op.Acoplado()) return mat;
    TPZElasticResponse ER;
    ER.SetEngineeringData(op.E, op.nu);
    const REAL phi = SoloComum().phi;
    mat->SetPlasticModel(TMC(TPZYCMohrCoulombPV2(phi, phi, 1.e9, ER), ER));
    mat->SetHydroMechanicalCoupling(true);
    return mat;
}

static void Apoios(UnsatModel<TUnsatHP> &m) {
    m.AddDirichletBC(right, TUnsat::EDirichletU, 0, {0});
    m.AddDirichletBC(left, TUnsat::EDirichletU, 0, {0});
    m.AddDirichletBC(base, TUnsat::EDirichletU, 0, {0, 1});
}

static REAL Fator(const RainData &r, const PointLocator &loc, const std::vector<REAL> &pw, const std::vector<REAL> &pa,
                  REAL fs0, int nref, std::vector<REAL> &niveis) {
    TPZGeoMesh *g = TriGMesh(gTalude, 1);
    std::unique_ptr<UnsatModel<TUnsatHP>> m;
    std::unique_ptr<UnsatAnalysis<TUnsatHP>> a;
    REAL fs = 0.;
    niveis.clear();
    for (int k = 0;; k++) {
        a.reset();
        m = std::make_unique<UnsatModel<TUnsatHP>>();
        m->SetGeoMesh(g);
        Apoios(*m);
        m->SetMaterial(Material(r));
        m->CreateCompMesh({{2, 2}, {1, 1}, {1, 1}});
        a = std::make_unique<UnsatAnalysis<TUnsatHP>>(*m);
        a->SetVerbose(std::getenv("SRM_VERBOSE") != nullptr);
        TUnsatHP *mat = m->Material();
        a->SetLoadFactorFunction([mat](REAL l) { mat->SetGravityFactor(l); }, false);
        a->SetStrengthReductionFunction([mat](REAL F) { mat->PlasticModel().SetStrengthReductionFactor(F); });
        a->SetSRMStart(fs0);
        a->SetFrozenPressures([&](int espaco, const TPZVec<REAL> &x) {
            if (espaco == 2 && !pa.empty()) return loc.Interpolate(x[0], x[1], pa);
            return espaco == 1 ? loc.Interpolate(x[0], x[1], pw) : 0.;
        });
        fs = a->SRMArcLength();
        niveis.push_back(fs);
        if (k == nref) break;
        const std::vector<REAL> ind = a->PlasticIndicator();
        const REAL vmax = *std::max_element(ind.begin(), ind.end());
        std::set<int64_t> marcados;
        for (TPZGeoEl *gel : g->ElementVec())
            if (gel && gel->Dimension() == 2 && ind[gel->Index()] >= 0.1 * vmax) marcados.insert(gel->Index());
        std::vector<int64_t> pai;
        g = m->RefinedGeoMesh(marcados, pai);
    }
    return fs;
}

static REAL Nivel(const PointLocator &loc, const std::vector<REAL> &pw, REAL x) {
    const REAL ys = Superficie(x) - 1.e-6, h = 0.02;
    REAL y0 = 0., p0 = loc.Interpolate(x, 0., pw);
    if (p0 < 0.) return 0.;
    for (REAL y = h;; y += h) {
        const REAL y1 = std::min(y, ys), p1 = loc.Interpolate(x, y1, pw);
        if (p1 < 0.) return y0 + (y1 - y0) * p0 / (p0 - p1);
        if (y1 >= ys) return Superficie(x);
        y0 = y1, p0 = p1;
    }
}
static std::string Categoria(REAL nCrista, REAL nMeio, REAL nPe) {
    const REAL tol = 0.05;
    if (nCrista >= yCrista - tol) return "I";
    if (nMeio >= 0.5 * (yCrista + yPe) - tol) return "II";
    if (nPe >= yPe - tol) return "III";
    return "IV";
}

static void GravaMalha(TPZGeoMesh *g, const std::string &arq) {
    std::ofstream f(arq);
    f << "x1,y1,x2,y2,x3,y3\n";
    for (TPZGeoEl *gel : g->ElementVec()) {
        if (!gel || gel->Dimension() != 2 || gel->HasSubElement()) continue;
        for (int i = 0; i < gel->NCornerNodes(); i++)
            f << (i ? "," : "") << gel->NodePtr(i)->Coord(0) << "," << gel->NodePtr(i)->Coord(1);
        f << "\n";
    }
}

// ---- o indicador de Zienkiewicz-Zhu de um campo P1 nos triangulos (folhas de dimensao 2) da malha
struct ZZ {
    std::vector<REAL> eta2; // por indice do elemento geometrico (0 fora das folhas de dimensao 2)
    REAL total = 0.;        // sum eta_K^2
    REAL norma2 = 0.;       // |grad p_h|^2 em L2
};

static ZZ Indicador(TPZGeoMesh *g, const std::vector<REAL> &p) {
    const int64_t nel = g->NElements();
    ZZ z;
    z.eta2.assign(nel, 0.);
    std::vector<std::array<REAL, 2>> grad(nel, {0., 0.});
    std::vector<REAL> area(nel, 0.);
    std::vector<std::array<REAL, 2>> G(g->NNodes(), {0., 0.});
    std::vector<REAL> soma(g->NNodes(), 0.);
    for (int64_t e = 0; e < nel; e++) {
        TPZGeoEl *gel = g->Element(e);
        if (!gel || gel->Dimension() != 2 || gel->HasSubElement()) continue;
        if (gel->NCornerNodes() != 3) DebugStop();
        REAL x[3], y[3], v[3];
        for (int i = 0; i < 3; i++)
            x[i] = gel->NodePtr(i)->Coord(0), y[i] = gel->NodePtr(i)->Coord(1), v[i] = p[gel->NodeIndex(i)];
        const REAL d = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]); // 2 |K| (com sinal)
        const REAL gx = ((v[1] - v[0]) * (y[2] - y[0]) - (v[2] - v[0]) * (y[1] - y[0])) / d;
        const REAL gy = ((v[2] - v[0]) * (x[1] - x[0]) - (v[1] - v[0]) * (x[2] - x[0])) / d;
        grad[e] = {gx, gy}, area[e] = 0.5 * std::fabs(d);
        for (int i = 0; i < 3; i++) {
            const int64_t n = gel->NodeIndex(i);
            G[n][0] += area[e] * gx, G[n][1] += area[e] * gy, soma[n] += area[e];
        }
    }
    for (int64_t n = 0; n < g->NNodes(); n++)
        if (soma[n] > 0.) G[n][0] /= soma[n], G[n][1] /= soma[n];
    for (int64_t e = 0; e < nel; e++) {
        if (area[e] <= 0.) continue;
        TPZGeoEl *gel = g->Element(e);
        REAL s2 = 0., sx = 0., sy = 0.;
        for (int i = 0; i < 3; i++) {
            const int64_t n = gel->NodeIndex(i);
            const REAL ex = G[n][0] - grad[e][0], ey = G[n][1] - grad[e][1];
            s2 += ex * ex + ey * ey, sx += ex, sy += ey;
        }
        z.eta2[e] = area[e] / 12. * (s2 + sx * sx + sy * sy);
        z.total += z.eta2[e];
        z.norma2 += area[e] * (grad[e][0] * grad[e][0] + grad[e][1] * grad[e][1]);
    }
    return z;
}

// marcacao de Dorfler: os maiores eta_K^2 ate somar theta do total
static std::vector<int64_t> Dorfler(const ZZ &z, REAL theta) {
    std::vector<int64_t> idx;
    for (int64_t e = 0; e < (int64_t)z.eta2.size(); e++)
        if (z.eta2[e] > 0.) idx.push_back(e);
    std::sort(idx.begin(), idx.end(), [&](int64_t a, int64_t b) { return z.eta2[a] > z.eta2[b]; });
    std::vector<int64_t> m;
    REAL acc = 0.;
    for (int64_t e : idx) {
        if (acc >= theta * z.total) break;
        m.push_back(e), acc += z.eta2[e];
    }
    return m;
}

int main(int argc, char **argv) {
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    const Opcoes op = LeOpcoes(argc, argv);
    const Solo &s = op.solo;
    RainData r;
    r.aFX = s.a, r.ks = s.ks;
    r.intensity = op.I, r.duration = op.chuva;
    r.suctionMax = op.succao;
    r.dt = op.dt, r.dtMin = op.dt / 64.;
    r.xToe = xPe, r.yToe = yPe;
    std::printf("ChuvaAdaptativa (Rahardjo 2007, Serie B): solo %s (a = %g kPa, k_s = %g m/s), I_r = %g mm/h (%.4g k_s) "
                "por %g h, ate %g h (dt = %g h), modelo (%s)\n",
                s.nome.c_str(), s.a, s.ks, op.I, op.I / (s.ks * 3.6e6), op.chuva, op.horas, op.dt, op.modelo.c_str());
    std::printf("  malha inicial: dx = %g m, eta0 = %g, r = %g, etamax = %g; %d niveis, theta = %g, indicador ZZ em %s%s "
                "a cada %g h, marcacao: %s\n",
                op.dx, op.eta0, op.r, op.etamax, op.niveis, op.theta, op.IndPw() ? "p_w" : "",
                op.IndPa() ? (op.IndPw() ? " e p_a" : "p_a") : "", op.indDt,
                op.marcaIntegral ? "Dorfler na integral no tempo" : "uniao dos Dorfler de cada instante");

    // os instantes: os do FS e os do indicador, em ordem
    std::set<REAL> instantes(op.tempos.begin(), op.tempos.end());
    for (int i = 0; i * op.indDt <= op.horas + 1.e-9; i++) instantes.insert(i * op.indDt);
    // pesos da regra dos trapezios nos instantes (marca=integral)
    std::map<REAL, REAL> peso;
    {
        const std::vector<REAL> v(instantes.begin(), instantes.end());
        for (size_t j = 0; j < v.size(); j++)
            peso[v[j]] = 0.5 * ((j + 1 < v.size() ? v[j + 1] : v[j]) - (j > 0 ? v[j - 1] : v[j]));
    }
    auto ehFS = [&](REAL t) {
        return std::any_of(op.tempos.begin(), op.tempos.end(), [t](REAL c) { return std::abs(c - t) < 1.e-9; });
    };
    auto ehCampo = [&](REAL t) {
        return std::any_of(op.campos.begin(), op.campos.end(), [t](REAL c) { return std::abs(c - t) < 1.e-9; });
    };

    char sI[32];
    std::snprintf(sI, sizeof sI, "%g", op.I);
    char sD[32], sK[32];
    std::snprintf(sD, sizeof sD, "_D%g", op.chuva);
    std::snprintf(sK, sizeof sK, "_kra%g", op.kraMin);
    const std::string pre = op.saida + "_" + op.modelo + "_" + s.nome + "_" + sI + (op.chuva != 24. ? sD : "") +
                            (op.kraMin != 1.e-4 ? sK : "") + (op.succao != 75. ? "_semlimite" : "");
    std::ofstream ff(pre + "_fs.csv"), fz(pre + "_zz.csv");
    ff << "t_h,nivel,elementos,equacoes,FS,niveis,pw_min,pw_max,nos_face,infiltrado_m3m,nivel_crista,nivel_meio,"
          "nivel_pe,categoria,passos,s_transiente,s_fator,s_total,pa_min,pa_max\n";
    fz << "nivel,elementos,t_h,eta_pw,grad_pw,marcados_pw,eta_pa,grad_pa,marcados_pa,uniao\n";

    TPZGeoMesh *G = MalhaTransiente(op.dx, op.eta0, op.r, op.etamax);
    for (int nivel = 0; nivel <= op.niveis; nivel++) {
        TPZGeoMesh *proxima = nullptr;
        {
            UnsatModel<TUnsatHP> mT;
            mT.SetGeoMesh(G);
            Apoios(mT);
            mT.SetMaterial(MaterialTransiente(r, op));
            mT.CreateCompMesh({{2, 2}, {1, 1}, {1, 1}});
            TPZUnsatAnalysis aT(mT.CompMesh(), {{base, {true, true}}, {right, {true, false}}, {left, {true, false}}});
            TPZSpStructMatrix<STATE> strmat(mT.CompMesh());
            strmat.SetNumThreads(std::getenv("PZ_THREADS") ? std::atoi(std::getenv("PZ_THREADS")) : 8);
            aT.SetStructuralMatrix(strmat);
            TPZStepSolver<STATE> solver;
            solver.SetDirect(ELU);
            aT.SetSolver(solver);
            RainTransient chuva(aT, r, gammaW, {left, right}, {topleft, face, topright}, {}, op.Modelo());
            int64_t ntri = 0;
            for (TPZGeoEl *gel : G->ElementVec())
                if (gel && gel->Dimension() == 2 && !gel->HasSubElement()) ntri++;
            const int64_t neq = mT.CompMesh()->NEquations();
            std::printf("\n  nivel %d: malha do transiente com %lld triangulos, %lld equacoes\n", nivel, (long long)ntri,
                        (long long)neq);
            GravaMalha(G, pre + "_malha_n" + std::to_string(nivel) + ".csv");
            if (!chuva.InitialState()) {
                std::printf("  o estado inicial falhou: %s\n", chuva.LastFailure().c_str());
                return 1;
            }
            const PointLocator loc(mT.GeoMesh());
            const bool fsAqui = !op.soTransiente && (op.fsTodos || nivel == op.niveis);
            std::set<int64_t> uniao;
            ZZ intW, intA; // as integrais no tempo de eta_K^2 (marca=integral)
            intW.eta2.assign(G->NElements(), 0.), intA.eta2.assign(G->NElements(), 0.);
            std::printf("  %5s %8s %8s %8s %8s %6s %9s %9s %7s %4s %8s %8s\n", "t(h)", "FS", "pw min", "pw max", "pa max",
                        "face", "eta_pw", "eta_pa", "uniao", "cat", "s fator", "s total");
            double sTrans = 0.;
            for (REAL t : instantes) {
                if (t > 0.) {
                    const auto ta = Clock::now();
                    const bool ok = chuva.AdvanceTo(t);
                    sTrans += std::chrono::duration<double>(Clock::now() - ta).count();
                    if (!ok) {
                        std::printf("  o transiente parou em %.3f h: %s\n", chuva.Time(), chuva.LastFailure().c_str());
                        return 1;
                    }
                }
                const std::vector<REAL> pw = chuva.NodalWaterPressure();
                const std::vector<REAL> pa = op.ArAtivo() ? chuva.NodalAirPressure() : std::vector<REAL>();
                // o indicador e a marcacao do instante
                ZZ zw, za;
                size_t mw = 0, ma = 0;
                auto acumula = [&](const ZZ &z, ZZ &integ) {
                    for (size_t e = 0; e < z.eta2.size(); e++) integ.eta2[e] += peso.at(t) * z.eta2[e];
                    integ.total += peso.at(t) * z.total;
                };
                if (op.IndPw()) {
                    zw = Indicador(G, pw);
                    const std::vector<int64_t> m = Dorfler(zw, op.theta);
                    mw = m.size();
                    if (nivel < op.niveis && !op.marcaIntegral) uniao.insert(m.begin(), m.end());
                    acumula(zw, intW);
                }
                if (op.IndPa()) {
                    za = Indicador(G, pa);
                    const std::vector<int64_t> m = Dorfler(za, op.theta);
                    ma = m.size();
                    if (nivel < op.niveis && !op.marcaIntegral) uniao.insert(m.begin(), m.end());
                    acumula(za, intA);
                }
                fz << nivel << "," << ntri << "," << t << "," << std::sqrt(zw.total) << "," << std::sqrt(zw.norma2) << ","
                   << mw << "," << std::sqrt(za.total) << "," << std::sqrt(za.norma2) << "," << ma << "," << uniao.size()
                   << "\n";
                fz.flush();
                if (ehCampo(t)) { // p_w, p_a e o indicador de cada triangulo
                    char tt[32];
                    std::snprintf(tt, sizeof tt, "%g", t);
                    std::ofstream fc(pre + "_campo_n" + std::to_string(nivel) + "_" + tt + "h.csv");
                    fc << "x1,y1,p1,x2,y2,p2,x3,y3,p3,a1,a2,a3,eta2_pw,eta2_pa\n";
                    for (TPZGeoEl *gel : G->ElementVec()) {
                        if (!gel || gel->Dimension() != 2 || gel->HasSubElement()) continue;
                        for (int i = 0; i < 3; i++)
                            fc << (i ? "," : "") << gel->NodePtr(i)->Coord(0) << "," << gel->NodePtr(i)->Coord(1) << ","
                               << pw[gel->NodeIndex(i)];
                        for (int i = 0; i < 3; i++) fc << "," << (pa.empty() ? 0. : pa[gel->NodeIndex(i)]);
                        const int64_t e = gel->Index();
                        fc << "," << (zw.eta2.empty() ? 0. : zw.eta2[e]) << "," << (za.eta2.empty() ? 0. : za.eta2[e])
                           << "\n";
                    }
                }
                if (!ehFS(t)) continue;
                const auto tf = Clock::now();
                std::vector<REAL> niveisF;
                const REAL fs = fsAqui ? Fator(r, loc, pw, pa, op.fs0, op.nref, niveisF) : -1.;
                const double sF = std::chrono::duration<double>(Clock::now() - tf).count();
                const double sT = std::chrono::duration<double>(Clock::now() - t0).count();
                std::string nv;
                for (REAL x : niveisF) nv += (nv.empty() ? "" : ";") + std::to_string(x);
                const REAL nC = Nivel(loc, pw, xCrista), nM = Nivel(loc, pw, 0.5 * (xCrista + xPe)),
                           nP = Nivel(loc, pw, xPe);
                const auto pr = chuva.PressureRange(), pra = chuva.AirPressureRange();
                const std::string cat = Categoria(nC, nM, nP);
                ff << t << "," << nivel << "," << ntri << "," << neq << "," << fs << "," << nv << "," << pr.first << ","
                   << pr.second << "," << chuva.FaceNodes() << "," << chuva.Infiltrated() << "," << nC << "," << nM << ","
                   << nP << "," << cat << "," << chuva.Steps() << "," << sTrans << "," << sF << "," << sT << ","
                   << pra.first << "," << pra.second << "\n";
                ff.flush();
                std::printf("  %5g %8.4f %8.2f %8.2f %8.2f %6zu %9.3g %9.3g %7zu %4s %8.1f %8.1f\n", t, fs, pr.first,
                            pr.second, pra.second, chuva.FaceNodes(), std::sqrt(zw.total), std::sqrt(za.total),
                            uniao.size(), cat.c_str(), sF, sT);
                std::fflush(stdout);
            }
            std::printf("  nivel %d: transiente %.1f s (%lld passos)\n", nivel, sTrans, (long long)chuva.Steps());
            std::printf("  nivel %d: integral no tempo do eta^2: p_w %.4g, p_a %.4g (kPa^2 h)\n", nivel, intW.total,
                        intA.total);
            if (nivel < op.niveis) {
                if (op.marcaIntegral) {
                    for (const ZZ *z : {&intW, &intA})
                        if (z->total > 0.) {
                            const std::vector<int64_t> m = Dorfler(*z, op.theta);
                            uniao.insert(m.begin(), m.end());
                        }
                }
                std::vector<int64_t> pai;
                proxima = mT.RefinedGeoMesh(uniao, pai);
                std::printf("  marcados (%s): %zu de %lld triangulos\n",
                            op.marcaIntegral ? "Dorfler na integral no tempo" : "uniao dos instantes", uniao.size(),
                            (long long)ntri);
            }
        } // a analise e o modelo (dono de G) saem aqui
        G = proxima;
    }
    std::printf("  CSV: %s_fs.csv, %s_zz.csv; total %.1f s\n", pre.c_str(), pre.c_str(),
                std::chrono::duration<double>(Clock::now() - t0).count());
    return 0;
}

/// A TriGMesh do rahardjo.cpp (a do Rahardjo2007): talude de 6 cantos no sentido anti-horario; malha estruturada com
/// passo perto da altura H do talude; ref = refinamentos uniformes
TPZGeoMesh *TriGMesh(const std::vector<std::vector<REAL>> &points, int ref) {
    if (points.size() != 6) DebugStop();
    const REAL x0 = points[0][0], y0 = points[0][1], L = points[1][0], yPe_ = points[2][1];
    const REAL xPe_ = points[3][0], xCr = points[4][0], yCr = points[4][1];
    if (points[1][1] != y0 || points[2][0] != L || points[3][1] != yPe_ || points[5][0] != x0 || points[5][1] != yCr ||
        !(x0 < xCr && xCr < xPe_ && xPe_ < L && y0 < yPe_ && yPe_ < yCr))
        DebugStop();
    const REAL H = yCr - yPe_;
    auto divide = [H](REAL a, REAL b) {
        const int n = std::max(1, int(std::lround((b - a) / H)));
        std::vector<REAL> v(n + 1);
        for (int k = 0; k <= n; k++) v[k] = a + (b - a) * k / n;
        return v;
    };
    std::vector<REAL> xs = divide(x0, xCr);
    const int iCr = int(xs.size()) - 1, iPe = iCr + 1;
    for (REAL x : divide(xPe_, L)) xs.push_back(x);
    const std::vector<REAL> ys = divide(y0, yPe_);
    const int nx = int(xs.size()) - 1, ny = int(ys.size()) - 1;
    auto no = [nx](int i, int j) { return int64_t(j) * (nx + 1) + i; };
    auto topo = [nx, ny](int i) { return int64_t(ny + 1) * (nx + 1) + i; };
    auto *gmesh = new TPZGeoMesh();
    gmesh->SetDimension(2);
    gmesh->NodeVec().Resize(topo(iCr) + 1);
    auto poeNo = [gmesh](int64_t id, REAL x, REAL y) {
        TPZManVector<REAL, 3> c = {x, y, 0.};
        gmesh->NodeVec()[id] = TPZGeoNode(id, c, *gmesh);
    };
    for (int j = 0; j <= ny; j++)
        for (int i = 0; i <= nx; i++) poeNo(no(i, j), xs[i], ys[j]);
    for (int i = 0; i <= iCr; i++) poeNo(topo(i), xs[i], yCr);
    auto triangulo = [gmesh](int64_t a, int64_t b, int64_t c) {
        TPZManVector<int64_t, 3> nodes = {a, b, c};
        new TPZGeoElRefPattern<pzgeom::TPZGeoTriangle>(nodes, matSolo, *gmesh);
    };
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            triangulo(no(i, j), no(i + 1, j), no(i, j + 1));
            triangulo(no(i + 1, j), no(i + 1, j + 1), no(i, j + 1));
        }
    for (int i = 0; i < iCr; i++) {
        triangulo(no(i, ny), no(i + 1, ny), topo(i));
        triangulo(no(i + 1, ny), topo(i + 1), topo(i));
    }
    triangulo(no(iCr, ny), no(iPe, ny), topo(iCr));
    auto linha = [gmesh](int64_t a, int64_t b, int id) {
        TPZManVector<int64_t, 2> nodes = {a, b};
        new TPZGeoElRefPattern<pzgeom::TPZGeoLinear>(nodes, id, *gmesh);
    };
    for (int i = 0; i < nx; i++) linha(no(i, 0), no(i + 1, 0), base);
    for (int j = 0; j < ny; j++) linha(no(nx, j), no(nx, j + 1), right);
    for (int i = nx; i > iPe; i--) linha(no(i, ny), no(i - 1, ny), topright);
    for (int i = iCr; i > 0; i--) linha(topo(i), topo(i - 1), topleft);
    linha(topo(0), no(0, ny), left);
    for (int j = ny; j > 0; j--) linha(no(0, j), no(0, j - 1), left);
    linha(no(iPe, ny), topo(iCr), face);
    gmesh->BuildConnectivity();
    for (int d = 0; d < ref; d++) {
        const int64_t nel = gmesh->NElements();
        TPZManVector<TPZGeoEl *> sub;
        for (int64_t iel = 0; iel < nel; iel++)
            if (!gmesh->Element(iel)->HasSubElement()) gmesh->Element(iel)->Divide(sub);
    }
    return gmesh;
}
