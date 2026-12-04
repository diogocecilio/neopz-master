// Rahardjo2007_formulation_tests: o modelo completo das Eqs. 7.5 e 7.6 do formulacao/balanco_massa (a forma fraca das
// equacoes de massa da agua e do ar em pressoes) no talude da Serie B de Rahardjo et al. (2007), solo f50 sob 18 mm/h por
// 24 h, ate 48 h, com o FS de 6 em 6 h, e as variantes simplificadas: os termos do gradiente da massa especifica
// (q_w . grad p_w / K_w e q_a . grad p_a / p_abs) com e sem, o chi de Bishop (1, S_w, S_e) e o tipo de grao (K_s:
// alpha = 1 - K/K_s e eta = (alpha - n)/K_s). E o driver do Rahardjo2007 (copiado de la, que nao muda) com o material
// TUnsatCompleto (MaterialCompleto.h) no transiente.
//
// O transiente e o modelo (i) do artigo: acoplado, ar ativo (p_a = 0 so na superficie), esqueleto elastico (E = 20 MPa,
// nu = 0,3), a partir do estado geostatico. O FS e o SRM com as pressoes do transiente congeladas, refeito do zero a cada
// instante, com o material do artigo (alpha = 1 na resistencia) e o chi da variante; as tensoes nas linhas de controle
// (tensoes=1, para o Phi1 das figuras) usam o mesmo material do FS.
//
// Uso: Rahardjo2007_formulation_tests [variante=<id>] [opcoes]   |   lista   |   verificacao
//   variante (padrao completo): uma linha da tabela gVariantes (grao, chi, c_w, c_a); lista: os ids das 10 do estudo
//   (a variante artigo, o modelo (i) do artigo, fica fora: e a verificacao contra o Rahardjo2007)
//   grao=quartzo|arenito|organico|caulinita|incompressivel; Ks=<kPa> no lugar do K_s do grao (0: incompressivel)
//   termo_w=<c_w> (0: sem q_w . grad p_w / K_w); termo_a=<c_a> (0: sem q_a . grad p_a / p_abs); chi=1|sw|se
//   (as opcoes mudam o que a variante da, qualquer que seja a ordem; o prefixo ganha o rotulo=, se dado)
//   linhas_dt=<h> (padrao 1): as verticais de controle (p_w, p_a e as tensoes) tambem a cada linhas_dt horas, sem o FS
//   (0: so nos instantes do FS)
//   solo=f10|f50|f100|cdg|coluvio (padrao f50; cdg e coluvio: os residuais de Hong Kong, Sec. 11.3 de Fredlund e
//   Rahardjo 1993); I padrao 0,5 k_s (18 mm/h no f50); phib padrao o phi' do solo (chi = 1)
//   e as do Rahardjo2007, com os padroes daqui: modelo=i, tempos=6h, horas=48, dt=0.1, nref=4, fs0=0.8,
//   linhas=20,35, tensoes=1, tensoes_fel=0.1, kramin=1e-4, E=2e4, nu=0.3, so_transiente=0|1, campos=..., estado=0|1,
//   newton_verbose=<h>, saida=rft (e solo=, a=, ks=, chuva=, succao=, retencao=, krw=, kra=, phib=, gama=, gamas=,
//   chuva_vertical=, dx=, eta0=, r=, etamax=, grava_malha=)
//   verificacao: os testes do codigo novo (o teste de Taylor dos termos e as colunas 1D com solucao analitica)
// Saidas: <saida>_<variante>[_<rotulo>]_fs.csv (o FS e o estado em cada instante, mais ev_max, o maior |eps_v| desde o
//   estado geostatico), _nivel.csv, _linhas.csv (p_w e p_a nos nos das verticais) e _tensoes.csv (a tensao efetiva nelas)
//
// As pecas sao as do SlopeRandomFieldRefinement (UnsatModel, UnsatAnalysis, HPMaterial, LayerGMesh, PointLocator,
// RainTransient), sem mudancas.

#include "HPMaterial.h"
#include "LayerGMesh.h"
#include "MaterialCompleto.h"
#include "MualemTabelado.h"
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
#include <functional>
#include <fstream>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

// TMC, TUnsat e TUnsatHP: no MaterialCompleto.h

/// ids de contorno (os da TriGMesh): -1 base, -2 direita, -3 terreno do pe, -4 crista, -5 esquerda, -6 face
enum EIds { matSolo = 1, base = -1, right = -2, topright = -3, topleft = -4, left = -5, face = -6 };
constexpr REAL gammaW = 9.81;

// ---- o talude da Fig. 2 (H = 10 m a 45 graus): cantos no sentido anti-horario (base esquerda, base direita, terreno
// do pe a direita, pe, crista, crista a esquerda); a crista em x = 30 m, o pe em x = 40 m
const std::vector<std::vector<REAL>> gTalude = {{0, 0}, {70, 0}, {70, 20}, {40, 20}, {30, 30}, {0, 30}};
constexpr REAL xCrista = 30., xPe = 40., yCrista = 30., yPe = 20., xFim = 70.;
static REAL Superficie(REAL x) { return x <= xCrista ? yCrista : x >= xPe ? yPe : yCrista - (x - xCrista); }

// ---- os solos. Os da Tabela 1 do Rahardjo et al. (2007): muda o a de Fredlund-Xing e o k_s; n = m = 1, theta_s = 0,45,
// c' = 10 kPa, phi' = 26 graus e 20 kN/m3 nos tres. Os residuais de Hong Kong de Fredlund & Rahardjo (1993), Sec. 11.3
// (o talude do Ng 1988): a retencao da Fig. 11.83 ajustada a Fredlund-Xing com C(psi) = 1 (retencao/curvas_livro.py:
// erro maximo 0,020 e 0,010 em theta), o k_s da Tab. 11.8 e c', phi' e gamma da Tab. 11.9
struct Solo {
    std::string nome;
    REAL a;                       // kPa
    REAL ks;                      // m/s
    REAL nfx = 1., mfx = 1.;      // os expoentes de Fredlund-Xing
    REAL porosidade = 0.45;       // n = theta_s
    REAL c = 10., phiGraus = 26.; // c' (kPa) e phi' (graus)
    REAL gamma = 20.;             // kN/m3, o mesmo acima e abaixo do nivel d'agua
    std::string descricao = "Rahardjo et al. (2007), Tabela 1";
    REAL Phi() const { return phiGraus * M_PI / 180.; }
};
static const std::vector<Solo> gSolos = {
    {"f10", 10., 1.e-4},
    {"f50", 50., 1.e-5},
    {"f100", 100., 1.e-6},
    {"cdg", 4.77, 7.e-6, 6.32, 0.276, 0.40, 10., 38., 19.6,
     "granito completamente decomposto de Hong Kong, residual (Fredlund e Rahardjo 1993, Sec. 11.3)"},
    {"coluvio", 8.98, 3.e-5, 1.00, 0.723, 0.41, 10., 35., 19.6,
     "coluvio sobre o granito de Hong Kong (Fredlund e Rahardjo 1993, Sec. 11.3)"}};
// o esqueleto elastico (o mesmo em todos os solos); E e nu nao estao no artigo (equilibrio limite) e nao mudam o FS
struct SoloComum {
    REAL E = 2.e4, nu = 0.3;
};

// ---- os graos (o K_s; K = E/[3(1 - 2 nu)] e o do esqueleto do transiente) e as variantes do estudo
struct Grao {
    std::string nome;
    REAL Ks; // kPa; 0: incompressivel (alpha = 1, eta = 0)
    std::string descricao;
};
static const std::vector<Grao> gGraos = {
    {"quartzo", 3.7e7, "quartzo (Mavko et al. 2009)"},
    {"arenito", 8.0e6, "fragmento de arenito com os poros fechados: o K drenado do Berea (Wang 2000, Tab. C.1)"},
    {"organico", 2.9e6, "materia organica: o querogenio (Mavko et al. 2009)"},
    {"caulinita", 1.5e6, "caulinita, a argila dos solos residuais de granito e gnaisse (Mavko et al. 2009)"},
    {"incompressivel", 0., "incompressivel (o artigo)"}};
struct Variante {
    std::string id, grao, chi; // chi: 1, sw ou se
    REAL cw, ca;               // os fatores de q_w . grad p_w / K_w e de q_a . grad p_a / p_abs
    bool estudo;               // uma das 10 do estudo (a lista)
};
static const std::vector<Variante> gVariantes = {
    {"completo", "quartzo", "1", 1., 1., true},  {"sem_w", "quartzo", "1", 0., 1., true},
    {"sem_a", "quartzo", "1", 1., 0., true},     {"sem_wa", "quartzo", "1", 0., 0., true},
    {"sw", "quartzo", "sw", 1., 1., true},       {"sw_sem_wa", "quartzo", "sw", 0., 0., true},
    {"se", "quartzo", "se", 1., 1., true},       {"arenito", "arenito", "1", 1., 1., true},
    {"organico", "organico", "1", 1., 1., true}, {"caulinita", "caulinita", "1", 1., 1., true},
    {"artigo", "incompressivel", "1", 0., 1., false}}; // o modelo (i) do artigo (a verificacao contra o Rahardjo2007)

struct Opcoes {
    Solo solo = gSolos[1];
    REAL I = -1.; // mm/h (< 0: 0,5 k_s, os 18 mm/h do f50)
    std::string modelo = "i"; // iii, ii, i ou iv
    REAL E = SoloComum().E, nu = SoloComum().nu; // o esqueleto elastico dos acoplados
    bool Acoplado() const { return modelo != "iii"; }
    bool ArAtivo() const { return modelo == "i" || modelo == "iv"; }
    bool Plastico() const { return modelo == "iv"; } // iv: o esqueleto elastoplastico no transiente
    ERainModel Modelo() const {
        return ArAtivo() ? ERainModel::ECoupledActiveAir : Acoplado() ? ERainModel::ECoupledPassiveAir
                                                                      : ERainModel::EUncoupled;
    }
    std::vector<REAL> tempos;
    std::string tempos_txt = "6h";
    REAL horas = 48., dt = 0.1;
    int nref = 4;
    REAL fs0 = 0.8; // o F do peso no SRM
    REAL dx = 1., eta0 = 0.003, r = 1.15, etamax = 0.025;
    std::string saida = "rft", gravaMalha;
    bool soTransiente = false;
    std::vector<REAL> campos; // instantes em que grava o campo de p_w e a malha final do fator
    std::vector<REAL> linhas = {20., 35.}; // verticais de controle (x, m): p_w e p_a nos nos delas a cada instante
    REAL linhasDt = 1.;       // > 0: as verticais tambem a cada linhasDt horas (sem o FS), para as historias em P1 e P2
    REAL chuva = 24.;         // a duracao da chuva (h)
    REAL kraMin = 1.e-4;      // o piso de k_ra (o padrao da TPZUnsaturatedHydraulics)
    REAL verboseDesde = -1.;  // >= 0: as iteracoes do Newton do transiente a partir desse instante (h), para diagnostico
    REAL aSolo = -1., ksSolo = -1.; // > 0: no lugar do a e do k_s do solo
    REAL succao = 75.;        // o limite da succao inicial (kPa; o artigo usa 75)
    bool tensoes = true;      // com linhas=: a tensao efetiva nas verticais a cada instante (TensoesLinhas)
    REAL fel = 0.1;           // o F do material quase elastico das tensoes (resistencia / fel)
    bool estado = false;      // o estado do transiente a cada instante (GravaEstado)
    bool camposTodos = false; // campos=todos: o campo e a malha do fator em todos os instantes do tempos=
    // as hipoteses do artigo (os padroes sao os dele)
    std::string retencao = "fx";   // fx (Fredlund-Xing) ou vg (van Genuchten, com avg e nvg)
    REAL avg = -1., nvg = -1.;     // van Genuchten: alpha (1/kPa) e n
    std::string krw = "potencia";  // potencia (k_s S_e^4) ou mualem (Mualem-van Genuchten tabelado)
    std::string kra = "bc";        // bc (Brooks-Corey) ou mualem (Mualem-van Genuchten do ar)
    REAL vgTab = 1.e-3;            // o teto S_e = 1 - eps do Mualem tabelado
    REAL phib = -1.;               // graus (< 0: o phi' do solo, chi = 1)
    bool mistura = false;          // peso (1 - n) gamma_s + n S_w gamma_w
    REAL gamas = -1.;              // gamma_s (kN/m3; < 0: o que da 20 kN/m3 saturado)
    bool chuvaVertical = false;    // a chuva por metro de projecao horizontal
    std::string rotulo;            // acrescentado ao prefixo
    // a formulacao: a variante (o grao, o chi e os fatores c_w e c_a dos termos do gradiente da massa especifica)
    std::string variante = "completo";
    std::string grao = "quartzo";
    REAL Ks = -1.;         // kPa; >= 0: no lugar do K_s do grao (0: incompressivel)
    std::string chi = "1"; // 1 (tan(phi^b)/tan(phi'), com phib), sw ou se
    REAL cw = 1., ca = 1.; // c_w e c_a
    REAL KsEfetivo() const {
        if (Ks >= 0.) return Ks;
        for (const Grao &g : gGraos)
            if (g.nome == grao) return g.Ks;
        return 0.;
    }
    REAL KEsqueleto() const { return E / (3. * (1. - 2. * nu)); } // o K do esqueleto elastico do transiente
};

// as hipoteses que o Material le (o fator e o transiente usam o mesmo material); preenchidas no main
static Opcoes gHip;
static TabelaVG gTabVG; // o k_r de Mualem tabelado (krw=mualem)

static std::vector<REAL> Lista(const std::string &s) {
    std::vector<REAL> v;
    std::stringstream ss(s);
    for (std::string t; std::getline(ss, t, ',');) v.push_back(std::stod(t));
    return v;
}

static Opcoes LeOpcoes(int argc, char **argv) {
    Opcoes op;
    for (int i = 1; i < argc; i++) { // a variante primeiro: as outras opcoes mudam o que ela da
        const std::string s = argv[i];
        if (s.rfind("variante=", 0) != 0) continue;
        op.variante = s.substr(9);
        bool achou = false;
        for (const Variante &v : gVariantes)
            if (v.id == op.variante) op.grao = v.grao, op.chi = v.chi, op.cw = v.cw, op.ca = v.ca, achou = true;
        if (!achou) {
            std::fprintf(stderr, "variante desconhecida: %s\n", op.variante.c_str());
            std::exit(1);
        }
    }
    for (int i = 1; i < argc; i++) {
        const std::string s = argv[i];
        const size_t eq = s.find('=');
        const std::string k = s.substr(0, eq), v = eq == std::string::npos ? "" : s.substr(eq + 1);
        bool ok = true;
        if (k == "variante") ok = true;
        else if (k == "grao") {
            ok = false;
            for (const Grao &g : gGraos)
                if (g.nome == v) op.grao = v, ok = true;
        } else if (k == "Ks") op.Ks = std::stod(v), ok = op.Ks >= 0.;
        else if (k == "termo_w") op.cw = std::stod(v);
        else if (k == "termo_a") op.ca = std::stod(v);
        else if (k == "solo") {
            ok = false;
            for (const Solo &so : gSolos)
                if (so.nome == v) op.solo = so, ok = true;
        } else if (k == "I") op.I = std::stod(v);
        else if (k == "modelo") op.modelo = v, ok = v == "iii" || v == "ii" || v == "i" || v == "iv";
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
        else if (k == "grava_malha") op.gravaMalha = v;
        else if (k == "so_transiente") op.soTransiente = std::stoi(v) != 0;
        else if (k == "campos") v == "todos" ? void(op.camposTodos = true) : void(op.campos = Lista(v));
        else if (k == "linhas") op.linhas = Lista(v);
        else if (k == "linhas_dt") op.linhasDt = std::stod(v), ok = op.linhasDt >= 0.;
        else if (k == "tensoes") op.tensoes = std::stoi(v) != 0;
        else if (k == "tensoes_fel") op.fel = std::stod(v), ok = op.fel > 0.;
        else if (k == "estado") op.estado = std::stoi(v) != 0;
        else if (k == "chuva") op.chuva = std::stod(v), ok = op.chuva > 0.;
        else if (k == "kramin") op.kraMin = std::stod(v), ok = op.kraMin > 0. && op.kraMin < 1.;
        else if (k == "newton_verbose") op.verboseDesde = std::stod(v), ok = op.verboseDesde >= 0.;
        else if (k == "a") op.aSolo = std::stod(v), ok = op.aSolo > 0.;
        else if (k == "ks") op.ksSolo = std::stod(v), ok = op.ksSolo > 0.;
        else if (k == "succao") op.succao = std::stod(v), ok = op.succao > 0.;
        else if (k == "retencao") op.retencao = v, ok = v == "fx" || v == "vg";
        else if (k == "avg") op.avg = std::stod(v), ok = op.avg > 0.;
        else if (k == "nvg") op.nvg = std::stod(v), ok = op.nvg > 1.;
        else if (k == "krw") op.krw = v, ok = v == "potencia" || v == "mualem";
        else if (k == "kra") op.kra = v, ok = v == "bc" || v == "mualem";
        else if (k == "vg_tab") op.vgTab = std::stod(v), ok = op.vgTab >= 1.e-5 && op.vgTab <= 0.1;
        else if (k == "chi") op.chi = v, ok = v == "1" || v == "sw" || v == "se";
        else if (k == "phib") op.phib = std::stod(v), ok = op.phib > 0.;
        else if (k == "gama") op.mistura = v == "mistura", ok = v == "mistura" || v == "constante";
        else if (k == "gamas") op.gamas = std::stod(v), ok = op.gamas > 0.;
        else if (k == "chuva_vertical") op.chuvaVertical = std::stoi(v) != 0;
        else if (k == "rotulo") op.rotulo = v, ok = !v.empty();
        else ok = false;
        if (!ok) {
            std::fprintf(stderr, "opcao invalida: %s\n", argv[i]);
            std::exit(1);
        }
    }
    if (op.aSolo > 0. || op.ksSolo > 0.) { // um solo fora da Tabela 1: o a e o k_s dados, o resto igual
        if (op.aSolo > 0.) op.solo.a = op.aSolo;
        if (op.ksSolo > 0.) op.solo.ks = op.ksSolo;
        char nm[64];
        std::snprintf(nm, sizeof nm, "a%g_ks%g", op.solo.a, op.solo.ks);
        op.solo.nome = nm;
    }
    if (op.I < 0.) op.I = 0.5 * op.solo.ks * 3.6e6;
    if (op.phib < 0.) op.phib = op.solo.phiGraus;
    if (op.phib > op.solo.phiGraus) {
        std::fprintf(stderr, "phib = %g maior que o phi' do solo (%g graus)\n", op.phib, op.solo.phiGraus);
        std::exit(1);
    }
    if (op.retencao == "vg" && !(op.avg > 0. && op.nvg > 1.)) {
        std::fprintf(stderr, "retencao=vg: de avg (1/kPa) e nvg (> 1)\n");
        std::exit(1);
    }
    if ((op.krw == "mualem" || op.kra == "mualem") && op.retencao != "vg") {
        std::fprintf(stderr, "krw=mualem e kra=mualem usam o n do van Genuchten: retencao=vg avg=... nvg=...\n");
        std::exit(1);
    }
    if (op.gamas < 0.) // o gamma do solo saturado
        op.gamas = (op.solo.gamma - op.solo.porosidade * 9.81) / (1. - op.solo.porosidade);
    if (op.tempos_txt == "artigo") op.tempos = {0, 1, 2, 3, 6, 12, 24, 28, 32, 40, 48};
    else if (op.tempos_txt.back() == 'h') {
        const REAL k = std::stod(op.tempos_txt.substr(0, op.tempos_txt.size() - 1));
        for (int i = 0; i * k <= op.horas + 1.e-9; i++) op.tempos.push_back(i * k);
    } else op.tempos = Lista(op.tempos_txt);
    op.tempos.erase(std::remove_if(op.tempos.begin(), op.tempos.end(), [&](REAL t) { return t > op.horas + 1.e-9; }),
                    op.tempos.end());
    return op;
}

// ---- 1. as malhas
// transiente: camadas que seguem o terreno (LayerGMesh), colunas a cada dx m passando pela crista e pelo pe, camadas em
// fracoes da altura de cada coluna, finas junto a superficie (a primeira com eta0) e crescendo na razao r ate etamax
static TPZGeoMesh *MalhaTransiente(REAL dx, REAL eta0, REAL r, REAL etamax) {
    LayerGMeshData d;
    d.superficie = {{0., yCrista}, {xCrista, yCrista}, {xPe, yPe}, {xFim, yPe}};
    d.idSuperficie = {topleft, face, topright};
    d.idMaterial = matSolo, d.idBase = base, d.idEsquerda = left, d.idDireita = right;
    // colunas: cada trecho (0-30, 30-40, 40-70) em partes de ~dx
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

// fator: a malha inicial do rahardjo.cpp (TriGMesh com 1 divisao uniforme: lados de ~5 m), refinada depois pelo
// indicador plastico
TPZGeoMesh *TriGMesh(const std::vector<std::vector<REAL>> &points, int ref);

// ---- 2. o material (o MaterialRahardjo do rahardjo.cpp): Mohr-Coulomb associado; Fredlund-Xing com C(psi) = 1, n = m
// = 1 e theta_s = 0,45; k_w = k_s Theta^4; ar passivo; chi = tan(phi^b)/tan(phi') = 1 (a parcela da succao da Eq. 5 do
// artigo); sem acoplamento: no transiente so a agua percola (esqueleto parado) e no fator as pressoes ficam congeladas
// as leis hidraulicas (retencao, k_rw e k_ra) das opcoes
static TPZUnsaturatedHydraulics Hidraulica(const RainData &r, REAL kraMin = 1.e-4) {
    TPZUnsaturatedHydraulics h;
    if (gHip.retencao == "vg") { // as hipoteses (retencao=vg, krw=, kra=): os padroes sao os do artigo
        h.fRetention = TPZUnsaturatedHydraulics::EVanGenuchten;
        h.fAVG = gHip.avg, h.fBVG = gHip.nvg, h.fSwr = 0.;
    } else {
        h.fRetention = TPZUnsaturatedHydraulics::EFredlundXing;
        h.fA = r.aFX, h.fN = r.nFX, h.fM = r.mFX;
    }
    h.fKrw = TPZUnsaturatedHydraulics::EPowerLaw;
    h.fPower = r.power;
    if (gHip.krw == "mualem") UsaTabela(h, gTabVG); // Mualem-van Genuchten tabelado ate S_e = 1 - eps
    h.fKra = gHip.kra == "mualem" ? TPZUnsaturatedHydraulics::EMualemAir
                                  : TPZUnsaturatedHydraulics::EBrooksCorey; // o ar fica passivo nos modelos iii e ii
    h.fKraMin = kraMin;                               // o piso de k_ra (so conta no i)
    return h;
}

template <class M = TUnsatHP>
static M *Material(const RainData &r, REAL kraMin = 1.e-4) {
    const SoloComum s;
    const Solo &so = gHip.solo; // c', phi' e gamma
    TPZElasticResponse ER;
    ER.SetEngineeringData(s.E, s.nu);
    auto *mat = new M(matSolo);
    mat->SetPlasticModel(TMC(TPZYCMohrCoulombPV2(so.Phi(), so.Phi(), so.c, ER), ER));
    mat->SetHydraulics(Hidraulica(r, kraMin));
    if (gHip.chi == "sw") mat->SetBishop(TUnsat::EChiSaturation);
    else if (gHip.chi == "se") mat->SetBishop(TUnsat::EChiEffective);
    else mat->SetBishop(TUnsat::EChiConstant, std::tan(r.phib) / std::tan(so.Phi()));
    mat->SetPorosity(r.n);
    mat->SetBiot(1., 0.);
    mat->SetWaterBulkModulus(r.Kw);
    mat->SetConductivity(r.ks, gammaW, 1.e-3 / 1.8e-5);
    mat->SetAir(1.2 * 9.81e-3, 101.325);
    if (gHip.mistura) mat->SetUnitWeightMixture(gHip.gamas);
    else mat->SetUnitWeight(so.gamma);
    mat->SetLumpedStorage(true);
    mat->SetHydroMechanicalCoupling(false);
    return mat;
}

// o material da malha do transiente: no iii, o Material (o esqueleto fica parado: a resistencia nao entra); nos
// acoplados, o acoplamento das equacoes de massa ligado e o esqueleto elastico (o mesmo Mohr-Coulomb com c' = 1e9: a
// projecao e sempre a elastica)
static TUnsatHP *MaterialTransiente(const RainData &r, const Opcoes &op) {
    TUnsatCompleto *mat = Material<TUnsatCompleto>(r, op.kraMin);
    mat->SetDensityGradientTerms(op.cw, op.ca); // os termos do gradiente da massa especifica da agua e do ar
    if (!op.Acoplado()) return mat;
    if (!op.Plastico()) { // i e ii: o esqueleto elastico; iv: fica o Mohr-Coulomb do solo (o do fator)
        TPZElasticResponse ER;
        ER.SetEngineeringData(op.E, op.nu);
        const REAL phi = op.solo.Phi();
        mat->SetPlasticModel(TMC(TPZYCMohrCoulombPV2(phi, phi, 1.e9, ER), ER));
    }
    mat->SetHydroMechanicalCoupling(true); // os termos S_pi alfa d(eps_v) nas equacoes de massa
    // os graos: alpha = 1 - K/K_s (no equilibrio e nas equacoes de massa) e eta = (alpha - n)/K_s, com o K do esqueleto
    // elastico do transiente; K_s = 0: incompressivel (alpha = 1, eta = 0, o artigo)
    const REAL Ks = op.KsEfetivo();
    if (Ks > 0.) mat->SetBiot(1. - op.KEsqueleto() / Ks, Ks);
    return mat;
}

// u: base engastada, laterais presas so em x
static void Apoios(UnsatModel<TUnsatHP> &m) {
    m.AddDirichletBC(right, TUnsat::EDirichletU, 0, {0});
    m.AddDirichletBC(left, TUnsat::EDirichletU, 0, {0});
    m.AddDirichletBC(base, TUnsat::EDirichletU, 0, {0, 1});
}

// ---- 3. o fator (o FatorAdaptativo do rahardjo.cpp): SRM com as pressoes p_w do transiente (uma por no da malha
// dele), refinamento adaptativo refeito do zero a cada instante: TriGMesh(1) e nref niveis em h (marcados:
// sqrt(J2(eps_p)) >= 0,1 do maior). niveis: o FS de cada nivel; pa: p_a nos nos do transiente (ar ativo; vazio: 0)
static REAL Fator(const RainData &r, const PointLocator &loc, const std::vector<REAL> &pw, const std::vector<REAL> &pa,
                  REAL fs0, int nref, std::vector<REAL> &niveis, const std::string &arqMalha = "") {
    TPZGeoMesh *g = TriGMesh(gTalude, 1);
    std::unique_ptr<UnsatModel<TUnsatHP>> m;
    std::unique_ptr<UnsatAnalysis<TUnsatHP>> a;
    REAL fs = 0.;
    niveis.clear();
    for (int k = 0;; k++) {
        a.reset(); // a analise antes do modelo (ela aponta para ele)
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
        const std::vector<REAL> ind = a->PlasticIndicator();
        if (k == nref) {
            if (!arqMalha.empty()) { // a malha final do fator com o indicador plastico de cada triangulo
                std::ofstream f(arqMalha);
                f << "x1,y1,x2,y2,x3,y3,sqrtJ2_eps_p\n";
                for (TPZGeoEl *gel : g->ElementVec()) {
                    if (!gel || gel->Dimension() != 2 || gel->HasSubElement() || gel->NCornerNodes() != 3) continue;
                    for (int i = 0; i < 3; i++)
                        f << gel->NodePtr(i)->Coord(0) << "," << gel->NodePtr(i)->Coord(1) << ",";
                    f << ind[gel->Index()] << "\n";
                }
            }
            break;
        }
        const REAL vmax = *std::max_element(ind.begin(), ind.end());
        std::set<int64_t> marcados;
        for (TPZGeoEl *gel : g->ElementVec())
            if (gel && gel->Dimension() == 2 && ind[gel->Index()] >= 0.1 * vmax) marcados.insert(gel->Index());
        std::vector<int64_t> pai;
        g = m->RefinedGeoMesh(marcados, pai);
    }
    return fs;
}

// ---- 3b. tensoes=1 (com linhas=): a tensao efetiva nas verticais de controle a cada instante, para o Phi1 de
// Mohr-Coulomb da figura do artigo. Nos i, ii e iii, o equilibrio com o peso todo e as pressoes do instante congeladas
// (como no fator), refeito do zero a cada instante num material quase elastico: a resistencia dividida por fel (0,1:
// c' x 10 e tan(phi') x 10; se algum ponto plastifica, o numero de triangulos sai no terminal), numa outra copia da
// malha do transiente. No iv, a tensao da memoria do proprio transiente (o esqueleto elastoplastico). As verticais de
// controle sao lados de triangulos da malha do transiente. Em cada triangulo com um lado numa vertical, a tensao (linear
// no triangulo no caso elastico: u quadratico) sai dos pontos de integracao por minimos quadrados em 1, x, y e e
// avaliada nas pontas e no meio do lado; a media dos triangulos dos dois lados vai para <prefixo>_tensoes.csv:
// t_h,x,y,sxx,syy,szz,sxy (a tensao efetiva de Bishop da memoria, kPa, tracao positiva; com chi = 1, sigma + p_w), p_w,
// p_a no ponto, dep, o maior sqrt(J2) da deformacao plastica desde o estado inicial dos triangulos do ponto, e plast, 1
// se algum deles plastifica agora. O Phi1 (com c' e phi' do solo) e calculado no script da figura
// a memoria dos pontos de integracao do material (uma copia guarda o estado de referencia)
using TMemoria = std::decay_t<decltype(*std::declval<TUnsatHP &>().GetMemory())>;

// o indicador plastico de um ponto: sqrt(J2) da deformacao plastica desde a referencia (no acoplado, o estado inicial:
// depois do geostatico a memoria guarda eps_p - eps_t, ResetDisplacementReference) e se o ponto plastifica agora (o
// tipo do retorno do ultimo passo aceito, m_m_type != 0)
static REAL DeformacaoPlastica(const TPZUnsaturatedMem &m, const TPZUnsaturatedMem &ref) {
    TPZTensor<REAL> ep = m.m_elastoplastic_state.m_eps_p;
    ep -= ref.m_elastoplastic_state.m_eps_p;
    ep.XY() *= 0.5; // a memoria guarda o cisalhamento de engenharia
    ep.XZ() *= 0.5;
    ep.YZ() *= 0.5;
    return std::sqrt(std::max<REAL>(ep.J2(), 0.));
}

class TensoesLinhas {
public:
    // i, ii e iii: o equilibrio quase elastico num modelo proprio, refeito a cada instante
    TensoesLinhas(const RainData &r, const Opcoes &op, const PointLocator &loc)
        : fLoc(loc), fFel(op.fel), fLinhas(op.linhas) {
        fModelo = std::make_unique<UnsatModel<TUnsatHP>>();
        fModelo->SetGeoMesh(MalhaTransiente(op.dx, op.eta0, op.r, op.etamax)); // o ~UnsatModel apaga
        Apoios(*fModelo);
        fModelo->SetMaterial(Material(r));
        fModelo->CreateCompMesh({{2, 2}, {1, 1}, {1, 1}});
        fAnalise = std::make_unique<UnsatAnalysis<TUnsatHP>>(*fModelo);
        TUnsatHP *mat = fModelo->Material();
        fAnalise->SetLoadFactorFunction([mat](REAL l) { mat->SetGravityFactor(l); }, false);
        fAnalise->SetStrengthReductionFunction([mat](REAL F) { mat->PlasticModel().SetStrengthReductionFactor(F); });
        fPartida = std::make_unique<TMemoria>(*mat->GetMemory()); // sem tensoes
        fM = fModelo.get();
        fRef = fPartida.get();
        ColetaLados();
        std::printf("  tensoes nas verticais: equilibrio quase elastico (%zu lados de triangulos, %lld equacoes, "
                    "resistencia / %g)\n", fLados.size(), (long long)fModelo->CompMesh()->NEquations(), fFel);
    }
    // iv: a tensao da memoria do proprio transiente, sem resolver nada; ref: a memoria do estado inicial
    TensoesLinhas(UnsatModel<TUnsatHP> &transiente, const TMemoria &ref, const Opcoes &op, const PointLocator &loc)
        : fLoc(loc), fFel(op.fel), fLinhas(op.linhas), fM(&transiente), fRef(&ref) {
        ColetaLados();
        std::printf("  tensoes nas verticais: as do transiente (%zu lados de triangulos)\n", fLados.size());
    }
    ~TensoesLinhas() {
        fAnalise.reset(); // a analise antes do modelo (ela aponta para ele); o modelo apaga a malha geometrica
        fModelo.reset();
    }

    void Avalia(REAL t, const std::vector<REAL> &pw, const std::vector<REAL> &pa, std::ostream &out) {
        if (fModelo && !Resolve(t, pw, pa)) return;
        std::vector<std::map<int64_t, std::pair<std::array<REAL, 6>, int>>> soma(fLinhas.size());
        for (const Lado &l : fLados) {
            std::array<std::array<REAL, 3>, 4> c;
            REAL dep = 0., plast = 0.;
            if (!Ajuste(l.cel, c, dep, plast)) continue;
            for (REAL y : {l.y0, 0.5 * (l.y0 + l.y1), l.y1}) {
                auto &[sm, n] = soma[l.k][std::llround(y * 1.e6)];
                for (int q = 0; q < 4; q++) sm[q] += c[q][0] + c[q][1] * fLinhas[l.k] + c[q][2] * y;
                sm[4] = std::max(sm[4], dep);
                sm[5] = std::max(sm[5], plast);
                n++;
            }
        }
        for (size_t k = 0; k < fLinhas.size(); k++)
            for (const auto &[chave, v] : soma[k]) {
                const REAL y = REAL(chave) * 1.e-6, xc = fLinhas[k];
                out << t << "," << xc << "," << y;
                for (int q = 0; q < 4; q++) out << "," << v.first[q] / v.second;
                out << "," << fLoc.Interpolate(xc, y, pw) << "," << (pa.empty() ? 0. : fLoc.Interpolate(xc, y, pa)) << ","
                    << v.first[4] << "," << v.first[5] << "\n";
            }
    }

private:
    struct Lado {
        int k;          // a vertical
        TPZCompEl *cel; // o triangulo
        REAL y0, y1;    // as pontas do lado na vertical
    };
    // o equilibrio quase elastico do instante, do estado sem tensoes
    bool Resolve(REAL t, const std::vector<REAL> &pw, const std::vector<REAL> &pa) {
        TUnsatHP *mat = fModelo->Material();
        *mat->GetMemory() = *fPartida;
        fAnalise->SetFrozenPressures([&](int espaco, const TPZVec<REAL> &x) {
            if (espaco == 2 && !pa.empty()) return fLoc.Interpolate(x[0], x[1], pa);
            return espaco == 1 ? fLoc.Interpolate(x[0], x[1], pw) : 0.;
        });
        mat->PlasticModel().SetStrengthReductionFactor(fFel);
        TPZFMatrix<STATE> x(fModelo->CompMesh()->NEquations(), 1, 0.);
        int it = 0;
        if (!fAnalise->Newton(x, 1., it)) {
            std::printf("  tensoes: o equilibrio nao convergiu em t = %g h\n", t);
            return false;
        }
        fAnalise->AcceptSolution();
        // plastico: sqrt(J2(eps_p)) acima de 1e-9 (o elastico deixa so arredondamento, perto de 1e-16)
        const std::vector<REAL> ind = fAnalise->PlasticIndicator();
        const long npl = long(std::count_if(ind.begin(), ind.end(), [](REAL v) { return v > 1.e-9; }));
        const REAL vmax = ind.empty() ? 0. : *std::max_element(ind.begin(), ind.end());
        if (npl) std::printf("  tensoes: %ld triangulos plasticos em t = %g h (sqrt(J2(eps_p)) ate %.3g)\n", npl, t, vmax);
        else if (t == 0.) std::printf("  tensoes: elastico (sqrt(J2(eps_p)) ate %.3g)\n", vmax);
        return true;
    }
    // os triangulos do modelo com um lado numa vertical
    void ColetaLados() {
        TUnsatHP *mat = fM->Material();
        for (TPZCompEl *cel : fM->CompMesh()->ElementVec()) {
            if (!cel || !cel->Reference() || cel->Reference()->MaterialId() != mat->Id()) continue;
            TPZGeoEl *gel = cel->Reference();
            if (gel->Dimension() != 2 || gel->NCornerNodes() != 3) continue;
            for (int k = 0; k < int(fLinhas.size()); k++) {
                std::vector<REAL> ys;
                for (int i = 0; i < 3; i++)
                    if (std::abs(gel->NodePtr(i)->Coord(0) - fLinhas[k]) < 1.e-6) ys.push_back(gel->NodePtr(i)->Coord(1));
                if (ys.size() == 2) fLados.push_back({k, cel, std::min(ys[0], ys[1]), std::max(ys[0], ys[1])});
            }
        }
    }
    // a tensao do triangulo, linear, pelos pontos de integracao (minimos quadrados): c[q] = coeficientes de 1, x, y de
    // sxx, syy, szz, sxy; dep: o maior sqrt(J2) da deformacao plastica desde a referencia; plast: 1 se algum ponto
    // plastifica agora
    bool Ajuste(TPZCompEl *cel, std::array<std::array<REAL, 3>, 4> &c, REAL &dep, REAL &plast) {
        TUnsatHP *mat = fM->Material();
        const TPZIntPoints &regra = cel->GetIntegrationRule();
        TPZManVector<int64_t> mem;
        cel->GetMemoryIndices(mem);
        const int np = regra.NPoints();
        if (np < 3 || int(mem.size()) != np) return false;
        REAL A[3][7] = {}; // [A^T A | A^T b] com as 4 componentes
        TPZManVector<REAL, 3> qsi(2, 0.), X(3, 0.);
        REAL w;
        dep = plast = 0.;
        for (int ip = 0; ip < np; ip++) {
            regra.Point(ip, qsi, w);
            cel->Reference()->X(qsi, X);
            const TPZUnsaturatedMem &mi = mat->MemItem(mem[ip]);
            TPZTensor<REAL> s = mi.m_sigma;
            dep = std::max(dep, DeformacaoPlastica(mi, (*fRef)[mem[ip]]));
            if (mi.m_elastoplastic_state.m_m_type != 0) plast = 1.;
            const REAL f[3] = {1., X[0], X[1]}, v[4] = {s.XX(), s.YY(), s.ZZ(), s.XY()};
            for (int i = 0; i < 3; i++) {
                for (int j = 0; j < 3; j++) A[i][j] += f[i] * f[j];
                for (int q = 0; q < 4; q++) A[i][3 + q] += f[i] * v[q];
            }
        }
        for (int i = 0; i < 3; i++) { // Gauss com pivo parcial
            int p = i;
            for (int j = i + 1; j < 3; j++)
                if (std::abs(A[j][i]) > std::abs(A[p][i])) p = j;
            if (std::abs(A[p][i]) < 1.e-14) return false;
            for (int j = 0; j < 7; j++) std::swap(A[i][j], A[p][j]);
            for (int j = 0; j < 3; j++) {
                if (j == i) continue;
                const REAL m = A[j][i] / A[i][i];
                for (int q = i; q < 7; q++) A[j][q] -= m * A[i][q];
            }
        }
        for (int q = 0; q < 4; q++)
            for (int i = 0; i < 3; i++) c[q][i] = A[i][3 + q] / A[i][i];
        return true;
    }
    std::unique_ptr<UnsatModel<TUnsatHP>> fModelo;     // o modelo proprio (i, ii e iii); vazio no iv
    std::unique_ptr<UnsatAnalysis<TUnsatHP>> fAnalise; // a analise do modelo proprio
    std::unique_ptr<TMemoria> fPartida;
    const PointLocator &fLoc;
    REAL fFel;
    std::vector<REAL> fLinhas;
    UnsatModel<TUnsatHP> *fM = nullptr; // o modelo de onde vem a tensao: o proprio ou o do transiente
    const TMemoria *fRef = nullptr;     // a memoria de referencia da deformacao plastica
    std::vector<Lado> fLados;
};

// ---- 3c. estado=1: o estado do transiente no instante, em <prefixo>_estado_<t>h.csv, um triangulo da malha do
// transiente por linha: os vertices (x, y) com p_w, p_a e o deslocamento desde o estado geostatico (u_x, u_y; zero no
// iii), e do elemento a media da tensao efetiva dos pontos de integracao (sxx, syy, szz, sxy; kPa, tracao positiva; zero
// no iii), o maior sqrt(J2) da deformacao plastica desde o estado inicial (dep), a fracao dos pontos que plastificam
// agora (plast) e a media de S_w (sw, da memoria); ref: a memoria do estado inicial
static void GravaEstado(UnsatModel<TUnsatHP> &mT, TPZUnsatAnalysis &aT, const TMemoria &ref, const std::vector<REAL> &pw,
                        const std::vector<REAL> &pa, const std::string &arq) {
    std::ofstream f(arq);
    f << "x1,y1,x2,y2,x3,y3,pw1,pw2,pw3,pa1,pa2,pa3,ux1,uy1,ux2,uy2,ux3,uy3,sxx,syy,szz,sxy,dep,plast,sw\n";
    TUnsatHP *mat = mT.Material();
    const auto &du = aT.DispEq();
    for (TPZCompEl *cel : mT.CompMesh()->ElementVec()) {
        if (!cel || !cel->Reference() || cel->Reference()->MaterialId() != mat->Id()) continue;
        TPZGeoEl *gel = cel->Reference();
        if (gel->Dimension() != 2 || gel->NCornerNodes() != 3) continue;
        int64_t no[3];
        for (int i = 0; i < 3; i++) no[i] = gel->NodeIndex(i);
        for (int i = 0; i < 3; i++) f << (i ? "," : "") << gel->NodePtr(i)->Coord(0) << "," << gel->NodePtr(i)->Coord(1);
        for (int i = 0; i < 3; i++) f << "," << pw[no[i]];
        for (int i = 0; i < 3; i++) f << "," << (pa.empty() ? 0. : pa[no[i]]);
        for (int i = 0; i < 3; i++) {
            const auto it = du.find(no[i]);
            f << "," << (it == du.end() ? 0. : aT.X().GetVal(it->second, 0)) << ","
              << (it == du.end() ? 0. : aT.X().GetVal(it->second + 1, 0));
        }
        TPZManVector<int64_t> mem;
        cel->GetMemoryIndices(mem);
        REAL sm[4] = {0., 0., 0., 0.}, dep = 0., plast = 0., sw = 0.;
        int n = 0;
        for (int64_t im : mem) {
            if (im < 0) continue;
            const TPZUnsaturatedMem &mi = mat->MemItem(im);
            TPZTensor<REAL> sg = mi.m_sigma;
            sm[0] += sg.XX(), sm[1] += sg.YY(), sm[2] += sg.ZZ(), sm[3] += sg.XY();
            dep = std::max(dep, DeformacaoPlastica(mi, ref[im]));
            plast += mi.m_elastoplastic_state.m_m_type != 0 ? 1. : 0.;
            sw += mi.fS;
            n++;
        }
        for (int q = 0; q < 4; q++) f << "," << (n ? sm[q] / n : 0.);
        f << "," << dep << "," << (n ? plast / n : 0.) << "," << (n ? sw / n : 1.) << "\n";
    }
}

// ---- 4. o nivel d'agua na abscissa x: o topo da zona saturada que vem da base (subindo, o primeiro p_w < 0); a
// superficie se p_w >= 0 ate ela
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
// a categoria da Tabela 3 do artigo: I, o nivel chega a crista; II, ao meio da face; III, ao pe; IV, nao chega
static std::string Categoria(REAL nCrista, REAL nMeio, REAL nPe) {
    const REAL tol = 0.05; // m
    if (nCrista >= yCrista - tol) return "I";
    if (nMeio >= 0.5 * (yCrista + yPe) - tol) return "II";
    if (nPe >= yPe - tol) return "III";
    return "IV";
}

// os triangulos de uma malha (x1,y1,x2,y2,x3,y3 por linha), para a figura do relatorio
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

// o prefixo dos arquivos de saida: <saida>_<variante>[_<rotulo>]
static std::string Prefixo(const Opcoes &op) {
    return op.saida + "_" + op.variante + (op.rotulo.empty() ? "" : "_" + op.rotulo);
}

// a maior p_a com ar livre: S_a >= 0,1 % (na zona saturada o p_a e so a variavel do sistema, sem ar) e fora das
// laterais (no topo do trecho com p_w fixa, a p_w presa ao nivel inicial deixa p_a > p_w sem que haja ar ali)
static REAL PaLivre(const TPZUnsaturatedHydraulics &h, TPZGeoMesh *gm, const std::vector<REAL> &pw,
                    const std::vector<REAL> &pa) {
    REAL m = 0.;
    for (size_t i = 0; i < pa.size() && i < pw.size() && int64_t(i) < gm->NNodes(); i++) {
        const REAL x = gm->NodeVec()[i].Coord(0);
        if (x < 1.e-6 || x > xFim - 1.e-6 || pa[i] <= pw[i]) continue;
        REAL S, G;
        h.Retention(pa[i] - pw[i], S, G);
        if (1. - S >= 1.e-3) m = std::max(m, pa[i]);
    }
    return m;
}

// ---- 6. verificacao: os testes do codigo novo (o TUnsatCompleto) em faixas pequenas, com u todo preso
// a faixa [0, L] x [0, H] em triangulos (LayerGMesh: nx colunas e ny camadas); o topo com o id da crista
static TPZGeoMesh *Faixa(REAL L, REAL H, int nx, int ny) {
    LayerGMeshData d;
    d.superficie = {{0., H}, {L, H}};
    d.idSuperficie = {topleft};
    d.idMaterial = matSolo, d.idBase = base, d.idEsquerda = left, d.idDireita = right;
    for (int i = 0; i <= nx; i++) d.xs.push_back(L * i / nx);
    for (int j = 0; j <= ny; j++) d.eta.push_back(REAL(j) / ny);
    d.quadrilateros = false;
    return LayerGMesh(d);
}

// o problema numa faixa: o TUnsatCompleto do solo f50 com c_w, c_a e K_w dados, com ou sem gravidade; LU sequencial
struct ProblemaFaixa {
    UnsatModel<TUnsatHP> m;
    std::unique_ptr<TPZUnsatAnalysis> an; // destruida antes do modelo (ordem inversa da declaracao)
    ProblemaFaixa(REAL L, REAL H, int nx, int ny, REAL cw, REAL ca, REAL Kw, bool gravidade) {
        const RainData r;
        m.SetGeoMesh(Faixa(L, H, nx, ny));
        Apoios(m);
        TUnsatCompleto *mat = Material<TUnsatCompleto>(r);
        mat->SetDensityGradientTerms(cw, ca);
        mat->SetWaterBulkModulus(Kw);
        if (!gravidade) mat->SetGravityDirection(TPZManVector<REAL, 3>(3, 0.));
        m.SetMaterial(mat);
        m.CreateCompMesh({{2, 2}, {1, 1}, {1, 1}});
        an = std::make_unique<TPZUnsatAnalysis>(m.CompMesh(), std::map<int, std::array<bool, 2>>{{base, {true, true}}});
        TPZSpStructMatrix<STATE> sm(m.CompMesh());
        sm.SetNumThreads(0);
        an->SetStructuralMatrix(sm);
        TPZStepSolver<STATE> solver;
        solver.SetDirect(ELU);
        an->SetSolver(solver);
    }
};

// a solucao permanente (dt = 1e12 s: o armazenamento some diante da conducao), com u todo preso e as pressoes de fixed;
// chute(espaco, x): o ponto de partida (espaco 1: p_w; 2: p_a)
static bool Permanente(ProblemaFaixa &P, const std::function<REAL(int, REAL)> &chute, std::map<int64_t, REAL> fixed) {
    TPZUnsatAnalysis &an = *P.an;
    TPZFMatrix<STATE> &X = an.X();
    for (const auto &[no, eq] : an.WaterEq()) X(eq, 0) = chute(1, an.Coord(no, 0));
    for (const auto &[no, eq] : an.AirEq()) X(eq, 0) = chute(2, an.Coord(no, 0));
    an.Restore();
    an.Accept();
    for (const auto &[eq, v] : an.AllDisplacements(X)) fixed[eq] = v;
    if (!an.Solve(1.e12, fixed, {}, false).conv) return false;
    an.Accept();
    return true;
}

// os erros de uma coluna: nos (o maior |p - exata| nos nos) e media (o maior erro da media dos nos de mesmo x). A faixa
// de triangulos com diagonais alternadas tem um modo xadrez entre os nos de cima e de baixo (de ordem h: o termo novo
// integrado com N_j pesa diferente nos dois nos de cada lado vertical) que a media de cada vertical cancela; ela converge
// com h^2
static void ErrosColuna(TPZUnsatAnalysis &an, const std::map<int64_t, int64_t> &eqs, const std::function<REAL(REAL)> &exata,
                        REAL &erroNo, REAL &erroMedia) {
    std::map<int64_t, std::pair<REAL, int>> media; // x (um) -> soma, n
    erroNo = erroMedia = 0.;
    for (const auto &[no, eq] : eqs) {
        const REAL x = an.Coord(no, 0), p = an.X().GetVal(eq, 0);
        erroNo = std::max(erroNo, std::abs(p - exata(x)));
        auto &[sm, n] = media[std::llround(x * 1.e6)];
        sm += p, n++;
    }
    for (const auto &[x, v] : media) erroMedia = std::max(erroMedia, std::abs(v.first / v.second - exata(x * 1.e-6)));
}

// diagnostico (VERIF_PERFIL no ambiente): x, y, a pressao calculada e a exata em cada no, em <nome>_c<c>_nx<nx>.csv
static void GravaPerfil(TPZUnsatAnalysis &an, const std::map<int64_t, int64_t> &eqs, const std::function<REAL(REAL)> &exata,
                        const std::string &nome, REAL c, int nx) {
    char arq[128];
    std::snprintf(arq, sizeof arq, "%s_c%g_nx%d.csv", nome.c_str(), c, nx);
    std::ofstream f(arq);
    f << "x,y,p,exata\n";
    f.precision(15);
    for (const auto &[no, eq] : eqs) f << an.Coord(no, 0) << "," << an.Coord(no, 1) << "," << an.X().GetVal(eq, 0) << "," << exata(an.Coord(no, 0)) << "\n";
}

// coluna d'agua: saturada (p_a = 0 presa em todo o dominio e p_w >= 0: S_w = 1), sem gravidade, p_w = 0 em x = 0 e 100
// kPa em x = L, K_w = 1000 kPa (so aqui: o termo fica visivel). Permanente: div q_w + c_w q_w . grad p_w / K_w = 0, ou
// seja, exp(c_w p_w / K_w) linear em x. erro: a maior diferenca nos nos para a solucao exata (kPa)
static bool ColunaAgua(REAL cw, int nx, REAL &erroNo, REAL &erro) {
    const REAL L = 10., Kw = 1000., p1 = 100.;
    ProblemaFaixa P(L, 0.2, nx, 1, cw, 1., Kw, false);
    TPZUnsatAnalysis &an = *P.an;
    auto exata = [&](REAL x) {
        const REAL xi = x / L;
        return cw == 0. ? xi * p1 : Kw / cw * std::log((1. - xi) + xi * std::exp(cw * p1 / Kw));
    };
    std::map<int64_t, REAL> fixed;
    for (const auto &[no, eq] : an.AirEq()) fixed[eq] = 0.;
    for (const auto &[no, eq] : an.WaterEq()) {
        const REAL x = an.Coord(no, 0);
        if (x < 1.e-9) fixed[eq] = 0.;
        else if (x > L - 1.e-9) fixed[eq] = p1;
    }
    if (!Permanente(P, [&](int esp, REAL x) { return esp == 1 ? p1 * x / L : 0.; }, fixed)) return false;
    ErrosColuna(an, an.WaterEq(), exata, erroNo, erro);
    if (std::getenv("VERIF_PERFIL")) GravaPerfil(an, an.WaterEq(), exata, "coluna_agua", cw, nx);
    return true;
}

// coluna de ar: p_w = -1e8 kPa presa em todo o dominio (S_w ~ 0,07, constante a menos de 5e-9 com p_a de 0 a 100 kPa:
// o k_ra fica uniforme),
// sem gravidade, p_a = 0 em x = 0 e 100 kPa em x = L. Permanente: div q_a + c_a q_a . grad p_a / p_abs = 0, ou seja,
// p_abs^(1 + c_a) linear em x (c_a = 1, o termo da biblioteca: p_abs^2 linear, o gas ideal isotermico; c_a = 0: reta)
static bool ColunaAr(REAL ca, int nx, REAL &erroNo, REAL &erro) {
    const REAL L = 10., p1 = 100., patm = 101.325, pw = -1.e8;
    ProblemaFaixa P(L, 0.2, nx, 1, 0., ca, 2.2e6, false);
    TPZUnsatAnalysis &an = *P.an;
    auto exata = [&](REAL x) {
        const REAL xi = x / L, e = 1. + ca;
        return std::pow((1. - xi) * std::pow(patm, e) + xi * std::pow(patm + p1, e), 1. / e) - patm;
    };
    std::map<int64_t, REAL> fixed;
    for (const auto &[no, eq] : an.WaterEq()) fixed[eq] = pw;
    for (const auto &[no, eq] : an.AirEq()) {
        const REAL x = an.Coord(no, 0);
        if (x < 1.e-9) fixed[eq] = 0.;
        else if (x > L - 1.e-9) fixed[eq] = p1;
    }
    if (!Permanente(P, [&](int esp, REAL x) { return esp == 1 ? pw : p1 * x / L; }, fixed)) return false;
    ErrosColuna(an, an.AirEq(), exata, erroNo, erro);
    if (std::getenv("VERIF_PERFIL")) GravaPerfil(an, an.AirEq(), exata, "coluna_ar", ca, nx);
    return true;
}

// o teste de Taylor do jacobiano global (o TaylorTest do UnsatCommon/UnsatTaylor.h, copiado: os cabecalhos de la tem o
// nome dos do SlopeRandomFieldRefinement): E(a) = |R(x + a d) - R(x) - a J d| nas equacoes livres cai com a^2; as ordens
// log2(E(a)/E(a/2)) em ndir direcoes aleatorias das pressoes
static std::vector<REAL> OrdensTaylor(TPZUnsatAnalysis &an, const TPZFMatrix<STATE> &x, REAL dt,
                                      const std::map<int64_t, REAL> &fixed, int ndir = 5, REAL alpha = 1.e-2) {
    std::mt19937 gen(7);
    std::uniform_real_distribution<REAL> U(-1., 1.);
    const int64_t neq = an.NEq();
    const TPZFMatrix<STATE> R0 = an.Residual(x, dt, false);
    std::vector<REAL> ordens;
    for (int k = 0; k < ndir; ++k) {
        TPZFMatrix<STATE> d(neq, 1, 0.);
        for (int64_t i = 0; i < neq; ++i)
            if (!fixed.count(i) && an.IsPressure(i)) d(i, 0) = U(gen);
        const TPZFMatrix<STATE> Jd = an.TangentTimes(x, dt, false, d);
        REAL E[2];
        for (int s = 0; s < 2; ++s) {
            const REAL a = alpha / (s == 0 ? 1. : 2.);
            TPZFMatrix<STATE> xa(x);
            for (int64_t i = 0; i < neq; ++i) xa(i, 0) += a * d.GetVal(i, 0);
            const TPZFMatrix<STATE> Ra = an.Residual(xa, dt, false);
            REAL e2 = 0.;
            for (int64_t i = 0; i < neq; ++i)
                if (!fixed.count(i)) e2 += std::pow(Ra.GetVal(i, 0) - R0.GetVal(i, 0) - a * Jd.GetVal(i, 0), 2);
            E[s] = std::sqrt(e2);
        }
        ordens.push_back(std::log(E[0] / E[1]) / std::log(2.));
    }
    an.LoadSolution(x);
    std::sort(ordens.begin(), ordens.end());
    return ordens;
}

// o jacobiano com os fatores (c_w, c_a) numa faixa 2 x 1 m com gravidade, nao saturada (p_w de -12 a -18 kPa e p_a de 2
// a 3 kPa, mais perturbacoes), dt = 600 s, K_w = 1000 kPa; u preso. Fatores grandes deixam os termos do tamanho da
// conducao: um erro no jacobiano deles derruba a ordem para 1
static std::vector<REAL> Taylor(REAL cw, REAL ca) {
    ProblemaFaixa P(2., 1., 4, 4, cw, ca, 1000., true);
    TPZUnsatAnalysis &an = *P.an;
    TPZFMatrix<STATE> &X = an.X();
    for (const auto &[no, eq] : an.WaterEq()) X(eq, 0) = -12. - 6. * an.Coord(no, 1);
    for (const auto &[no, eq] : an.AirEq()) X(eq, 0) = 2. + an.Coord(no, 1);
    an.Restore();
    an.Accept();
    TPZFMatrix<STATE> x(X);
    unsigned k = 0;
    for (const auto &[no, eq] : an.WaterEq()) x(eq, 0) += 2. * std::sin(1.3 * (++k));
    for (const auto &[no, eq] : an.AirEq()) x(eq, 0) += 1.5 * std::cos(0.7 * (++k));
    return OrdensTaylor(an, x, 600., an.AllDisplacements(X));
}

static int Verificacao() {
    bool ok = true;
    std::printf("Verificacao do TUnsatCompleto (os termos do gradiente da massa especifica)\n");
    std::printf("1. Teste de Taylor do jacobiano (ordem 2 esperada; faixa nao saturada, K_w = 1000 kPa, dt = 600 s)\n");
    std::printf("   %8s %8s %10s %10s\n", "c_w", "c_a", "ordem min", "mediana");
    for (const auto &[cw, ca] : std::vector<std::pair<REAL, REAL>>{{0., 1.}, {1., 1.}, {1000., 1.}, {0., 0.}, {0., 101.},
                                                                   {1000., -99.}}) {
        const std::vector<REAL> o = Taylor(cw, ca);
        const bool b = o.front() > 1.9;
        ok = ok && b;
        std::printf("   %8g %8g %10.4f %10.4f %s\n", cw, ca, o.front(), o[o.size() / 2], b ? "ok" : "FALHOU");
    }
    std::printf("2. Colunas 1D permanentes, sem gravidade (kPa; h = 0,2 e 0,1 m): o erro da media de cada vertical de nos\n"
                "   (converge com h^2) e, como informacao, o maior erro nos nos (o modo xadrez da faixa, de ordem h)\n");
    {
        const REAL Kw = 1000., p1 = 100., patm = 101.325;
        // a sensibilidade: a maior distancia da solucao exata com c = 1 a reta
        REAL dw = 0., da = 0.;
        for (int i = 0; i <= 100; i++) {
            const REAL xi = i / 100.;
            dw = std::max(dw, std::abs(Kw * std::log((1. - xi) + xi * std::exp(p1 / Kw)) - xi * p1));
            da = std::max(da, std::abs(std::sqrt((1. - xi) * patm * patm + xi * (patm + p1) * (patm + p1)) - patm - xi * p1));
        }
        std::printf("   (com c = 1 a solucao exata se afasta da reta ate %.3f kPa na agua e %.3f kPa no ar)\n", dw, da);
        std::printf("   %6s %6s %12s %12s %8s %14s\n", "fase", "c", "media h=0,2", "media h=0,1", "razao", "nos h=0,1");
        for (int fase = 0; fase < 2; fase++)
            for (REAL c : fase == 0 ? std::vector<REAL>{0., 1.} : std::vector<REAL>{0., 1., 2.}) {
                REAL n1 = -1., n2 = -1., e1 = -1., e2 = -1.;
                const bool conv = fase == 0 ? ColunaAgua(c, 50, n1, e1) && ColunaAgua(c, 100, n2, e2)
                                            : ColunaAr(c, 50, n1, e1) && ColunaAr(c, 100, n2, e2);
                // a reta, exata no P1 (no ar sobra 1e-7 kPa: o k_ra ainda varia um pouco com S_w), ou convergindo com h^2
                // e abaixo de 1 % do efeito do termo
                const bool b = conv && (e2 < 1.e-6 || (e1 / e2 > 3.5 && e2 < 0.01 * (fase == 0 ? dw : da)));
                ok = ok && b;
                std::printf("   %6s %6g %12.3e %12.3e %8.2f %14.3e %s\n", fase == 0 ? "agua" : "ar", c, e1, e2,
                            e2 > 0. ? e1 / e2 : 0., n2, b ? "ok" : (conv ? "FALHOU" : "NAO CONVERGIU"));
            }
    }
    std::printf(ok ? "VERIFICACAO OK\n" : "VERIFICACAO FALHOU\n");
    return ok ? 0 : 1;
}

int main(int argc, char **argv) {
    if (argc > 1 && std::string(argv[1]) == "lista") { // as 10 do estudo
        for (const Variante &v : gVariantes)
            if (v.estudo) std::printf("%s\n", v.id.c_str());
        return 0;
    }
    if (argc > 1 && std::string(argv[1]) == "verificacao") return Verificacao();
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    const Opcoes op = LeOpcoes(argc, argv);
    if (!op.gravaMalha.empty()) {
        std::unique_ptr<TPZGeoMesh> a(MalhaTransiente(op.dx, op.eta0, op.r, op.etamax)), b(TriGMesh(gTalude, 1));
        GravaMalha(a.get(), op.gravaMalha + "_transiente.csv");
        GravaMalha(b.get(), op.gravaMalha + "_fator.csv");
        return 0;
    }
    const Solo &s = op.solo;
    gHip = op;
    if (op.krw == "mualem") gTabVG = MualemTabelado(op.nvg, 0., op.avg, op.vgTab, EFechoVG::Reta);
    RainData r;
    r.aFX = s.a, r.ks = s.ks;
    r.nFX = s.nfx, r.mFX = s.mfx, r.n = s.porosidade;
    r.phib = op.phib * M_PI / 180.;
    r.rainVertical = op.chuvaVertical;
    r.intensity = op.I, r.duration = op.chuva;
    r.suctionMax = op.succao;
    r.dt = op.dt, r.dtMin = op.dt / 64.;
    r.xToe = xPe, r.yToe = yPe; // nivel 5 m abaixo do pe, subindo 7 graus; succao ate 75 kPa (os padroes do RainData)
    std::printf("Rahardjo (2007), Serie B: solo %s (a = %g kPa, k_s = %g m/s), I_r = %g mm/h (%.4g k_s) por %g h, "
                "transiente ate %g h (dt = %g h), modelo (%s)%s\n",
                s.nome.c_str(), s.a, s.ks, op.I, op.I / (s.ks * 3.6e6), op.chuva, op.horas, op.dt, op.modelo.c_str(),
                op.Plastico() ? ": acoplado, ar ativo, esqueleto elastoplastico (Mohr-Coulomb do solo)"
                : op.ArAtivo() ? ": acoplado, ar ativo (p_a = 0 so na superficie)"
                : op.Acoplado() ? ": acoplado, ar passivo" : ": esqueleto rigido, ar passivo");
    if (op.Acoplado() && !op.Plastico()) std::printf("  esqueleto elastico: E = %g kPa, nu = %g\n", op.E, op.nu);
    if (op.ArAtivo()) std::printf("  ar: piso de k_ra = %g\n", op.kraMin);
    std::printf("  solo: %s; Fredlund-Xing a = %g kPa, n = %g, m = %g; theta_s = %g; c' = %g kPa, phi' = %g graus, "
                "gamma = %g kN/m3\n", s.descricao.c_str(), s.a, s.nfx, s.mfx, s.porosidade, s.c, s.phiGraus, s.gamma);

    std::printf("  SRM: peso com F = %g, %d niveis adaptativos\n", op.fs0, op.nref);
    std::printf("  hipoteses: retencao %s", op.retencao == "vg" ? "van Genuchten" : "Fredlund-Xing");
    if (op.retencao == "vg") std::printf(" (alpha = %g 1/kPa, n = %g)", op.avg, op.nvg);
    std::printf(", k_rw %s, k_ra %s, chi %s, peso %s, chuva %s\n",
                op.krw == "mualem" ? "Mualem-van Genuchten (tabelado)" : "S_e^4",
                op.kra == "mualem" ? "Mualem-van Genuchten" : "Brooks-Corey",
                op.chi == "sw" ? "= S_w" : op.chi == "se" ? "= S_e"
                : (op.phib == s.phiGraus ? "= 1 (phi^b = phi')" : "= tan(phi^b)/tan(phi')"),
                op.mistura ? "da mistura" : "constante", op.chuvaVertical ? "vertical" : "normal a face");
    if (op.mistura)
        std::printf("  gamma_s = %g kN/m3 (saturado: %g)\n", op.gamas,
                    (1. - s.porosidade) * op.gamas + s.porosidade * gammaW);
    {
        const REAL Ks = op.KsEfetivo(), K = op.KEsqueleto(), n = r.n;
        std::string desc;
        for (const Grao &g : gGraos)
            if (g.nome == op.grao) desc = g.descricao;
        std::printf("  formulacao: variante %s; grao %s (%s): ", op.variante.c_str(), op.grao.c_str(), desc.c_str());
        if (Ks > 0. && op.Acoplado())
            std::printf("K_s = %g kPa, K = %g kPa, r = K/K_s = %.3g, alpha = %.6f, eta = (alpha - n)/K_s = %.3g 1/kPa\n",
                        Ks, K, K / Ks, 1. - K / Ks, (1. - K / Ks - n) / Ks);
        else std::printf("alpha = 1, eta = 0\n");
        std::printf("  termos do gradiente da massa especifica: c_w = %g (q_w . grad p_w / K_w), c_a = %g "
                    "(q_a . grad p_a / p_abs)\n", op.cw, op.ca);
    }
    if (op.phib != s.phiGraus)
        std::printf("  phi^b = %g graus: chi = %g\n", op.phib, std::tan(r.phib) / std::tan(s.Phi()));
    if (op.krw == "mualem")
        std::printf("  Mualem tabelado: eps = %g, psi_c = %.4g kPa, k_c = %.4f, erro maximo %.3f%%\n", gTabVG.eps,
                    gTabVG.psiC, gTabVG.kC, 100. * gTabVG.erroMax);

    // transiente: no iii so a agua, com u e p_a presos; nos acoplados u (so os apoios presos) e, no i, p_a (presa so
    // na superficie)
    UnsatModel<TUnsatHP> mT;
    mT.SetGeoMesh(MalhaTransiente(op.dx, op.eta0, op.r, op.etamax));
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
    std::printf("  malha do transiente: %lld elementos, %lld equacoes\n", (long long)mT.GeoMesh()->NElements(),
                (long long)mT.CompMesh()->NEquations());
    if (!chuva.InitialState()) {
        std::printf("  o estado inicial falhou: %s\n", chuva.LastFailure().c_str());
        return 1;
    }
    const PointLocator loc(mT.GeoMesh());
    const TMemoria memInicial = *mT.Material()->GetMemory(); // a referencia da deformacao plastica (estado= e tensoes=)

    const std::string pre = Prefixo(op);
    std::ofstream ff(pre + "_fs.csv"), fn(pre + "_nivel.csv");
    ff.precision(10); // 10 algarismos: as diferencas entre as variantes ficam abaixo dos 6 do padrao
    ff << "t_h,FS,niveis,pw_min,pw_max,nos_face,infiltrado_m3m,nivel_crista,nivel_meio,nivel_pe,categoria,passos,"
          "s_transiente,s_fator,s_total,pa_min,pa_max,pa_livre,ev_max\n";
    fn << "t_h,x,y_nivel\n";
    // as verticais de controle: os nos de cada uma, de baixo para cima
    std::vector<std::pair<REAL, std::vector<std::pair<REAL, int64_t>>>> verticais;
    std::ofstream fl;
    if (!op.linhas.empty()) {
        for (REAL xc : op.linhas) {
            std::vector<std::pair<REAL, int64_t>> nos;
            for (int64_t i = 0; i < mT.GeoMesh()->NNodes(); i++) {
                const TPZGeoNode &nd = mT.GeoMesh()->NodeVec()[i];
                if (nd.Id() >= 0 && std::abs(nd.Coord(0) - xc) < 1.e-6) nos.push_back({nd.Coord(1), i});
            }
            std::sort(nos.begin(), nos.end());
            std::printf("  linha de controle x = %g m: %zu nos\n", xc, nos.size());
            verticais.push_back({xc, nos});
        }
        fl.open(pre + "_linhas.csv");
        fl.precision(10);
        fl << "t_h,x,y,pw,pa\n";
    }
    std::unique_ptr<TensoesLinhas> tens; // tensoes=1: a tensao efetiva nas verticais
    std::ofstream ft;
    if (op.tensoes && !op.linhas.empty()) {
        tens = op.Plastico() ? std::make_unique<TensoesLinhas>(mT, memInicial, op, loc)
                             : std::make_unique<TensoesLinhas>(r, op, loc);
        ft.open(pre + "_tensoes.csv");
        ft.precision(10);
        ft << "t_h,x,y,sxx,syy,szz,sxy,pw,pa,dep,plast\n";
    }
    std::printf("  %5s %8s %8s %8s %8s %6s %7s %7s %7s %4s %8s %8s\n", "t(h)", "FS", "pw min", "pw max", "pa max", "face",
                "crista", "meio", "pe", "cat", "s fator", "s total");
    double sTrans = 0.;
    // os instantes do laco: os do FS (tempos=) e, com linhas=, os multiplos de linhas_dt= (so as verticais, sem o FS)
    std::vector<REAL> instantes = op.tempos;
    if (!op.linhas.empty() && op.linhasDt > 0.)
        for (int i = 0; i * op.linhasDt <= op.horas + 1.e-9; i++) instantes.push_back(i * op.linhasDt);
    std::sort(instantes.begin(), instantes.end());
    instantes.erase(std::unique(instantes.begin(), instantes.end(), [](REAL a, REAL b) { return std::abs(a - b) < 1.e-9; }),
                    instantes.end());
    for (REAL t : instantes) {
        if (t > 0.) {
            const auto ta = Clock::now();
            if (op.verboseDesde >= 0. && t > op.verboseDesde) aT.SetVerbose(1); // newton_verbose=: as iteracoes
            const bool ok = chuva.AdvanceTo(t);
            sTrans += std::chrono::duration<double>(Clock::now() - ta).count();
            if (!ok) {
                std::printf("  o transiente parou em %.3f h: %s\n", chuva.Time(), chuva.LastFailure().c_str());
                return 1;
            }
        }
        const std::vector<REAL> pw = chuva.NodalWaterPressure();
        const std::vector<REAL> pa = op.ArAtivo() ? chuva.NodalAirPressure() : std::vector<REAL>();
        for (const auto &[xc, nos] : verticais) // linhas=: p_w e p_a nas verticais de controle
            for (const auto &[y, i] : nos) fl << t << "," << xc << "," << y << "," << pw[i] << "," << (pa.empty() ? 0. : pa[i]) << "\n";
        if (fl.is_open()) fl.flush();
        if (tens) tens->Avalia(t, pw, pa, ft), ft.flush();
        if (std::none_of(op.tempos.begin(), op.tempos.end(), [t](REAL c) { return std::abs(c - t) < 1.e-9; }))
            continue; // um instante so das verticais
        const REAL nC = Nivel(loc, pw, xCrista), nM = Nivel(loc, pw, 0.5 * (xCrista + xPe)), nP = Nivel(loc, pw, xPe);
        for (int x = 0; x <= int(xFim); x++) fn << t << "," << x << "," << Nivel(loc, pw, x) << "\n";
        const bool grava = op.camposTodos ||
                           std::any_of(op.campos.begin(), op.campos.end(), [t](REAL c) { return std::abs(c - t) < 1.e-9; });
        char tt[32];
        std::snprintf(tt, sizeof tt, "%g", t);
        if (op.estado) GravaEstado(mT, aT, memInicial, pw, pa, pre + "_estado_" + tt + "h.csv");
        if (grava) { // o campo de p_w: cada triangulo da malha do transiente com p_w nos vertices
            std::ofstream fc(pre + "_campo_" + tt + "h.csv");
            fc << "x1,y1,p1,x2,y2,p2,x3,y3,p3" << (pa.empty() ? "" : ",a1,a2,a3") << "\n";
            for (TPZGeoEl *gel : mT.GeoMesh()->ElementVec()) {
                if (!gel || gel->Dimension() != 2 || gel->NCornerNodes() != 3) continue;
                for (int i = 0; i < 3; i++)
                    fc << (i ? "," : "") << gel->NodePtr(i)->Coord(0) << "," << gel->NodePtr(i)->Coord(1) << ","
                       << pw[gel->NodeIndex(i)];
                for (int i = 0; i < 3 && !pa.empty(); i++) fc << "," << pa[gel->NodeIndex(i)];
                fc << "\n";
            }
        }
        const auto tf = Clock::now();
        std::vector<REAL> niveis;
        const REAL fs =
            op.soTransiente ? -1.
                            : Fator(r, loc, pw, pa, op.fs0, op.nref, niveis, grava ? pre + "_fator_" + tt + "h.csv" : "");
        const double sF = std::chrono::duration<double>(Clock::now() - tf).count();
        const double sT = std::chrono::duration<double>(Clock::now() - t0).count();
        std::string nv;
        for (REAL x : niveis) nv += (nv.empty() ? "" : ";") + std::to_string(x);
        const auto pr = chuva.PressureRange(), pra = chuva.AirPressureRange();
        const REAL paLivre = PaLivre(Hidraulica(r), mT.GeoMesh(), pw, pa);
        REAL evMax = 0.; // o maior |eps_v| desde o estado geostatico (a cota da mudanca da porosidade)
        {
            const TMemoria &mm = *mT.Material()->GetMemory();
            for (int64_t i = 0; i < mm.NElements(); i++)
                evMax = std::max(evMax, std::abs(mm[i].m_elastoplastic_state.m_eps_t.I1() -
                                                 memInicial[i].m_elastoplastic_state.m_eps_t.I1()));
        }
        const std::string cat = Categoria(nC, nM, nP);
        ff << t << "," << fs << "," << nv << "," << pr.first << "," << pr.second << "," << chuva.FaceNodes() << ","
           << chuva.Infiltrated() << "," << nC << "," << nM << "," << nP << "," << cat << "," << chuva.Steps() << ","
           << sTrans << "," << sF << "," << sT << "," << pra.first << "," << pra.second << "," << paLivre << ","
           << evMax << "\n";
        ff.flush(), fn.flush();
        std::printf("  %5g %8.4f %8.2f %8.2f %8.2f %6zu %7.2f %7.2f %7.2f %4s %8.1f %8.1f\n", t, fs, pr.first, pr.second,
                    pra.second, chuva.FaceNodes(), nC, nM, nP, cat.c_str(), sF, sT);
        std::fflush(stdout);
    }
    std::printf("  CSV: %s_fs.csv, %s_nivel.csv; transiente %.1f s, total %.1f s\n", pre.c_str(), pre.c_str(), sTrans,
                std::chrono::duration<double>(Clock::now() - t0).count());
    return 0;
}

/// A TriGMesh do rahardjo.cpp (sem a gravacao do geo.vtk): talude de 6 cantos no sentido anti-horario; malha
/// estruturada com passo perto da altura H do talude: cada trecho horizontal e vertical em round(comprimento / H) partes
/// iguais, cada retangulo em dois triangulos e a cunha da face num triangulo so; ref = refinamentos uniformes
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
