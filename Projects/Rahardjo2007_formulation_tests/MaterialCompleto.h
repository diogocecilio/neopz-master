// O material das Eqs. 7.5 e 7.6 do formulacao/balanco_massa, com os termos do gradiente da massa especifica com fatores:
//   agua: c_w q_w . grad p_w / K_w   (o TPZMatUnsaturatedUPwPa nao tem: c_w = 0 e o material da biblioteca)
//   ar:   c_a q_a . grad p_a / p_abs (o TPZMatUnsaturatedUPwPa tem: c_a = 1 e o material da biblioteca)
// O material da biblioteca nao e editado: esta classe deriva do HPMaterial<TUnsat> (o material com a regra de
// integracao do refinamento hp), chama o Contribute dele e soma, em cada ponto, c_w T_w na equacao da agua e
// (c_a - 1) T_a na do ar, com os jacobianos. Na convencao do material (o residuo R ja multiplicado por dt, ef = -R,
// ek = dR/dx, lambda = k_r / gamma_w, K o tensor de k_s):
//   T_w = dt N_j q_w . grad p_w / K_w   = -dt N_j lambda_w (K h_w) . grad p_w / K_w,  h_w = grad p_w - gamma_w g
//   T_a = dt N_j q_a . grad p_a / p_abs = -dt N_j lambda_a (K h_a) . grad p_a / p_abs, h_a = grad p_a - gamma_a g
// (o T_a e o termo - dt cag la adv do ContributeInternal da biblioteca, com o mesmo jacobiano). As parcelas usam so o
// datavec, as leis hidraulicas e os parametros do material, nunca a memoria das pressoes (que a passagem de atualizacao
// da memoria reescreve). Com as pressoes congeladas (o fator) as equacoes de massa nao sao montadas e nada muda; com
// (c_w, c_a) = (0, 1) a classe nao calcula nada: o resultado e o do material da biblioteca, bit a bit.
#pragma once

#include "HPMaterial.h"

#include "Plasticity/TPZElasticResponse.h"
#include "Plasticity/TPZMatUnsaturatedUPwPa.h"
#include "Plasticity/TPZPlasticStepVoigt.h"
#include "Plasticity/TPZYCMohrCoulombPV2.h"

#include <string>

using TMC = TPZPlasticStepVoigt<TPZYCMohrCoulombPV2, TPZElasticResponse>;
using TUnsat = TPZMatUnsaturatedUPwPa<TMC, TPZUnsaturatedMem>;
using TUnsatHP = HPMaterial<TUnsat>; // regra de integracao 2 (p_u - 1) em cada elemento

class TUnsatCompleto : public TUnsatHP {
public:
    explicit TUnsatCompleto(int id) : TUnsatHP(id) {}

    /// os fatores dos termos do gradiente da massa especifica: c_w (agua) e c_a (ar); (0, 1) e o material da biblioteca
    void SetDensityGradientTerms(REAL cw, REAL ca) {
        fCw = cw;
        fCa = ca;
    }
    REAL Cw() const { return fCw; }
    REAL Ca() const { return fCa; }

    void Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek,
                    TPZFMatrix<STATE> &ef) override {
        TUnsatHP::Contribute(datavec, weight, ek, ef);
        Termos(datavec, weight, &ek, ef);
    }
    void Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ef) override {
        TUnsatHP::Contribute(datavec, weight, ef);
        Termos(datavec, weight, nullptr, ef);
    }
    TPZMaterial *NewMaterial() const override { return new TUnsatCompleto(*this); }
    std::string Name() const override { return "TUnsatCompleto"; }

private:
    REAL fCw = 0., fCa = 1.;

    static void Gradiente(const TPZMaterialDataT<STATE> &d, REAL g[2]) {
        const TPZFMatrix<STATE> &ds = d.dsol[0];
        for (int i = 0; i < 2; ++i) {
            REAL v = 0.;
            for (int k = 0; k < ds.Rows(); ++k) v += d.axes.GetVal(k, i) * ds.GetVal(k, 0);
            g[i] = v;
        }
    }

    void Termos(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> *ek,
                TPZFMatrix<STATE> &ef) {
        const REAL cw = fCw, ca = fCa - 1.; // o que se soma ao material da biblioteca
        if ((cw == 0. && ca == 0.) || fFrozen || fGravityOnly) return;
        const TPZMaterialDataT<STATE> &dU = datavec[0], &dW = datavec[1], &dA = datavec[2];
        const int nu = dU.phi.Rows(), np = dW.phi.Rows();
        const int ow = 2 * nu, oa = ow + np; // os blocos de p_w e p_a depois dos de u
        TPZFNMatrix<40, REAL> gP;
        GlobalGradients(dW, gP);
        const REAL pw = dW.sol[0][0], pa = dA.sol[0][0];
        REAL gpw[2], gpa[2];
        Gradiente(dW, gpw);
        Gradiente(dA, gpa);
        const TPZUnsaturatedMem &mem = this->MemItem(dU.intGlobPtIndex);
        const REAL kxx = mem.fKMult * fKx, kyy = mem.fKMult * fKy, kxy = mem.fKMult * fKxy;
        const TPZUnsaturatedHydraulics::TState hs = fHydro.Evaluate(pw, pa);
        const REAL Gm = hs.Gamma, dt = fTimeStep, dv = weight;
        const REAL lw0 = 1. / fGammaW, la0 = lw0 * fMuRatio;
        const REAL lw = lw0 * hs.krw, la = la0 * hs.kra;
        const REAL dlw = lw0 * hs.dkrw * Gm, dla = la0 * hs.dkra * Gm; // d/dp_w (d/dp_a = -d/dp_w)
        const REAL hw[2] = {gpw[0] - fGammaW * fG[0], gpw[1] - fGammaW * fG[1]};
        const REAL ha[2] = {gpa[0] - fGammaA * fG[0], gpa[1] - fGammaA * fG[1]};
        const REAL Khw[2] = {kxx * hw[0] + kxy * hw[1], kxy * hw[0] + kyy * hw[1]};
        const REAL Kha[2] = {kxx * ha[0] + kxy * ha[1], kxy * ha[0] + kyy * ha[1]};
        // K (h + grad p): a derivada de (K h) . grad p em relacao a grad p (K simetrico)
        const REAL Kgw[2] = {kxx * (hw[0] + gpw[0]) + kxy * (hw[1] + gpw[1]),
                             kxy * (hw[0] + gpw[0]) + kyy * (hw[1] + gpw[1])};
        const REAL Kga[2] = {kxx * (ha[0] + gpa[0]) + kxy * (ha[1] + gpa[1]),
                             kxy * (ha[0] + gpa[0]) + kyy * (ha[1] + gpa[1])};
        const REAL advw = Khw[0] * gpw[0] + Khw[1] * gpw[1]; // -q_w . grad p_w / lambda_w
        const REAL adva = Kha[0] * gpa[0] + Kha[1] * gpa[1]; // -q_a . grad p_a / lambda_a
        const REAL ckw = 1. / fKw, cag = 1. / (pa + fPatm);
        const REAL Tw = -dt * ckw * lw * advw, Ta = -dt * cag * la * adva; // por N_j
        for (int j = 0; j < np; ++j) {
            const REAL Nj = dW.phi.GetVal(j, 0);
            ef(ow + j, 0) -= dv * Nj * cw * Tw;
            ef(oa + j, 0) -= dv * Nj * ca * Ta;
            if (!ek) continue;
            for (int k = 0; k < np; ++k) {
                const REAL Nk = dW.phi.GetVal(k, 0), gk0 = gP.GetVal(0, k), gk1 = gP.GetVal(1, k);
                const REAL dTw_w = -dt * ckw * (dlw * advw * Nk + lw * (Kgw[0] * gk0 + Kgw[1] * gk1));
                const REAL dTw_a = dt * ckw * dlw * advw * Nk;
                const REAL dTa_w = -dt * cag * dla * adva * Nk;
                const REAL dTa_a = dt * cag * cag * la * adva * Nk + dt * cag * dla * adva * Nk -
                                   dt * cag * la * (Kga[0] * gk0 + Kga[1] * gk1);
                (*ek)(ow + j, ow + k) += dv * Nj * cw * dTw_w;
                (*ek)(ow + j, oa + k) += dv * Nj * cw * dTw_a;
                (*ek)(oa + j, ow + k) += dv * Nj * ca * dTa_w;
                (*ek)(oa + j, oa + k) += dv * Nj * ca * dTa_a;
            }
        }
    }
};
