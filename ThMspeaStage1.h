/*!
 * \file ThMspeaStage1.h
 * \brief MSPEA第1段階: 平均場線形化 + 凸L1最適化による大域探索。
 *        MSPEA (C:/rep/MSPEA/mspea_stage1.h) からの移設・モジュール化。
 *
 * 理論 (Koide 2026, wiki/articles/2026-koide-photoelectron.md):
 *   強度展開I = |phi0|^2 + sum_i [2Re(phi0^* phi_i') + |phi_i'|^2] rho_i
 *                + sum_{i != j} phi_i'^* phi_j' rho_i rho_j
 *   平均場線形化により有効カーネル
 *     K_i = 2 Re[phibar^* phi_i'] + (1 - 2 rhobar_i) |phi_i'|^2
 *   とrhoに依存しない定数項
 *     C = -( |phibar - phi0|^2 - sum_i rhobar_i^2 |phi_i'|^2 )
 *   が得られる (phibar = phi0 + sum_j phi_j' rhobar_j)。
 *   逆問題は非負box制約付きL1最小化
 *     min ||rho||_1  s.t.  |y - K rho|^2 <= sigma^2 N,  0 <= rho <= 1
 *   として解く (y = (I_obs - |phi0|^2 - C) / <I_obs>)。
 *
 * 実装 (検証済みの設計):
 *   - L1ソルバはThFista (列L2正規化のうえ適用、lambdaスケール安定化)。
 *   - lambdaは0.2 ||K^T y||_infから0.5倍ずつ継続し、
 *     不一致原理 (残差 <= sigma^2 N) を満たしたら停止する。
 *   - 自己無撞着反復はhard-thresholded方式:
 *     平均場rhobarは分離条件付きピーク選択で疎な原子様配置に射影して更新する。
 *     生のL1解を平均場に使うと近接サイト間の多重散乱が非物理的に共鳴して
 *     発散することを開発中に確認済み。
 *   - 反復間で残差最小のL1解を保持する (fit-quality guard)。
 *
 * [NEW 2026-07-17] mspea_stage1.hから移設。printfをThComputeContext経由に
 *   置換した以外、移設時点のロジックは不変。
 */

#ifndef TH_MSPEA_STAGE1_H
#define TH_MSPEA_STAGE1_H

#include <Eigen/Dense>
#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

#include "PhysicalConst.h"
#include "ThMultipleScattering.h"
#include "ThFista.h"
#include "ThComputeContext.h"

struct ThMspeaStage1Params
{
    // [M3] 原子数の事前情報を廃止した。検出数は不一致原理 (lambda停止) と
    //      相対閾値 + 分離条件だけで決まる。
    // [ORIG] int    nAtom        = 4;      //!< ピーク選択の最大原子数 (軟らかい事前情報)
    double peakRelThresh = 0.3;   //!< [M3] ピーク検出の相対閾値 (rho_max比)。
                                  //!<      弱散乱体 (rho ~ 0.45 rho_maxを確認済み) を
                                  //!<      落とさないようhalf-maxより緩くしてある
    int    maxPeaks      = -1;    //!< [M3] ピーク数の上限。-1なら格子由来の安全上限
                                  //!<      N_safe = V_bbox / (4pi/3 (minSep/2)^3)
                                  //!<      (事前情報ではなく平均場共鳴発散の防止)
    int    scIterations = 3;      //!< 自己無撞着反復回数
    int    fistaIters   = 250;    //!< FISTA反復回数
    int    lambdaCont   = 20;     //!< lambda継続 (0.5倍) の最大回数
    double sigmaChi     = 0.01;   //!< ノイズ標準偏差 (chi単位)
    double occMeanField = 0.7;    //!< 平均場に射影するときの占有率
    double minSep_A     = 1.2;    //!< ピーク分離距離 [Angstrom]
    double peakMin      = 0.05;   //!< ピークとみなす最小占有率
};

struct ThMspeaStage1Result
{
    Eigen::VectorXd rho;      //!< 最良 (最小残差) の占有率マップ
    double residual = 0.0;    //!< その残差 |y - K rho|^2
    double target   = 0.0;    //!< 不一致原理の目標sigma^2 N
    std::vector<int> peaks;   //!< 分離ピークのサイト番号
};

class ThMspeaStage1
{
public:
    using Cplx  = ThMultipleScattering::Cplx;
    using MatC  = ThMultipleScattering::MatC;
    using VecC  = ThMultipleScattering::VecC;
    using MatR  = ThMultipleScattering::MatR;
    using VecR  = ThMultipleScattering::VecR;
    using Mat3R = ThMultipleScattering::Mat3R;

    //! 分離条件付きピーク選択: vals降順に、既選択とminSep以上離れたサイトを最大maxN個。
    static std::vector<int> PickSeparatedPeaks(
        const VecR &vals, const Mat3R &pts_bohr,
        double minVal, int maxN, double minSep_bohr)
    {
        std::vector<int> order(vals.size());
        for(int i = 0; i < (int)vals.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(),
                  [&](int a, int b){ return vals(a) > vals(b); });
        std::vector<int> picked;
        for(int idx : order){
            if(vals(idx) < minVal) break;
            bool ok = true;
            for(int jp : picked){
                if((pts_bohr.row(idx) - pts_bohr.row(jp)).norm() < minSep_bohr){
                    ok = false; break;
                }
            }
            if(ok) picked.push_back(idx);
            if((int)picked.size() == maxN) break;
        }
        return picked;
    }

    /*!
     * \brief 第1段階を実行する。
     * \param model   多重散乱モデル
     * \param pts     候補格子サイト (Ns,3) [Bohr]
     * \param khat    データ画素の方向 (3,Np)
     * \param Yk      Yテーブル (nL,Np)
     * \param Iobs    観測強度 (Np)
     * \param prm     パラメータ
     * \param ctx     ログ/キャンセル
     * \param sources [M2] 源振幅B_Lのリスト (偏光成分の非干渉和)。
     *                nullptrまたは空ならmodelの現在の源1成分。
     */
    static ThMspeaStage1Result Run(
        const ThMultipleScattering &model,
        const Mat3R &pts, const MatR &khat, const MatC &Yk,
        const VecR &Iobs, const ThMspeaStage1Params &prm,
        const ThComputeContext &ctx = ThComputeContext(),
        const std::vector<VecC> *sources = nullptr)
    {
        const Eigen::Index Ns = pts.rows();
        const Eigen::Index Np = khat.cols();
        const double scale = Iobs.mean();
        const double minSep_bohr = prm.minSep_A * cnst::bohr_per_angstrom;
// [ORIG]         const double minSep_bohr = prm.minSep_A * ThMultipleScattering::kBohrPerAngstrom;

        // [M3] ピーク数の安全上限 (事前情報ではない): 格子のbounding boxを
        // 分離半径minSep/2の球で充填できる個数。平均場の共鳴発散を防ぐ。
        int maxPeaks = prm.maxPeaks;
        if(maxPeaks <= 0){
            const Eigen::RowVector3d lo = pts.colwise().minCoeff();
            const Eigen::RowVector3d hi = pts.colwise().maxCoeff();
            const double vBox = (hi(0) - lo(0) + minSep_bohr)
                              * (hi(1) - lo(1) + minSep_bohr)
                              * (hi(2) - lo(2) + minSep_bohr);
            const double vSep = (4.0/3.0)*static_cast<double>(cnst::pi)*std::pow(0.5*minSep_bohr, 3);
            maxPeaks = std::max(1, (int)std::floor(vBox/vSep));
            maxPeaks = std::min<int>(maxPeaks, (int)Ns);
        }
        // [M3] 相対閾値付きピーク選択のヘルパ (half-max基準)
        auto pickPeaks = [&](const VecR &vals, double minAbs) -> std::vector<int> {
            const double vmax = vals.size() ? vals.maxCoeff() : 0.0;
            const double thr = std::max(minAbs, prm.peakRelThresh*vmax);
            return PickSeparatedPeaks(vals, pts, thr, maxPeaks, minSep_bohr);
        };

        // [M2] 成分リスト (既定はmodelの現在の源1成分)
        std::vector<VecC> Bs;
        if(sources && !sources->empty()) Bs = *sources;
        else Bs.push_back(model.GetSource());
        const std::size_t nComp = Bs.size();

        // [M2] 成分ごとの参照波と、その強度和 (画素ごと)
        std::vector<VecC> phi0s(nComp);
        VecR I0pix = VecR::Zero(Np);
        for(std::size_t p = 0; p < nComp; ++p){
            phi0s[p] = model.ReferenceWaveFor(Yk, Bs[p]);
            I0pix += phi0s[p].cwiseAbs2();
        }

        VecR rhoBar = VecR::Zero(Ns);
        std::vector<int> occIdx;
        VecR occRho;
        std::vector<VecC> occCs(nComp);

        ThMspeaStage1Result best;
        best.target = prm.sigmaChi*prm.sigmaChi*(double)Np;
        double bestRes = -1.0;

        for(int sc = 0; sc < prm.scIterations; ++sc){
            if(ctx.IsCancelled()) break;

            // [M2] 成分ごとにカーネル・定数項を累積 (強度の非干渉和)
            MatR K = MatR::Zero(Np, Ns);
            VecR Coff = VecR::Zero(Np);
            for(std::size_t p = 0; p < nComp; ++p){
                const MatC Phi = model.Sensitivities(pts, khat, Yk,
                                                     occIdx, occRho, occCs[p],
                                                     128, &Bs[p]);
                VecC phiBar = phi0s[p] + Phi.transpose()*rhoBar.cast<Cplx>();
                Coff -= (phiBar - phi0s[p]).cwiseAbs2();
                for(Eigen::Index g = 0; g < Ns; ++g){
                    if(rhoBar(g) <= 0.0) continue;
                    Coff += (rhoBar(g)*rhoBar(g))*Phi.row(g).cwiseAbs2().transpose();
                }
                for(Eigen::Index g = 0; g < Ns; ++g){
                    K.col(g) += (2.0*(phiBar.conjugate().array()*Phi.row(g).transpose().array()).real()
                                 + (1.0 - 2.0*rhoBar(g))*Phi.row(g).transpose().array().abs2()).matrix();
                }
            }
            K /= scale;
            VecR y = (Iobs - I0pix - Coff)/scale;

            // 列正規化
            VecR colnorm(Ns);
            for(Eigen::Index g = 0; g < Ns; ++g){
                colnorm(g) = std::max(K.col(g).norm(), 1e-12);
                K.col(g) /= colnorm(g);
            }

            const double Lip = ThFista::EstimateLipschitz(K);

            // lambda継続 + 不一致原理
            double lam = 0.2*(K.transpose()*y).cwiseAbs().maxCoeff();
            VecR x; double res = 0.0;
            const VecR ub = colnorm;   // x <= colnorm <=> rho <= 1
            for(int cont = 0; cont < prm.lambdaCont; ++cont){
                if(ctx.IsCancelled()) break;
                ThFista::SolveNonneg(K, y, lam, Lip, ub, prm.fistaIters, x);
                res = (K*x - y).squaredNorm();
                if(res <= best.target) break;
                lam *= 0.5;
            }
            VecR rho = x.cwiseQuotient(colnorm);

            if(bestRes < 0.0 || res < bestRes){
                bestRes = res;
                best.rho = rho;
                best.residual = res;
            }

            // hard-thresholded自己無撞着: 平均場 = 疎な原子様配置
            // [M3] 原子数を与えず、相対閾値 + 分離条件 + 安全上限で選択する
            // [ORIG] const std::vector<int> peaks = PickSeparatedPeaks(
            // [ORIG]     rho, pts, prm.peakMin, prm.nAtom, minSep_bohr);
            const std::vector<int> peaks = pickPeaks(rho, prm.peakMin);
            rhoBar.setZero();
            occIdx = peaks;
            occRho = VecR::Constant((Eigen::Index)peaks.size(), prm.occMeanField);
            for(int pIdx : peaks) rhoBar(pIdx) = prm.occMeanField;
            if(!occIdx.empty()){
                Mat3R occPts((Eigen::Index)occIdx.size(), 3);
                for(std::size_t j = 0; j < occIdx.size(); ++j)
                    occPts.row((Eigen::Index)j) = pts.row(occIdx[j]);
                // [M2] 成分ごとに占有サイトの多重散乱解を用意する
                for(std::size_t p = 0; p < nComp; ++p)
                    occCs[p] = model.SolveMS(occPts, occRho, &Bs[p]);
            }else{
                for(std::size_t p = 0; p < nComp; ++p) occCs[p] = VecC();
            }

            int nnz = 0;
            for(Eigen::Index g = 0; g < Ns; ++g) if(rho(g) > prm.peakMin) ++nnz;
            char buf[256];
            std::snprintf(buf, sizeof(buf),
                          "  [stage1] SC%d: lambda=%.3e residual=%.3e target=%.3e"
                          " nOcc=%d nnz=%d",
                          sc, lam, res, best.target, (int)occIdx.size(), nnz);
            ctx.Log(buf);
        }

        // [M3] 最終ピークも同じ基準で選択 (原子数の事前情報なし)
        // [ORIG] best.peaks = PickSeparatedPeaks(best.rho, pts, prm.peakMin,
        // [ORIG]                                 prm.nAtom, minSep_bohr);
        best.peaks = pickPeaks(best.rho, prm.peakMin);
        if(best.peaks.empty()){
            best.peaks = pickPeaks(best.rho, 1e-9);
        }
        return best;
    }
};

#endif // TH_MSPEA_STAGE1_H
