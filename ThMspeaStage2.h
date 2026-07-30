/*!
 * \file ThMspeaStage2.h
 * \brief MSPEA第2段階: 完全多重散乱順モデル上の非線形最小二乗精密化。
 *        MSPEA (C:/rep/MSPEA/mspea_stage2.h) からの移設・モジュール化。
 *
 * 理論 (Koide 2026):
 *   残差Delta(p) = y - h(p) の二乗和を最小化する。
 *   順モデルh(p) は完全多重散乱理論による規格化ホログラム
 *   chi(khat; p) = I(khat; p)/<I> - 1であり、
 *   パラメータpは第1段階で得た原子座標を初期値とする。
 *
 * 実装:
 *   - LMエンジンはThLevenbergMarquardt.hを使用する。
 *     Jacobianは中央差分による数値微分 (paramsDelta_指定)、
 *     正規方程式 (J^T J + lambda I) dp = J^T rはThLUDecompositionで解く。
 *     注: Koideの更新式はMarquardtスケーリング (J^T J + mu diag(J^T J))
 *     だが、ThLevenbergMarquardtはLevenberg型 (単位行列ダンピング) である。
 *
 * [NEW 2026-07-17] mspea_stage2.hから移設。printfをThComputeContext経由に
 *   置換した以外、移設時点のロジックは不変。
 */

#ifndef TH_MSPEA_STAGE2_H
#define TH_MSPEA_STAGE2_H

#include <cstdio>
#include <string>
#include <vector>

#include "ThMultipleScattering.h"
#include "ThLevenbergMarquardt.h"
#include "ThComputeContext.h"

/*!
 * \brief LMに渡す順モデル: p (3*nAtom, Bohr) -> chi(khat)。
 */
class ThMspeaForwardFunction : public ThLMFunction
{
public:
    using MatC  = ThMultipleScattering::MatC;
    using VecC  = ThMultipleScattering::VecC;
    using MatR  = ThMultipleScattering::MatR;
    using VecR  = ThMultipleScattering::VecR;
    using Mat3R = ThMultipleScattering::Mat3R;

    const ThMultipleScattering &model_;
    const MatR &khat_;
    const MatC &Yk_;
    int nAtom_;
    //! [M2] 源振幅リスト (空ならmodelの現在の源1成分)
    std::vector<VecC> sources_;

    ThMspeaForwardFunction(const ThMultipleScattering &model,
                           const MatR &khat, const MatC &Yk,
                           const Mat3R &atoms0_bohr, double delta_bohr)
        : model_(model), khat_(khat), Yk_(Yk),
          nAtom_((int)atoms0_bohr.rows())
    {
        params_.resize(3*(std::size_t)nAtom_);
        paramsDelta_.resize(3*(std::size_t)nAtom_);
        for(int j = 0; j < nAtom_; ++j){
            for(int d = 0; d < 3; ++d){
                params_[3*(std::size_t)j + d]      = atoms0_bohr(j, d);
                paramsDelta_[3*(std::size_t)j + d] = delta_bohr;
            }
        }
    }

    //! vxはデータ点数を伝えるためのダミー (ThLevenbergMarquardtの仕様)。
    std::vector<double> Calculate(const std::vector<double> &vx) override
    {
        (void)vx;
        Mat3R atoms(nAtom_, 3);
        for(int j = 0; j < nAtom_; ++j)
            for(int d = 0; d < 3; ++d)
                atoms(j, d) = params_[3*(std::size_t)j + d];
        // [M2] 多成分源なら非干渉和で強度を計算
        const VecR I = sources_.empty()
                       ? model_.Intensity(atoms, khat_, Yk_)
                       : model_.IntensityMulti(atoms, khat_, Yk_, sources_);
        const double mean = I.mean();
        std::vector<double> out((std::size_t)I.size());
        for(Eigen::Index p = 0; p < I.size(); ++p)
            out[(std::size_t)p] = I(p)/mean - 1.0;
        return out;
    }

    Mat3R GetAtoms() const
    {
        Mat3R atoms(nAtom_, 3);
        for(int j = 0; j < nAtom_; ++j)
            for(int d = 0; d < 3; ++d)
                atoms(j, d) = params_[3*(std::size_t)j + d];
        return atoms;
    }
};

struct ThMspeaStage2Result
{
    ThMultipleScattering::Mat3R atoms_bohr;   //!< 精密化後の原子座標 [Bohr]
    double rmse = 0.0;    //!< 最終RMSE (chi単位)
    int iterations = 0;   //!< 実行したLM反復数
    bool converged = false;
};

class ThMspeaStage2
{
public:
    using MatC  = ThMultipleScattering::MatC;
    using MatR  = ThMultipleScattering::MatR;
    using VecR  = ThMultipleScattering::VecR;
    using Mat3R = ThMultipleScattering::Mat3R;

    /*!
     * \brief 第2段階を実行する。
     * \param model      多重散乱モデル
     * \param khat       データ画素方向 (3,Np)
     * \param Yk         Yテーブル (nL,Np)
     * \param chiObs     観測ホログラムchi (Np)
     * \param atoms0     初期原子座標 (nAtom,3) [Bohr]
     * \param ctx        ログ/キャンセル
     * \param maxIter    最大反復数
     * \param delta_bohr 数値微分ステップ [Bohr]
     */
    static ThMspeaStage2Result Run(
        const ThMultipleScattering &model,
        const MatR &khat, const MatC &Yk,
        const VecR &chiObs, const Mat3R &atoms0,
        const ThComputeContext &ctx = ThComputeContext(),
        int maxIter = 40, double delta_bohr = 2.0e-3,
        const std::vector<ThMultipleScattering::VecC> *sources = nullptr)
    {
        ThMspeaForwardFunction func(model, khat, Yk, atoms0, delta_bohr);
        if(sources && !sources->empty()) func.sources_ = *sources;   // [M2]
        ThLevenbergMarquardt lm;
        lm.epsilon = 1.0e-7;

        std::vector<double> vx((std::size_t)chiObs.size(), 0.0);   // データ点数を伝えるダミー
        std::vector<double> vy((std::size_t)chiObs.size());
        for(Eigen::Index p = 0; p < chiObs.size(); ++p) vy[(std::size_t)p] = chiObs(p);

        ThMspeaStage2Result res;
        int convergedCount = 0;
        for(int it = 0; it < maxIter; ++it){
            if(ctx.IsCancelled()) break;
            const bool conv = lm.ProgressOne(func, vx, vy);
            res.iterations = it + 1;
            if((it + 1) % 5 == 0 || conv){
                char buf[160];
                std::snprintf(buf, sizeof(buf),
                              "  [stage2] iter=%d rmse=%.6e lambda=%.3e",
                              it + 1, lm.rmse, lm.lambda);
                ctx.Log(buf);
            }
            if(conv){
                if(++convergedCount >= 2){ res.converged = true; break; }
            }else{
                convergedCount = 0;
            }
        }
        res.atoms_bohr = func.GetAtoms();
        res.rmse = lm.rmse;
        return res;
    }
};

#endif // TH_MSPEA_STAGE2_H
