/*!
 * \file ThFista.h
 * \brief FISTA (加速近接勾配法) による L1 正則化最小二乗ソルバ。
 *
 * 解く問題:
 *   min_x  (1/2) ||K x - y||^2 + lam ||x||_1
 *   s.t.   0 <= x <= ub  (非負 + box 制約)
 *
 * 実装:
 *   - 近接写像は非負 soft-threshold と box 射影の合成。
 *   - 加速は Nesterov 系列 t_{k+1} = (1 + sqrt(1+4 t_k^2))/2。
 *   - リプシッツ定数 (||K||_2^2 以上) は呼び出し側が与える
 *     (べき乗法ヘルパ EstimateLipschitz を提供)。
 *
 * [NEW 2026-07-17] MSPEA (mspea_stage1.h) から汎用部品として分離。
 */

#ifndef TH_FISTA_H
#define TH_FISTA_H

#include <Eigen/Dense>
#include <cmath>

class ThFista
{
public:
    using MatR = Eigen::MatrixXd;
    using VecR = Eigen::VectorXd;

    /*!
     * \brief 非負 + box 制約付き FISTA。
     * \param K       設計行列 (Np, Ns)
     * \param y       データ (Np)
     * \param lam     L1 正則化係数
     * \param Lip     リプシッツ定数 (||K||_2^2 以上)
     * \param ub      box 上限 (要素ごと)
     * \param iters   反復回数
     * \param x       [in/out] 解 (warm start 可。サイズ不一致なら0初期化)
     */
    static void SolveNonneg(const MatR &K, const VecR &y, double lam, double Lip,
                            const VecR &ub, int iters, VecR &x)
    {
        const Eigen::Index n = K.cols();
        if(x.size() != n) x = VecR::Zero(n);
        VecR z = x, xn(n);
        double tk = 1.0;
        for(int it = 0; it < iters; ++it){
            VecR grad = K.transpose()*(K*z - y);
            xn = ((z - grad/Lip).array() - lam/Lip).matrix();
            xn = xn.cwiseMax(0.0).cwiseMin(ub);
            const double tn = 0.5*(1.0 + std::sqrt(1.0 + 4.0*tk*tk));
            z = xn + ((tk - 1.0)/tn)*(xn - x);
            x = xn; tk = tn;
        }
    }

    /*!
     * \brief べき乗法による ||K||_2^2 の推定 (安全率 1.05 倍)。
     */
    static double EstimateLipschitz(const MatR &K, int iters = 30)
    {
        VecR v = VecR::Random(K.cols());
        double nv = 1.0;
        for(int p = 0; p < iters; ++p){
            VecR w = K.transpose()*(K*v);
            nv = w.norm();
            if(nv <= 0.0) return 1.0;
            v = w/nv;
        }
        return nv*1.05;
    }
};

#endif // TH_FISTA_H
