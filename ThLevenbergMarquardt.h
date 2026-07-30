#ifndef THLEVENBERGMARQUARDT_H
#define THLEVENBERGMARQUARDT_H


#include <vector>
#include <cmath>
#include <algorithm>
#include <stdexcept>

#include "ThLUDecomposition.h"


//--------------------------------
//抽象基底クラス: モデル関数のインターフェイス
//--------------------------------

/*!
 * @class ThLMFunction
 * @brief Levenberg-Marquardt法に渡すモデル関数の抽象基底クラス
 * 派生クラスは Calculate() を実装して具体的なモデル f(x;β) を定義。
 * パラメータは params に格納し、数値微分のステップは paramsDelta で指定。
 */
class ThLMFunction{
public:
    std::vector<double> params_;       //! Fitting parameter β
    std::vector<double> paramsDelta_;  //! 数値微分のステップ δ

    ThLMFunction() {}
    virtual ~ThLMFunction() {}

    /**
     * @brief f(vx; β) を計算して返す（純粋仮想関数）
     * @param vx: 独立変数ベクトル
     * @return
     */
    virtual std::vector<double> Calculate(const std::vector<double>& vx) = 0;

    /**
     * @brief β += Δβ でパラメータを更新
     * @param delta: Parameter update vector
     */
    virtual void UpdateParameter(const std::vector<double>& delta)
    {
        for(size_t i=0; i<params_.size(); i++){
            params_[i] += delta[i];
        }
    }
};


//--------------------------------
// Levenberg-Marquardt フィッティングエンジン
//--------------------------------

/**
 * @class ThLevenbergMarquardt
 * @brief Levenberg-Marquardt法による非線形最小二乗フィッティングエンジン。
 * ProgressOne() を繰り返し呼ぶことで反復最適化を実行。
 * Jacobian行列は中央差分による数値微分で自動計算。
 * 正規方程式 (J^T J + λ I) Δβ = J^T r は ThLUDecomposition で解く。
 */
class ThLevenbergMarquardt{
public:
    double epsilon  = 1.0e-6;  //収束判定閾値
    double lambda   = 1.0e-2;  //Damping factor λ
    double lambdaUp =   10.0;  //残差増加時に λ に乗算する倍率
    double lambdaDn =    0.1;  //残差減少時に λ に乗算する倍率
    std::vector<double> vr;  //Residual vector
    double rmse = 0.0;

    /**
     * @brief 反復計算を実行。
     * 1. 現在のパラメータでモデル関数を計算し残差を得る
     * 2. Jacobian行列を計算
     * 3. 正規方程式を解きパラメータ更新ベクトルを得る
     * 4. パラメータを更新しRMSEを評価
     * 5. RMSEが改善すればλを減少、悪化すればパラメータを戻してλを増加させる
     * 6. 収束条件を判定
     * @param func: モデル関数オブジェクト
     * @param vx: 独立変数ベクトル
     * @param vy: 従属変数ベクトル
     * @return 収束した場合 true、未収束の場合 false
     */
    bool ProgressOne(
        ThLMFunction& func,
        const std::vector<double>& vx,
        const std::vector<double>& vy)
    {
        std::vector<double> fy = func.Calculate(vx);
        vr = CalcResiduals(fy, vy);
        double rmse_prev = rmse;
        rmse = CalcRMSE(vr);
        // J[m: data][j: param]
        auto J = CalcJacobian(func, vx);
        //正規方程式を解いてパラメータ更新量を取得
        std::vector<double> delta_param = SolveNormalEquations(J, vr, lambda);
        //パラメータを仮更新してRMSEを評価
        std::vector<double> saved = func.params_;
        func.UpdateParameter(delta_param);
        std::vector<double> fy_new = func.Calculate(vx);
        std::vector<double> vr_new = CalcResiduals(fy_new, vy);
        double rmse_new = CalcRMSE(vr_new);
        if(rmse_new<rmse){
            //IMPROVE: λを減らしてGauss-Newton方向へ
            lambda *= lambdaDn;
            lambda = std::max(lambda, 1.0e-10);
        }else{
            //DETERIORATION: λを増やして最急降下方向へ
            func.params_ = saved;
            lambda *= lambdaUp;
            lambda = std::min(lambda, 1.0e+10);
        }
        if(rmse_prev==0.0) {return false;}
        return std::abs(rmse_new / rmse_prev - 1.0) < epsilon;
    }

private:
    /**
     * @brief Calculate residual vector vr = vy - f(vx; β)
     * @param fy: モデル関数の計算値 f(vx; β)
     * @param vy: 従属変数ベクトル(データ)
     * @return Residual vector (size = number of data)
     */
    std::vector<double> CalcResiduals(
        const std::vector<double>& fy,
        const std::vector<double>& vy)
    {
        std::vector<double> r(vy.size());
        for(size_t i=0; i<vy.size(); i++){
            r[i] = vy[i] - fy[i];
        }
        return r;
    }

    /**
     * @brief Calculate RMSE
     * @param vr: Residual vector
     * @return RMSE value
     */
    double CalcRMSE(const std::vector<double>& vr)
    {
        double s = 0.0;
        for(size_t i=0; i<vr.size(); i++){
            s += vr[i]*vr[i];
        }
        double rmse = std::sqrt(s/vr.size());
        return rmse;
    }

    /**
     * @brief 中央差分でJacobian行列 J を計算。
     *   - Row index    j: Data [0, m-1]
     *   - Column index i: Parameter [0, n-1]
     *   各偏微分は中央差分で近似。
     * @param func: モデル関数オブジェクト
     * @param vx: 独立変数ベクトル
     * @return Jacobian matrix J[data][param]
     */
    std::vector<std::vector<double>> CalcJacobian(
        ThLMFunction& func,
        const std::vector<double>& vx )
    {
        const int m = static_cast<int>(vx.size());  //Number of data
        const int n = static_cast<int>(func.params_.size());  //Number of parameters
        //Jacobian matrix J[m(data)][n(param)]
        std::vector<std::vector<double>> J(m, std::vector<double>(n, 0.0));
        for(int i=0; i<n; i++){
            const double h = func.paramsDelta_[i] * 0.5;
            const double orig = func.params_[i];
            func.params_[i] = orig + h;
            std::vector<double> fyp = func.Calculate(vx);
            func.params_[i] = orig - h;
            std::vector<double> fym = func.Calculate(vx);
            func.params_[i] = orig; //復元
            const double inv2h = 1.0 / (2.0 * h);
            for(int j=0; j<m; j++){
                J[j][i] = (fyp[j] - fym[j]) * inv2h;
            }
        }
        return J;
    }

    /**
     * @brief 正規方程式 (J^T J + λ I) Δβ = J^T r をLU分解で解く
     * @param J: Jacobian matrix J[m: data][n: param]
     * @param r: Residual vector (size m)
     * @param lam: Damping factor λ
     * @return Parameter update vector Δβ (size n)
     */
    std::vector<double> SolveNormalEquations(
        const std::vector<std::vector<double>>& J,
        const std::vector<double>& r,
        double lam )
    {
        const int m = static_cast<int>(r.size());  //Number of data
        const int n = static_cast<int>(J[0].size());  //Number of parameters
        // A = J^T J + λ I
        std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
        for(int i=0; i<n; i++){
            for(int k=0; k<n; k++){
                double s = 0.0;
                for(int j=0; j<m; j++){
                    s += J[j][i] * J[j][k];
                }
                A[i][k] = s;
            }
            A[i][i] += lam;
        }
        // b = J^T r
        std::vector<double> b(n, 0.0);
        for(int i=0; i<n; i++){
            for(int j=0; j<m; j++){
                b[i] += J[j][i] * r[j];
            }
        }
        ThLUDecomposition<double> lu(A);
        lu.solve(b);
        return b;
    }
};

#endif // THLEVENBERGMARQUARDT_H
