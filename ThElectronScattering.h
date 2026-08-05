/*!
 * \file ThElectronScattering.h
 * \brief 連続状態電子の散乱位相シフト δ_l の計算（原子単位系）。
 *        TMSP62 TmCalculateScattering の責務（位相シフト計算）に相当する。
 *
 * 役割（ThPhotoAngular から分離）:
 *   - 動径 Schrödinger 方程式を Runge-Kutta 4 次（RK4）法で積分し、
 *     マフィンティン半径 a での対数微分を自由解（球 Bessel/Neumann）に整合させて
 *     位相シフト δ_l を求める。
 *   - 部分波因子 (-i)^l · e^{iδ_l} を終状態 SH 係数（ThCoeffSH）へ適用する。
 *
 * 単位系: 原子単位 (a.u.)  長さ=Bohr, エネルギー=Hartree, hbar=m_e=e=1。
 *   運動エネルギー E = k²/2,  k = sqrt(2E)  [Bohr^-1]
 *   u_l(r) = r·R_l(r) に対する動径方程式:
 *       u_l''(r) = [ l(l+1)/r² + 2V(r) − k² ] u_l(r)
 *   状態ベクトル y = (u_l, u_l')^T,  dy/dr = A_l(r) y,
 *       A_l(r) = [[0, 1], [l(l+1)/r² + 2V(r) − k², 0]]
 *   a での整合（r>a で V=0, R_l = cosδ_l j_l(kr) − sinδ_l y_l(kr)）:
 *       γ_l = R_l'(a)/R_l(a) = u'(a)/u(a) − 1/a
 *       tan δ_l = [γ_l j_l(ka) − k j_l'(ka)] / [γ_l y_l(ka) − k y_l'(ka)]
 *
 * 注: Eigen には汎用 ODE ソルバが無いため RK4 を自前実装する。
 *     状態ベクトル・係数行列の演算に Eigen を用いる。
 *
 * [MODIFIED 2026-06-15] 新規作成
 */

#ifndef TH_ELECTRON_SCATTERING_H
#define TH_ELECTRON_SCATTERING_H

#include "ThCoeffSH.h"
#include "ThAtomicPotential.h"
#include "th_bessel.h"

#include <Eigen/Dense>
#include <complex>
#include <map>
#include <cmath>
#include <stdexcept>

#ifndef M_PI
#  define M_PI 3.14159265358979323846
#endif

class ThElectronScattering
{
public:
    using State = Eigen::Matrix<long double, 2, 1>;   // y = (u, u')^T

    // ============================================================
    // RK4 による位相シフト計算（TmCalculateScattering 相当）
    // ============================================================

    /*!
     * \brief 全 l (0..lmax) の位相シフト δ_l を RK4 で計算し内部に格納する。
     * \param pot         原子ポテンシャル（原子単位系, マフィンティン）
     * \param Ek_hartree  光電子の運動エネルギー [Hartree]
     * \param lmax        計算する最大 l
     * \param r0          積分開始点 [Bohr]（既定 1e-4）
     * \param Nstep       RK4 ステップ数（既定 4000）
     */
    void ComputePhaseShifts(const ThAtomicPotential& pot,
                            double Ek_hartree, int lmax,
                            double r0 = 1.0e-4, int Nstep = 4000)
    {
        if(Ek_hartree <= 0.0)
            throw std::invalid_argument("ThElectronScattering::ComputePhaseShifts: Ek <= 0");
        if(lmax < 0)
            throw std::invalid_argument("ThElectronScattering::ComputePhaseShifts: lmax < 0");

        const long double k = std::sqrt(2.0L * static_cast<long double>(Ek_hartree));
        for(int l = 0; l <= lmax; ++l){
            delta_[l] = ComputePhaseShiftL(pot, static_cast<double>(k), l, r0, Nstep);
        }
    }

    /*!
     * \brief 単一 l の位相シフト δ_l を RK4 積分 + 自由解整合で計算する。
     * \param pot    原子ポテンシャル
     * \param k      光電子波数 [Bohr^-1]
     * \param l      軌道量子数
     * \param r0     積分開始点 [Bohr]
     * \param Nstep  RK4 ステップ数
     * \return δ_l [rad]
     */
    double ComputePhaseShiftL(const ThAtomicPotential& pot,
                              double k, int l, double r0, int Nstep) const
    {
        if(Nstep < 1)
            throw std::invalid_argument("ThElectronScattering::ComputePhaseShiftL: Nstep < 1");

        const long double kk = static_cast<long double>(k);
        const long double a  = pot.a_bohr;                 // マフィンティン半径 [Bohr]
        const long double r0L = static_cast<long double>(r0);
        if(a <= r0L)
            throw std::invalid_argument("ThElectronScattering::ComputePhaseShiftL: a_bohr <= r0");

        const long double h = (a - r0L) / static_cast<long double>(Nstep);

        // 初期条件: r0 で u ~ r^{l+1}, u' ~ (l+1) r^l
        State y;
        y(0) = std::pow(r0L, static_cast<long double>(l + 1));
        y(1) = static_cast<long double>(l + 1) * std::pow(r0L, static_cast<long double>(l));

        // RK4 積分: r0 → a
        long double r = r0L;
        for(int i = 0; i < Nstep; ++i){
            y = rk4Step(static_cast<double>(r), static_cast<double>(h), l, k, pot, y);
            r += h;
        }
        // r は数値的に a に到達

        const long double u  = y(0);
        const long double up = y(1);

        // R_l の対数微分 γ_l = u'/u − 1/a
        long double gamma;
        if(std::abs(u) < 1.0e-300L) gamma = 1.0e+30L;       // 節点近傍の保護
        else                        gamma = up / u - 1.0L / a;

        // 自由解への整合
        const long double ka  = kk * a;
        // [2026-08-05] th_bessel.h の全次数一括インターフェイスへ移行。
        // 4つの表を作って l 番目を取る。同じ ka で l を走査する場合は、
        // 呼び出し側 (ComputePhaseShifts) で表を1回だけ作る方が速い。
        // [ORIG] const long double jl  = ThBessel::sf_sph_bessel(l, ka);
        // [ORIG] const long double yl  = ThBessel::sf_sph_neumann(l, ka);
        // [ORIG] const long double jlp = ThBessel::sf_sph_bessel_deriv(l, ka);
        // [ORIG] const long double ylp = SphNeumannDerivative(l, ka);
        std::vector<long double> jt, yt, jpt, ypt;
        ThBessel::sf_sph_bessel      (l, ka, jt);
        ThBessel::sf_sph_neumann     (l, ka, yt);
        ThBessel::sf_sph_bessel_deriv(l, ka, jpt);
        ThBessel::sf_sph_neumann_deriv(l, ka, ypt);
        const long double jl  = jt [(std::size_t)l];
        const long double yl  = yt [(std::size_t)l];
        const long double jlp = jpt[(std::size_t)l];
        const long double ylp = ypt[(std::size_t)l];

        const long double num = gamma * jl - kk * jlp;
        const long double den = gamma * yl - kk * ylp;

        // 主値 δ_l ∈ (-π/2, π/2]。atan2 ではなく atan(num/den) を使う理由:
        // 位相シフトは mod π の不定性を持ち、自由極限 V→0 で δ_l→0 となる連続な
        // 分枝（主値）を選ぶ必要がある。atan2 は den<0 のとき誤った分枝(±π)を返す。
        long double delta;
        if(std::abs(den) < 1.0e-300L)
            delta = (num >= 0.0L) ? (static_cast<long double>(M_PI) * 0.5L)
                                  : (-static_cast<long double>(M_PI) * 0.5L);
        else
            delta = std::atan(num / den);
        return static_cast<double>(delta);   // δ_l [rad]
    }

    // ============================================================
    // 手動設定（UI 由来の δ をそのまま使う経路）
    // ============================================================

    //! l に対する δ_l [rad] を設定する。
    void SetPhaseShift(int l, double delta_rad) { delta_[l] = delta_rad; }

    //! δ_l [rad] を返す（未設定は 0）。
    double GetPhaseShift(int l) const
    {
        auto it = delta_.find(l);
        return (it == delta_.end()) ? 0.0 : it->second;
    }

    // ============================================================
    // 位相因子の適用
    // ============================================================

    //! 部分波因子 (-i)^l · e^{iδ_l} を返す。
    std::complex<long double> GetPhaseFactor(int l) const
    {
        const std::complex<long double> minus_i(0.0L, -1.0L);
        const std::complex<long double> I(0.0L, 1.0L);
        const long double delta = static_cast<long double>(GetPhaseShift(l));
        return std::pow(minus_i, l) * std::exp(I * delta);
    }

    /*!
     * \brief 終状態 SH 係数の各シェル l に GetPhaseFactor(l) を乗算する。
     *        coeff(l,m) ← (-i)^l e^{iδ_l} · coeff(l,m)
     */
    void ApplyPhaseShift(ThCoeffSH<std::complex<long double>>& coeff) const
    {
        const long lmax = coeff.GetLMax();
        for(long l = 0; l <= lmax; ++l){
            const std::complex<long double> factor = GetPhaseFactor(static_cast<int>(l));
            for(long m = -l; m <= l; ++m){
                coeff(l, m) *= factor;
            }
        }
    }

private:
    std::map<int, double> delta_;   // l -> δ_l [rad]

    //! 導関数 dy/dr = A_l(r) y。A_l(r) = [[0,1],[l(l+1)/r²+2V(r)−k², 0]]
    State deriv(double r, int l, double k,
               const ThAtomicPotential& pot, const State& y) const
    {
        const long double rL = static_cast<long double>(r);
        const long double kk = static_cast<long double>(k);
        const long double Vr = pot.GetV(rL);                      // [Hartree]
        const long double cent = static_cast<long double>(l) * static_cast<long double>(l + 1)
                                 / (rL * rL);
        Eigen::Matrix<long double, 2, 2> A;
        A << 0.0L,                       1.0L,
             cent + 2.0L * Vr - kk * kk, 0.0L;
        return A * y;
    }

    //! RK4 を 1 ステップ進める。y_{n+1} = y_n + (h/6)(k1 + 2k2 + 2k3 + k4)
    State rk4Step(double r, double h, int l, double k,
                  const ThAtomicPotential& pot, const State& y) const
    {
        const State k1 = deriv(r,            l, k, pot, y);
        const State k2 = deriv(r + 0.5 * h,  l, k, pot, y + (0.5L * static_cast<long double>(h)) * k1);
        const State k3 = deriv(r + 0.5 * h,  l, k, pot, y + (0.5L * static_cast<long double>(h)) * k2);
        const State k4 = deriv(r + h,        l, k, pot, y + (static_cast<long double>(h)) * k3);
        return y + (static_cast<long double>(h) / 6.0L) * (k1 + 2.0L * k2 + 2.0L * k3 + k4);
    }

    // [2026-08-05] SphNeumannDerivative を削除した。
    // th_bessel.h に sf_sph_neumann_deriv が実装されたため、本クラスで
    // 漸化式を二重に持つ理由がなくなった。呼び出し元は ThBessel へ移行済み。
    // [ORIG] //! 球 Neumann 関数の導関数 y_l'(x)（th_bessel.h に未定義のため漸化式で算出）。
    // [ORIG] //! y_0'(x) = -y_1(x),  y_l'(x) = y_{l-1}(x) - (l+1)/x · y_l(x)
    // [ORIG] static long double SphNeumannDerivative(int l, long double x)
    // [ORIG] {
    // [ORIG]     if(l < 0) throw std::invalid_argument("ThElectronScattering::SphNeumannDerivative: l < 0");
    // [ORIG]     if(l == 0) return -ThBessel::sf_sph_neumann(1, x);
    // [ORIG]     return ThBessel::sf_sph_neumann(l - 1, x)
    // [ORIG]            - static_cast<long double>(l + 1) / x * ThBessel::sf_sph_neumann(l, x);
    // [ORIG] }
};

#endif // TH_ELECTRON_SCATTERING_H
