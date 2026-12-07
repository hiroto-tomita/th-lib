/*!
 * \file ThDipoleTransition.h
 * \brief 光電子角度分布の計算（双極子選択則 + (θ,φ)投影）。Header-only.
 *
 * TMSP62 設計に倣って責務を分離:
 *   - 選択則のみを本クラスが担当（TmDipoleTransition::SelectionRule 相当）。
 *   - [S4b 2026-08-10] 位相シフト δ_l の計算は ThPhaseShift.h に置く。
 *     終状態 SH 係数への位相因子の適用は本クラスの ApplyPhaseShift() が担う。
 *     選択則の直後に掛ける操作であり、選択則と同じ (l',m') 空間の上で閉じるため。
 *   - [ORIG]   - 位相シフト δ_l の計算・適用は ThElectronScattering.h に分離。
 *   - (θ,φ) 投影は ProjectToAngular() で別メソッド化（ThSphericalHarmonics::GetWaveFunction 利用）。
 *
 * 計算する物理量:
 *   終状態 SH 係数 c_{l',m'}（選択則）と、放出角度分布 I(k̂) = |ψ(k̂)|²（投影）。
 *   ψ(k̂) = Σ_{l',m'} c_{l',m'} Y_{l'}^{m'}(θ,φ),  (radial matrix element = 1)
 *
 * 選択則（双極子遷移行列要素の角度成分）:
 * [ORIG]  *   c_{l',m'} += Σ_{m,q: m+q=m'} n(m) · ε_q · G(l',m';1,q;l,m)
 * [ORIG]  *   G は Gaunt 係数 = ∫ Y_{l'}^{m'*} Y_1^{q} Y_l^{m} dΩ（ThGauntCoeff::Gaunt）。
 *   c_{l',m'} += Σ_{m,q: m+q=m'} n(m) · ε_q · c^1(l',m',l,m)
 *   すなわち c_{l',m'} = Σ_m n(m) <Y_{l'm'}| ε^·r^ |Y_{lm}> であり、角度部分の行列要素は
 *     <Y_{l'm'}| ε^·r^ |Y_{lm}> = Σ_q δ_{m',m+q} ε_q c^1(l',m',l,m)
 *   である (MultipleScattering.tex L3084、MS:eq:PED_MatrixElement_0。行番号は 2026-12-06 00:23:06 の版)。
 *   c^1 は Gaunt 係数 c^1(l',m',l,m) = sqrt(4π/3) ∫ Y_{l'm'}^* Y_{1,m'-m} Y_{lm} dΩ
 *   (L3088、ThGauntCoeff::GauntDipole(l',m',l,m,1))。
 *   ε_q は下の偏光球面成分 (ThLightPolarization の展開係数) で、L3059 の ε_μ と同じ量である。
 *   このとき ε^·r^ = sqrt(4π/3) Σ_q ε_q Y_{1q} が成り立つ (L3067、MS:eq:PolarizationOperator_0)。
 *   Wigner-3j から Δl=±1, m'=m+q が自動的に課される。
 *
 * 偏光球面成分（ThLightPolarization と同一規約）:
 *   ε_{-1} = (1/√2)(Ex + iEy),  ε_0 = Ez,  ε_{+1} = (1/√2)(-Ex + iEy)
 *
 * データフロー:
 *   初期状態 ThCoeffSH(shell l)
 *     → SelectionRule(l_plus1, l_minus1)            : 終状態 ThCoeffSH(shell l±1)
 *     → ApplyPhaseShift(coeff, delta)                 : (-i)^l' e^{iδ_l'} を乗算
 *     [ORIG]     → ThElectronScattering::ApplyPhaseShift()       : (-i)^l' e^{iδ_l'} を乗算
 *     → ProjectToAngular()                            : I(θ,φ) = |Σ c_lm Y_lm|²
 *
 * Uses:
 *   ThCoeffSH            (ThCoeffSH.h)            — (l,m) 係数コンテナ
 *   ThLightPolarization  (ThLightPolarization.h)  — 偏光（photon.GetE(q,index)）
 *   ThGauntCoeff         (ThGauntCoeff.h)         — Gaunt 係数
 *   ThSphericalHarmonics (th_spherical_harmonics.h) — 球面調和関数・波動関数評価
 *
 * 出力グリッド（ProjectToAngular）:
 *   theta_i = pi * i / (nTheta - 1),  i = 0 .. nTheta-1
 *   phi_j   = 2*pi * j / nPhi,        j = 0 .. nPhi-1
 *   out[i * nPhi + j] = I(theta_i, phi_j)
 */

#ifndef TH_DIPOLE_TRANSITION_H
#define TH_DIPOLE_TRANSITION_H

#include "ThGauntCoeff.h"
#include "th_spherical_harmonics.h"
#include "ThCoeffSH.h"
#include "ThLightPolarization.h"

#include <complex>
#include <vector>
#include <cmath>
#include <cstddef>
#include <cstdlib>

#include "PhysicalConst.h"

// 選択則 + 位相因子の適用 + (theta, phi)投影 (delta_l の計算は ThPhaseShift へ分離)
class ThDipoleTransition
{
public:
    /*!
     * \brief 双極子選択則。l_plus1 / l_minus1 で l'=l±1 チャネルを選択し、
     *        終状態SH係数 c_{l',m'} をコヒーレントに合算する。
     * \param final_state   出力: 終状態SH係数（内部で lmax+1 に初期化）
     * \param initial_state 初期状態SH係数 n(l,m)
     * \param photon        偏光（photon.GetE(q, idx_photon)）
     * \param idx_photon    光コンポーネント番号（非偏光で 0 or 1）
     * \param l_plus1     true なら l'=l+1 チャネルを含める
     * \param l_minus1    true なら l'=l-1 チャネルを含める
     */
    static void SelectionRule(
        ThCoeffSH<std::complex<long double>> &final_state,
        const ThCoeffSH<std::complex<long double>> &initial_state,
        const ThLightPolarization& photon, int idx_photon=0,
        bool l_plus1=true, bool l_minus1=false)
    {
        const int lmax = initial_state.GetLMax();
        //終状態は l'=l±1 を含むため lmax+1 で確保・初期化（両チャネルを同一コンテナへ累積）
        final_state.Resize(lmax+1); final_state.Zero();
        for(int li=0; li<=lmax; ++li){
            for(int mi=-li; mi<=li; ++mi){
                const std::complex<long double> &init = initial_state(li, mi);
                for(int me=-1; me<=1; ++me){
                    const int mf = mi + me;
                    const std::complex<long double> eps = photon.GetE(me, idx_photon);
                    //l' = l+1 channel
                    if(l_plus1){
                        const int lf = li + 1;
                        if(std::abs(mf) <= lf){
// [ORIG]                             const long double gaunt = ThGauntCoeff::Gaunt(lf, mf, 1, me, li, mi);
                            const long double gaunt = ThGauntCoeff::GauntDipole(lf, mf, li, mi, 1);
                            final_state(lf, mf) += init * eps * gaunt;
                        }
                    }
                    // l' = l-1 チャネル
                    if(l_minus1){
                        const long lf = li - 1;
                        if(lf>=0 && std::abs(mf)<=lf){
// [ORIG]                             const long double gaunt = ThGauntCoeff::Gaunt(
// [ORIG]                                 static_cast<int>(lf), static_cast<int>(mf), 1, me,
// [ORIG]                                 static_cast<int>(li), static_cast<int>(mi));
                            const long double gaunt = ThGauntCoeff::GauntDipole(static_cast<int>(lf), mf, li, mi, 1);
                            final_state(lf, mf) += init * eps * gaunt;
                        }
                    }
                }
            }
        }
    }

    // ============================================================
    // 位相因子の適用
    //
    // [S4b 2026-08-10] ThElectronScattering から移した。移行前は同クラスが
    // std::map<int,double> で delta_l を保持し、メソッドが暗黙にそれを読んで
    // いた。ここでは delta_l を引数で受け取る静的関数とし、状態を持たない。
    // delta_l の供給元 (ThPhaseShift の戻り値、UI 入力、定数) を呼び出し側が
    // 選べるようにするためである。ThPhaseShift も delta_l を保持しない。
    // ============================================================

    /*!
     * \brief 部分波因子 (-i)^l e^{i delta_l} を返す。
     *
     * 終状態の外向き球面波が持つ位相である。散乱体の t 行列が
     * e^{i delta_l} sin(delta_l) という往復2回分の位相を持つのに対し、
     * ここは放出源から出ていく片道分なので e^{i delta_l} の1乗である。
     * (-i)^l は自由球面波 h_l(kr) -> (-i)^{l+1} e^{ikr}/(kr) の漸近形に
     * 由来する l 依存の位相で、平面波展開の i^l と対をなす。
     *
     * \param l         軌道量子数 (l >= 0)
     * \param delta_rad 位相シフト delta_l [rad]
     * \return (-i)^l e^{i delta_l}
     */
    static std::complex<long double> PhaseFactor(int l, long double delta_rad)
    {
        const std::complex<long double> minus_i(0.0L, -1.0L);
        const std::complex<long double> I(0.0L, 1.0L);
        return std::pow(minus_i, l) * std::exp(I*delta_rad);
    }

    /*!
     * \brief 終状態 SH 係数の各シェル l に PhaseFactor(l, delta[l]) を乗算する。
     *
     *     coeff(l,m) <- (-i)^l e^{i delta_l} coeff(l,m)
     *
     * 位相因子は m に依らないので、同一シェルの (2l+1) 個へ同じ値を掛ける。
     * 球対称ポテンシャルでは散乱が (l,m) について対角であることの反映である。
     *
     * delta のサイズを超える l は delta_l = 0 として扱う。移行前の
     * ThElectronScattering が std::map の未設定要素に0を返していた挙動と
     * 同じ意味である。呼び出し側が delta を lmax まで用意しない場合
     * (選択則が l+1 チャネルを開いて終状態の lmax が初期状態より1つ大きい
     * 場合など) に、その l は位相を持たない自由解として扱われる。
     *
     * \param coeff 入出力: 終状態 SH 展開係数
     * \param delta 位相シフト delta_l [rad]。添字は l そのもの
     */
    static void ApplyPhaseShift(
        ThCoeffSH<std::complex<long double>> &coeff,
        const std::vector<long double> &delta)
    {
        const int lmax = coeff.GetLMax();
        for(int l = 0; l <= lmax; ++l){
            const long li = l;
            const long double d = (li < delta.size()) ? delta[li] : 0.0L;
            const std::complex<long double> factor = PhaseFactor(l,d);
            for(int m = -l; m <= l; ++m){
                coeff(l,m) *= factor;
            }
        }
    }

    /*!
     * \brief 終状態SH展開係数を(theta, phi)グリッドに投影し、強度 I=|psi|^2 を出力する。
     *        psi = sum_{l,m} c_{lm} Y_{lm}
     * \param final_state 位相付き終状態 SH 係数
     * \param n_theta     θ グリッド数 (>= 1)
     * \param n_phi       φ グリッド数 (>= 1)
     * \param out        出力: out[ith*nPhi+iph] = I(θ_i, φ_j)
     */
    static void ProjectToAngular(
        const ThCoeffSH<std::complex<long double>> &final_state,
        int n_theta, int n_phi, std::vector<float> &out)
    {
        out.assign(static_cast<long>(n_theta*n_phi), 0.0f);
        if(n_theta<1 || n_phi<1) return;
        ThSphericalHarmonics sh;
        for(int ith=0; ith<n_theta; ++ith){
            const long double theta = (n_theta>1) ? (cnst::pi*ith/(n_theta-1)) : 0.0L;
            for(int iph=0; iph<n_phi; ++iph){
                const long double phi = 2.0L * cnst::pi * iph / n_phi;
                const std::complex<long double> psi = sh.GetWaveFunction(final_state, theta, phi);
                out[static_cast<long>(ith*n_phi + iph)] = static_cast<float>(std::norm(psi));
            }
        }
    }
};



#endif
