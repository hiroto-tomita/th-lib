#ifndef THCLEBSCHGORDAN_H
#define THCLEBSCHGORDAN_H

#include "ThWigner3j.h"
#include <cmath>
#include <cstdlib>

/*!
 * @file ThClebschGordan.h
 * @brief Gaunt 係数 (DLMF 34.3.22)。Header-only.
 *
 * 定義 (DLMF 34.3.22。§34.3(vii) は右辺を Gaunt coefficient と呼ぶ):
 *   G(l1,m1,l2,m2,l3,m3) = ∫ Y_{l1,m1} Y_{l2,m2} Y_{l3,m3} dΩ      (どの Y にも共役を付けない)
 *     = sqrt( (2l1+1)(2l2+1)(2l3+1) / (4π) ) (l1 l2 l3 | 0 0 0) (l1 l2 l3 | m1 m2 m3)
 *   (j1 j2 j3 | m1 m2 m3) は Wigner 3j 記号 (ThWigner3j::Compute、DLMF 34.2.4)。
 *
 * Y_{l,m} の規約 (DLMF 14.30.1、14.30.6):
 *   Ferrers 関数 P_l^m で作り、Condon-Shortley の位相 (-1)^m を含む。
 *   Y_{l,-m} = (-1)^m conj(Y_{l,m})。th_spherical_harmonics.h、MultipleScattering.tex と同じ規約。
 *
 * 非ゼロの必要条件 (十分条件ではない。例 G(2,0,3,-2,3,2) = 0):
 *   l_i >= 0、|m_i| <= l_i (34.2.2)、m1+m2+m3 = 0 (34.2.3)、
 *   |l1-l2| <= l3 <= l1+l2 (34.2.1)、l1+l2+l3 が偶数 (34.3.5)。
 *   これらに当たれば、3j 記号を計算せずに厳密な 0 を返す。
 *
 * 共役の付く形と CG 係数の積 (DLMF 34.1.1 から導く):
 *   ∫ Y_{l1,m1} Y_{l2,m2} Y*_{l3,m3} dΩ = (-1)^{m3} G(l1,m1,l2,m2,l3,-m3)
 *     = sqrt( (2l1+1)(2l2+1) / (4π(2l3+1)) ) <l1 0, l2 0 | l3 0> <l1 m1, l2 m2 | l3 m3>
 *
 * Goldberg 形式と双極子の角度部分:
 *   c^k(l',m',l,m) = sqrt(4π/(2k+1)) ∫ Y*_{l'm'} Y_{k,m'-m} Y_{lm} dΩ
 *                  = sqrt(4π/(2k+1)) (-1)^{m'} G(l',-m',k,m'-m,l,m)
 *   MultipleScattering.tex の双極子の係数 (2026-12-07 の版の L3099) は
 *   C_{μ,L'L} = δ_{m',m+μ} sqrt(4π/3) (-1)^{m+μ} G(l,m,1,μ,l',-m-μ) で、c^1(l',m',l,m) δ_{μ,m'-m} に等しい。
 *
 * ThGauntCoeff::Gaunt との違い:
 *   ThGauntCoeff::Gaunt(l1,m1,...) は 1 番目の Y に共役が付く ∫ Y*_{l1,m1} Y_{l2,m2} Y_{l3,m3} dΩ で、
 *   (-1)^{m1} ThClebschGordan::Gaunt(l1,-m1,l2,m2,l3,m3) に等しい。
 */

class ThClebschGordan{
protected:
    long double Combination(long n, long r){
        long p1 = r+1;
        long p2 = n-r;
        long double v1 = 1.0L;
        long double v2 = 1.0L;
        for(long i=p1; i<=n; i++){ v1 *= i; }
        for(long i=2; i<=p2; i++){ v2 *= i; }
        long double rs = v1 / v2;
        return rs;
    }

public:
    /*!
     * @brief Gaunt 係数 G(l1,m1,l2,m2,l3,m3) = ∫ Y_{l1,m1} Y_{l2,m2} Y_{l3,m3} dΩ (DLMF 34.3.22)
     *
     * 前因子の (2l1+1)(2l2+1)(2l3+1) は long double で掛ける (int の桁あふれを避ける。積は厳密)。
     * @return 非ゼロの必要条件に当たるときは厳密な 0
     */
    static long double Gaunt(
        int l1, int m1,
        int l2, int m2,
        int l3, int m3)
    {
        //--- 非ゼロの必要条件 ---
        if(l1<0 || l2<0 || l3<0) return 0.0L;
        if(std::abs(m1)>l1 || std::abs(m2)>l2 || std::abs(m3)>l3) return 0.0L;  // 34.2.2
        if(m1+m2+m3 != 0) return 0.0L;                                         // 34.2.3
        if(l3 < std::abs(l1-l2) || l3 > l1+l2) return 0.0L;                    // 34.2.1
        if((l1+l2+l3)%2 != 0) return 0.0L;                                     // 34.3.5
        //--- 34.3.22 の右辺 ---
        const long double pi = std::acos(-1.0L);
        const long double dim = (long double)(2*l1+1) * (long double)(2*l2+1) * (long double)(2*l3+1);
        const long double prefac = std::sqrt(dim / (4.0L*pi));
        const long double w0 = ThWigner3j::Compute(l1,  0, l2,  0, l3,  0);
        const long double wm = ThWigner3j::Compute(l1, m1, l2, m2, l3, m3);
        return prefac * w0 * wm;
    }
};


#endif // THCLEBSCHGORDAN_H
