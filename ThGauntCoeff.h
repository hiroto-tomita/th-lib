#ifndef THGAUNTCOEFF_H
#define THGAUNTCOEFF_H


#include "ThWigner3j.h"
#include <cmath>


/*!
 * @file ThGauntCoeff.h
 * @brief Gaunt係数の計算
 * Wigner 3j記号を用いて球面調和関数の三重積分 (Gaunt係数) を解析的に計算する。
 * 以下の2種類の形式を提供する:
 *
 *   G(l1m1; l2m2; l3m3)
 *     = (-1)^{m1} sqrt{ (2*l1+1)(2*l2+1)(2*l3+1)/(4π) }
 *       * (l1 l2 l3 | 0  0  0) * (l1  l2  l3 | -m1 m2 m3)
 *
 *   c^v(l'm'; lm)
 *     = sqrt{4π/(2v+1)} * G(l'm'; v,m'-m; l,m)
 *
 * c^v は光電子励起過程の双極子遷移行列要素の計算で用いられる形式である。
 * 光電子分光の双極子遷移では v=1 を用いる。
 *
 * 参考: S.M. Goldberg et al., J. Electron Spectrosc. 21, 285 (1981)
 */

class ThGauntCoeff
{
public:
    static long double Gaunt(
        int l1, int m1,
        int l2, int m2,
        int l3, int m3)
    {
        //! 保存則チェック
        if(-m1+m2+m3 != 0) return 0.0L;
        //! パリティチェック
        if((l1+l2+l3)%2 != 0) return 0.0L;
        const long double pi = std::acos(-1.0L);
        long double prefac = std::sqrt( (long double)((2*l1+1)*(2*l2+1)*(2*l3+1)) / (4.0L*pi) );
        long double w0 = ThWigner3j::Compute(l1,   0, l2,  0, l3,  0);
        long double wm = ThWigner3j::Compute(l1, -m1, l2, m2, l3, m3);
        //(-1)^{m1}
        long double phase = (std::abs(m1)%2 == 0) ? 1.0L : -1.0L;
        return phase * prefac * w0 * wm;
    }

    /*!
     * @brief Goldberg 形式の Gaunt 係数
     *
     * 双極子遷移では nu = 1, m'=m+q (q=-1,0,+1).
     * @param l_f  終状態の軌道量子数 l'
     * @param m_f  終状態の磁気量子数 m'
     * @param l_i  初期状態の軌道量子数 l
     * @param m_i  初期状態の磁気量子数 m
     * @param nu  多重極次数 ν (双極子=1, 四重極=2, ...)
     */
    static long double GauntDipole(
        int l_f, int m_f,
        int l_i, int m_i,
        int nu)
    {
        const long double pi = std::acos(-1.0L);
        long double prefac = std::sqrt(4.0L*pi / (2.0L*nu + 1.0L));
        return prefac * Gaunt(l_f, m_f, nu, m_f-m_i, l_i, m_i);
    }
};

#endif // THGAUNTCOEFF_H
