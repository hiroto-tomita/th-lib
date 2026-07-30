#ifndef TH_LAGUERRE_H
#define TH_LAGUERRE_H

#include <cmath>
#include <stdexcept>

/**
 * @file th_laguerre.h
 * @brief 連帯 Laguerre 多項式 L_n^(alpha)(x) の計算（ヘッダーオンリー）
 *
 * ============================================================
 * 定義（陽形式）
 * ============================================================
 *
 *   L_n^(alpha)(x) = sum_{l=0}^{n} C(n+alpha, n-l) * (-x)^l / l!
 *
 *   ここで C は二項係数:
 *   C(n+alpha, n-l) = (n+\alpha)! / (n-l)! (\alpha+l)!
 *   Pochhammer記号 (\alpha+l+1)_{n-l} / (n-1)!
 *
 * ============================================================
 * 三項漸化式（数値計算用）
 * ============================================================
 *
 *   L_0^(alpha)(x) = 1
 *   L_1^(alpha)(x) = 1 + alpha - x
 *   L_n^(alpha)(x) = { (2n-1+\alpha-x) L_{n-1}^(alpha)(x)
 *                       - (n-1+\alpha) L_{n-2}^(alpha)(x)
 *                    } / n  [n >= 2]
 *
 * ============================================================
 * 微分公式
 * ============================================================
 *
 *   d/dx L_n^(alpha)(x) = -L_{n-1}^(alpha+1)(x)
 *
 * ============================================================
 * 規格化条件（参考: 水素様原子への応用）
 * ============================================================
 *
 *   \int_0^{\infty} x^{\alpha} e^{-x} L_n^{(alpha)}(x) L_m^(alpha)(x) dx
 *     = Γ(n+alpha+1) / n! * delta_{nm}
 *
 * 水素様波動関数での使用例:
 *   R_{nl}(r) 内の多項式部分: L_{n-l-1}^(2l+1)(rho)  (rho = 2Z_eff*r/n)
 *
 * ============================================================
 * 参考文献
 * ============================================================
 *   - Abramowitz & Stegun, "Handbook of Mathematical Functions", §22.3
 *   - DLMF §18.3 (https://dlmf.nist.gov/18.3)
 *   - Griffiths, "Introduction to Quantum Mechanics", Appendix B
 */

class ThLaguerre
{
public:

    /*!
     * \brief Laguerre 陪多項式 L_n^{(\alpha)}(x) を計算するユーティリティ関数。
     * \param n: 多項式の次数 (n >= 0)
     * \param alpha: parameter (alpha > -1 で直交性が成立)
     * \param x: argument
     * \return L_n^{(\alpha)}(x)
     */
    static long double AssocLaguerre(int n, long double alpha, long double x)
    {
        if(n<0) throw std::invalid_argument("ThLaguerre::AssocLaguerre: n < 0");
        if(n==0) return 1.0L;
        long double L_prev = 1.0L;  //L_0
        long double L_curr = 1.0L + alpha - x;  //L_1
        if(n==1) return L_curr;
        //--- 三項漸化式 ---
        long double L_next = 0.0L;
        for(int i=2; i<=n; ++i){
            L_next = ((2.0L*i - 1.0L + alpha - x) * L_curr
                     - (i-1.0L+alpha) * L_prev) / (long double)i;
            L_prev = L_curr;
            L_curr = L_next;
        }
        return L_curr;
    }

    /*!
     * \brief Laguerre 陪多項式の x に関する一階微分を計算
     *
     * d/dx { L_n^{\alpha}(x) } = -L_{n-1}^{\alpha+1}(x)
     *
     * \param n: 次数 (n >= 1; n=0 のとき 0 を返す)
     * \param alpha: parameter
     * \param x: argument
     * \return
     */
    static long double Derivative(int n, long double alpha, long double x)
    {
        if(n<=0) return 0.0L;
        return -AssocLaguerre(n-1, alpha+1.0L, x);
    }

    /*!
     * \brief 通常の Laguerre 多項式 L_n(x) = L_n^{(0)} を計算。
     * \param n: degree (n >= 0)
     * \param x: argument
     * \return
     */
    static long double Laguerre(int n, long double x)
    {
        return AssocLaguerre(n, 0.0L, x);
    }

};

#endif // TH_LAGUERRE_H
