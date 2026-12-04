/*!
 * \file ThWignerD.h
 * \brief Wigner D-matrix (ZYZ convention) and small d-matrix. Header-only.
 *
 * ZYZ convention: R(alpha, beta, gamma) = Rz(alpha) * Ry(beta) * Rz(gamma)
 *
 *   D^l_{m'm}(alpha, beta, gamma) = exp(-i*m'*alpha) * d^l_{m'm}(beta) * exp(-i*m*gamma)
 *
 * Small d-matrix (Edmonds formula, numerically stable via log-factorial table):
 *
 *   d^l_{m'm}(beta) = sum_k (-1)^{k+m'-m}
 *     * sqrt{(l+m)!(l-m)!(l+m')!(l-m')!}
 *       / [(l+m-k)!(l-m'-k)! k! (k+m'-m)!]
 *     * (cos(beta/2))^{2l-2k-m'+m}
 *     * (sin(beta/2))^{2k+m'-m}
 *
 *   k range: max(0, m-m') <= k <= min(l+m, l-m')
 *
 * RotateState: returns n[m'+l] = D^l_{m',m0}(alpha, beta, gamma)  (size 2l+1)
 *              for initial state |l, m0> rotated by Euler angles (alpha, beta, gamma) [rad].
 *
 * Note: For ZYZ Euler angles from degrees, multiply by cnst::pi/180.0 before calling
 *       (PhysicalConst.h). M_PI was removed from th_lib in S7c.
 *
 */

#ifndef TH_WIGNER_D_H
#define TH_WIGNER_D_H

#include <complex>
#include <vector>
#include <cmath>
#include <algorithm>


class ThWignerD
{
public:
    /*!
     * \brief Wigner small d-matrix d_{m'm}^j(beta)
     * \param l   軌道量子数 (l >= 0)
     * \param mp  m' (-l <= mp <= l)
     * \param m   m  (-l <= m  <= l)
     * \param beta 回転角 [rad]  (通常 0 <= beta <= pi)
     */
    static long double SmallD(int l, int mp, int m, long double beta);

    /*!
     * \brief Wigner big D-matrix D_{m'm}^j(alpha, beta, gamma) [複素数].
     *        D^l_{m'm} = exp(-i*m'*alpha) * d^l_{m'm}(beta) * exp(-i*m*gamma)
     */
    static std::complex<long double> BigD(int l, int mp, int m,
        long double alpha, long double beta, long double gamma);

    /*!
     * \brief 軌道 |l, m0> を ZYZ Euler 角 (alpha, beta, gamma) [rad] で回転させた
     *        状態の係数ベクトルを返す。
     *        n[mp + l] = D^l_{mp, m0}(alpha, beta, gamma)   (サイズ 2l+1)
     *
     *        (alpha=0, beta=0, gamma=0) のとき: n[m0+l]=1, 他は0 (回転なし)
     */
    static std::vector<std::complex<long double>> RotateState(int l, int m0,
        long double alpha, long double beta, long double gamma);

private:
    /*!
     * \brief 対数階乗テーブル.  log(n!) を返す (n >= 0).
     *        静的テーブルを必要に応じて拡張する。
     */
    static double logfact(int n);
};

// ============================================================
// Inline implementations
// ============================================================

inline double ThWignerD::logfact(int n)
{
    static std::vector<double> tbl = { 0.0 };  // tbl[0] = log(0!) = 0
    while (static_cast<int>(tbl.size()) <= n)
        tbl.push_back(tbl.back() + std::log(static_cast<double>(tbl.size())));
    return tbl[static_cast<std::size_t>(n)];
}

inline long double ThWignerD::SmallD(int l, int mp, int m, long double beta)
{
    if(l < 0)             return 0.0L;
    if(std::abs(mp) > l)  return 0.0L;
    if(std::abs(m)  > l)  return 0.0L;

    const double cb = std::cos(beta * 0.5);
    const double sb = std::sin(beta * 0.5);

    // k の有効範囲（各階乗の引数が非負になる条件）
    const int k_min = std::max(0, m - mp);
    const int k_max = std::min(l + m, l - mp);
    if (k_max < k_min) return 0.0;

    // 対数前置因子: 0.5 * log{ (l+m)! (l-m)! (l+mp)! (l-mp)! }
    const double log_pre = 0.5 * (logfact(l + m)  + logfact(l - m)
                                + logfact(l + mp) + logfact(l - mp));

    double sum = 0.0;
    for (int k = k_min; k <= k_max; ++k)
    {
        const int e_cb = 2*l - 2*k - mp + m;   // cos(b/2) の指数 (>= 0)
        const int e_sb = 2*k  + mp - m;         // sin(b/2) の指数 (>= 0)

        // 対数分母
        const double log_denom = logfact(l + m - k) + logfact(l - mp - k)
                                + logfact(k)         + logfact(k + mp - m);

        const double log_coeff = log_pre - log_denom;

        // 三角関数の冪（指数=0 → 1.0; 底=0 かつ指数>0 → 0.0 → skip）
        if (e_cb > 0 && cb == 0.0) continue;
        if (e_sb > 0 && sb == 0.0) continue;

        const double p_cb = (e_cb == 0) ? 1.0 : std::pow(cb, e_cb);
        const double p_sb = (e_sb == 0) ? 1.0 : std::pow(sb, e_sb);

        const double term = std::exp(log_coeff) * p_cb * p_sb;

        // 符号: (-1)^{k + mp - m}  (k+mp-m >= 0 が保証されている)
        const double sign = ((k + mp - m) % 2 == 0) ? 1.0 : -1.0;
        sum += sign * term;
    }
    return sum;
}

inline std::complex<double> ThWignerD::BigD(int l, int mp, int m,
                                             double alpha, double beta, double gamma)
{
    const std::complex<double> I(0.0, 1.0);
    const double phase = static_cast<double>(mp) * alpha
                       + static_cast<double>(m)  * gamma;
    return std::exp(-I * phase) * SmallD(l, mp, m, beta);
}

inline std::vector<std::complex<double>> ThWignerD::RotateState(
    int l, int m0, double alpha, double beta, double gamma)
{
    std::vector<std::complex<double>> nm(static_cast<std::size_t>(2 * l + 1));
    for (int mp = -l; mp <= l; ++mp)
        nm[static_cast<std::size_t>(mp + l)] = BigD(l, mp, m0, alpha, beta, gamma);
    return nm;
}

#endif // TH_WIGNER_D_H
