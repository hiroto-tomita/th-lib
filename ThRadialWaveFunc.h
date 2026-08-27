#ifndef THRADIALWAVEFUNC_H
#define THRADIALWAVEFUNC_H

#include <cmath>
#include <stdexcept>
#include "th_Laguerre.h"
#include "th_Bessel.h"

/**
 * @file ThRadialWaveFunc.h
 * @brief 水素様原子の動径波動関数および動径行列要素の計算
 *
 * th_Laguerre.h (ThLaguerre::AssocLaguerre) および
 * th_Bessel.h (ThBessel::sf_sph_bessel) を用いて以下を実装する:
 *
 *   1. HydrogenBound   -- 水素様束縛状態動径波動関数 R_{nl}(r)
 *   2. SphericalBessel -- 球 Bessel 関数 j_l(x) のラッパー
 *   3. RadialMatrixElement -- 双極子遷移動径行列要素 D_{nl->kl'} (Simpson法)
 *
 * 参考文献:
 *   - Griffiths, "Introduction to Quantum Mechanics", Appendix B
 *   - S.M. Goldberg et al., J. Electron Spectrosc. 21, 285 (1981)
 *
 * 注意: 本ファイルは、git 導入前に存在した ThRadialWaveFunction.h
 *       (53行目のセミコロン欠落によりビルド不可) の代替として作成された。
 *       その壊れたファイルは現存せず、th_lib の git 履歴にも一度も現れない。
 *       [S7i] 同じ名前のヘッダを新規に作成した。中身は無関係で、球対称
 *       ポテンシャル中の束縛状態と連続状態の動径関数を導く層である。
 *       本ファイル (水素様の解析解と双極子行列要素) とは別物である。
 * [ORIG]  * 注意: ThRadialWaveFunction.h (53行目のセミコロン欠落によりビルド不可) の
 * [ORIG]  *       代替として作成。ThRadialWaveFunction.h の内容は変更しない。
 */

class ThRadialWaveFunc
{
public:
    /*!
     * \brief 水素様原子の規格化動径波動関数 R_{nl}(r) を計算する。
     *
     * R_{nl}(r) = N_{nl} * exp(-rho/2) * rho^l * L_{n-l-1}^{2l+1}(rho)
     *
     * rho = 2 * Z_eff * r / n
     * N_{nl} = sqrt{ (2*Z_eff/n)^3 * (n-l-1)! / (2n * (n+l)!) }
     *
     * \param n    主量子数 (n >= 1)
     * \param l    方位量子数 (0 <= l < n)
     * \param r    動径座標 [Bohr] (r >= 0)
     * \param Z_eff 有効核電荷 (default 1.0)
     * \return R_{nl}(r)
     */
    static long double HydrogenBound(
        int n, int l,
        long double r, long double Z_eff = 1.0L);

    /*!
     * \brief 球 Bessel 関数 j_l(x) を計算する（ThBessel::sf_sph_bessel のラッパー）。
     *
     * \param l 次数 (l >= 0)
     * \param x 引数 (x >= 0)
     * \return j_l(x)
     */
    static long double SphericalBessel(int l, long double x);

    /*!
     * \brief 双極子遷移の動径行列要素を Simpson 法で数値積分する。
     *
     * D_{nl -> kl'} = integral_0^{r_max} j_{l'}(k*r) * r * R_{nl}(r) * r^2 dr
     *
     * 光電子の波数 k = sqrt(2 * E_kin) [Bohr^-1] (Hartree 原子単位系)
     *
     * \param n      初期状態主量子数
     * \param l      初期状態軌道量子数
     * \param lp     終状態軌道量子数 l' = l +/- 1
     * \param k      光電子波数 [Bohr^-1]
     * \param Z_eff  有効核電荷 (default 1.0)
     * \param r_max  積分上限 [Bohr] (default 200.0)
     * \param n_grid 積分格子数 (default 4000; 奇数のとき自動的に偶数に繰り上げ)
     * \return D_{nl -> kl'}
     */
    static long double RadialMatrixElement(
        int n, int l, int lp, long double k,
        long double Z_eff   = 1.0L,
        long double r_max   = 200.0L,
        int         n_grid  = 4000);

private:
    /*!
     * \brief 非負整数 n の階乗を計算する。
     * \param n 非負整数
     * \return n!
     */
    static long double factorial(int n);
};

// =============================================================
// Inline implementations
// =============================================================

inline long double ThRadialWaveFunc::factorial(int n)
{
    if(n < 0) throw std::invalid_argument("ThRadialWaveFunc::factorial: n < 0");
    long double f = 1.0L;
    for(int i = 2; i <= n; ++i) f *= (long double)i;
    return f;
}

inline long double ThRadialWaveFunc::HydrogenBound(
    int n, int l, long double r, long double Z_eff)
{
    if(n < 1 || l < 0 || l >= n)
        throw std::invalid_argument("ThRadialWaveFunc::HydrogenBound: invalid n or l");
    if(r < 0.0L)
        throw std::invalid_argument("ThRadialWaveFunc::HydrogenBound: r < 0");

    const long double rho  = 2.0L * Z_eff * r / (long double)n;
    const long double norm = std::sqrt(
        std::pow(2.0L * Z_eff / (long double)n, 3.0L)
        * factorial(n - l - 1) / (2.0L * (long double)n * factorial(n + l))
    );
    const long double lag  = ThLaguerre::AssocLaguerre(n - l - 1, (long double)(2*l + 1), rho);
    return norm * std::exp(-rho * 0.5L) * std::pow(rho, (long double)l) * lag;
}

inline long double ThRadialWaveFunc::SphericalBessel(int l, long double x)
{
    // [2026-08-05] th_bessel.h の全次数一括インターフェイスへ移行。
    // [ORIG] return ThBessel::sf_sph_bessel(l, x);
    std::vector<long double> t;
    ThBessel::sf_sph_bessel(l, x, t);
    return t[(std::size_t)l];
}

inline long double ThRadialWaveFunc::RadialMatrixElement(
    int n, int l, int lp, long double k,
    long double Z_eff, long double r_max, int n_grid)
{
    if(n_grid % 2 != 0) ++n_grid;
    const long double dr = r_max / (long double)n_grid;

    // Simpson 法: sum = f(x_0) + 4f(x_1) + 2f(x_2) + ... + 4f(x_{N-1}) + f(x_N)
    // [2026-08-05] th_bessel.h の全次数一括インターフェイスへ移行。
    // 固定次数 lp で r を n_grid 点走査するため、表はループの外に置いて使い回す。
    // assign は capacity を保つので、2回目以降は確保が起きない。
    std::vector<long double> jt;
    // [ORIG] auto integrand = [&](long double r) -> long double {
    // [ORIG]     if(r == 0.0L) return 0.0L;
    // [ORIG]     return ThBessel::sf_sph_bessel(lp, k * r)
    // [ORIG]            * r
    // [ORIG]            * HydrogenBound(n, l, r, Z_eff)
    // [ORIG]            * r * r;
    // [ORIG] };
    auto integrand = [&](long double r) -> long double {
        if(r == 0.0L) return 0.0L;
        ThBessel::sf_sph_bessel(lp, k * r, jt);
        return jt[(std::size_t)lp]
               * r
               * HydrogenBound(n, l, r, Z_eff)
               * r * r;
    };

    long double sum = integrand(0.0L) + integrand(r_max);
    for(int i = 1; i < n_grid; ++i){
        const long double r = (long double)i * dr;
        sum += ((i % 2 == 0) ? 2.0L : 4.0L) * integrand(r);
    }
    return sum * dr / 3.0L;
}

#endif // THRADIALWAVEFUNC_H
