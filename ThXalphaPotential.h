#ifndef TH_XALPHA_POTENTIAL_H
#define TH_XALPHA_POTENTIAL_H

/*!
 * \file ThXalphaPotential.h
 * \brief Xα法の自己無撞着場で球対称な原子ポテンシャルを作る。
 *
 * Unit system: ATOMIC UNITS (a.u.)
 *   Length : Bohr,  Energy : Hartree,  hbar = m_e = e = 1
 *
 * 出力は ThAtomicPotential::InitParamsFromGrid(ln_r_bohr, V_hartree, ...) に
 * そのまま渡せる形である。
 *
 * =========================================================
 *  Xα交換ポテンシャル
 * =========================================================
 * Hartree-Fock の交換項は非局所で、位置 r の値を r だけでは決められない。
 * Slater はこれを占有状態について平均し、密度だけの局所関数に置き換えた。
 * 原子単位系では
 *
 *     v_Xa(r) = -(3 alpha / 2) ( 3 n(r) / pi )^(1/3)
 *
 * である。alpha = 1 が Slater の原形、alpha = 2/3 が Gaspar-Kohn-Sham で
 * Dirac 交換エネルギーの汎関数微分に一致する (LDA 交換)。alpha = 0.7 前後が
 * 経験値として使われる。SI 単位系では右辺に e^2/(4 pi eps0) が掛かる。
 *
 * =========================================================
 *  原子ポテンシャルの構成
 * =========================================================
 *     V(r) = -Z/r + V_H(r) + v_Xa(r)
 *
 * V_H は電子密度が作る静電ポテンシャルである。球対称なので
 *
 *     V_H(r) = (4 pi / r) Integral[0,r]( n r'^2 dr' ) + 4 pi Integral[r,inf]( n r' dr' )
 *
 * となる。x = ln r、dr = r dx を入れると被積分関数はどちらも等間隔の x 上の
 * 滑らかな関数になり、内側の積分は r^3 により原点で消える。
 *
 *     V_H(r) = (4 pi / r) Integral[x0,x]( n r'^3 dx' ) + 4 pi Integral[x,xN]( n r'^2 dx' )
 *
 * 2つの極限が数値実装の要になる。
 *   r -> 0   : 核の項が支配し r V(r) -> -Z
 *   r -> inf : 中性原子では r V(r) -> 0 (イオンでは -(Z-N))
 *
 * =========================================================
 *  ポテンシャルを2種類持つこと
 * =========================================================
 * 誤りやすい点なので明示する。本ヘッダは2つのポテンシャルを区別する。
 *
 *   V_orb : 軌道を解くのに使う。Latter の裾補正を掛ける。
 *   V_out : 呼び出し側へ返す。Latter の裾補正を掛けない。
 *
 * Xα は局所近似なので、Hartree-Fock では厳密に消えていた自己相互作用が残る。
 * その結果、遠方で1電子が感じるべき -1/r の裾が現れず、V_H + v_Xa が -Z/r を
 * ほぼ打ち消して指数的に減衰してしまう。このままでは最外殻が束縛されない。
 * Latter (1955) は、中性原子で r V(r) > -1 となった領域を V = -1/r で置き換える
 * ことでこれを繕う。軌道を解く側にはこれが要る。
 *
 * 一方、光電子の散乱に使うポテンシャルは原子が中性である以上 r V -> 0 でなければ
 * ならない。TMSP62 の数表 (PotentialXa.cpp) も Cu の外端で r V = -5.78e-08 で
 * あり、-1 ではない。したがって返す側には補正を掛けない。
 *
 * =========================================================
 *  格子の要件
 * =========================================================
 * SCF は原子全体を覆う格子を必要とする。マフィンティン半径までの短い格子を
 * 渡すと密度が切れて Poisson が破綻するので、内端 1e-4 Bohr 以下、外端 20 Bohr
 * 以上を要求する。マフィンティン球内だけが必要な場合は、広い格子で解いてから
 * 必要な範囲を取り出すこと。
 */

#include "ThRadialBoundState.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace ThXalphaPotential
{

//! Slater の原形。占有状態についての平均。
constexpr long double kAlphaSlater    = 1.0L;
//! Gaspar-Kohn-Sham。Dirac 交換エネルギーの汎関数微分であり LDA 交換に一致する。
constexpr long double kAlphaGaspar    = 2.0L / 3.0L;
//! 経験値。DV-Xα で実験とよく合う値として使われる。
constexpr long double kAlphaEmpirical = 0.7L;

//! SCF が要求する格子の内端の上限 [Bohr]。
constexpr long double kGridRMinMax = 1.0e-4L;
//! SCF が要求する格子の外端の下限 [Bohr]。
constexpr long double kGridRMaxMin = 20.0L;

//! 占有された1つの殻。q は電子数であり、スピンを含む。
struct Shell
{
    int n = 0;
    int l = 0;
    long double q = 0.0L;
};

// ---------------------------------------------------------------------
//  交換ポテンシャル
// ---------------------------------------------------------------------
/*!
 * \brief Xα交換ポテンシャル v_Xa = -(3 alpha / 2) (3 n / pi)^(1/3) [Hartree]。
 *
 * \param n_bohr3 電子密度 [1/Bohr^3]。0 のとき 0 を返す。
 * \param alpha   0 <= alpha <= 1。範囲外は std::invalid_argument。
 */
inline long double Exchange_hartree(long double n_bohr3, long double alpha)
{
    const std::string tag = "ThXalphaPotential::Exchange_hartree: ";
    if(!std::isfinite(alpha) || alpha < 0.0L || alpha > 1.0L){
        throw std::invalid_argument(tag + "alpha must lie in [0, 1]");
    }
    if(!std::isfinite(n_bohr3) || n_bohr3 < 0.0L){
        throw std::invalid_argument(tag + "density must be finite and non-negative");
    }
    if(n_bohr3 == 0.0L) return 0.0L;
    const long double pi = 3.14159265358979323846264338327950288L;
    return -1.5L * alpha * std::cbrt(3.0L * n_bohr3 / pi);
}

// ---------------------------------------------------------------------
//  累積積分 (等間隔、4次)
// ---------------------------------------------------------------------
/*!
 * \brief F_i = Integral[x_0, x_i]( f dx ) を返す。等間隔格子で4次精度である。
 *
 * 中間の1区間は4点公式 h/24 (-f_{i-1} + 13 f_i + 13 f_{i+1} - f_{i+2}) を使う。
 * 端の1区間はそれぞれ片側の4点公式 h/24 (9, 19, -5, 1) を使う。合成Simpson則と
 * 違って区間ごとの値が得られるので、累積和にそのまま使える。
 */
inline std::vector<long double> _cumulative(const std::vector<long double> &f,
                                            long double h)
{
    const std::size_t N = f.size();
    std::vector<long double> F(N, 0.0L);
    if(N < 4){
        for(std::size_t i = 1; i < N; ++i){
            F[i] = F[i-1] + 0.5L * h * (f[i-1] + f[i]);   //  点が足りないときは台形則
        }
        return F;
    }
    const long double c = h / 24.0L;
    for(std::size_t i = 0; i + 1 < N; ++i){
        long double d;
        if(i == 0){
            d = c * (9.0L*f[0] + 19.0L*f[1] - 5.0L*f[2] + f[3]);
        }else if(i + 2 < N){
            d = c * (-f[i-1] + 13.0L*f[i] + 13.0L*f[i+1] - f[i+2]);
        }else{
            d = c * (f[N-4] - 5.0L*f[N-3] + 19.0L*f[N-2] + 9.0L*f[N-1]);
        }
        F[i+1] = F[i] + d;
    }
    return F;
}

// ---------------------------------------------------------------------
//  動径Poisson
// ---------------------------------------------------------------------
/*!
 * \brief 球対称密度が作る静電ポテンシャル V_H(r) [Hartree] を返す。
 *
 * \param ln_r_bohr 等間隔の対数格子 x = ln(r/Bohr)。等間隔は [S3c] で検査する
 * \param n_bohr3   同じ格子上の電子密度 [1/Bohr^3]。非負であること
 *
 * 内側の累積積分が囲まれた電荷 Q(r)、外側の残りが外殻からの寄与である。
 *
 *     V_H(r) = Q(r)/r + 4 pi Integral[x, xN]( n r'^2 dx' )
 */
inline std::vector<long double> Hartree_hartree(
    const std::vector<long double> &ln_r_bohr,
    const std::vector<long double> &n_bohr3)
{
    const std::string tag = "ThXalphaPotential::Hartree_hartree: ";
    const std::size_t N = ln_r_bohr.size();
    if(N < 4)                        throw std::invalid_argument(tag + "need at least 4 grid points");
    if(n_bohr3.size() != N)          throw std::invalid_argument(tag + "sizes differ");
    for(std::size_t i = 0; i < N; ++i){
        if(!std::isfinite(ln_r_bohr[i]) || !std::isfinite(n_bohr3[i])){
            throw std::invalid_argument(tag + "non-finite value in the input");
        }
        if(n_bohr3[i] < 0.0L) throw std::invalid_argument(tag + "density must be non-negative");
        if(i > 0 && !(ln_r_bohr[i] > ln_r_bohr[i-1])){
            throw std::invalid_argument(tag + "ln_r_bohr is not strictly increasing");
        }
    }
    //  [S3c] 等間隔であることを要求する。以下は全区間に h = x[1] - x[0] を使うので、
    //  非等間隔格子では例外を送出せずに誤った値を返していた (S3bレビュー M3)。
    //  判定式は ThRadialBoundState::_validate と揃える。
    {
        const long double h0 = ln_r_bohr[1] - ln_r_bohr[0];
        for(std::size_t i = 1; i < N; ++i){
            const long double hi = ln_r_bohr[i] - ln_r_bohr[i-1];
            if(std::fabs(hi - h0) > 1.0e-12L * h0){
                throw std::invalid_argument(tag + "ln_r_bohr is not a uniform grid");
            }
        }
    }
    const long double h  = ln_r_bohr[1] - ln_r_bohr[0];
    const long double pi = 3.14159265358979323846264338327950288L;
    const long double fp = 4.0L * pi;

    std::vector<long double> a(N), b(N);
    for(std::size_t i = 0; i < N; ++i){
        const long double r = std::exp(ln_r_bohr[i]);
        a[i] = n_bohr3[i] * r * r * r;      //  n r^3。Q の被積分関数
        b[i] = n_bohr3[i] * r * r;          //  n r^2。外側の被積分関数
    }
    const std::vector<long double> A = _cumulative(a, h);
    const std::vector<long double> B = _cumulative(b, h);
    const long double Btot = B[N-1];

    std::vector<long double> V(N);
    for(std::size_t i = 0; i < N; ++i){
        const long double r = std::exp(ln_r_bohr[i]);
        V[i] = fp * (A[i] / r + (Btot - B[i]));
    }
    return V;
}

// ---------------------------------------------------------------------
//  基底状態の電子配置
// ---------------------------------------------------------------------
/*!
 * \brief 原子番号 Z の中性原子の基底状態電子配置を返す。1 <= Z <= 92。
 *
 * Madelung の (n+l, n) 順で殻を埋めたうえで、実測の基底状態と食い違う元素に
 * ついて表で補正する。補正は経験的な事実であり、Xα の SCF がそれ自身で
 * 再現するとは限らない。Herman-Skillman 以来の原子構造計算の慣行に従う。
 *
 * 返り値は Madelung 順である。q が 0 の殻は含めない。
 */
inline std::vector<Shell> GroundConfiguration(int Z)
{
    const std::string tag = "ThXalphaPotential::GroundConfiguration: ";
    if(Z < 1 || Z > 92){
        throw std::invalid_argument(tag + "Z must lie in [1, 92]");
    }
    //  Madelung 順。(n, l)
    static const int order[][2] = {
        {1,0},{2,0},{2,1},{3,0},{3,1},{4,0},{3,2},{4,1},{5,0},{4,2},
        {5,1},{6,0},{4,3},{5,2},{6,1},{7,0},{5,3},{6,2},{7,1}
    };
    const int norder = static_cast<int>(sizeof(order)/sizeof(order[0]));

    std::vector<Shell> sh;
    int left = Z;
    for(int k = 0; k < norder && left > 0; ++k){
        const int n = order[k][0], l = order[k][1];
        const int cap = 2 * (2*l + 1);
        const int q = (left < cap) ? left : cap;
        Shell s; s.n = n; s.l = l; s.q = static_cast<long double>(q);
        sh.push_back(s);
        left -= q;
    }
    if(left != 0){
        throw std::runtime_error(tag + "the Madelung table cannot hold Z electrons");
    }

    //  実測の基底状態が Madelung と食い違う元素。
    //  {Z, n_from, l_from, n_to, l_to, count}
    static const int promo[][6] = {
        {24, 4,0, 3,2, 1},  // Cr  [Ar]3d5 4s1
        {29, 4,0, 3,2, 1},  // Cu  [Ar]3d10 4s1
        {41, 5,0, 4,2, 1},  // Nb  [Kr]4d4 5s1
        {42, 5,0, 4,2, 1},  // Mo  [Kr]4d5 5s1
        {44, 5,0, 4,2, 1},  // Ru  [Kr]4d7 5s1
        {45, 5,0, 4,2, 1},  // Rh  [Kr]4d8 5s1
        {46, 5,0, 4,2, 2},  // Pd  [Kr]4d10
        {47, 5,0, 4,2, 1},  // Ag  [Kr]4d10 5s1
        {57, 4,3, 5,2, 1},  // La  [Xe]5d1 6s2
        {58, 4,3, 5,2, 1},  // Ce  [Xe]4f1 5d1 6s2
        {64, 4,3, 5,2, 1},  // Gd  [Xe]4f7 5d1 6s2
        {78, 6,0, 5,2, 1},  // Pt  [Xe]4f14 5d9 6s1
        {79, 6,0, 5,2, 1},  // Au  [Xe]4f14 5d10 6s1
        {89, 5,3, 6,2, 1},  // Ac  [Rn]6d1 7s2
        {90, 5,3, 6,2, 2},  // Th  [Rn]6d2 7s2
        {91, 5,3, 6,2, 1},  // Pa  [Rn]5f2 6d1 7s2
        {92, 5,3, 6,2, 1}   // U   [Rn]5f3 6d1 7s2
    };
    const int npromo = static_cast<int>(sizeof(promo)/sizeof(promo[0]));
    for(int k = 0; k < npromo; ++k){
        if(promo[k][0] != Z) continue;
        const long double cnt = static_cast<long double>(promo[k][5]);
        std::size_t from = sh.size(), to = sh.size();
        for(std::size_t i = 0; i < sh.size(); ++i){
            if(sh[i].n == promo[k][1] && sh[i].l == promo[k][2]) from = i;
            if(sh[i].n == promo[k][3] && sh[i].l == promo[k][4]) to   = i;
        }
        if(from == sh.size()) break;                //  移す元が無い
        if(to == sh.size()){                        //  移す先が未生成なら作る
            Shell s; s.n = promo[k][3]; s.l = promo[k][4]; s.q = 0.0L;
            sh.push_back(s);
            to = sh.size() - 1;
        }
        sh[from].q -= cnt;
        sh[to].q   += cnt;
        break;
    }

    std::vector<Shell> out;
    for(std::size_t i = 0; i < sh.size(); ++i){
        if(sh[i].q > 0.0L) out.push_back(sh[i]);
    }
    return out;
}

// ---------------------------------------------------------------------
//  自己無撞着場
// ---------------------------------------------------------------------
//! SCF の結果。
struct ScfResult
{
    std::vector<long double> V_hartree;      //!< 返り値。-Z/r + V_H + v_Xa。裾補正なし
    std::vector<long double> V_orb_hartree;  //!< 軌道を解くのに使った側。Latter 補正あり
    std::vector<long double> n_bohr3;        //!< 電子密度 [1/Bohr^3]
    std::vector<Shell>       shells;         //!< 電子配置
    std::vector<long double> eps_hartree;    //!< shells と同じ並びの1電子準位
    int         iterations   = 0;
    long double max_dV_hartree = 0.0L;       //!< 最後の反復での V_orb の最大変化
    long double electrons    = 0.0L;         //!< Integral[ n 4 pi r^2 dr ]。Z に一致するべき値
    // [S3c] 求積は _cumulative (4点Gregory) である。束縛状態の規格化に使う
    // ThRadialBoundState::_integrate (合成Simpson) とは別経路なので、両者の
    // 離散化差 (Z <= 92、N = 1200 で 1e-8 級) がそのまま Z からのずれに出る。
    bool        converged    = false;
};

//! Latter の裾補正。r V(r) > -(Z-N+1) の領域を V = -(Z-N+1)/r で置き換える。
inline void _apply_latter(const std::vector<long double> &ln_r_bohr,
                          int Z, long double n_elec,
                          std::vector<long double> &V)
{
    const long double tail = -(static_cast<long double>(Z) - n_elec + 1.0L);
    for(std::size_t i = 0; i < V.size(); ++i){
        const long double r = std::exp(ln_r_bohr[i]);
        if(r * V[i] > tail) V[i] = tail / r;
    }
}

/*!
 * \brief 原子番号 Z の中性原子について Xα の自己無撞着場を解く。
 *
 * \param ln_r_bohr 等間隔の対数格子。内端 <= 1e-4 Bohr、外端 >= 20 Bohr を要求する。
 *                  等間隔でない場合は本関数の名前で std::invalid_argument を送出する
 * \param Z         原子番号。1 <= Z <= 92
 * \param alpha     Xα の係数。0 <= alpha <= 1
 * \param mix       ポテンシャルの線形混合係数
 * \param tol       収束判定。V_orb の最大変化 [Hartree]
 * \param max_iter  反復回数の上限
 *
 * 手順は次である。
 *   1. V_orb を遮蔽クーロン -{1 + (Z-1) e^{-r/d}}/r、d = Z^{-1/3} Bohr で初期化する。
 *      r -> 0 で -Z/r、r -> inf で -1/r に向かうので全占有軌道が束縛される。
 *   2. 各 l について ThRadialBoundState::SolveAll を呼び、密度を組む。
 *   3. V_H と v_Xa を作り、V = -Z/r + V_H + v_Xa とする。
 *   4. 軌道用には Latter の裾補正を掛け、線形混合して 2 へ戻る。
 *   5. 返す V_hartree には裾補正を掛けない。
 */
inline ScfResult Solve(const std::vector<long double> &ln_r_bohr,
                       int Z, long double alpha,
                       long double mix = 0.3L,
                       long double tol = 1.0e-8L,
                       int max_iter = 200)
{
    const std::string tag = "ThXalphaPotential::Solve: ";
    const std::size_t N = ln_r_bohr.size();
    if(N < 5)  throw std::invalid_argument(tag + "need at least 5 grid points");
    if(!std::isfinite(alpha) || alpha < 0.0L || alpha > 1.0L){
        throw std::invalid_argument(tag + "alpha must lie in [0, 1]");
    }
    if(!(mix > 0.0L) || !(mix <= 1.0L)) throw std::invalid_argument(tag + "mix must lie in (0, 1]");
    if(!(tol > 0.0L))                   throw std::invalid_argument(tag + "tol must be positive");
    if(max_iter < 1)                    throw std::invalid_argument(tag + "max_iter must be positive");
    for(std::size_t i = 0; i < N; ++i){
        if(!std::isfinite(ln_r_bohr[i])) throw std::invalid_argument(tag + "non-finite ln_r_bohr");
        if(i > 0 && !(ln_r_bohr[i] > ln_r_bohr[i-1])){
            throw std::invalid_argument(tag + "ln_r_bohr is not strictly increasing");
        }
    }
    //  [S3c] 等間隔であることを要求する。ThRadialBoundState と Hartree_hartree の
    //  双方が等間隔を前提とするので、入口で弾いて呼び出した関数名で送出する。
    //  以前は ThRadialBoundState::SeedEigenvalues の名前で送出されていた。
    {
        const long double h0 = ln_r_bohr[1] - ln_r_bohr[0];
        for(std::size_t i = 1; i < N; ++i){
            const long double hi = ln_r_bohr[i] - ln_r_bohr[i-1];
            if(std::fabs(hi - h0) > 1.0e-12L * h0){
                throw std::invalid_argument(tag + "ln_r_bohr is not a uniform grid");
            }
        }
    }
    if(std::exp(ln_r_bohr.front()) > kGridRMinMax){
        throw std::invalid_argument(tag + "the inner end of the grid must be <= 1e-4 Bohr");
    }
    if(std::exp(ln_r_bohr.back()) < kGridRMaxMin){
        throw std::invalid_argument(tag + "the outer end of the grid must be >= 20 Bohr");
    }

    const long double pi = 3.14159265358979323846264338327950288L;
    const long double h  = ln_r_bohr[1] - ln_r_bohr[0];

    ScfResult res;
    res.shells = GroundConfiguration(Z);
    res.eps_hartree.assign(res.shells.size(), 0.0L);

    long double n_elec = 0.0L;
    for(std::size_t s = 0; s < res.shells.size(); ++s) n_elec += res.shells[s].q;

    int l_max = 0;
    for(std::size_t s = 0; s < res.shells.size(); ++s) l_max = std::max(l_max, res.shells[s].l);

    //  l ごとの固有値の種。最初の反復だけ Eigen の行列解法で作り、以降は前の
    //  反復の固有値を種にする。行列解法は O(N^2) なので毎回呼ぶと SCF 全体を
    //  支配してしまう。研磨が外れたときだけ行列解法へ戻る。
    std::vector<std::vector<long double> > seeds(static_cast<std::size_t>(l_max) + 1);

    std::vector<long double> r(N), Vnuc(N), V_orb(N), V_new(N), dens(N), w(N);
    for(std::size_t i = 0; i < N; ++i){
        r[i] = std::exp(ln_r_bohr[i]);
        Vnuc[i] = -static_cast<long double>(Z) / r[i];
    }
    {   //  初期ポテンシャル
        const long double d = 1.0L / std::cbrt(static_cast<long double>(Z));
        for(std::size_t i = 0; i < N; ++i){
            V_orb[i] = -(1.0L + (static_cast<long double>(Z) - 1.0L)
                                * std::exp(-r[i] / d)) / r[i];
        }
    }

    for(int it = 1; it <= max_iter; ++it){
        res.iterations = it;

        //  --- 各 l の束縛状態を解いて密度を組む ---
        std::fill(dens.begin(), dens.end(), 0.0L);
        bool all_ok = true;
        for(int l = 0; l <= l_max; ++l){
            int n_max_l = 0;
            for(std::size_t s = 0; s < res.shells.size(); ++s){
                if(res.shells[s].l == l) n_max_l = std::max(n_max_l, res.shells[s].n);
            }
            if(n_max_l == 0) continue;
            const std::size_t want = static_cast<std::size_t>(n_max_l - l);
            const std::size_t li   = static_cast<std::size_t>(l);
            std::vector<ThRadialBoundState::Level> lv;
            bool level_ok = false;
            if(seeds[li].size() == want){
                lv = ThRadialBoundState::PolishAll(ln_r_bohr, V_orb, l, seeds[li]);
                level_ok = true;
                for(std::size_t k = 0; k < lv.size(); ++k){
                    if(!lv[k].converged) level_ok = false;
                }
            }
            if(!level_ok){
                lv = ThRadialBoundState::SolveAll(ln_r_bohr, V_orb, l, n_max_l);
            }
            {   std::vector<long double> ns(want, 0.0L);
                for(std::size_t k = 0; k < lv.size() && k < want; ++k){
                    ns[k] = lv[k].converged ? lv[k].eps_hartree : 0.0L;
                }
                seeds[li] = ns;
            }
            for(std::size_t k = 0; k < lv.size(); ++k){
                if(!lv[k].converged) continue;
                for(std::size_t s = 0; s < res.shells.size(); ++s){
                    if(res.shells[s].l != l || res.shells[s].n != lv[k].n) continue;
                    res.eps_hartree[s] = lv[k].eps_hartree;
                    const long double q = res.shells[s].q;
                    for(std::size_t i = 0; i < N; ++i){
                        const long double u = lv[k].u[i];
                        dens[i] += q * u * u / (4.0L * pi * r[i] * r[i]);
                    }
                }
            }
            for(std::size_t k = 0; k < lv.size(); ++k){
                for(std::size_t s = 0; s < res.shells.size(); ++s){
                    if(res.shells[s].l == l && res.shells[s].n == lv[k].n && !lv[k].converged){
                        all_ok = false;
                    }
                }
            }
        }
        if(!all_ok){
            res.converged = false;
            res.n_bohr3 = dens;
            res.V_orb_hartree = V_orb;
            res.V_hartree = V_orb;
            return res;
        }

        //  --- ポテンシャルを組み直す ---
        const std::vector<long double> VH = Hartree_hartree(ln_r_bohr, dens);
        for(std::size_t i = 0; i < N; ++i){
            V_new[i] = Vnuc[i] + VH[i] + Exchange_hartree(dens[i], alpha);
        }
        std::vector<long double> V_lat = V_new;
        _apply_latter(ln_r_bohr, Z, n_elec, V_lat);

        long double dmax = 0.0L;
        for(std::size_t i = 0; i < N; ++i){
            dmax = std::max(dmax, std::fabs(V_lat[i] - V_orb[i]));
        }
        res.max_dV_hartree = dmax;

        for(std::size_t i = 0; i < N; ++i){
            V_orb[i] = (1.0L - mix) * V_orb[i] + mix * V_lat[i];
        }

        if(dmax < tol){
            res.converged = true;
            res.V_hartree     = V_new;
            res.V_orb_hartree = V_lat;
            res.n_bohr3       = dens;
            break;
        }
        res.V_hartree     = V_new;
        res.V_orb_hartree = V_lat;
        res.n_bohr3       = dens;
    }

    for(std::size_t i = 0; i < N; ++i){
        w[i] = res.n_bohr3[i] * 4.0L * pi * r[i] * r[i] * r[i];   //  n 4 pi r^2 dr = ... r dx
    }
    //  [S3c] 求積を Poisson 側の _cumulative へ移す。_polish が _integrate で
    //  u を規格化しているため、ここで _integrate を使うと res.electrons が恒等的に
    //  sum q_s = Z となり、電子数の検査が検出力を持たなかった (S3bレビュー M2)。
    //  _cumulative は V_H の内側項が使う求積そのものなので、返す電子数は実際に
    //  V_H へ入った電荷と対応する。規格化を担う _integrate とは別経路になる。
    res.electrons = _cumulative(w, h).back();
    // [ORIG]    res.electrons = ThRadialBoundState::_integrate(w, h);
    return res;
}

} // namespace ThXalphaPotential

#endif // TH_XALPHA_POTENTIAL_H
