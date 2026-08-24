/*!
 * \file test_ThXalphaPotential.cpp
 * \brief ThXalphaPotential の受け入れ検査。ctest から実行する。
 *
 * 検査関数は8本である。check() の呼び出しはこれより多い。
 *
 *   X1  動径Poisson を水素様1s密度の閉形式と照合し、収束次数も測る
 *   X3  Xα交換ポテンシャルの形と引数検査
 *   X4  電子配置。Z = 1 から 92 まで占有数の総和が Z に一致すること
 *   X5  SCF の大域的な性質。電子数、r V の内端と外端の極限
 *   X7  Cu を TMSP62 の PotentialXa.cpp と突き合わせる (診断)
 *   X8  ThAtomicPotential への受け渡し
 *   X9  例外契約
 *   X10 格子細分に対する振る舞い。求積の一致とマフィンティン領域の固定
 *
 * [S3c] 本数の記載が6でX8が一覧に無かった。X10 の追加に伴い数え直した。
 *
 * 試験関数の選定について。動径Poisson には閉形式の参照がある。水素様1s密度
 *
 *     n(r) = zeta^3 exp(-2 zeta r) / pi        (Integral[n 4 pi r^2 dr] = 1)
 *
 * が作る静電ポテンシャルは
 *
 *     V_H(r) = 1/r - exp(-2 zeta r) (zeta + 1/r)
 *
 * である。r -> 0 で zeta、r -> inf で 1/r に向かう。数値解と独立な参照になる。
 *
 * SCF そのものには閉形式の参照が無い。Xα は交換のみの近似であり、相関も相対論
 * 効果も持たないので、実測の束縛エネルギーとは一致しない。したがって X5 では
 * 保存則と境界の極限だけを課し、X7 は合否ではなく数値の報告を主とする。
 *
 * Eigen と std のみに依存する。
 *
 * 終了コードは失敗0で0、それ以外で1である。
 */

#include "ThXalphaPotential.h"
#include "ThAtomicPotential.h"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

typedef long double LD;

static int g_fail = 0;
static void check(bool ok, const char *tag)
{
    std::printf("%s %s\n", ok ? "[ OK ]" : "[FAIL]", tag);
    if(!ok) ++g_fail;
}

static std::vector<LD> MakeGrid(int N, LD r0, LD r1)
{
    std::vector<LD> x(static_cast<std::size_t>(N));
    const LD x0 = std::log(r0), x1 = std::log(r1);
    for(int i = 0; i < N; ++i){
        x[static_cast<std::size_t>(i)] = x0 + (x1 - x0) * i / (N - 1);
    }
    return x;
}

/*! TMSP62 PotentialXa.cpp, Cu (Z=29)。ln r = -8 + 0.1 index、V は Hartree。
 *  内端の r V = -28.962 は -Z の極限、外端は中性原子の裾に対応する。       */
static const int kCuIdx[11]  = { 0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100 };
static const LD  kCuV[11]    = {
    -86335.591L, -31690.012L, -11586.534L, -4190.2428L, -1470.8079L, -480.17801L,
    -133.81811L, -26.532599L, -2.4135381L, -0.19892791L, -0.010978006L
};

// =====================================================================
//  X1 / X2 : 動径Poisson
// =====================================================================
static void testX1()
{
    const LD pi = 3.14159265358979323846264338327950288L;
    const LD zetas[2] = { 1.0L, 3.0L };
    const int Ns[3] = { 300, 600, 1200 };
    LD err[2][3];

    for(int zi = 0; zi < 2; ++zi){
        const LD z = zetas[zi];
        for(int k = 0; k < 3; ++k){
            const std::vector<LD> x = MakeGrid(Ns[k], 1.0e-6L, 60.0L / z);
            std::vector<LD> n(x.size());
            for(std::size_t i = 0; i < x.size(); ++i){
                n[i] = z * z * z * std::exp(-2.0L * z * std::exp(x[i])) / pi;
            }
            const std::vector<LD> VH = ThXalphaPotential::Hartree_hartree(x, n);
            LD e = 0.0L;
            for(std::size_t i = 0; i < x.size(); ++i){
                const LD r  = std::exp(x[i]);
                const LD ex = 1.0L / r - std::exp(-2.0L * z * r) * (z + 1.0L / r);
                if(std::fabs(ex) < 1.0e-12L) continue;      // 裾は相対誤差が意味を持たない
                e = std::max(e, std::fabs((VH[i] - ex) / ex));
            }
            err[zi][k] = e;
        }
    }
    std::printf("      X1 zeta=1  errors %.4Lg %.4Lg %.4Lg\n", err[0][0], err[0][1], err[0][2]);
    std::printf("      X1 zeta=3  errors %.4Lg %.4Lg %.4Lg\n", err[1][0], err[1][1], err[1][2]);
    const LD p0 = std::log(err[0][0] / err[0][2]) / std::log(4.0L);
    const LD p1 = std::log(err[1][0] / err[1][2]) / std::log(4.0L);
    std::printf("      X2 observed order  zeta=1 : %.3Lf   zeta=3 : %.3Lf\n", p0, p1);

    //  閾値は実測 (N = 1200 で 4.782e-09 と 3.712e-09) を1桁上へ丸めた値である。
    //  これは4次の打ち切り誤差であり、X2 が次数 4.00 を実測して裏づけている。
    check(err[0][2] < 1.0e-8L && err[1][2] < 1.0e-8L,
          "X1a the radial Poisson solver matches the closed form for a 1s density");
    check(p0 > 3.5L && p0 < 4.5L && p1 > 3.5L && p1 < 4.5L,
          "X2a the cumulative quadrature converges at fourth order");
}

// =====================================================================
//  X3 : 交換ポテンシャル
// =====================================================================
static void testX3()
{
    const LD pi = 3.14159265358979323846264338327950288L;
    LD worst = 0.0L;
    for(int k = 1; k <= 40; ++k){
        const LD n = 1.0e-3L * k * k;
        //  alpha = 2/3 は LDA 交換 -(3 n / pi)^(1/3) に一致する。
        const LD got = ThXalphaPotential::Exchange_hartree(n, ThXalphaPotential::kAlphaGaspar);
        const LD ex  = -std::cbrt(3.0L * n / pi);
        worst = std::max(worst, std::fabs((got - ex) / ex));
    }
    std::printf("      X3 worst |d v_x / v_x| at alpha = 2/3 : %.4Lg\n", worst);
    check(worst < 1.0e-18L, "X3a alpha = 2/3 reproduces the LDA exchange potential");

    //  n^(1/3) に比例すること。密度を8倍にすると値は2倍になる。
    const LD a = ThXalphaPotential::Exchange_hartree(0.125L, 0.7L);
    const LD b = ThXalphaPotential::Exchange_hartree(1.000L, 0.7L);
    std::printf("      X3 v_x(n=0.125) = %.10Lg   v_x(n=1) = %.10Lg   ratio = %.12Lg\n",
                a, b, b / a);
    check(std::fabs(b / a - 2.0L) < 1.0e-17L, "X3b v_x scales as the cube root of the density");
    check(ThXalphaPotential::Exchange_hartree(0.0L, 0.7L) == 0.0L,
          "X3c a vanishing density gives a vanishing exchange potential");
}

// =====================================================================
//  X4 : 電子配置
// =====================================================================
static void testX4()
{
    int bad_sum = 0;
    for(int Z = 1; Z <= 92; ++Z){
        const std::vector<ThXalphaPotential::Shell> sh = ThXalphaPotential::GroundConfiguration(Z);
        LD q = 0.0L;
        for(std::size_t i = 0; i < sh.size(); ++i) q += sh[i].q;
        if(std::fabs(q - static_cast<LD>(Z)) > 1.0e-18L) ++bad_sum;
    }
    std::printf("      X4 Z = 1 .. 92 scanned, occupancy-sum mismatches = %d\n", bad_sum);
    check(bad_sum == 0, "X4a the occupancies sum to Z for every element");

    //  Madelung 順と食い違う元素を3つ抜き取る。
    struct Case { int Z; int n; int l; LD q; const char *tag; };
    const Case cs[4] = {
        { 29, 3, 2, 10.0L, "X4b Cu is 3d10 4s1, not 3d9 4s2" },
        { 29, 4, 0,  1.0L, "X4c Cu keeps a single 4s electron" },
        { 46, 5, 0,  0.0L, "X4d Pd has an empty 5s shell" },
        { 79, 5, 2, 10.0L, "X4e Au is 5d10 6s1" }
    };
    for(int c = 0; c < 4; ++c){
        const std::vector<ThXalphaPotential::Shell> sh = ThXalphaPotential::GroundConfiguration(cs[c].Z);
        LD q = 0.0L;
        for(std::size_t i = 0; i < sh.size(); ++i){
            if(sh[i].n == cs[c].n && sh[i].l == cs[c].l) q = sh[i].q;
        }
        check(std::fabs(q - cs[c].q) < 1.0e-18L, cs[c].tag);
    }
}

// =====================================================================
//  X5 : SCF の大域的な性質
// =====================================================================
static void testX5()
{
    const int Zs[4] = { 2, 10, 29, 79 };
    const std::vector<LD> x = MakeGrid(800, 1.0e-6L, 50.0L);
    int unconverged = 0;
    LD worst_el = 0.0L, worst_in = 0.0L, worst_out = 0.0L;

    for(int k = 0; k < 4; ++k){
        const int Z = Zs[k];
        const ThXalphaPotential::ScfResult R =
            ThXalphaPotential::Solve(x, Z, ThXalphaPotential::kAlphaEmpirical);
        if(!R.converged){ ++unconverged; continue; }
        const LD r_in  = std::exp(x.front());
        const LD r_out = std::exp(x.back());
        const LD rv_in  = r_in  * R.V_hartree.front();
        const LD rv_out = r_out * R.V_hartree.back();
        std::printf("      X5 Z=%2d  it=%3d  dV=%.2Le  electrons=%.12Lg  "
                    "rV(in)=%.6Lf  rV(out)=%.3Le\n",
                    Z, R.iterations, R.max_dV_hartree, R.electrons, rv_in, rv_out);
        worst_el  = std::max(worst_el,  std::fabs(R.electrons - static_cast<LD>(Z)));
        worst_in  = std::max(worst_in,  std::fabs((rv_in + static_cast<LD>(Z))
                                                  / static_cast<LD>(Z)));
        worst_out = std::max(worst_out, std::fabs(rv_out));
    }
    std::printf("      X5 worst |electrons - Z| = %.4Lg  |rV(in)+Z|/Z = %.4Lg  "
                "|rV(out)| = %.4Lg\n", worst_el, worst_in, worst_out);

    check(unconverged == 0, "X5a the SCF converges for Z = 2, 10, 29 and 79");
    //  [S3c] 閾値を 1.0e-9 から 1.0e-6 へ緩めた。res.electrons の求積を
    //  _integrate から _cumulative へ移したので、この項目はもはや恒等式ではなく、
    //  2つの求積の離散化差を測る (S3bレビュー M2)。実測の最悪は Z = 79 の
    //  1.863436e-07 である。移す前は 2.082e-17 で、_integrate に10%の系統誤差を
    //  注入しても落ちなかった。減衰次数は X10 で拘束する。
    check(worst_el < 1.0e-6L,
          "X5b the integrated density equals Z");
    // [ORIG]    check(worst_el < 1.0e-9L,
    // [ORIG]          "X5b the integrated density equals Z");
    check(worst_in < 1.0e-4L,
          "X5c r V approaches -Z at the inner end");
    check(worst_out < 1.0e-6L,
          "X5d r V approaches 0 at the outer end of a neutral atom");
}

// =====================================================================
//  X7 : TMSP62 の数表との突き合わせ (診断)
// =====================================================================
static void testX7()
{
    //  TMSP62 の格子の外端 ln r = 4.9 (r = 134 Bohr) まで覆う。
    const std::vector<LD> x = MakeGrid(1200, 1.0e-6L, 140.0L);
    const LD als[3] = { ThXalphaPotential::kAlphaGaspar,
                        ThXalphaPotential::kAlphaEmpirical,
                        ThXalphaPotential::kAlphaSlater };
    const char *nm[3] = { "2/3", "0.7", "1  " };
    LD core_worst = 0.0L;
    int unconverged = 0;

    std::printf("      X7 Cu (Z=29) against PotentialXa.cpp, max |dV/V| by band\n");
    std::printf("      X7 alpha   ln r in [-8,-3]   [-3, 0]     [0, 2]\n");
    for(int a = 0; a < 3; ++a){
        const ThXalphaPotential::ScfResult R = ThXalphaPotential::Solve(x, 29, als[a]);
        if(!R.converged){ ++unconverged; continue; }
        ThAtomicPotential ap;
        ap.InitParamsFromGrid(x, R.V_hartree, x.back(), 29, ThCubicSpline::kNotAKnot);
        LD e[3] = { 0.0L, 0.0L, 0.0L };
        for(int i = 0; i < 11; ++i){
            const LD lr = -8.0L + 0.1L * kCuIdx[i];
            const LD er = std::fabs((ap.GetPotential_hartree(std::exp(lr)) - kCuV[i]) / kCuV[i]);
            const int b = (lr <= -3.0L) ? 0 : ((lr <= 0.0L) ? 1 : 2);
            e[b] = std::max(e[b], er);
        }
        std::printf("      X7  %s     %10.3Le %10.3Le %10.3Le\n", nm[a], e[0], e[1], e[2]);
        core_worst = std::max(core_worst, e[0]);
    }
    check(unconverged == 0, "X7a the SCF converges for every alpha under test");
    check(core_worst < 3.0e-2L,
          "X7b the core of the Cu potential agrees with the TMSP62 table");
}

// =====================================================================
//  X8 : ThAtomicPotential への受け渡し
// =====================================================================
static void testX8()
{
    const std::vector<LD> x = MakeGrid(800, 1.0e-6L, 50.0L);
    const ThXalphaPotential::ScfResult R =
        ThXalphaPotential::Solve(x, 29, ThXalphaPotential::kAlphaEmpirical);
    ThAtomicPotential ap;
    bool threw = false;
    try{
        ap.InitParamsFromGrid(x, R.V_hartree, x.back(), 29, ThCubicSpline::kNotAKnot);
    }catch(...){ threw = true; }
    check(!threw, "X8a the SCF output is accepted by ThAtomicPotential::InitParamsFromGrid");

    //  節点では P = r V のスプラインが原データを通る。V = S(x)/r を戻して確かめる。
    LD worst = 0.0L;
    for(std::size_t i = 1; i + 1 < x.size(); ++i){
        const LD got = ap.GetPotential_hartree(std::exp(x[i]));
        worst = std::max(worst, std::fabs((got - R.V_hartree[i]) / R.V_hartree[i]));
    }
    std::printf("      X8 worst |dV/V| at the nodes = %.4Lg\n", worst);
    check(worst < 1.0e-15L, "X8b GetPotential_hartree reproduces the table at the nodes");
}

// =====================================================================
//  X9 : 例外契約
// =====================================================================
static void testX9()
{
    const std::vector<LD> x = MakeGrid(300, 1.0e-6L, 50.0L);
    std::vector<LD> n(x.size(), 1.0e-3L);
    int thrown = 0, expected = 0;

    #define EXPECT_THROW(stmt) do{ ++expected; \
        try{ stmt; }catch(const std::invalid_argument &){ ++thrown; }catch(...){} }while(0)

    EXPECT_THROW(ThXalphaPotential::Exchange_hartree(1.0L, -0.1L));   // alpha < 0
    EXPECT_THROW(ThXalphaPotential::Exchange_hartree(1.0L,  1.1L));   // alpha > 1
    EXPECT_THROW(ThXalphaPotential::Exchange_hartree(-1.0L, 0.7L));   // 負の密度
    EXPECT_THROW(ThXalphaPotential::GroundConfiguration(0));          // Z < 1
    EXPECT_THROW(ThXalphaPotential::GroundConfiguration(93));         // Z > 92
    {   std::vector<LD> n2(x.size() - 1, 1.0e-3L);
        EXPECT_THROW(ThXalphaPotential::Hartree_hartree(x, n2)); }    // 長さ不一致
    {   std::vector<LD> n2 = n; n2[4] = -1.0L;
        EXPECT_THROW(ThXalphaPotential::Hartree_hartree(x, n2)); }    // 負の密度
    {   std::vector<LD> n2 = n; n2[4] = std::numeric_limits<LD>::quiet_NaN();
        EXPECT_THROW(ThXalphaPotential::Hartree_hartree(x, n2)); }    // 非有限
    {   std::vector<LD> x2 = x; x2[9] = x2[8];
        EXPECT_THROW(ThXalphaPotential::Hartree_hartree(x2, n)); }    // 非単調
    EXPECT_THROW(ThXalphaPotential::Solve(x, 29, 1.5L));              // alpha が範囲外
    EXPECT_THROW(ThXalphaPotential::Solve(x, 29, 0.7L, 0.0L));        // mix が 0
    EXPECT_THROW(ThXalphaPotential::Solve(x, 29, 0.7L, 0.3L, 0.0L));  // tol が 0
    EXPECT_THROW(ThXalphaPotential::Solve(x, 29, 0.7L, 0.3L, 1e-8L, 0)); // max_iter が 0
    {   const std::vector<LD> xs = MakeGrid(300, 1.0e-2L, 50.0L);
        EXPECT_THROW(ThXalphaPotential::Solve(xs, 29, 0.7L)); }       // 内端が粗い
    {   const std::vector<LD> xs = MakeGrid(300, 1.0e-6L, 5.0L);
        EXPECT_THROW(ThXalphaPotential::Solve(xs, 29, 0.7L)); }       // 外端が近い
    //  [S3c] 非等間隔格子。どちらの入口も等間隔を前提に h = x[1] - x[0] を使う。
    //  以前は例外を送出せず、r = 1 近傍で相対誤差0.999の値を返していた
    //  (S3bレビュー M3)。x を二次関数的に配置して前提を破る。
    {   std::vector<LD> x2 = x;
        for(std::size_t i = 0; i < x2.size(); ++i){
            const LD t = static_cast<LD>(i) / static_cast<LD>(x2.size() - 1);
            x2[i] = x.front() + (x.back() - x.front()) * t * t;
        }
        EXPECT_THROW(ThXalphaPotential::Hartree_hartree(x2, n));      // 非等間隔
        EXPECT_THROW(ThXalphaPotential::Solve(x2, 29, 0.7L)); }       // 非等間隔
    #undef EXPECT_THROW

    std::printf("      X9 expected = %d  thrown = %d\n", expected, thrown);
    check(thrown == expected, "X9a every invalid argument throws std::invalid_argument");
}

// =====================================================================
//  X10 : 格子細分に対する振る舞い
// =====================================================================
/*!
 * [S3c] S3bレビューの M2 と M4 に対応する。Cu (Z = 29)、alpha = 0.7 を
 * N = 600、1200、2400 の3格子で解き、1つのSCF列から3つを取る。
 *
 * (1) |electrons - Z| の減衰次数。res.electrons は _cumulative (4点Gregory)、
 *     束縛状態の規格化は _integrate (合成Simpson) と別の求積なので、両者の差が
 *     離散化誤差として残る。ここでその差が消えることを、公開インターフェイス
 *     だけを使って確かめる。内部関数を検査から直接呼ばない。
 *
 * (2) 標本点での r V が離散化に依らないこと。プロファイルが記すマフィンティン
 *     半径は a = 2 Bohr であり ln 2 = 0.693 である。X7 の check は芯の帯
 *     ln r in [-8,-3] しか拘束しておらず、実際に使う領域が検査の外にあった。
 *
 * (3) 同じ標本点の r V の値そのものを固定する。以後の変更で動けば落ちる。
 *
 * (2) と (3) は離散化に依らないことと値が変わっていないことの検査であって、
 * 値が物理的に正しいことの検査ではない。TMSP62 の数表を真値として拘束しないのは、
 * 生成器のソースが 3d-air-image-68 に無く、alpha も相対論補正の有無も孤立原子か
 * 固体かも確認できないためである。数表との照合は X7 に診断として残す。
 */
static void testX10()
{
    const LD ln2 = std::log(2.0L);
    const LD pts[5] = { -3.0L, -1.0L, 0.0L, ln2, 2.0L };

    //  N = 2400 の実測値。-O2 と -O3 -DNDEBUG で全桁一致することを確認済みである。
    const LD ref[5] = { -24.03999132388157L,
                        -10.53305408421948L,
                        -3.215748272692924L,
                        -1.20552734830023L,
                        -0.2182521312506239L };

    const int Ns[3] = { 600, 1200, 2400 };
    LD el[3];
    LD rv[3][5];
    int unconverged = 0;

    for(int g = 0; g < 3; ++g){
        const std::vector<LD> x = MakeGrid(Ns[g], 1.0e-6L, 50.0L);
        const ThXalphaPotential::ScfResult R =
            ThXalphaPotential::Solve(x, 29, ThXalphaPotential::kAlphaEmpirical);
        if(!R.converged){ ++unconverged; el[g] = 0.0L;
            for(int i = 0; i < 5; ++i) rv[g][i] = 0.0L;
            continue; }
        el[g] = std::fabs(R.electrons - 29.0L);
        ThAtomicPotential ap;
        ap.InitParamsFromGrid(x, R.V_hartree, x.back(), 29, ThCubicSpline::kNotAKnot);
        for(int i = 0; i < 5; ++i){
            const LD r = std::exp(pts[i]);
            rv[g][i] = r * ap.GetPotential_hartree(r);
        }
    }
    check(unconverged == 0, "X10a the SCF converges on all three grids");
    if(unconverged != 0) return;

    //  --- (1) 求積の差が4次で消える ---
    const LD o1 = std::log(el[0] / el[1]) / std::log(2.0L);
    const LD o2 = std::log(el[1] / el[2]) / std::log(2.0L);
    std::printf("      X10 |electrons - Z| = %.4Le %.4Le %.4Le  order = %.4Lf %.4Lf\n",
                el[0], el[1], el[2], o1, o2);
    check(o1 > 3.5L && o1 < 4.5L && o2 > 3.5L && o2 < 4.5L,
          "X10b the two quadratures agree at fourth order under refinement");

    //  --- (2) 標本点の r V が離散化に依らない ---
    LD worst_conv = 0.0L;
    for(int i = 0; i < 5; ++i){
        worst_conv = std::max(worst_conv, std::fabs((rv[1][i] - rv[2][i]) / rv[2][i]));
    }
    std::printf("      X10 worst |d(rV)/rV| between N = 1200 and 2400 = %.4Le\n", worst_conv);
    check(worst_conv < 2.0e-5L,
          "X10c r V including the muffin-tin radius is grid independent");

    //  --- (3) 標本点の r V の値を固定する ---
    LD worst_pin = 0.0L;
    std::printf("      X10 ln r        r V (N=2400)          |d/ref|\n");
    for(int i = 0; i < 5; ++i){
        const LD d = std::fabs((rv[2][i] - ref[i]) / ref[i]);
        std::printf("      X10 %+7.4Lf  %22.16Lg  %.4Le\n", pts[i], rv[2][i], d);
        worst_pin = std::max(worst_pin, d);
    }
    check(worst_pin < 1.0e-4L,
          "X10d r V at the sampled points matches the values recorded in S3c");
}

// =====================================================================
int main()
{
    testX1();
    testX3();
    testX4();
    testX5();
    testX7();
    testX8();
    testX9();
    testX10();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
