/*!
 * \file test_ThCubicSpline.cpp
 * \brief ThCubicSpline の受け入れ検査。ctest から実行する。
 *
 * 検査関数は10本である。check() の呼び出しはこれより多い。
 *
 *   U1  節点の再現
 *   U2  1階微分の連続 (三重対角系の残差)
 *   U3  自然境界条件と1次関数の厳密再現
 *   U4  固定境界条件と3次多項式の厳密再現
 *   U5  例外契約
 *   U6  収束次数
 *   U7  not-a-knot
 *   U8  周期境界条件
 *   U9  区間索引
 *   U10 1階微分の評価 (EvalDeriv)
 *
 * [ORIG]  * 検査関数は9本である。check() の呼び出しはこれより多い。
 * [ORIG]  *   U1 節点の再現   (以下 U9 まで、字下げのみ変更した)
 * [ORIG]  * 検査関数は8本である。check() の呼び出しはこれより多い。
 * [ORIG]  * 検査は6項目である。
 *
 * 参照の取り方。被補間関数は閉形式で与え、その微分も解析的に書く。
 * th_lib の他のヘッダを経由しないので、検査が th_lib 自身を基準にすることは
 * ない。U2 は実装の評価経路を使わず、公開された m_i から S' の片側極限を
 * 独立に組み立てて突き合わせる。
 *
 * 終了コードは失敗0で0、それ以外で1である。
 */

#include "ThCubicSpline.h"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

typedef long double LD;

//! x87拡張倍精度の計算機イプシロン。2^-63 = 1.084e-19。
static const LD LDEPS = std::numeric_limits<LD>::epsilon();

/*!
 * \brief long double 2値のビット比較。先頭10バイトを見る。
 *
 * == を使うと NaN 同士が不一致になる。極端な格子では両辺とも NaN になりうるので、
 * 同一性はビットで見る。x87拡張倍精度は16バイト境界に80ビットで置かれる。
 */
static bool same_bits(LD a, LD b) { return std::memcmp(&a, &b, 10) == 0; }

static int g_fail = 0;
static void check(bool ok, const char *tag)
{
    std::printf("%s %s\n", ok ? "[ OK ]" : "[FAIL]", tag);
    if(!ok) ++g_fail;
}

// =====================================================================
// 参照と道具
// =====================================================================

//! 被補間関数。exp(-x) sin(3x)。4階微分の大きさは |(-1+3i)^4| = 100 で抑えられる。
static LD fref(LD x)  { return std::exp(-x) * std::sin(3.0L*x); }
static LD fpref(LD x) { return std::exp(-x) * (3.0L*std::cos(3.0L*x) - std::sin(3.0L*x)); }

//! 等間隔格子。
static std::vector<LD> uniform_grid(LD x0, LD x1, std::size_t n)
{
    std::vector<LD> x(n);
    for(std::size_t i = 0; i < n; ++i){
        x[i] = x0 + (x1 - x0) * static_cast<LD>(i) / static_cast<LD>(n - 1);
    }
    x[n-1] = x1;
    return x;
}

//! 非等間隔格子。t^2 で写すので間隔は単調に広がる。
static std::vector<LD> squeezed_grid(LD x0, LD x1, std::size_t n)
{
    std::vector<LD> x(n);
    for(std::size_t i = 0; i < n; ++i){
        const LD t = static_cast<LD>(i) / static_cast<LD>(n - 1);
        x[i] = x0 + (x1 - x0) * t * t;
    }
    x[n-1] = x1;
    return x;
}

static std::vector<LD> apply(LD (*f)(LD), const std::vector<LD> &x)
{
    std::vector<LD> y(x.size());
    for(std::size_t i = 0; i < x.size(); ++i) y[i] = f(x[i]);
    return y;
}

/*!
 * \brief 区間 j の左端における S' を、公開された節点値と m_i から組み立てる。
 *
 * S' = (y_{j+1}-y_j)/h + (h/6)[-(3A^2-1) m_j + (3B^2-1) m_{j+1}] であり、
 * 左端は A = 1、B = 0、右端は A = 0、B = 1 である。
 */
static LD deriv_at_left(const ThCubicSpline &s, std::size_t j)
{
    const LD h = s.NodeX(j+1) - s.NodeX(j);
    return (s.NodeY(j+1) - s.NodeY(j)) / h
         - (h / 6.0L) * (2.0L*s.SecondDeriv(j) + s.SecondDeriv(j+1));
}
static LD deriv_at_right(const ThCubicSpline &s, std::size_t j)
{
    const LD h = s.NodeX(j+1) - s.NodeX(j);
    return (s.NodeY(j+1) - s.NodeY(j)) / h
         + (h / 6.0L) * (s.SecondDeriv(j) + 2.0L*s.SecondDeriv(j+1));
}

/*!
 * \brief 内点 i = 1 ... n-2 における S' の左右の極限の最大相対差。
 *
 * 三重対角系の内点の行そのものである。係数を1つでも取り違えれば残差として現れる。
 */
static LD interior_c1_gap(const ThCubicSpline &s)
{
    const std::size_t n = s.Size();
    LD scale = 0.0L;
    for(std::size_t j = 0; j + 1 < n; ++j){
        const LD dl = std::fabs(deriv_at_left(s, j));
        const LD dr = std::fabs(deriv_at_right(s, j));
        if(dl > scale) scale = dl;
        if(dr > scale) scale = dr;
    }
    LD worst = 0.0L;
    for(std::size_t i = 1; i + 1 < n; ++i){
        const LD gap = std::fabs(deriv_at_right(s, i-1) - deriv_at_left(s, i)) / scale;
        if(gap > worst) worst = gap;
    }
    return worst;
}

/*!
 * \brief 周期の巻き戻し。S'(x_0) と S'(x_{n-1}) の相対差。
 *
 * 巡回三重対角系の行0である。角成分 beta と b_0、c_0、d_0 がここに現れる。
 */
static LD wrap_c1_gap(const ThCubicSpline &s)
{
    const std::size_t n = s.Size();
    LD scale = 0.0L;
    for(std::size_t j = 0; j + 1 < n; ++j){
        const LD dl = std::fabs(deriv_at_left(s, j));
        if(dl > scale) scale = dl;
    }
    return std::fabs(deriv_at_left(s, 0) - deriv_at_right(s, n-2)) / scale;
}

//! 区間ごとに per_interval 点を取って最大絶対誤差を返す。区間 [jb, je) のみ見る。
static LD max_err(const ThCubicSpline &s, LD (*f)(LD),
                  std::size_t jb, std::size_t je, int per_interval)
{
    LD worst = 0.0L;
    for(std::size_t j = jb; j < je; ++j){
        const LD xa = s.NodeX(j);
        const LD xb = s.NodeX(j+1);
        for(int k = 0; k <= per_interval; ++k){
            const LD t = static_cast<LD>(k) / static_cast<LD>(per_interval);
            const LD x = xa + (xb - xa) * t;
            const LD e = std::fabs(s.Eval(x) - f(x));
            if(e > worst) worst = e;
        }
    }
    return worst;
}

/*!
 * \brief max_err の1階微分版。EvalDeriv と f' の最大絶対誤差を返す。
 *
 * 節点だけを見ると S' は超収束して O(h^4) になるので、区間の内点を含めて取る。
 * 標本の取り方は max_err と同一にしてある。
 */
static LD max_deriv_err(const ThCubicSpline &s, LD (*f)(LD),
                        std::size_t jb, std::size_t je, int per_interval)
{
    LD worst = 0.0L;
    for(std::size_t j = jb; j < je; ++j){
        const LD xa = s.NodeX(j);
        const LD xb = s.NodeX(j+1);
        for(int k = 0; k <= per_interval; ++k){
            const LD t = static_cast<LD>(k) / static_cast<LD>(per_interval);
            const LD x = xa + (xb - xa) * t;
            const LD e = std::fabs(s.EvalDeriv(x) - f(x));
            if(e > worst) worst = e;
        }
    }
    return worst;
}

// =====================================================================
// U1: 節点の再現
// =====================================================================
static void testU1()
{
    LD worst = 0.0L;
    for(int g = 0; g < 2; ++g){
        const std::vector<LD> x = (g == 0) ? uniform_grid(0.2L, 3.0L, 25)
                                           : squeezed_grid(0.2L, 3.0L, 25);
        const std::vector<LD> y = apply(fref, x);
        ThCubicSpline s;
        s.BuildNatural(x, y);
        LD scale = 0.0L;
        for(std::size_t i = 0; i < y.size(); ++i){
            if(std::fabs(y[i]) > scale) scale = std::fabs(y[i]);
        }
        for(std::size_t i = 0; i < x.size(); ++i){
            const LD e = std::fabs(s.Eval(x[i]) - y[i]) / scale;
            if(e > worst) worst = e;
        }
    }
    std::printf("      U1 max |S(x_i)-y_i|/max|y| = %.6Lg\n", worst);
    check(worst <= 1.0e-18L, "U1 node reproduction");
}

// =====================================================================
// U2: 1階微分の連続
// =====================================================================
/*!
 * \brief 内点で S' の左右の極限が一致することを見る。
 *
 * この一致は三重対角系そのものであり、係数行列の解き方が誤っていれば真っ先に
 * 崩れる。上対角を落として解いた場合、S'' が真値の 1.2 倍程度になり、ここに
 * O(1) の残差が現れる。
 */
static void testU2()
{
    LD worst = 0.0L;
    for(int g = 0; g < 2; ++g){
        for(int bc = 0; bc < 2; ++bc){
            const std::vector<LD> x = (g == 0) ? uniform_grid(0.2L, 3.0L, 25)
                                               : squeezed_grid(0.2L, 3.0L, 25);
            const std::vector<LD> y = apply(fref, x);
            ThCubicSpline s;
            if(bc == 0) s.BuildNatural(x, y);
            else        s.BuildClamped(x, y, fpref(x.front()), fpref(x.back()));

            const LD gap = interior_c1_gap(s);
            if(gap > worst) worst = gap;
            // [ORIG]             LD scale = 0.0L;
            // [ORIG]             for(std::size_t j = 0; j + 1 < x.size(); ++j){
            // [ORIG]                 const LD dl = std::fabs(deriv_at_left(s, j));
            // [ORIG]                 const LD dr = std::fabs(deriv_at_right(s, j));
            // [ORIG]                 if(dl > scale) scale = dl;
            // [ORIG]                 if(dr > scale) scale = dr;
            // [ORIG]             }
            // [ORIG]             for(std::size_t i = 1; i + 1 < x.size(); ++i){
            // [ORIG]                 const LD gap = std::fabs(deriv_at_right(s, i-1) - deriv_at_left(s, i));
            // [ORIG]                 if(gap / scale > worst) worst = gap / scale;
            // [ORIG]             }
            // [ORIG] 同一の計算を U8 でも要するため interior_c1_gap へ括り出した。
            // [ORIG] 走査の範囲と scale の取り方は変えていない。
        }
    }
    std::printf("      U2 max |S'(x_i-) - S'(x_i+)|/max|S'| = %.6Lg\n", worst);
    check(worst <= 1.0e-16L, "U2 first derivative continuity");
}

// =====================================================================
// U3: 自然境界条件
// =====================================================================
static LD flin(LD x) { return 2.5L*x - 1.25L; }

static void testU3()
{
    const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 25);
    ThCubicSpline s;
    s.BuildNatural(x, apply(fref, x));
    const bool ends_zero = (s.SecondDeriv(0) == 0.0L)
                        && (s.SecondDeriv(s.Size()-1) == 0.0L);
    check(ends_zero, "U3a natural end curvature is exactly zero");

    // 1次関数。自然境界条件が厳密に再現できるのは1次以下である。
    LD worst = 0.0L;
    for(int g = 0; g < 2; ++g){
        const std::vector<LD> xl = (g == 0) ? uniform_grid(0.2L, 3.0L, 25)
                                            : squeezed_grid(0.2L, 3.0L, 25);
        ThCubicSpline sl;
        sl.BuildNatural(xl, apply(flin, xl));
        const LD scale = std::fabs(flin(xl.back()));
        const LD e = max_err(sl, flin, 0, sl.Size()-1, 5) / scale;
        if(e > worst) worst = e;
    }
    std::printf("      U3 max |S-f|/max|f| for linear f = %.6Lg\n", worst);
    check(worst <= 1.0e-18L, "U3b natural BC reproduces a linear function");
}

// =====================================================================
// U4: 固定境界条件
// =====================================================================
static LD fcub(LD x)  { return ((0.75L*x - 1.5L)*x + 2.25L)*x - 0.5L; }
static LD fpcub(LD x) { return (2.25L*x - 3.0L)*x + 2.25L; }

static void testU4()
{
    LD worst = 0.0L;
    for(int g = 0; g < 2; ++g){
        const std::vector<LD> x = (g == 0) ? uniform_grid(0.2L, 3.0L, 21)
                                           : squeezed_grid(0.2L, 3.0L, 21);
        ThCubicSpline s;
        s.BuildClamped(x, apply(fcub, x), fpcub(x.front()), fpcub(x.back()));
        LD scale = 0.0L;
        for(std::size_t i = 0; i < x.size(); ++i){
            if(std::fabs(fcub(x[i])) > scale) scale = std::fabs(fcub(x[i]));
        }
        const LD e = max_err(s, fcub, 0, s.Size()-1, 5) / scale;
        if(e > worst) worst = e;
    }
    std::printf("      U4 max |S-f|/max|f| for cubic f = %.6Lg\n", worst);
    check(worst <= 1.0e-16L, "U4 clamped BC reproduces a cubic");
}

// =====================================================================
// U5: 例外契約
// =====================================================================
static bool throws_invalid(void (*body)())
{
    try{ body(); }
    catch(const std::invalid_argument &){ return true; }
    catch(...){ return false; }
    return false;
}

static void body_short()    { ThCubicSpline s; std::vector<LD> x(1, 1.0L), y(1, 2.0L); s.BuildNatural(x, y); }
static void body_mismatch() { ThCubicSpline s; std::vector<LD> x(4, 0.0L), y(3, 0.0L);
                              for(std::size_t i = 0; i < 4; ++i) x[i] = static_cast<LD>(i);
                              s.BuildNatural(x, y); }
static void body_unsorted() { ThCubicSpline s; std::vector<LD> x(4), y(4, 1.0L);
                              x[0] = 0.0L; x[1] = 2.0L; x[2] = 1.0L; x[3] = 3.0L;
                              s.BuildNatural(x, y); }
static void body_not_built(){ ThCubicSpline s; s.Eval(0.5L); }
static void body_below()    { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
                              s.BuildNatural(x, apply(fref, x)); s.Eval(0.1L); }
static void body_above()    { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
                              s.BuildNatural(x, apply(fref, x)); s.Eval(3.1L); }
static void body_nan()      { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
                              s.BuildNatural(x, apply(fref, x));
                              s.Eval(std::numeric_limits<LD>::quiet_NaN()); }

//! not-a-knot は4点未満を受け付けない。
static void body_nak_short() { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.0L, 1.0L, 3);
                               s.BuildNotAKnot(x, apply(fref, x)); }
//! 周期境界条件は4点未満を受け付けない。
static void body_per_short() { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.0L, 1.0L, 3);
                               std::vector<LD> y(3, 1.0L); s.BuildPeriodic(x, y); }
//! 周期境界条件は y_0 != y_{n-1} を受け付けない。
static void body_per_open()  { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.0L, 1.0L, 6);
                               std::vector<LD> y(6, 1.0L); y[5] = 1.5L; s.BuildPeriodic(x, y); }
//! in_x の先頭の Inf を受け付けない。狭義単調増加は満たしていても弾く。
static void body_inf_x()      { ThCubicSpline s; std::vector<LD> x(5), y(5, 1.0L);
                                x[0] = -std::numeric_limits<LD>::infinity();
                                for(std::size_t i = 1; i < 5; ++i) x[i] = static_cast<LD>(i);
                                s.BuildNatural(x, y); }
/*!
 * \brief in_x の末尾の Inf を受け付けない。
 *
 * 末尾に置くのは、後続の要素が無く狭義単調増加の検査に掛からないためである。
 * これを弾けるのは有限性の検査だけであり、先頭の場合とは別の分岐を通る。
 */
static void body_inf_x_back() { ThCubicSpline s; std::vector<LD> x(5), y(5, 1.0L);
                                for(std::size_t i = 0; i < 4; ++i) x[i] = static_cast<LD>(i);
                                x[4] = std::numeric_limits<LD>::infinity();
                                s.BuildNatural(x, y); }
//! in_y の Inf を受け付けない。自然境界条件でも弾く。
static void body_inf_y()     { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.0L, 1.0L, 6);
                               std::vector<LD> y = apply(fref, x);
                               y[3] = std::numeric_limits<LD>::infinity();
                               s.BuildNatural(x, y); }
/*!
 * \brief in_y の内点の NaN を受け付けない。
 *
 * y_0 == y_{n-1} は成立しているので周期性の検査は通る。有限性の検査だけが弾く。
 * 両者を分けていない実装では、端が NaN の場合にのみ (NaN 同士の比較が偽になる
 * 副作用で) 弾かれ、内点の NaN は素通りしていた。
 */
static void body_nan_y()     { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.0L, 1.0L, 6);
                               std::vector<LD> y(6, 1.0L);
                               y[3] = std::numeric_limits<LD>::quiet_NaN();
                               s.BuildPeriodic(x, y); }

/*
 * EvalDeriv の例外契約。Eval と同一である。_locate を共有しているので同じ分岐を
 * 通るが、共有が崩れた場合に片方だけ素通りすることを検出するために別に置く。
 */
static void body_d_not_built(){ ThCubicSpline s; s.EvalDeriv(0.5L); }
static void body_d_below()    { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
                                s.BuildNatural(x, apply(fref, x)); s.EvalDeriv(0.1L); }
static void body_d_above()    { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
                                s.BuildNatural(x, apply(fref, x)); s.EvalDeriv(3.1L); }
static void body_d_nan()      { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
                                s.BuildNatural(x, apply(fref, x));
                                s.EvalDeriv(std::numeric_limits<LD>::quiet_NaN()); }

static void testU5()
{
    const bool ok = throws_invalid(body_short)
                 && throws_invalid(body_mismatch)
                 && throws_invalid(body_unsorted)
                 && throws_invalid(body_not_built)
                 && throws_invalid(body_below)
                 && throws_invalid(body_above)
                 && throws_invalid(body_nan)
                 && throws_invalid(body_nak_short)
                 && throws_invalid(body_per_short)
                 && throws_invalid(body_per_open)
                 && throws_invalid(body_inf_y)
                 && throws_invalid(body_nan_y)
                 && throws_invalid(body_inf_x)
                 && throws_invalid(body_inf_x_back)
                 && throws_invalid(body_d_not_built)
                 && throws_invalid(body_d_below)
                 && throws_invalid(body_d_above)
                 && throws_invalid(body_d_nan);
    check(ok, "U5 exception contract (18 violations)");
    // [ORIG]     check(ok, "U5 exception contract (14 violations)");
    // [ORIG]     check(ok, "U5 exception contract (13 violations)");
    // [ORIG]     check(ok, "U5 exception contract (12 violations)");
    // [ORIG]     check(ok, "U5 exception contract (10 violations)");
    // [ORIG]     check(ok, "U5 exception contract (7 violations)");

    ThCubicSpline s;
    const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
    check(!s.IsReady() && !s.IsInRange(1.0L), "U5b IsInRange is false before BuildNatural");
    s.BuildNatural(x, apply(fref, x));
    check(s.IsReady() && s.IsInRange(0.2L) && s.IsInRange(3.0L) && !s.IsInRange(3.1L),
          "U5c IsInRange after BuildNatural");
    // [ORIG]     check(!s.IsReady() && !s.IsInRange(1.0L), "U5b InRange is false before Build");
    // [ORIG]           "U5c InRange after Build");
    // [ORIG] タグが改名前の InRange と Build を指していた。
}

// =====================================================================
// U6: 収束次数
// =====================================================================
/*!
 * \brief 節点数を倍にしたときの最大誤差比を見る。
 *
 * 固定境界条件は全域で O(h^4) なので比は 16 に近づく。自然境界条件は端の
 * 近傍だけ O(h^2) に落ちるので、最初の区間に限れば比は 4 付近になる。
 */
static void testU6()
{
    const std::size_t nn[5] = { 21, 41, 81, 161, 321 };
    LD ec[5], en[5];
    for(int s5 = 0; s5 < 5; ++s5){
        const std::vector<LD> x = uniform_grid(0.2L, 3.0L, nn[s5]);
        const std::vector<LD> y = apply(fref, x);
        ThCubicSpline sc, sn;
        sc.BuildClamped(x, y, fpref(x.front()), fpref(x.back()));
        sn.BuildNatural(x, y);
        ec[s5] = max_err(sc, fref, 0, sc.Size()-1, 8);
        en[s5] = max_err(sn, fref, 0, 1, 64);
    }
    bool ok_c = true;
    bool ok_n = true;
    for(int s5 = 0; s5 + 1 < 5; ++s5){
        const LD rc = ec[s5] / ec[s5+1];
        const LD rn = en[s5] / en[s5+1];
        std::printf("      U6 n=%3d->%3d  clamped err %.4Lg ratio %.3Lf | "
                    "natural first-interval err %.4Lg ratio %.3Lf\n",
                    static_cast<int>(nn[s5]), static_cast<int>(nn[s5+1]),
                    ec[s5], rc, en[s5], rn);
        if(!(rc >= 14.0L && rc <= 18.0L)) ok_c = false;
        if(!(rn >=  3.0L && rn <=  5.0L)) ok_n = false;
    }
    check(ok_c, "U6a clamped BC converges at order 4");
    check(ok_n, "U6b natural BC degrades to order 2 near the end");
}

// =====================================================================
// U7: not-a-knot
// =====================================================================
/*!
 * \brief 3次多項式の厳密再現、S''' の連続、端の収束次数を見る。
 *
 * not-a-knot は端の1階微分を要求しないが、3次多項式を厳密に再現する。
 * 自然境界条件が端で O(h^2) に落ちるのに対し、こちらは端でも O(h^4) を保つ。
 */
static void testU7()
{
    // 3次多項式の厳密再現。端点の微分を与えていないことに注意する。
    LD worst = 0.0L;
    for(int g = 0; g < 2; ++g){
        const std::vector<LD> x = (g == 0) ? uniform_grid(0.2L, 3.0L, 21)
                                           : squeezed_grid(0.2L, 3.0L, 21);
        ThCubicSpline s;
        s.BuildNotAKnot(x, apply(fcub, x));
        LD scale = 0.0L;
        for(std::size_t i = 0; i < x.size(); ++i){
            if(std::fabs(fcub(x[i])) > scale) scale = std::fabs(fcub(x[i]));
        }
        const LD e = max_err(s, fcub, 0, s.Size()-1, 5) / scale;
        if(e > worst) worst = e;
    }
    std::printf("      U7 max |S-f|/max|f| for cubic f = %.6Lg\n", worst);
    check(worst <= 1.0e-16L, "U7a not-a-knot reproduces a cubic");

    // S''' の連続。区間 j の S''' は (m_{j+1} - m_j)/h_j である。
    LD jump = 0.0L;
    LD s3scale = 0.0L;
    {
        const std::vector<LD> x = squeezed_grid(0.2L, 3.0L, 21);
        ThCubicSpline s;
        s.BuildNotAKnot(x, apply(fref, x));
        const std::size_t nn = s.Size();
        for(std::size_t j = 0; j + 1 < nn; ++j){
            const LD h = s.NodeX(j+1) - s.NodeX(j);
            const LD t = std::fabs((s.SecondDeriv(j+1) - s.SecondDeriv(j)) / h);
            if(t > s3scale) s3scale = t;
        }
        const std::size_t js[2] = { 0, nn - 3 };
        for(int q = 0; q < 2; ++q){
            const std::size_t j = js[q];
            const LD hA = s.NodeX(j+1) - s.NodeX(j);
            const LD hB = s.NodeX(j+2) - s.NodeX(j+1);
            const LD sA = (s.SecondDeriv(j+1) - s.SecondDeriv(j))   / hA;
            const LD sB = (s.SecondDeriv(j+2) - s.SecondDeriv(j+1)) / hB;
            const LD t  = std::fabs(sA - sB) / s3scale;
            if(t > jump) jump = t;
        }
    }
    std::printf("      U7 max |S'''(x-) - S'''(x+)|/max|S'''| = %.6Lg\n", jump);
    check(jump <= 1.0e-16L, "U7b not-a-knot keeps the third derivative continuous");

    /*
     * 端の第1区間における収束次数。自然境界条件と対比する。
     * not-a-knot は端でも4次だが、粗い格子では比が下から16へ近づく前漸近域に
     * ある。判定は最後の比を 16 ± 2 に置き、途中の比には 12 以上のみを課す。
     * 2次へ退化すれば比は 4 付近になるので、この下限で検出できる。
     * 下端を 21 から 41 へ上げてある。21 起点では最初の比が 12.644 で下限 12 に
     * 対する余裕が 5% しかなく、丸めの変化で落ちうるためである。
     */
    const std::size_t nn[5] = { 41, 81, 161, 321, 641 };
    // [ORIG]     const std::size_t nn[5] = { 21, 41, 81, 161, 321 };
    LD ek[5], en[5];
    for(int s5 = 0; s5 < 5; ++s5){
        const std::vector<LD> x = uniform_grid(0.2L, 3.0L, nn[s5]);
        const std::vector<LD> y = apply(fref, x);
        ThCubicSpline sk, sn;
        sk.BuildNotAKnot(x, y);
        sn.BuildNatural(x, y);
        ek[s5] = max_err(sk, fref, 0, 1, 64);
        en[s5] = max_err(sn, fref, 0, 1, 64);
    }
    bool ok = true;
    for(int s5 = 0; s5 + 1 < 5; ++s5){
        const LD rk = ek[s5] / ek[s5+1];
        std::printf("      U7 n=%3d->%3d  not-a-knot first-interval err %.4Lg ratio %.3Lf "
                    "| natural %.4Lg ratio %.3Lf\n",
                    static_cast<int>(nn[s5]), static_cast<int>(nn[s5+1]),
                    ek[s5], rk, en[s5], en[s5]/en[s5+1]);
        if(!(rk >= 12.0L)) ok = false;
        if(s5 + 2 == 5 && !(rk >= 14.0L && rk <= 18.0L)) ok = false;
    }
    check(ok, "U7c not-a-knot keeps order 4 at the end");

    /*
     * 宣言した下限 n = 4 と n = 5。n = 4 では2つの not-a-knot 条件が x_1 と x_2 に
     * 課され、全域が1つの3次多項式になる。したがって3次多項式の厳密再現は下限でも
     * 成り立つ。等間隔と非等間隔の双方を見る。
     */
    LD worst_small = 0.0L;
    for(int q = 0; q < 4; ++q){
        const std::size_t n = (q < 2) ? 4 : 5;
        const std::vector<LD> x = (q % 2 == 0) ? uniform_grid(0.2L, 3.0L, n)
                                               : squeezed_grid(0.2L, 3.0L, n);
        ThCubicSpline s;
        s.BuildNotAKnot(x, apply(fcub, x));
        LD scale = 0.0L;
        for(std::size_t i = 0; i < n; ++i){
            if(std::fabs(fcub(x[i])) > scale) scale = std::fabs(fcub(x[i]));
        }
        const LD e = max_err(s, fcub, 0, s.Size()-1, 7) / scale;
        if(e > worst_small) worst_small = e;
    }
    std::printf("      U7 max |S-f|/max|f| for cubic f at n = 4, 5 = %.6Lg\n", worst_small);
    check(worst_small <= 1.0e-16L, "U7d not-a-knot reproduces a cubic at n = 4 and n = 5");
}

// =====================================================================
// U8: 周期境界条件
// =====================================================================
//! 周期 2pi の被補間関数。y_0 == y_{n-1} を厳密にするため両端で同じ式を使う。
static LD fper(LD x)  { return std::sin(x) + 0.5L*std::sin(2.0L*x); }
static LD fpper(LD x) { return std::cos(x) + std::cos(2.0L*x); }

static void testU8()
{
    const LD two_pi = 2.0L * 3.14159265358979323846264338327950288L;

    /*
     * 巡回三重対角系の全行の残差を見る。
     * 行1から行 N-1 は内点 1 ... n-2 における S' の連続であり、角成分 alpha
     * (A[N-1][0] = h_{n-2}/6) は行 N-1 に現れる。行0は巻き戻し S'(x_0) = S'(x_{n-1})
     * であり、角成分 beta (A[0][N-1]) と b_0、c_0、d_0 がここに現れる。
     *
     * 等間隔格子では h_0 = h_{n-2} となって h_first と h_last が区別できないため、
     * 非等間隔格子を必ず含める。squeezed_grid は h_last/h_first が 2(n-1) 程度に
     * なるので、両者の取り違えは相対 10^-1 の残差として出る。
     *
     * m_0 == m_{n-1} は求解の結果ではない。実装が m[n-1] = m[0] と無条件に代入して
     * いるため常に真であり、検査として情報を持たない。ここでは見ない。
     */
    {
        const std::size_t nn[3] = { 33, 17, 8 };
        LD worst_in = 0.0L;
        LD worst_wrap = 0.0L;
        for(int q = 0; q < 6; ++q){
            const std::size_t n = nn[q / 2];
            const std::vector<LD> x = (q % 2 == 0) ? uniform_grid(0.0L, two_pi, n)
                                                   : squeezed_grid(0.0L, two_pi, n);
            std::vector<LD> y = apply(fper, x);
            y[n-1] = y[0]; // 端の丸めをそろえる
            ThCubicSpline s;
            s.BuildPeriodic(x, y);
            const LD gi = interior_c1_gap(s);
            const LD gw = wrap_c1_gap(s);
            if(gi > worst_in)   worst_in   = gi;
            if(gw > worst_wrap) worst_wrap = gw;
        }
        std::printf("      U8 max interior |S'(x_i-) - S'(x_i+)|/max|S'| = %.6Lg\n", worst_in);
        std::printf("      U8 max wrap |S'(x_0) - S'(x_{n-1})|/max|S'| = %.6Lg\n", worst_wrap);
        check(worst_in   <= 1.0e-16L, "U8a periodic BC keeps S' continuous at the interior nodes");
        check(worst_wrap <= 1.0e-16L, "U8b periodic BC matches the first derivative at both ends");
    }
    // [ORIG]     // m_0 == m_{n-1} が厳密であること、S' が両端で一致すること。
    // [ORIG]     {
    // [ORIG]         const std::size_t n = 33;
    // [ORIG]         const std::vector<LD> x = uniform_grid(0.0L, two_pi, n);
    // [ORIG]         std::vector<LD> y = apply(fper, x);
    // [ORIG]         y[n-1] = y[0]; // 端の丸めをそろえる
    // [ORIG]         ThCubicSpline s;
    // [ORIG]         s.BuildPeriodic(x, y);
    // [ORIG]         const bool m_same = (s.SecondDeriv(0) == s.SecondDeriv(n-1));
    // [ORIG]         const LD dl = deriv_at_left(s, 0);          // S'(x_0)
    // [ORIG]         const LD dr = deriv_at_right(s, n-2);       // S'(x_{n-1})
    // [ORIG]         LD scale = 0.0L;
    // [ORIG]         for(std::size_t j = 0; j + 1 < n; ++j){
    // [ORIG]             const LD t = std::fabs(deriv_at_left(s, j));
    // [ORIG]             if(t > scale) scale = t;
    // [ORIG]         }
    // [ORIG]         const LD gap = std::fabs(dl - dr) / scale;
    // [ORIG]         std::printf("      U8 |S'(x_0) - S'(x_{n-1})|/max|S'| = %.6Lg\n", gap);
    // [ORIG]         check(m_same, "U8a periodic BC gives m_0 == m_{n-1} exactly");
    // [ORIG]         check(gap <= 1.0e-16L, "U8b periodic BC matches the first derivative at both ends");
    // [ORIG]     }
    // [ORIG] 等間隔格子1本だけで測っており、角成分と行0の係数の誤りを検出できなかった。

    // 収束次数。周期関数に対しては端も内部も O(h^4) である。
    {
        const std::size_t nn[4] = { 17, 33, 65, 129 };
        LD ep[4];
        for(int s4 = 0; s4 < 4; ++s4){
            const std::vector<LD> x = uniform_grid(0.0L, two_pi, nn[s4]);
            std::vector<LD> y = apply(fper, x);
            y[nn[s4]-1] = y[0];
            ThCubicSpline s;
            s.BuildPeriodic(x, y);
            ep[s4] = max_err(s, fper, 0, s.Size()-1, 8);
        }
        bool ok = true;
        for(int s4 = 0; s4 + 1 < 4; ++s4){
            const LD r = ep[s4] / ep[s4+1];
            std::printf("      U8 n=%3d->%3d  periodic err %.4Lg ratio %.3Lf\n",
                        static_cast<int>(nn[s4]), static_cast<int>(nn[s4+1]), ep[s4], r);
            if(!(r >= 14.0L && r <= 18.0L)) ok = false;
        }
        check(ok, "U8c periodic BC converges at order 4 over the whole range");
    }

    // 節点での1階微分が解析値に近づくこと。粗い格子でも符号と大きさが合う。
    {
        const std::size_t n = 65;
        const std::vector<LD> x = uniform_grid(0.0L, two_pi, n);
        std::vector<LD> y = apply(fper, x);
        y[n-1] = y[0];
        ThCubicSpline s;
        s.BuildPeriodic(x, y);
        LD worst = 0.0L;
        for(std::size_t j = 0; j + 1 < n; ++j){
            const LD e = std::fabs(deriv_at_left(s, j) - fpper(s.NodeX(j)));
            if(e > worst) worst = e;
        }
        std::printf("      U8 max |S'(x_i) - f'(x_i)| = %.6Lg\n", worst);
        check(worst <= 1.0e-5L, "U8d periodic BC reproduces the first derivative");
    }

    /*
     * 宣言した下限 n = 4 と n = 5。未知数は n-1 個であり、n = 4 では Sherman-Morrison
     * の修正が大きさ3の系に対して働く。等間隔と非等間隔の双方を見る。
     */
    {
        LD worst_node = 0.0L;
        LD worst_in   = 0.0L;
        LD worst_wrap = 0.0L;
        for(int q = 0; q < 4; ++q){
            const std::size_t n = (q < 2) ? 4 : 5;
            const std::vector<LD> x = (q % 2 == 0) ? uniform_grid(0.0L, two_pi, n)
                                                   : squeezed_grid(0.0L, two_pi, n);
            std::vector<LD> y = apply(fper, x);
            y[n-1] = y[0];
            ThCubicSpline s;
            s.BuildPeriodic(x, y);
            LD scale = 0.0L;
            for(std::size_t i = 0; i < n; ++i){
                if(std::fabs(y[i]) > scale) scale = std::fabs(y[i]);
            }
            for(std::size_t i = 0; i < n; ++i){
                const LD e = std::fabs(s.Eval(x[i]) - y[i]) / scale;
                if(e > worst_node) worst_node = e;
            }
            const LD gi = interior_c1_gap(s);
            const LD gw = wrap_c1_gap(s);
            if(gi > worst_in)   worst_in   = gi;
            if(gw > worst_wrap) worst_wrap = gw;
        }
        std::printf("      U8 n = 4, 5: node %.6Lg  interior %.6Lg  wrap %.6Lg\n",
                    worst_node, worst_in, worst_wrap);
        check(worst_node <= 1.0e-18L && worst_in <= 1.0e-16L && worst_wrap <= 1.0e-16L,
              "U8e periodic BC holds at the lower bound n = 4 and n = 5");
    }
}

// =====================================================================
// U9: 区間索引
// =====================================================================
/*!
 * \brief 等間隔格子の O(1) 索引が二分探索と同じ区間を返すことを見る。
 *
 * 検査側で二分探索と3次多項式を組み立て、Eval と全ビット比較する。両者の算術は
 * 逐語で同一なので、値が1ビットでも違えば返った区間が違う。節点そのものは、
 * 隣の区間の多項式で評価しても同じ値になるため検出力を持たない。区間の内点と
 * 節点の nextafter 近傍を取る。
 */
static LD eval_ref(const ThCubicSpline &s, LD x)
{
    std::size_t lo = 0;
    std::size_t hi = s.Size() - 1;
    while(hi - lo > 1){
        const std::size_t mid = (lo + hi) / 2;
        if(s.NodeX(mid) <= x) lo = mid;
        else                  hi = mid;
    }
    const LD h = s.NodeX(lo+1) - s.NodeX(lo);
    const LD A = (s.NodeX(lo+1) - x) / h;
    const LD B = 1.0L - A;
    return A*s.NodeY(lo) + B*s.NodeY(lo+1)
         + ((A*A*A - A)*s.SecondDeriv(lo) + (B*B*B - B)*s.SecondDeriv(lo+1)) * (h*h) / 6.0L;
}

/*!
 * \brief 等間隔からの傾きが判定の境界の f 倍にある格子。
 *
 * h_i = hbar + f s (i - (n-2)/2)、s = hbar/(n(n-1)) とすると
 * (n-1) max|h_i - hbar| は hbar/2 の f(n-2)/n 倍になる。
 *
 * f = 1 なら判定を通る。節点位置は等間隔位置から最大 hbar/8 程度ずれるので、
 * 候補の索引が1つずれる点が現れ、補正の経路を踏む。
 * f = 3 なら判定を通らない。判定の許容が緩みすぎていないことを固定する。
 */
static std::vector<LD> ramp_grid(LD x0, LD x1, std::size_t n, LD f)
{
    const LD hbar = (x1 - x0) / static_cast<LD>(n - 1);
    const LD s = f * hbar / (static_cast<LD>(n) * static_cast<LD>(n - 1));
    std::vector<LD> x(n);
    x[0] = x0;
    for(std::size_t i = 0; i + 1 < n; ++i){
        const LD hi = hbar + s * (static_cast<LD>(i) - static_cast<LD>(n - 2) / 2.0L);
        x[i+1] = x[i] + hi;
    }
    return x;
}
// [ORIG] static std::vector<LD> ramp_grid(LD x0, LD x1, std::size_t n)  (f を持たない形)
// [ORIG] const LD s = hbar / (static_cast<LD>(n) * static_cast<LD>(n - 1));

/*!
 * \brief 差が long double の表現範囲を超える格子。要素はすべて有限である。
 *
 * hbar = (x_{n-1} - x_0)/(n-1) が inf になり、S2b では等間隔と誤判定されて
 * 候補が NaN になった。
 */
static std::vector<LD> huge_grid(std::size_t n)
{
    std::vector<LD> x(n);
    const LD half = 1.0e4932L; // 有限最大 1.1897e4932 の内側
    for(std::size_t i = 0; i < n; ++i){
        // s in [-1, 1]。half を掛けるだけなので要素は有限のままである。
        const LD s = 2.0L * static_cast<LD>(i) / static_cast<LD>(n - 1) - 1.0L;
        x[i] = half * s;
    }
    return x;
}

/*!
 * \brief 間隔が非正規化数の格子。要素も差もすべて有限である。
 *
 * hbar は有限だが 1/hbar が inf になり、S2b では等間隔と判定されて
 * IsUniformGrid が true、UniformStep が0という矛盾した状態になった。
 */
static std::vector<LD> denorm_grid(std::size_t n)
{
    const LD unit = std::numeric_limits<LD>::denorm_min();
    std::vector<LD> x(n);
    for(std::size_t i = 0; i < n; ++i) x[i] = static_cast<LD>(i) * unit;
    return x;
}

//! kind = 0 等間隔、1 非等間隔 ($t^2$)、2 傾きが判定の境界の内側にある格子、
//! 3 差が表現範囲を超える格子、4 間隔が非正規化数の格子、5 境界の3倍にある格子。
static std::vector<LD> make_grid(int kind, LD x0, LD x1, std::size_t n)
{
    if(kind == 0) return uniform_grid(x0, x1, n);
    if(kind == 1) return squeezed_grid(x0, x1, n);
    if(kind == 3) return huge_grid(n);
    if(kind == 4) return denorm_grid(n);
    if(kind == 5) return ramp_grid(x0, x1, n, 3.0L);
    return ramp_grid(x0, x1, n, 1.0L);
}

static void testU9()
{
    struct Case { const char *name; int kind; std::size_t n; bool want_uniform; };
    const Case cs[13] = {
        { "uniform n=5",    0,   5, true  },
        { "uniform n=33",   0,  33, true  },
        { "uniform n=257",  0, 257, true  },
        { "squeezed n=33",  1,  33, false },
        { "squeezed n=257", 1, 257, false },
        { "ramp n=33",      2,  33, true  },
        { "ramp n=257",     2, 257, true  },
        // hbar と 1/hbar のオーバーフロー。要素はすべて有限なので _build を通る。
        { "huge range n=5", 3,   5, false },
        { "huge range n=9", 3,   9, false },
        { "denormal n=5",   4,   5, false },
        { "denormal n=9",   4,   9, false },
        // 判定の許容の外側。緩みすぎていないことを固定する。
        { "ramp x3 n=33",   5,  33, false },
        { "ramp x3 n=257",  5, 257, false },
    };
    // [ORIG]     const Case cs[7] = { (上7件のみ) };
    bool ok_flag = true;
    bool ok_same = true;
    long long compared = 0;
    long long mismatched = 0;
    for(int q = 0; q < 13; ++q){
        const std::size_t n = cs[q].n;
        const std::vector<LD> x = make_grid(cs[q].kind, 0.2L, 3.0L, n);
        // 極端な格子では fref(x) が表現範囲を外れるので、節点値は添字から作る。
        // 索引の検査に被補間関数の形は効かない。
        std::vector<LD> y(n);
        if(cs[q].kind >= 3){
            for(std::size_t i = 0; i < n; ++i) y[i] = 1.0L + 0.25L*static_cast<LD>(i);
        }else{
            y = apply(fref, x);
        }
        ThCubicSpline s;
        s.BuildNatural(x, y);
        if(s.IsUniformGrid() != cs[q].want_uniform){
            std::printf("      U9 %s : IsUniformGrid = %d, expected %d\n",
                        cs[q].name, static_cast<int>(s.IsUniformGrid()),
                        static_cast<int>(cs[q].want_uniform));
            ok_flag = false;
        }
        /*
         * 仮定する刻みが hbar から外れると、補正が正しい区間まで walk するので
         * 結果は変わらないが歩数が O(n) に伸びる。値では検出できないので、
         * 刻みそのものを見る。
         */
        const LD hbar = (s.NodeX(n-1) - s.NodeX(0)) / static_cast<LD>(n - 1);
        const LD step = s.UniformStep();
        const bool step_ok = cs[q].want_uniform
                           ? (std::fabs(step / hbar - 1.0L) <= 8.0L * LDEPS)
                           : (step == 0.0L);
        if(!step_ok){
            std::printf("      U9 %s : UniformStep = %.6Lg, hbar = %.6Lg\n",
                        cs[q].name, step, hbar);
            ok_flag = false;
        }
        for(std::size_t j = 0; j + 1 < n; ++j){
            const LD xa = s.NodeX(j);
            const LD xb = s.NodeX(j+1);
            LD probe[9];
            int np = 0;
            for(int k = 0; k <= 6; ++k){
                probe[np++] = xa + (xb - xa) * (static_cast<LD>(k) / 6.0L);
            }
            probe[np++] = std::nextafterl(xa, xb);
            probe[np++] = std::nextafterl(xb, xa);
            for(int p = 0; p < np; ++p){
                const LD xp = probe[p];
                if(!(xp >= s.NodeX(0) && xp <= s.NodeX(n-1))) continue;
                ++compared;
                if(!same_bits(s.Eval(xp), eval_ref(s, xp))){
                    ++mismatched;
                    ok_same = false;
                }
                // [ORIG]                 if(s.Eval(xp) != eval_ref(s, xp)){
            }
        }
    }
    std::printf("      U9 compared %lld points, mismatched %lld\n", compared, mismatched);
    check(ok_flag, "U9a uniform grid detection agrees with the grid construction");
    check(ok_same, "U9b O(1) interval index returns the same interval as the bisection");
}

// =====================================================================
// U10: 1階微分の評価
// =====================================================================
/*!
 * \brief EvalDeriv が S' を返すことを見る。
 *
 * 参照は2系統である。節点では検査側が公開された m_i から組み立てた片側極限
 * (deriv_at_left / deriv_at_right) と全ビット比較する。区間の内点では閉形式の
 * f' と比較し、3次多項式の厳密再現と収束次数3を見る。
 *
 * 節点だけでは検出力が足りない。A = 1、B = 0 では 3A^2-1 = 2、3B^2-1 = -1 と
 * 係数が定数に潰れるため、A と B の入れ替えや 3A^2 の 3 の取り違えが節点では
 * 同じ値を返しうる。内点を含む U10b と U10c がその範囲を押さえる。
 */
static void testU10()
{
    /*
     * U10a 節点での片側極限。
     * EvalDeriv(x_i) は _find_interval の規約により区間 i を使う (i <= n-2)。
     * A = 1、B = 0 なので deriv_at_left(s, i) と同じ式に潰れる。x_{n-1} は区間
     * n-2 の A = 0、B = 1 であり deriv_at_right(s, n-2) と同じである。
     * 両者は演算の順序まで同値なので全ビット比較でよい。
     */
    {
        const std::size_t n = 21;
        long long compared = 0;
        long long mismatched = 0;
        for(int g = 0; g < 2; ++g){
            for(int bc = 0; bc < 4; ++bc){
                const std::vector<LD> x = (g == 0) ? uniform_grid(0.2L, 3.0L, n)
                                                   : squeezed_grid(0.2L, 3.0L, n);
                std::vector<LD> y = apply(fref, x);
                ThCubicSpline s;
                if(bc == 0)      s.BuildNatural(x, y);
                else if(bc == 1) s.BuildClamped(x, y, fpref(x.front()), fpref(x.back()));
                else if(bc == 2) s.BuildNotAKnot(x, y);
                else           { y[n-1] = y[0]; s.BuildPeriodic(x, y); }

                for(std::size_t i = 0; i + 1 < n; ++i){
                    ++compared;
                    if(!same_bits(s.EvalDeriv(s.NodeX(i)), deriv_at_left(s, i))) ++mismatched;
                }
                ++compared;
                if(!same_bits(s.EvalDeriv(s.NodeX(n-1)), deriv_at_right(s, n-2))) ++mismatched;
            }
        }
        std::printf("      U10 nodes compared %lld, mismatched %lld\n", compared, mismatched);
        check(mismatched == 0,
              "U10a EvalDeriv at the nodes matches the one-sided limit bitwise");
    }

    /*
     * U10b 3次多項式の導関数の再現。
     * 固定境界条件に真の f' を与えた場合と not-a-knot は S == f を厳密に満たすので
     * S' == f' も成り立つ。区間の内点を含めて測る。
     */
    {
        const std::size_t n = 21;
        LD worst = 0.0L;
        for(int g = 0; g < 2; ++g){
            for(int bc = 0; bc < 2; ++bc){
                const std::vector<LD> x = (g == 0) ? uniform_grid(0.2L, 3.0L, n)
                                                   : squeezed_grid(0.2L, 3.0L, n);
                const std::vector<LD> y = apply(fcub, x);
                ThCubicSpline s;
                if(bc == 0) s.BuildClamped(x, y, fpcub(x.front()), fpcub(x.back()));
                else        s.BuildNotAKnot(x, y);
                LD scale = 0.0L;
                for(std::size_t i = 0; i < n; ++i){
                    if(std::fabs(fpcub(x[i])) > scale) scale = std::fabs(fpcub(x[i]));
                }
                const LD e = max_deriv_err(s, fpcub, 0, s.Size()-1, 5) / scale;
                if(e > worst) worst = e;
            }
        }
        std::printf("      U10 max |S'-f'|/max|f'| for cubic f = %.6Lg\n", worst);
        // 実測 2.06e-18 に対して約5倍に置く。U4 と U7a の 1e-16 は S 自身の再現に
        // 対するもので、S' は h/6 の係数を通すぶん誤差が一桁大きい。
        check(worst <= 1.0e-17L, "U10b EvalDeriv reproduces the derivative of a cubic");
    }

    /*
     * U10c 収束次数。
     * 固定境界条件では ||f^(k) - S^(k)||_inf = O(h^(4-k)) であり、k = 1 では3次
     * すなわち節点数を倍にしたときの比が8に近づく。係数を1つでも取り違えると
     * 収束そのものが崩れるので、U10a より検出力が高い。
     */
    {
        const std::size_t nn[5] = { 21, 41, 81, 161, 321 };
        LD ed[5];
        for(int s5 = 0; s5 < 5; ++s5){
            const std::vector<LD> x = uniform_grid(0.2L, 3.0L, nn[s5]);
            const std::vector<LD> y = apply(fref, x);
            ThCubicSpline s;
            s.BuildClamped(x, y, fpref(x.front()), fpref(x.back()));
            ed[s5] = max_deriv_err(s, fpref, 0, s.Size()-1, 8);
        }
        bool ok = true;
        for(int s5 = 0; s5 + 1 < 5; ++s5){
            const LD r = ed[s5] / ed[s5+1];
            std::printf("      U10 n=%3d->%3d  clamped S' err %.4Lg ratio %.3Lf\n",
                        static_cast<int>(nn[s5]), static_cast<int>(nn[s5+1]), ed[s5], r);
            if(!(r >= 7.0L && r <= 9.0L)) ok = false;
        }
        check(ok, "U10c EvalDeriv converges at order 3 with clamped BC");
    }

    /*
     * U10d 退化格子。
     * n = 2 の自然境界条件では m_0 = m_1 = 0 なので S は1次関数であり、S' は区間内
     * で定数 (y_1-y_0)/h になる。m の項は厳密に0を掛けるので全ビット一致を要求
     * できる。傾きが0にならない値を選び、符号付き0の混入を避ける。
     */
    {
        std::vector<LD> x(2), y(2);
        x[0] = 0.3L;  x[1] = 1.7L;
        y[0] = -0.75L; y[1] = 2.5L;
        ThCubicSpline s;
        s.BuildNatural(x, y);
        const LD slope = (y[1] - y[0]) / (x[1] - x[0]);
        bool ok = (s.SecondDeriv(0) == 0.0L) && (s.SecondDeriv(1) == 0.0L);
        for(int k = 0; k <= 8; ++k){
            const LD t  = static_cast<LD>(k) / 8.0L;
            const LD xp = x[0] + (x[1] - x[0]) * t;
            if(!same_bits(s.EvalDeriv(xp), slope)) ok = false;
        }
        std::printf("      U10 n = 2 natural slope = %.6Lg\n", slope);
        check(ok, "U10d EvalDeriv is the exact slope on a 2-node natural spline");
    }
}

// =====================================================================
int main()
{
    testU1();
    testU2();
    testU3();
    testU4();
    testU5();
    testU6();
    testU7();
    testU8();
    testU9();
    testU10();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
