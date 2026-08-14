/*!
 * \file test_ThCubicSpline.cpp
 * \brief ThCubicSpline の受け入れ検査。ctest から実行する。
 *
 * 検査は6項目である。
 *
 *   U1 節点の再現
 *   U2 1階微分の連続 (三重対角系の残差)
 *   U3 自然境界条件と1次関数の厳密再現
 *   U4 固定境界条件と3次多項式の厳密再現
 *   U5 例外契約
 *   U6 収束次数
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
        s.Build(x, y);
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
            if(bc == 0) s.Build(x, y);
            else        s.BuildClamped(x, y, fpref(x.front()), fpref(x.back()));

            LD scale = 0.0L;
            for(std::size_t j = 0; j + 1 < x.size(); ++j){
                const LD dl = std::fabs(deriv_at_left(s, j));
                const LD dr = std::fabs(deriv_at_right(s, j));
                if(dl > scale) scale = dl;
                if(dr > scale) scale = dr;
            }
            for(std::size_t i = 1; i + 1 < x.size(); ++i){
                const LD gap = std::fabs(deriv_at_right(s, i-1) - deriv_at_left(s, i));
                if(gap / scale > worst) worst = gap / scale;
            }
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
    s.Build(x, apply(fref, x));
    const bool ends_zero = (s.SecondDeriv(0) == 0.0L)
                        && (s.SecondDeriv(s.Size()-1) == 0.0L);
    check(ends_zero, "U3a natural end curvature is exactly zero");

    // 1次関数。自然境界条件が厳密に再現できるのは1次以下である。
    LD worst = 0.0L;
    for(int g = 0; g < 2; ++g){
        const std::vector<LD> xl = (g == 0) ? uniform_grid(0.2L, 3.0L, 25)
                                            : squeezed_grid(0.2L, 3.0L, 25);
        ThCubicSpline sl;
        sl.Build(xl, apply(flin, xl));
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

static void body_short()    { ThCubicSpline s; std::vector<LD> x(1, 1.0L), y(1, 2.0L); s.Build(x, y); }
static void body_mismatch() { ThCubicSpline s; std::vector<LD> x(4, 0.0L), y(3, 0.0L);
                              for(std::size_t i = 0; i < 4; ++i) x[i] = static_cast<LD>(i);
                              s.Build(x, y); }
static void body_unsorted() { ThCubicSpline s; std::vector<LD> x(4), y(4, 1.0L);
                              x[0] = 0.0L; x[1] = 2.0L; x[2] = 1.0L; x[3] = 3.0L;
                              s.Build(x, y); }
static void body_not_built(){ ThCubicSpline s; s.Eval(0.5L); }
static void body_below()    { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
                              s.Build(x, apply(fref, x)); s.Eval(0.1L); }
static void body_above()    { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
                              s.Build(x, apply(fref, x)); s.Eval(3.1L); }
static void body_nan()      { ThCubicSpline s; const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
                              s.Build(x, apply(fref, x));
                              s.Eval(std::numeric_limits<LD>::quiet_NaN()); }

static void testU5()
{
    const bool ok = throws_invalid(body_short)
                 && throws_invalid(body_mismatch)
                 && throws_invalid(body_unsorted)
                 && throws_invalid(body_not_built)
                 && throws_invalid(body_below)
                 && throws_invalid(body_above)
                 && throws_invalid(body_nan);
    check(ok, "U5 exception contract (7 violations)");

    ThCubicSpline s;
    const std::vector<LD> x = uniform_grid(0.2L, 3.0L, 9);
    check(!s.IsReady() && !s.IsInRange(1.0L), "U5b InRange is false before Build");
    s.Build(x, apply(fref, x));
    check(s.IsReady() && s.IsInRange(0.2L) && s.IsInRange(3.0L) && !s.IsInRange(3.1L),
          "U5c InRange after Build");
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
        sn.Build(x, y);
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
int main()
{
    testU1();
    testU2();
    testU3();
    testU4();
    testU5();
    testU6();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
