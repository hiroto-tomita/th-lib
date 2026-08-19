/*!
 * \file test_ThAtomicPotential.cpp
 * \brief ThAtomicPotential の受け入れ検査。ctest から実行する。
 *
 * 検査関数は8本である。check() の呼び出しはこれより多い。
 *
 *   W1 純クーロンでスプライン経路が厳密になること
 *   W2 遮蔽クーロンでの収束次数
 *   W3 線形補間との比較
 *   W4 端点条件3種の比較
 *   W5 領域外の規約
 *   W6 例外契約
 *   W7 マフィンティン境界の往復
 *   W8 既定経路 (InitCoulomb + kLinearR) の不変
 *
 * 試験関数の選定が要点である。純クーロン V = -Z/r では P = r V = -Z が定数になり、
 * 3次スプラインが厳密に再現してしまう。収束次数の測定にならないので、W2 以降は
 * 遮蔽クーロン (湯川型) を使う。
 *
 *     V(r) = -Z exp(-lambda r) / r
 *     P(x) = r V = -Z exp(-lambda r),  r = exp(x)
 *
 * P は x の滑らかな関数で、閉形式の V' と dP/dx を持つ。
 *
 *     V'(r)    = Z exp(-lambda r) (1 + lambda r) / r^2
 *     dP/dx    = Z lambda r exp(-lambda r)
 *
 * tm_lib には依存しない。ThAtomicPotential.h と ThCubicSpline.h と std のみを使う。
 *
 * 終了コードは失敗0で0、それ以外で1である。
 */

#include "ThAtomicPotential.h"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

typedef long double LD;

static int g_fail = 0;
static void check(bool ok, const char *tag)
{
    std::printf("%s %s\n", ok ? "[ OK ]" : "[FAIL]", tag);
    if(!ok) ++g_fail;
}

//! long double 2値のビット比較。先頭10バイトを見る (x87 拡張倍精度)。
static bool same_bits(LD a, LD b) { return std::memcmp(&a, &b, 10) == 0; }

// =====================================================================
// 参照
// =====================================================================
static const LD kZ      = 29.0L;   // Cu
static const LD kLambda = 1.0L;    // 遮蔽長の逆数 [1/Bohr]

//! 純クーロン V(r) = -Z/r [Hartree]
static LD v_coulomb(LD r_bohr) { return -kZ / r_bohr; }

//! 遮蔽クーロン V(r) = -Z exp(-lambda r)/r [Hartree]
static LD v_yukawa(LD r_bohr)
{
    return -kZ * std::exp(-kLambda * r_bohr) / r_bohr;
}

/*!
 * \brief ln r 等間隔の格子を作る。
 *
 * \param n     点数
 * \param f     V(r) を返す関数
 * \param r_min 内端 [Bohr]
 * \param r_max 外端 [Bohr]。マフィンティン境界に取る
 */
static void make_grid(std::size_t n, LD (*f)(LD),
                      std::vector<LD> &out_x, std::vector<LD> &out_v,
                      LD r_min = 1.0e-4L, LD r_max = 2.0L)
{
    out_x.assign(n, 0.0L);
    out_v.assign(n, 0.0L);
    const LD x0 = std::log(r_min);
    const LD x1 = std::log(r_max);
    const LD h  = (x1 - x0) / static_cast<LD>(n - 1);
    for(std::size_t i = 0; i < n; ++i){
        const LD x = x0 + h * static_cast<LD>(i);
        out_x[i] = x;
        out_v[i] = f(std::exp(x));
    }
}

/*!
 * \brief 格子に依存しない固定の標本点で測った最大相対誤差。
 *
 * 区間の中点で測ると n ごとに標本点が動くので、誤差汎関数が h の滑らかな関数に
 * ならず、収束次数の比が振れる。標本を n から独立に取ると単調に収束する。
 * 節点は補間で厳密なので、標本は区間の内部に落ちるよう半整数位置に取る。
 */
static const std::size_t kSample = 1024;

static LD max_rel_error(const ThAtomicPotential &pot, LD (*f)(LD),
                        LD r_min = 1.0e-4L, LD r_max = 2.0L)
{
    const LD x0 = std::log(r_min);
    const LD x1 = std::log(r_max);
    LD worst = 0.0L;
    for(std::size_t s = 0; s < kSample; ++s){
        const LD t   = (static_cast<LD>(s) + 0.5L) / static_cast<LD>(kSample);
        const LD xm  = x0 + (x1 - x0) * t;
        const LD got = pot.GetVFromLnR_hartree(xm);
        const LD ref = f(std::exp(xm));
        const LD rel = std::fabs(got - ref) / std::fabs(ref);
        if(!(rel <= worst)) worst = rel;
    }
    return worst;
}

//! 標本を端の2区間ずつに限った版。端点条件の比較に使う。
static LD edge_rel_error(const ThAtomicPotential &pot, LD (*f)(LD),
                         const std::vector<LD> &x)
{
    const std::size_t n = x.size();
    LD worst = 0.0L;
    for(std::size_t k = 0; k < 4; ++k){
        const std::size_t i = (k < 2) ? k : (n - 3 + (k - 2));
        if(i + 1 >= n) continue;
        for(int q = 1; q <= 7; ++q){
            const LD t   = static_cast<LD>(q) / 8.0L;
            const LD xm  = x[i] + (x[i+1] - x[i]) * t;
            const LD ref = f(std::exp(xm));
            const LD rel = std::fabs(pot.GetVFromLnR_hartree(xm) - ref) / std::fabs(ref);
            if(!(rel <= worst)) worst = rel;
        }
    }
    return worst;
}

// =====================================================================
// W1: 純クーロンでスプライン経路が厳密になること
// =====================================================================
/*!
 * \brief P = r V = -Z が定数なので、3次スプラインが厳密に再現する。
 *
 * これは方式そのものの妥当性の確認である。同時に、収束次数の測定に純クーロンを
 * 使ってはならない理由でもある。
 */
static void testW1()
{
    const std::size_t nn[3] = { 8, 33, 129 };
    LD worst_all = 0.0L;
    for(int q = 0; q < 3; ++q){
        std::vector<LD> x, v;
        make_grid(nn[q], v_coulomb, x, v);
        ThAtomicPotential pot;
        pot.InitFromLnRGrid(x, v, x.back(), 29);
        const LD w = max_rel_error(pot, v_coulomb);
        std::printf("      W1 n=%4d  max rel err = %.6Lg\n", (int)nn[q], w);
        if(!(w <= worst_all)) worst_all = w;
    }
    check(worst_all <= 1.0e-18L, "W1a a pure Coulomb table is reproduced exactly");

    // P が定数であることも直接見る。
    {
        std::vector<LD> x, v;
        make_grid(33, v_coulomb, x, v);
        ThAtomicPotential pot;
        pot.InitFromLnRGrid(x, v, x.back(), 29);
        LD worst = 0.0L;
        for(std::size_t i = 0; i + 1 < x.size(); ++i){
            const LD xm = 0.5L * (x[i] + x[i+1]);
            const LD P  = pot.SplineP().Eval(xm);
            const LD rel = std::fabs(P + kZ) / kZ;
            if(!(rel <= worst)) worst = rel;
        }
        std::printf("      W1 max |P + Z| / Z = %.6Lg\n", worst);
        check(worst <= 1.0e-18L, "W1b P = rV is the constant -Z between the nodes");
    }
}

// =====================================================================
// W2: 遮蔽クーロンでの収束次数
// =====================================================================
/*!
 * \brief n を2倍したときの最大相対誤差の比が16 (4次) へ下から漸近すること。
 *
 * P(x) は滑らかなので not-a-knot の誤差は O(h^4) である。V = P/r の r は厳密なので、
 * V の相対誤差は P の相対誤差に等しい。
 */
static void testW2()
{
    const std::size_t nn[6] = { 33, 65, 129, 257, 513, 1025 };
    LD err[6], h[6];
    const LD span = std::log(2.0L) - std::log(1.0e-4L);
    for(int q = 0; q < 6; ++q){
        std::vector<LD> x, v;
        make_grid(nn[q], v_yukawa, x, v);
        ThAtomicPotential pot;
        pot.InitFromLnRGrid(x, v, x.back(), 29);
        err[q] = max_rel_error(pot, v_yukawa);
        h[q]   = span / static_cast<LD>(nn[q] - 1);
    }
    for(int q = 0; q < 6; ++q){
        std::printf("      W2 n=%5d  h = %.6Lg  err = %.6Lg", (int)nn[q], h[q], err[q]);
        if(q > 0) std::printf("   ratio = %.4Lf", err[q-1] / err[q]);
        std::printf("\n");
    }
    /*
     * 次数は最小二乗の傾きで決める。最大値ノルムは最大を取る位置が解像度ごとに
     * 動くので、隣り合う比が 16 の上下に振れる。傾きなら4点をまとめて使うので
     * その揺れが均される。判定は次数そのものに置き、比の帯域を広げない。
     */
    const int m = 4;                      // 漸近域の4点 (n = 129 から 1025)
    LD sx = 0, sy = 0, sxx = 0, sxy = 0;
    for(int q = 6 - m; q < 6; ++q){
        const LD lx = std::log(h[q]);
        const LD ly = std::log(err[q]);
        sx += lx; sy += ly; sxx += lx*lx; sxy += lx*ly;
    }
    const LD mm    = static_cast<LD>(m);
    const LD order = (mm*sxy - sx*sy) / (mm*sxx - sx*sx);
    std::printf("      W2 fitted order over the last %d resolutions = %.4Lf\n", m, order);
    check(order >= 3.7L && order <= 4.2L,
          "W2a the screened Coulomb converges at order 4");
}

// =====================================================================
// W3: 線形補間との比較
// =====================================================================
/*!
 * \brief 同じ数表に対する2方式の誤差を測る。
 *
 * InitFromLnRGrid は r_bohr_ と V_hartree_ にも同じ点を入れるので、mode_ を
 * 差し替えるだけで同一データに対する線形補間になる。格子は ln r 等間隔なので、
 * 線形補間から見ると原点近傍が密で外側が粗い格子である。
 *
 * あわせて InitCoulomb の既定の格子 (r 等間隔) での線形補間の誤差も測る。
 * ヘッダのdocが挙げている第1区間の中点の値を実測で確かめる。
 */
static void testW3()
{
    std::vector<LD> x, v;
    make_grid(129, v_yukawa, x, v);

    ThAtomicPotential pot;
    pot.InitFromLnRGrid(x, v, x.back(), 29);
    const LD e_spline = max_rel_error(pot, v_yukawa);

    // 同じ点を線形補間で評価する。
    ThAtomicPotential lin = pot;
    lin.mode_ = ThAtomicPotential::kLinearR;
    LD e_linear = 0.0L;
    LD e_linear_inner = 0.0L;   // 内側の1割の区間だけ
    const std::size_t inner = x.size() / 10;
    for(std::size_t i = 0; i + 1 < x.size(); ++i){
        const LD rm  = 0.5L * (std::exp(x[i]) + std::exp(x[i+1]));
        const LD got = lin.GetV_hartree(rm);
        const LD ref = v_yukawa(rm);
        const LD rel = std::fabs(got - ref) / std::fabs(ref);
        if(!(rel <= e_linear)) e_linear = rel;
        if(i < inner && !(rel <= e_linear_inner)) e_linear_inner = rel;
    }
    std::printf("      W3 n=129  spline = %.6Lg  linear = %.6Lg  linear(inner 10%%) = %.6Lg\n",
                e_spline, e_linear, e_linear_inner);
    check(e_spline < e_linear, "W3a the spline path beats the linear path on the same table");

    // InitCoulomb の既定の格子。ヘッダのdocが挙げる第1区間の中点。
    {
        ThAtomicPotential cp;
        cp.InitCoulomb(29, 2.0L);            // r0 = 1e-4、N = 2000
        const LD r0 = cp.r_bohr_[0];
        const LD r1 = cp.r_bohr_[1];
        const LD rm = 0.5L * (r0 + r1);
        const LD got = cp.GetV_hartree(rm);
        const LD ref = v_coulomb(rm);
        std::printf("      W3 InitCoulomb r[0] = %.6Lg  r[1] = %.6Lg  mid = %.6Lg\n", r0, r1, rm);
        std::printf("      W3 linear = %.6Lg  true = %.6Lg  ratio = %.4Lf\n",
                    got, ref, got / ref);
        check(got / ref >= 3.0L && got / ref <= 3.5L,
              "W3b the linear path overshoots by ~3.3x in the first interval");
    }
}

// =====================================================================
// W4: 端点条件3種の比較
// =====================================================================
/*!
 * \brief 全域と端近傍の最大相対誤差を出して既定の根拠を残す。
 *
 * dP/dx = P + r^2 V' である。芯で V ~ -Z/r なら内側は 0 へ、境界で V'(a) ~ 0 なら
 * 外側は P(a) へ収束する。InitFromLnRGrid の kClamped はこの2つを端の1階微分として
 * 与える。
 *
 * 試験関数の遮蔽クーロン (lambda = 1、a = 2 Bohr) は外端で平坦になっていない。
 * 真の dP/dx(x_end) = Z lambda a exp(-lambda a) = 7.85 に対し、kClamped が課すのは
 * P(x_end) = -Z exp(-lambda a) = -3.92 である。仮定が破れているので kClamped は
 * ここでは不利になる。仮定に依存しない not-a-knot を既定に採る根拠でもある。
 */
static void testW4()
{
    const ThCubicSpline::EndCondition ends[3] = {
        ThCubicSpline::kNatural, ThCubicSpline::kClamped, ThCubicSpline::kNotAKnot };
    const char *names[3] = { "natural", "clamped", "not-a-knot" };

    std::vector<LD> x, v;
    make_grid(65, v_yukawa, x, v);

    const LD a_bohr   = std::exp(x.back());
    const LD dPdx_true = kZ * kLambda * a_bohr * std::exp(-kLambda * a_bohr);
    const LD dPdx_imposed = a_bohr * v_yukawa(a_bohr);
    std::printf("      W4 outer dP/dx: true = %.6Lg   imposed by clamped = %.6Lg\n",
                dPdx_true, dPdx_imposed);

    LD all[3], edge[3];
    for(int q = 0; q < 3; ++q){
        ThAtomicPotential pot;
        pot.InitFromLnRGrid(x, v, x.back(), 29, ends[q]);
        all[q]  = max_rel_error(pot, v_yukawa);
        edge[q] = edge_rel_error(pot, v_yukawa, x);
        std::printf("      W4 %-12s all = %.6Lg   edge = %.6Lg\n", names[q], all[q], edge[q]);
    }
    // 既定は not-a-knot である。他の2種を全域でも端でも下回ることを固定する。
    check(all[2] < all[0] && all[2] < all[1],
          "W4a not-a-knot has the smallest error over the whole domain");
    check(edge[2] < edge[0] && edge[2] < edge[1],
          "W4b not-a-knot has the smallest error at the ends as well");
    // kClamped が不利なのは仮定が破れているためである、という帰属を固定する。
    check(std::fabs(dPdx_imposed - dPdx_true) > 0.5L * std::fabs(dPdx_true),
          "W4c the clamped assumption V'(a) ~ 0 does not hold for this test function");
}

// =====================================================================
// W5: 領域外の規約
// =====================================================================
static void testW5()
{
    std::vector<LD> x, v;
    make_grid(33, v_yukawa, x, v);
    ThAtomicPotential pot;
    pot.InitFromLnRGrid(x, v, x.back(), 29);

    const LD inner = pot.GetVFromLnR_hartree(x.front() - 1.0L);
    const LD outer = pot.GetVFromLnR_hartree(x.back());
    const LD far   = pot.GetVFromLnR_hartree(x.back() + 1.0L);
    std::printf("      W5 spline: inner = %.6Lg (V0 = %.6Lg)  at edge = %.6Lg  beyond = %.6Lg\n",
                inner, v.front(), outer, far);
    check(same_bits(inner, v.front()) && outer == 0.0L && far == 0.0L,
          "W5a the spline path returns V0 inside and 0 outside");

    // r <= 0 も芯の内側として扱う。
    check(same_bits(pot.GetV_hartree(-1.0L), v.front())
       && same_bits(pot.GetV_hartree(0.0L),  v.front()),
          "W5b r <= 0 is treated as the inside of the core");

    // 線形経路の規約は従来のまま。内側も外側も 0 を返す。
    {
        ThAtomicPotential cp;
        cp.InitCoulomb(29, 2.0L);
        const LD below = cp.GetV_hartree(cp.r_bohr_.front() * 0.5L);
        const LD above = cp.GetV_hartree(cp.a_bohr_ * 2.0L);
        std::printf("      W5 linear: below = %.6Lg  above = %.6Lg\n", below, above);
        check(below == 0.0L && above == 0.0L,
              "W5c the linear path still returns 0 on both sides");
    }
}

// =====================================================================
// W6: 例外契約
// =====================================================================
static bool throws_invalid(void (*body)())
{
    try{ body(); }
    catch(const std::invalid_argument &){ return true; }
    catch(...){ return false; }
    return false;
}

static bool throws_with(void (*body)(), const char *needle)
{
    try{ body(); }
    catch(const std::invalid_argument &e){
        return std::string(e.what()).find(needle) != std::string::npos;
    }
    catch(...){ return false; }
    return false;
}

static void body_too_few()
{
    std::vector<LD> x, v;
    make_grid(3, v_yukawa, x, v);
    ThAtomicPotential p;
    p.InitFromLnRGrid(x, v, x.back(), 29);
}
static void body_size_gap()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    v.pop_back();
    ThAtomicPotential p;
    p.InitFromLnRGrid(x, v, x.back(), 29);
}
static void body_not_increasing()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    const LD t = x[3]; x[3] = x[4]; x[4] = t;
    ThAtomicPotential p;
    p.InitFromLnRGrid(x, v, x.back(), 29);
}
static void body_non_finite()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    v[4] = std::numeric_limits<LD>::infinity();
    ThAtomicPotential p;
    p.InitFromLnRGrid(x, v, x.back(), 29);
}
static void body_edge_out()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    ThAtomicPotential p;
    p.InitFromLnRGrid(x, v, x.back() + 1.0L, 29);
}
static void body_periodic()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    ThAtomicPotential p;
    p.InitFromLnRGrid(x, v, x.back(), 29, ThCubicSpline::kPeriodic);
}

static void testW6()
{
    const bool ok = throws_invalid(body_too_few)
                 && throws_invalid(body_size_gap)
                 && throws_invalid(body_not_increasing)
                 && throws_invalid(body_non_finite)
                 && throws_invalid(body_edge_out)
                 && throws_invalid(body_periodic);
    check(ok, "W6a exception contract (6 violations)");

    // 型だけでは、どの検査が発火したかを区別できない。
    check(throws_with(body_too_few,        "at least 4 points")
       && throws_with(body_size_gap,       "different sizes")
       && throws_with(body_not_increasing, "not strictly increasing")
       && throws_with(body_non_finite,     "non-finite")
       && throws_with(body_edge_out,       "out of the grid")
       && throws_with(body_periodic,       "unsupported end condition"),
          "W6b the message identifies which check fired");

    /*
     * 送出元が InitFromLnRGrid であること。
     *
     * 節点の狭義単調増加は ThCubicSpline::_build も検査しており、そちらの
     * メッセージも "in_x is not strictly increasing" を含む。したがって
     * InitFromLnRGrid 側の検査を外しても型もメッセージの一部も変わらない。
     * 違うのは帰属である。呼び出し側が渡したのは in_x ではなく ln_r_bohr なので、
     * 自分が呼んだ関数の名前が出ることを契約とする。
     */
    check(throws_with(body_too_few,        "ThAtomicPotential::InitFromLnRGrid")
       && throws_with(body_size_gap,       "ThAtomicPotential::InitFromLnRGrid")
       && throws_with(body_not_increasing, "ThAtomicPotential::InitFromLnRGrid")
       && throws_with(body_non_finite,     "ThAtomicPotential::InitFromLnRGrid")
       && throws_with(body_edge_out,       "ThAtomicPotential::InitFromLnRGrid")
       && throws_with(body_periodic,       "ThAtomicPotential::InitFromLnRGrid"),
          "W6d the message names InitFromLnRGrid, not the spline it delegates to");

    // 既存の InitCoulomb の契約も変わっていないこと。
    {
        bool all = true;
        try{ ThAtomicPotential p; p.InitCoulomb(29, 2.0L, 1.0e-4L, 1); all = false; }
        catch(const std::invalid_argument &){ }
        try{ ThAtomicPotential p; p.InitCoulomb(29, 2.0L, -1.0L); all = false; }
        catch(const std::invalid_argument &){ }
        try{ ThAtomicPotential p; p.InitCoulomb(29, 1.0e-5L); all = false; }
        catch(const std::invalid_argument &){ }
        check(all, "W6c InitCoulomb keeps its own three checks");
    }
}

// =====================================================================
// W7: マフィンティン境界の往復
// =====================================================================
static void testW7()
{
    std::vector<LD> x, v;
    make_grid(33, v_yukawa, x, v);

    // ln a を格子の途中に置く。最終点である必要はない。
    const LD ln_a = x[20];
    ThAtomicPotential pot;
    pot.InitFromLnRGrid(x, v, ln_a, 29);
    std::printf("      W7 ln_a = %.17Lg  a = %.17Lg  exp(ln_a) = %.17Lg\n",
                pot.ln_a_bohr_, pot.a_bohr_, std::exp(ln_a));
    check(same_bits(pot.ln_a_bohr_, ln_a) && same_bits(pot.a_bohr_, std::exp(ln_a)),
          "W7a InitFromLnRGrid keeps ln_a and derives a = exp(ln_a)");
    check(pot.mode_ == ThAtomicPotential::kSplineLnRV
       && pot.Z_ == 29
       && pot.ln_r_bohr_.size() == x.size()
       && pot.r_bohr_.size() == x.size(),
          "W7b the members are filled consistently");

    // InitCoulomb 経路でも両方が埋まること。
    {
        ThAtomicPotential cp;
        cp.InitCoulomb(29, 2.0L);
        std::printf("      W7 InitCoulomb a = %.17Lg  ln_a = %.17Lg  log(a) = %.17Lg\n",
                    cp.a_bohr_, cp.ln_a_bohr_, std::log(2.0L));
        check(same_bits(cp.a_bohr_, 2.0L)
           && same_bits(cp.ln_a_bohr_, std::log(2.0L))
           && cp.mode_ == ThAtomicPotential::kLinearR
           && cp.ln_r_bohr_.empty(),
              "W7c InitCoulomb fills ln_a_bohr_ and stays on the linear path");
    }
}

// =====================================================================
// W8: 既定経路の不変
// =====================================================================
/*!
 * \brief InitCoulomb + kLinearR が S3a 以前と同じ数を出すこと。
 *
 * 独立に組んだ二分探索と線形内挿と全ビットで突き合わせる。GetV_hartree の
 * kLinearR 側は S3a で識別子しか変えていないので、一致するはずである。
 * リビジョン間の比較は本検査の外で git archive を使って行う。
 */
static LD ref_linear(const std::vector<LD> &r, const std::vector<LD> &V,
                     LD a_bohr, LD x)
{
    if(r.empty()) return 0.0L;
    if(x < r.front() || x > a_bohr) return 0.0L;
    int lo = 0, hi = static_cast<int>(r.size()) - 1;
    while(hi - lo > 1){
        int mid = (lo + hi) / 2;
        if(r[mid] <= x) lo = mid;
        else            hi = mid;
    }
    const LD dr = r[hi] - r[lo];
    if(dr <= 0.0L) return V[lo];
    const LD t = (x - r[lo]) / dr;
    return V[lo]*(1.0L-t) + V[hi]*t;
}

static void testW8()
{
    const int Zs[3] = { 1, 29, 79 };
    const LD  as[3] = { 1.0L, 2.0L, 3.5L };
    long long compared = 0, mismatched = 0;
    for(int iz = 0; iz < 3; ++iz){
        for(int ia = 0; ia < 3; ++ia){
            ThAtomicPotential p;
            p.InitCoulomb(Zs[iz], as[ia]);
            // 節点、区間の中点、境界の外、内端の下
            for(std::size_t i = 0; i < p.r_bohr_.size(); ++i){
                const LD r = p.r_bohr_[i];
                compared += 1;
                if(!same_bits(p.GetV_hartree(r),
                              ref_linear(p.r_bohr_, p.V_hartree_, p.a_bohr_, r))) ++mismatched;
                if(i + 1 < p.r_bohr_.size()){
                    const LD rm = 0.5L * (r + p.r_bohr_[i+1]);
                    compared += 1;
                    if(!same_bits(p.GetV_hartree(rm),
                                  ref_linear(p.r_bohr_, p.V_hartree_, p.a_bohr_, rm))) ++mismatched;
                }
            }
            const LD outs[4] = { 0.0L, p.r_bohr_.front()*0.5L,
                                 p.a_bohr_*1.0000001L, p.a_bohr_*10.0L };
            for(int k = 0; k < 4; ++k){
                compared += 1;
                if(!same_bits(p.GetV_hartree(outs[k]),
                              ref_linear(p.r_bohr_, p.V_hartree_, p.a_bohr_, outs[k]))) ++mismatched;
            }
        }
    }
    std::printf("      W8 compared %lld values, mismatched %lld\n", compared, mismatched);
    check(mismatched == 0, "W8a the linear path matches an independent implementation bit for bit");
}

// =====================================================================
int main()
{
    testW1();
    testW2();
    testW3();
    testW4();
    testW5();
    testW6();
    testW7();
    testW8();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
