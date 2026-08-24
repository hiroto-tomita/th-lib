/*!
 * \file test_ThAtomicPotential.cpp
 * \brief ThAtomicPotential の受け入れ検査。ctest から実行する。
 *
 * 検査関数は9本である。check() の呼び出しはこれより多い。
 * [ORIG] * 検査関数は8本である。check() の呼び出しはこれより多い。
 *
 *   W1 純クーロンでスプライン経路が厳密になること
 *   W2 遮蔽クーロンでの収束次数
 *   W3 S3a-2 で本体から消した r 等間隔の線形補間との比較
 *   W4 端点条件3種の比較
 *   W5 領域外の規約
 *   W6 例外契約
 *   W7 マフィンティン境界の往復と不変条件 a = exp(ln a)
 *   W8 InitCoulomb が対数座標の等間隔グリッドで -Z/r を厳密に再現すること
 *   W9 マフィンティン境界での評価 (S3a の major の回帰)
 * [ORIG]  * 検査関数は8本である。
 * [ORIG]  *   W3 線形補間との比較
 * [ORIG]  *   W7 マフィンティン境界の往復
 * [ORIG]  *   W8 既定経路 (InitCoulomb + kLinearR) の不変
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
        const LD got = pot.GetPotential_hartree(std::exp(xm));
// [ORIG] const LD got = pot.GetVFromLnR_hartree(xm);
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
            const LD rel = std::fabs(pot.GetPotential_hartree(std::exp(xm)) - ref)
                         / std::fabs(ref);
// [ORIG] const LD rel = std::fabs(pot.GetVFromLnR_hartree(xm) - ref) / std::fabs(ref);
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
        pot.InitParamsFromGrid(x, v, x.back(), 29);
// [ORIG] pot.InitFromLnRGrid(x, v, x.back(), 29);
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
        pot.InitParamsFromGrid(x, v, x.back(), 29);
// [ORIG] pot.InitFromLnRGrid(x, v, x.back(), 29);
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
        pot.InitParamsFromGrid(x, v, x.back(), 29);
// [ORIG] pot.InitFromLnRGrid(x, v, x.back(), 29);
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
// W3: S3a-2 で本体から消した r 等間隔の線形補間との比較
// [ORIG] // W3: 線形補間との比較
// =====================================================================
/*!
 * \brief 同じ点数の数表に対する2方式の誤差を測る。
 * [ORIG] * \brief 同じ数表に対する2方式の誤差を測る。
 *
 * S3a-2 で r 等間隔の区分線形補間を本体から消したので、比較対象は検査側が持つ。
 * lin_eval と make_grid_r が消した経路の再実装である。
 * [ORIG] * InitFromLnRGrid は r_bohr_ と V_hartree_ にも同じ点を入れるので、mode_ を
 * [ORIG] * 差し替えるだけで同一データに対する線形補間になる。格子は ln r 等間隔なので、
 * [ORIG] * 線形補間から見ると原点近傍が密で外側が粗い格子である。
 *
 * 標本点は max_rel_error と同じ 1024 点で、格子に依存しない。
 * あわせて、消した経路が r 等間隔のクーロン格子の第1区間で真値の何倍を返して
 * いたかを実測する。ThAtomicPotential.h のdocが挙げる 3.3 倍がそれである。
 * [ORIG] * あわせて InitCoulomb の既定の格子 (r 等間隔) での線形補間の誤差も測る。
 * [ORIG] * ヘッダのdocが挙げている第1区間の中点の値を実測で確かめる。
 */

//! S3a-2 で本体から消した区分線形補間。比較のため検査側に残す。
static LD lin_eval(const std::vector<LD> &r, const std::vector<LD> &V, LD a_bohr, LD rq)
{
    if(r.empty()) return 0.0L;
    if(rq < r.front() || rq > a_bohr) return 0.0L;
    int lo = 0, hi = static_cast<int>(r.size()) - 1;
    while(hi - lo > 1){
        int mid = (lo + hi) / 2;
        if(r[mid] <= rq) lo = mid;
        else             hi = mid;
    }
    const LD dr = r[hi] - r[lo];
    if(dr <= 0.0L) return V[lo];
    const LD t = (rq - r[lo]) / dr;
    return V[lo]*(1.0L-t) + V[hi]*t;
}

//! r 等間隔の格子。消した経路が使っていた格子である。
static void make_grid_r(std::size_t n, LD (*f)(LD),
                        std::vector<LD> &out_r, std::vector<LD> &out_v,
                        LD r_min = 1.0e-4L, LD r_max = 2.0L)
{
    out_r.assign(n, 0.0L);
    out_v.assign(n, 0.0L);
    const LD h = (r_max - r_min) / static_cast<LD>(n - 1);
    for(std::size_t i = 0; i < n; ++i){
        out_r[i] = r_min + h * static_cast<LD>(i);
        out_v[i] = f(out_r[i]);
    }
}

static void testW3()
{
    std::vector<LD> x, v;
    make_grid(129, v_yukawa, x, v);
    ThAtomicPotential pot;
    pot.InitParamsFromGrid(x, v, x.back(), 29);
// [ORIG] pot.InitFromLnRGrid(x, v, x.back(), 29);
    const LD e_spline = max_rel_error(pot, v_yukawa);

    // 同じ点数の r 等間隔格子 + 区分線形補間。同じ標本点で測る。
    std::vector<LD> r, vr;
    make_grid_r(129, v_yukawa, r, vr);
    const LD x0 = std::log(1.0e-4L);
    const LD x1 = std::log(2.0L);
// [ORIG] // 同じ点を線形補間で評価する。
// [ORIG] ThAtomicPotential lin = pot;
// [ORIG] lin.mode_ = ThAtomicPotential::kLinearR;
    LD e_linear = 0.0L;
    for(std::size_t q = 0; q < kSample; ++q){
        const LD t   = (static_cast<LD>(q) + 0.5L) / static_cast<LD>(kSample);
        const LD rq  = std::exp(x0 + (x1 - x0) * t);
        const LD got = lin_eval(r, vr, 2.0L, rq);
        const LD ref = v_yukawa(rq);
// [ORIG] LD e_linear_inner = 0.0L;   // 内側の1割の区間だけ
// [ORIG] const std::size_t inner = x.size() / 10;
// [ORIG] for(std::size_t i = 0; i + 1 < x.size(); ++i){
// [ORIG] const LD rm  = 0.5L * (std::exp(x[i]) + std::exp(x[i+1]));
// [ORIG] const LD got = lin.GetV_hartree(rm);
// [ORIG] const LD ref = v_yukawa(rm);
        const LD rel = std::fabs(got - ref) / std::fabs(ref);
// [ORIG] if(i < inner && !(rel <= e_linear_inner)) e_linear_inner = rel;
        if(!(rel <= e_linear)) e_linear = rel;
    }
    std::printf("      W3 n=129  ln r spline = %.6Lg   r linear = %.6Lg   gain = %.4Lg x\n",
                e_spline, e_linear, e_linear / e_spline);
    check(e_spline < e_linear,
          "W3a the ln r spline beats the retired r linear path at equal storage");
// [ORIG] std::printf("      W3 n=129  spline = %.6Lg  linear = %.6Lg  linear(inner 10%%) = %.6Lg\n",
// [ORIG] e_spline, e_linear, e_linear_inner);
// [ORIG] check(e_spline < e_linear, "W3a the spline path beats the linear path on the same table");

    // 消した経路が r 等間隔のクーロン格子の第1区間で返していた値。
// [ORIG] // InitCoulomb の既定の格子。ヘッダのdocが挙げる第1区間の中点。
    {
        std::vector<LD> rc, vc;
        make_grid_r(2000, v_coulomb, rc, vc);   // r0 = 1e-4、a = 2、N = 2000
        const LD rm  = 0.5L * (rc[0] + rc[1]);
        const LD got = lin_eval(rc, vc, 2.0L, rm);
// [ORIG] cp.InitCoulomb(29, 2.0L);            // r0 = 1e-4、N = 2000
// [ORIG] const LD r0 = cp.r_bohr_[0];
// [ORIG] const LD r1 = cp.r_bohr_[1];
// [ORIG] const LD rm = 0.5L * (r0 + r1);
// [ORIG] const LD got = cp.GetV_hartree(rm);
        const LD ref = v_coulomb(rm);
        std::printf("      W3 r-equispaced Coulomb: r[0] = %.6Lg  r[1] = %.6Lg  mid = %.6Lg\n",
                    rc[0], rc[1], rm);
// [ORIG] std::printf("      W3 InitCoulomb r[0] = %.6Lg  r[1] = %.6Lg  mid = %.6Lg\n", r0, r1, rm);
        std::printf("      W3 linear = %.6Lg  true = %.6Lg  ratio = %.4Lf\n",
                    got, ref, got / ref);
        check(got / ref >= 3.0L && got / ref <= 3.5L,
              "W3b the retired path overshot by ~3.3x in the first interval");
    }

    // 同じ格子を対数座標で張れば厳密になる。
    {
        ThAtomicPotential cp;
        cp.InitCoulomb(29, 2.0L);
        const LD xm  = 0.5L * (cp.ln_r_bohr_[0] + cp.ln_r_bohr_[1]);
        const LD rm  = std::exp(xm);
        const LD got = cp.GetPotential_hartree(rm);
        const LD ref = v_coulomb(rm);
        std::printf("      W3 InitCoulomb (ln r): mid = %.6Lg  got = %.6Lg  true = %.6Lg\n",
                    rm, got, ref);
        check(std::fabs((got - ref) / ref) <= 1.0e-18L,
              "W3c InitCoulomb is exact in the same interval");
// [ORIG] "W3b the linear path overshoots by ~3.3x in the first interval");
    }
}

// =====================================================================
// W4: 端点条件3種の比較
// =====================================================================
/*!
 * \brief 全域と端近傍の最大相対誤差を出して既定の根拠を残す。
 *
 * dP/dx = P + r^2 V' である。芯で V ~ -Z/r なら内側は 0 へ、境界で V'(a) ~ 0 なら
 * 外側は P(a) へ収束する。InitParamsFromGrid の kClamped はこの2つを端の1階微分として
 * [ORIG] * 外側は P(a) へ収束する。InitFromLnRGrid の kClamped はこの2つを端の1階微分として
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
        pot.InitParamsFromGrid(x, v, x.back(), 29, ends[q]);
// [ORIG] pot.InitFromLnRGrid(x, v, x.back(), 29, ends[q]);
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

    /*
     * W4d: kClamped が端に課す1階微分そのものを読み戻して固定する。
     *
     * InitParamsFromGrid は kClamped のとき
     * BuildClamped(ln_r_bohr, P, 0.0L, P.back()) を呼ぶ。この2つの値が契約であり、
     * 根拠は dP/dx = P + r^2 (dV/dr) にある。芯で V ~ -Z/r なら内側は 0 へ、
     * 境界で dV/dr が 0 に近いなら外側は P(a) へ収束する。
     *
     * W4a から W4c は誤差の大小関係と仮定の破れだけを見ており、課した値そのものを
     * 固定していなかった。第3引数を P.front() へ、第4引数を P.front() へ替える変異が
     * どちらも素通しになる。契約は2つの値の対なので、片方だけでは穴が残る。
     *
     * ThCubicSpline::EvalDeriv は節点で片側極限を返す。x_0 では右側極限、x_{n-1}
     * では左側極限なので、固定端条件で課した傾きをそのまま読み戻せる。
     */
    {
        ThAtomicPotential cp;
        cp.InitParamsFromGrid(x, v, x.back(), 29, ThCubicSpline::kClamped);
        const LD P_in  = std::exp(x.front()) * v.front();   // 内端の P(x_0)
        const LD P_out = std::exp(x.back())  * v.back();    // 外端に課す P(x_{n-1})
        const LD d_in  = cp.SplineP().EvalDeriv(x.front());
        const LD d_out = cp.SplineP().EvalDeriv(x.back());
        std::printf("      W4 clamped dP/dx: inner = %.6Lg (imposed 0, P(x_0) = %.6Lg)\n",
                    d_in, P_in);
        std::printf("      W4 clamped dP/dx: outer = %.17Lg (imposed %.17Lg)\n",
                    d_out, P_out);
        /*
         * 閾値は実測から置く。内端の実測は -2.11758e-22 で、1桁上へ丸めて 1e-21 と
         * する。外端の実測は課した値と全ビット一致するが、EvalDeriv は m_i から
         * 組み直すので一致は保証されない。long double の eps = 1.084e-19 の10倍に
         * あたる相対 1e-18 を置く。
         * 内端の変異が課す値は P(x_0) = -28.9971 なので、どちらの閾値でも検出できる。
         */
        check(std::fabs(d_in) <= 1.0e-21L
           && std::fabs(d_out - P_out) <= 1.0e-18L * std::fabs(P_out),
              "W4d kClamped imposes 0 at the inner end and P(x_{n-1}) at the outer end");
    }
}

// =====================================================================
// W5: 領域外の規約
// =====================================================================
/*!
 * \brief 規約は1本である。S3a-2 で線形経路を畳んだので方式による分岐は無い。
 *
 *   r <= 0、または x < x_0    V_hartree_.front()
 *   r > a_bohr_               0
 *   r = a_bohr_               真値 (0 ではない)
 */
static void testW5()
{
    std::vector<LD> x, v;
    make_grid(33, v_yukawa, x, v);
    ThAtomicPotential pot;
    pot.InitParamsFromGrid(x, v, x.back(), 29);

    const LD a      = pot.a_bohr_;
    const LD inner  = pot.GetPotential_hartree(std::exp(x.front()) * 0.5L);
    const LD at_a   = pot.GetPotential_hartree(a);
    const LD beyond = pot.GetPotential_hartree(a * 2.0L);
    std::printf("      W5 inner = %.6Lg (V0 = %.6Lg)  at a = %.6Lg  beyond = %.6Lg\n",
                inner, v.front(), at_a, beyond);
    check(same_bits(inner, v.front()) && beyond == 0.0L,
          "W5a V0 inside the core and 0 outside the muffin tin");

    // r <= 0 も芯の内側として扱う。ln が定義できないためである。
    check(same_bits(pot.GetPotential_hartree(-1.0L), v.front())
       && same_bits(pot.GetPotential_hartree(0.0L),  v.front()),
// [ORIG] pot.InitFromLnRGrid(x, v, x.back(), 29);
// [ORIG] const LD inner = pot.GetVFromLnR_hartree(x.front() - 1.0L);
// [ORIG] const LD outer = pot.GetVFromLnR_hartree(x.back());
// [ORIG] const LD far   = pot.GetVFromLnR_hartree(x.back() + 1.0L);
// [ORIG] std::printf("      W5 spline: inner = %.6Lg (V0 = %.6Lg)  at edge = %.6Lg  beyond = %.6Lg\n",
// [ORIG] inner, v.front(), outer, far);
// [ORIG] check(same_bits(inner, v.front()) && outer == 0.0L && far == 0.0L,
// [ORIG] "W5a the spline path returns V0 inside and 0 outside");
// [ORIG] // r <= 0 も芯の内側として扱う。
// [ORIG] check(same_bits(pot.GetV_hartree(-1.0L), v.front())
// [ORIG] && same_bits(pot.GetV_hartree(0.0L),  v.front()),
          "W5b r <= 0 is treated as the inside of the core");

    // 境界そのものは領域外ではない。S3a はここで 0 を返していた。
// [ORIG] // 線形経路の規約は従来のまま。内側も外側も 0 を返す。
    {
        const LD ref = v_yukawa(a);
        const LD rel = std::fabs((at_a - ref) / ref);
        std::printf("      W5 at a: got = %.17Lg  true = %.17Lg  rel = %.6Lg\n",
                    at_a, ref, rel);
        check(at_a != 0.0L && rel <= 1.0e-18L,
              "W5c r = a returns the true value, not 0");
// [ORIG] const LD below = cp.GetV_hartree(cp.r_bohr_.front() * 0.5L);
// [ORIG] const LD above = cp.GetV_hartree(cp.a_bohr_ * 2.0L);
// [ORIG] std::printf("      W5 linear: below = %.6Lg  above = %.6Lg\n", below, above);
// [ORIG] check(below == 0.0L && above == 0.0L,
// [ORIG] "W5c the linear path still returns 0 on both sides");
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
    p.InitParamsFromGrid(x, v, x.back(), 29);
// [ORIG] p.InitFromLnRGrid(x, v, x.back(), 29);
}
static void body_size_gap()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    v.pop_back();
    ThAtomicPotential p;
    p.InitParamsFromGrid(x, v, x.back(), 29);
// [ORIG] p.InitFromLnRGrid(x, v, x.back(), 29);
}
static void body_not_increasing()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    const LD t = x[3]; x[3] = x[4]; x[4] = t;
    ThAtomicPotential p;
    p.InitParamsFromGrid(x, v, x.back(), 29);
// [ORIG] p.InitFromLnRGrid(x, v, x.back(), 29);
}
static void body_non_finite()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    v[4] = std::numeric_limits<LD>::infinity();
    ThAtomicPotential p;
    p.InitParamsFromGrid(x, v, x.back(), 29);
// [ORIG] p.InitFromLnRGrid(x, v, x.back(), 29);
}
static void body_edge_out()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    ThAtomicPotential p;
    p.InitParamsFromGrid(x, v, x.back() + 1.0L, 29);
// [ORIG] p.InitFromLnRGrid(x, v, x.back() + 1.0L, 29);
}
static void body_periodic()
{
    std::vector<LD> x, v;
    make_grid(9, v_yukawa, x, v);
    ThAtomicPotential p;
    p.InitParamsFromGrid(x, v, x.back(), 29, ThCubicSpline::kPeriodic);
// [ORIG] p.InitFromLnRGrid(x, v, x.back(), 29, ThCubicSpline::kPeriodic);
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
     * 送出元が InitParamsFromGrid であること。
 * [ORIG] * 送出元が InitFromLnRGrid であること。
     *
     * 節点の狭義単調増加は ThCubicSpline::_build も検査しており、そちらの
     * メッセージも "in_x is not strictly increasing" を含む。したがって
     * InitParamsFromGrid 側の検査を外しても型もメッセージの一部も変わらない。
 * [ORIG] * InitFromLnRGrid 側の検査を外しても型もメッセージの一部も変わらない。
     * 違うのは帰属である。呼び出し側が渡したのは in_x ではなく ln_r_bohr なので、
     * 自分が呼んだ関数の名前が出ることを契約とする。
     */
    check(throws_with(body_too_few,        "ThAtomicPotential::InitParamsFromGrid")
       && throws_with(body_size_gap,       "ThAtomicPotential::InitParamsFromGrid")
       && throws_with(body_not_increasing, "ThAtomicPotential::InitParamsFromGrid")
       && throws_with(body_non_finite,     "ThAtomicPotential::InitParamsFromGrid")
       && throws_with(body_edge_out,       "ThAtomicPotential::InitParamsFromGrid")
       && throws_with(body_periodic,       "ThAtomicPotential::InitParamsFromGrid"),
          "W6d the message names InitParamsFromGrid, not the spline it delegates to");
// [ORIG] check(throws_with(body_too_few,        "ThAtomicPotential::InitFromLnRGrid")
// [ORIG] && throws_with(body_size_gap,       "ThAtomicPotential::InitFromLnRGrid")
// [ORIG] && throws_with(body_not_increasing, "ThAtomicPotential::InitFromLnRGrid")
// [ORIG] && throws_with(body_non_finite,     "ThAtomicPotential::InitFromLnRGrid")
// [ORIG] && throws_with(body_edge_out,       "ThAtomicPotential::InitFromLnRGrid")
// [ORIG] && throws_with(body_periodic,       "ThAtomicPotential::InitFromLnRGrid"),
// [ORIG] "W6d the message names InitFromLnRGrid, not the spline it delegates to");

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
// W7: マフィンティン境界の往復と不変条件 a = exp(ln a)
// [ORIG] // W7: マフィンティン境界の往復
// =====================================================================
/*!
 * \brief a_bohr_ == std::exp(ln_a_bohr_) が全ビットで成り立つこと。
 *
 * ThPhaseShift は最終ステップの右端を x_a に固定し、_deriv が exp(x_a) を作って
 * GetPotential_hartree に渡す。a_bohr_ を別経路で持つと exp(x_a) が a_bohr_ を
 * 1 ulp 超えて 0 が返り、2V(a) が k4 の重み h/6 のまま脱落する。
 * 3つの初期化経路すべてで固定する。
 */
static void testW7()
{
    std::vector<LD> x, v;
    make_grid(33, v_yukawa, x, v);

    // ln a を格子の途中に置く。最終点である必要はない。
    const LD ln_a = x[20];
    ThAtomicPotential pot;
    pot.InitParamsFromGrid(x, v, ln_a, 29);
// [ORIG] pot.InitFromLnRGrid(x, v, ln_a, 29);
    std::printf("      W7 ln_a = %.17Lg  a = %.17Lg  exp(ln_a) = %.17Lg\n",
                pot.ln_a_bohr_, pot.a_bohr_, std::exp(ln_a));
    check(same_bits(pot.ln_a_bohr_, ln_a) && same_bits(pot.a_bohr_, std::exp(ln_a)),
          "W7a InitParamsFromGrid keeps ln_a and derives a = exp(ln_a)");
    check(pot.Z_ == 29
// [ORIG] "W7a InitFromLnRGrid keeps ln_a and derives a = exp(ln_a)");
// [ORIG] check(pot.mode_ == ThAtomicPotential::kSplineLnRV
// [ORIG] && pot.Z_ == 29
       && pot.ln_r_bohr_.size() == x.size()
       && pot.r_bohr_.size() == x.size()
       && pot.V_hartree_.size() == x.size(),
// [ORIG] && pot.r_bohr_.size() == x.size(),
          "W7b the members are filled consistently");

    // InitCoulomb 経路。a は引数ではなく exp(ln a) から導く。
// [ORIG] // InitCoulomb 経路でも両方が埋まること。
    {
        ThAtomicPotential cp;
        cp.InitCoulomb(29, 2.0L);
        std::printf("      W7 InitCoulomb a = %.17Lg  ln_a = %.17Lg  exp(ln_a) = %.17Lg"
                    "  a - 2 = %.6Lg\n",
                    cp.a_bohr_, cp.ln_a_bohr_, std::exp(cp.ln_a_bohr_), cp.a_bohr_ - 2.0L);
        check(same_bits(cp.ln_a_bohr_, std::log(2.0L))
           && same_bits(cp.a_bohr_, std::exp(cp.ln_a_bohr_))
           && cp.ln_r_bohr_.size() == 4000,
        // [ORIG]           && cp.ln_r_bohr_.size() == 2000,
              "W7c InitCoulomb derives a from ln a on a log grid");
    }

    // 既定構築でも不変条件が成り立つ。
    {
        ThAtomicPotential d;
        check(same_bits(d.a_bohr_, std::exp(d.ln_a_bohr_)),
              "W7d the default-constructed object keeps a == exp(ln a)");
// [ORIG] std::printf("      W7 InitCoulomb a = %.17Lg  ln_a = %.17Lg  log(a) = %.17Lg\n",
// [ORIG] cp.a_bohr_, cp.ln_a_bohr_, std::log(2.0L));
// [ORIG] check(same_bits(cp.a_bohr_, 2.0L)
// [ORIG] && same_bits(cp.ln_a_bohr_, std::log(2.0L))
// [ORIG] && cp.mode_ == ThAtomicPotential::kLinearR
// [ORIG] && cp.ln_r_bohr_.empty(),
// [ORIG] "W7c InitCoulomb fills ln_a_bohr_ and stays on the linear path");
    }

    /*
     * a を振って走査する。a = 2.0 では exp(log(a)) がたまたま a と全ビット一致
     * するので、1点だけでは a_bohr_ を引数の値で上書きする変異を素通しする。
     * 1.00 から 3.00 を 0.05 刻みで見ると 1.60、2.60、2.70、2.85、3.00 の5点で
     * exp(log(a)) が a を 1 ulp 上回る。上回る向きなので、不変条件が崩れると
     * ThPhaseShift の最終ステップで r = exp(x_a) が a_bohr_ を超え、V(a) が
     * 落ちる。
     */
    {
        int cases = 0, broken = 0, roundtrip_differs = 0;
        for(int ia = 0; ia <= 40; ++ia){
            const LD a_try = 1.00L + 0.05L * static_cast<LD>(ia);
            ThAtomicPotential p;
            p.InitCoulomb(29, a_try);
            ++cases;
            if(!same_bits(p.a_bohr_, std::exp(p.ln_a_bohr_))) ++broken;
            if(!same_bits(std::exp(std::log(a_try)), a_try))  ++roundtrip_differs;
        }
        std::printf("      W7 swept %d values of a; invariant broken = %d;"
                    " exp(log(a)) != a for %d of them\n",
                    cases, broken, roundtrip_differs);
        check(cases == 41 && broken == 0 && roundtrip_differs == 5,
              "W7e the invariant holds for every a, including the 5 where"
              " exp(log(a)) != a");
    }
}

// =====================================================================
// W8: InitCoulomb が対数座標の等間隔グリッドで -Z/r を厳密に再現すること
// [ORIG] // W8: 既定経路の不変
// =====================================================================
/*!
 * \brief P = r V = -Z が定数なので、3次スプラインが節点間でも厳密である。
 * [ORIG] * \brief InitCoulomb + kLinearR が S3a 以前と同じ数を出すこと。
 *
 * S3a までの W8 は r 等間隔の線形補間を独立実装と全ビットで突き合わせていた。
 * その経路は S3a-2 で消えたので、判定を厳密性そのものへ移す。
 * [ORIG] static LD ref_linear(const std::vector<LD> &r, const std::vector<LD> &V,
 * [ORIG] LD a_bohr, LD x)
 * [ORIG] if(x < r.front() || x > a_bohr) return 0.0L;
 * [ORIG] if(r[mid] <= x) lo = mid;
 * [ORIG] const LD t = (x - r[lo]) / dr;
 * [ORIG] * 独立に組んだ二分探索と線形内挿と全ビットで突き合わせる。GetV_hartree の
 * [ORIG] * kLinearR 側は S3a で識別子しか変えていないので、一致するはずである。
 * [ORIG] * リビジョン間の比較は本検査の外で git archive を使って行う。
 */
static void testW8()
{
    const int Zs[3] = { 1, 29, 79 };
    const LD  as[3] = { 1.0L, 2.0L, 3.5L };
    long long compared = 0;
    LD worst = 0.0L;
// [ORIG] long long compared = 0, mismatched = 0;
    for(int iz = 0; iz < 3; ++iz){
        for(int ia = 0; ia < 3; ++ia){
            ThAtomicPotential p;
            p.InitCoulomb(Zs[iz], as[ia]);
            const LD Z = static_cast<LD>(Zs[iz]);
            const std::size_t m = p.ln_r_bohr_.size();
            for(std::size_t i = 0; i < m; ++i){
                // 節点
                {
                    const LD r   = p.r_bohr_[i];
                    const LD rel = std::fabs((p.GetPotential_hartree(r) + Z/r) * r / Z);
                    ++compared;
                    if(!(rel <= worst)) worst = rel;
                }
                // 区間の幾何中点
                if(i + 1 < m){
                    const LD xm  = 0.5L * (p.ln_r_bohr_[i] + p.ln_r_bohr_[i+1]);
                    const LD r   = std::exp(xm);
                    const LD rel = std::fabs((p.GetPotential_hartree(r) + Z/r) * r / Z);
                    ++compared;
                    if(!(rel <= worst)) worst = rel;
// [ORIG] // 節点、区間の中点、境界の外、内端の下
// [ORIG] for(std::size_t i = 0; i < p.r_bohr_.size(); ++i){
// [ORIG] compared += 1;
// [ORIG] if(!same_bits(p.GetV_hartree(r),
// [ORIG] ref_linear(p.r_bohr_, p.V_hartree_, p.a_bohr_, r))) ++mismatched;
// [ORIG] if(i + 1 < p.r_bohr_.size()){
// [ORIG] const LD rm = 0.5L * (r + p.r_bohr_[i+1]);
// [ORIG] compared += 1;
// [ORIG] if(!same_bits(p.GetV_hartree(rm),
// [ORIG] ref_linear(p.r_bohr_, p.V_hartree_, p.a_bohr_, rm))) ++mismatched;
                }
// [ORIG] const LD outs[4] = { 0.0L, p.r_bohr_.front()*0.5L,
// [ORIG] p.a_bohr_*1.0000001L, p.a_bohr_*10.0L };
// [ORIG] for(int k = 0; k < 4; ++k){
// [ORIG] compared += 1;
// [ORIG] if(!same_bits(p.GetV_hartree(outs[k]),
// [ORIG] ref_linear(p.r_bohr_, p.V_hartree_, p.a_bohr_, outs[k]))) ++mismatched;
            }
        }
    }
    std::printf("      W8 compared %lld values, worst rel err = %.6Lg\n", compared, worst);
    check(worst <= 1.0e-18L,
          "W8a InitCoulomb reproduces -Z/r exactly on the log grid");
}

// =====================================================================
// W9: マフィンティン境界での評価 (S3a の major の回帰)
// =====================================================================
/*!
 * \brief 境界の 1 ulp 内外と、log の丸めが最終節点を超える場合の吸収。
 *
 * S3a は打ち切りを ln_r_bohr_.back() で行い x >= x_{n-1} で 0 を返していたため、
 * ln a が最終節点と一致する標準的な構成で GetV(a) がちょうど 0 になった。
 * S3a-2 は打ち切りを a_bohr_ に移し、log の丸めによる 1 ulp の超過を
 * ln_r_bohr_.back() へのクランプで吸収する。
 */
static void testW9()
{
    std::vector<LD> x, v;
    make_grid(129, v_yukawa, x, v);
    ThAtomicPotential pot;
    pot.InitParamsFromGrid(x, v, x.back(), 29);   // ln a は格子の最終節点

    const LD a     = pot.a_bohr_;
    const LD ref   = v_yukawa(a);
    const LD at_a  = pot.GetPotential_hartree(a);
    const LD below = pot.GetPotential_hartree(std::nextafter(a, 0.0L));
    const LD above = pot.GetPotential_hartree(std::nextafter(a, a * 2.0L));
    std::printf("      W9 a = %.17Lg  V(a) = %.17Lg  true = %.17Lg\n", a, at_a, ref);
    std::printf("      W9 one ulp below = %.17Lg  one ulp above = %.6Lg\n", below, above);
    check(at_a != 0.0L && std::fabs((at_a - ref) / ref) <= 1.0e-18L,
          "W9a V(a) is evaluated at the boundary, not dropped");
    check(above == 0.0L, "W9b one ulp beyond a is outside the muffin tin");
    check(std::fabs((below - ref) / ref) <= 1.0e-17L,
          "W9c the value is continuous from the inside");

    /*
     * log の丸めのクランプ。ln a を最終節点に置いた 41 通りの a について、
     * GetPotential_hartree(a_bohr_) が送出せず 0 も返さないことを見る。
     * クランプが無いと log(exp(x_{n-1})) が x_{n-1} を 1 ulp 超えた構成で
     * ThCubicSpline::Eval が std::invalid_argument を送出する。
     */
    {
        int threw = 0, zeroed = 0, cases = 0;
        for(int ia = 0; ia <= 40; ++ia){
            const LD a_try = 1.00L + 0.05L * static_cast<LD>(ia);
            std::vector<LD> xx, vv;
            make_grid(65, v_yukawa, xx, vv, 1.0e-4L, a_try);
            ThAtomicPotential p;
            p.InitParamsFromGrid(xx, vv, xx.back(), 29);
            ++cases;
            try{
                if(p.GetPotential_hartree(p.a_bohr_) == 0.0L) ++zeroed;
            }catch(...){ ++threw; }
        }
        std::printf("      W9 cases=%d  threw=%d  returned 0 at a=%d\n", cases, threw, zeroed);
        check(threw == 0 && zeroed == 0 && cases == 41,
              "W9d the log rounding at the last node is absorbed for every a");
    }
// [ORIG] std::printf("      W8 compared %lld values, mismatched %lld\n", compared, mismatched);
// [ORIG] check(mismatched == 0, "W8a the linear path matches an independent implementation bit for bit");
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
    testW9();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
