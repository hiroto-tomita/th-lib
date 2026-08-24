/*!
 * \file test_ThRadialBoundState.cpp
 * \brief ThRadialBoundState の受け入れ検査。ctest から実行する。
 *
 * 検査関数は3本である。check() の呼び出しはこれより多い。
 *
 *   B1 水素様ポテンシャルの固有値、節の数、<r>、規格化 (B1 から B4)
 *   B5 収束次数。第1段 (3点差分) は2次、第2段 (Numerov) は4次
 *   B6 例外契約
 *
 * 試験関数の選定について。水素様クーロン V = -Z/r を使うのは、固有値だけでなく
 * <r> の閉形式が知られているためである。固有値だけを合わせても波動関数が正しい
 * とは限らないので、B3 で波動関数そのものに独立な参照を当てる。
 *
 * クーロンには l の縮退があるが、第1段が l ごとに別の行列を解くので準位の
 * 取り違えは起きない。
 *
 * Eigen と std のみに依存する。
 *
 * 終了コードは失敗0で0、それ以外で1である。
 */

#include "ThRadialBoundState.h"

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

//! ln r の等間隔格子を作る。
static std::vector<LD> MakeGrid(int N, LD r0, LD r1)
{
    std::vector<LD> x(static_cast<std::size_t>(N));
    const LD x0 = std::log(r0), x1 = std::log(r1);
    for(int i = 0; i < N; ++i){
        x[static_cast<std::size_t>(i)] = x0 + (x1 - x0) * i / (N - 1);
    }
    return x;
}

//! 水素様クーロン V = -Z/r。
static std::vector<LD> MakeCoulomb(const std::vector<LD> &x, int Z)
{
    std::vector<LD> V(x.size());
    for(std::size_t i = 0; i < x.size(); ++i) V[i] = -static_cast<LD>(Z) / std::exp(x[i]);
    return V;
}

//! 等間隔の合成Boole則。4区間ごとに 2h/45 (7, 32, 12, 32, 7)、6次精度である。
/*!
 * [S3c] ThRadialBoundState::_integrate を検査から呼ぶのをやめた。
 * _polish は _integrate で u を規格化しているので、検査側が同じ関数を呼ぶと
 * 「規格化されている」の判定が恒等式になり、_integrate に誤りが入っても
 * 永久に通る (S3bレビュー M2)。実測では _integrate の返り値に10%の系統誤差を
 * 注入しても9項目すべてが [ OK ] であった。
 *
 * 本関数は _integrate と次数も重みも実装も共有しない。合成Simpson則が4次、
 * 本関数が6次である。したがって B3a と B4a は _integrate の誤りに反応する。
 *
 * 端数区間は _integrate と同じ方針を採らない。4区間の板を取れるだけ取り、
 * 残り1区間は台形則、2区間はSimpson則、3区間はSimpson 3/8則で埋める。
 */
static LD Quadrature(const std::vector<LD> &f, LD h)
{
    const std::size_t N = f.size();
    if(N < 2) return 0.0L;
    LD s = 0.0L;
    std::size_t i = 0;
    for(; i + 4 < N; i += 4){
        s += (2.0L * h / 45.0L) * (7.0L*f[i] + 32.0L*f[i+1] + 12.0L*f[i+2]
                                   + 32.0L*f[i+3] + 7.0L*f[i+4]);
    }
    const std::size_t rest = N - 1 - i;              // 残りの区間数。0 から 3
    if(rest == 1){
        s += 0.5L * h * (f[i] + f[i+1]);
    }else if(rest == 2){
        s += (h / 3.0L) * (f[i] + 4.0L*f[i+1] + f[i+2]);
    }else if(rest == 3){
        s += (3.0L * h / 8.0L) * (f[i] + 3.0L*f[i+1] + 3.0L*f[i+2] + f[i+3]);
    }
    return s;
}

//! Integral[ u^2 r^p dx ]。p=1 で規格化、p=2 で <r> になる。
static LD Moment(const std::vector<LD> &x, const std::vector<LD> &u, int p)
{
    std::vector<LD> w(x.size());
    for(std::size_t i = 0; i < x.size(); ++i){
        const LD r = std::exp(x[i]);
        w[i] = u[i] * u[i] * std::pow(r, static_cast<LD>(p));
    }
    return Quadrature(w, x[1] - x[0]);
    // [ORIG]    return ThRadialBoundState::_integrate(w, x[1] - x[0]);
}

// =====================================================================
//  B1 から B4 : 水素様の閉形式との照合
// =====================================================================
static void testB1()
{
    const int Zs[3] = {1, 2, 29};
    LD worst_eps = 0.0L, worst_r = 0.0L, worst_norm = 0.0L;
    int cases = 0, node_bad = 0, unconverged = 0;

    for(int zi = 0; zi < 3; ++zi){
        const int Z = Zs[zi];
        //  格子は最外殻 (n=6) が収まるよう Z で伸縮させる。
        const std::vector<LD> x = MakeGrid(1200, 1.0e-7L, 240.0L / Z);
        const std::vector<LD> V = MakeCoulomb(x, Z);
        for(int l = 0; l <= 2; ++l){
            const std::vector<ThRadialBoundState::Level> lv =
                ThRadialBoundState::SolveAll(x, V, l, l + 4);
            for(std::size_t k = 0; k < lv.size(); ++k){
                const ThRadialBoundState::Level &s = lv[k];
                ++cases;
                if(!s.converged){ ++unconverged; continue; }
                if(s.nodes != s.n - s.l - 1) ++node_bad;

                const LD eps_ex = -static_cast<LD>(Z) * Z / (2.0L * s.n * s.n);
                const LD r_ex   = (3.0L * s.n * s.n - s.l * (s.l + 1.0L))
                                / (2.0L * static_cast<LD>(Z));
                const LD e_eps = std::fabs((s.eps_hartree - eps_ex) / eps_ex);
                const LD e_r   = std::fabs((Moment(x, s.u, 2) - r_ex) / r_ex);
                const LD e_n   = std::fabs(Moment(x, s.u, 1) - 1.0L);
                if(e_eps > worst_eps)  worst_eps  = e_eps;
                if(e_r   > worst_r)    worst_r    = e_r;
                if(e_n   > worst_norm) worst_norm = e_n;
            }
        }
    }
    std::printf("      B1 cases = %d  unconverged = %d  node mismatches = %d\n",
                cases, unconverged, node_bad);
    std::printf("      B1 worst |d eps / eps| = %.6Lg\n", worst_eps);
    std::printf("      B3 worst |d <r> / <r>| = %.6Lg\n", worst_r);
    std::printf("      B4 worst |norm - 1|    = %.6Lg\n", worst_norm);

    check(cases == 36 && unconverged == 0, "B1a every hydrogenic level converges");
    check(worst_eps < 2.0e-7L,  "B1b the eigenvalues match -Z^2/(2n^2)");
    check(node_bad == 0,        "B2a the node count equals n-l-1");
    check(worst_r < 3.0e-7L,    "B3a <r> matches {3n^2 - l(l+1)}/(2Z)");
    //  [S3c] 閾値を 1.0e-16 から 5.0e-15 へ緩めた。_polish は合成Simpson則で
    //  規格化するので、6次のBoole則で測り直すと両求積の差がそのまま残差に出る。
    //  実測の最悪は 1.30202e-15 で、旧実装の 7.58942e-19 から3桁上がった。
    //  緩んでも検出力は上がっている。旧実装は _integrate に10%の系統誤差を
    //  注入しても通ったが、本実装は 0.1 級の残差として落ちる。
    check(worst_norm < 5.0e-15L,"B4a the returned u is normalized to unity");
    // [ORIG]    check(worst_norm < 1.0e-16L,"B4a the returned u is normalized to unity");
}

// =====================================================================
//  B5 : 収束次数
// =====================================================================
static void testB5()
{
    //  Z = 2 の 2s を選ぶ。節を1つ持ち、格子の内外どちらにも寄っていない。
    const int Z = 2, n = 2, l = 0;
    const LD eps_ex = -static_cast<LD>(Z) * Z / (2.0L * n * n);
    const int Ns[3] = {400, 800, 1600};
    LD e_seed[3], e_num[3];

    for(int k = 0; k < 3; ++k){
        const std::vector<LD> x = MakeGrid(Ns[k], 1.0e-7L, 60.0L);
        const std::vector<LD> V = MakeCoulomb(x, Z);
        const std::vector<LD> sd = ThRadialBoundState::SeedEigenvalues(x, V, l);
        e_seed[k] = std::fabs((sd[static_cast<std::size_t>(n - l - 1)] - eps_ex) / eps_ex);
        const ThRadialBoundState::Level lv = ThRadialBoundState::Solve(x, V, n, l);
        e_num[k] = std::fabs((lv.eps_hartree - eps_ex) / eps_ex);
    }
    const LD p_seed = std::log(e_seed[0] / e_seed[2]) / std::log(4.0L);
    const LD p_num  = std::log(e_num[0]  / e_num[2])  / std::log(4.0L);
    std::printf("      B5 seed errors    %.4Lg %.4Lg %.4Lg  order = %.3Lf\n",
                e_seed[0], e_seed[1], e_seed[2], p_seed);
    std::printf("      B5 Numerov errors %.4Lg %.4Lg %.4Lg  order = %.3Lf\n",
                e_num[0], e_num[1], e_num[2], p_num);

    check(p_seed > 1.7L && p_seed < 2.3L,
          "B5a the three-point seed converges at second order");
    check(p_num > 3.5L && p_num < 4.5L,
          "B5b the Numerov polish converges at fourth order");
    check(e_num[2] < e_seed[2],
          "B5c the polish is more accurate than the seed at the same resolution");
}

// =====================================================================
//  B6 : 例外契約
// =====================================================================
static void testB6()
{
    const std::vector<LD> x = MakeGrid(200, 1.0e-6L, 40.0L);
    const std::vector<LD> V = MakeCoulomb(x, 1);
    int thrown = 0, expected = 0;

    #define EXPECT_THROW(stmt) do{ ++expected; \
        try{ stmt; }catch(const std::invalid_argument &){ ++thrown; }catch(...){} }while(0)

    EXPECT_THROW(ThRadialBoundState::Solve(x, V, 1, -1));            // l < 0
    EXPECT_THROW(ThRadialBoundState::Solve(x, V, 1,  1));            // n <= l
    {   std::vector<LD> V2(x.size() - 1, -1.0L);
        EXPECT_THROW(ThRadialBoundState::Solve(x, V2, 1, 0)); }      // 長さ不一致
    {   std::vector<LD> V2 = V; V2[3] = std::numeric_limits<LD>::quiet_NaN();
        EXPECT_THROW(ThRadialBoundState::Solve(x, V2, 1, 0)); }      // 非有限
    {   std::vector<LD> x2 = x; x2[5] = x2[4];
        EXPECT_THROW(ThRadialBoundState::Solve(x2, V, 1, 0)); }      // 非単調
    {   std::vector<LD> x2 = x; x2[5] += 0.5L * (x[1] - x[0]);
        EXPECT_THROW(ThRadialBoundState::Solve(x2, V, 1, 0)); }      // 非等間隔
    {   std::vector<LD> x2(3), V2(3, -1.0L);
        x2[0] = -1.0L; x2[1] = 0.0L; x2[2] = 1.0L;
        EXPECT_THROW(ThRadialBoundState::Solve(x2, V2, 1, 0)); }     // 点が足りない
    #undef EXPECT_THROW

    std::printf("      B6 expected = %d  thrown = %d\n", expected, thrown);
    check(thrown == expected, "B6a every invalid argument throws std::invalid_argument");
}

// =====================================================================
int main()
{
    testB1();
    testB5();
    testB6();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
