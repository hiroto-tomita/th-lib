/*!
 * \file test_ThRadialEngine.cpp
 * \brief ThRadialEngine の受け入れ検査。ctest から実行する。
 *
 * 検査関数は7本である。check() の呼び出しはこれより多い。
 *
 *   E1 接続条件。球内の対数微分と球外解の対数微分が一致すること
 *   E2 振幅の連続性と曲線の整合
 *   E3 自由解。Z = 0 の切断クーロンで delta = 0、u = r j_l になること
 *   E4 漸近形への収束が O(1/r) であること
 *   E5 節のずれが delta/k に一致すること
 *   E7 ポテンシャルの領域外規約と内端の極限
 *   E8 ポテンシャルの選択が効くこと (診断)
 *   E9 引数検査
 *
 * 試験関数の選定について。E1 は接続条件そのものを独立に組み直して照合する。
 * 球外解 R = cos(delta) j_l - sin(delta) y_l の対数微分は
 * k (cos(delta) j_l' - sin(delta) y_l') / (cos(delta) j_l - sin(delta) y_l) と
 * 閉形式で書けるので、実装が使う経路 (RK4 の記録から作る gamma) と共有しない。
 *
 * E3 は 3グラフすべての経路を閉形式で拘束する。V = 0 なら球内解は j_l そのもので、
 * delta = 0、u = r j_l(k r) になる。free_wave と wave が一致することで、接続の
 * 規約とスケールの両方が同時に押さえられる。
 *
 * E5 はグラフ3の主眼にあたる。位相シフトが節の位置のずれとして現れることを、
 * 遠方の節を実際に拾って delta/k と突き合わせる形で確かめる。
 *
 * Eigen と std のみに依存する (ThXalphaPotential 経由)。
 *
 * 終了コードは失敗0で0、それ以外で1である。
 */

#include "ThRadialEngine.h"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

typedef long double LD;
namespace RE = ThRadialEngine;

static int g_fail = 0;
static void check(bool ok, const char *tag)
{
    std::printf("%s %s\n", ok ? "[ OK ]" : "[FAIL]", tag);
    if(!ok) ++g_fail;
}

static const LD kPi = 3.14159265358979323846264338327950288L;

//! 球外解の対数微分を閉形式で作る。実装が使う経路と共有しない。
static LD GammaOutside(int l, LD k, LD a, LD delta)
{
    std::vector<LD> j, y, jd, yd;
    ThBessel::sf_sph_bessel(l, k * a, j);
    ThBessel::sf_sph_neumann(l, k * a, y);
    ThBessel::sf_sph_bessel_deriv(l, k * a, jd);
    ThBessel::sf_sph_neumann_deriv(l, k * a, yd);
    const LD cd = std::cos(delta), sd = std::sin(delta);
    const LD num = k * (cd * jd[(std::size_t)l] - sd * yd[(std::size_t)l]);
    const LD den =      cd * j [(std::size_t)l] - sd * y [(std::size_t)l];
    return num / den;
}

// =====================================================================
//  E1 : 接続条件
// =====================================================================
static void testE1()
{
    const int Zs[3] = { 1, 29, 79 };
    const LD  as[2] = { 1.2L, 2.5L };
    const int ls[4] = { 0, 1, 2, 4 };
    const LD  Es[2] = { 20.0L, 500.0L };

    LD worst = 0.0L;
    int cases = 0;
    for(int zi = 0; zi < 3; ++zi){
        for(int ai = 0; ai < 2; ++ai){
            //  ポテンシャルは (Z, a) ごとに1回だけ作る。BuildPotential を分けて
            //  ある理由がこれで、l と Ek を振るたびに SCF を解き直さない。
            RE::Params base;
            base.Z = Zs[zi]; base.a_bohr = as[ai]; base.form = RE::kXalpha;
            ThAtomicPotential pot;
            RE::BuildPotential(base, pot);
            for(int li = 0; li < 4; ++li){
                for(int ei = 0; ei < 2; ++ei){
                    RE::Params p = base;
                    p.final_state_l = ls[li];
                    p.Ek_eV = Es[ei];
                    const RE::Result r = RE::CalcWithPotential(p, pot);
                    const LD go = GammaOutside(p.final_state_l, r.k_bohr_inv, p.a_bohr, r.delta_rad);
                    worst = std::max(worst, std::fabs((r.gamma - go) / go));
                    ++cases;
                }
            }
        }
    }
    std::printf("      E1 cases = %d  worst |d gamma / gamma| = %.6Lg\n", cases, worst);
    check(cases == 48, "E1a every combination is computed");
    check(worst < 1.0e-17L,
          "E1b the inside log derivative matches the outside solution at r = a");
}

// =====================================================================
//  E2 : 振幅の連続性と曲線の整合
// =====================================================================
static void testE2()
{
    LD worst = 0.0L;
    int bitwise = 0, total = 0, shape_bad = 0, domain_bad = 0;
    RE::Params base; base.Z = 29; base.a_bohr = 2.0L; base.form = RE::kXalpha;
    ThAtomicPotential pot;
    RE::BuildPotential(base, pot);

    for(int l = 0; l <= 4; ++l){
        RE::Params p = base; p.final_state_l = l;
        const RE::Result r = RE::CalcWithPotential(p, pot);

        const LD lhs = r.R_inside.y.back(), rhs = r.R_outside.y.front();
        ++total;
        if(lhs == rhs) ++bitwise;
        worst = std::max(worst, std::fabs((lhs - rhs) / rhs));

        //  すべての曲線で横軸と縦軸の長さが揃っていること
        const RE::Curve *cs[8] = { &r.R_inside, &r.u_inside, &r.R_outside, &r.u_outside,
                                   &r.V_hartree, &r.wave, &r.free_wave, &r.asymptotic };
        for(int c = 0; c < 8; ++c){
            if(cs[c]->r_bohr.size() != cs[c]->y.size() || cs[c]->size() == 0) ++shape_bad;
        }
        //  wave と free_wave は同じ格子であること
        if(r.wave.r_bohr != r.free_wave.r_bohr) ++shape_bad;
        //  E6 球外の標本点はすべて r >= a であること
        for(std::size_t i = 0; i < r.R_outside.size(); ++i){
            if(r.R_outside.r_bohr[i] < p.a_bohr) ++domain_bad;
        }
        for(std::size_t i = 0; i < r.asymptotic.size(); ++i){
            if(r.asymptotic.r_bohr[i] < p.a_bohr) ++domain_bad;
        }
    }
    std::printf("      E2 bitwise equal %d/%d  worst relative = %.6Lg\n", bitwise, total, worst);
    std::printf("      E2 shape mismatches = %d  outside samples below a = %d\n",
                shape_bad, domain_bad);
    check(worst < 1.0e-18L, "E2a the amplitude is continuous at r = a");
    check(shape_bad == 0,   "E2b every curve has matching axes and wave shares the free grid");
    check(domain_bad == 0,  "E6a the outside samples never go below the muffin-tin radius");
}

// =====================================================================
//  E3 : 自由解
// =====================================================================
static void testE3()
{
    LD worst_d = 0.0L, worst_u = 0.0L;
    for(int l = 0; l <= 4; ++l){
        RE::Params p;
        p.Z = 0; p.form = RE::kCoulomb; p.final_state_l = l;
        p.a_bohr = 2.0L; p.Ek_eV = 100.0L; p.r_max_bohr = 10.0L;
        const RE::Result r = RE::Calc(p);

        LD scale = 0.0L;
        for(std::size_t i = 0; i < r.free_wave.size(); ++i)
            scale = std::max(scale, std::fabs(r.free_wave.y[i]));
        LD wu = 0.0L;
        for(std::size_t i = 0; i < r.wave.size(); ++i)
            wu = std::max(wu, std::fabs(r.wave.y[i] - r.free_wave.y[i]) / scale);

        std::printf("      E3 l=%d  delta = %+.4Le  max |u - r j_l| / max|r j_l| = %.4Le\n",
                    l, r.delta_rad, wu);
        worst_d = std::max(worst_d, std::fabs(r.delta_rad));
        worst_u = std::max(worst_u, wu);
    }
    check(worst_d < 1.0e-9L, "E3a a vanishing potential gives a vanishing phase shift");
    check(worst_u < 1.0e-9L, "E3b a vanishing potential gives u = r j_l over the whole range");
}

// =====================================================================
//  E4 : 漸近形への収束
// =====================================================================
static void testE4()
{
    RE::Params p; p.Z = 29; p.final_state_l = 1; p.Ek_eV = 100.0L;
    p.a_bohr = 2.0L; p.r_max_bohr = 400.0L; p.n_step_outside = 20000;
    const RE::Result r = RE::Calc(p);

    //  帯を倍にしながら |u - asymptotic| の最大を測る。O(1/r) なら比は2に近づく。
    const LD hi[4] = { 50.0L, 100.0L, 200.0L, 400.0L };
    LD w[4] = { 0.0L, 0.0L, 0.0L, 0.0L };
    for(int b = 0; b < 4; ++b){
        const LD lo = hi[b] * 0.5L;
        for(std::size_t i = 0; i < r.u_outside.size(); ++i){
            const LD rr = r.u_outside.r_bohr[i];
            if(rr < lo || rr > hi[b]) continue;
            w[b] = std::max(w[b], std::fabs(r.u_outside.y[i] - r.asymptotic.y[i]));
        }
    }
    std::printf("      E4 max|u - asym| = %.4Le %.4Le %.4Le %.4Le\n", w[0], w[1], w[2], w[3]);
    std::printf("      E4 ratios = %.4Lf %.4Lf %.4Lf\n", w[0]/w[1], w[1]/w[2], w[2]/w[3]);
    bool ok = true;
    for(int b = 0; b + 1 < 4; ++b){
        const LD ratio = w[b] / w[b+1];
        if(!(ratio > 1.8L && ratio < 2.2L)) ok = false;
    }
    check(ok, "E4a the difference from the asymptotic form decays as 1/r");
}

// =====================================================================
//  E5 : 節のずれ
// =====================================================================
static void testE5()
{
    RE::Params p; p.Z = 29; p.final_state_l = 1; p.Ek_eV = 100.0L;
    p.a_bohr = 2.0L; p.r_max_bohr = 200.0L; p.n_step_outside = 40000;
    const RE::Result r = RE::Calc(p);

    //  遠方の帯で u と free_wave の節を線形内挿で拾う。
    std::vector<LD> nu, nf;
    for(std::size_t i = 1; i < r.wave.size(); ++i){
        const LD ra = r.wave.r_bohr[i-1], rb = r.wave.r_bohr[i];
        if(ra < 100.0L) continue;
        if(r.wave.y[i-1] * r.wave.y[i] < 0.0L)
            nu.push_back(ra - r.wave.y[i-1] * (rb - ra) / (r.wave.y[i] - r.wave.y[i-1]));
        if(r.free_wave.y[i-1] * r.free_wave.y[i] < 0.0L)
            nf.push_back(ra - r.free_wave.y[i-1] * (rb - ra) / (r.free_wave.y[i] - r.free_wave.y[i-1]));
    }
    const LD want = r.delta_rad / r.k_bohr_inv;
    const std::size_t n = std::min(nu.size(), nf.size());
    LD worst = 0.0L;
    for(std::size_t i = 0; i < n; ++i) worst = std::max(worst, std::fabs((nf[i] - nu[i]) - want));

    std::printf("      E5 delta = %+.6Lf rad  k = %.6Lf  delta/k = %+.6Lf Bohr\n",
                r.delta_rad, r.k_bohr_inv, want);
    std::printf("      E5 nodes = %zu  worst |shift - delta/k| = %.4Le Bohr\n", n, worst);
    check(n >= 30,          "E5a enough nodes are found in the far region");
    check(worst < 1.0e-5L,  "E5b the node shift equals delta/k");

    //  free_wave を閉形式で独立に拘束する。節の位置だけを見る E5b は、振幅の
    //  取り違えも符号の反転も検出しない。位相シフトが無い場合の漸近形は
    //  sin(k r - l pi/2)/k なので、遠方でこれと比べる。
    const LD k = r.k_bohr_inv;
    LD worst_f = 0.0L, amp_f = 0.0L;
    for(std::size_t i = 0; i < r.free_wave.size(); ++i){
        const LD rr = r.free_wave.r_bohr[i];
        if(rr < 100.0L || rr > 200.0L) continue;
        const LD ref = std::sin(k * rr - 0.5L * kPi * (LD)p.final_state_l) / k;
        worst_f = std::max(worst_f, std::fabs(r.free_wave.y[i] - ref));
        amp_f   = std::max(amp_f,   std::fabs(r.free_wave.y[i]));
    }
    std::printf("      E5 free wave vs sin(kr - l pi/2)/k : max diff = %.4Le  amplitude = %.6Lf (1/k = %.6Lf)\n",
                worst_f, amp_f, 1.0L / k);
    check(worst_f < 5.0e-3L,
          "E5c the free wave matches sin(k r - l pi/2)/k in the far region");
    check(std::fabs(amp_f - 1.0L / k) / (1.0L / k) < 1.0e-2L,
          "E5d the free wave has the unit asymptotic amplitude 1/k");
}

// =====================================================================
//  E7 : ポテンシャルの領域外規約と内端
// =====================================================================
static void testE7()
{
    RE::Params p; p.Z = 29; p.a_bohr = 2.0L; p.final_state_l = 1; p.form = RE::kXalpha;
    const RE::Result r = RE::Calc(p);

    int outside_nonzero = 0, inside_zero = 0;
    LD rv_inner = 0.0L;
    for(std::size_t i = 0; i < r.V_hartree.size(); ++i){
        const LD rr = r.V_hartree.r_bohr[i];
        const LD v  = r.V_hartree.y[i];
        if(rr > p.a_bohr && v != 0.0L) ++outside_nonzero;
        if(rr < p.a_bohr && v == 0.0L) ++inside_zero;
    }
    rv_inner = r.V_hartree.r_bohr.front() * r.V_hartree.y.front();
    std::printf("      E7 V(r>a) nonzero = %d  V(r<a) zero = %d  rV at the inner end = %.6Lf\n",
                outside_nonzero, inside_zero, rv_inner);
    check(outside_nonzero == 0, "E7a V vanishes outside the muffin-tin radius");
    check(inside_zero == 0,     "E7b V does not vanish inside");
    check(std::fabs(rv_inner + 29.0L) / 29.0L < 1.0e-3L,
          "E7c r V approaches -Z at the inner end");
}

// =====================================================================
//  E8 : ポテンシャルの選択 (診断)
// =====================================================================
static void testE8()
{
    LD worst_same = 1.0e30L;
    std::printf("      E8 Cu, a = 2 Bohr, Ek = 100 eV\n");
    for(int l = 0; l <= 3; ++l){
        RE::Params px; px.Z = 29; px.final_state_l = l; px.form = RE::kXalpha;
        RE::Params pc = px; pc.form = RE::kCoulomb;
        const RE::Result rx = RE::Calc(px);
        const RE::Result rc = RE::Calc(pc);
        const LD d = std::fabs(rx.delta_rad - rc.delta_rad);
        std::printf("      E8 l=%d  Xalpha %+.9Lf  Coulomb %+.9Lf  diff %.4Le\n",
                    l, rx.delta_rad, rc.delta_rad, d);
        worst_same = std::min(worst_same, d);
    }
    check(worst_same > 1.0e-2L, "E8a the choice of the potential form changes the phase shift");
}

// =====================================================================
//  E9 : 引数検査
// =====================================================================
static void testE9()
{
    int thrown = 0, expected = 0;

    #define EXPECT_THROW(stmt) do{ ++expected; \
        try{ stmt; }catch(const std::invalid_argument &){ ++thrown; }catch(...){} }while(0)

    { RE::Params p; p.final_state_l = -1;      EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.Ek_eV = 0.0L;            EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.Ek_eV = -1.0L;           EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.r0_bohr = 0.0L;          EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.a_bohr = p.r0_bohr;      EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.r_max_bohr = p.a_bohr;   EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.n_step_inside = 0;       EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.n_step_outside = 0;      EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.alpha = -0.1L;           EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.alpha = 1.1L;            EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.Z = 0;                   EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.Z = 93;                  EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.form = RE::kCoulomb; p.Z = -1; EXPECT_THROW(RE::Validate(p)); }
    { RE::Params p; p.a_bohr = std::numeric_limits<LD>::quiet_NaN();
      EXPECT_THROW(RE::Validate(p)); }
    //  初期化していないポテンシャルを渡す
    { RE::Params p; ThAtomicPotential pot;     EXPECT_THROW(RE::CalcWithPotential(p, pot)); }
    //  Params と食い違うマフィンティン半径のポテンシャルを渡す
    { RE::Params p; p.form = RE::kCoulomb; p.Z = 1;
      ThAtomicPotential pot; pot.InitCoulomb(1, p.a_bohr * 1.5L, p.r0_bohr, 400);
      EXPECT_THROW(RE::CalcWithPotential(p, pot)); }
    #undef EXPECT_THROW

    //  kCoulomb では alpha を検査しない。Z = 0 も受理する。
    int accepted = 0;
    { RE::Params p; p.form = RE::kCoulomb; p.Z = 0; p.alpha = 5.0L;
      try{ RE::Validate(p); ++accepted; }catch(...){} }

    std::printf("      E9 expected = %d  thrown = %d  coulomb-accepted = %d\n",
                expected, thrown, accepted);
    check(thrown == expected, "E9a every invalid argument throws std::invalid_argument");
    check(accepted == 1,      "E9b kCoulomb ignores alpha and accepts Z = 0");
}

// =====================================================================
int main()
{
    testE1();
    testE2();
    testE3();
    testE4();
    testE5();
    testE7();
    testE8();
    testE9();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
