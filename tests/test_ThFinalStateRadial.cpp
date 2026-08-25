/*!
 * \file test_ThFinalStateRadial.cpp
 * \brief ThFinalStateRadial の受け入れ検査。ctest から実行する。
 *
 * 検査関数は10本である。check() の呼び出しはこれより多い。
 *
 *   E1 接続条件。球内の対数微分と球外解の対数微分が一致すること
 *   E2 振幅の連続性と曲線の整合
 *   E3 自由解。Z = 0 の切断クーロンで delta = 0、u = r j_l になること
 *   E4 漸近形への収束が O(1/r) であること
 *   E5 節のずれが delta/k に一致すること
 *   E7 ポテンシャルの領域外規約と内端の極限
 *   E8 ポテンシャルの選択が効くこと (診断)
 *   E9 引数検査
 *   E10 新規出力 (exp2i_delta、scale_inside、単位換算) の絶対値を固定する
 *   E11 r0 が数表の内端を下回るときの契約と、空の数表の拒否
 * [ORIG]  *   E11 r0 が数表の内端を下回るときの契約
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
 * E10 は S6 のレビューの major-1 を閉じるために S7a で加えた。E1 から E9 が触る
 * のは delta_rad、k_bohr_inv、4本の曲線だけで、exp2i_delta と scale_inside は
 * 1度も読まれていなかった。k についても、E1 から E9 が見ているのは実装と同じ k を
 * 共有した上での整合関係なので、k が一様に誤っていても全項目が通る。実際に
 * 換算定数を 27.2114 から 27.2 へ変える変異 (k に 2.5e-4 の誤り) が18項目を
 * 素通りした。E10 は3つとも、実装が使う経路を共有しない参照と突き合わせる。
 *
 * E11 は同じく major-2 を閉じるために加えた。r0_bohr が数表の内端を下回ると
 * GetPotential_hartree が先頭値を返し、グラフ2 が芯の内側で定数になる。
 *
 * Eigen と std のみに依存する (ThXalphaPotential 経由)。
 *
 * 終了コードは失敗0で0、それ以外で1である。
 */

#include "ThFinalStateRadial.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

typedef long double LD;
//  RE は ThFinalStateRadial の別名である。識別子は S7a の改名でも据え置いた。
namespace RE = ThFinalStateRadial;

static int g_fail = 0;
static void check(bool ok, const char *tag)
{
    std::printf("%s %s\n", ok ? "[ OK ]" : "[FAIL]", tag);
    if(!ok) ++g_fail;
}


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
    //  [S7a] 閾値を 1.0e-17 から 1.0e-16 へ広げた。
    //  旧閾値は実測 2.1956e-18 に対して余裕が 4.5 倍しか無く、S6 のレビューの
    //  nit-3 が偽陽性を懸念していた。実際、換算定数を CODATA 2018 へ揃えて k が
    //  相対 2.5e-7 動いただけで 5.85455e-18 へ 2.7 倍になった。余裕は 1.7 倍である。
    //
    //  この量の床は RK4 を n_step = 4000 回回した丸めの累積で決まる。乱歩的な
    //  積み上がりを取れば sqrt(4000) * eps = 6.9e-18 で、実測はこの水準にある。
    //  1.0e-16 はこれに対して 17 倍の余裕であり、条件を少し動かしても落ちない。
    //
    //  旧閾値は k を 1% 変える変異 (4.3e-17) を副次的に捕まえていたが、これは
    //  k を拘束した結果ではなく余裕が小さかったことの副作用である (0.02% の
    //  変異は旧閾値でも通った) 。k の絶対値は S7a で加えた E10c が押さえる。
    check(worst < 1.0e-16L,
          "E1b the inside log derivative matches the outside solution at r = a");
// [ORIG]     check(worst < 1.0e-17L,
// [ORIG]           "E1b the inside log derivative matches the outside solution at r = a");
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
        const LD ref = std::sin(k * rr - 0.5L * cnst::pi * (LD)p.final_state_l) / k;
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
//  E10 : 新規出力の絶対値を固定する (S6 major-1)
// =====================================================================
static void testE10()
{
    const int Zs[3] = { 1, 29, 79 };
    const LD  as[2] = { 1.2L, 2.5L };
    const int ls[4] = { 0, 1, 2, 4 };
    const LD  Es[2] = { 20.0L, 500.0L };

    //  --- E10a : exp2i_delta を Hankel 形の別経路と突き合わせる ---
    //  実装は std::polar(1, 2 delta) で作る。係数2を1に落としても絶対値は1のままな
    //  ので、絶対値の検査には検出力が無い。ComputeExp2iDeltaAtL は N と D から
    //  -conj(N + iD)/(N + iD) を組むので、経路を共有しない。
    LD worst_e = 0.0L;
    int n_e = 0;
    //  --- E10b : scale_inside の値と適用を別々に固定する ---
    LD worst_v = 0.0L, worst_a = 0.0L;
    int n_b = 0, bitwise_b = 0;

    for(int zi = 0; zi < 3; ++zi)
    for(int ai = 0; ai < 2; ++ai){
        RE::Params base;
        base.Z = Zs[zi]; base.a_bohr = as[ai]; base.form = RE::kXalpha;
        ThAtomicPotential pot;
        RE::BuildPotential(base, pot);

        for(int li = 0; li < 4; ++li){
            for(int ei = 0; ei < 2; ++ei){
                RE::Params p = base;
                p.final_state_l = ls[li];
                p.Ek_eV         = Es[ei];
                const RE::Result r = RE::CalcWithPotential(p, pot);

                ThPhaseShift ps;
                const std::complex<LD> ref =
                    ps.ComputeExp2iDeltaAtL(pot, p.final_state_l, r.k_bohr_inv,
                                            p.r0_bohr, p.n_step_inside, false);
                worst_e = std::max(worst_e, std::abs(r.exp2i_delta - ref));
                ++n_e;
            }

            //  値の照合。R_out(a) を delta と k から閉形式で組み、球内の生の解で割る。
            //  Result::R_outside を経由しないので、報告値だけを変える変異を捕まえる。
            RE::Params p = base;
            p.final_state_l = ls[li];
            const RE::Result r = RE::CalcWithPotential(p, pot);

            ThPhaseShift ps2;
            ps2.ComputePhaseShiftAtL(pot, p.final_state_l, r.k_bohr_inv,
                                     p.r0_bohr, p.n_step_inside, true);
            const ThPhaseShift::Profile &pf = ps2.GetProfile();
            const LD x_a   = pf.ln_r.back();
            const LD R_raw = std::exp((LD)p.final_state_l * x_a) * pf.L.back();

            std::vector<LD> jb, yb;
            const LD ka = r.k_bohr_inv * p.a_bohr;
            ThBessel::sf_sph_bessel (p.final_state_l, ka, jb);
            ThBessel::sf_sph_neumann(p.final_state_l, ka, yb);
            const std::size_t L = (std::size_t)p.final_state_l;
            const LD R_out = std::cos(r.delta_rad) * jb[L] - std::sin(r.delta_rad) * yb[L];
            const LD want  = R_out / R_raw;
            worst_v = std::max(worst_v, std::fabs((r.scale_inside - want) / want));

            //  適用の照合。報告値が実際に球内解へ掛かっていること。
            const LD applied = r.scale_inside * R_raw;
            if(applied == r.R_inside.y.back()) ++bitwise_b;
            worst_a = std::max(worst_a,
                               std::fabs((applied - r.R_inside.y.back()) / r.R_inside.y.back()));
            ++n_b;
        }
    }
    std::printf("      E10a cases = %d  worst |exp2i_delta - Hankel| = %.6Le\n", n_e, worst_e);
    std::printf("      E10b cases = %d  worst value rel = %.6Le  worst applied rel = %.6Le"
                "  bitwise %d/%d\n", n_b, worst_v, worst_a, bitwise_b, n_b);
    check(worst_e < 1.0e-17L, "E10a exp2i_delta agrees with the Hankel form (independent path)");
    check(worst_v < 1.0e-18L, "E10b1 scale_inside equals R_out(a)/R_in_raw(a) built in closed form");
    check(worst_a < 1.0e-18L, "E10b2 the reported scale is the one applied to the inside curves");

    //  --- E10c : 単位換算の絶対値 ---
    //  E1 から E9 は実装と同じ k を共有した上での整合関係しか見ないので、k が一様に
    //  誤っていても通る。ここだけが k の値そのものを外から拘束する。
    //  参照はこの検査の中に書いた数値リテラルであり、PhysicalConst.h を引かない。
    const LD hartree_ref = 27.211386245988L;    // CODATA 2018
    const LD bohr_ref    = 0.529177210903L;     // CODATA 2018
    const LD k100_ref    = 2.71106334030228773749L;   // sqrt(2 * 100 / 27.211386245988)

    RE::Params pk;
    pk.Z = 29; pk.a_bohr = 2.0L; pk.final_state_l = 1; pk.Ek_eV = 100.0L;
    const RE::Result rk = RE::Calc(pk);
    RE::Params pk4 = pk; pk4.Ek_eV = 400.0L;
    const RE::Result rk4 = RE::Calc(pk4);

    const LD dk    = std::fabs((rk.k_bohr_inv - k100_ref) / k100_ref);
    const LD ratio = rk4.k_bohr_inv / rk.k_bohr_inv;

    std::printf("      E10c hartree_to_ev = %.21Lg  bohr_to_angst = %.21Lg\n",
                cnst::hartree_to_ev, cnst::bohr_to_angst);
    std::printf("      E10c k(100 eV) = %.21Lg  rel diff from the literal = %.6Le\n",
                rk.k_bohr_inv, dk);
    std::printf("      E10c k(400)/k(100) = %.21Lg\n", ratio);
    check(cnst::hartree_to_ev == hartree_ref, "E10c1 cnst::hartree_to_ev is the CODATA 2018 value");
    check(cnst::bohr_to_angst == bohr_ref, "E10c2 cnst::bohr_to_angst is the CODATA 2018 value");
    check(dk < 1.0e-18L,                "E10c3 k(100 eV) matches sqrt(2 Ek / Hartree) in absolute value");
    check(std::fabs(ratio - 2.0L) < 1.0e-18L,
          "E10c4 k scales as sqrt(Ek), independent of the conversion constant");
}

// =====================================================================
//  E11 : r0 が数表の内端を下回るときの契約 (S6 major-2)
// =====================================================================
static void testE11()
{
    int thrown = 0, accepted = 0, wrong_type = 0;

    //  E11a  kXalpha で内端 (kScfRMinBohr = 1e-6 Bohr) を下回ると送出する
    try{
        RE::Params p;
        p.Z = 29; p.a_bohr = 2.0L; p.final_state_l = 1; p.form = RE::kXalpha;
        p.r0_bohr = 1.0e-7L;
        RE::Calc(p);
    }catch(const std::invalid_argument &){ ++thrown; }
     catch(const std::exception &){ ++wrong_type; }

    //  E11b  境界ちょうどは受理する。ln の丸めが経路によって 1 ulp ずれるので、
    //  余裕を持たない比較では誤発火する。
    try{
        RE::Params p;
        p.Z = 29; p.a_bohr = 2.0L; p.final_state_l = 1; p.form = RE::kXalpha;
        p.r0_bohr = RE::kScfRMinBohr;
        const RE::Result r = RE::Calc(p);
        const LD rV = r.V_hartree.r_bohr.front() * r.V_hartree.y.front();
        std::printf("      E11b r0 = kScfRMinBohr accepted, rV(r0) = %.6Lf\n", rV);
        //  内端で rV が -Z に近いこと。定数へ張り付いていれば大きく外れる。
        if(std::fabs(rV + 29.0L) < 1.0e-2L) ++accepted;
    }catch(const std::exception &e){
        std::printf("      E11b unexpected throw: %s\n", e.what());
    }

    //  E11c  kCoulomb は InitCoulomb が r0 から格子を張るので制約にならない
    try{
        RE::Params p;
        p.Z = 29; p.a_bohr = 2.0L; p.final_state_l = 1; p.form = RE::kCoulomb;
        p.r0_bohr = 1.0e-9L;
        const RE::Result r = RE::Calc(p);
        const LD rV = r.V_hartree.r_bohr.front() * r.V_hartree.y.front();
        std::printf("      E11c kCoulomb r0 = 1e-9 accepted, rV(r0) = %.6Lf\n", rV);
        if(std::fabs(rV + 29.0L) < 1.0e-6L) ++accepted;
    }catch(const std::exception &e){
        std::printf("      E11c unexpected throw: %s\n", e.what());
    }

    //  E11d  外部が用意した pot と食い違う r0 を CalcWithPotential へ渡すと送出する。
    //  kCoulomb の格子を r0 = 1e-4 で張り、より内側の 1e-6 を要求する。
    try{
        RE::Params build;
        build.Z = 29; build.a_bohr = 2.0L; build.final_state_l = 1;
        build.form = RE::kCoulomb; build.r0_bohr = 1.0e-4L;
        ThAtomicPotential pot;
        RE::BuildPotential(build, pot);
        RE::Params ask = build; ask.r0_bohr = 1.0e-6L;
        RE::CalcWithPotential(ask, pot);
    }catch(const std::invalid_argument &){ ++thrown; }
     catch(const std::exception &){ ++wrong_type; }

    //  E11e  [S7c] 数表が空のポテンシャルを渡すと送出する。ln_r_bohr_ は public
    //  なので、スプラインが構築済みのまま数表だけを空にする状態を外から作れる。
    //  検査が無いと front() が空の vector を引く未定義動作になる。
    int empty_thrown = 0, empty_wrong = 0;
    try{
        RE::Params build;
        build.Z = 29; build.a_bohr = 2.0L; build.final_state_l = 1;
        build.form = RE::kCoulomb; build.r0_bohr = 1.0e-4L;
        ThAtomicPotential pot;
        RE::BuildPotential(build, pot);
        pot.ln_r_bohr_.clear();
        RE::CalcWithPotential(build, pot);
    }catch(const std::invalid_argument &){ ++empty_thrown; }
     catch(const std::exception &){ ++empty_wrong; }

    std::printf("      E11 thrown = %d  accepted = %d  wrong type = %d"
                "  empty thrown = %d  empty wrong = %d\n",
                thrown, accepted, wrong_type, empty_thrown, empty_wrong);
// [ORIG]     std::printf("      E11 thrown = %d  accepted = %d  wrong type = %d\n",
// [ORIG]                 thrown, accepted, wrong_type);
    check(thrown == 2 && wrong_type == 0,
          "E11a r0 inside the grid throws std::invalid_argument (Calc and CalcWithPotential)");
    check(accepted == 2,
          "E11b the boundary and the kCoulomb path are accepted and keep rV = -Z");
    check(empty_thrown == 1 && empty_wrong == 0,
          "E11c an empty potential table throws instead of reading front() of an empty vector");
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
    testE10();
    testE11();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
