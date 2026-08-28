/*!
 * \file test_ThRadialWaveFunction.cpp
 * \brief ThRadialWaveFunction の受け入れ検査。ctest から実行する。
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
 *   B   始状態 (束縛状態) 。SolveBound の詰め直しと格子の一致 (S7i)
 *   C   双極子選択則 |l' - l| = 1 と 0 <= l < n (S7i)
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

#include "ThRadialWaveFunction.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

typedef long double LD;
//  RW は ThRadialWaveFunction の別名である。
namespace RW = ThRadialWaveFunction;

static int g_fail = 0;
static void check(bool ok, const char *tag)
{
    std::printf("%s %s\n", ok ? "[ OK ]" : "[FAIL]", tag);
    if(!ok) ++g_fail;
}

// =====================================================================
//  S7i で入った2つの変更への対応
// =====================================================================
//  [S7i] ThFinalStateRadial::Calc は廃止された。BuildPotential と SolveContinuum
//  を続けて呼ぶだけの入口なので、検査側に同じものを置く。
static RW::ContinuumResult LocalCalc(const RW::Params &p)
{
    ThAtomicPotential pot;
    RW::BuildPotential(p, pot);
    return RW::SolveContinuum(p, pot);
}

//  [S7i] ContinuumResult は球内と球外を繋いだ u (旧 wave) を返さなくなった。
//  検査側で作る。r = a は両者に現れるので球外側の先頭を落とす。旧実装の
//  連結の規則と同じである。
static RW::Curve ConcatU(const RW::ContinuumResult &r)
{
    RW::Curve c;
    c.r_bohr = r.u_inside.r_bohr;
    c.y      = r.u_inside.y;
    const int no = (int)r.u_outside.size();
    for(int i = 1; i < no; ++i){
        const std::size_t s = (std::size_t)i;
        c.r_bohr.push_back(r.u_outside.r_bohr[s]);
        c.y.push_back(r.u_outside.y[s]);
    }
    return c;
}

//  [S7i] 双極子選択則 |l' - l| = 1 が Validate に入った。l' を動かすたびに始状態の
//  l を合わせる。l' - 1 を基本とし、l' = 0 のときだけ l = 1 を採る。
//  n は l < n を満たす最小値とする。束縛するかどうかは連続状態の検査に無関係で、
//  Validate が見るのは 0 <= l < n だけである。
static void SetChannel(RW::Params &p, int lp)
{
    p.final_state_l = lp;
    p.initial_l     = (lp > 0) ? (lp - 1) : 1;
    p.initial_n     = p.initial_l + 1;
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
            RW::Params base;
            base.Z = Zs[zi]; base.a_bohr = as[ai]; base.form = RW::xalpha;
            ThAtomicPotential pot;
            RW::BuildPotential(base, pot);
            for(int li = 0; li < 4; ++li){
                for(int ei = 0; ei < 2; ++ei){
                    RW::Params p = base;
                    SetChannel(p, ls[li]);
                    p.Ek_eV = Es[ei];
                    const RW::ContinuumResult r = RW::SolveContinuum(p, pot);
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
    RW::Params base; base.Z = 29; base.a_bohr = 2.0L; base.form = RW::xalpha;
    ThAtomicPotential pot;
    RW::BuildPotential(base, pot);

    for(int l = 0; l <= 4; ++l){
        RW::Params p = base; SetChannel(p, l);
        const RW::ContinuumResult r = RW::SolveContinuum(p, pot);

        const LD lhs = r.R_inside.y.back(), rhs = r.R_outside.y.front();
        ++total;
        if(lhs == rhs) ++bitwise;
        worst = std::max(worst, std::fabs((lhs - rhs) / rhs));

        //  すべての曲線で横軸と縦軸の長さが揃っていること
        //  [S7i] wave が ContinuumResult から外れたので7本になった。
        const RW::Curve *cs[7] = { &r.R_inside, &r.u_inside, &r.R_outside, &r.u_outside,
                                   &r.V_hartree, &r.free_wave, &r.asymptotic };
        for(int c = 0; c < 7; ++c){
            if(cs[c]->r_bohr.size() != cs[c]->y.size() || cs[c]->size() == 0) ++shape_bad;
        }
        //  [S7i] 球内と球外を繋いだ u と free_wave は同じ格子であること。
        //  旧実装が wave として返していた格子を検査側で組み直して照合する。
        if(ConcatU(r).r_bohr != r.free_wave.r_bohr) ++shape_bad;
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
        RW::Params p;
        p.Z = 0; p.form = RW::coulomb; SetChannel(p, l);
        p.a_bohr = 2.0L; p.Ek_eV = 100.0L; p.r_max_bohr = 10.0L;
        const RW::ContinuumResult r = LocalCalc(p);

        LD scale = 0.0L;
        for(std::size_t i = 0; i < r.free_wave.size(); ++i)
            scale = std::max(scale, std::fabs(r.free_wave.y[i]));
        const RW::Curve wv = ConcatU(r);
        LD wu = 0.0L;
        for(std::size_t i = 0; i < wv.size(); ++i)
            wu = std::max(wu, std::fabs(wv.y[i] - r.free_wave.y[i]) / scale);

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
    RW::Params p; p.Z = 29; SetChannel(p, 1); p.Ek_eV = 100.0L;
    p.a_bohr = 2.0L; p.r_max_bohr = 400.0L; p.n_step_outside = 20000;
    const RW::ContinuumResult r = LocalCalc(p);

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
    RW::Params p; p.Z = 29; SetChannel(p, 1); p.Ek_eV = 100.0L;
    p.a_bohr = 2.0L; p.r_max_bohr = 200.0L; p.n_step_outside = 40000;
    const RW::ContinuumResult r = LocalCalc(p);

    //  遠方の帯で u と free_wave の節を線形内挿で拾う。
    const RW::Curve wv = ConcatU(r);
    std::vector<LD> nu, nf;
    for(std::size_t i = 1; i < wv.size(); ++i){
        const LD ra = wv.r_bohr[i-1], rb = wv.r_bohr[i];
        if(ra < 100.0L) continue;
        if(wv.y[i-1] * wv.y[i] < 0.0L)
            nu.push_back(ra - wv.y[i-1] * (rb - ra) / (wv.y[i] - wv.y[i-1]));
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
    RW::Params p; p.Z = 29; p.a_bohr = 2.0L; SetChannel(p, 1); p.form = RW::xalpha;
    const RW::ContinuumResult r = LocalCalc(p);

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
        RW::Params px; px.Z = 29; SetChannel(px, l); px.form = RW::xalpha;
        RW::Params pc = px; pc.form = RW::coulomb;
        const RW::ContinuumResult rx = LocalCalc(px);
        const RW::ContinuumResult rc = LocalCalc(pc);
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

    //  [S7j] final_state_l と Ek_eV は ValidateContinuum が見る。
    { RW::Params p; p.final_state_l = -1;      EXPECT_THROW(RW::ValidateContinuum(p)); }
    { RW::Params p; p.Ek_eV = 0.0L;            EXPECT_THROW(RW::ValidateContinuum(p)); }
    { RW::Params p; p.Ek_eV = -1.0L;           EXPECT_THROW(RW::ValidateContinuum(p)); }
    { RW::Params p; p.Ek_eV = std::numeric_limits<LD>::quiet_NaN();
      EXPECT_THROW(RW::ValidateContinuum(p)); }
// [ORIG]     { RW::Params p; p.final_state_l = -1;      EXPECT_THROW(RW::Validate(p)); }
// [ORIG]     { RW::Params p; p.Ek_eV = 0.0L;            EXPECT_THROW(RW::Validate(p)); }
// [ORIG]     { RW::Params p; p.Ek_eV = -1.0L;           EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.r0_bohr = 0.0L;          EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.a_bohr = p.r0_bohr;      EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.r_max_bohr = p.a_bohr;   EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.n_step_inside = 0;       EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.n_step_outside = 0;      EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.alpha = -0.1L;           EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.alpha = 1.1L;            EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.Z = 0;                   EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.Z = 93;                  EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.form = RW::coulomb; p.Z = -1; EXPECT_THROW(RW::Validate(p)); }
    { RW::Params p; p.a_bohr = std::numeric_limits<LD>::quiet_NaN();
      EXPECT_THROW(RW::Validate(p)); }
    //  初期化していないポテンシャルを渡す
    { RW::Params p; ThAtomicPotential pot;     EXPECT_THROW(RW::SolveContinuum(p, pot)); }
    //  Params と食い違うマフィンティン半径のポテンシャルを渡す
    { RW::Params p; p.form = RW::coulomb; p.Z = 1;
      ThAtomicPotential pot; pot.InitCoulomb(1, p.a_bohr * 1.5L, p.r0_bohr, 400);
      EXPECT_THROW(RW::SolveContinuum(p, pot)); }
    #undef EXPECT_THROW

    //  coulomb では alpha を検査しない。Z = 0 も受理する。
    int accepted = 0;
    { RW::Params p; p.form = RW::coulomb; p.Z = 0; p.alpha = 5.0L;
      try{ RW::Validate(p); ++accepted; }catch(...){} }

    std::printf("      E9 expected = %d  thrown = %d  coulomb-accepted = %d\n",
                expected, thrown, accepted);
    check(thrown == expected, "E9a every invalid argument throws std::invalid_argument");
    check(accepted == 1,      "E9b coulomb ignores alpha and accepts Z = 0");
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
        RW::Params base;
        base.Z = Zs[zi]; base.a_bohr = as[ai]; base.form = RW::xalpha;
        ThAtomicPotential pot;
        RW::BuildPotential(base, pot);

        for(int li = 0; li < 4; ++li){
            for(int ei = 0; ei < 2; ++ei){
                RW::Params p = base;
                SetChannel(p, ls[li]);
                p.Ek_eV         = Es[ei];
                const RW::ContinuumResult r = RW::SolveContinuum(p, pot);

                ThPhaseShift ps;
                const std::complex<LD> ref =
                    ps.ComputeExp2iDeltaAtL(pot, p.final_state_l, r.k_bohr_inv,
                                            p.r0_bohr, p.n_step_inside, false);
                worst_e = std::max(worst_e, std::abs(r.exp2i_delta - ref));
                ++n_e;
            }

            //  値の照合。R_out(a) を delta と k から閉形式で組み、球内の生の解で割る。
            //  Result::R_outside を経由しないので、報告値だけを変える変異を捕まえる。
            RW::Params p = base;
            SetChannel(p, ls[li]);
            const RW::ContinuumResult r = RW::SolveContinuum(p, pot);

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

    RW::Params pk;
    pk.Z = 29; pk.a_bohr = 2.0L; SetChannel(pk, 1); pk.Ek_eV = 100.0L;
    const RW::ContinuumResult rk = LocalCalc(pk);
    RW::Params pk4 = pk; pk4.Ek_eV = 400.0L;
    const RW::ContinuumResult rk4 = LocalCalc(pk4);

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

    //  E11a  xalpha で内端 (scf_r_min_bohr = 1e-6 Bohr) を下回ると送出する
    try{
        RW::Params p;
        p.Z = 29; p.a_bohr = 2.0L; SetChannel(p, 1); p.form = RW::xalpha;
        p.r0_bohr = 1.0e-7L;
        LocalCalc(p);
    }catch(const std::invalid_argument &){ ++thrown; }
     catch(const std::exception &){ ++wrong_type; }

    //  E11b  境界ちょうどは受理する。ln の丸めが経路によって 1 ulp ずれるので、
    //  余裕を持たない比較では誤発火する。
    try{
        RW::Params p;
        p.Z = 29; p.a_bohr = 2.0L; SetChannel(p, 1); p.form = RW::xalpha;
        p.r0_bohr = RW::scf_r_min_bohr;
        const RW::ContinuumResult r = LocalCalc(p);
        const LD rV = r.V_hartree.r_bohr.front() * r.V_hartree.y.front();
        std::printf("      E11b r0 = scf_r_min_bohr accepted, rV(r0) = %.6Lf\n", rV);
        //  内端で rV が -Z に近いこと。定数へ張り付いていれば大きく外れる。
        if(std::fabs(rV + 29.0L) < 1.0e-2L) ++accepted;
    }catch(const std::exception &e){
        std::printf("      E11b unexpected throw: %s\n", e.what());
    }

    //  E11c  coulomb は InitCoulomb が r0 から格子を張るので制約にならない
    try{
        RW::Params p;
        p.Z = 29; p.a_bohr = 2.0L; SetChannel(p, 1); p.form = RW::coulomb;
        p.r0_bohr = 1.0e-9L;
        const RW::ContinuumResult r = LocalCalc(p);
        const LD rV = r.V_hartree.r_bohr.front() * r.V_hartree.y.front();
        std::printf("      E11c coulomb r0 = 1e-9 accepted, rV(r0) = %.6Lf\n", rV);
        if(std::fabs(rV + 29.0L) < 1.0e-6L) ++accepted;
    }catch(const std::exception &e){
        std::printf("      E11c unexpected throw: %s\n", e.what());
    }

    //  E11d  外部が用意した pot と食い違う r0 を CalcWithPotential へ渡すと送出する。
    //  coulomb の格子を r0 = 1e-4 で張り、より内側の 1e-6 を要求する。
    try{
        RW::Params build;
        build.Z = 29; build.a_bohr = 2.0L; SetChannel(build, 1);
        build.form = RW::coulomb; build.r0_bohr = 1.0e-4L;
        ThAtomicPotential pot;
        RW::BuildPotential(build, pot);
        RW::Params ask = build; ask.r0_bohr = 1.0e-6L;
        RW::SolveContinuum(ask, pot);
    }catch(const std::invalid_argument &){ ++thrown; }
     catch(const std::exception &){ ++wrong_type; }

    //  E11e  [S7c] 数表が空のポテンシャルを渡すと送出する。ln_r_bohr_ は public
    //  なので、スプラインが構築済みのまま数表だけを空にする状態を外から作れる。
    //  検査が無いと front() が空の vector を引く未定義動作になる。
    int empty_thrown = 0, empty_wrong = 0;
    try{
        RW::Params build;
        build.Z = 29; build.a_bohr = 2.0L; SetChannel(build, 1);
        build.form = RW::coulomb; build.r0_bohr = 1.0e-4L;
        ThAtomicPotential pot;
        RW::BuildPotential(build, pot);
        pot.ln_r_bohr_.clear();
        RW::SolveContinuum(build, pot);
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
          "E11b the boundary and the coulomb path are accepted and keep rV = -Z");
    check(empty_thrown == 1 && empty_wrong == 0,
          "E11c an empty potential table throws instead of reading front() of an empty vector");
}


// =====================================================================
//  B 始状態 (束縛状態) と遷移チャネル。S7i で追加した
// =====================================================================
//  SolveBound は ThRadialBoundState::Solve へ委譲するだけなので、固有値の絶対精度は
//  同ソルバの検査 (test_ThRadialBoundState、9項目) が受け持つ。ここで見るのは
//  委譲の結果を BoundResult へ正しく詰め直しているかと、終状態と同じ場を見て
//  いるかである。
static void testB()
{
    RW::Params p;                       //  Cu、xalpha、n = 3、l = 2、l' = 1
    ThAtomicPotential pot;
    RW::BuildPotential(p, pot);
    const RW::BoundResult b = RW::SolveBound(p, pot);

    check(b.converged, "B1a the Cu 3d level converges in the self-consistent Xalpha field");
    check(b.eps_hartree < 0.0L, "B1b the eigenvalue is negative, i.e. the level is bound");
    check(b.nodes == p.initial_n - p.initial_l - 1,
          "B1c the node count of u equals n - l - 1");
    std::printf("      B1 n=%d l=%d  eps = %.9Lf Hartree  nodes = %d\n",
                p.initial_n, p.initial_l, b.eps_hartree, b.nodes);

    //  格子はポテンシャルの数表そのものであること。
    //  [S7j] 「終状態と同じ場を見ていることの機械的な確認である」という注釈を外した。
    //  格子が一致することと、場が一致することは別である。場については B5 で見る。
// [ORIG]     //  格子はポテンシャルの数表そのものであること。終状態と同じ場を見ている
// [ORIG]     //  ことの機械的な確認である。
    check(b.R.size() == pot.r_bohr_.size() && b.u.size() == pot.r_bohr_.size(),
          "B2a the bound-state grid is the potential table itself");
    int grid_bad = 0;
    for(std::size_t i = 0; i < b.R.size(); ++i){
        if(b.R.r_bohr[i] != pot.r_bohr_[i]) ++grid_bad;
        if(b.u.r_bohr[i] != pot.r_bohr_[i]) ++grid_bad;
    }
    check(grid_bad == 0, "B2b every abscissa equals the corresponding potential abscissa");

    //  R = u / r が全ビットで成り立つこと。
    int ru_bad = 0;
    for(std::size_t i = 0; i < b.R.size(); ++i){
        if(b.R.y[i] != b.u.y[i] / b.u.r_bohr[i]) ++ru_bad;
    }
    check(ru_bad == 0, "B2c R equals u / r bit for bit");

    //  規格化。ThRadialBoundState は Integral[u^2 dr] = 1 で返す。
    //  対数格子なので Integral[u^2 r dx] を台形則で積む。
    LD norm = 0.0L;
    for(std::size_t i = 1; i < b.u.size(); ++i){
        const LD dr = b.u.r_bohr[i] - b.u.r_bohr[i-1];
        norm += 0.5L * (b.u.y[i] * b.u.y[i] + b.u.y[i-1] * b.u.y[i-1]) * dr;
    }
    check(std::fabs(norm - 1.0L) < 1.0e-3L,
          "B2d the trapezoid of u^2 dr is 1 to within 1e-3");
    std::printf("      B2 Integral[u^2 dr] = %.9Lf\n", norm);

    //  節の数が n - l - 1 に一致することを複数の準位で見る。
    const int nl[][2] = { {1,0}, {2,0}, {2,1}, {3,0}, {4,0} };
    int node_bad = 0;
    int conv_bad = 0;
    for(int i = 0; i < 5; ++i){
        RW::Params q = p;
        q.initial_n = nl[i][0];
        q.initial_l = nl[i][1];
        q.final_state_l = (nl[i][1] == 0) ? 1 : nl[i][1] - 1;
        const RW::BoundResult c = RW::SolveBound(q, pot);
        if(!c.converged) ++conv_bad;
        if(c.nodes != q.initial_n - q.initial_l - 1) ++node_bad;
    }
    check(conv_bad == 0, "B3a the 1s, 2s, 2p, 3s and 4s levels all converge");
    check(node_bad == 0, "B3b every node count equals n - l - 1");

    //  未初期化のポテンシャルは送出すること。
    {
        ThAtomicPotential empty;
        bool thrown = false;
        try{ RW::SolveBound(p, empty); }
        catch(const std::invalid_argument &){ thrown = true; }
        catch(...){}
        check(thrown, "B4a an uninitialised potential throws instead of reading an empty table");
    }

    //  [S7j] 入口検査を SolveContinuum と同じ水準に揃えたこと。S7i のレビューの
    //  minor-5 による。ポテンシャルの配列の長さが食い違う場合と、a_bohr が
    //  Params と食い違う場合を送出する。
    {
        ThAtomicPotential broken = pot;
        broken.V_hartree_.pop_back();          //  長さだけを崩す
        bool thrown = false;
        try{ RW::SolveBound(p, broken); }
        catch(const std::invalid_argument &){ thrown = true; }
        catch(...){}
        check(thrown, "B4b inconsistent array lengths in the potential throw");
    }
    {
        RW::Params q = p; q.a_bohr = p.a_bohr * 1.5L;
        bool thrown = false;
        try{ RW::SolveBound(q, pot); }
        catch(const std::invalid_argument &){ thrown = true; }
        catch(...){}
        check(thrown, "B4c a_bohr differing from the potential throws");
    }
    {
        RW::Params q = p; q.initial_n = 2; q.initial_l = 2;   //  l >= n
        bool thrown = false;
        try{ RW::SolveBound(q, pot); }
        catch(const std::invalid_argument &){ thrown = true; }
        catch(...){}
        check(thrown, "B4d SolveBound rejects l >= n before running the solver");
    }
}

// =====================================================================
//  B5 始状態と終状態が同じ場を見ること。S7j で追加した
// =====================================================================
//  S7i は SolveBound が数表 pot.V_hartree_ をそのまま Numerov 法へ渡しており、
//  マフィンティンの打ち切りを受けていなかった。連続状態は ThPhaseShift を通じて
//  GetPotential_hartree を呼ぶので打ち切り後の場を見ており、両者が別の場を見て
//  いた。S7i のレビューの major-1 である。
//
//  ここで見るのは次の3点である。いずれも旧実装へ戻すと落ちる。
//
//    B5a  r > a の格子点で、始状態が見た V が厳密に 0 であること
//    B5b  打ち切り前の数表で解いた固有値と一致しないこと
//    B5c  a_bohr を変えると固有値が動くこと
//
//  B5c が要である。旧実装では数表が a に依存しないので、a を変えても固有値は
//  1ビットも動かなかった。
static void testB5()
{
    RW::Params p;                       //  Cu、xalpha、n = 3、l = 2
    ThAtomicPotential pot;
    RW::BuildPotential(p, pot);
    const RW::BoundResult b = RW::SolveBound(p, pot);

    //  B5a  始状態が渡された V は SampleV 経由であり、r > a で 0 である。
    const RW::Curve v = RW::SampleV(pot, pot.r_bohr_);
    int beyond = 0, nonzero = 0, inside_bad = 0;
    for(std::size_t i = 0; i < v.y.size(); ++i){
        if(v.r_bohr[i] > pot.a_bohr_){
            ++beyond;
            if(v.y[i] != 0.0L) ++nonzero;
        }else{
            if(v.y[i] != pot.GetPotential_hartree(v.r_bohr[i])) ++inside_bad;
        }
    }
    check(beyond > 0 && nonzero == 0 && inside_bad == 0,
          "B5a the field handed to the bound solver is zero beyond a and the table inside");
    std::printf("      B5a grid points with r > a : %d,  non-zero among them : %d\n",
                beyond, nonzero);

    //  B5b  打ち切り前の数表で解いたものとは違うこと。
    const ThRadialBoundState::Level raw =
        ThRadialBoundState::Solve(pot.ln_r_bohr_, pot.V_hartree_,
                                  p.initial_n, p.initial_l);
    check(raw.converged && b.eps_hartree != raw.eps_hartree,
          "B5b the eigenvalue differs from the one obtained with the untruncated table");
    std::printf("      B5b truncated = %.12Lf  untruncated = %.12Lf  difference = %.6Lg Hartree\n",
                b.eps_hartree, raw.eps_hartree, b.eps_hartree - raw.eps_hartree);

    //  B5b'  SampleV を渡した Numerov 法と全ビットで一致すること。
    const ThRadialBoundState::Level same =
        ThRadialBoundState::Solve(pot.ln_r_bohr_, v.y, p.initial_n, p.initial_l);
    check(same.converged && b.eps_hartree == same.eps_hartree,
          "B5c SolveBound equals a direct Numerov call on the sampled field, bit for bit");

    //  B5d  a を変えると固有値が動くこと。旧実装では動かなかった。
    RW::Params q = p;
    q.a_bohr = 3.0L;
    ThAtomicPotential potq;
    RW::BuildPotential(q, potq);
    const RW::BoundResult bq = RW::SolveBound(q, potq);
    check(bq.converged && bq.eps_hartree != b.eps_hartree,
          "B5d the eigenvalue responds to the muffin-tin radius");
    std::printf("      B5d a = %.1Lf : %.12Lf   a = %.1Lf : %.12Lf Hartree\n",
                p.a_bohr, b.eps_hartree, q.a_bohr, bq.eps_hartree);

    //  B5e  数表そのものは a に依存しないこと。動くのは打ち切りだけである。
    int table_bad = 0;
    if(pot.V_hartree_.size() != potq.V_hartree_.size()){
        table_bad = 1;
    }else{
        for(std::size_t i = 0; i < pot.V_hartree_.size(); ++i){
            if(pot.V_hartree_[i] != potq.V_hartree_[i]) ++table_bad;
        }
    }
    check(table_bad == 0,
          "B5e the SCF table itself does not depend on a, so B5d isolates the truncation");
}

// =====================================================================
//  C 双極子選択則。S7i で追加した
// =====================================================================
static void testC()
{
    //  |l' - l| = 1 を満たさない組み合わせは送出すること。
    int thrown = 0;
    const int bad[][2] = { {1,1}, {2,0}, {0,0}, {1,3} };   //  {l', l}
    for(int i = 0; i < 4; ++i){
        RW::Params p;
        p.final_state_l = bad[i][0];
        p.initial_l     = bad[i][1];
        p.initial_n     = bad[i][1] + 1;
        bool t = false;
        try{ RW::ValidateChannel(p); }
// [ORIG]         try{ RW::Validate(p); }
        catch(const std::invalid_argument &){ t = true; }
        catch(...){}
        if(t) ++thrown;
    }
    check(thrown == 4, "C1a a channel with |l' - l| != 1 is rejected");

    //  満たす組み合わせは受理すること。
    int accepted = 0;
    const int good[][2] = { {1,0}, {1,2}, {0,1}, {2,1}, {3,2} };
    for(int i = 0; i < 5; ++i){
        RW::Params p;
        p.final_state_l = good[i][0];
        p.initial_l     = good[i][1];
        p.initial_n     = good[i][1] + 1;
        bool t = false;
        try{ RW::ValidateChannel(p); }
// [ORIG]         try{ RW::Validate(p); }
        catch(...){ t = true; }
        if(!t) ++accepted;
    }
    check(accepted == 5, "C1b a channel with |l' - l| = 1 is accepted");

    //  0 <= l < n を満たさない組み合わせは送出すること。
    //  EXPECT_THROW は testE9 の内側で定義され #undef されているので、ここでは
    //  同じ判定を素直に書く。
    {
        const int bad_nl[][3] = { {2, 2, 1}, {0, 0, 1}, {3, -1, 0} };  //  {n, l, l'}
        int t2 = 0;
        for(int i = 0; i < 3; ++i){
            RW::Params p;
            p.initial_n     = bad_nl[i][0];
            p.initial_l     = bad_nl[i][1];
            p.final_state_l = bad_nl[i][2];
            try{ RW::ValidateBound(p); }
// [ORIG]             try{ RW::Validate(p); }
            catch(const std::invalid_argument &){ ++t2; }
            catch(...){}
        }
        check(t2 == 3, "C2a n < 1, l < 0 and l >= n are all rejected");
    }

    //  既定値が選択則を満たすこと。n = 3、l = 2、l' = 1 である。
    {
        RW::Params d;
        bool t = false;
        try{ RW::Validate(d); RW::ValidateContinuum(d); RW::ValidateBound(d); RW::ValidateChannel(d); }
// [ORIG]         try{ RW::Validate(d); }
        catch(...){ t = true; }
        check(!t && d.initial_n == 3 && d.initial_l == 2 && d.final_state_l == 1,
              "C2b the default Params is a legal 3d -> l' = 1 channel");
    }

    //  [S7j] SolveContinuum が選択則を要求しないこと。S7i のレビューの minor-4。
    //  位相シフトだけが欲しい呼び出し側が initial_n と initial_l を整えずに済む。
    {
        RW::Params p;
        p.form = RW::coulomb; p.Z = 1;
        p.n_step_inside = 200; p.n_step_outside = 100;
        p.final_state_l = 2; p.initial_l = 2;      //  |l' - l| = 0
        bool t = false;
        try{
            ThAtomicPotential pot;
            RW::BuildPotential(p, pot);
            RW::SolveContinuum(p, pot);
        }catch(...){ t = true; }
        check(!t, "C3a SolveContinuum runs for a channel that breaks the selection rule");

        //  同じ Params を ValidateChannel へ渡すと送出すること。
        bool t2 = false;
        try{ RW::ValidateChannel(p); }
        catch(const std::invalid_argument &){ t2 = true; }
        catch(...){}
        check(t2, "C3b the same Params is rejected by ValidateChannel");
    }
}

// =====================================================================
//  D Z による n の上限。S7j で追加した
// =====================================================================
//  ユーザーの指示により、xalpha では基底状態配置で占有される最大の主量子数を
//  始状態の n の上限とする。l には上限を課さない。
static void testD()
{
    //  D1a  MaxInitialN の実測値。
    const int zs[]   = { 1, 6, 13, 29, 46, 79, 92 };
    const int want[] = { 1, 2,  3,  4,  4,  6,  7 };
    int bad = 0;
    for(int i = 0; i < 7; ++i){
        const int got = RW::MaxInitialN(zs[i]);
        if(got != want[i]) ++bad;
        std::printf("      D1 MaxInitialN(%2d) = %d\n", zs[i], got);
    }
    check(bad == 0, "D1a MaxInitialN matches the ground configuration for seven elements");

    //  Z = 46 (Pd) は 5s の2電子がすべて 4d へ移るので 5 ではなく 4 である。
    check(RW::MaxInitialN(46) == 4,
          "D1b Pd reaches n = 4 because its 5s shell is empty in the ground state");

    //  定義域外は送出すること。
    {
        int t = 0;
        const int outside[] = { 0, -1, 93 };
        for(int i = 0; i < 3; ++i){
            try{ RW::MaxInitialN(outside[i]); }
            catch(const std::invalid_argument &){ ++t; }
            catch(...){}
        }
        check(t == 3, "D1c Z outside [1, 92] throws");
    }

    //  D2a  xalpha では n > MaxInitialN(Z) を送出すること。
    {
        RW::Params p; p.Z = 13; p.initial_n = 4; p.initial_l = 0; p.final_state_l = 1;
        bool t = false;
        try{ RW::ValidateBound(p); }
        catch(const std::invalid_argument &){ t = true; }
        catch(...){}
        check(t, "D2a xalpha rejects n above the outermost occupied shell");
    }
    //  D2b  上限ちょうどは受理すること。
    {
        RW::Params p; p.Z = 13; p.initial_n = 3; p.initial_l = 2; p.final_state_l = 1;
        bool t = false;
        try{ RW::ValidateBound(p); }catch(...){ t = true; }
        check(!t, "D2b n at the ceiling is accepted, and l is not restricted");
    }
    //  D2c  coulomb では上限を課さないこと。
    {
        RW::Params p; p.form = RW::coulomb; p.Z = 13;
        p.initial_n = 9; p.initial_l = 0; p.final_state_l = 1;
        bool t = false;
        try{ RW::ValidateBound(p); }catch(...){ t = true; }
        check(!t, "D2c coulomb does not impose the ceiling");
    }
    //  D2d  既定値は上限の内側であること。
    {
        RW::Params d;
        check(d.initial_n <= RW::MaxInitialN(d.Z),
              "D2d the default n = 3 lies within the ceiling for the default Z = 29");
    }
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
    testB();
    testB5();
    testC();
    testD();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
