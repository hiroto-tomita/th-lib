/*!
 * \file test_ThPhaseShift.cpp
 * \brief ThPhaseShift の受け入れ検査。ctest から実行する。
 *
 * 検査は10項目である。
 *
 *   T1 積分格子と Profile
 *   T2 矩形井戸の解析解との相対誤差
 *   T3 収束次数
 *   T4 整合条件の独立再構成
 *   T5 Hankel 形と実数形の一致、ユニタリ性
 *   T6 例外送出時の profile 破棄
 *   T7 非有限値と定義域外
 *   T8 公開契約 (profile の管理、値域、既定引数、防御分岐の到達性)
 *   T9 マフィンティン境界で V(a) が落ちないこと
 *   T10 数表の点数に対する delta_l の自己収束
 *
 * [ORIG]  * 検査は8項目である。
 * [ORIG]  * 検査は7項目である。
 *
 * 由来は wiki の RadialWaveFunction-S4e.md の受け入れ条件 A1 から A9 である。
 * A4 と A5 (コミット ad38c8a との比較) は git 履歴に依存するため移植していない。
 *
 * 参照の取り方。数値の参照には std::sph_bessel と std::sph_neumann (double) を
 * 使い、th_bessel.h を経由しない。th_lib の検査が th_lib 自身を基準にすることを
 * 避けるためである。double 参照の相対精度はおよそ 1e-15 で、本ファイルが判定する
 * 誤差の水準 (1e-13 から 1e-7) より2桁以上細かい。ただし球Bessel関数が自分の
 * 零点に近いところでは参照の相対精度が落ちるので、そのような構成は判定から除く。
 *
 * [S3a-2 訂正] T3 が置く a のうち、境界での脱落に対する回帰の番人は a = 2.05
 * である。独立変数が r から x = ln r へ移り、判定対象が a から ln a へ変わった
 * ためで、a = 2.00 と a = 2.10 はどちらも超過しなくなった。RK4 最終ステップの
 * k4 評価点が x_a を 1 ulp 超えると _deriv が作る exp(x) が a_bohr_ を超え、
 * ThAtomicPotential::GetPotential_hartree が 0 を返して 2V(a) が重み h/6 のまま
 * 脱落する。gamma_l に O(h) の項が乗るので、誤差比が設計次数から 2.00 へ落ちる。
 * 帰属の根拠と実測表は testT3 の doc に書いた。
 * [ORIG]  * [S4b 2026-08-10 訂正] T3 が置く 2 つの a のうち、S4e で除去した欠陥に対する
 * [ORIG]  * 回帰の番人は a = 2.00 である。RK4 最終ステップの k4 評価点が a を 1 ulp
 * [ORIG]  * 超えると ThAtomicPotential::GetV_hartree が 0 を返し、2V(a) が重み h/6 のまま
 * [ORIG]  * 超えると ThAtomicPotential::GetV が 0 を返し、2V(a) が重み h/6 のまま
 * [ORIG]  * 脱落する。gamma_l に O(h) の項が乗るので、誤差比が設計次数から 2.00 へ落ちる。
 * [ORIG] * 帰属の根拠は testT3 の doc に書いた。
 *
 * [ORIG]  * T3 の a = 2.10 が、S4e で除去した欠陥に対する回帰の番人である。RK4 最終
 * [ORIG]  * ステップの k4 評価点が a を 1 ulp 超えると ThAtomicPotential::GetV が 0 を
 * [ORIG]  * 返し、2V(a) が重み h/6 のまま脱落する。gamma_l に O(h) の項が乗るので、
 * [ORIG]  * 誤差比が設計次数から 2.00 へ落ちる。
 *
 * 終了コードは失敗0で0、それ以外で1である。
 */

#include "ThPhaseShift.h"

#include <chrono>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

typedef long double LD;

// =====================================================================
// 参照と道具
// =====================================================================

//! double の球Bessel関数。th_bessel.h を経由しない独立参照である。
static double ref_j(int l, double x){ return std::sph_bessel(static_cast<unsigned>(l), x); }
static double ref_y(int l, double x){ return std::sph_neumann(static_cast<unsigned>(l), x); }

//! j_l'(x) = j_{l-1}(x) - (l+1)/x j_l(x)。l = 0 は j_0' = -j_1。
static double ref_jp(int l, double x)
{
    if(l == 0) return -ref_j(1, x);
    return ref_j(l - 1, x) - (static_cast<double>(l) + 1.0) / x * ref_j(l, x);
}
static double ref_yp(int l, double x)
{
    if(l == 0) return -ref_y(1, x);
    return ref_y(l - 1, x) - (static_cast<double>(l) + 1.0) / x * ref_y(l, x);
}

//! 切断クーロン V(r) = -Z/r (r <= a)。
static ThAtomicPotential MakeCoulomb(int Z, LD a)
{
    ThAtomicPotential p;
    p.InitCoulomb(Z, a, 1.0e-4L, 2000);
    return p;
}

/*!
 * \brief 定数ポテンシャル V(r) = -V0 (矩形井戸) を作る。
 *
 * S3a-2 で対数座標の等間隔グリッドへ移した。P(x) = r V = -V0 e^x は指数関数
 * なので3次スプラインで厳密にはならない。相対誤差はおよそ (5/384) h_x^4 で、
 * rmin = 1e-12、a = 2、N = 20000 なら h_x = 1.42e-3、(5/384) h_x^4 = 5.2e-14 と
 * なる。T2 が見る 1e-7 級、T3 が見る打ち切り誤差より十分下である。
 * S3a 以前は r 等間隔の線形補間が定数を厳密に再現していたので補間誤差が
 * 0 であった。この床が新たに入ることを実装記録に残す。
 *
 * グリッド前端を 1e-12 に取るのは、r < r_bohr_.front() では最内点の値を
 * 外挿することになるためである。T2 と T3 は r0 を 1e-7 まで下げるので、
 * 前端はそれより下に置く。
 * [ORIG]  * GetV_hartree の区分線形補間は定数を厳密に再現するので、補間誤差が入らない。
 * [ORIG]  * グリッド前端を 1e-12 に取るのは、GetV_hartree が r < r_bohr_.front() で 0 を返す
 * [ORIG]  * GetV の区分線形補間は定数を厳密に再現するので、補間誤差が入らない。
 * [ORIG] * ためである。T2 と T3 は r0 を 1e-7 まで下げるので、前端はそれより下に置く。
 * [ORIG]  * グリッド前端を 1e-12 に取るのは、GetV が r < r_bohr.front() で 0 を返す
 */
static ThAtomicPotential MakeWell(LD a, LD V0)
{
    const int N = 20000;
    const LD  rmin = 1.0e-12L;
    std::vector<LD> x(static_cast<std::size_t>(N)), v(static_cast<std::size_t>(N));
    const LD x0 = std::log(rmin);
    const LD xa = std::log(a);
    const LD step = (xa - x0) / static_cast<LD>(N - 1);
    for(int i = 0; i < N; ++i){
        const std::size_t s = static_cast<std::size_t>(i);
        x[s] = (i + 1 < N) ? (x0 + static_cast<LD>(i) * step) : xa;
        v[s] = -V0;
    }
    ThAtomicPotential p;
    p.InitParamsFromGrid(x, v, xa, 0);
    return p;
    // [ORIG]    const int N = 2000;
    // [ORIG]    ThAtomicPotential p;
    // [ORIG]    p.Z_ = 0;
    // [ORIG]    p.a_bohr_ = a;
    // [ORIG]    p.ln_a_bohr_ = std::log(a);
    // [ORIG]    p.r_bohr_.resize(static_cast<std::size_t>(N));
    // [ORIG]    p.V_hartree_.resize(static_cast<std::size_t>(N));
    // [ORIG]    p.Z = 0;
    // [ORIG]    p.a_bohr = a;
    // [ORIG]    p.r_bohr.resize(static_cast<std::size_t>(N));
    // [ORIG]    p.V_hartree.resize(static_cast<std::size_t>(N));
    // [ORIG]    const LD step = (a - rmin) / static_cast<LD>(N - 1);
    // [ORIG]    for(int i = 0; i < N; ++i){
    // [ORIG]        const std::size_t s = static_cast<std::size_t>(i);
    // [ORIG]        p.r_bohr_[s]    = rmin + static_cast<LD>(i) * step;
    // [ORIG]        p.V_hartree_[s] = -V0;
    // [ORIG]        p.r_bohr[s]    = rmin + static_cast<LD>(i) * step;
    // [ORIG]        p.V_hartree[s] = -V0;
    // [ORIG]    }
}

static int g_fail = 0;
static void check(bool ok, const char *tag)
{
    std::printf("%s %s\n", ok ? "[ OK ]" : "[FAIL]", tag);
    if(!ok) ++g_fail;
}

// =====================================================================
// T1: 積分格子と Profile
// =====================================================================
/*!
 * \brief 実装が出力した Profile から RK4 の全評価点を復元し、x_a を超えないことを見る。
 *
 * S3a-2 で独立変数が r から x = ln r へ移った。_rk4_step は h = x_next - x を
 * 内部で作り、k1 は x、k2 と k3 は x + 0.5 h、k4 は x_next を評価点とする。
 * Profile の ln_r は各ステップの左端の列と末尾の x_a なので、同じ演算で4段
 * すべての評価点が復元できる。積分ループを検査側に書き写すのではなく、
 * 実装が作った格子そのものを見ている。
 *
 * 見ているのは格子であって _rk4_step の引数の形ではない。k4 段が x_next では
 * なく x + h を評価点にしても、本検査は区別しない。ただし右端が x_a に固定
 * されている限り両者は一致する。
 *
 * gamma_l の復元式も変わった。R_l = e^{lx} L_l から
 * gamma_l = ( l + L_l'(x_a)/L_l(x_a) ) / a である。
 * [ORIG]  * _rk4_step は h = r_next - r を内部で作り、k1 は r、k2 と k3 は r + 0.5 h、
 * [ORIG]  * k4 は r_next を評価点とする。Profile の r は各ステップの左端の列と末尾の a
 * [ORIG]  * なので、同じ演算で4段すべての評価点が復元できる。
 * [ORIG] * \brief 実装が出力した Profile から RK4 の全評価点を復元し、a を超えないことを見る。
 * [ORIG] * なので、同じ演算で4段すべての評価点が復元できる。積分ループを検査側に
 * [ORIG] * 書き写すのではなく、実装が作った格子そのものを見ている。
 * [ORIG] * 見ているのは格子であって _rk4_step の引数の形ではない。k4 段が r_next では
 * [ORIG] * なく r + h を評価点にしても、本検査は区別しない。ただし右端が a に固定されて
 * [ORIG] * いる限り両者は一致する。h = a - r_last であり、r_last >= a/2 なら Sterbenz の
 * [ORIG] * 補題により減算が厳密だからである。41通りの a、3通りの r0、n_step = 1 から
 * [ORIG] * 20000 の1230構成で r + h != a となる構成が0件であることを確認している。
 */
static void testT1()
{
    const int ns[7] = {200, 997, 2000, 4000, 8191, 16000, 20000};
    const LD  r0 = 1.0e-4L, k = 2.7111L;
    const int l = 1;
    long cfg = 0, bad_size = 0, bad_end = 0, bad_mono = 0, bad_over = 0, bad_gamma = 0;
    long bad_edge = 0;

    for(int ia = 0; ia <= 40; ++ia){
        const LD a = 1.00L + 0.05L * static_cast<LD>(ia);
        ThAtomicPotential pot = MakeCoulomb(29, a);
        const LD x0 = std::log(r0);
        const LD xa = pot.ln_a_bohr_;
        for(int i = 0; i < 7; ++i){
            ThPhaseShift ps;
            const LD gamma = ps.LogDerivative(pot, l, k, r0, ns[i], true);
            const ThPhaseShift::Profile &pr = ps.GetProfile();
            ++cfg;

            if(pr.size() != static_cast<std::size_t>(ns[i]) + 1){ ++bad_size; continue; }
            if(pr.ln_r.front() != x0 || pr.ln_r.back() != xa) ++bad_end;
// [ORIG] if(pr.r.front() != r0 || pr.r.back() != a) ++bad_end;

            bool mono = true, over = false;
            for(std::size_t j = 0; j + 1 < pr.size(); ++j){
                const LD xl = pr.ln_r[j], xn = pr.ln_r[j + 1];
                if(!(xn > xl)) mono = false;
                //k1 = xl、k2 と k3 = xl + 0.5 h、k4 = xn
                if(xn > xa || xl + 0.5L * (xn - xl) > xa) over = true;
// [ORIG] const LD rl = pr.r[j], rn = pr.r[j + 1];
// [ORIG] if(!(rn > rl)) mono = false;
// [ORIG] //k1 = rl、k2 と k3 = rl + 0.5 h、k4 = rn
// [ORIG] if(rn > a || rl + 0.5L * (rn - rl) > a) over = true;
            }
            if(!mono) ++bad_mono;
            if(over)  ++bad_over;

            //末尾から組み直した gamma_l が戻り値と全ビット一致すること
            const LD g2 = (static_cast<LD>(l) + pr.dL.back() / pr.L.back()) / pot.a_bohr_;
// [ORIG] const LD g2 = pr.du.back() / pr.u.back() - 1.0L / a;
            if(g2 != gamma) ++bad_gamma;

            /*
             * 最終評価点でポテンシャルがまだ引けること。_deriv は r = exp(x) を
             * 作って GetPotential_hartree(r) を呼ぶので、不変条件
             * a_bohr_ == exp(ln_a_bohr_) が崩れると exp(x_a) が a_bohr_ を
             * 超えて 0 が返る。a = 1.60、2.60、2.70、2.85、3.00 は
             * exp(log(a)) が a を 1 ulp 上回る側にあり、この走査に入っている。
             */
            if(pot.GetPotential_hartree(std::exp(pr.ln_r.back())) == 0.0L) ++bad_edge;
        }
    }
    std::printf("T1: configs=%ld  size!=n+1:%ld  endpoint:%ld  non-monotone:%ld"
                "  abscissa>x_a:%ld  gamma mismatch:%ld  V(a) dropped:%ld\n",
// [ORIG] "  abscissa>a:%ld  gamma mismatch:%ld\n",
                cfg, bad_size, bad_end, bad_mono, bad_over, bad_gamma, bad_edge);
// [ORIG] cfg, bad_size, bad_end, bad_mono, bad_over, bad_gamma);
    check(bad_size == 0 && bad_end == 0 && bad_mono == 0
          && bad_over == 0 && bad_gamma == 0 && bad_edge == 0,
// [ORIG] && bad_over == 0 && bad_gamma == 0,
          "T1 integration grid stays in [x0, x_a] and the profile reproduces gamma_l");
// [ORIG] "T1 integration grid stays in [r0, a] and the profile reproduces gamma_l");
}

// =====================================================================
// T2: 矩形井戸の解析解
// =====================================================================
/*!
 * \brief V = -V0 一定における gamma_l = K j_l'(Ka)/j_l(Ka)、K = sqrt(k^2 + 2 V0)。
 *
 * 内部解は u_l = C r j_l(Kr) である。誤差の源は2つあり、片方だけの閾値にしない。
 *
 *   - 初期条件 u_l(r0) = r0^{l+1} が厳密解の O((K r0)^2) を落とすことによる床。
 *     相対誤差は r0^{2l+3} で減る。l = 0、r0 = 1e-4 で 3.7e-10 である。
 *   - RK4 の打ち切り誤差。h^4 で減る。
 *
 * [S3a-2] 閾値を 5.0e-6 から 8.0e-4 へ上げた。実測最大が 4.5986e-07 から
 * 7.1933e-05 (l = 0、k = 7.0、r0 = 1e-5、n = 997) へ動いたためである。
 * 上げ幅の規則は従来と同じで、実測最大を1桁上へ丸める。
 *
 * 動いた理由は打ち切り誤差そのものである。同じ構成で n を倍にすると誤差比は
 * 16.15 / 16.10 / 16.05 / 16.02 / 15.93 (n = 997 から 31904) となり、4次収束が
 * 保たれている。劣化ではなく格子の置き方の違いである。
 * 対数座標の等間隔グリッドは Delta r / r を一定にするので、点が原点近傍に密で
 * 境界近傍に粗い。矩形井戸の解 u = C r j_l(Kr) は境界近傍で振動しており、
 * そこが粗くなる。k = 7、a = 2 では Ka = 14.4 rad で、r 等間隔なら
 * K h_r = 0.0145、対数座標なら境界での K a h_x = 0.176 である。
 * r0 を 1e-4 から 1e-5 へ下げると対数座標の span が 9.9 から 12.2 へ伸びるので
 * 同じ n_step で刻みが 19% 粗くなる。r 等間隔ではこの費用が無かった。
 *
 * これは矩形井戸に固有の不利である。本ライブラリが対象とする -Z/r 芯を持つ
 * 原子ポテンシャルでは向きが逆で、同じ点数の数表に対する補間誤差が
 * test_ThAtomicPotential の W3 で 6 桁改善している。
 *
 * 本検査は粗い網である。より小さい劣化を捕まえるのは T3 であり、そちらの
 * 閾値は S3a-2 で 7.5 から 13.0 へ狭めた。網全体の検出力は上がっている。
 * [ORIG]  * 閾値 5.0e-6 は、下の90構成での実測最大 4.5986e-07 (l = 1、k = 7.0、
 * [ORIG]  * r0 = 1e-5、n = 997) を1桁上へ丸めた値である。th_lib c68718f で測った。
 * [ORIG]  * 最悪が l = 1 に出るのは、そこだけ収束が3次に落ちるためである (T3 参照)。
 * [ORIG]  * S4e で除去した欠陥は同じ格子で相対誤差 2.787e-4 を出しており閾値の56倍にあたる。
 * [ORIG] * 本検査は粗い網である。S4e で除去した欠陥は同じ格子で相対誤差 2.787e-4 を
 * [ORIG] * 出しており閾値の56倍にあたるが、より小さい劣化を捕まえるのは T3 である。
 */
static void testT2()
{
    const LD a = 2.0L, V0 = 1.5L;
    ThAtomicPotential pot = MakeWell(a, V0);
    const int ns[3]  = {997, 4000, 16000};
    const LD  r0s[2] = {1.0e-4L, 1.0e-5L};
    const LD  ks[3]  = {0.5L, 2.7111L, 7.0L};
    const LD  tol    = 8.0e-4L;
    // [ORIG]    const LD  tol    = 5.0e-6L;

    LD worst = 0.0L;
    int worst_l = -1, worst_n = 0, cases = 0, skipped = 0, over_tol = 0;
    LD worst_r0 = 0.0L, worst_k = 0.0L;

    for(int l = 0; l <= 4; ++l){
        for(int ik = 0; ik < 3; ++ik){
            const LD k  = ks[ik];
            const LD K  = std::sqrt(k * k + 2.0L * V0);
            const double Ka = static_cast<double>(K * a);
            //j_l(Ka) が自分の零点に近いと double 参照の相対精度が落ちる
            if(std::fabs(ref_j(l, Ka)) < 1.0e-3){ skipped += 6; continue; }
            const LD ref = K * static_cast<LD>(ref_jp(l, Ka))
                             / static_cast<LD>(ref_j(l, Ka));
            for(int i = 0; i < 3; ++i){
                for(int j = 0; j < 2; ++j){
                    ThPhaseShift ps;
                    const LD g = ps.LogDerivative(pot, l, k, r0s[j], ns[i]);
                    const LD e = std::fabs((g - ref) / ref);
                    ++cases;
                    if(e > tol) ++over_tol;
                    if(e > worst){
                        worst = e; worst_l = l; worst_n = ns[i];
                        worst_r0 = r0s[j]; worst_k = k;
                    }
                }
            }
        }
    }
    std::printf("T2: cases=%d skipped=%d  worst relerr=%.4Le at l=%d k=%.4Lf"
                " r0=%.0Le n=%d  (tol %.1Le)\n",
                cases, skipped, worst, worst_l, worst_k, worst_r0, worst_n, tol);
    check(over_tol == 0 && cases > 0,
          "T2 square-well gamma_l matches the analytic solution");
}

// =====================================================================
// T3: 収束次数
// =====================================================================
/*!
 * \brief n_step を倍にしたときの誤差比を見る。
 *
 * r0 = 1e-7 とするのは、初期条件が作る誤差の床 (T2 参照) を RK4 の打ち切り
 * 誤差より十分下へ落とし、収束の傾きを露出させるためである。
 *
 * [S3a-2] l = 1 の3次への劣化は消えた。原因が遠心項 l(l+1)/r^2 であり、
 * L_l = R_l/r^l の置換でそれが解析的に消えたためである。r0 = 1e-7 近傍で
 * 2/r0^2 = 2e14 に達していた項が右辺から無くなり、第1ステップの局所誤差が
 * 他の l と同じ水準になった。実測の比は l = 0 から 3 のすべてで 14.48 から
 * 19.94 の範囲に入る。閾値を 7.5 から 13.0 へ狭めた。
 * [ORIG]  * 期待値は l = 0, 2, 3 で 16 (4次)、l = 1 で 8 (3次) である。l = 1 だけ次数が
 * [ORIG]  * 落ちるのは、r0 近傍で遠心項 l(l+1)/r^2 が 2/r0^2 に達し、第1ステップの局所
 * [ORIG]  * 誤差が大きいためで、等間隔 r グリッドに固有の性質である。閾値を 7.5 と
 * [ORIG]  * するのは l = 1 を通すためであり、l = 0, 2, 3 は実測で 16.0 前後になる。
 *
 * [S3a-2] 番人の帰属が変わった。判定対象が a から ln a へ移ったためである。
 * a = 2.00 と a = 2.10 はどちらも超過しなくなり、代わりに a = 2.05 が超過する。
 * 前スライスの帰属をそのまま引き継ぐと、右端を固定する処理を外す変異に対して
 * 検出力を静かに失う。T3 の doc がその危険を書いていたので、実測し直した。
 *
 * 実測 (r0 = 1e-7、n = 500, 1000, 2000, 4000、x0 + n h - x_a の符号):
 *   a = 2.00  -6.505e-19  4通りとも負。超過しない
 *   a = 2.05  +8.674e-19  4通りとも正。超過する
 *   a = 2.10  -5.421e-20  4通りとも負。超過しない
 * a を 1.00 から 3.00 まで 0.05 刻みで振った 41 通り 164 構成では、76 構成が
 * 超過する。r 等間隔のときと違い、超過の有無は n に依らず ln a の仮数だけで
 * 決まる。h = (x_a - x0)/n を n 倍すると丸めが同じ向きに戻るためである。
 *
 * 3 つの a を置く。番人は a = 2.05 で、a = 2.00 と a = 2.10 は超過しない側の
 * 対照である。欠陥があると gamma_l に (h/6) 2 V0 = h/2 の O(h) 項が乗り、
 * 比が 2.00 へ張り付く。閾値 13.0 はその 2.00 から十分離れている。
 * [ORIG]  * [S4b 2026-08-10 訂正] a = 2.00 と a = 2.10 の両方を置く。
 * [ORIG]  * 刻みを h = (a - r0)/n とし評価点を r0 + i h で作り直すと、除算で h が
 * [ORIG]  * 丸められるため r0 + n h は a ちょうどにも 1 ulp 下にも 1 ulp 上にもなりうる。
 * [ORIG]  *   a = 2.00 は 2 進で厳密に表せる (2 = 2^1)。4 通りすべてで
 * [ORIG]  *     r0 + n h - a = +2.1684e-19 となり a を超える。
 * [ORIG]  *   a = 2.10 は 2 進で表せず、丸めが噛み合い差がちょうど 0 になる。
 * [ORIG]  * したがって番人として働くのは a = 2.00 である。
 * [ORIG]  * 閾値 7.5 はその 2.00 から十分離れている。
 * [ORIG] * [S4b 2026-08-10 訂正] a = 2.00 と a = 2.10 の両方を置く。片方だけでは
 * [ORIG] * 足りない。以下は S4f のレビューが実測した事実であり、それ以前の記述
 * [ORIG] * (a = 2.10 が唯一の番人) は帰属が逆であった。
 * [ORIG] * 2 つの a の違いは物理ではなく丸めである。どちらもありふれたマフィンティン
 * [ORIG] * 半径で、矩形井戸の解析解も同じ形であり、誤差比が 16 になるべきことも
 * [ORIG] * 共通である。変わるのは最終評価点が a のどちら側に落ちるかだけである。
 * [ORIG] * どちらに転ぶかは a の仮数のビット列と n の組み合わせで決まり、事前に読めない。
 * [ORIG] * 実測 (r0 = 1e-7、n = 500, 1000, 2000, 4000):
 * [ORIG] *     r0 + n h - a = +2.1684e-19 となり a を超える。この値は [2,4) における
 * [ORIG] *     x87 拡張倍精度の 1 ulp (2^-62) そのものである。
 * [ORIG] *   a = 2.10 は 2 進で表せず、最も近い long double に丸められている。その値に
 * [ORIG] *     対しては丸めが噛み合い、差がちょうど 0 になる。1 件も超えない。
 * [ORIG] * したがって番人として働くのは a = 2.00 である。右端を a に固定する処理を
 * [ORIG] * 外す変異に対し、a = 2.10 はそもそも超過しないため素通しする。片方に絞ると、
 * [ORIG] * a を別の値へ変えた将来のスライスで静かに検出力を失う。
 * [ORIG] * 欠陥があると gamma_l に (h/6) 2 V0 = h/2 の O(h) 項が乗り、比が 2.00 へ
 * [ORIG] * 張り付く。閾値 7.5 はその 2.00 から十分離れている。
 *
 * [ORIG]  * a = 2.10 は、S4e で除去した欠陥が発現していた構成である。欠陥があると
 * [ORIG]  * gamma_l に (h/6) 2 V0 = h/2 の O(h) 項が乗り、比が 2.00 へ張り付く。
 * [ORIG]  * この構成が回帰の番人であり、閾値 7.5 はその 2.00 から十分離れている。
 */
static void testT3()
{
    const LD V0 = 1.5L, k = 2.7111L, r0 = 1.0e-7L;
    const LD K  = std::sqrt(k * k + 2.0L * V0);
    const LD tol_ratio = 13.0L;
    // [ORIG]    const LD tol_ratio = 7.5L;
    int bad = 0;

    //a = 2.05 が超過する側の番人である (doc の実測表)。
    const LD as[3] = { 2.00L, 2.05L, 2.10L };
    for(int cfg = 0; cfg < 3; ++cfg){
        const LD a = as[cfg];
        // [ORIG]    for(int cfg = 0; cfg < 2; ++cfg){
        // [ORIG]        const LD a = (cfg == 0) ? 2.00L : 2.10L;
        ThAtomicPotential pot = MakeWell(a, V0);
        const double Ka = static_cast<double>(K * a);
        std::printf("T3: a=%.2Lf\n", a);
        for(int l = 0; l <= 3; ++l){
            if(std::fabs(ref_j(l, Ka)) < 1.0e-3) continue;
            const LD ref = K * static_cast<LD>(ref_jp(l, Ka))
                             / static_cast<LD>(ref_j(l, Ka));
            LD prev = 0.0L;
            for(int i = 0; i < 4; ++i){
                const int n = 500 << i;
                ThPhaseShift ps;
                const LD e = std::fabs(ps.LogDerivative(pot, l, k, r0, n) - ref);
                if(i > 0){
                    const LD ratio = prev / e;
                    std::printf("     l=%d n=%-5d err=%.4Le  ratio=%6.2f\n",
                                l, n, e, static_cast<double>(ratio));
                    if(!(ratio >= tol_ratio)) ++bad;
                }
                prev = e;
            }
        }
    }
    std::printf("T3: ratios below %.1Lf = %d\n", tol_ratio, bad);
    check(bad == 0,
          "T3 convergence order is retained, including where V(a) can be dropped");
// [ORIG] check(bad == 0, "T3 convergence order is retained, including where GetV can drop 2V(a)");
}

// =====================================================================
// T4: 整合条件の独立再構成
// =====================================================================
/*!
 * \brief public な LogDerivative の gamma_l から delta_l を組み直して突き合わせる。
 *
 *     N = gamma_l j_l(ka) - k j_l'(ka),  D = gamma_l y_l(ka) - k y_l'(ka)
 *     tan(delta_l) = N / D
 *
 * 球Bessel関数は double の std::sph_* で作るため、th_bessel.h とは独立である。
 *
 * [S3a-2] 閾値を 1.0e-14 から 5.0e-14 へ上げた。実測最大が 3.13e-15 から
 * 1.3118e-14 へ動いたためである。上げ幅は従来と同じ 3.2 倍を掛けた。
 *
 * 残差は double 参照の相殺で決まっており、実装の精度ではない。最悪は
 * Z = 79、a = 2.0、E = 3.6749、l = 8 の構成で、そこでは
 * D = gamma y_8 - k y_8' が大きさ 4.836 の2項の差として -0.0146 になる。
 * 330 倍の相殺である。delta の残差 1.3118e-14 を D の誤差へ戻すと
 * |dD| = e (N^2 + D^2)/|N| = 8.6e-16 で、相殺する項の 0.80 ulp にあたる。
 * 正しく丸められた double 参照が出す値そのものである。
 * gamma が変われば相殺の度合いも変わるので、旧実装で測った 3.13e-15 は
 * 引き継げない。
 * [ORIG]  * 閾値 1.0e-14 は double 参照の相対精度 (1e-15 級) に対して置いた値であり、
 * [ORIG]  * 実測は 3.13e-15 である。
 */
static void testT4()
{
    const int Zs[3] = {6, 29, 79};
    const LD  as[2] = {1.7L, 2.0L};
    const LD  Es[3] = {1.0L, 3.6749L, 25.0L};
    const LD  tol   = 5.0e-14L;
    // [ORIG]    const LD  tol   = 1.0e-14L;
    LD worst = 0.0L;
    int cases = 0;

    for(int iz = 0; iz < 3; ++iz){
        for(int ia = 0; ia < 2; ++ia){
            ThAtomicPotential pot = MakeCoulomb(Zs[iz], as[ia]);
            for(int ie = 0; ie < 3; ++ie){
                const LD k = std::sqrt(2.0L * Es[ie]);
                for(int l = 0; l <= 8; ++l){
                    ThPhaseShift ps;
                    const LD g = ps.LogDerivative(pot, l, k, 1.0e-4L, 4000);
                    const LD d = ps.ComputePhaseShiftAtL(pot, l, k, 1.0e-4L, 4000);
                    const double gd = static_cast<double>(g);
                    const double kd = static_cast<double>(k);
                    const double x  = static_cast<double>(k * as[ia]);
                    const double N  = gd * ref_j(l, x) - kd * ref_jp(l, x);
                    const double D  = gd * ref_y(l, x) - kd * ref_yp(l, x);
                    const LD e = std::fabs(d - static_cast<LD>(std::atan(N / D)));
                    if(e > worst) worst = e;
                    ++cases;
                }
            }
        }
    }
    std::printf("T4: cases=%d  max|delta - atan(N/D)| = %.4Le  (tol %.1Le)\n",
                cases, worst, tol);
    check(worst <= tol, "T4 matching condition reproduced from an independent path");
}

// =====================================================================
// T5: Hankel 形と実数形、ユニタリ性
// =====================================================================
/*!
 * \brief exp(2 i delta_l) が実数形と一致し、絶対値が1であることを見る。
 *
 * 格子は |delta_l| < pi/2 の領域に取る。Levinson の定理により強い引力では
 * |delta_l| が pi/2 を超え、atan の主値が真値から pi の整数倍ずれるので、
 * その領域では両者は一致しない (ThPhaseShift.h 冒頭「Hankel 形」)。
 * 閾値 1.0e-18 は long double の eps = 1.084e-19 の10倍である。
 */
static void testT5()
{
    const int Zs[3] = {6, 29, 79};
    const LD  as[2] = {1.7L, 2.0L};
    const LD  tol   = 1.0e-18L;
    LD worst_eq = 0.0L, worst_uni = 0.0L;
    int cases = 0;

    for(int iz = 0; iz < 3; ++iz){
        for(int ia = 0; ia < 2; ++ia){
            ThAtomicPotential pot = MakeCoulomb(Zs[iz], as[ia]);
            for(int ie = 0; ie < 3; ++ie){
                const LD k = std::sqrt(2.0L * (1.0L + 3.0L * static_cast<LD>(ie)));
                for(int l = 0; l <= 8; ++l){
                    ThPhaseShift p1, p2;
                    const LD d = p1.ComputePhaseShiftAtL(pot, l, k, 1.0e-4L, 4000);
                    const std::complex<LD> S = p2.ComputeExp2iDeltaAtL(pot, l, k, 1.0e-4L, 4000);
                    const LD e = std::abs(S - std::polar(1.0L, 2.0L * d));
                    const LD u = std::fabs(std::abs(S) - 1.0L);
                    if(e > worst_eq)  worst_eq = e;
                    if(u > worst_uni) worst_uni = u;
                    ++cases;
                }
            }
        }
    }
    std::printf("T5: cases=%d  max|exp(2i d) - Hankel| = %.4Le  max||S|-1| = %.4Le"
                "  (tol %.1Le)\n", cases, worst_eq, worst_uni, tol);
    check(worst_eq <= tol && worst_uni <= tol,
          "T5 Hankel form agrees with the real form and is unitary");
}

// =====================================================================
// T6: 例外送出時の profile 破棄
// =====================================================================
/*!
 * \brief profile_ が引数検証より前に破棄されることを見る。
 *
 * 成功した呼び出しの軌跡が、次の失敗した呼び出しのあとに読めてはならない。
 */
static void testT6()
{
    ThAtomicPotential pot = MakeCoulomb(29, 2.0L);
    ThPhaseShift ps;
    ps.ComputePhaseShiftAtL(pot, 1, 2.7111L, 1.0e-4L, 50, true);
    const std::size_t before = ps.GetProfile().size();
    bool threw = false;
    try{ ps.ComputePhaseShiftAtL(pot, -1, 2.7111L, 1.0e-4L, 50, true); }
    catch(const std::invalid_argument &){ threw = true; }
    const std::size_t after = ps.GetProfile().size();

    std::printf("T6: profile size before=%zu after=%zu threw=%d\n",
                before, after, threw ? 1 : 0);
    check(before == 51 && after == 0 && threw,
          "T6 profile is discarded even when the call throws");
}

// =====================================================================
// T7: 非有限値と定義域外
// =====================================================================
/*!
 * \brief NaN と Inf を出さないこと、定義域外6条件×3経路の18件が弾かれること。
 *
 * n_step = 1 と 2 を含めるのは、ループが1回しか回らない経路でも最終ステップの
 * 右端が a に固定されることを踏むためである。
 */
static void testT7()
{
    ThAtomicPotential pot = MakeCoulomb(29, 2.0L);
    const int ns[5] = {1, 2, 7, 997, 4000};
    long bad = 0, pts = 0;

    for(int l = 0; l <= 12; ++l){
        for(int i = 0; i < 5; ++i){
            for(int ie = 0; ie < 5; ++ie){
                const LD k = std::sqrt(2.0L * (0.3L + 5.0L * static_cast<LD>(ie)));
                ThPhaseShift ps;
                const LD d = ps.ComputePhaseShiftAtL(pot, l, k, 1.0e-4L, ns[i]);
                const std::complex<LD> S = ps.ComputeExp2iDeltaAtL(pot, l, k, 1.0e-4L, ns[i]);
                pts += 2;
                // [S4b 2026-08-10] long double のまま判定する。double へ
                // 落とすと、long double の表現範囲 (最大 1.19e4932) にある
                // 有限値が inf になり、有限を非有限として数えうる。
                // プロファイルの G4 は long double の表現範囲を前提としている。
                if(!std::isfinite(d)) ++bad;
                if(!std::isfinite(S.real()) || !std::isfinite(S.imag())) ++bad;
                // [ORIG]                 if(!std::isfinite(static_cast<double>(d))) ++bad;
                // [ORIG]                 if(!std::isfinite(static_cast<double>(S.real()))
                // [ORIG]                    || !std::isfinite(static_cast<double>(S.imag()))) ++bad;
            }
        }
    }

    ThAtomicPotential bad_a = MakeCoulomb(29, 2.0L);
    bad_a.a_bohr_ = -1.0L;
    // [ORIG]    bad_a.a_bohr = -1.0L;
    int caught = 0, tried = 0, wrong_type = 0;
    for(int path = 0; path < 3; ++path){
        for(int cond = 0; cond < 6; ++cond){
            ThPhaseShift ps;
            int l = 1, n = 100;
            LD k = 2.7L, r0 = 1.0e-4L;
            const ThAtomicPotential *p = &pot;
            switch(cond){
                case 0: l  = -1;      break;
                case 1: k  = 0.0L;    break;
                case 2: r0 = 0.0L;    break;
                case 3: n  = 0;       break;
                case 4: p  = &bad_a;  break;   // a <= 0
                default: r0 = 3.0L;   break;   // a <= r0
            }
            ++tried;
            try{
                if(path == 0)      ps.ComputePhaseShiftAtL(*p, l, k, r0, n);
                else if(path == 1) ps.ComputeExp2iDeltaAtL(*p, l, k, r0, n);
                else               ps.LogDerivative(*p, l, k, r0, n);
            }
            catch(const std::invalid_argument &){ ++caught; }
            catch(...){
                ++wrong_type;
                std::printf("T7:   cond=%d path=%d threw something other than"
                            " invalid_argument\n", cond, path);
            }
        }
    }
    std::printf("T7: scanned %ld values, non-finite=%ld;"
                " domain violations tried=%d caught=%d wrong type=%d\n",
                pts, bad, tried, caught, wrong_type);
    check(bad == 0 && caught == 18 && wrong_type == 0,
          "T7 no NaN or Inf, and 18/18 domain violations raise invalid_argument");
}

// =====================================================================
// T8: 公開契約 (profile の管理、値域、既定引数、防御分岐の到達性)
// =====================================================================
/*!
 * \brief S4f のレビュー minor 4 が挙げた公開API面の空白を埋める。
 *
 * T1 から T7 は物理と数値の正しさを見ているが、クラスの契約のうち次は
 * 一度も踏まれていなかった。5 つに分けて見る。
 *
 *   A profile の管理。save_profile = false のときに GetProfile() が空である
 *     こと (3 経路すべて) と、ClearProfile() が保持内容を捨てること。
 *   B 戻り値が [-pi/2, pi/2] に入ること。doc が宣言している値域である。
 *   C 既定引数の経路。r0 と n_step を省いた呼び出しが、既定値を明示した
 *     呼び出しと全ビット一致すること。T1 から T7 の呼び出しは全て明示指定で
 *     あり、既定値の経路は一度も踏まれていない。
 *   D 防御分岐の到達性。次の 3 つは物理的な入力では起きないとされているが、
 *     起きないことが測られていない。到達しないと主張するのではなく、この
 *     格子では到達しなかったという事実を件数として残す。
 *       節点保護   |u_l(a)| < 1e-300 -> gamma_l = 1e+30
 *       共鳴分岐   |D| < 1e-300      -> delta_l = +-pi/2 ちょうど
 *       N = D = 0                    -> std::invalid_argument
 *     3 つとも公開APIから観測できる。gamma_l は LogDerivative の戻り値、
 *     共鳴分岐は delta_l が pi/2 と厳密に一致するか、N = D = 0 は
 *     ComputeExp2iDeltaAtL が例外を送出するかで判る。
 *
 * 比較は long double 先頭 10 バイトの memcmp による。x87 拡張倍精度では
 * 残り 6 バイトが詰め物であり、値を持たない。
 */
static bool same_bits(LD x, LD y)
{
    return std::memcmp(&x, &y, 10) == 0;
}

static void testT8()
{
    const LD half_pi = std::acos(-1.0L) * 0.5L;
    ThAtomicPotential pot = MakeCoulomb(29, 2.0L);

    // ---- A: profile の管理 ----
    int bad_profile = 0;
    {
        ThPhaseShift ps;
        //save_profile = false の 3 経路。いずれも空でなければならない
        ps.ComputePhaseShiftAtL(pot, 1, 2.7111L, 1.0e-4L, 50, false);
        if(ps.GetProfile().size() != 0) ++bad_profile;
        ps.ComputeExp2iDeltaAtL(pot, 1, 2.7111L, 1.0e-4L, 50, false);
        if(ps.GetProfile().size() != 0) ++bad_profile;
        ps.LogDerivative(pot, 1, 2.7111L, 1.0e-4L, 50, false);
        if(ps.GetProfile().size() != 0) ++bad_profile;

        //true で埋めてから ClearProfile() で捨てる
        ps.LogDerivative(pot, 1, 2.7111L, 1.0e-4L, 50, true);
        if(ps.GetProfile().size() != 51) ++bad_profile;   // n_step + 1
        ps.ClearProfile();
        if(ps.GetProfile().size() != 0) ++bad_profile;

        //true の直後に false で呼ぶと、前回の内容が残ってはならない
        ps.LogDerivative(pot, 1, 2.7111L, 1.0e-4L, 50, true);
        ps.LogDerivative(pot, 1, 2.7111L, 1.0e-4L, 50, false);
        if(ps.GetProfile().size() != 0) ++bad_profile;
    }

    // ---- B と D: 値域と防御分岐の到達性 ----
    const int    Zs[4] = {1, 13, 29, 79};
    const LD     as[3] = {1.2L, 2.0L, 2.5L};
    const LD     ks[4] = {1.2L, 2.7111L, 4.7L, 8.6L};
    long cfg = 0, out_of_range = 0, node_guard = 0, resonance = 0, nd_zero = 0;

    for(int iz = 0; iz < 4; ++iz){
        for(int ia = 0; ia < 3; ++ia){
            ThAtomicPotential p = MakeCoulomb(Zs[iz], as[ia]);
            for(int l = 0; l <= 6; ++l){
                for(int ik = 0; ik < 4; ++ik){
                    ThPhaseShift ps;
                    const LD g = ps.LogDerivative(p, l, ks[ik], 1.0e-4L, 400);
                    const LD d = ps.ComputePhaseShiftAtL(p, l, ks[ik], 1.0e-4L, 400);
                    ++cfg;
                    if(!(std::fabs(d) <= half_pi))    ++out_of_range;
                    if(g == 1.0e+30L)                 ++node_guard;
                    if(std::fabs(d) == half_pi)       ++resonance;
                    try{ ps.ComputeExp2iDeltaAtL(p, l, ks[ik], 1.0e-4L, 400); }
                    catch(const std::invalid_argument &){ ++nd_zero; }
                }
            }
        }
    }

    // ---- C: 既定引数の経路 ----
    //既定は r0 = 1e-4、n_step = 4000、save_profile = false である
    long defcfg = 0, def_mismatch = 0;
    for(int iz = 0; iz < 3; ++iz){
        for(int ia = 0; ia < 2; ++ia){
            ThAtomicPotential p = MakeCoulomb(Zs[iz], as[ia]);
            for(int l = 0; l <= 3; ++l){
                ThPhaseShift ps;
                const LD d_def = ps.ComputePhaseShiftAtL(p, l, 2.7111L);
                const LD d_exp = ps.ComputePhaseShiftAtL(p, l, 2.7111L, 1.0e-4L, 4000, false);
                const LD g_def = ps.LogDerivative(p, l, 2.7111L);
                const LD g_exp = ps.LogDerivative(p, l, 2.7111L, 1.0e-4L, 4000, false);
                ++defcfg;
                if(!same_bits(d_def, d_exp)) ++def_mismatch;
                if(!same_bits(g_def, g_exp)) ++def_mismatch;
            }
        }
    }

    std::printf("T8: profile violations=%d\n", bad_profile);
    std::printf("T8: configs=%ld  |delta|>pi/2:%ld"
                "  node guard hit:%ld  resonance hit:%ld  N=D=0 hit:%ld\n",
                cfg, out_of_range, node_guard, resonance, nd_zero);
    std::printf("T8: default-argument configs=%ld  bit mismatches=%ld\n",
                defcfg, def_mismatch);
    check(bad_profile == 0 && out_of_range == 0 && def_mismatch == 0
          && node_guard == 0 && resonance == 0 && nd_zero == 0,
          "T8 public contract: profile handling, value range,"
          " default arguments, and unreached guards");
}

// =====================================================================
// T9: マフィンティン境界で V(a) が落ちないこと (S3a の major の回帰)
// =====================================================================
/*!
 * \brief ln a を数表の最終節点に置いた構成と、内点に置いた構成で gamma_l を比べる。
 *
 * S3a は打ち切りを ln_r_bohr_.back() で行い x >= x_{n-1} で 0 を返していたため、
 * ln a が最終節点と一致する標準的な構成でだけ V(a) が落ちた。落ちると RK4 の
 * k4 段で 2V(a) が重み h/6 のまま脱落し、gamma_l に (h/6) 2 V0 の O(h) 項が乗る。
 * 格子を外へ 2 節点伸ばして ln a を内点にすればその経路を通らないので、2つの
 * 構成の差が欠陥の大きさそのものになる。
 *
 * 欠陥があるときの予測値も併せて印字する。差がそれと同じ桁なら落ちている。
 */
static ThAtomicPotential MakeWellExt(LD a, LD V0)
{
    const int N = 20000;
    const LD  rmin = 1.0e-12L;
    const LD  x0 = std::log(rmin);
    const LD  xa = std::log(a);
    const LD  step = (xa - x0) / static_cast<LD>(N - 1);
    //2 節点だけ外へ伸ばす。ln a は内点になる。
    std::vector<LD> x(static_cast<std::size_t>(N + 2)), v(static_cast<std::size_t>(N + 2));
    for(int i = 0; i < N + 2; ++i){
        const std::size_t si = static_cast<std::size_t>(i);
        x[si] = (i == N - 1) ? xa : (x0 + step * static_cast<LD>(i));
        v[si] = -V0;
    }
    ThAtomicPotential p;
    p.InitParamsFromGrid(x, v, xa, 0);
    return p;
}

static void testT9()
{
    const LD a = 2.0L, V0 = 1.5L, k = 2.7111L, r0 = 1.0e-7L;
    ThAtomicPotential pin = MakeWell(a, V0);
    ThAtomicPotential ext = MakeWellExt(a, V0);
    check(same_bits(pin.a_bohr_, ext.a_bohr_) && same_bits(pin.ln_a_bohr_, ext.ln_a_bohr_),
          "T9a both fixtures share the same muffin-tin boundary");

    const int ns[3] = {1000, 4000, 16000};
    const LD span = std::log(a) - std::log(r0);
    LD worst = 0.0L;
    for(int l = 0; l <= 3; ++l){
        for(int i = 0; i < 3; ++i){
            ThPhaseShift p1, p2;
            const LD g1 = p1.LogDerivative(pin, l, k, r0, ns[i]);
            const LD g2 = p2.LogDerivative(ext, l, k, r0, ns[i]);
            const LD d  = std::fabs(g1 - g2);
            const LD h  = span / static_cast<LD>(ns[i]);
            const LD predicted = (h / 6.0L) * 2.0L * V0;   //欠陥があるときの大きさ
            std::printf("T9:   l=%d n=%-6d |g_pinned - g_interior| = %.4Le"
                        "   (defect would be %.4Le)\n", l, ns[i], d, predicted);
            if(d > worst) worst = d;
        }
    }
    std::printf("T9: worst difference = %.4Le\n", worst);
    //実測最大 4.9440e-16 に対して 20 倍の余裕を取る。欠陥があるときの
    //5.2535e-04 からは 10 桁離れている。
    check(worst <= 1.0e-14L,
          "T9b V(a) is not dropped when ln a sits on the last node");
}

// =====================================================================
// T10: 数表の点数に対する delta_l の自己収束
// =====================================================================
/*!
 * \brief 数表の点数だけを 16 倍にして delta_l がどれだけ動くかを測る。
 *
 * 切断クーロンには閉じた形の位相シフトが無いので、解析解ではなく自己収束で
 * 補間の寄与を測る。動かないほど補間が収束している。
 *
 * 対数座標に P = r V を張ると純クーロンでは P = -Z が定数になり、3次スプライン
 * が厳密に再現する。したがって点数を変えても delta_l は動かないはずである。
 * S3a-2 以前の r 等間隔の線形補間ではここが有限に残っていた。旧経路の同じ測定は
 * git archive 9fbc910 を清浄な木でビルドして別に行い、実装記録に並べる。
 */
static void testT10()
{
    const LD a = 2.0L, k = 2.7111L, r0 = 1.0e-4L;
    const int Zs[3] = {6, 29, 79};
    LD worst = 0.0L;
    for(int iz = 0; iz < 3; ++iz){
        ThAtomicPotential p1, p2;
        p1.InitCoulomb(Zs[iz], a, r0, 2000);
        p2.InitCoulomb(Zs[iz], a, r0, 32000);
        for(int l = 0; l <= 5; ++l){
            ThPhaseShift s1, s2;
            const LD d1 = s1.ComputePhaseShiftAtL(p1, l, k, r0, 4000);
            const LD d2 = s2.ComputePhaseShiftAtL(p2, l, k, r0, 4000);
            const LD d  = std::fabs(d1 - d2);
            if(d > worst) worst = d;
        }
        std::printf("T10:  Z=%2d  max|delta(N=2000) - delta(N=32000)| = %.4Le\n",
                    Zs[iz], worst);
    }
    check(worst <= 1.0e-17L,
          "T10 the table size does not move delta_l on the log grid");
}

// =====================================================================
int main()
{
    const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();

    testT1();
    testT2();
    testT3();
    testT4();
    testT5();
    testT6();
    testT7();
    testT8();
    testT9();
    testT10();

    const std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
    const double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\n==== failures: %d   elapsed: %.2f s ====\n", g_fail, sec);
    return (g_fail == 0) ? 0 : 1;
}
