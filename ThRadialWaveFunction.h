#ifndef TH_RADIAL_WAVE_FUNCTION_H
#define TH_RADIAL_WAVE_FUNCTION_H

/*!
 * \file ThRadialWaveFunction.h
 * \brief 球対称ポテンシャル中の動径関数を、束縛状態と連続状態の双方について導く。
 *
 * Unit system: ATOMIC UNITS (a.u.)
 *   Length : Bohr,  Energy : Hartree,  hbar = m_e = e = 1
 *
 * =========================================================
 *  層
 * =========================================================
 * 計算層である。GUIツールキットに依存しない (CLAUDE.md 第15節)。
 * 入力は Params に詰め、出力は BoundResult と ContinuumResult で返す。
 *
 * 自前の数値解法は持たない。既存のソルバへ委譲するだけである。
 *
 *   ThRadialBoundState::Solve          束縛状態の Numerov 法
 *   ThPhaseShift::ComputePhaseShiftAtL 連続状態の RK4 と delta_l
 *   ThBessel::sf_sph_bessel            球外解の j_l
 *   ThBessel::sf_sph_neumann           球外解の y_l
 *   ThXalphaPotential::Solve           Xα自己無撞着場
 *   ThAtomicPotential                  P = r V の3次スプライン
 *
 * =========================================================
 *  始状態と終状態を1つのパラメータから導く
 * =========================================================
 * 光電子放出は、同じ原子の同じ場の中で起きる遷移である。始状態の束縛準位も
 * 終状態の連続状態も、同じ場を見ていなければ意味がない。
 * そこで Params を1つにし、BuildPotential が作った ThAtomicPotential を
 * SolveBound と SolveContinuum の双方へ渡す形にした。
 * [ORIG]  * 終状態の連続状態も、同じ自己無撞着場を見ていなければ意味がない。
 *
 * =========================================================
 *  両者が見る場はマフィンティン打ち切り後の V である
 * =========================================================
 * [S7j] 双方が見る場を V_MT(r) に揃えた。V_MT は数表の V を r <= a で、0 を r > a
 * で取る。ThAtomicPotential::GetPotential_hartree がこの関数そのものである。
 *
 * S7i までは SolveBound が数表 pot.V_hartree_ をそのまま Numerov 法へ渡しており、
 * 打ち切りを受けていなかった。一方で連続状態は ThPhaseShift を通じて
 * GetPotential_hartree を呼ぶので打ち切り後の場を見ていた。両者が別の場を見て
 * いたことになる。S7i のレビューの major-1 である。
 *
 * 揃える向きは打ち切り後に一択である。マフィンティン形式は球外で V = 0 を前提に
 * j_l と y_l へ接続するので、連続状態を打ち切り前の場で解くことはできない。
 * 打ち切り前の場で解くには残留イオンのクーロン尾に合わせてクーロン関数 F_l と G_l
 * へ接続する必要があり、ThPhaseShift はそれを持たない。
 *
 * 揃える理由は双極子行列要素の長さ形式と速度形式の一致である。両者を結ぶ恒等式
 *
 *     <f|p|i> = i (E_f - E_i) <f|r|i>
 *
 * は |i> と |f> が同一の H の固有状態であるときにのみ成り立つ。異なる H を使うと
 * 2つの形式が数値誤差を超えて食い違い、実装の健全性を測れなくなる。
 * l' = l +- 1 なので <f|i> = 0 は球面調和関数から従い、直交性は根拠にならない。
 *
 * 代償を書いておく。打ち切り後の準位は孤立原子の準位ではない。Cu の 3d では
 * Integral[u^2 dr] の 7.6% が r > a にあり、V は r = a で 0.60 Hartree 跳ぶ。
 * これは V_MT が自由原子の Xα 場を単に a で切っただけであることの帰結である。
 * 固体中の原子として正しくするには、隣接原子の重ね合わせとマフィンティンゼロを
 * 入れて閉じ込め条件下で SCF を解き直す必要がある。本ヘッダはそこまで持たない。
 *
 * Xα の自己無撞着場は Cu で 0.2 から 0.5 秒かかる。呼び出し側がポテンシャルを
 * 保持すれば、1回解くだけで両方の状態が得られる。
 *
 * =========================================================
 *  遷移チャネル
 * =========================================================
 * 双極子遷移の選択則は Delta l = +-1 である。ValidateChannel が
 * |final_state_l - initial_l| = 1 を課す。
 *
 * [S7j] この検査を SolveContinuum から外した。本ヘッダは MSPEA と Photoionization
 * も共有する計算層であり、位相シフトを l = 0 から l_max まで一括して得たい用途で、
 * 遷移チャネルと無関係な initial_n と initial_l の整合を作らせるべきではない。
 * 選択則は物理なのでここに置き、課すかどうかの判断はアプリ層
 * (RadialWaveFunction_io.h の ValidateApp) が持つ。S7i のレビューの minor-4 による。
 * [ORIG]  * 双極子遷移の選択則は Delta l = +-1 である。Validate は
 * [ORIG]  * |final_state_l - initial_l| = 1 を課す。選択則を満たさない組み合わせは
 * [ORIG]  * 光電子放出として起きないので、入口で拒否する。
 *
 * =========================================================
 *  接続の規約 (連続状態)
 * =========================================================
 * 球外解を振幅1に正規化し、球内解をそれに合わせて拡大縮小する。
 *
 *     R_l^out(r) = cos(delta) j_l(kr) - sin(delta) y_l(kr)
 *     C          = R_l^out(a) / R_l^in(a)
 *
 * 球内解の全体のスケールは初期条件 L(x0) = 1 で決まる任意量なので、C を掛けても
 * 対数微分は変わらない。この規約を採ると漸近形が閉形式になる。
 * rho = k r -> 無限大 で j_l -> sin(rho - l pi/2)/rho、y_l -> -cos(rho - l pi/2)/rho
 * だから
 *
 *     u_l(r) = r R_l(r) -> (1/k) sin(k r - l pi/2 + delta)
 *
 * である。位相シフトが無い場合は delta = 0 にあたり
 *
 *     u_l^free(r) = r j_l(k r) -> (1/k) sin(k r - l pi/2)
 *
 * になる。節のずれは漸近的に delta/k である。
 *
 * ここでの u の次元は Bohr である。エネルギー規格化
 * u -> sqrt(2/(pi k)) sin(k r - l pi/2 + delta) の規約ではない。
 *
 * =========================================================
 *  球外解を r >= a でのみ評価する
 * =========================================================
 * y_l(rho) は rho -> 0 で発散する。球外解の標本点は [a, r_max] に限る。
 * 球内は ThPhaseShift のRK4の記録をそのまま使うので、y_l を小さい r で呼ぶ経路が
 * そもそも存在しない。
 *
 * 一方 j_l は原点で正則なので、位相シフトが無い場合の波 r j_l(kr) は [r0, r_max] の
 * 全域で評価してよい。free_wave だけが球内にも伸びるのはこのためである。
 *
 * =========================================================
 *  位相シフトの分枝
 * =========================================================
 * delta_rad は ThPhaseShift::ComputePhaseShiftAtL が返す主値 (-pi/2, pi/2) である。
 * Levinsonの定理により強い引力では |delta_l| が pi/2 を超えうるので、そのときの
 * delta_rad は真の値から pi の整数倍だけずれる。
 * 節のずれは pi/k の周期を持つので、可視化には主値で足りる。
 * 分枝に依らない量が要る場合のために exp2i_delta を併せて返す。
 * exp(2 i delta) は delta -> delta + pi で不変なので、主値から作っても真値である。
 *
 * =========================================================
 *  由来
 * =========================================================
 * S6 から S7h までの ThFinalStateRadial.h を分解して作った。
 * 共通部と両状態の解法を本ヘッダへ、終状態の取りまとめを
 * RadialWaveFunction/FinalState.h へ、始状態の取りまとめを
 * RadialWaveFunction/InitialState.h へ移した。
 * ThFinalStateRadial.h は S7i で廃止した。内容は git の履歴にある。
 */

#include "ThAtomicPotential.h"
#include "PhysicalConst.h"
#include "ThPhaseShift.h"
#include "ThRadialBoundState.h"
#include "ThXalphaPotential.h"
#include "th_bessel.h"

#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace ThRadialWaveFunction {

//! ポテンシャルの作り方。
enum PotentialForm
{
    xalpha  = 0,   //!< Xα自己無撞着場。1 <= Z <= 92
    coulomb = 1    //!< 切断クーロン V = -Z/r。Z >= 0。Z = 0 は自由粒子
};

//  [S7i] 定数の接頭辞 k を外し、小文字スネークケースにした。PhysicalConst.h の
//  cnst::pi、cnst::hartree_to_ev と同じ形である。ユーザーの指示による。
//! Xα の自己無撞着場を解く格子。内端 <= 1e-4 Bohr、外端 >= 20 Bohr が要る。
constexpr long double scf_r_min_bohr = 1.0e-6L;
constexpr long double scf_r_max_bohr = 50.0L;
constexpr int         scf_points     = 1200;

//! 1本の曲線。r_bohr と y は同じ長さである。
struct Curve
{
    std::vector<long double> r_bohr;   //!< 横軸 [Bohr]
    std::vector<long double> y;        //!< 縦軸
    std::size_t size() const { return r_bohr.size(); }
    void clear() { r_bohr.clear(); y.clear(); }
};

/*!
 * \brief 始状態と終状態の双方が読むパラメータ。12項目。
 *
 * 既定値は Cu、マフィンティン半径2 Bohr、始状態 3d、終状態 l' = 1、100 eV である。
 * 3d から l' = 1 は Delta l = -1 にあたり、双極子選択則を満たす。
 *
 * r0_bohr には下限がある。ポテンシャルの数表の内端より内側を指定してはならない。
 * xalpha では SCF 格子の内端 scf_r_min_bohr (1e-6 Bohr) であり、coulomb では
 * InitCoulomb が r0_bohr 自身から格子を張るので制約にならない。
 * 検査は CheckInnerEnd が行う (Validate は pot を知らない) 。
 *
 * n_step_inside と n_step_outside は int である。ステップ数が int の表現範囲に
 * 収まることを前提とする。Validate は下限 (1 以上) しか課さない。上限側では
 * n_step_inside + 1 と n_step_outside + 1、および球内と球外の点数の和が
 * 桁あふれしうるが、ここでは検査しない。アプリ層の入口が上限を課す。
 */
struct Params
{
    //  --- ポテンシャル ---
    int           Z              = 29;        //!< 原子番号
    PotentialForm form           = xalpha;    //!< ポテンシャルの作り方
    long double   alpha          = ThXalphaPotential::kAlphaEmpirical;  //!< Xα の係数
    long double   a_bohr         = 2.0L;      //!< マフィンティン半径 [Bohr]
    long double   r0_bohr        = 1.0e-4L;   //!< 球内積分の内端 [Bohr]
    int           n_step_inside  = 4000;      //!< 球内の描画ステップ数 (RK4)

    //  --- 終状態 (連続) ---
    int           final_state_l  = 1;         //!< 終状態の方位量子数 l'
    long double   Ek_eV          = 100.0L;    //!< 運動エネルギー [eV]
    long double   r_max_bohr     = 10.0L;     //!< 球外の描画範囲の外端 [Bohr]
    int           n_step_outside = 2000;      //!< 球外の描画ステップ数

    //  --- 始状態 (束縛) ---
    int           initial_n      = 3;         //!< 始状態の主量子数 n
    int           initial_l      = 2;         //!< 始状態の方位量子数 l
};

/*!
 * \brief 束縛状態の動径関数。
 *
 * u は ThRadialBoundState::Solve が Integral[u^2 dr] = 1 に正規化して返したもの
 * である。R = u / r をここで作る。格子はポテンシャルの数表そのものである。
 */
struct BoundResult
{
    Curve       R;                    //!< R_{nl}(r)
    Curve       u;                    //!< u = r R
    long double eps_hartree = 0.0L;   //!< 固有値 [Hartree]
    int         nodes       = -1;     //!< u の節の数。n - l - 1 に一致するべき値
    bool        converged   = false;  //!< 第2段が収束したか
};

/*!
 * \brief 連続状態の動径関数。
 *
 * 曲線の定義域は次である。
 *
 *   R_inside、u_inside      [r0, a]        球内。ln r 等間隔
 *   R_outside、u_outside    [a, r_max]     球外。r 等間隔
 *   free_wave               [r0, r_max]    球内と球外をつないだ格子
 *   asymptotic              [a, r_max]     球外の格子
 *   V_hartree               [r0, r_max]    free_wave と同じ格子。a より外は 0
 *
 * 球内と球外を1本に繋いだ曲線は返さない。呼び出し側が必要なら連結できるが、
 * 逆はできないためである。描画で1本に見せたい場合は、2本を同じ色で描けば
 * よい。接続の規約により R_inside(a) = R_outside(a) が厳密に成り立つので、
 * 端点は一致する。
 */
struct ContinuumResult
{
    Curve R_inside;      //!< C e^{l x} L(x)
    Curve u_inside;      //!< C e^{(l+1) x} L(x)
    Curve R_outside;     //!< cos(delta) j_l - sin(delta) y_l
    Curve u_outside;     //!< r R_outside
    Curve free_wave;     //!< 位相シフトが無い場合 r j_l(k r)
    Curve asymptotic;    //!< sin(k r - l pi/2 + delta)/k
    Curve V_hartree;     //!< ポテンシャル

    long double delta_rad = 0.0L;                    //!< 位相シフトの主値 [rad]
    std::complex<long double> exp2i_delta = 1.0L;    //!< exp(2 i delta)。分枝に依らない
    long double gamma       = 0.0L;                  //!< R_l'(a)/R_l(a) [Bohr^-1]
    long double k_bohr_inv  = 0.0L;                  //!< 波数 [Bohr^-1]
    long double scale_inside = 1.0L;                 //!< 球内解に掛けた C
};

// ---------------------------------------------------------------------
//  引数検査
// ---------------------------------------------------------------------
/*!
 * \brief xalpha の基底状態配置で占有される最大の主量子数を返す。1 <= Z <= 92。
 *
 * [S7j] 始状態の n の上限を Z から決めるために足した。ユーザーの指示による。
 *
 * 出どころは ThXalphaPotential::GroundConfiguration であり、Madelung 順に実測の
 * 補正表を加えた基底状態配置を返す。q = 0 の殻は含まれないので、Pd のように
 * 5s の2電子がすべて 4d へ移る元素では 5 ではなく 4 になる。
 *
 * l には上限を課さない。Cu の n = 4 で l = 1 (4p) は占有されていないが受理する。
 * Xα の場で束縛しなければ SolveBound が std::runtime_error で送出する。
 * 占有殻に限る案は採らなかった。ユーザーの選択による。
 */
inline int MaxInitialN(int Z)
{
    const std::vector<ThXalphaPotential::Shell> sh =
        ThXalphaPotential::GroundConfiguration(Z);   //  Z の範囲はここで検査される
    int nmax = 0;
    for(int i = 0; i < static_cast<int>(sh.size()); ++i){
        const std::size_t s = static_cast<std::size_t>(i);
        if(sh[s].n > nmax) nmax = sh[s].n;
    }
    return nmax;
}

/*!
 * \brief 束縛状態と連続状態に共通する契約を検査する。
 *
 * 違反は std::invalid_argument で送出する。
 *
 * alpha と Z の範囲は form によって変わる。alpha は xalpha のときだけ意味を持つ
 * ので、coulomb では検査しない。Z は xalpha が 1 から 92 (GroundConfiguration の
 * 定義域)、coulomb が 0 以上 (0 は V = 0 の自由粒子) である。
 *
 * [S7j] 終状態だけに関わる項目 (final_state_l、Ek_eV) を ValidateContinuum へ、
 * 始状態だけに関わる項目 (initial_n、initial_l) を ValidateBound へ、遷移チャネル
 * を ValidateChannel へ移した。本関数はポテンシャルの構築に要る項目だけを見る。
 * S7i のレビューの minor-4 と minor-5 による。呼ぶ側は次である。
 *
 *   BuildPotential     Validate
 *   SolveContinuum     ValidateContinuum (内部で Validate)
 *   SolveBound         ValidateBound     (内部で Validate)
 *   アプリ層           上の3本と ValidateChannel
 *
 * [ORIG]  * \brief Params の契約を検査する。違反は std::invalid_argument で送出する。
 * [ORIG]  * 始状態については 0 <= l < n を課す。束縛状態が存在する条件である。
 * [ORIG]  * さらに |l' - l| = 1 を課す。双極子選択則であり、これを満たさない組み合わせは
 * [ORIG]  * 光電子放出として起きない。
 */
inline void Validate(const Params &p)
{
    const std::string tag = "ThRadialWaveFunction::Validate: ";
    if(!(p.r0_bohr > 0.0L))          throw std::invalid_argument(tag + "r0_bohr <= 0");
// [ORIG]     if(p.final_state_l < 0)          throw std::invalid_argument(tag + "final_state_l < 0");
// [ORIG]     if(!(p.Ek_eV > 0.0L))            throw std::invalid_argument(tag + "Ek_eV <= 0");
    if(!(p.a_bohr > p.r0_bohr))      throw std::invalid_argument(tag + "a_bohr <= r0_bohr");
    if(!(p.r_max_bohr > p.a_bohr))   throw std::invalid_argument(tag + "r_max_bohr <= a_bohr");
    if(p.n_step_inside  < 1)         throw std::invalid_argument(tag + "n_step_inside < 1");
    if(p.n_step_outside < 1)         throw std::invalid_argument(tag + "n_step_outside < 1");
    if(!std::isfinite(p.a_bohr)
       || !std::isfinite(p.r0_bohr) || !std::isfinite(p.r_max_bohr)){
        throw std::invalid_argument(tag + "non-finite value in the parameters");
    }
// [ORIG]     if(!std::isfinite(p.a_bohr) || !std::isfinite(p.Ek_eV)
// [ORIG]        || !std::isfinite(p.r0_bohr) || !std::isfinite(p.r_max_bohr)){
    if(p.form == xalpha){
        if(p.Z < 1 || p.Z > 92)      throw std::invalid_argument(tag + "Z is out of [1, 92] for xalpha");
        if(!std::isfinite(p.alpha) || p.alpha < 0.0L || p.alpha > 1.0L){
            throw std::invalid_argument(tag + "alpha must lie in [0, 1]");
        }
    }else{
        if(p.Z < 0)                  throw std::invalid_argument(tag + "Z < 0 for coulomb");
    }
}
// [ORIG]     //  [S7i] 始状態と遷移チャネル。
// [ORIG]     if(p.initial_n < 1)              throw std::invalid_argument(tag + "initial_n < 1");
// [ORIG]     if(p.initial_l < 0)              throw std::invalid_argument(tag + "initial_l < 0");
// [ORIG]     if(p.initial_l >= p.initial_n){
// [ORIG]         throw std::invalid_argument(tag + "initial_l must be less than initial_n");
// [ORIG]     }
// [ORIG]     if(std::abs(p.final_state_l - p.initial_l) != 1){
// [ORIG]         char buf[160];
// [ORIG]         std::snprintf(buf, sizeof(buf),
// [ORIG]                       "the dipole selection rule requires |final_state_l - initial_l| = 1, "
// [ORIG]                       "got final_state_l = %d and initial_l = %d",
// [ORIG]                       p.final_state_l, p.initial_l);
// [ORIG]         throw std::invalid_argument(tag + buf);
// [ORIG]     }
// [ORIG] }

/*!
 * \brief 連続状態に固有の契約を検査する。Validate を含む。
 *
 * [S7j] 遷移チャネルは見ない。位相シフトだけが欲しい呼び出し側が initial_n と
 * initial_l を整えずに済むようにするためである。S7i のレビューの minor-4 による。
 */
inline void ValidateContinuum(const Params &p)
{
    Validate(p);
    const std::string tag = "ThRadialWaveFunction::ValidateContinuum: ";
    if(p.final_state_l < 0)          throw std::invalid_argument(tag + "final_state_l < 0");
    if(!(p.Ek_eV > 0.0L))            throw std::invalid_argument(tag + "Ek_eV <= 0");
    if(!std::isfinite(p.Ek_eV))      throw std::invalid_argument(tag + "Ek_eV is not finite");
}

/*!
 * \brief 束縛状態に固有の契約を検査する。Validate を含む。
 *
 * 0 <= l < n は束縛状態が存在する条件である。
 *
 * [S7j] xalpha ではさらに n <= MaxInitialN(Z) を課す。Z が決まれば占有される殻が
 * 決まるので、その外側の n を入口で拒否する。ユーザーの指示による。
 * coulomb は基底状態配置を持たず Z = 0 も合法値なので、この上限は課さない。
 */
inline void ValidateBound(const Params &p)
{
    Validate(p);
    const std::string tag = "ThRadialWaveFunction::ValidateBound: ";
    if(p.initial_n < 1)              throw std::invalid_argument(tag + "initial_n < 1");
    if(p.initial_l < 0)              throw std::invalid_argument(tag + "initial_l < 0");
    if(p.initial_l >= p.initial_n){
        throw std::invalid_argument(tag + "initial_l must be less than initial_n");
    }
    if(p.form == xalpha){
        const int nmax = MaxInitialN(p.Z);
        if(p.initial_n > nmax){
            char buf[176];
            std::snprintf(buf, sizeof(buf),
                          "initial_n = %d exceeds the outermost occupied shell of Z = %d "
                          "(the ground configuration reaches n = %d)",
                          p.initial_n, p.Z, nmax);
            throw std::invalid_argument(tag + buf);
        }
    }
}

/*!
 * \brief 遷移チャネルの選択則 |l' - l| = 1 を検査する。
 *
 * [S7j] Validate から切り出した。課すのはアプリ層の判断である。本ヘッダを
 * 位相シフトの計算だけに使う呼び出し側は、これを呼ばない。
 * S7i のレビューの minor-4 による。
 */
inline void ValidateChannel(const Params &p)
{
    const std::string tag = "ThRadialWaveFunction::ValidateChannel: ";
    if(std::abs(p.final_state_l - p.initial_l) != 1){
        char buf[160];
        std::snprintf(buf, sizeof(buf),
                      "the dipole selection rule requires |final_state_l - initial_l| = 1, "
                      "got final_state_l = %d and initial_l = %d",
                      p.final_state_l, p.initial_l);
        throw std::invalid_argument(tag + buf);
    }
}

// ---------------------------------------------------------------------
//  ポテンシャルの構築
// ---------------------------------------------------------------------
/*!
 * \brief Params からポテンシャルを作って out へ入れる。
 *
 * xalpha は [1e-6, 50] Bohr の対数格子で自己無撞着場を解き、得た数表をそのまま
 * InitParamsFromGrid へ渡して ln_a_bohr = ln a を指定する。
 * GetPotential_hartree は r > a_bohr_ で 0 を返すので、マフィンティンの打ち切りは
 * ここで自動的に起きる。SCF の格子は a より広いが、a より外の数表は評価されない。
 *
 * coulomb は InitCoulomb をそのまま呼ぶ。格子は [r0, a] である。
 * Z = 0 では V が全域 0 になり、自由粒子の検査に使える。
 *
 * 収束しなかった場合は std::runtime_error を送出する。無言で未収束の場を返さない。
 */
inline void BuildPotential(const Params &p, ThAtomicPotential &out)
{
    Validate(p);
    if(p.form == coulomb){
        out.InitCoulomb(p.Z, p.a_bohr, p.r0_bohr, p.n_step_inside + 1);
        return;
    }
    std::vector<long double> x((std::size_t)scf_points);
    const long double x0 = std::log(scf_r_min_bohr);
    const long double x1 = std::log(scf_r_max_bohr);
    for(int i = 0; i < scf_points; ++i){
        x[(std::size_t)i] = x0 + (x1 - x0) * i / (scf_points - 1);
    }
    const ThXalphaPotential::ScfResult scf =
        ThXalphaPotential::Solve(x, p.Z, p.alpha);
    if(!scf.converged){
        throw std::runtime_error("ThRadialWaveFunction::BuildPotential: the Xalpha SCF did not converge");
    }
    out.InitParamsFromGrid(x, scf.V_hartree, std::log(p.a_bohr), p.Z,
                           ThCubicSpline::kNotAKnot);
}

/*!
 * \brief r0 が数表の内端より内側でないことを確かめる。違反は送出する。
 *
 * ThAtomicPotential::GetPotential_hartree は x < ln r_min で数表の先頭値を返すので、
 * 送出しないと r < r_min で V が定数へ張り付き、ポテンシャルの図が芯の内側で
 * 発散しない誤った形になる。例として Cu、xalpha、r0 = 1e-7 Bohr では内端の rV が
 * -28.999891 から -2.899989 へ落ちる。位相シフトへの影響は 1e-13 以下であり、
 * 誤るのは図である。
 *
 * 比較は対数座標で行う。r_bohr_[i] は exp(ln_r_bohr_[i]) から導かれるので、r で
 * 比べると境界で 1 ulp ずれる。対数座標でも境界は全ビット一致しない。
 * BuildPotential の x0 は constexpr の scf_r_min_bohr から作るためコンパイル時に
 * 正しく丸められるのに対し、ここの std::log(p.r0_bohr) は実行時の libm を通る。
 * 実測で 1 ulp (8.7e-19) ずれる。そこで x で数 ulp の余裕を持たせる。
 * 物理的に意味のある逸脱は格子の刻み (1e-6 から 50 Bohr を 1200 点なら x で
 * 0.0146) の水準であり、r0 を 1 桁下げるだけでも ln(10) = 2.30 になる。
 * 余裕とは 17 桁離れている。r0 = scf_r_min_bohr ちょうどは受理する。
 */
inline void CheckInnerEnd(const Params &p, const ThAtomicPotential &pot)
{
    const std::string tag = "ThRadialWaveFunction::CheckInnerEnd: ";
    if(!pot.SplineP().IsReady() || pot.ln_r_bohr_.empty()){
        throw std::invalid_argument(tag + "the potential is not initialized");
    }
    if(std::fabs(pot.a_bohr_ - p.a_bohr) > 1.0e-15L * p.a_bohr){
        throw std::invalid_argument(tag + "a_bohr differs between Params and the potential");
    }
    const long double x_r0  = std::log(p.r0_bohr);
    const long double x_min = pot.ln_r_bohr_.front();
    const long double x_scale = (std::fabs(x_min) > 1.0L) ? std::fabs(x_min) : 1.0L;
    const long double x_tol = 8.0L * std::numeric_limits<long double>::epsilon() * x_scale;
    if(x_r0 < x_min - x_tol){
        char buf[192];
        std::snprintf(buf, sizeof(buf),
                      "r0_bohr = %.6Le is inside the inner end of the potential grid (%.6Le Bohr)",
                      p.r0_bohr, std::exp(x_min));
        throw std::invalid_argument(tag + buf);
    }
}

/*!
 * \brief 与えられた格子の上で V を標本化する。
 *
 * 格子を引数に取るのは、束縛状態と連続状態で格子が違うためである。
 * 連続状態は球内と球外を繋いだ格子、束縛状態は数表そのものの格子を使う。
 */
inline Curve SampleV(const ThAtomicPotential &pot,
                     const std::vector<long double> &r_bohr)
{
    Curve out;
    const int n = static_cast<int>(r_bohr.size());
    out.r_bohr = r_bohr;
    out.y.resize(static_cast<std::size_t>(n));
    for(int i = 0; i < n; ++i){
        const std::size_t s = static_cast<std::size_t>(i);
        out.y[s] = pot.GetPotential_hartree(r_bohr[s]);
    }
    return out;
}

// ---------------------------------------------------------------------
//  束縛状態
// ---------------------------------------------------------------------
/*!
 * \brief 始状態の動径関数を解く。ThRadialBoundState::Solve へ委譲する。
 *
 * 格子はポテンシャルの数表そのものである。
 *
 * [S7j] 渡す V を数表 pot.V_hartree_ から SampleV(pot, pot.r_bohr_).y へ変えた。
 * SampleV は GetPotential_hartree を通るので、r > a で 0 になる。終状態が見るのと
 * 同一の関数から標本化された V_MT を見ることになる。S7i のレビューの major-1 に
 * よる。詳細は本ファイル冒頭の doc にある。
 * [ORIG]  * 格子はポテンシャルの数表そのものである。終状態と同じ場を見る。
 *
 * r <= a では数表の値がそのまま戻る。3次スプラインは節点を厳密に通るので、
 * P(x_i)/r_i は V_hartree_[i] と一致する。動くのは r > a の部分だけである。
 *
 * coulomb では格子が [r0, a] に切られているので打ち切りは何もせず、数値は動かない。
 * 計算はできるが、束縛状態がマフィンティン球の内側に閉じ込められるので孤立原子の
 * 束縛準位ではない。xalpha では格子が [1e-6, 50] Bohr なので、a より外の 218点
 * (既定値の場合) が 0 に落ちる。xalpha でも閉じ込められる点は同じで、違うのは
 * 格子の外端だけである。
 * [ORIG]  * coulomb では格子が [r0, a] に切られているので、束縛状態がマフィンティン球の
 * [ORIG]  * 内側に閉じ込められる。計算はできるが、孤立原子の束縛準位ではない。
 * [ORIG]  * xalpha では [1e-6, 50] Bohr なので、外側の減衰まで格子に載る。
 *
 * [S7j] 入口検査を SolveContinuum と同じ水準に揃えた。ValidateBound と、ポテンシャル
 * の3本の配列の長さの一致、および a_bohr の一致を見る。ThAtomicPotential のメンバは
 * すべて public なので、長さの一致はクラス外から破れる。S7i のレビューの minor-5 に
 * よる。
 *
 * 収束しなかった場合は std::runtime_error を送出する。無言で未収束の準位を
 * 返さない。BuildPotential が Xα の未収束で送出するのと同じ形である。
 */
inline BoundResult SolveBound(const Params &p, const ThAtomicPotential &pot)
{
    const std::string tag = "ThRadialWaveFunction::SolveBound: ";
    ValidateBound(p);
    if(!pot.SplineP().IsReady() || pot.ln_r_bohr_.empty()){
        throw std::invalid_argument(tag + "the potential is not initialized");
    }
    if(pot.r_bohr_.size() != pot.ln_r_bohr_.size()
       || pot.V_hartree_.size() != pot.ln_r_bohr_.size()){
        throw std::invalid_argument(tag + "the potential arrays have inconsistent lengths");
    }
    if(std::fabs(pot.a_bohr_ - p.a_bohr) > 1.0e-15L * p.a_bohr){
        throw std::invalid_argument(tag + "a_bohr differs between Params and the potential");
    }
    //  [S7j] 終状態と同じ V_MT を見る。GetPotential_hartree が r > a で 0 を返す。
    const Curve v_mt = SampleV(pot, pot.r_bohr_);
    const ThRadialBoundState::Level lv =
        ThRadialBoundState::Solve(pot.ln_r_bohr_, v_mt.y,
                                  p.initial_n, p.initial_l);
// [ORIG]     const ThRadialBoundState::Level lv =
// [ORIG]         ThRadialBoundState::Solve(pot.ln_r_bohr_, pot.V_hartree_,
// [ORIG]                                   p.initial_n, p.initial_l);
    if(!lv.converged){
        char buf[160];
        std::snprintf(buf, sizeof(buf),
                      "the bound state (n = %d, l = %d) did not converge",
                      p.initial_n, p.initial_l);
        throw std::runtime_error(tag + buf);
    }

    BoundResult out;
    out.eps_hartree = lv.eps_hartree;
    out.nodes       = lv.nodes;
    out.converged   = lv.converged;

    const int n = static_cast<int>(lv.u.size());
    out.R.r_bohr.resize(static_cast<std::size_t>(n));
    out.R.y.resize(static_cast<std::size_t>(n));
    out.u.r_bohr.resize(static_cast<std::size_t>(n));
    out.u.y.resize(static_cast<std::size_t>(n));
    for(int i = 0; i < n; ++i){
        const std::size_t s = static_cast<std::size_t>(i);
        const long double r = pot.r_bohr_[s];
        out.u.r_bohr[s] = r;
        out.u.y[s]      = lv.u[s];
        out.R.r_bohr[s] = r;
        out.R.y[s]      = lv.u[s] / r;   //  R = u / r
    }
    return out;
}

// ---------------------------------------------------------------------
//  連続状態
// ---------------------------------------------------------------------
/*!
 * \brief 終状態の動径関数を解く。ThPhaseShift と th_bessel へ委譲する。
 *
 * pot のマフィンティン半径 pot.a_bohr_ を使う。p.a_bohr とは独立に決まる量なので、
 * 食い違う場合は CheckInnerEnd が送出する。BuildPotential を通せば必ず一致する。
 */
inline ContinuumResult SolveContinuum(const Params &p, const ThAtomicPotential &pot)
{
    const std::string tag = "ThRadialWaveFunction::SolveContinuum: ";
    ValidateContinuum(p);
// [ORIG]     Validate(p);
    CheckInnerEnd(p, pot);

    const int l  = p.final_state_l;
    //  E = k^2/2 (原子単位) より k = sqrt(2E)。eV から Hartree は cnst::hartree_to_ev で割る。
    const long double k = std::sqrt(2.0L * p.Ek_eV / cnst::hartree_to_ev);

    ContinuumResult out;
    out.k_bohr_inv = k;

    //  --- 球内。RK4 の記録をそのまま使う ---
    ThPhaseShift ps;
    out.delta_rad = ps.ComputePhaseShiftAtL(pot, l, k, p.r0_bohr, p.n_step_inside, true);
    out.exp2i_delta = std::polar(1.0L, 2.0L * out.delta_rad);
    const ThPhaseShift::Profile &pf = ps.GetProfile();
    if(pf.size() < 2) throw std::runtime_error(tag + "the inside profile is empty");
    if(pf.L.back() == 0.0L){
        throw std::runtime_error(tag + "the inside solution vanishes at the muffin-tin radius");
    }
    //  gamma = ( l + dL/dx (x_a) / L(x_a) ) / a。ThPhaseShift.h 118行と同じ式である。
    out.gamma = ((long double)l + pf.dL.back() / pf.L.back()) / p.a_bohr;

    //  for 文のイタレーションには int を使う (本プロジェクトの規約) 。
    const int ni = (int)pf.size();
    out.R_inside.r_bohr.resize((std::size_t)ni);  out.R_inside.y.resize((std::size_t)ni);
    out.u_inside.r_bohr.resize((std::size_t)ni);  out.u_inside.y.resize((std::size_t)ni);
    for(int i = 0; i < ni; ++i){
        const std::size_t s = (std::size_t)i;
        const long double x = pf.ln_r[s];
        const long double r = std::exp(x);
        //  R_l = e^{l x} L、u_l = r R_l。Profile が u を持たないのは、大きい l で
        //  e^{(l+1)x} がアンダーフローするためである (ThPhaseShift.h 217行)。
        const long double R = std::exp((long double)l * x) * pf.L[s];
        out.R_inside.r_bohr[s] = r;   out.R_inside.y[s] = R;
        out.u_inside.r_bohr[s] = r;   out.u_inside.y[s] = r * R;
    }

    //  --- 球外。標本点は [a, r_max] に限る。y_l は原点で発散する ---
    const long double cd = std::cos(out.delta_rad);
    const long double sd = std::sin(out.delta_rad);
    const int no = p.n_step_outside + 1;
    out.R_outside.r_bohr.resize((std::size_t)no);  out.R_outside.y.resize((std::size_t)no);
    out.u_outside.r_bohr.resize((std::size_t)no);  out.u_outside.y.resize((std::size_t)no);
    out.asymptotic.r_bohr.resize((std::size_t)no); out.asymptotic.y.resize((std::size_t)no);
    std::vector<long double> jb, yb;
    for(int i = 0; i < no; ++i){
        const std::size_t s = (std::size_t)i;
        //  端は乗加算の丸めを避けて a と r_max そのものを置く。
        long double r;
        if(i == 0)            r = p.a_bohr;
        else if(i + 1 == no)  r = p.r_max_bohr;
        else r = p.a_bohr + (p.r_max_bohr - p.a_bohr) * (long double)i / (long double)p.n_step_outside;
        ThBessel::sf_sph_bessel(l, k * r, jb);
        ThBessel::sf_sph_neumann(l, k * r, yb);
        const long double R = cd * jb[(std::size_t)l] - sd * yb[(std::size_t)l];
        out.R_outside.r_bohr[s] = r;  out.R_outside.y[s] = R;
        out.u_outside.r_bohr[s] = r;  out.u_outside.y[s] = r * R;
        out.asymptotic.r_bohr[s] = r;
        out.asymptotic.y[s] = std::sin(k * r - 0.5L * cnst::pi * (long double)l + out.delta_rad) / k;
    }

    //  --- 接続。球外を振幅1として球内を合わせる ---
    const long double R_in_a = out.R_inside.y.back();
    if(R_in_a == 0.0L){
        throw std::runtime_error(tag + "the inside solution vanishes at the muffin-tin radius");
    }
    out.scale_inside = out.R_outside.y.front() / R_in_a;
    for(int i = 0; i < ni; ++i){
        const std::size_t s = (std::size_t)i;
        out.R_inside.y[s] *= out.scale_inside;
        out.u_inside.y[s] *= out.scale_inside;
    }

    //  --- 球内と球外をつないだ格子。r = a は両者に現れるので球外側の先頭を落とす ---
    std::vector<long double> grid;
    grid.reserve((std::size_t)(ni + no - 1));
    for(int i = 0; i < ni; ++i) grid.push_back(out.R_inside.r_bohr[(std::size_t)i]);
    for(int i = 1; i < no; ++i) grid.push_back(out.R_outside.r_bohr[(std::size_t)i]);

    //  --- ポテンシャル ---
    out.V_hartree = SampleV(pot, grid);

    //  --- 位相シフトが無い場合の波。j_l は原点で正則なので全域で評価できる ---
    const int nw = (int)grid.size();
    out.free_wave.r_bohr = grid;
    out.free_wave.y.resize((std::size_t)nw);
    for(int i = 0; i < nw; ++i){
        const std::size_t s = (std::size_t)i;
        const long double r = grid[s];
        ThBessel::sf_sph_bessel(l, k * r, jb);
        out.free_wave.y[s] = r * jb[(std::size_t)l];
    }
    return out;
}

} // namespace ThRadialWaveFunction

#endif // TH_RADIAL_WAVE_FUNCTION_H
