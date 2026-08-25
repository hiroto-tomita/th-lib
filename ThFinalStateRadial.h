#ifndef TH_FINAL_STATE_RADIAL_H
#define TH_FINAL_STATE_RADIAL_H

/*!
 * \file ThFinalStateRadial.h
 * \brief 光電子放出過程の終状態の動径関数を、3つのグラフ分のデータとして組み立てる。
 *
 * Unit system: ATOMIC UNITS (a.u.)
 *   Length : Bohr,  Energy : Hartree,  hbar = m_e = e = 1
 *
 * =========================================================
 *  層
 * =========================================================
 * 計算層である。GUIツールキットに依存しない (CLAUDE.md 第15節)。
 * 入力は Params に詰め、出力は Result で返す。Widget も Window も受け取らない。
 *
 * 自前の数値計算は持たない。既存資産を組み合わせて描画用の配列にするだけである。
 *
 *   ThXalphaPotential::Solve       Xα自己無撞着場
 *   ThAtomicPotential              P = r V の3次スプライン
 *   ThPhaseShift::ComputePhaseShiftAtL  球内解のRK4と delta_l
 *   ThBessel::sf_sph_bessel        球外解の j_l
 *   ThBessel::sf_sph_neumann       球外解の y_l
 *
 * =========================================================
 *  3つのグラフ
 * =========================================================
 * 1. 動径関数。R_l(r) と u_l(r) = r R_l(r) を球内と球外で分けて返す。
 *    u = r R の置換が原点近傍に何をしているかを見る。
 * 2. ポテンシャル。V(r) を返す。換算ポテンシャル U = (2m/hbar^2) V は返さない。
 * 3. 放出波の振動。実際の u_l と、位相シフトが無い場合の波 r j_l(kr) と、
 *    漸近形 sin(kr - l pi/2 + delta)/k の3本を返す。
 *    delta_l が節の位置のずれとして現れることを見る。
 *
 * =========================================================
 *  接続の規約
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
 * になる。節のずれは漸近的に delta/k である。これがグラフ3の主眼である。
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
 *  ポテンシャルの構築を分けてある理由
 * =========================================================
 * BuildPotential と CalcWithPotential を分けてあるのは、Xα の自己無撞着場が
 * Cu で 0.2 から 0.5 秒かかるためである。a、final_state_l、Ek_eV だけを動かす
 * 場合はポテンシャルが変わらないので、呼び出し側が ThAtomicPotential を保持して
 * CalcWithPotential を呼べば解き直しを避けられる。
 * Calc は両方を続けて呼ぶだけの入口である。
 *
 * =========================================================
 *  ここに無いもの
 * =========================================================
 * TMSP62 数表を入力に取る経路は持たない。S3d の調査により、数表は83元素のうち
 * 20元素で自己無撞着なXαポテンシャルになっていないと判断した。
 * ThAtomicPotential::InitParamsFromGrid は公開のままなので、呼び出し側が自前の
 * 数表を張って CalcWithPotential へ渡すことは妨げない。
 */

#include "ThAtomicPotential.h"
#include "PhysicalConst.h"
#include "ThPhaseShift.h"
#include "ThXalphaPotential.h"
#include "th_bessel.h"

#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace ThFinalStateRadial {

//! ポテンシャルの作り方。
enum PotentialForm
{
    kXalpha  = 0,   //!< Xα自己無撞着場。1 <= Z <= 92
    kCoulomb = 1    //!< 切断クーロン V = -Z/r。Z >= 0。Z = 0 は自由粒子
};

//! Xα の自己無撞着場を解く格子。内端 <= 1e-4 Bohr、外端 >= 20 Bohr が要る。
constexpr long double kScfRMinBohr = 1.0e-6L;
constexpr long double kScfRMaxBohr = 50.0L;
constexpr int         kScfPoints   = 1200;

/*!
 * \brief 入力パラメータ。
 *
 * 既定値は Cu、マフィンティン半径2 Bohr、l' = 1、100 eV である。
 *
 * r0_bohr には下限がある。ポテンシャルの数表の内端より内側を指定しては
 * ならない。kXalpha では SCF 格子の内端 kScfRMinBohr (1e-6 Bohr) であり、
 * kCoulomb では InitCoulomb が r0_bohr 自身から格子を張るので制約にならない。
 * 検査は CalcWithPotential が行う (Validate は pot を知らない) 。
 *
 * n_step_inside と n_step_outside は int である。ステップ数が int の表現範囲に
 * 収まることを前提とする。Validate は下限 (1 以上) しか課さない。上限側では
 * n_step_inside + 1 (BuildPotential が InitCoulomb へ渡す) 、n_step_outside + 1、
 * および球内と球外の点数の和が桁あふれしうるが、検査しない。
 * [ORIG]  * n_step_outside + 1 と、球内と球外の点数の和が桁あふれしうるが、検査しない。
 * 下流の ThAtomicPotential::InitCoulomb と ThPhaseShift::ComputePhaseShiftAtL が
 * どちらも int を取るので、型を広げても実効の上限は変わらない。
 */
struct Params
{
    int           Z              = 29;        //!< 原子番号
    long double   a_bohr         = 2.0L;      //!< マフィンティン半径 [Bohr]
    int           final_state_l  = 1;         //!< 終状態の方位量子数 l'
    long double   Ek_eV          = 100.0L;    //!< 運動エネルギー [eV]
    PotentialForm form           = kXalpha;   //!< ポテンシャルの作り方
    long double   alpha          = ThXalphaPotential::kAlphaEmpirical;  //!< Xα の係数
    long double   r0_bohr        = 1.0e-4L;   //!< 球内積分の内端 [Bohr]
    int           n_step_inside  = 4000;      //!< 球内の描画ステップ数 (RK4)
    long double   r_max_bohr     = 10.0L;     //!< 球外の描画範囲の外端 [Bohr]
    int           n_step_outside = 2000;      //!< 球外の描画ステップ数
};

//! 1本の曲線。r_bohr と y は同じ長さである。
struct Curve
{
    std::vector<long double> r_bohr;   //!< 横軸 [Bohr]
    std::vector<long double> y;        //!< 縦軸
    std::size_t size() const { return r_bohr.size(); }
    void clear() { r_bohr.clear(); y.clear(); }
};

/*!
 * \brief 3グラフ分のデータとスカラーの結果。
 *
 * 曲線の定義域は次である。
 *
 *   R_inside、u_inside      [r0, a]        球内。ln r 等間隔
 *   R_outside、u_outside    [a, r_max]     球外。r 等間隔
 *   V_hartree               [r0, r_max]    a より外は 0
 *   wave、free_wave         [r0, r_max]    球内と球外をつないだ格子
 *   asymptotic              [a, r_max]     球外の格子
 */
struct Result
{
    Curve R_inside;      //!< グラフ1。C e^{l x} L(x)
    Curve u_inside;      //!< グラフ1。C e^{(l+1) x} L(x)
    Curve R_outside;     //!< グラフ1。cos(delta) j_l - sin(delta) y_l
    Curve u_outside;     //!< グラフ1。r R_outside
    Curve V_hartree;     //!< グラフ2
    Curve wave;          //!< グラフ3。実際の u_l
    Curve free_wave;     //!< グラフ3。位相シフトが無い場合 r j_l(k r)
    Curve asymptotic;    //!< グラフ3。sin(k r - l pi/2 + delta)/k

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
 * \brief Params の契約を検査する。違反は std::invalid_argument で送出する。
 *
 * alpha と Z の範囲は form によって変わる。alpha は kXalpha のときだけ意味を持つ
 * ので、kCoulomb では検査しない。Z は kXalpha が 1 から 92 (GroundConfiguration の
 * 定義域)、kCoulomb が 0 以上 (0 は V = 0 の自由粒子) である。
 */
inline void Validate(const Params &p)
{
    const std::string tag = "ThFinalStateRadial::Validate: ";
    if(p.final_state_l < 0)          throw std::invalid_argument(tag + "final_state_l < 0");
    if(!(p.Ek_eV > 0.0L))            throw std::invalid_argument(tag + "Ek_eV <= 0");
    if(!(p.r0_bohr > 0.0L))          throw std::invalid_argument(tag + "r0_bohr <= 0");
    if(!(p.a_bohr > p.r0_bohr))      throw std::invalid_argument(tag + "a_bohr <= r0_bohr");
    if(!(p.r_max_bohr > p.a_bohr))   throw std::invalid_argument(tag + "r_max_bohr <= a_bohr");
    if(p.n_step_inside  < 1)         throw std::invalid_argument(tag + "n_step_inside < 1");
    if(p.n_step_outside < 1)         throw std::invalid_argument(tag + "n_step_outside < 1");
    if(!std::isfinite(p.a_bohr) || !std::isfinite(p.Ek_eV)
       || !std::isfinite(p.r0_bohr) || !std::isfinite(p.r_max_bohr)){
        throw std::invalid_argument(tag + "non-finite value in the parameters");
    }
    if(p.form == kXalpha){
        if(p.Z < 1 || p.Z > 92)      throw std::invalid_argument(tag + "Z is out of [1, 92] for kXalpha");
        if(!std::isfinite(p.alpha) || p.alpha < 0.0L || p.alpha > 1.0L){
            throw std::invalid_argument(tag + "alpha must lie in [0, 1]");
        }
    }else{
        if(p.Z < 0)                  throw std::invalid_argument(tag + "Z < 0 for kCoulomb");
    }
}

// ---------------------------------------------------------------------
//  ポテンシャルの構築
// ---------------------------------------------------------------------
/*!
 * \brief Params からポテンシャルを作って out へ入れる。
 *
 * kXalpha は [1e-6, 50] Bohr の対数格子で自己無撞着場を解き、得た数表をそのまま
 * InitParamsFromGrid へ渡して ln_a_bohr = ln a を指定する。
 * GetPotential_hartree は r > a_bohr_ で 0 を返すので、マフィンティンの打ち切りは
 * ここで自動的に起きる。SCF の格子は a より広いが、a より外の数表は評価されない。
 *
 * kCoulomb は InitCoulomb をそのまま呼ぶ。格子は [r0, a] である。
 * Z = 0 では V が全域 0 になり、自由粒子の検査に使える。
 *
 * 収束しなかった場合は std::runtime_error を送出する。無言で未収束の場を返さない。
 */
inline void BuildPotential(const Params &p, ThAtomicPotential &out)
{
    Validate(p);
    if(p.form == kCoulomb){
        out.InitCoulomb(p.Z, p.a_bohr, p.r0_bohr, p.n_step_inside + 1);
        return;
    }
    std::vector<long double> x((std::size_t)kScfPoints);
    const long double x0 = std::log(kScfRMinBohr);
    const long double x1 = std::log(kScfRMaxBohr);
    for(int i = 0; i < kScfPoints; ++i){
        x[(std::size_t)i] = x0 + (x1 - x0) * i / (kScfPoints - 1);
    }
    const ThXalphaPotential::ScfResult scf =
        ThXalphaPotential::Solve(x, p.Z, p.alpha);
    if(!scf.converged){
        throw std::runtime_error("ThFinalStateRadial::BuildPotential: the Xalpha SCF did not converge");
    }
    out.InitParamsFromGrid(x, scf.V_hartree, std::log(p.a_bohr), p.Z,
                           ThCubicSpline::kNotAKnot);
}

// ---------------------------------------------------------------------
//  組み立て
// ---------------------------------------------------------------------
/*!
 * \brief 与えられたポテンシャルで3グラフ分のデータを作る。
 *
 * pot のマフィンティン半径 pot.a_bohr_ を使う。p.a_bohr とは独立に決まる量なので、
 * 食い違う場合は送出する。BuildPotential を通せば必ず一致する。
 *
 * p.r0_bohr が pot の数表の内端を下回る場合も送出する。
 * ThAtomicPotential::GetPotential_hartree は x < ln r_min で数表の先頭値を返すので、
 * 送出しないと r < r_min で V が定数へ張り付き、グラフ2 が芯の内側で発散しない
 * 誤った図になる。例として Cu、kXalpha、r0 = 1e-7 Bohr では内端の rV が
 * -28.999891 から -2.899989 へ落ちる。位相シフトへの影響は 1e-13 以下であり、
 * 誤るのは図である。比較は対数座標で数 ulp の余裕を持って行う。理由は本体の
 * コメントにある。r0 = kScfRMinBohr ちょうどは受理する。
 *
 * \param p   パラメータ
 * \param pot ポテンシャル。スプラインが構築済みであること
 */
inline Result CalcWithPotential(const Params &p, const ThAtomicPotential &pot)
{
    const std::string tag = "ThFinalStateRadial::CalcWithPotential: ";
    Validate(p);
    //  [S7c] 数表が空でないことも見る。下の x_min が front() を呼ぶためである。
    //  ThAtomicPotential::GetPotential_hartree も同じ2条件で守っている。
    if(!pot.SplineP().IsReady() || pot.ln_r_bohr_.empty()){
// [ORIG]     if(!pot.SplineP().IsReady()){
        throw std::invalid_argument(tag + "the potential is not initialized");
    }
    if(std::fabs(pot.a_bohr_ - p.a_bohr) > 1.0e-15L * p.a_bohr){
        throw std::invalid_argument(tag + "a_bohr differs between Params and the potential");
    }
    //  r0 が数表の内端より内側なら送出する。比較は対数座標で行う。r_bohr_[i] は
    //  exp(ln_r_bohr_[i]) から導かれるので、r で比べると境界で 1 ulp ずれる。
    //
    //  対数座標でも境界は全ビット一致しない。BuildPotential の x0 は constexpr の
    //  kScfRMinBohr から作るためコンパイル時に正しく丸められるのに対し、ここの
    //  std::log(p.r0_bohr) は実行時の libm を通る。実測で 1 ulp (8.7e-19) ずれる。
    //  そこで x で数 ulp の余裕を持たせる。物理的に意味のある逸脱は格子の刻み
    //  (1e-6 から 50 Bohr を 1200 点なら x で 0.0146) の水準であり、r0 を 1 桁
    //  下げるだけでも ln(10) = 2.30 になる。余裕とは 17 桁離れている。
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

    const int l  = p.final_state_l;
//  [S7c] pi のリテラルを PhysicalConst.h の cnst::pi へ寄せた。値は全ビット一致する。
// [ORIG]     const long double pi = 3.14159265358979323846264338327950288L;
    //  E = k^2/2 (原子単位) より k = sqrt(2E)。eV から Hartree は cnst::hartree_to_ev で割る。
    const long double k = std::sqrt(2.0L * p.Ek_eV / cnst::hartree_to_ev);
// [ORIG]     //  E = k^2/2 (原子単位) より k = sqrt(2E)。eV から Hartree は kHartreeToEV で割る。
// [ORIG]     const long double k = std::sqrt(2.0L * p.Ek_eV / kHartreeToEV);

    Result out;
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

    //  [S7a] for 文のイタレーションには int を使う (本プロジェクトの規約) 。
    //  添字を引くところで size_t へ揃え、-Wsign-compare を出さない。
    //  ThAtomicPotential::InitCoulomb と同じ形である。
    const int ni = (int)pf.size();
    out.R_inside.r_bohr.resize((std::size_t)ni);  out.R_inside.y.resize((std::size_t)ni);
    out.u_inside.r_bohr.resize((std::size_t)ni);  out.u_inside.y.resize((std::size_t)ni);
    for(int i = 0; i < ni; ++i){
        const std::size_t s = (std::size_t)i;
        const long double x = pf.ln_r[s];
// [ORIG]     const std::size_t ni = pf.size();
// [ORIG]     out.R_inside.r_bohr.resize(ni);  out.R_inside.y.resize(ni);
// [ORIG]     out.u_inside.r_bohr.resize(ni);  out.u_inside.y.resize(ni);
// [ORIG]     for(std::size_t i = 0; i < ni; ++i){
// [ORIG]         const long double x = pf.ln_r[i];
        const long double r = std::exp(x);
        //  R_l = e^{l x} L、u_l = r R_l。Profile が u を持たないのは、大きい l で
        //  e^{(l+1)x} がアンダーフローするためである (ThPhaseShift.h 217行)。
        const long double R = std::exp((long double)l * x) * pf.L[s];
        out.R_inside.r_bohr[s] = r;   out.R_inside.y[s] = R;
        out.u_inside.r_bohr[s] = r;   out.u_inside.y[s] = r * R;
// [ORIG]         const long double R = std::exp((long double)l * x) * pf.L[i];
// [ORIG]         out.R_inside.r_bohr[i] = r;   out.R_inside.y[i] = R;
// [ORIG]         out.u_inside.r_bohr[i] = r;   out.u_inside.y[i] = r * R;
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
// [ORIG]     const std::size_t no = (std::size_t)p.n_step_outside + 1;
// [ORIG]     out.R_outside.r_bohr.resize(no);  out.R_outside.y.resize(no);
// [ORIG]     out.u_outside.r_bohr.resize(no);  out.u_outside.y.resize(no);
// [ORIG]     out.asymptotic.r_bohr.resize(no); out.asymptotic.y.resize(no);
// [ORIG]     for(std::size_t i = 0; i < no; ++i){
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
// [ORIG]         out.R_outside.r_bohr[i] = r;  out.R_outside.y[i] = R;
// [ORIG]         out.u_outside.r_bohr[i] = r;  out.u_outside.y[i] = r * R;
// [ORIG]         out.asymptotic.r_bohr[i] = r;
// [ORIG]         out.asymptotic.y[i] = std::sin(k * r - 0.5L * pi * (long double)l + out.delta_rad) / k;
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
// [ORIG]     for(std::size_t i = 0; i < ni; ++i){
// [ORIG]         out.R_inside.y[i] *= out.scale_inside;
// [ORIG]         out.u_inside.y[i] *= out.scale_inside;

    //  --- グラフ2は V を [r0, r_max] で、グラフ3の wave は球内と球外をつないで返す。
    //      r = a は両者に現れるので、球外側の先頭を落として重複を避ける ---
    out.V_hartree.r_bohr.reserve((std::size_t)(ni + no - 1));
    out.V_hartree.y.reserve((std::size_t)(ni + no - 1));
    out.wave.r_bohr.reserve((std::size_t)(ni + no - 1));
    out.wave.y.reserve((std::size_t)(ni + no - 1));
    for(int i = 0; i < ni; ++i){
        const std::size_t s = (std::size_t)i;
        out.V_hartree.r_bohr.push_back(out.R_inside.r_bohr[s]);
        out.V_hartree.y.push_back(pot.GetPotential_hartree(out.R_inside.r_bohr[s]));
        out.wave.r_bohr.push_back(out.u_inside.r_bohr[s]);
        out.wave.y.push_back(out.u_inside.y[s]);
    }
    for(int i = 1; i < no; ++i){
        const std::size_t s = (std::size_t)i;
        out.V_hartree.r_bohr.push_back(out.R_outside.r_bohr[s]);
        out.V_hartree.y.push_back(pot.GetPotential_hartree(out.R_outside.r_bohr[s]));
        out.wave.r_bohr.push_back(out.u_outside.r_bohr[s]);
        out.wave.y.push_back(out.u_outside.y[s]);
    }
// [ORIG]     out.V_hartree.r_bohr.reserve(ni + no - 1);
// [ORIG]     out.V_hartree.y.reserve(ni + no - 1);
// [ORIG]     out.wave.r_bohr.reserve(ni + no - 1);
// [ORIG]     out.wave.y.reserve(ni + no - 1);
// [ORIG]     for(std::size_t i = 0; i < ni; ++i){
// [ORIG]         out.V_hartree.r_bohr.push_back(out.R_inside.r_bohr[i]);
// [ORIG]         out.V_hartree.y.push_back(pot.GetPotential_hartree(out.R_inside.r_bohr[i]));
// [ORIG]         out.wave.r_bohr.push_back(out.u_inside.r_bohr[i]);
// [ORIG]         out.wave.y.push_back(out.u_inside.y[i]);
// [ORIG]     }
// [ORIG]     for(std::size_t i = 1; i < no; ++i){
// [ORIG]         out.V_hartree.r_bohr.push_back(out.R_outside.r_bohr[i]);
// [ORIG]         out.V_hartree.y.push_back(pot.GetPotential_hartree(out.R_outside.r_bohr[i]));
// [ORIG]         out.wave.r_bohr.push_back(out.u_outside.r_bohr[i]);
// [ORIG]         out.wave.y.push_back(out.u_outside.y[i]);

    //  --- グラフ3。位相シフトが無い場合の波。j_l は原点で正則なので全域で評価できる ---
    const int nw = (int)out.wave.size();
    out.free_wave.r_bohr = out.wave.r_bohr;
    out.free_wave.y.resize((std::size_t)nw);
    for(int i = 0; i < nw; ++i){
        const std::size_t s = (std::size_t)i;
        const long double r = out.free_wave.r_bohr[s];
        ThBessel::sf_sph_bessel(l, k * r, jb);
        out.free_wave.y[s] = r * jb[(std::size_t)l];
    }
// [ORIG]     const std::size_t nw = out.wave.size();
// [ORIG]     out.free_wave.y.resize(nw);
// [ORIG]     for(std::size_t i = 0; i < nw; ++i){
// [ORIG]         const long double r = out.free_wave.r_bohr[i];
// [ORIG]         out.free_wave.y[i] = r * jb[(std::size_t)l];
    return out;
}

/*!
 * \brief ポテンシャルの構築と組み立てを続けて行う。
 *
 * 同じ Z、form、alpha、a_bohr で final_state_l や Ek_eV だけを動かす場合は、
 * BuildPotential の結果を保持して CalcWithPotential を直接呼ぶほうが速い。
 * a_bohr を変えるとポテンシャルの打ち切り半径も変わるので、その場合は作り直しが要る。
 */
inline Result Calc(const Params &p)
{
    ThAtomicPotential pot;
    BuildPotential(p, pot);
    return CalcWithPotential(p, pot);
}

} // namespace ThFinalStateRadial

#endif // TH_FINAL_STATE_RADIAL_H
