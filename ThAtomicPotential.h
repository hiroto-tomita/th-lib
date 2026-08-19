#ifndef TH_ATOMIC_POTENTIAL_H
#define TH_ATOMIC_POTENTIAL_H

/*!
 * \file ThAtomicPotential.h
 * \brief Muffin-tin atomic potential in atomic units.
 *
 * Unit system: ATOMIC UNITS (a.u.)
 *   Length  : Bohr  (a0 = 5.29177e-11 m)
 *   Energy  : Hartree  (1 H = 27.2114 eV)
 *   Charge  : elementary charge  e = 1
 *   Mass    : electron mass  m_e = 1
 *   hbar    : 1
 *
 * Coulomb potential: V(r) = -Z / r  [Hartree],  r in Bohr
 * Muffin-tin model: V(r) = -Z/r for r <= a_bohr,  V(r) = 0 for r > a_bohr.
 *
 * Conversion constants (for display):
 *   1 Hartree = 27.2114 eV
 *   1 Bohr    = 0.529177 Angstrom
 *
 * =========================================================
 *  命名規約
 * =========================================================
 * メンバ変数は末尾にアンダースコアを付ける。
 * 変数名と関数名には単位を入れる。SI 単位系は meter と eV、原子単位系は bohr と
 * hartree とする。本クラスは原子単位系のみを扱うので SI は現れない。
 *
 * ln r は無次元だが、値は基準の取り方に依存する。ln(r/1 m) と ln(r/a0) は定数
 * 23.66 だけ違う。したがって ln についても同じ規約で ln_r_bohr と書く。
 *
 * =========================================================
 *  2つの補間方式
 * =========================================================
 * InterpMode が保持する。既定は kLinearR で、既存の呼び出し側の振る舞いは変わらない。
 *
 *                  kLinearR                     kSplineLnRV
 *   格子           r_bohr_ (r 等間隔)            ln_r_bohr_ (ln r 等間隔を想定)
 *   補間する量     V                            P = r V
 *   次数           区分1次                       区分3次、C2 連続
 *   評価           二分探索して線形内挿          S(x) を評価して V = S(x)/e^x
 *   初期化         InitCoulomb                  InitFromLnRGrid
 *
 * 補間の次数だけでなく、格子に使う変数と補間する量が同時に変わる。連動しているので
 * 独立した2つのフラグにしない。
 *
 * P = r V を取るのは、原点近傍で V が発散するのに対し P が -Z へ収束して滑らかに
 * なるからである。ln r を取るのは、原点近傍に点を密に置きつつ全域を少ない点数で
 * 覆うためである。純クーロンでは P が定数になり、3次スプラインが厳密に再現する。
 *
 * 差が出るのは原点近傍である。InitCoulomb の既定の格子 (r0 = 1e-4 Bohr、a = 2 Bohr、
 * N = 2000) では第1区間が r = 1e-4 から 1.09995e-3 を1本の直線で結ぶ。中点での
 * 真値は -1666.7 Z、線形補間は -5454.6 Z である。
 *
 * =========================================================
 *  領域外の規約
 * =========================================================
 * 2つの方式で異なる。線形経路の規約は従来のまま変えず、スプライン経路は TMSP62 の
 * TmAPotential::GetPotential_eV に合わせる。
 *
 *                     kLinearR              kSplineLnRV
 *   内側 (芯の中)     0                     V_hartree_.front()
 *   外側 (境界の外)   0                     0
 *
 * 内側で 0 を返すのは芯の中でポテンシャルが消えることを意味し物理的に誤りなので、
 * 新しい経路では踏襲しない。既存の経路を変えないのは既定の回帰を保つためである。
 *
 * =========================================================
 *  ここに無いもの
 * =========================================================
 * ポテンシャルそのものを計算する能力は持たない。Xa や Thomas-Fermi は S3b で足す。
 * InitCoulomb は最も単純な生成器の1つという位置づけである。
 */

#include "ThCubicSpline.h"

#include <vector>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

//! 変換定数 (表示用)
constexpr long double kHartreeToEV = 27.2114L;   // 1 Hartree = 27.2114 eV
constexpr long double kBohrToAngst = 0.529177L;  // 1 Bohr = 0.529177 Angstrom

/*!
 * \brief マフィンティン型原子ポテンシャルを保持するクラス（原子単位系）。
 *
 * 動径グリッド r_bohr_[] とポテンシャル値 V_hartree_[] を保持する。
 * GetV_hartree() で任意の r における V(r) を返す。補間方式は mode_ が決める。
 */
class ThAtomicPotential
{
public:
    //! 補間方式。既定は kLinearR。
    enum InterpMode { kLinearR, kSplineLnRV };

    int Z_; //原子番号
    long double a_bohr_; //マフィンティン球半径 [Bohr]
    long double ln_a_bohr_; //マフィンティン球半径の ln(a/Bohr)
    std::vector<long double> r_bohr_; //動径グリッド [Bohr]
    std::vector<long double> V_hartree_; //ポテンシャル値 [Hartree]（引力は負）
    std::vector<long double> ln_r_bohr_; //ln(r/Bohr)。kSplineLnRV でのみ埋まる
    InterpMode mode_; //補間方式

    // [ORIG]    int Z; //原子番号
    // [ORIG]    long double a_bohr; //マフィンティン球半径 [Bohr]
    // [ORIG]    std::vector<long double> r_bohr; //動径グリッド [Bohr]
    // [ORIG]    std::vector<long double> V_hartree; //ポテンシャル値 [Hartree]（引力は負）

    ThAtomicPotential()
        : Z_(1), a_bohr_(5.0L), ln_a_bohr_(std::log(5.0L)), mode_(kLinearR) {}
    // [ORIG]    ThAtomicPotential() : Z(1), a_bohr(5.0L) {}

    /*!
     * \brief クーロンポテンシャル V(r) = -Z/r を等間隔グリッドで初期化する。
     *
     * \param Z       原子番号
     * \param a_bohr  マフィンティン半径 [Bohr]
     * \param r0_bohr グリッド開始点 [Bohr]（デフォルト 1e-4）
     * \param N       グリッド点数（デフォルト 2000）
     *
     * mode_ は kLinearR になる。ln_r_bohr_ は空にする。
     */
    void InitCoulomb(
        int Z, long double a_bohr,
        long double r0_bohr = 1.0e-4L, int N = 2000)
    // [ORIG]    void InitCoulomb(
    // [ORIG]        int Z_, long double a_bohr_,
    // [ORIG]        long double r0 = 1.0e-4L, int N = 2000)
    {
        if(N<2){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: N < 2");
        }
        if(r0_bohr<=0.0L){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: r0 <= 0");
        }
        if(a_bohr<=r0_bohr){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: a_bohr <= r0");
        }
        Z_ = Z;
        a_bohr_ = a_bohr;
        ln_a_bohr_ = std::log(a_bohr);
        r_bohr_.resize(N);
        V_hartree_.resize(N);
        const long double step = (a_bohr - r0_bohr) / static_cast<long double>(N-1);
        for(int i=0; i<N; ++i){
            long double r = r0_bohr + static_cast<long double>(i) * step;
            r_bohr_[i] = r;
            V_hartree_[i] = -static_cast<long double>(Z) / r;
        }
        ln_r_bohr_.clear();
        mode_ = kLinearR;
        // [ORIG]        Z = Z_;
        // [ORIG]        a_bohr = a_bohr_;
        // [ORIG]        r_bohr.resize(N);
        // [ORIG]        V_hartree.resize(N);
        // [ORIG]        const long double step = (a_bohr_ - r0) / static_cast<long double>(N-1);
        // [ORIG]        for(int i=0; i<N; ++i){
        // [ORIG]            long double r = r0 + static_cast<long double>(i) * step;
        // [ORIG]            r_bohr[i] = r;
        // [ORIG]            V_hartree[i] = -static_cast<long double>(Z_) / r;
        // [ORIG]        }
    }

    /*!
     * \brief ln r 格子と P = r V の3次スプラインで初期化する。
     *
     * 呼び出し側が用意した数表を受け取る。値の出所には依存しない。
     *
     * \param ln_r_bohr ln(r/Bohr)。狭義単調増加。4点以上
     * \param V_hartree ポテンシャル [Hartree]。ln_r_bohr と同じ長さ
     * \param ln_a_bohr マフィンティン境界の ln(a/Bohr)。格子の範囲内であること
     * \param Z         原子番号
     * \param end       スプラインの端点条件。kPeriodic は受け付けない
     *
     * r は ln r から導く。r_i = exp(x_i) とし、外から r 列を受け取らない。
     * TMSP62 の TmAPotential::InitSpline は Pr_[i] = Potential[i] * R_meter[i] と
     * ファイルの r 列を使うので、6桁で書かれたファイルに対して両者は相対 4.3e-5
     * 食い違う。ln r を正とする方針による意図的な相違である。
     *
     * kClamped を選ぶと端の1階微分に (0, P(x_{n-1})) を与える。dP/dx = P + r^2 V'
     * であり、芯で V ~ -Z/r なら内側は 0 へ、境界で V'(a) ~ 0 なら外側は P(a) へ
     * 収束するからである。
     */
    void InitFromLnRGrid(
        const std::vector<long double> &ln_r_bohr,
        const std::vector<long double> &V_hartree,
        long double ln_a_bohr,
        int Z,
        ThCubicSpline::EndCondition end = ThCubicSpline::kNotAKnot)
    {
        const std::string tag = "ThAtomicPotential::InitFromLnRGrid: ";
        const std::size_t n = ln_r_bohr.size();
        if(n < 4){
            throw std::invalid_argument(tag + "need at least 4 points");
        }
        if(V_hartree.size() != n){
            throw std::invalid_argument(tag + "ln_r_bohr and V_hartree have different sizes");
        }
        for(std::size_t i = 0; i < n; ++i){
            if(!std::isfinite(ln_r_bohr[i]) || !std::isfinite(V_hartree[i])){
                throw std::invalid_argument(tag + "non-finite value in the table");
            }
        }
        for(std::size_t i = 1; i < n; ++i){
            if(!(ln_r_bohr[i] > ln_r_bohr[i-1])){
                throw std::invalid_argument(tag + "ln_r_bohr is not strictly increasing");
            }
        }
        if(!(ln_a_bohr >= ln_r_bohr.front() && ln_a_bohr <= ln_r_bohr.back())){
            throw std::invalid_argument(tag + "ln_a_bohr is out of the grid");
        }

        std::vector<long double> r(n), P(n);
        for(std::size_t i = 0; i < n; ++i){
            r[i] = std::exp(ln_r_bohr[i]);
            P[i] = r[i] * V_hartree[i];
        }
        switch(end){
            case ThCubicSpline::kNatural:
                spline_P_.BuildNatural(ln_r_bohr, P);
                break;
            case ThCubicSpline::kClamped:
                spline_P_.BuildClamped(ln_r_bohr, P, 0.0L, P.back());
                break;
            case ThCubicSpline::kNotAKnot:
                spline_P_.BuildNotAKnot(ln_r_bohr, P);
                break;
            default:
                throw std::invalid_argument(tag + "unsupported end condition");
        }
        ln_r_bohr_ = ln_r_bohr;
        V_hartree_ = V_hartree;
        r_bohr_    = r;
        ln_a_bohr_ = ln_a_bohr;
        a_bohr_    = std::exp(ln_a_bohr);
        Z_         = Z;
        mode_      = kSplineLnRV;
    }

    /*!
     * \brief r [Bohr] における V(r) [Hartree] を返す。
     *
     * mode_ が kLinearR なら線形補間、kSplineLnRV なら P = r V のスプラインを通す。
     * 領域外の規約は方式によって異なる (ファイル冒頭の表)。
     *
     * kSplineLnRV で r_bohr <= 0 のときは、芯の内側とみなして V_hartree_.front()
     * を返す。ln が定義できないためである。
     */
    long double GetV_hartree(long double r_bohr) const
    // [ORIG]    long double GetV(long double r) const
    {
        if(mode_ == kSplineLnRV){
            if(!(r_bohr > 0.0L)){
                return V_hartree_.empty() ? 0.0L : V_hartree_.front();
            }
            return GetVFromLnR_hartree(std::log(r_bohr));
        }
        if(r_bohr_.empty()) return 0.0L;
        if(r_bohr < r_bohr_.front() || r_bohr > a_bohr_) return 0.0L;
        // バイナリサーチで区間を特定
        int lo = 0, hi = static_cast<int>(r_bohr_.size()) - 1;
        while(hi - lo > 1){
            int mid = (lo + hi) / 2;
            if(r_bohr_[mid] <= r_bohr) lo = mid;
            else                       hi = mid;
        }
        // 線形補間
        long double dr = r_bohr_[hi] - r_bohr_[lo];
        if(dr <= 0.0L) return V_hartree_[lo];
        long double t = (r_bohr - r_bohr_[lo]) / dr;
        long double ret = V_hartree_[lo]*(1.0L-t) + V_hartree_[hi]*t;
        return ret;
        // [ORIG]        if(r_bohr.empty()) return 0.0L;
        // [ORIG]        if(r < r_bohr.front() || r > a_bohr) return 0.0L;
        // [ORIG]        // バイナリサーチで区間を特定
        // [ORIG]        int lo = 0, hi = static_cast<int>(r_bohr.size()) - 1;
        // [ORIG]        while(hi - lo > 1){
        // [ORIG]            int mid = (lo + hi) / 2;
        // [ORIG]            if(r_bohr[mid] <= r) lo = mid;
        // [ORIG]            else                 hi = mid;
        // [ORIG]        }
        // [ORIG]        // 線形補間
        // [ORIG]        long double dr = r_bohr[hi] - r_bohr[lo];
        // [ORIG]        if(dr <= 0.0L) return V_hartree[lo];
        // [ORIG]        long double t = (r - r_bohr[lo]) / dr;
        // [ORIG]        long double ret = V_hartree[lo]*(1.0L-t) + V_hartree[hi]*t;
        // [ORIG]        return ret;
    }

    /*!
     * \brief x = ln(r/Bohr) における V [Hartree] をスプライン経路で返す。
     *
     * TMSP62 の TmAPotential::GetPotential_eV (TmMapAPotential.cpp 4-32行) と同じ
     * 領域外規約である。x < x_0 で最内点の値、x >= x_{n-1} で 0、それ以外は
     * S(x)/e^x を返す。
     *
     * スプラインが構築されていなければ 0 を返す。
     */
    long double GetVFromLnR_hartree(long double ln_r_bohr) const
    {
        if(!spline_P_.IsReady() || ln_r_bohr_.empty()) return 0.0L;
        if(ln_r_bohr <  ln_r_bohr_.front()) return V_hartree_.front();
        if(ln_r_bohr >= ln_r_bohr_.back())  return 0.0L;
        return spline_P_.Eval(ln_r_bohr) / std::exp(ln_r_bohr);
    }

    //! P(x) = r V(r) のスプライン。x = ln(r/Bohr)。kSplineLnRV でのみ構築される
    const ThCubicSpline &SplineP() const { return spline_P_; }

private:
    ThCubicSpline spline_P_;
};

#endif // TH_ATOMIC_POTENTIAL_H
