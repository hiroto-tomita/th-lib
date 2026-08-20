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
 *  数表の持ち方
 * [ORIG] *  命名規約
 * =========================================================
 * 数表は対数座標 x = ln(r/Bohr) の等間隔グリッドに置く。補間するのは V ではなく
 * P(x) = r V(r) であり、評価は S(x)/r とする。
 * [ORIG] * メンバ変数は末尾にアンダースコアを付ける。
 * [ORIG] * 変数名と関数名には単位を入れる。SI 単位系は meter と eV、原子単位系は bohr と
 * [ORIG] * hartree とする。本クラスは原子単位系のみを扱うので SI は現れない。
 *
 * P = r V を取るのは、原点近傍で V が発散するのに対し P が -Z へ収束して滑らかに
 * なるからである。ln r を取るのは、原点近傍に点を密に置きつつ全域を少ない点数で
 * 覆うためである。純クーロンでは P が定数になり、3次スプラインが厳密に再現する。
 *
 * 等間隔であることは ThCubicSpline が構築時に検出し、区間索引が O(1) になる。
 * 等間隔でない格子も InitParamsFromGrid は受け付けるが、その場合は二分探索へ
 * 落ちる。
 *
 * S3a-2 以前は r 等間隔の区分線形補間も持ち、InterpMode で2方式を選んでいた。
 * 経路は1本に畳んだ。r 等間隔は芯を解像できず、到達可能な精度の上限を決めて
 * いたためである。r0 = 1e-4 Bohr、a = 2 Bohr、N = 2000 では第1区間が
 * r = 1e-4 から 1.09995e-3 を1本の直線で結び、中点 r = 5.99975e-4 での真値
 * -1666.7 Z に対し線形補間は -5454.6 Z を返していた。
 *
 * [ORIG]  * =========================================================
 * [ORIG]  *  2つの補間方式
 * [ORIG]  * =========================================================
 * [ORIG]  * InterpMode が保持する。既定は kLinearR で、既存の呼び出し側の振る舞いは変わらない。
 * [ORIG]  *
 * [ORIG]  *                  kLinearR                     kSplineLnRV
 * [ORIG]  *   格子           r_bohr_ (r 等間隔)            ln_r_bohr_ (ln r 等間隔を想定)
 * [ORIG]  *   補間する量     V                            P = r V
 * [ORIG]  *   次数           区分1次                       区分3次、C2 連続
 * [ORIG]  *   評価           二分探索して線形内挿          S(x) を評価して V = S(x)/e^x
 * [ORIG]  *   初期化         InitCoulomb                  InitFromLnRGrid
 * [ORIG]  *
 * [ORIG]  * 補間の次数だけでなく、格子に使う変数と補間する量が同時に変わる。連動しているので
 * [ORIG]  * 独立した2つのフラグにしない。
 * [ORIG]  *
 * [ORIG]  * 差が出るのは原点近傍である。InitCoulomb の既定の格子 (r0 = 1e-4 Bohr、a = 2 Bohr、
 * [ORIG]  * N = 2000) では第1区間が r = 1e-4 から 1.09995e-3 を1本の直線で結ぶ。中点での
 * [ORIG]  * 真値は -1666.7 Z、線形補間は -5454.6 Z である。
 * [ORIG] * ln r は無次元だが、値は基準の取り方に依存する。ln(r/1 m) と ln(r/a0) は定数
 * [ORIG] * 23.66 だけ違う。したがって ln についても同じ規約で ln_r_bohr と書く。
 *
 * =========================================================
 *  領域外の規約
 * =========================================================
 * TMSP62 の TmAPotential::GetPotential_eV (TmMapAPotential.cpp 4-32行) に合わせる。
 *
 *   r <= 0、または x < x_0    V_hartree_.front()   (芯の内側)
 *   r > a_bohr_               0                    (マフィンティンの外)
 *
 * 芯の内側で 0 を返さないのは、そこでポテンシャルが消えることを意味し物理的に
 * 誤りだからである。
 *
 * 外側の打ち切りは a_bohr_ で行い、格子の最終節点 x_{n-1} では行わない。
 * TMSP62 は積分ループが if(x>=edge_LnR) break; で境界の手前で抜けるため
 * (TmCalculateScattering.cpp 202-205行)、x_{n-1} を一度も評価しない。ThPhaseShift
 * は逆に RK4 の k4 段を厳密に x_a へ固定するので、x_{n-1} で 0 を返す規約を写すと
 * 2V(a) が重み h/6 のまま脱落する。S3a の major はこれであった。
 *
 * [ORIG]  * 2つの方式で異なる。線形経路の規約は従来のまま変えず、スプライン経路は TMSP62 の
 * [ORIG]  * TmAPotential::GetPotential_eV に合わせる。
 * [ORIG]  *
 * [ORIG]  *                     kLinearR              kSplineLnRV
 * [ORIG]  *   内側 (芯の中)     0                     V_hartree_.front()
 * [ORIG]  *   外側 (境界の外)   0                     0
 * [ORIG]  *
 * [ORIG]  * 内側で 0 を返すのは芯の中でポテンシャルが消えることを意味し物理的に誤りなので、
 * [ORIG]  * 新しい経路では踏襲しない。既存の経路を変えないのは既定の回帰を保つためである。
 *
 * =========================================================
 *  不変条件
 * =========================================================
 * a_bohr_ == std::exp(ln_a_bohr_) が全ビットで成り立つ。ln r を正とする方針に
 * 従い、a_bohr_ は ln_a_bohr_ から導く。
 *
 * ThPhaseShift は最終ステップの右端を x_a に固定し、r = exp(x_a) を作って
 * GetPotential_hartree(r) を呼ぶ。a_bohr_ を別経路 (引数の値そのまま) で持つと
 * exp(x_a) が a_bohr_ を 1 ulp 超えて 0 が返り、上記の脱落が再来する。
 *
 * =========================================================
 *  ここに無いもの
 * =========================================================
 * ポテンシャルそのものを計算する能力は持たない。
 * [ORIG] * ポテンシャルそのものを計算する能力は持たない。Xa や Thomas-Fermi は S3b で足す。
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
 * 対数座標のグリッド ln_r_bohr_[] とポテンシャル値 V_hartree_[] を保持し、
 * P(x) = r V(r) の3次スプラインを張る。
 * GetPotential_hartree() で任意の r における V(r) を返す。
 * [ORIG] * 動径グリッド r_bohr_[] とポテンシャル値 V_hartree_[] を保持する。
 * [ORIG] * GetV_hartree() で任意の r における V(r) を返す。補間方式は mode_ が決める。
 */
class ThAtomicPotential
{
public:
    // [ORIG]    //! 補間方式。既定は kLinearR。
    // [ORIG]    enum InterpMode { kLinearR, kSplineLnRV };

    int Z_; //Atomic number
    long double a_bohr_; //マフィンティン球半径 [Bohr]。exp(ln_a_bohr_) と全ビット一致
// [ORIG] int Z_; //原子番号
// [ORIG] long double a_bohr_; //マフィンティン球半径 [Bohr]
    long double ln_a_bohr_; //マフィンティン球半径の ln(a/Bohr)
    std::vector<long double> r_bohr_; //動径グリッド [Bohr]。exp(ln_r_bohr_[i])
    std::vector<long double> V_hartree_; //Potential [Hartree] (引力は負)
    std::vector<long double> ln_r_bohr_; //ln{r}。対数座標の等間隔グリッド
    // [ORIG]    InterpMode mode_; //補間方式
// [ORIG] std::vector<long double> r_bohr_; //動径グリッド [Bohr]
// [ORIG] std::vector<long double> V_hartree_; //ポテンシャル値 [Hartree]（引力は負）
// [ORIG] std::vector<long double> ln_r_bohr_; //ln(r/Bohr)。kSplineLnRV でのみ埋まる
// [ORIG] // [ORIG]    int Z; //原子番号
// [ORIG] // [ORIG]    long double a_bohr; //マフィンティン球半径 [Bohr]
// [ORIG] // [ORIG]    std::vector<long double> r_bohr; //動径グリッド [Bohr]
// [ORIG] // [ORIG]    std::vector<long double> V_hartree; //ポテンシャル値 [Hartree]（引力は負）

    ThAtomicPotential()
        : Z_(1), a_bohr_(0.0L), ln_a_bohr_(std::log(5.0L))
    {
        a_bohr_ = std::exp(ln_a_bohr_); //不変条件
    }
    // [ORIG]    ThAtomicPotential()
    // [ORIG]        : Z_(1), a_bohr_(5.0L), ln_a_bohr_(std::log(5.0L)), mode_(kLinearR) {}
// [ORIG] // [ORIG]    ThAtomicPotential() : Z(1), a_bohr(5.0L) {}

    /*!
     * \brief クーロンポテンシャル V(r) = -Z/r を対数座標の等間隔グリッドで初期化する。
 * [ORIG] * \brief クーロンポテンシャル V(r) = -Z/r を等間隔グリッドで初期化する。
     *
     * \param Z       原子番号
     * \param a_bohr  マフィンティン半径 [Bohr]
     * \param r0_bohr グリッド開始点 [Bohr]（デフォルト 1e-4）
     * \param N       グリッド点数（デフォルト 2000）
     *
     * x_i = ln r0 + i (ln a - ln r0)/(N-1) を作り、V_i = -Z/exp(x_i) を作って
     * InitParamsFromGrid へ渡す。P = r V = -Z は定数なので、3次スプラインは節点間
     * でも厳密に再現する。端点条件に kNotAKnot を選ぶのは任意の3次多項式を厳密に
     * 再現するからである。kClamped は外端に dP/dx = P(x_{n-1}) = -Z を課すが、
     * クーロンの真値は dP/dx = P + r^2 (dV/dr) = -Z + Z = 0 なので厳密性を壊す。
     *
     * S3a-2 で N の下限が 2 から 4 になった。InitParamsFromGrid が not-a-knot の
     * 節点数下限として 4 を要求するためである。
 * [ORIG] * mode_ は kLinearR になる。ln_r_bohr_ は空にする。
     */
    void InitCoulomb(
        int Z, long double a_bohr,
// [ORIG] // [ORIG]    void InitCoulomb(
// [ORIG] // [ORIG]        int Z_, long double a_bohr_,
// [ORIG] // [ORIG]        long double r0 = 1.0e-4L, int N = 2000)
        long double r0_bohr = 1.0e-4L, int N = 2000)
    {
        if(N<4){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: N < 4");
        }
        // [ORIG]        if(N<2){
        // [ORIG]            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: N < 2");
        // [ORIG]        }
        if(r0_bohr<=0.0L){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: r0 <= 0");
        }
        // [ORIG]        if(r0<=0.0L){
        if(a_bohr<=r0_bohr){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: a_bohr <= r0");
        }
        // [ORIG]        if(a_bohr_<=r0){
        const long double x0 = std::log(r0_bohr);
        const long double xa = std::log(a_bohr);
        const long double step = (xa - x0) / static_cast<long double>(N-1);
        std::vector<long double> x(static_cast<std::size_t>(N));
        std::vector<long double> v(static_cast<std::size_t>(N));
// [ORIG] Z_ = Z;
// [ORIG] a_bohr_ = a_bohr;
        for(int i=0; i<N; ++i){
            const std::size_t s = static_cast<std::size_t>(i);
            //右端は乗加算の丸めを避けて xa そのものを置く。
            x[s] = (i+1 < N) ? (x0 + static_cast<long double>(i) * step) : xa;
            v[s] = -static_cast<long double>(Z) / std::exp(x[s]);
        }
        InitParamsFromGrid(x, v, xa, Z, ThCubicSpline::kNotAKnot);
        // [ORIG]        Z_=Z;  a_bohr_=a_bohr;
        // [ORIG]        ln_a_bohr_ = std::log(a_bohr);
        // [ORIG]        r_bohr_.resize(N);
        // [ORIG]        V_hartree_.resize(N);
        // [ORIG]        const long double step = (a_bohr - r0_bohr) / static_cast<long double>(N-1);
// [ORIG] // [ORIG]        Z = Z_;
// [ORIG] // [ORIG]        a_bohr = a_bohr_;
// [ORIG] // [ORIG]        r_bohr.resize(N);
// [ORIG] // [ORIG]        V_hartree.resize(N);
// [ORIG] // [ORIG]        const long double step = (a_bohr_ - r0) / static_cast<long double>(N-1);
        // [ORIG]        for(int i=0; i<N; ++i){
        // [ORIG]            long double r = r0_bohr + static_cast<long double>(i) * step;
        // [ORIG]            r_bohr_[i] = r;
        // [ORIG]            V_hartree_[i] = -static_cast<long double>(Z) / r;
// [ORIG] // [ORIG]            long double r = r0 + static_cast<long double>(i) * step;
// [ORIG] // [ORIG]            r_bohr[i] = r;
// [ORIG] // [ORIG]            V_hartree[i] = -static_cast<long double>(Z_) / r;
        // [ORIG]        }
        // [ORIG]        ln_r_bohr_.clear();
        // [ORIG]        mode_ = kLinearR;
    }

    /*!
     * \brief 対数座標のグリッドと P = r V の3次スプラインで初期化する。
 * [ORIG] * \brief ln r 格子と P = r V の3次スプラインで初期化する。
     *
     * 呼び出し側が用意した数表を受け取る。値の出所には依存しない。
     *
     * \param ln_r_bohr log-cordinate (Bohr)。単調増加。4点以上。等間隔を想定する
     * \param V_hartree Potential [Hartree]。ln_r_bohr と同じ長さ
     * \param ln_a_bohr マフィンティン境界のlog-cordinate。格子の範囲内であること
     * \param Z         Atomic number
 * [ORIG] * \param ln_r_bohr ln(r/Bohr)。狭義単調増加。4点以上
 * [ORIG] * \param V_hartree ポテンシャル [Hartree]。ln_r_bohr と同じ長さ
 * [ORIG] * \param ln_a_bohr マフィンティン境界の ln(a/Bohr)。格子の範囲内であること
 * [ORIG] * \param Z         原子番号
     * \param end       スプラインの端点条件。kPeriodic は受け付けない
     *
     * r は ln r から導く。r_i = exp(x_i) とし、外から r 列を受け取らない。
     * kClamped を選ぶと端の1階微分に (0, P(x_{n-1})) を与える。
     * dP/dx = P + r^2 (dV/dr) であり、芯で V ~ -Z/r なら内側は 0 へ、境界で
     * dV/dr が 0 に近いなら外側は P(a) へ収束するからである。
 * [ORIG] * TMSP62 の TmAPotential::InitSpline は Pr_[i] = Potential[i] * R_meter[i] と
 * [ORIG] * ファイルの r 列を使うので、6桁で書かれたファイルに対して両者は相対 4.3e-5
 * [ORIG] * 食い違う。ln r を正とする方針による意図的な相違である。
 * [ORIG] * kClamped を選ぶと端の1階微分に (0, P(x_{n-1})) を与える。dP/dx = P + r^2 V'
 * [ORIG] * であり、芯で V ~ -Z/r なら内側は 0 へ、境界で V'(a) ~ 0 なら外側は P(a) へ
 * [ORIG] * 収束するからである。
     */
    void InitParamsFromGrid(
// [ORIG] void InitFromLnRGrid(
        const std::vector<long double> &ln_r_bohr,
        const std::vector<long double> &V_hartree,
        long double ln_a_bohr,
        int Z,
        ThCubicSpline::EndCondition end = ThCubicSpline::kNotAKnot)
    {
        const std::string tag = "ThAtomicPotential::InitParamsFromGrid: ";
        // [ORIG]        const std::string tag = "ThAtomicPotential::InitFromLnRGrid: ";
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
        // [ORIG]        for(int i = 0; i < n; ++i){
        // [ORIG]        for(int i = 1; i < n; ++i){
        if(!(ln_a_bohr >= ln_r_bohr.front() && ln_a_bohr <= ln_r_bohr.back())){
            throw std::invalid_argument(tag + "ln_a_bohr is out of the grid");
        }

        std::vector<long double> r(n), P(n);
        for(std::size_t i = 0; i < n; ++i){
            r[i] = std::exp(ln_r_bohr[i]);
            P[i] = r[i] * V_hartree[i];
        }
        // [ORIG]        for(int i = 0; i < n; ++i){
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
        a_bohr_    = std::exp(ln_a_bohr_); //不変条件
        Z_         = Z;
        // [ORIG]        a_bohr_    = std::exp(ln_a_bohr);
        // [ORIG]        mode_      = kSplineLnRV;
    }

    /*!
     * \brief r [Bohr] における V(r) [Hartree] を返す。
     *
     * 内部の数表は対数座標 x = ln(r/Bohr) の等間隔グリッドに置く。補間するのは V
     * ではなく P(x) = r V(r) であり、評価は S(x)/r とする。等間隔であることは
     * ThCubicSpline が検出し区間索引が O(1) になる。等間隔でない格子も受け付ける
     * が、その場合は二分探索へ落ちる。
 * [ORIG] * mode_ が kLinearR なら線形補間、kSplineLnRV なら P = r V のスプラインを通す。
 * [ORIG] * 領域外の規約は方式によって異なる (ファイル冒頭の表)。
 * [ORIG] * kSplineLnRV で r_bohr <= 0 のときは、芯の内側とみなして V_hartree_.front()
 * [ORIG] * を返す。ln が定義できないためである。
 * [ORIG] // [ORIG]    long double GetV(long double r) const
 * [ORIG] if(r_bohr_.empty()) return 0.0L;
 * [ORIG] if(r_bohr < r_bohr_.front() || r_bohr > a_bohr_) return 0.0L;
 * [ORIG] while(hi - lo > 1){
 * [ORIG] if(dr <= 0.0L) return V_hartree_[lo];
 * [ORIG] // [ORIG]        if(r_bohr.empty()) return 0.0L;
 * [ORIG] // [ORIG]        if(r < r_bohr.front() || r > a_bohr) return 0.0L;
 * [ORIG] // [ORIG]        int lo = 0, hi = static_cast<int>(r_bohr.size()) - 1;
 * [ORIG] // [ORIG]        while(hi - lo > 1){
 * [ORIG] // [ORIG]            if(r_bohr[mid] <= r) lo = mid;
 * [ORIG] // [ORIG]        long double dr = r_bohr[hi] - r_bohr[lo];
 * [ORIG] // [ORIG]        if(dr <= 0.0L) return V_hartree[lo];
 * [ORIG] // [ORIG]        long double t = (r - r_bohr[lo]) / dr;
 * [ORIG] // [ORIG]        long double ret = V_hartree[lo]*(1.0L-t) + V_hartree[hi]*t;
 * [ORIG] * \brief x = ln(r/Bohr) における V [Hartree] をスプライン経路で返す。
 * [ORIG] * TMSP62 の TmAPotential::GetPotential_eV (TmMapAPotential.cpp 4-32行) と同じ
 * [ORIG] * 領域外規約である。x < x_0 で最内点の値、x >= x_{n-1} で 0、それ以外は
 * [ORIG] * S(x)/e^x を返す。
     *
     * 領域外の規約はファイル冒頭の表を参照。
     * スプラインが構築されていなければ 0 を返す。
     *
     * 除算に exp(x) ではなく引数の r_bohr を使う。exp(log(r)) の往復は相対で
     * |ln r| eps まで増幅され、Bohr 基準の格子 (ln r は -13.2 から 0.9) では
     * 最大13倍になる。
     */
    long double GetPotential_hartree(long double r_bohr) const
    {
        if(!spline_P_.IsReady() || ln_r_bohr_.empty()) return 0.0L;
        if(!(r_bohr > 0.0L)) return V_hartree_.front();
        if(r_bohr > a_bohr_) return 0.0L;
        long double x = std::log(r_bohr);
        if(x < ln_r_bohr_.front()) return V_hartree_.front();
        //exp と log の往復で x が最終節点を 1 ulp 超えうる。ThCubicSpline::Eval は
        //定義域外で送出する契約なので、ここで吸収する。
        if(x > ln_r_bohr_.back()) x = ln_r_bohr_.back();
        return spline_P_.Eval(x) / r_bohr;
    }
    // [ORIG]    long double GetV_hartree(long double r_bohr) const
    // [ORIG]    {
    // [ORIG]        if(mode_ == kSplineLnRV){
    // [ORIG]            if(!(r_bohr > 0.0L)){
    // [ORIG]                return V_hartree_.empty() ? 0.0L : V_hartree_.front();
    // [ORIG]            }
    // [ORIG]            return GetVFromLnR_hartree(std::log(r_bohr));
    // [ORIG]        }
    // [ORIG]        if(r_bohr_.empty()){ return 0.0L; }
    // [ORIG]        if(r_bohr < r_bohr_.front() || r_bohr > a_bohr_){ return 0.0L; }
    // [ORIG]        // バイナリサーチで区間を特定
    // [ORIG]        int lo = 0, hi = static_cast<int>(r_bohr_.size()) - 1;
    // [ORIG]        while(hi-lo > 1){
    // [ORIG]            int mid = (lo + hi) / 2;
    // [ORIG]            if(r_bohr_[mid] <= r_bohr) lo = mid;
    // [ORIG]            else                       hi = mid;
    // [ORIG]        }
    // [ORIG]        // 線形補間
    // [ORIG]        long double dr = r_bohr_[hi] - r_bohr_[lo];
    // [ORIG]        if(dr <= 0.0L){ return V_hartree_[lo]; }
    // [ORIG]        long double t = (r_bohr - r_bohr_[lo]) / dr;
    // [ORIG]        long double ret = V_hartree_[lo]*(1.0L-t) + V_hartree_[hi]*t;
    // [ORIG]        return ret;
    // [ORIG]    }
    // [ORIG]
    // [ORIG]    long double GetVFromLnR_hartree(long double ln_r_bohr) const
    // [ORIG]    {
    // [ORIG]        if(!spline_P_.IsReady() || ln_r_bohr_.empty()) return 0.0L;
    // [ORIG]        if(ln_r_bohr <  ln_r_bohr_.front()) return V_hartree_.front();
    // [ORIG]        if(ln_r_bohr >= ln_r_bohr_.back())  return 0.0L;
    // [ORIG]        return spline_P_.Eval(ln_r_bohr) / std::exp(ln_r_bohr);
    // [ORIG]    }

    //! P(x) = r V(r) のスプライン。x = ln(r/Bohr)
// [ORIG] //! P(x) = r V(r) のスプライン。x = ln(r/Bohr)。kSplineLnRV でのみ構築される
    const ThCubicSpline &SplineP() const { return spline_P_; }

private:
    ThCubicSpline spline_P_;
};

#endif // TH_ATOMIC_POTENTIAL_H
