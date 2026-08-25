#ifndef TH_ATOMIC_POTENTIAL_H
#define TH_ATOMIC_POTENTIAL_H

/*!
 * \file ThAtomicPotential.h
 * \brief Muffin-tin atomic potential in atomic units.
 *
 * Unit system: ATOMIC UNITS (a.u.)
 *   Length  : Bohr  (a0 = 5.29177210903e-11 m)
 * [ORIG] *   Length  : Bohr  (a0 = 5.29177e-11 m)
 *   Energy  : Hartree  (1 H = 27.211386245988 eV)
 * [ORIG] *   Energy  : Hartree  (1 H = 27.2114 eV)
 *   Charge  : elementary charge  e = 1
 *   Mass    : electron mass  m_e = 1
 *   hbar    : 1
 *
 * Coulomb potential: V(r) = -Z / r  [Hartree],  r in Bohr
 * Muffin-tin model: V(r) = -Z/r for r <= a_bohr,  V(r) = 0 for r > a_bohr.
 *
 * Conversion constants (PhysicalConst.h, namespace cnst, CODATA 2018):
 *   1 Hartree = 27.211386245988 eV
 *   1 Bohr    = 0.529177210903 Angstrom
 * [ORIG] * Conversion constants (for display):
 * [ORIG] *   1 Hartree = 27.2114 eV
 * [ORIG] *   1 Bohr    = 0.529177 Angstrom
 *
 * =========================================================
 *  数表の持ち方
 * =========================================================
 * 数表は対数座標 x = ln(r/Bohr) の等間隔グリッドに置く。補間するのは V ではなく
 * P(x) = r V(r) であり、評価は S(x)/r とする。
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
 * InitCoulomb は最も単純な生成器の1つという位置づけである。
 */

#include "ThCubicSpline.h"
#include "PhysicalConst.h"

#include <vector>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

//  [S7c] 換算定数は PhysicalConst.h の名前空間 cnst にある。
//  ThMultipleScattering.h が同じ量を独立に持っており、片方だけ精度を上げると
//  単位系の混在になるためである。
// [ORIG] //! 変換定数 (表示用)
// [ORIG] constexpr long double kHartreeToEV = 27.2114L;   // 1 Hartree = 27.2114 eV
// [ORIG] constexpr long double kBohrToAngst = 0.529177L;  // 1 Bohr = 0.529177 Angstrom

/*!
 * \brief マフィンティン型原子ポテンシャルを保持するクラス（原子単位系）。
 *
 * 対数座標のグリッド ln_r_bohr_[] とポテンシャル値 V_hartree_[] を保持し、
 * P(x) = r V(r) の3次スプラインを張る。
 * GetPotential_hartree() で任意の r における V(r) を返す。
 */
class ThAtomicPotential
{
public:

    int Z_; //Atomic number
    long double a_bohr_; //マフィンティン球半径 [Bohr]。exp(ln_a_bohr_) と全ビット一致
    long double ln_a_bohr_; //マフィンティン球半径の ln(a/Bohr)
    std::vector<long double> r_bohr_; //動径グリッド [Bohr]。exp(ln_r_bohr_[i])
    std::vector<long double> V_hartree_; //Potential [Hartree] (引力は負)
    std::vector<long double> ln_r_bohr_; //ln{r}。対数座標の等間隔グリッド

    ThAtomicPotential()
        : Z_(1), a_bohr_(0.0L), ln_a_bohr_(std::log(5.0L))
    {
        a_bohr_ = std::exp(ln_a_bohr_); //不変条件
    }

    /*!
     * \brief クーロンポテンシャル V(r) = -Z/r を対数座標の等間隔グリッドで初期化する。
     *
     * \param Z       原子番号
     * \param a_bohr  マフィンティン半径 [Bohr]
     * \param r0_bohr グリッド開始点 [Bohr]（デフォルト 1e-4）
     * \param N       グリッド点数（デフォルト 4000）
     *
     * x_i = ln r0 + i (ln a - ln r0)/(N-1) を作り、V_i = -Z/exp(x_i) を作って
     * InitParamsFromGrid へ渡す。P = r V = -Z は定数なので、3次スプラインは節点間
     * でも厳密に再現する。端点条件に kNotAKnot を選ぶのは任意の3次多項式を厳密に
     * 再現するからである。kClamped は外端に dP/dx = P(x_{n-1}) = -Z を課すが、
     * クーロンの真値は dP/dx = P + r^2 (dV/dr) = -Z + Z = 0 なので厳密性を壊す。
     *
     * S3a-2 で N の下限が2から4になった。InitParamsFromGrid が not-a-knot の
     * 節点数下限として 4 を要求するためである。
     *
     * [S3e] N は精度の調整つまみではない。上のとおり P = r V = -Z が定数なので、
     * 節点をいくつ置いてもスプラインは厳密である。GetPotential_hartree を -Z/r と
     * 比べた最大相対誤差は、Z = 1, 29, 79 のいずれでも N = 4 から 20000 まで
     * 1.5e-19 から 2.2e-19 に留まる (long double の epsilon = 1.084e-19 の2 ulp
     * 以内。r in [1e-4, 2] Bohr の非節点4000点で測定)。N = 4, Z = 1 では 0 である。
     * N が決めるのは ln_r_bohr_ の長さと構築の費用だけである。
     * 既定値 4000 は S3d でユーザーが指定した値であり、ThPhaseShift の既定
     * n_step と同じ数である。
     */
    void InitCoulomb(
        int Z,
        long double a_bohr,
        long double r0_bohr = 1.0e-4L,
        int N = 4000)
    {
        if(N<4){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: N < 4");
        }
        if(r0_bohr<=0.0L){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: r0 <= 0");
        }
        if(a_bohr<=r0_bohr){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: a_bohr <= r0");
        }
        const long double x0 = std::log(r0_bohr);
        const long double xa = std::log(a_bohr);
        const long double step = (xa - x0) / static_cast<long double>(N-1);
        std::vector<long double> x(static_cast<std::size_t>(N));
        std::vector<long double> v(static_cast<std::size_t>(N));
        for(int i=0; i<N; ++i){
            const std::size_t s = static_cast<std::size_t>(i);
            //右端は乗加算の丸めを避けて xa そのものを置く。
            x[s] = (i+1 < N) ? (x0 + static_cast<long double>(i) * step) : xa;
            v[s] = -static_cast<long double>(Z) / std::exp(x[s]);
        }
        InitParamsFromGrid(x, v, xa, Z, ThCubicSpline::kNotAKnot);
    }

    /*!
     * \brief 対数座標のグリッドと P = r V の3次スプラインで初期化する。
     *
     * 呼び出し側が用意した数表を受け取る。値の出所には依存しない。
     *
     * \param ln_r_bohr log-cordinate (Bohr)。単調増加。4点以上。等間隔を想定する
     * \param V_hartree Potential [Hartree]。ln_r_bohr と同じ長さ
     * \param ln_a_bohr マフィンティン境界のlog-cordinate。格子の範囲内であること
     * \param Z         Atomic number
     * \param end       スプラインの端点条件。kPeriodic は受け付けない
     *
     * r は ln r から導く。r_i = exp(x_i) とし、外から r 列を受け取らない。
     * kClamped を選ぶと端の1階微分に (0, P(x_{n-1})) を与える。
     * dP/dx = P + r^2 (dV/dr) であり、芯で V ~ -Z/r なら内側は 0 へ、境界で
     * dV/dr が 0 に近いなら外側は P(a) へ収束するからである。
     */
    void InitParamsFromGrid(
        const std::vector<long double> &ln_r_bohr,
        const std::vector<long double> &V_hartree,
        long double ln_a_bohr,
        int Z,
        ThCubicSpline::EndCondition end = ThCubicSpline::kNotAKnot)
    {
        const std::string tag = "ThAtomicPotential::InitParamsFromGrid: ";
        const int n = ln_r_bohr.size();
        if(n < 4){
            throw std::invalid_argument(tag + "need at least 4 points");
        }
        //  n は直前で 4 以上であることを確かめてあるので、size_t への変換は値を
        //  保つ。for 文のイタレーションに int を使うのは本プロジェクトの規約で
        //  あり、size() と比べるここでは明示的に型を揃える。
        // [ORIG]        //  [S3d] n が int になったので、size_t との比較を明示的に揃える。
        // [ORIG]        //  揃えないと -Wsign-compare が1件出て、G2 の基準5件を超える。
        // [ORIG]        if(V_hartree.size() != n){
        if(V_hartree.size() != static_cast<std::size_t>(n)){
            throw std::invalid_argument(tag + "ln_r_bohr and V_hartree have different sizes");
        }
        for(int i = 0; i < n; ++i){
            if(!std::isfinite(ln_r_bohr[i]) || !std::isfinite(V_hartree[i])){
                throw std::invalid_argument(tag + "non-finite value in the table");
            }
        }
        for(int i = 1; i < n; ++i){
            if(!(ln_r_bohr[i] > ln_r_bohr[i-1])){
                throw std::invalid_argument(tag + "ln_r_bohr is not strictly increasing");
            }
        }
        if(!(ln_a_bohr >= ln_r_bohr.front() && ln_a_bohr <= ln_r_bohr.back())){
            throw std::invalid_argument(tag + "ln_a_bohr is out of the grid");
        }

        std::vector<long double> r(n), P(n);
        for(int i = 0; i < n; ++i){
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
        a_bohr_    = std::exp(ln_a_bohr_); //不変条件
        Z_         = Z;
    }

    /*!
     * \brief r [Bohr] における V(r) [Hartree] を返す。
     *
     * 内部の数表は対数座標 x = ln(r/Bohr) の等間隔グリッドに置く。補間するのは V
     * ではなく P(x) = r V(r) であり、評価は S(x)/r とする。等間隔であることは
     * ThCubicSpline が検出し区間索引が O(1) になる。等間隔でない格子も受け付ける
     * が、その場合は二分探索へ落ちる。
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

    //! P(x) = r V(r) のスプライン。x = ln(r/Bohr)
    const ThCubicSpline &SplineP() const { return spline_P_; }

private:
    ThCubicSpline spline_P_;
};

#endif // TH_ATOMIC_POTENTIAL_H
