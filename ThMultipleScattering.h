/*!
 * \file ThMultipleScattering.h
 * \brief 多重散乱の順モデル (球面波基底、クラスタ厳密解)。
 *        MSPEA (C:/rep/MSPEA/mspea_ms.h) からの移設・モジュール化。
 * \details
 *
 * 物理モデル (多重散乱再構成理論の順問題部分):
 * - 放出源からs波 phi0(r) = h_0(kr) Y_00 を放出
 * - 各散乱体j (位置a_j, 占有率rho_j) はマフィンティンt行列
 *   t_l = e^{i delta_l} sin(delta_l) で弾性散乱する。
 * - サイト入射振幅c_{jL} は多重散乱の自己無撞着方程式
 *     c_{jL} = c0_{jL} + sum_{i != j} sum_{L'} G_{LL'}(a_j - a_i) rho_i t_{l'} c_{iL'}
 *   を線形系 (I - G t rho) c = c0としてEigenのLU分解で解く。
 * - 遠方場 (e^{ikr}/(kr) を単位とする) は
 *     phi(khat) = -i Y_00 + sum_j rho_j e^{-i k khat . a_j}
 *                 sum_L (-i)^{l+1} t_l c_{jL} Y_L(khat)
 *
 * 数学規約 (numpy独立実装の並進恒等式テストで数値検証済み):
 * - 複素球面調和関数Y_lmはCondon-Shortley位相込み
 *   (th_spherical_harmonics.hと同一規約)。
 * - 平面波展開: e^{i k.r} = 4 pi sum_L i^l j_l(kr) Y_L(rhat) Y_L^*(khat)
 * - 自由伝搬の構造定数 (並進定理):
 *     h_{l'}(k|R+rho|) Y_{L'} = sum_L G_{LL'}(R) j_l(k rho) Y_L(rhohat)
 *     G_{LL'}(R) = 4 pi sum_{L''} i^{l-l'+l''} h_{l''}(kR) Y_{L''}^*(Rhat)
 *                  Gaunt(L, L'', L')
 *   (Gaunt(L1,L2,L3) = int Y_L1^* Y_L2 Y_L3 dOmega, m1 = m2 + m3)
 * - 原点s波源からサイトaへの入射振幅 (L'=(0,0) の特殊形):
 *     G_{L,00}(a) = sqrt(4 pi) (-1)^l h_l(ka) Y_L^*(ahat)
 * - 遠方場漸近: h_l(kr) -> (-i)^{l+1} e^{ikr}/(kr)
 *
 * 実装ノート:
 * - 結合テンソルT[(L,L'), L''] = 4 pi i^{l-l'+l''} Gaunt(L,L'',L') を
 *   コンストラクタで一度だけ構築し、構造定数の評価を
 *   行列積G_all = T * F (F[L'',n] = h_{l''}(kR_n) Y_{L''}^*(Rhat_n)) に帰着する。
 * - 単位系は原子単位 (Bohr, Hartree)。Angstrom変換は呼び出し側で行う。
 * - 行列は全てEigen。GUI/Qt/tm_libには依存しない。
 *
 * 利用するth_lib部品:
 * - ThBessel (球Bessel/Neumann, h_l = j_l + i y_l)
 * - ThGauntCoeff (Wigner 3j経由のGaunt係数)
 * - ThSphericalHarmonics (複素Y_lmテーブル)
 * - ThPhaseShift (RK4位相シフト)
 * - [ORIG] - ThElectronScattering (RK4位相シフト)
 *
 */

#ifndef TH_MULTIPLE_SCATTERING_H
#define TH_MULTIPLE_SCATTERING_H

#include <Eigen/Dense>
#include <algorithm>
#include <complex>
#include <vector>
#include <cmath>
#include <stdexcept>
// [2026-07-18] 詳細ログ用 (std::functionのみ。Qt/tm_libには依存しない)
#include <chrono>
#include <cstdarg>
#include <cstdio>
#include <map>
#include <string>

#include "ThComputeContext.h"

#include "th_bessel.h"
#include "ThGauntCoeff.h"
#include "th_spherical_harmonics.h"
#include "ThCoeffSH.h"
#include "PhysicalConst.h"
#include "ThAtomicPotential.h"
// [S4b 2026-08-10] 位相シフト計算を ThPhaseShift へ移行した。
// [ORIG] #include "ThElectronScattering.h"
#include "ThPhaseShift.h"

//  [S7c] M_PI は廃止した。double の式では static_cast<double>(cnst::pi) と書く。
//  値は従来の M_PI と全ビット一致する (PhysicalConst.h の doc) 。
// [ORIG] #ifndef M_PI
// [ORIG] #  define M_PI 3.14159265358979323846
// [ORIG] #endif

/*!
 * \brief 多重散乱モデル (s波エミッタ + マフィンティン散乱体)。
 */
class ThMultipleScattering
{
public:
    using Cplx  = std::complex<double>;
    using MatC  = Eigen::MatrixXcd;
    using VecC  = Eigen::VectorXcd;
    using MatR  = Eigen::MatrixXd;
    using VecR  = Eigen::VectorXd;
    using Mat3R = Eigen::Matrix<double, Eigen::Dynamic, 3>;

    //  [S7c] 2定数は PhysicalConst.h の cnst::bohr_per_angstrom と
    //  cnst::hartree_per_ev へ移した。式と型はそのままなので値は全ビット一致する。
// [ORIG]     static constexpr double kBohrPerAngstrom = 1.0 / 0.529177;
// [ORIG]     static constexpr double kHartreePerEV    = 1.0 / 27.2114;

    // ============================================================
    // [2026-07-18] 詳細ログ
    //
    // 計算メソッドの多くがconstで、かつ既存の呼び出し側の引数を変えたくないため、
    // ThComputeContextへの非所有ポインタをメンバとして持たせる (未設定なら無出力)。
    // 散乱計算はチャンク分割で繰り返し呼ばれるため、同一のタグ (呼び出し箇所) からの
    // 出力は既定で3回までに制限し、GUIのログが溢れないようにする。
    // Verbosity_ >= 2なら無制限。
    // ============================================================

    const ThComputeContext *ctx_ = nullptr;
    mutable std::map<std::string, int> logCount_;   //!< タグごとの出力回数
    int logBudget_ = 3;                             //!< タグごとの出力上限

    //! ログの出力先を設定する (nullptrで無効化)。
    void SetContext(const ThComputeContext *c) { ctx_ = c; logCount_.clear(); }

    //! 詳細ログが有効か (重い集計を行う前の判定用)。
    bool IsLogging() const { return ctx_ && ctx_->IsDetail(); }

    //! 同一タグの出力上限を変える。
    void SetLogBudget(int n) { logBudget_ = n; }

    /*!
     * \brief 詳細ログを1行出力する。
     * \param tag 呼び出し箇所の識別子 (出力回数の制限単位)
     */
    void LogD(const char *tag, const char *fmt, ...) const
    {
        if(!IsLogging()) return;
        if(ctx_->Verbosity_ < 2){
            int &n = logCount_[tag];
            if(n >= logBudget_) return;
            ++n;
            if(n == logBudget_){
                char b[512];
                va_list ap;
                va_start(ap, fmt);
                std::vsnprintf(b, sizeof(b), fmt, ap);
                va_end(ap);
                ctx_->LogDetail(std::string("[ms] ") + b);
                ctx_->LogDetail(std::string("[ms] (以降の ") + tag + " のログは省略する)");
                return;
            }
        }
        char b[512];
        va_list ap;
        va_start(ap, fmt);
        std::vsnprintf(b, sizeof(b), fmt, ap);
        va_end(ap);
        ctx_->LogDetail(std::string("[ms] ") + b);
    }

    //! 回数制限なしの詳細ログ (1回だけ呼ばれる設定情報用)。
    void LogRaw(const char *fmt, ...) const
    {
        if(!IsLogging()) return;
        char b[512];
        va_list ap;
        va_start(ap, fmt);
        std::vsnprintf(b, sizeof(b), fmt, ap);
        va_end(ap);
        ctx_->LogDetail(std::string("[ms] ") + b);
    }

    //! 経過時間計測の補助。
    static double ElapsedMs(const std::chrono::steady_clock::time_point &t0)
    {
        return std::chrono::duration<double, std::milli>(
                   std::chrono::steady_clock::now() - t0).count();
    }

    // ============================================================
    // 静的ヘルパ (基底関数)
    // ============================================================

    //! 球Hankel関数h_l^{(1)}(x) をl = 0..lmaxまで返す (ThBessel利用)。
    static VecC SphHankel1(int lmax, double x)
    {
        // [2026-08-05] th_bessel.h の全次数一括インターフェイスへ移行。
        // 次数ごとに漸化式を登り直していたため O(lmax^2) だったものが O(lmax) になる。
        // 1回の掃引と1つの規格化で得た表なので、3項漸化式を厳密に満たす。
        // [ORIG] VecC h(lmax + 1);
        // [ORIG] for(int l = 0; l <= lmax; ++l){
        // [ORIG]     const double j = static_cast<double>(ThBessel::sf_sph_bessel (l, (long double)x));
        // [ORIG]     const double y = static_cast<double>(ThBessel::sf_sph_neumann(l, (long double)x));
        // [ORIG]     h(l) = Cplx(j, y);
        // [ORIG] }
        // [S4c 2026-08-10] j_l と y_l を別々に取って複素数を組む代わりに、
        // th_bessel.h の球Hankel関数をそのまま使う。同じ量を2箇所で組み立てる
        // 状態を解消する。_sph_hankel_impl (th_bessel.h) も同じ lmax と同じ x で
        // sf_sph_bessel と sf_sph_neumann を呼び complex(j, +y) を作るため、
        // double へ落とした結果は変わらない。
        // [ORIG]         VecC h(lmax + 1);
        // [ORIG]         std::vector<long double> jt, yt;
        // [ORIG]         ThBessel::sf_sph_bessel (lmax, (long double)x, jt);
        // [ORIG]         ThBessel::sf_sph_neumann(lmax, (long double)x, yt);
        // [ORIG]         for(int l = 0; l <= lmax; ++l)
        // [ORIG]             h(l) = Cplx(static_cast<double>(jt[(std::size_t)l]),
        // [ORIG]                         static_cast<double>(yt[(std::size_t)l]));
        // [ORIG]         return h;
        VecC h(lmax + 1);
        std::vector<std::complex<long double> > ht;
        ThBessel::sf_sph_hankel1(lmax, (long double)x, ht);
        for(int l = 0; l <= lmax; ++l)
            h(l) = Cplx(static_cast<double>(ht[(std::size_t)l].real()),
                        static_cast<double>(ht[(std::size_t)l].imag()));
        return h;
    }

    // [2026-08-05] SphBesselDownward を削除した。
    // th_bessel.h の sf_sph_bessel が l >= x で下降漸化式 (Miller法) を使うように
    // なったため、本関数の存在理由 (th_bessel の上昇漸化式が l > x で不安定) が
    // 消えた。呼び出し元は ThBessel::sf_sph_bessel へ移行済みである。
    // 本関数は double 精度、再スケール無し、規格化に j_0 のみを使っており、
    // x が pi の整数倍近傍で j_0 が 0 に近づくと比が悪条件になる欠点があった。
    // [ORIG] //! 下降漸化式 (Miller法) による球Bessel j_l。l > xの領域でも安定。
    // [ORIG] //! th_besselの上昇漸化式はl > xで不安定なため、自己検証 (並進恒等式) 用。
    // [ORIG] static VecR SphBesselDownward(int lmax, double x)
    // [ORIG] {
    // [ORIG]     VecR out(lmax + 1);
    // [ORIG]     if(x < 1e-12){
    // [ORIG]         out.setZero(); out(0) = 1.0;
    // [ORIG]         return out;
    // [ORIG]     }
    // [ORIG]     const int M = lmax + 25 + static_cast<int>(x);
    // [ORIG]     double jp = 0.0, jc = 1e-30;
    // [ORIG]     for(int l = M; l >= 0; --l){
    // [ORIG]         const double jm = (2.0*l + 3.0)/x*jc - jp;
    // [ORIG]         jp = jc; jc = jm;
    // [ORIG]         if(l <= lmax) out(l) = jm;
    // [ORIG]     }
    // [ORIG]     out *= (std::sin(x)/x) / out(0);
    // [ORIG]     return out;
    // [ORIG] }

    /*!
     * \brief 複素球面調和関数テーブル。
     *        列nが方向 (theta_n, phi_n)、行が複合指標L = l(l+1)+m。
     */
    static MatC YlmTable(int lmax, const VecR &theta, const VecR &phi)
    {
        const int nL = (lmax + 1)*(lmax + 1);
        const Eigen::Index N = theta.size();
        MatC Y(nL, N);
        ThSphericalHarmonics sh;
        ThCoeffSH<std::complex<long double>> tbl;
        for(Eigen::Index n = 0; n < N; ++n){
            sh.GetSphericalHarmonics(tbl, lmax, (long double)theta(n), (long double)phi(n));
            for(int l = 0; l <= lmax; ++l){
                for(int m = -l; m <= l; ++m){
                    Y(l*(l + 1) + m, n) = static_cast<Cplx>(tbl(l, m));
                }
            }
        }
        return Y;
    }

    /*!
     * \brief 位相シフトdelta_lの計算 (ThPhaseShiftのRK4実装を利用)。
     *
     * [S4b 2026-08-10] ThElectronScattering から ThPhaseShift へ移行した。
     * 返り値は移行前と一致しない。ThPhaseShift は S4e で次の2点を変えている。
     *   - k、r、hをlong doubleのまま扱う。移行前はkをdoubleへ丸め、rとhも
     *     doubleへキャストしてRK4を回していた。
     *   - 評価点を累積和ではなくr0 + i hで作り直し、最終ステップの右端を
     *     厳密にaに固定する。移行前は最終ステップのk4評価点がaを1 ulp超え、
     *     ThAtomicPotential::GetVが0を返して2V(a)が重みh/6のまま脱落する
     *     ことがあった。
     * 差の実測はwikiのRadialWaveFunction-S4b.mdにある。
     *
     * r0とn_stepはThPhaseShiftの既定値 (1e-4 Bohr、4000) に任せる。
     * 移行前のThElectronScattering::ComputePhaseShiftsも同じ既定値であった。
     *
     * \param Z        原子番号
     * \param aMt_bohr マフィンティン半径 [Bohr]
     * \param Ek_eV    運動エネルギー [eV] (> 0)
     * \param lmax     最大l (>= 0)
     */
    static VecR ComputePhaseShifts(int Z, double aMt_bohr, double Ek_eV, int lmax)
    {
        // 2件の検証は移行前のThElectronScattering::ComputePhaseShiftsが
        // 持っていたものである。ThPhaseShift::LogDerivativeはk <= 0を
        // 捕まえるがlmax < 0は捕まえない (ループが回らず空のVecRが返る) ため、
        // 呼び出し側に残す。
        if(Ek_eV <= 0.0)
            throw std::invalid_argument("ThMultipleScattering::ComputePhaseShifts: Ek <= 0");
        if(lmax < 0)
            throw std::invalid_argument("ThMultipleScattering::ComputePhaseShifts: lmax < 0");

        ThAtomicPotential pot;
        pot.InitCoulomb(Z, (long double)aMt_bohr);
        // E = k^2/2 (原子単位) より k = sqrt(2E)
        const long double k = std::sqrt(2.0L*(long double)(Ek_eV*cnst::hartree_per_ev));
// [ORIG]         const long double k = std::sqrt(2.0L*(long double)(Ek_eV*kHartreePerEV));
        ThPhaseShift ps;
        VecR delta(lmax + 1);
        for(int l = 0; l <= lmax; ++l)
            delta(l) = (double)ps.ComputePhaseShiftAtL(pot, l, k);
        return delta;
        // [ORIG]     ThAtomicPotential pot;
        // [ORIG]     pot.InitCoulomb(Z, (long double)aMt_bohr);
        // [ORIG]     ThElectronScattering es;
        // [ORIG]     es.ComputePhaseShifts(pot, Ek_eV*kHartreePerEV, lmax);
        // [ORIG]     VecR delta(lmax + 1);
        // [ORIG]     for(int l = 0; l <= lmax; ++l) delta(l) = es.GetPhaseShift(l);
        // [ORIG]     return delta;
    }

    // ============================================================
    // モデル本体
    // ============================================================

    double k_;          //!< 光電子波数 [1/Bohr]
    int    lmax_;       //!< 部分波打ち切り
    int    nL_;         //!< (lmax+1)^2
    int    lmax2_;      //!< 構造定数の中間展開2*lmax
    int    nL2_;        //!< (2*lmax+1)^2
    VecC   t_;          //!< t_lをL指標に展開 (サイズnL)
    Eigen::VectorXi lof_;   //!< L指標 -> l
    VecC   ffac_;       //!< 遠方場因子 (-i)^{l+1} (サイズnL)
    MatC   T_;          //!< 結合テンソル (nL*nL, nL2)
    Eigen::VectorXi lof2_;  //!< L'' 指標 -> l''
    // [M2] 放出源振幅B_L (L = l(l+1)+m指標、サイズ (lmaxB+1)^2)。
    //      源波はphi_src(r) = sum_L B_L h_l(kr) Y_L(rhat)。
    //      既定はs波 (サイズ1、B_00 = 1)。
    VecC   B_;
    // [2026-07-18] 詳細ログ用に構築時の情報を保持する (計算には使わない)。
    VecR   delta_;          //!< 位相シフト [rad]
    double tensorMs_ = 0.0; //!< 結合テンソル構築の所要時間 [ms]
    long   tensorNnz_ = 0;  //!< 結合テンソルの非零要素数

    /*!
     * \param k     波数 [1/Bohr]
     * \param delta 位相シフトdelta_l [rad] (サイズlmax+1)
     */
    ThMultipleScattering(double k, const VecR &delta)
        : k_(k)
    {
        delta_ = delta;
        lmax_ = static_cast<int>(delta.size()) - 1;
        if(lmax_ < 0) throw std::invalid_argument("ThMultipleScattering: empty delta");
        nL_   = (lmax_ + 1)*(lmax_ + 1);
        lmax2_ = 2*lmax_;
        nL2_  = (lmax2_ + 1)*(lmax2_ + 1);

        t_.resize(nL_); ffac_.resize(nL_); lof_.resize(nL_);
        for(int l = 0; l <= lmax_; ++l){
            const Cplx tl = std::exp(Cplx(0.0, delta(l))) * std::sin(delta(l));
            for(int m = -l; m <= l; ++m){
                const int i = l*(l + 1) + m;
                t_(i) = tl;
                lof_(i) = l;
                // (-i)^{l+1}
                static const Cplx miPow[4] = {Cplx(1,0), Cplx(0,-1), Cplx(-1,0), Cplx(0,1)};
                ffac_(i) = miPow[(l + 1) % 4];
            }
        }
        lof2_.resize(nL2_);
        for(int l = 0; l <= lmax2_; ++l)
            for(int m = -l; m <= l; ++m)
                lof2_(l*(l + 1) + m) = l;

        // [M2] 既定の源はs波 (B_00 = 1)
        B_ = VecC::Zero(1);
        B_(0) = Cplx(1.0, 0.0);

        BuildCouplingTensor();
    }

    // ============================================================
    // [M2] 放出源振幅B_Lの設定・変換
    // ============================================================

    /*!
     * \brief 放出源振幅を設定する。
     * \param B サイズ (lmaxB+1)^2の複素係数 (L = l(l+1)+m指標)。
     *          源波phi_src(r) = sum_L B_L h_l(kr) Y_L(rhat)。
     *          制約lmaxB <= lmax (結合テンソルの展開次数lmax2 = 2*lmaxが
     *          L + L' <= lmax + lmaxBを被覆する条件)。
     */
    void SetSource(const VecC &B)
    {
        const int lmaxB = (int)std::lround(std::sqrt((double)B.size())) - 1;
        if((lmaxB + 1)*(lmaxB + 1) != (int)B.size())
            throw std::invalid_argument(
                "ThMultipleScattering::SetSource: B size must be (lmaxB+1)^2");
        if(lmaxB > lmax_)
            throw std::invalid_argument(
                "ThMultipleScattering::SetSource: lmaxB > lmax is not supported");
        B_ = B;
    }

    //! 現在の源振幅を返す。
    const VecC &GetSource() const { return B_; }

    //! [M2] 与えられた源振幅がs波 (B_00のみ) かどうか。
    static bool IsSWave(const VecC &B)
    {
        if(B.size() == 1) return true;
        for(Eigen::Index i = 1; i < B.size(); ++i)
            if(std::abs(B(i)) > 0.0) return false;
        return true;
    }

    //! 現在の源がs波 (B_00のみ) かどうか。
    bool IsSWaveSource() const { return IsSWave(B_); }

    /*!
     * \brief 遠方場規約の終状態係数 (ThDipoleTransition::SelectionRule +
     *        ThDipoleTransition::ApplyPhaseShift適用後のThCoeffSH) から
     *        源振幅B_Lを作る。
     * [ORIG]        ThElectronScattering::ApplyPhaseShift適用後のThCoeffSH) から
     *
     * 対応関係: ThDipoleTransition系は遠方場強度を |sum_L c_L Y_L|^2と
     * 定義する (c_L = finalState(l,m)、(-i)^l e^{i delta_l} 適用済み)。
     * 本クラスの源波はh_l係数B_Lで定義され、その遠方場は
     * sum_L (-i)^{l+1} B_L Y_Lである。両者を一致させるには
     * B_L = i^{l+1} c_Lとすればよい (全体位相iは強度に影響しない)。
     */
    static VecC SourceFromCoeffSH(const ThCoeffSH<std::complex<long double>> &fs)
    {
        const int lmaxB = (int)fs.GetLMax();
        const int nB = (lmaxB + 1)*(lmaxB + 1);
        static const Cplx iPow[4] = {Cplx(1,0), Cplx(0,1), Cplx(-1,0), Cplx(0,-1)};
        VecC B = VecC::Zero(nB);
        for(int l = 0; l <= lmaxB; ++l)
            for(int m = -l; m <= l; ++m)
                B(l*(l + 1) + m) = iPow[(l + 1) % 4]
                                   * static_cast<Cplx>(fs(l, m));
        return B;
    }

    //! 結合テンソルT[(L,L'),L''] = 4 pi i^{l-l'+l''} Gaunt(L,L'',L') の構築。
    void BuildCouplingTensor()
    {
        const auto t0 = std::chrono::steady_clock::now();
        static const Cplx iPow[4] = {Cplx(1,0), Cplx(0,1), Cplx(-1,0), Cplx(0,-1)};
        T_ = MatC::Zero((Eigen::Index)nL_*nL_, nL2_);
        for(int l = 0; l <= lmax_; ++l)
        for(int m = -l; m <= l; ++m){
            const int i1 = l*(l + 1) + m;
            for(int lp = 0; lp <= lmax_; ++lp)
            for(int mp = -lp; mp <= lp; ++mp){
                const int i2 = lp*(lp + 1) + mp;
                const int mpp = m - mp;
                for(int lpp = std::abs(l - lp); lpp <= l + lp; ++lpp){
                    if(std::abs(mpp) > lpp) continue;
                    const double g = static_cast<double>(
                        ThGauntCoeff::Gaunt(l, m, lpp, mpp, lp, mp));
                    if(g == 0.0) continue;
                    const int ip = ((l - lp + lpp) % 4 + 4) % 4;
                    T_((Eigen::Index)i1*nL_ + i2, lpp*(lpp + 1) + mpp)
                        = 4.0*static_cast<double>(cnst::pi)*iPow[ip]*g;
                }
            }
        }
        // [2026-07-18] 詳細ログ用の統計 (この時点ではまだctx_未設定のため保持のみ)
        tensorMs_ = ElapsedMs(t0);
        tensorNnz_ = 0;
        for(Eigen::Index c = 0; c < T_.cols(); ++c)
            for(Eigen::Index r = 0; r < T_.rows(); ++r)
                if(T_(r,c) != Cplx(0.0,0.0)) ++tensorNnz_;
    }

    /*!
     * \brief [2026-07-18] モデル設定の詳細ログを出す。
     *
     * コンストラクタではまだSetContext()されていないため、
     * 呼び出し側がSetContext()の直後に明示的に呼ぶ。
     * 位相シフトは部分波断面積sigma_l = 4 pi (2l+1) sin^2(delta_l)/k^2の形で示す。
     * これは各角運動量チャネルが散乱にどれだけ寄与しているかの直接の指標であり、
     * lmaxの打ち切りが妥当かどうかの判断に使える。
     */
    void LogModelSetup() const
    {
        if(!IsLogging()) return;
        const double Ek = 0.5*k_*k_/cnst::hartree_per_ev;
// [ORIG]         const double Ek = 0.5*k_*k_/kHartreePerEV;
        LogRaw("k = %.4f 1/Bohr (Ek = %.1f eV)、lmax = %d、nL = %d、"
                      "lmax2 = %d、nL2 = %d", k_, Ek, lmax_, nL_, lmax2_, nL2_);
        LogRaw("結合テンソル: %ld x %ld、非零 %ld (%.2f%%)、構築 %.1f ms",
             (long)T_.rows(), (long)T_.cols(), tensorNnz_,
             100.0*(double)tensorNnz_/(double)(T_.rows()*T_.cols()), tensorMs_);

        double sigTot = 0.0;
        int lEff = 0;
        for(int l = 0; l <= lmax_ && l < (int)delta_.size(); ++l){
            const double s2 = std::sin(delta_(l))*std::sin(delta_(l));
            const double sig = 4.0*static_cast<double>(cnst::pi)*(2*l + 1)*s2/(k_*k_);
            sigTot += sig;
            if(s2 > 1e-6) lEff = l;
        }
        for(int l = 0; l <= lmax_ && l < (int)delta_.size(); ++l){
            const double s2 = std::sin(delta_(l))*std::sin(delta_(l));
            const double sig = 4.0*static_cast<double>(cnst::pi)*(2*l + 1)*s2/(k_*k_);
            LogRaw(
                 "l = %d: delta = %+8.5f rad、|t_l| = %.5f、"
                 "sigma_l = %10.4f Bohr^2 (%5.1f%%)",
                 l, delta_(l), std::abs(std::sin(delta_(l))), sig,
                 sigTot > 0.0 ? 100.0*sig/sigTot : 0.0);
        }
        LogRaw(
             "全断面積 sigma = %.4f Bohr^2、有効な最大l = %d (lmax = %d)%s",
             sigTot, lEff, lmax_,
             lEff >= lmax_ ? " ← 打ち切り不足の疑い" : "");
    }

    /*!
     * \brief 構造定数の一括評価。
     * \param Rs 変位ベクトル (Nd,3) [Bohr]。行き先サイト - 元サイト。
     * \return G_all (nL*nL, Nd)。列nの格納順はi1*nL+i2 (i1=L行, i2=L' 列)。
     */
    MatC StructureConstants(const Mat3R &Rs) const
    {
        const Eigen::Index Nd = Rs.rows();
        MatC F(nL2_, Nd);
        VecR th(Nd), ph(Nd);
        for(Eigen::Index n = 0; n < Nd; ++n){
            const double Rn = Rs.row(n).norm();
            th(n) = std::acos(std::clamp(Rs(n,2)/Rn, -1.0, 1.0));
            ph(n) = std::atan2(Rs(n,1), Rs(n,0));
        }
        const MatC Y2 = YlmTable(lmax2_, th, ph);
        for(Eigen::Index n = 0; n < Nd; ++n){
            const double Rn = Rs.row(n).norm();
            const VecC h = SphHankel1(lmax2_, k_*Rn);
            for(int i = 0; i < nL2_; ++i){
                F(i, n) = h(lof2_(i)) * std::conj(Y2(i, n));
            }
        }
        return T_ * F;   // (nL*nL, Nd)
    }

    /*!
     * \brief 源波からサイトへの入射振幅c0_{L}(a) の一括評価。
     *
     * [M2] 一般化: c0_{iL} = sum_{L'} G_{LL'}(a_i) B_{L'}。
     * s波源 (B_00のみ) は解析式G_{L,00}(a) = sqrt(4 pi)(-1)^l h_l(ka) Y_L^*(ahat)
     * の高速経路を使う (一般経路と同値、M1との数値一致を保証)。
     *
     * \param pts サイト位置 (Ns,3) [Bohr]
     * \return (nL, Ns)
     */
    MatC SourceAmplitudes(const Mat3R &pts) const
    {
        return SourceAmplitudesFor(pts, B_);
    }

    //! [M2] 明示的な源振幅Bに対する入射振幅 (SourceAmplitudesの実体)。
    MatC SourceAmplitudesFor(const Mat3R &pts, const VecC &B) const
    {
        const Eigen::Index Ns = pts.rows();
        if(IsSWave(B)){
            // [ORIG M1のロジック] s波の解析式 (B_00倍を付加)
            VecR th(Ns), ph(Ns);
            for(Eigen::Index n = 0; n < Ns; ++n){
                const double rn = pts.row(n).norm();
                th(n) = std::acos(std::clamp(pts(n,2)/rn, -1.0, 1.0));
                ph(n) = std::atan2(pts(n,1), pts(n,0));
            }
            const MatC Y = YlmTable(lmax_, th, ph);
            MatC c0(nL_, Ns);
            const double s4pi = std::sqrt(4.0*static_cast<double>(cnst::pi));
            for(Eigen::Index n = 0; n < Ns; ++n){
                const double rn = pts.row(n).norm();
                const VecC h = SphHankel1(lmax_, k_*rn);
                for(int i = 0; i < nL_; ++i){
                    const int l = lof_(i);
                    const double sgn = (l % 2 == 0) ? 1.0 : -1.0;
                    c0(i, n) = s4pi * sgn * h(l) * std::conj(Y(i, n));
                }
            }
            if(B(0) != Cplx(1.0, 0.0)) c0 *= B(0);
            return c0;
        }
        // [M2] 一般経路: 構造定数と源振幅の縮約
        const MatC Gall = StructureConstants(pts);   // (nL*nL, Ns)
        MatC c0 = MatC::Zero(nL_, Ns);
        const Eigen::Index nB = B.size();
        for(Eigen::Index n = 0; n < Ns; ++n){
            for(int a = 0; a < nL_; ++a){
                Cplx s(0.0, 0.0);
                for(Eigen::Index b = 0; b < nB; ++b){
                    if(B(b) == Cplx(0.0, 0.0)) continue;
                    s += Gall((Eigen::Index)a*nL_ + b, n) * B(b);
                }
                c0(a, n) = s;
            }
        }
        return c0;
    }

    /*!
     * \brief [M2] 参照波 (源の遠方場、単位e^{ikr}/(kr))。
     *        phi0(khat) = sum_L (-i)^{l+1} B_L Y_L(khat)。
     *        s波では定数 -i/sqrt(4 pi) (従来のPhi0())。
     * \param Yk khatでのYテーブル (nL, Np)
     */
    VecC ReferenceWave(const MatC &Yk) const
    {
        return ReferenceWaveFor(Yk, B_);
    }

    //! [M2] 明示的な源振幅Bに対する参照波 (ReferenceWaveの実体)。
    VecC ReferenceWaveFor(const MatC &Yk, const VecC &B) const
    {
        const Eigen::Index Np = Yk.cols();
        if(IsSWave(B)){
            // (-i)^{0+1} B_00 Y_00 = B_00 * (-i/sqrt(4 pi))
            return VecC::Constant(Np, B(0)*Phi0());
        }
        static const Cplx miPow[4] = {Cplx(1,0), Cplx(0,-1), Cplx(-1,0), Cplx(0,1)};
        VecC coef = VecC::Zero(nL_);
        for(Eigen::Index i = 0; i < B.size(); ++i){
            const int l = lof_((int)i);
            coef(i) = miPow[(l + 1) % 4]*B(i);
        }
        return Yk.transpose()*coef;
    }

    /*!
     * \brief 多重散乱の自己無撞着方程式を解く。
     * \param atoms 散乱体位置 (Na,3) [Bohr]
     * \param occ   占有率 (Na)。空なら全て1。
     * \return c (Na*nL): サイトjの入射振幅c_{jL} = c(j*nL + L)
     */
    //! [M2] 多重散乱行列M = I - G t rhoの構築 (SolveMSから分離)。
    MatC BuildScatteringMatrix(const Mat3R &atoms, const VecR &occ = VecR()) const
    {
        const Eigen::Index Na = atoms.rows();
        VecR oc;
        if(occ.size()) oc = occ; else oc = VecR::Ones(Na);
        MatC M = MatC::Identity(Na*nL_, Na*nL_);
        if(Na == 1) return M;

        // ペア変位を列挙して構造定数を一括評価
        std::vector<std::pair<int,int>> pairs;
        pairs.reserve(Na*(Na - 1));
        Mat3R Rs(Na*(Na - 1), 3);
        for(Eigen::Index i = 0; i < Na; ++i)
            for(Eigen::Index j = 0; j < Na; ++j){
                if(i == j) continue;
                Rs.row((Eigen::Index)pairs.size()) = atoms.row(i) - atoms.row(j);
                pairs.push_back({(int)i, (int)j});
            }
        const MatC Gall = StructureConstants(Rs);
        // [2026-07-18] 詳細ログ: クラスタの幾何と多重散乱の強さ
        if(IsLogging()){
            double rmin = 1e300, rmax = 0.0;
            for(Eigen::Index n = 0; n < Rs.rows(); ++n){
                const double r = Rs.row(n).norm();
                rmin = std::min(rmin, r); rmax = std::max(rmax, r);
            }
            LogD("ms-matrix",
                 "散乱行列: %ld x %ld (Na = %ld、nL = %d)、原子対 %ld、"
                 "原子間距離 %.2f-%.2f Bohr (kR = %.1f-%.1f)",
                 (long)(Na*nL_), (long)(Na*nL_), (long)Na, nL_,
                 (long)pairs.size(), rmin, rmax, k_*rmin, k_*rmax);
        }
        for(std::size_t n = 0; n < pairs.size(); ++n){
            const int i = pairs[n].first, j = pairs[n].second;
            // M_{iL, jL'} -= occ_j * G_{LL'} * t_{L'}
            for(int a = 0; a < nL_; ++a)
                for(int b = 0; b < nL_; ++b)
                    M(i*nL_ + a, j*nL_ + b) -=
                        oc(j) * Gall((Eigen::Index)a*nL_ + b, (Eigen::Index)n) * t_(b);
        }
        // [2026-07-18] 非対角ブロック (G t rho) の最大ノルム。
        // これは多重散乱級数の実効的な比であり、1に近いほど自己無撞着解が
        // 単散乱近似から離れ、Neumann級数の収束が遅くなる。
        if(IsLogging() && Na > 1){
            double gmax = 0.0;
            for(Eigen::Index i = 0; i < Na; ++i)
                for(Eigen::Index j = 0; j < Na; ++j){
                    if(i == j) continue;
                    gmax = std::max(gmax, M.block(i*nL_, j*nL_, nL_, nL_).norm());
                }
            LogD("ms-matrix", "非対角ブロック最大ノルム max||G t rho|| = %.4e", gmax);
        }
        return M;
    }

    //! \param Bsrc [M2] 明示的な源振幅 (nullptrなら現在のB_)
    VecC SolveMS(const Mat3R &atoms, const VecR &occ = VecR(),
                 const VecC *Bsrc = nullptr) const
    {
        const Eigen::Index Na = atoms.rows();
        const MatC c0m = Bsrc ? SourceAmplitudesFor(atoms, *Bsrc)
                              : SourceAmplitudes(atoms);   // (nL, Na)
        VecC c0(Na*nL_);
        for(Eigen::Index j = 0; j < Na; ++j) c0.segment(j*nL_, nL_) = c0m.col(j);
        if(Na == 1) return c0;
        // [M2] 行列構築をBuildScatteringMatrixに分離 (挙動は不変)
        const MatC M = BuildScatteringMatrix(atoms, occ);
        const auto t0 = std::chrono::steady_clock::now();
        const VecC c = M.partialPivLu().solve(c0);
        // [2026-07-18] 詳細ログ: 解の妥当性と多重散乱の寄与
        if(IsLogging()){
            const double ms = ElapsedMs(t0);
            const double n0 = c0.norm();
            const double res = (M*c - c0).norm()/(n0 > 0.0 ? n0 : 1.0);
            const double msc = (c - c0).norm()/(n0 > 0.0 ? n0 : 1.0);
            LogD("ms-solve",
                 "LU求解: %.1f ms、相対残差 = %.2e、"
                 "多重散乱寄与 ||c-c0||/||c0|| = %.4f", ms, res, msc);
            // lシェルごとの散乱振幅ノルム ||t_l c_l||。
            // 遠方場に実際に寄与するのはt_l c_{jL} なので、この量が高lで
            // 十分小さくなっていれば部分波の打ち切りlmaxは妥当である。
            // (c_l 自体はh_l(kR) の増大を反映して高lでも小さくならない。)
            std::string s;
            char b[64];
            double tcMax = 0.0, tcLast = 0.0;
            for(int l = 0; l <= lmax_; ++l){
                double sum = 0.0;
                for(Eigen::Index j = 0; j < Na; ++j)
                    for(int i = 0; i < nL_; ++i)
                        if(lof_(i) == l) sum += std::norm(t_(i)*c(j*nL_ + i));
                const double v = std::sqrt(sum);
                tcMax = std::max(tcMax, v);
                if(l == lmax_) tcLast = v;
                std::snprintf(b, sizeof(b), " %.2e", v);
                s += b;
            }
            LogD("ms-solve", "lシェル別 ||t_l c_l|| (l = 0..%d):%s", lmax_, s.c_str());
            LogD("ms-solve", "打ち切り比 ||t_lmax c_lmax|| / max = %.2e%s",
                 tcMax > 0.0 ? tcLast/tcMax : 0.0,
                 (tcMax > 0.0 && tcLast/tcMax > 1e-3) ? " ← lmaxを増やす余地あり" : "");
        }
        return c;
    }

    /*!
     * \brief 遠方場phi(khat) (単位e^{ikr}/(kr))。
     * \param atoms  散乱体位置 (Na,3) [Bohr]
     * \param khat   放出方向 (3, Np)
     * \param Yk     khatでのYテーブル (nL, Np)
     * \param c      SolveMSの解 (Na*nL)
     * \param occ    占有率 (Na)。空なら全て1。
     */
    VecC FarField(const Mat3R &atoms, const MatR &khat, const MatC &Yk,
                  const VecC &c, const VecR &occ = VecR()) const
    {
        const Eigen::Index Na = atoms.rows();
        const Eigen::Index Np = khat.cols();
        VecR oc;
        if(occ.size()) oc = occ; else oc = VecR::Ones(Na);
        // [M2] 参照波を源依存に一般化 (s波では従来どおり定数Phi0())
        // [ORIG] VecC phi = VecC::Constant(Np, Phi0());
        VecC phi = ReferenceWave(Yk);
        const VecC ref = phi;   // [2026-07-18] 散乱波との比を出すため参照波を控える
        for(Eigen::Index j = 0; j < Na; ++j){
            VecC coef = ffac_.cwiseProduct(t_).cwiseProduct(c.segment(j*nL_, nL_));
            VecC ang = Yk.transpose() * coef;          // (Np)
            for(Eigen::Index p = 0; p < Np; ++p){
                const double kdot = k_*(khat(0,p)*atoms(j,0)
                                      + khat(1,p)*atoms(j,1)
                                      + khat(2,p)*atoms(j,2));
                phi(p) += oc(j) * std::exp(Cplx(0.0, -kdot)) * ang(p);
            }
        }
        // [2026-07-18] 詳細ログ: 参照波と散乱波の大きさの比較。
        // chi = I/<I> - 1の振幅はおおよそ2|phi_sc|/|phi_ref|であり、
        // この比が大きいとホログラムの弱散乱近似 (SPEAの前提) から外れる。
        if(IsLogging()){
            const VecC sc = phi - ref;
            const double rmean = ref.cwiseAbs().mean();
            const double smax = sc.cwiseAbs().maxCoeff();
            const double smean = sc.cwiseAbs().mean();
            const VecR I = phi.cwiseAbs2();
            LogD("farfield",
                 "遠方場: Np = %ld、Na = %ld、|参照波| = %.4f、"
                 "|散乱波| 平均 %.4f / 最大 %.4f (比 %.3f / %.3f)",
                 (long)Np, (long)Na, rmean, smean, smax,
                 rmean > 0.0 ? smean/rmean : 0.0,
                 rmean > 0.0 ? smax/rmean : 0.0);
            LogD("farfield", "強度I: min = %.5f、max = %.5f、mean = %.5f",
                 I.minCoeff(), I.maxCoeff(), I.mean());
        }
        return phi;
    }

    //! 参照波 (s波エミッタ) の遠方場定数 -i Y_00 = -i / sqrt(4 pi)。
    static Cplx Phi0() { return Cplx(0.0, -1.0/std::sqrt(4.0*static_cast<double>(cnst::pi))); }

    /*!
     * \brief 遠方場強度I(khat) = |phi|^2 (占有率1の散乱体)。
     */
    VecR Intensity(const Mat3R &atoms, const MatR &khat, const MatC &Yk) const
    {
        const VecC c = SolveMS(atoms);
        const VecC phi = FarField(atoms, khat, Yk, c);
        return phi.cwiseAbs2();
    }

    /*!
     * \brief [M2] 多成分源 (偏光成分ごとの非干渉和) の遠方場強度。
     *        I(khat) = sum_p |phi_p(khat)|^2。
     *        多重散乱行列 (I - G t) のLU分解は源に依存しないため
     *        1回だけ分解し、右辺 (源振幅) を差し替えて解く。
     * \param Bs 源振幅のリスト (各サイズ (lmaxB+1)^2、lmaxB <= lmax)
     */
    VecR IntensityMulti(const Mat3R &atoms, const MatR &khat, const MatC &Yk,
                        const std::vector<VecC> &Bs) const
    {
        const Eigen::Index Na = atoms.rows();
        const Eigen::Index Np = khat.cols();
        if(Bs.empty()) return Intensity(atoms, khat, Yk);

        Eigen::PartialPivLU<MatC> lu;
        const bool useLu = (Na > 1);
        if(useLu) lu.compute(BuildScatteringMatrix(atoms));
        LogD("multi", "多成分源: %d成分 (LU分解は1回、右辺のみ差し替え)、Np = %ld",
             (int)Bs.size(), (long)Np);

        VecR I = VecR::Zero(Np);
        int ip = 0;
        for(const VecC &B : Bs){
            ++ip;
            const MatC c0m = SourceAmplitudesFor(atoms, B);
            VecC c0(Na*nL_);
            for(Eigen::Index j = 0; j < Na; ++j)
                c0.segment(j*nL_, nL_) = c0m.col(j);
            const VecC c = useLu ? VecC(lu.solve(c0)) : c0;
            // FarField相当 (参照波は成分ごとのReferenceWaveFor)
            VecC phi = ReferenceWaveFor(Yk, B);
            for(Eigen::Index j = 0; j < Na; ++j){
                VecC coef = ffac_.cwiseProduct(t_).cwiseProduct(c.segment(j*nL_, nL_));
                VecC ang = Yk.transpose()*coef;
                for(Eigen::Index p = 0; p < Np; ++p){
                    const double kdot = k_*(khat(0,p)*atoms(j,0)
                                          + khat(1,p)*atoms(j,1)
                                          + khat(2,p)*atoms(j,2));
                    phi(p) += std::exp(Cplx(0.0, -kdot))*ang(p);
                }
            }
            const VecR Ip = phi.cwiseAbs2();
            LogD("multi", "  成分%d: |B| = %.4f、I mean = %.5f、max = %.5f",
                 ip, B.norm(), Ip.mean(), Ip.maxCoeff());
            I += Ip;
        }
        return I;
    }

    /*!
     * \brief 平均場rho_barのもとでの全格子サイト感度phi_g'(khat)。
     *
     * d_{gL} = G_{L,00}(a_g)
     *        + sum_{j in occ} rho_bar_j [G(a_g - a_j) t c_j]_L   (多重散乱伝搬)
     * phi_g'(khat) = e^{-i k khat.a_g} sum_L (-i)^{l+1} t_l d_{gL} Y_L(khat)
     *
     * \param pts     格子サイト (Ns,3) [Bohr]
     * \param khat    方向 (3,Np)
     * \param Yk      Yテーブル (nL,Np)
     * \param occIdx  平均場で占有されたサイトのpts行番号
     * \param occRho  その占有率
     * \param occC    SolveMS(pts(occIdx), occRho) の解
     * \param chunk   構造定数評価のチャンクサイズ (メモリ制御)
     * \return Phi (Ns, Np) 複素感度
     */
    MatC Sensitivities(const Mat3R &pts, const MatR &khat, const MatC &Yk,
                       const std::vector<int> &occIdx, const VecR &occRho,
                       const VecC &occC, Eigen::Index chunk = 128,
                       const VecC *Bsrc = nullptr) const
    {
        const Eigen::Index Ns = pts.rows();
        const Eigen::Index Np = khat.cols();
        const auto tSens0 = std::chrono::steady_clock::now();
        LogD("sens", "感度計算: 格子サイト %ld、方向 %ld、平均場占有サイト %d、"
                     "チャンク %ld", (long)Ns, (long)Np, (int)occIdx.size(),
             (long)chunk);
        // [M2] Bsrc指定時は明示的な源で入射振幅を評価する
        MatC d = Bsrc ? SourceAmplitudesFor(pts, *Bsrc)
                      : SourceAmplitudes(pts);       // (nL, Ns)

        for(std::size_t jj = 0; jj < occIdx.size(); ++jj){
            const Eigen::Index js = occIdx[jj];
            const VecC v = t_.cwiseProduct(occC.segment((Eigen::Index)jj*nL_, nL_));
            // チャンクごとに構造定数を評価して加算
            for(Eigen::Index g0 = 0; g0 < Ns; g0 += chunk){
                const Eigen::Index gn = std::min(chunk, Ns - g0);
                std::vector<Eigen::Index> rows;
                rows.reserve(gn);
                Mat3R Rs(gn, 3);
                Eigen::Index cnt = 0;
                for(Eigen::Index g = g0; g < g0 + gn; ++g){
                    const Eigen::RowVector3d Rv = pts.row(g) - pts.row(js);
                    if(Rv.norm() < 1e-9) continue;
                    Rs.row(cnt) = Rv;
                    rows.push_back(g);
                    ++cnt;
                }
                if(cnt == 0) continue;
                const MatC Gall = StructureConstants(Rs.topRows(cnt));
                for(Eigen::Index n = 0; n < cnt; ++n){
                    // 列nの格納順はi1*nL+i2 (i1=L行, i2=L' 列) なので明示ループで評価する
                    VecC add = VecC::Zero(nL_);
                    for(int a = 0; a < nL_; ++a){
                        Cplx s(0.0, 0.0);
                        for(int b = 0; b < nL_; ++b)
                            s += Gall((Eigen::Index)a*nL_ + b, n) * v(b);
                        add(a) = s;
                    }
                    d.col(rows[(std::size_t)n]) += occRho(jj) * add;
                }
            }
        }

        // 遠方場位相と角度和
        MatC Phi(Ns, Np);
        const VecC ft = ffac_.cwiseProduct(t_);
        MatC coef = d;                                // (nL, Ns)
        for(Eigen::Index g = 0; g < Ns; ++g)
            coef.col(g) = coef.col(g).cwiseProduct(ft);
        Phi = (Yk.transpose() * coef).transpose();    // (Ns, Np)
        for(Eigen::Index g = 0; g < Ns; ++g){
            for(Eigen::Index p = 0; p < Np; ++p){
                const double kdot = k_*(khat(0,p)*pts(g,0)
                                      + khat(1,p)*pts(g,1)
                                      + khat(2,p)*pts(g,2));
                Phi(g, p) *= std::exp(Cplx(0.0, -kdot));
            }
        }
        if(IsLogging())
            LogD("sens", "感度計算 完了: %.1f ms、|phi'| 平均 %.4e、最大 %.4e",
                 ElapsedMs(tSens0), Phi.cwiseAbs().mean(), Phi.cwiseAbs().maxCoeff());
        return Phi;
    }
};

#endif // TH_MULTIPLE_SCATTERING_H
