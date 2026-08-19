/*!
 * \file ThPhaseShift.h
 * \brief 連続状態電子の散乱位相シフト delta_l をRK4法で計算する (原子単位系)。
 *
 * TMSP62 の TmCalculateScattering に相当する責務を持つ。
 *
 * =========================================================
 *  単位系
 * =========================================================
 * 原子単位 (a.u.)。長さ = Bohr、エネルギー = Hartree、hbar = m_e = e = 1。
 *
 *     E = k^2 / 2,   k = sqrt(2E)   [Bohr^-1]
 *
 * =========================================================
 *  数値型
 * =========================================================
 * 本ヘッダの演算はすべてlong doubleで行う。積分点 r、刻み h、波数 k、
 * 状態ベクトル (u, u') のいずれにもdoubleを経由させない。
 * MinGW x86_64 のlong doubleはx87拡張倍精度 (仮数64ビット、
 * eps = 1.084e-19) であり、double (仮数53ビット、eps = 2.220e-16) より
 * 3.4桁細かい。ThAtomicPotentialの a_bohr_、r_bohr_、V_hartree_、GetV_hartree は
 * [ORIG]  * 3.4桁細かい。ThAtomicPotentialの a_bohr、r_bohr、V_hartree、GetV は
 * すでにlong doubleなので、r と h だけをdoubleにすると鎖の途中に
 * 1箇所だけ粗い関節が入ることになる。
 *
 * ただし到達可能な精度の実効上限を決めているのは型ではなく、
 * ThAtomicPotential::GetVの区分線形補間 (r 等間隔、既定2000点) である。
 * S行列 exp(2 i delta_l) の誤差でおよそ1e-7の下限が残る。
 * long double化はこの下限を下げない。下げるのは補間方式の改良である。
 * 型を揃える目的は精度そのものではなく、丸めの発生位置を決定的にして、
 * 下記の評価点が a を跨ぐか否かが型の混在で左右されないようにすることにある。
 *
 * =========================================================
 *  解く方程式
 * =========================================================
 * u_l(r) = r R_l(r) に対する動径Schrodinger方程式を積分する。
 *
 *     u_l''(r) = [ l(l+1)/r^2 + U(r) - k^2 ] u_l(r),   U(r) = 2V(r)
 *
 * U = 2V となるのは原子単位に限った簡約形である。一般には U = (2m/hbar^2) V。
 * 状態ベクトルを y = (u_l, u_l')^T として dy/dr = A_l(r) y を RK4 で進める。
 *
 *     A_l(r) = [[0, 1], [l(l+1)/r^2 + 2V(r) - k^2, 0]]
 *
 * 原点近傍では u_l ~ r^{l+1} なので、初期条件は r0 において
 *
 *     u_l(r0) = r0^{l+1},   u_l'(r0) = (l+1) r0^l
 *
 * とする。全体のスケールは対数微分に効かないので任意でよい。
 * 級数の次数を上げて初期値の精度を上げる方法は Frobenius-method.md にある。
 * r0 = 0 から始めることはできない。l >= 1 では状態ベクトルがゼロベクトルに
 * なり線形斉次方程式の不動点となるうえ、遠心項 l(l+1)/r^2 が発散する。
 *
 * =========================================================
 *  積分区間の右端
 * =========================================================
 * 積分区間は [r0, a] であり、最終ステップの k4 段の評価点は厳密に a とする。
 * 刻みを h = (a - r0)/n_step として評価点を r0 + i h で作ると、丸めにより
 * 最終ステップの右端が a を 1 ulp 超えることがある。ThAtomicPotential::GetV_hartree は
 * r > a_bohr_ で 0 を返すため、超えた瞬間に 2V(a) が k4 の重み h/6 のまま
 * 丸ごと脱落し、gamma_l が (h/6)|U(a)| だけずれる。切断クーロンなら
 * (h/6)(2Z/a) である。既定の n_step = 4000 でも発現し、S行列で 1e-3 級の
 * 誤差になる。そこで最終ステップの右端だけを a に固定する。
 * RK4 は一段法なので刻みが一様である必要はなく、最終刻みが他と 1e-18 相対で
 * 異なっても打ち切り誤差の次数は変わらない。
 *
 * =========================================================
 *  マフィンティン半径での整合
 * =========================================================
 * r > a では V = 0 であり、正則解は自由解の重ね合わせになる。
 *
 *     R_l(r) = cos(delta_l) j_l(kr) - sin(delta_l) y_l(kr)
 *
 * R_l の対数微分を gamma_l と書くと、u_l = r R_l から
 *
 *     gamma_l = R_l'(a)/R_l(a) = u_l'(a)/u_l(a) - 1/a
 *
 * である。これを自由解へ整合させて
 *
 *     tan(delta_l) = [ gamma_l j_l(ka) - k j_l'(ka) ]
 *                  / [ gamma_l y_l(ka) - k y_l'(ka) ]
 *
 * を得る。右辺に k が陽に現れるのは連鎖律 d/dr j_l(kr) = k j_l'(kr) の分であり、
 * th_bessel.h の _deriv 系が返すのが引数微分であることと対応する。
 *
 * gamma_l は球外解の delta_l を含まない量である。球内解の数値積分だけで決まり、
 * これを自由解へ当てはめる1本の代数条件が delta_l を閉形式で与える。
 * 反復は不要である。
 *
 * =========================================================
 *  Hankel形
 * =========================================================
 * 同じ整合条件を外向き・内向き球面波の比として書くと
 *
 *     exp(2 i delta_l) = -[ gamma_l h_l^(2)(ka) - k h_l^(2)'(ka) ]
 *                       / [ gamma_l h_l^(1)(ka) - k h_l^(1)'(ka) ]
 *
 * になる。N = gamma_l j_l - k j_l'、D = gamma_l y_l - k y_l' と置けば
 * 分子は N - iD、分母は N + iD であり、tan(delta_l) = N/D と同値である。
 *
 * 両者の使い分け。exp(2 i delta_l) は delta_l -> delta_l + pi で不変なので
 * 分枝の選び方に依存しない。実数形は mod pi の不定性を持つため、自由極限
 * V -> 0 で delta_l -> 0 となる連続な分枝 (主値) を選ぶ必要がある。
 * ここで atan2 ではなく atan(N/D) を使うのはそのためである。
 * atan2 は D < 0 のとき主値から pi ずれた分枝を返す。
 *
 * 主値表現には限界がある。Levinsonの定理により delta_l(k -> 0) は束縛状態の
 * 個数の pi 倍に近づくので、強い引力では |delta_l| が pi/2 を超える。
 * atan の値域は (-pi/2, pi/2) なので、この場合の戻り値は真の delta_l から
 * pi の整数倍だけずれる。k を連続に振って追跡する用途や、部分波和で位相の
 * 絶対値が要る用途ではComputeExp2iDeltaAtLを使うこと。
 *
 * =========================================================
 *  状態の持ち方
 * =========================================================
 * 本クラスは delta_l を保持しない。位相シフトは戻り値として返すだけであり、
 * 溜めたい場合は呼び出し側が持つ。
 *
 * 保持するのは計算過程 (RK4の各ステップにおける r、u_l、u_l') のみである。
 * 位相シフトそのものには不要だが、動径関数を描く経路が同じ積分を二重に
 * 実装せずに済むようにするためである。
 * 記録するか否かは save_profile で指定する。false のときは追記が走らないので
 * 実行時費用は無視できる。ただし std::vector::clear() は容量を返さないため、
 * 一度 true で呼んだインスタンスは、その後 false で呼んでもインスタンスの
 * 寿命が尽きるまで確保済みメモリを保持する。解放したい場合は破棄すること。
 *
 * 状態を持つため、1つのインスタンスを複数スレッドから同時に使ってはならない。
 * スレッドごとにインスタンスを作ること。
 *
 * =========================================================
 *  依存
 * =========================================================
 * th_bessel.h と ThAtomicPotential.h と std のみ。Qt にも Eigen にも依存しない。
 * 状態は2成分なので、行列ライブラリを持ち込まず素の構造体で扱う。
 */

#ifndef TH_PHASE_SHIFT_H
#define TH_PHASE_SHIFT_H

#include "ThAtomicPotential.h"
#include "th_bessel.h"

#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <vector>

class ThPhaseShift
{
public:
    //! 状態ベクトル y = (u, u')^T
    struct State
    {
        long double u;    //!< u_l(r) = r R_l(r)
        long double du;   //!< du_l/dr
    };

    /*!
     * \brief RK4の各ステップにおける (r, u_l, u_l') の記録。
     *
     * 要素数は n_step+1 で、先頭が r0 の初期条件、末尾が a における値である。
     * 動径関数の可視化に用いる。R_l(r) = u_l(r)/r で戻せる。
     */
    struct Profile
    {
        std::vector<long double> r;    //!< 積分点 [Bohr]
        std::vector<long double> u;    //!< u_l(r)
        std::vector<long double> du;   //!< u_l'(r)
        void clear() { r.clear(); u.clear(); du.clear(); }
        std::size_t size() const { return r.size(); }
    };

    // =========================================================
    // 位相シフト
    // =========================================================

    /*!
     * \brief 単一の l について位相シフト delta_l を実数形で求める。
     *
     * 球内解を r0 から a まで RK4 で積分して a における対数微分
     * gamma_l = u_l'(a)/u_l(a) - 1/a を求め、自由解へ整合させる。
     *
     *     tan(delta_l) = [gamma_l j_l(ka) - k j_l'(ka)]
     *                  / [gamma_l y_l(ka) - k y_l'(ka)]
     *                  = N / D
     *
     * 戻り値は atan の主値であり [-pi/2, pi/2] に入る。分枝の議論と
     * Levinson の定理による限界はファイル冒頭を参照。
     * D = 0 は共鳴 delta_l = +-pi/2 にあたるので、|D| < 1e-300 のときは
     * N の符号に応じて +-pi/2 を返す。閾値の根拠は _matching_nd を参照。
     *
     * save_profile が真なら計算過程を内部に保持する。GetProfile() で取り出す。
     * 呼び出しのたびに保持内容は破棄される。例外を送出した場合も破棄済みである。
     *
     * 引数の検証は LogDerivative が行う。違反時は std::invalid_argument を
     * 送出し、球Bessel関数の評価には到達しない。
     *
     * \param pot          原子ポテンシャル (原子単位、マフィンティン)。
     *                     a_bohr > 0 かつ a_bohr > r0 を満たすこと
     * \param l            軌道量子数 (l >= 0)
     * \param k            光電子の波数 [Bohr^-1] (k > 0)。E = k^2/2
     * \param r0           積分開始点 [Bohr] (0 < r0 < a_bohr)
     * \param n_step       RK4 ステップ数 (n_step >= 1)
     * \param save_profile 真なら各ステップの (r, u_l, u_l') を保持する
     * \return delta_l [rad]。主値 [-pi/2, pi/2]
     */
    long double ComputePhaseShiftAtL(
        const ThAtomicPotential &pot,
        int l,
        long double k,
        long double r0 = 1.0e-4L,
        int n_step = 4000,
        bool save_profile = false)
    {
        const long double gamma = LogDerivative(pot, l, k, r0, n_step, save_profile);

        long double N, D;
        _matching_nd(gamma, k, pot.a_bohr_, l, N, D);
        // [ORIG]        _matching_nd(gamma, k, pot.a_bohr, l, N, D);
        if(std::fabs(D) < 1.0e-300L){          //共鳴。delta_l = +-pi/2
            const long double half_pi = std::acos(-1.0L) * 0.5L;
            return (N >= 0.0L) ? half_pi : -half_pi;
        }
        return std::atan(N / D);
    }

    /*!
     * \brief 単一の l について exp(2 i delta_l) を Hankel 形で求める。
     *
     * gamma_l までは ComputePhaseShiftAtL と同一の経路を通る。整合条件を
     * 外向き・内向き球面波の比として書くと、同じ N と D を用いて
     *
     *     exp(2 i delta_l) = -[gamma_l h^(2) - k h^(2)'] / [gamma_l h^(1) - k h^(1)']
     *                      = -(N - iD) / (N + iD)
     *
     * となる。delta_l -> delta_l + pi で不変なので分枝の選択を要しない。
     * |delta_l| が pi/2 を超えうる場合はこちらを使う。
     *
     * N = D = 0 は自由解と球内解が独立に消える場合で、物理的な入力では
     * 起きない。起きた場合は std::invalid_argument を送出する。
     *
     * save_profile と引数検証の扱いは ComputePhaseShiftAtL と同じである。
     *
     * \param pot          原子ポテンシャル (原子単位、マフィンティン)。
     *                     a_bohr > 0 かつ a_bohr > r0 を満たすこと
     * \param l            軌道量子数 (l >= 0)
     * \param k            光電子の波数 [Bohr^-1] (k > 0)。E = k^2/2
     * \param r0           積分開始点 [Bohr] (0 < r0 < a_bohr)
     * \param n_step       RK4 ステップ数 (n_step >= 1)
     * \param save_profile 真なら各ステップの (r, u_l, u_l') を保持する
     * \return exp(2 i delta_l)。絶対値は1である
     */
    std::complex<long double> ComputeExp2iDeltaAtL(
        const ThAtomicPotential &pot,
        int l,
        long double k,
        long double r0 = 1.0e-4L,
        int n_step = 4000,
        bool save_profile = false)
    {
        const long double gamma = LogDerivative(pot, l, k, r0, n_step, save_profile);
        long double N, D;
        _matching_nd(gamma, k, pot.a_bohr_, l, N, D);
        // [ORIG]        _matching_nd(gamma, k, pot.a_bohr, l, N, D);
        if(N == 0.0L && D == 0.0L){
            throw std::invalid_argument("ThPhaseShift::ComputeExp2iDeltaAtL: N = D = 0");
        }
        const std::complex<long double> num(N, -D);
        const std::complex<long double> den(N,  D);
        return -num / den;
    }

    // =========================================================
    // 対数微分 gamma_l
    // =========================================================

    /*!
     * \brief 球内解をRK4で積分し、 a における R_l の対数微分 gamma_l を返す。
     *
     *     gamma_l = u_l'(a)/u_l(a) - 1/a
     *
     * 積分区間は [r0, a] で、最終ステップの右端は厳密に a に固定する。
     * 理由はファイル冒頭の「積分区間の右端」を参照。
     *
     * u_l(a) が節点に一致すると gamma_l は発散する。|u_l(a)| < 1e-300 のとき
     * 1e+30 を返して打ち切る。1e-300 はlong doubleの最小正規化数 3.36e-4932 に
     * 対して十分大きく、u'/u のオーバーフローを起こしうる領域を切り出す値である。
     * 1e+30 は ka = O(1) から O(10) における j_l、y_l、k j_l'、k y_l' の
     * 大きさ O(1) に対して30桁支配的であり、tan(delta_l) = N/D の gamma_l 項が
     * 他項をlong doubleの精度内で完全に覆う。したがって
     * tan(delta_l) は j_l(ka)/y_l(ka) に漸近し、delta_l は有限の値へ収束する。
     * これは剛体球散乱の極限にあたる。
     *
     * profile_ は引数検証より前に破棄する。例外を送出した場合も、直前の
     * 呼び出しの内容が GetProfile() から読めることはない。
     *
     * \param pot          原子ポテンシャル (原子単位、マフィンティン)。
     *                     a_bohr > 0 かつ a_bohr > r0 を満たすこと
     * \param l            軌道量子数 (l >= 0)
     * \param k            波数 [Bohr^-1] (k > 0)
     * \param r0           積分開始点 [Bohr] (0 < r0 < a_bohr)
     * \param n_step       RK4ステップ数 (n_step >= 1)
     * \param save_profile 真なら各ステップの (r, u, u') を保持する
     * \return gamma_l [Bohr^-1]
     */
    long double LogDerivative(
        const ThAtomicPotential &pot,
        int l,
        long double k,
        long double r0 = 1.0e-4L,
        int n_step=4000,
        bool save_profile = false)
    {
        profile_.clear();

        if(l < 0) {throw std::invalid_argument("ThPhaseShift::LogDerivative: l < 0");}
        if(k <= 0.0L) {throw std::invalid_argument("ThPhaseShift::LogDerivative: k <= 0");}
        if(r0 <= 0.0L) {throw std::invalid_argument("ThPhaseShift::LogDerivative: r0 <= 0");}
        if(n_step < 1) {throw std::invalid_argument("ThPhaseShift::LogDerivative: n_step < 1");}
        const long double a = pot.a_bohr_;
        // [ORIG]        const long double a = pot.a_bohr;
        if(a <= 0.0L) {throw std::invalid_argument("ThPhaseShift::LogDerivative: a_bohr <= 0");}
        if(a <= r0) {throw std::invalid_argument("ThPhaseShift::LogDerivative: a_bohr <= r0");}

        const long double h = (a - r0) / static_cast<long double>(n_step);

        //初期条件: u ~ r^{l+1}, u' ~ (l+1) r^l
        State y;
        y.u  = std::pow(r0, static_cast<long double>(l + 1));
        y.du = static_cast<long double>(l + 1) * std::pow(r0, static_cast<long double>(l));

        if(save_profile){
            const std::size_t n = static_cast<std::size_t>(n_step) + 1;
            profile_.r .reserve(n);
            profile_.u .reserve(n);
            profile_.du.reserve(n);
        }

        long double r = r0;
        for(int i = 0; i < n_step; ++i){
            if(save_profile){
                profile_.r .push_back(r);
                profile_.u .push_back(y.u);
                profile_.du.push_back(y.du);
            }
            //評価点は累積和ではなく r0 + i h で作り直す。最終ステップの
            //右端だけは a に固定する (ファイル冒頭「積分区間の右端」)。
            const long double r_next = (i+1 < n_step) ? (r0+static_cast<long double>(i+1)*h) : a;
            y = _rk4_step(r, r_next, l, k, pot, y);
            r = r_next;
        }
        //ループを抜けた時点で r は厳密に a である
        if(save_profile){
            profile_.r .push_back(r);
            profile_.u .push_back(y.u);
            profile_.du.push_back(y.du);
        }

        if(std::fabs(y.u) < 1.0e-300L) return 1.0e+30L;   //節点近傍の保護
        return y.du / y.u - 1.0L / a;
    }

    /*!
     * \brief 直前の計算で保持した計算過程を返す。save_profile が偽なら空である。
     *
     * 返す参照は本インスタンスのメンバを指す。次に ComputePhaseShiftAtL、
     * ComputeExp2iDeltaAtL、LogDerivative のいずれかを呼ぶと内容は破棄される。
     * 呼び出しをまたいで保持したい場合は複製すること。
     */
    const Profile &GetProfile() const { return profile_; }

    //! 保持している計算過程を捨てる。容量は解放されない。
    void ClearProfile() { profile_.clear(); }

private:
    Profile profile_;   //!< 直前の計算過程。save_profile が真のときだけ埋まる

    // =========================================================
    // 整合条件の分子と分母
    // =========================================================

    /*!
     * \brief 整合条件の分子 N と分母 D を作る。
     *
     *     N = gamma j_l(ka) - k j_l'(ka)
     *     D = gamma y_l(ka) - k y_l'(ka)
     *
     * 球外解 R_l = cos(delta) j_l(kr) - sin(delta) y_l(kr) の対数微分を
     * gamma に等しいと置いて分母を払うと cos(delta) N = sin(delta) D となり、
     * tan(delta_l) = N/D を得る。Hankel 形は -(N - iD)/(N + iD) である。
     * 実数形と Hankel 形が同じ N と D から作れるため、共通部分として括り出す。
     *
     * N と D は球内解と自由解の Wronskian にあたる。N = 0 は球内解が j_l に
     * そのまま接続する場合で delta_l = 0、D = 0 は y_l に接続する場合で
     * delta_l = +-pi/2 (共鳴) である。
     *
     * l >= 0、k > 0、a > 0 は呼び出し元の LogDerivative が検証済みである。
     * 本関数は private であり、検証を経ない経路から呼ばれることはない。
     *
     * \param gamma R_l の対数微分 gamma_l [Bohr^-1]
     * \param k     波数 [Bohr^-1] (k > 0)
     * \param a     マフィンティン半径 [Bohr] (a > 0)
     * \param l     軌道量子数 (l >= 0)
     * \param N     [out] 整合条件の分子
     * \param D     [out] 整合条件の分母
     */
    static void _matching_nd(
        long double gamma, long double k, long double a, int l,
        long double &N, long double &D)
    {
        const long double ka = k * a;
        std::vector<long double> jt, yt, jpt, ypt;
        ThBessel::sf_sph_bessel       (l, ka, jt);
        ThBessel::sf_sph_neumann      (l, ka, yt);
        ThBessel::sf_sph_bessel_deriv (l, ka, jpt);
        ThBessel::sf_sph_neumann_deriv(l, ka, ypt);
        const std::size_t li = static_cast<std::size_t>(l);
        N = gamma * jt[li] - k * jpt[li];
        D = gamma * yt[li] - k * ypt[li];
    }

    // =========================================================
    // RK4
    // =========================================================

    /*!
     * \brief dy/dr = A_l(r) y の右辺を評価する。
     *
     *     d(u )/dr = u'
     *     d(u')/dr = [ l(l+1)/r^2 + 2V(r) - k^2 ] u
     *
     * 第2式の括弧が A_l(r) の (2,1) 成分にあたる。U = 2V は原子単位での簡約形。
     * ポテンシャルの評価は pot.GetV_hartree(r) の1回だけで、r > a_bohr_ では 0 が返る。
     * [ORIG]      * ポテンシャルの評価は pot.GetV(r) の1回だけで、r > a_bohr では 0 が返る。
     *
     * \param r   評価点 [Bohr] (r > 0)
     * \param l   軌道量子数
     * \param k   波数 [Bohr^-1]
     * \param pot 原子ポテンシャル
     * \param y   その点での状態ベクトル (u, u')
     * \return dy/dr
     */
    static State _deriv(
        long double r, int l, long double k,
        const ThAtomicPotential &pot, const State &y)
    {
        const long double Vr   = pot.GetV_hartree(r); // [Hartree]
        // [ORIG]        const long double Vr   = pot.GetV(r); // [Hartree]
        const long double cent = static_cast<long double>(l)
                                 * static_cast<long double>(l + 1) / (r*r);
        const long double c    = cent + 2.0L * Vr - k * k;
        State d;
        d.u  = 0.0L * y.u + 1.0L * y.du;
        d.du = c    * y.u + 0.0L * y.du;
        return d;
    }

    /*!
     * \brief 古典的 4次 Runge-Kutta の1ステップ。
     *
     *     y_{n+1} = y_n + (h/6)(k1 + 2 k2 + 2 k3 + k4),   h = r_next - r
     *
     * 評価点は r、r + h/2、r + h/2、r_next である。刻みは左端と右端の差として
     * 内部で作るため、ステップごとに異なってよい。
     *
     * k4 段に r + h ではなく r_next をそのまま渡すのは、h = r_next - r が
     * 丸められる場合に r + h が r_next を 1 ulp 超えうるためである
     * (r0 と h の大きさが離れていると Sterbenz の補題が使えない)。
     * 右端を引数で受け取れば、最終ステップの評価点が a を超えないことが
     * 丸めの議論なしに保証される。ファイル冒頭「積分区間の右端」を参照。
     *
     * \param r      ステップの左端 [Bohr] (r > 0)
     * \param r_next ステップの右端 [Bohr] (r_next > r)
     * \param l      軌道量子数
     * \param k      波数 [Bohr^-1]
     * \param pot    原子ポテンシャル
     * \param y      左端での状態ベクトル
     * \return 右端 r_next での状態ベクトル
     */
    static State _rk4_step(
        long double r, long double r_next, int l, long double k,
        const ThAtomicPotential &pot, const State &y)
    {
        const long double h = r_next - r;
        const State k1 = _deriv(r,             l, k, pot, y);
        const State k2 = _deriv(r + 0.5L * h,  l, k, pot, _axpy(y, 0.5L * h, k1));
        const State k3 = _deriv(r + 0.5L * h,  l, k, pot, _axpy(y, 0.5L * h, k2));
        const State k4 = _deriv(r_next,        l, k, pot, _axpy(y, h,        k3));

        State s;
        s.u  = ((k1.u  + 2.0L * k2.u ) + 2.0L * k3.u ) + k4.u;
        s.du = ((k1.du + 2.0L * k2.du) + 2.0L * k3.du) + k4.du;
        return _axpy(y, h / 6.0L, s);
    }

    /*!
     * \brief 状態ベクトルの線形結合 y + s d を作る。
     *
     * \param y 基点
     * \param s 係数
     * \param d 方向
     * \return y + s d
     */
    static State _axpy(const State &y, long double s, const State &d)
    {
        State o;
        o.u  = y.u  + s * d.u;
        o.du = y.du + s * d.du;
        return o;
    }
};

#endif // TH_PHASE_SHIFT_H
