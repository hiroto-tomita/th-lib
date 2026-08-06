/*!
 * \file ThPhaseShift.h
 * \brief 連続状態電子の散乱位相シフト delta_l を RK4 法で計算する (原子単位系)。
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
 *  解く方程式
 * =========================================================
 * u_l(r) = r R_l(r) に対する動径 Schrodinger 方程式を積分する。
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
 *  Hankel 形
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
     * \brief RK4 の各ステップにおける (r, u_l, u_l') の記録。
     *
     * 要素数は Nstep+1 で、先頭が r0 の初期条件、末尾が a における値である。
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
    // 対数微分 gamma_l
    // =========================================================

    /*!
     * \brief 球内解を RK4 で積分し、a における R_l の対数微分 gamma_l を返す。
     *
     * gamma_l = u_l'(a)/u_l(a) - 1/a
     *
     * u_l(a) が節点に一致すると gamma_l は発散する。|u_l(a)| < 1e-300 のとき
     * 1e+30 を返して打ち切る。この保護に掛かった場合、tan(delta_l) は
     * j_l(ka)/y_l(ka) に漸近し、delta_l は有限の値へ収束する。
     *
     * \param pot    原子ポテンシャル (原子単位、マフィンティン)
     * \param k      波数 [Bohr^-1]
     * \param l      軌道量子数
     * \param r0     積分開始点 [Bohr]
     * \param Nstep  RK4 ステップ数
     * \param prof   [out] 非 nullptr なら各ステップの (r, u, u') を記録する
     * \return gamma_l [Bohr^-1]
     */
    static long double LogDerivative(const ThAtomicPotential &pot,
                                     double k, int l, double r0, int Nstep,
                                     Profile *prof = nullptr)
    {
        if(l < 0)
            throw std::invalid_argument("ThPhaseShift::LogDerivative: l < 0");
        if(Nstep < 1)
            throw std::invalid_argument("ThPhaseShift::LogDerivative: Nstep < 1");

        const long double a   = pot.a_bohr;
        const long double r0L = static_cast<long double>(r0);
        if(a <= r0L)
            throw std::invalid_argument("ThPhaseShift::LogDerivative: a_bohr <= r0");

        const long double h = (a - r0L) / static_cast<long double>(Nstep);

        //初期条件: u ~ r^{l+1}, u' ~ (l+1) r^l
        State y;
        y.u  = std::pow(r0L, static_cast<long double>(l + 1));
        y.du = static_cast<long double>(l + 1) * std::pow(r0L, static_cast<long double>(l));

        if(prof){
            prof->clear();
            prof->r .reserve(static_cast<std::size_t>(Nstep) + 1);
            prof->u .reserve(static_cast<std::size_t>(Nstep) + 1);
            prof->du.reserve(static_cast<std::size_t>(Nstep) + 1);
        }

        long double r = r0L;
        for(int i = 0; i < Nstep; ++i){
            if(prof){ prof->r.push_back(r); prof->u.push_back(y.u); prof->du.push_back(y.du); }
            y = _rk4_step(static_cast<double>(r), static_cast<double>(h), l, k, pot, y);
            r += h;
        }
        //r は数値的に a に到達する
        if(prof){ prof->r.push_back(r); prof->u.push_back(y.u); prof->du.push_back(y.du); }

        if(std::fabs(y.u) < 1.0e-300L) return 1.0e+30L;   //節点近傍の保護
        return y.du / y.u - 1.0L / a;
    }

    // =========================================================
    // 整合条件
    // =========================================================

    /*!
     * \brief gamma_l から delta_l を実数形で求める。
     *
     * tan(delta_l) = [gamma_l j_l(ka) - k j_l'(ka)] / [gamma_l y_l(ka) - k y_l'(ka)]
     *
     * 主値 delta_l in (-pi/2, pi/2] を返す。分枝の議論はファイル冒頭を参照。
     *
     * \param gamma  対数微分 [Bohr^-1]
     * \param k      波数 [Bohr^-1]
     * \param a      マフィンティン半径 [Bohr]
     * \param l      軌道量子数
     * \return delta_l [rad]
     */
    static long double PhaseShiftFromLogDeriv(long double gamma, long double k,
                                              long double a, int l)
    {
        long double N, D;
        _matching_nd(gamma, k, a, l, N, D);
        if(std::fabs(D) < 1.0e-300L){
            const long double half_pi = std::acos(-1.0L) * 0.5L;
            return (N >= 0.0L) ? half_pi : -half_pi;
        }
        return std::atan(N / D);
    }

    /*!
     * \brief gamma_l から exp(2 i delta_l) を Hankel 形で求める。
     *
     * exp(2 i delta_l) = -[gamma_l h^(2) - k h^(2)'] / [gamma_l h^(1) - k h^(1)']
     *                  = -(N - iD) / (N + iD)
     *
     * delta_l -> delta_l + pi で不変なので分枝の選択を要しない。
     * N と D がともに 0 になるのは自由解と球内解が独立に消える場合で、
     * 物理的な入力では起きない。起きた場合は invalid_argument を投げる。
     */
    static std::complex<long double> Exp2iDeltaFromLogDeriv(long double gamma, long double k,
                                                            long double a, int l)
    {
        long double N, D;
        _matching_nd(gamma, k, a, l, N, D);
        const std::complex<long double> num(N, -D);
        const std::complex<long double> den(N,  D);
        if(std::abs(den) == 0.0L)
            throw std::invalid_argument("ThPhaseShift::Exp2iDeltaFromLogDeriv: N = D = 0");
        return -num / den;
    }

    // =========================================================
    // まとめて計算する経路
    // =========================================================

    /*!
     * \brief 単一の l について delta_l を求める。
     *
     * \param prof [out] 非 nullptr なら球内解のプロファイルを記録する
     * \return delta_l [rad]
     */
    static long double ComputeL(const ThAtomicPotential &pot,
                                double k, int l, double r0 = 1.0e-4, int Nstep = 4000,
                                Profile *prof = nullptr)
    {
        const long double gamma = LogDerivative(pot, k, l, r0, Nstep, prof);
        return PhaseShiftFromLogDeriv(gamma, static_cast<long double>(k), pot.a_bohr, l);
    }

    /*!
     * \brief 単一の l について exp(2 i delta_l) を求める。
     */
    static std::complex<long double> Exp2iDeltaL(const ThAtomicPotential &pot,
                                                 double k, int l,
                                                 double r0 = 1.0e-4, int Nstep = 4000,
                                                 Profile *prof = nullptr)
    {
        const long double gamma = LogDerivative(pot, k, l, r0, Nstep, prof);
        return Exp2iDeltaFromLogDeriv(gamma, static_cast<long double>(k), pot.a_bohr, l);
    }

    /*!
     * \brief l = 0 .. lmax の delta_l をまとめて求める。
     *
     * out は lmax+1 要素に resize され out[l] = delta_l [rad] が入る。
     *
     * 各 l について球Bessel系の表を作り直している。l ごとに表を作らず
     * lmax の表を1本だけ作って使い回す方が計算量は O(lmax) に落ちるが、
     * 下降漸化式 (Miller法) の規格化定数は配列全体で1つなので、表の lmax を
     * 変えると個々の要素の値が変わる。とくに j_l(ka) が零点に近い部分波では
     * 変化が大きい。詳細は th_bessel.h の _sph_bessel_downward_all を参照。
     * 値を動かさずに済ませるため、ここでは l ごとに lmax = l の表を作る。
     *
     * \param Ek_hartree 運動エネルギー [Hartree]
     */
    static void Compute(const ThAtomicPotential &pot,
                        double Ek_hartree, int lmax,
                        std::vector<long double> &out,
                        double r0 = 1.0e-4, int Nstep = 4000)
    {
        if(Ek_hartree <= 0.0)
            throw std::invalid_argument("ThPhaseShift::Compute: Ek <= 0");
        if(lmax < 0)
            throw std::invalid_argument("ThPhaseShift::Compute: lmax < 0");

        const long double k = std::sqrt(2.0L * static_cast<long double>(Ek_hartree));
        out.assign(static_cast<std::size_t>(lmax) + 1, 0.0L);
        for(int l = 0; l <= lmax; ++l)
            out[static_cast<std::size_t>(l)] =
                ComputeL(pot, static_cast<double>(k), l, r0, Nstep);
    }

private:
    // =========================================================
    // 整合条件の分子と分母
    // =========================================================

    //! N = gamma j_l(ka) - k j_l'(ka)、D = gamma y_l(ka) - k y_l'(ka)
    static void _matching_nd(long double gamma, long double k, long double a, int l,
                             long double &N, long double &D)
    {
        if(l < 0)
            throw std::invalid_argument("ThPhaseShift::_matching_nd: l < 0");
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
     * \brief dy/dr = A_l(r) y の右辺。
     *
     * 引数 r と k を double で受けるのは、TMSP62 由来の既存実装
     * (ThElectronScattering) と同じ丸めを保つためである。刻み h と積分点 r は
     * long double で作った値を double へ落としてから渡している。
     * この桁落としを除く変更は値を動かすため、別スライスで扱う。
     */
    static State _deriv(double r, int l, double k,
                        const ThAtomicPotential &pot, const State &y)
    {
        const long double rL   = static_cast<long double>(r);
        const long double kk   = static_cast<long double>(k);
        const long double Vr   = pot.GetV(rL);                       // [Hartree]
        const long double cent = static_cast<long double>(l)
                               * static_cast<long double>(l + 1) / (rL * rL);
        const long double c    = cent + 2.0L * Vr - kk * kk;
        State d;
        d.u  = 0.0L * y.u + 1.0L * y.du;
        d.du = c    * y.u + 0.0L * y.du;
        return d;
    }

    //! y_{n+1} = y_n + (h/6)(k1 + 2 k2 + 2 k3 + k4)
    static State _rk4_step(double r, double h, int l, double k,
                           const ThAtomicPotential &pot, const State &y)
    {
        const long double hL = static_cast<long double>(h);
        const State k1 = _deriv(r,             l, k, pot, y);
        const State k2 = _deriv(r + 0.5 * h,   l, k, pot, _axpy(y, 0.5L * hL, k1));
        const State k3 = _deriv(r + 0.5 * h,   l, k, pot, _axpy(y, 0.5L * hL, k2));
        const State k4 = _deriv(r + h,         l, k, pot, _axpy(y, hL,        k3));

        State s;
        s.u  = ((k1.u  + 2.0L * k2.u ) + 2.0L * k3.u ) + k4.u;
        s.du = ((k1.du + 2.0L * k2.du) + 2.0L * k3.du) + k4.du;
        return _axpy(y, hL / 6.0L, s);
    }

    //! y + s * d
    static State _axpy(const State &y, long double s, const State &d)
    {
        State o;
        o.u  = y.u  + s * d.u;
        o.du = y.du + s * d.du;
        return o;
    }
};

#endif // TH_PHASE_SHIFT_H
