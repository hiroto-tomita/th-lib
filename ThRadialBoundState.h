#ifndef TH_RADIAL_BOUND_STATE_H
#define TH_RADIAL_BOUND_STATE_H

/*!
 * \file ThRadialBoundState.h
 * \brief 球対称ポテンシャル中の動径束縛状態を対数座標で解く。
 *
 * Unit system: ATOMIC UNITS (a.u.)
 *   Length : Bohr,  Energy : Hartree,  hbar = m_e = e = 1
 *
 * =========================================================
 *  定式
 * =========================================================
 * 動径Schrodinger方程式を u = r R について書くと
 *
 *     u'' = [ l(l+1)/r^2 + 2V(r) - 2 eps ] u          (' は d/dr)
 *
 * である。x = ln(r/Bohr) と y(x) = u(r)/sqrt(r) を取ると1階微分の項が消えて
 *
 *     d^2 y / dx^2 = [ (l+1/2)^2 + 2 r^2 { V(r) - eps } ] y
 *
 * になる。l(l+1) + 1/4 = (l+1/2)^2 による。遠心項が定数に畳まれるので、原点
 * 近傍でも係数が有界である。1階微分が無いので Numerov 法がそのまま使える。
 *
 * ThPhaseShift.h が散乱状態に使う L_l = R_l / r^l とは別の変換である。散乱は
 * 外向き積分だけなので L でよいが、束縛状態は内向き積分と接続が要る。y は
 * 内向きにも外向きにも同じ形で積分できる。
 *
 * 以下 g(x) = (l+1/2)^2 + 2 r^2 (V - eps) と書く。g < 0 が古典的に許される領域
 * である。
 *
 * =========================================================
 *  固有値の求め方 (2段構え)
 * =========================================================
 * 第1段 : Eigen による行列解法。3点差分
 *
 *     ( -y_{i+1} + 2 y_i - y_{i-1} ) / h^2 + c_i y_i = 2 r_i^2 eps y_i
 *     c_i = (l+1/2)^2 + 2 r_i^2 V_i
 *
 * は一般化固有値問題 A y = eps B y であり、B = diag(2 r_i^2) は対角かつ正定
 * である。したがって B^{-1/2} A B^{-1/2} は三重対角性を保ち、Eigen の
 * SelfAdjointEigenSolver::computeFromTridiagonal に対角と副対角を直接渡せる。
 * EigenvaluesOnly なら O(N^2) で全準位が昇順に得られる。第 (n-l-1) 番目が
 * 主量子数 n の準位である。
 *
 * これにより、節数による二分挟み込みと初期値の当て推量が不要になる。束縛状態
 * の探索で最も壊れやすいのはこの部分である。
 *
 * 第2段 : Numerov による研磨。3点差分は O(h^2) しかないので、第1段の値を種に
 * して外向きと内向きに Numerov 積分し、古典転回点で接続して、微分の食い違い
 * から Newton 補正を掛ける。Numerov は O(h^4) なので精度は第2段が決める。
 *
 * 補正量は Rayleigh 商の1次摂動から次で与えられる。y を接続点 x_m で連続かつ
 * 微分が不連続な試行関数とすると、-y'' + c y = eps (2r^2) y + Delta delta(x-x_m)
 * であり、Delta = y'_out(x_m) - y'_in(x_m) である。両辺に y を掛けて積分すると
 *
 *     d(eps) = y_m { y'_out(x_m) - y'_in(x_m) } / Integral[ 2 r^2 y^2 dx ]
 *
 * を得る。
 *
 * =========================================================
 *  内向き積分の打ち切り
 * =========================================================
 * 束縛状態は外側で e^{-lambda r} に減衰する。lambda = sqrt(-2 eps) は内殻で
 * 大きく、Au の 1s では 76 /Bohr 程度になる。格子の外端から素直に内向き積分
 * すると e^{lambda (r_max - r_turn)} まで増幅され、long double でも桁が尽きうる。
 *
 * そこで、転回点から外へ向かって WKB の減衰量 Integral[ sqrt(g) dx ] を積算し、
 * kDecayCut を超えた点より外は y = 0 と置いて、そこから内向き積分を始める。
 * e^{-kDecayCut} は倍精度の相対精度より十分小さいので、打ち切りによる誤差は
 * 丸めに埋もれる。
 */

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace ThRadialBoundState
{

//! 内向き積分を始める点を決める WKB 減衰量の上限。e^{-200} は long double の
//! 相対精度 1.08e-19 より十分小さい。
constexpr long double kDecayCut = 200.0L;

//! 1つの束縛準位。
struct Level
{
    int  n = 0;                     //!< 主量子数
    int  l = 0;                     //!< 方位量子数
    long double eps_hartree = 0.0L; //!< 固有値 [Hartree]
    std::vector<long double> u;     //!< u = r R。Integral[u^2 dr] = 1 に正規化
    int  nodes = -1;                //!< u の節の数。n-l-1 に一致するべき値
    int  iterations = 0;            //!< 第2段の反復回数
    long double eps_seed = 0.0L;    //!< 第1段 (3点差分) が与えた種
    bool converged = false;
};

// ---------------------------------------------------------------------
//  引数検査
// ---------------------------------------------------------------------
inline void _validate(const char *who,
                      const std::vector<long double> &ln_r_bohr,
                      const std::vector<long double> &V_hartree,
                      int l)
{
    const std::string tag = std::string("ThRadialBoundState::") + who + ": ";
    const std::size_t n = ln_r_bohr.size();
    if(n < 5){
        throw std::invalid_argument(tag + "need at least 5 grid points");
    }
    if(V_hartree.size() != n){
        throw std::invalid_argument(tag + "ln_r_bohr and V_hartree have different sizes");
    }
    if(l < 0){
        throw std::invalid_argument(tag + "l must be non-negative");
    }
    for(std::size_t i = 0; i < n; ++i){
        if(!std::isfinite(ln_r_bohr[i]) || !std::isfinite(V_hartree[i])){
            throw std::invalid_argument(tag + "non-finite value in the input");
        }
    }
    for(std::size_t i = 1; i < n; ++i){
        if(!(ln_r_bohr[i] > ln_r_bohr[i-1])){
            throw std::invalid_argument(tag + "ln_r_bohr is not strictly increasing");
        }
    }
    //  等間隔であることを要求する。Numerov も 3点差分も等間隔を前提とする。
    const long double h = ln_r_bohr[1] - ln_r_bohr[0];
    for(std::size_t i = 1; i < n; ++i){
        const long double hi = ln_r_bohr[i] - ln_r_bohr[i-1];
        if(std::fabs(hi - h) > 1.0e-12L * h){
            throw std::invalid_argument(tag + "ln_r_bohr is not a uniform grid");
        }
    }
}

// ---------------------------------------------------------------------
//  第1段: 3点差分の一般化固有値問題を Eigen で解き、種を得る
// ---------------------------------------------------------------------
/*!
 * \brief 与えられた l について、3点差分で得られる束縛準位を昇順に返す。
 *
 * 内点 i = 1 .. N-2 に Dirichlet 境界 y_0 = y_{N-1} = 0 を課す。内端では
 * y ~ r^{l+1/2} が微小、外端では束縛状態が減衰しているので妥当である。
 * 得られる値は O(h^2) の精度しか持たない。第2段の種としてのみ使う。
 *
 * B = diag(2 r_i^2) は対角なので、対称化 B^{-1/2} A B^{-1/2} は三重対角性を
 * 保つ。対角と副対角を組んで computeFromTridiagonal へ渡す。
 */
inline std::vector<long double> SeedEigenvalues(
    const std::vector<long double> &ln_r_bohr,
    const std::vector<long double> &V_hartree,
    int l)
{
    _validate("SeedEigenvalues", ln_r_bohr, V_hartree, l);

    typedef Eigen::Matrix<long double, Eigen::Dynamic, Eigen::Dynamic> MatL;
    typedef Eigen::Matrix<long double, Eigen::Dynamic, 1>              VecL;

    const int N = static_cast<int>(ln_r_bohr.size());
    const int M = N - 2;                       // 内点の数
    const long double h  = ln_r_bohr[1] - ln_r_bohr[0];
    const long double ih2 = 1.0L / (h * h);
    const long double lh = static_cast<long double>(l) + 0.5L;

    VecL diag(M), sub(M > 0 ? M - 1 : 0);
    for(int k = 0; k < M; ++k){
        const int i = k + 1;                   // 格子上の添字
        const long double r  = std::exp(ln_r_bohr[static_cast<std::size_t>(i)]);
        const long double b  = 2.0L * r * r;   // B_ii
        const long double c  = lh * lh + b * V_hartree[static_cast<std::size_t>(i)];
        diag[k] = (2.0L * ih2 + c) / b;
        if(k + 1 < M){
            const long double r1 = std::exp(ln_r_bohr[static_cast<std::size_t>(i + 1)]);
            //  A_{i,i+1} / sqrt(B_ii B_{i+1,i+1}) = (-1/h^2) / (2 r_i r_{i+1})
            sub[k] = -ih2 / (2.0L * r * r1);
        }
    }

    Eigen::SelfAdjointEigenSolver<MatL> es;
    es.computeFromTridiagonal(diag, sub, Eigen::EigenvaluesOnly);
    if(es.info() != Eigen::Success){
        throw std::runtime_error("ThRadialBoundState::SeedEigenvalues: "
                                 "computeFromTridiagonal failed");
    }
    const VecL &w = es.eigenvalues();

    std::vector<long double> out(static_cast<std::size_t>(M));
    for(int k = 0; k < M; ++k) out[static_cast<std::size_t>(k)] = w[k];
    return out;                                // 昇順
}

// ---------------------------------------------------------------------
//  第2段: Numerov 積分
// ---------------------------------------------------------------------
//! g(x) = (l+1/2)^2 + 2 r^2 (V - eps) を格子上に組む。
inline void _fill_g(const std::vector<long double> &ln_r_bohr,
                    const std::vector<long double> &V_hartree,
                    int l, long double eps,
                    std::vector<long double> &g)
{
    const std::size_t N = ln_r_bohr.size();
    const long double lh = static_cast<long double>(l) + 0.5L;
    g.resize(N);
    for(std::size_t i = 0; i < N; ++i){
        const long double r = std::exp(ln_r_bohr[i]);
        g[i] = lh * lh + 2.0L * r * r * (V_hartree[i] - eps);
    }
}

/*!
 * \brief 古典転回点。g < 0 を満たす最大の添字を返す。無ければ -1。
 */
inline int _turning_point(const std::vector<long double> &g)
{
    for(int i = static_cast<int>(g.size()) - 1; i >= 0; --i){
        if(g[static_cast<std::size_t>(i)] < 0.0L) return i;
    }
    return -1;
}

/*!
 * \brief 転回点 m から外へ WKB の減衰量を積算し、kDecayCut を超える点を返す。
 *
 * そこから外側は y = 0 と置いてよい。台形則で Integral[ sqrt(g) dx ] を積む。
 */
inline int _decay_cut_index(const std::vector<long double> &g, int m, long double h)
{
    const int N = static_cast<int>(g.size());
    long double s = 0.0L;
    for(int i = m + 1; i < N; ++i){
        const long double a = g[static_cast<std::size_t>(i-1)];
        const long double b = g[static_cast<std::size_t>(i)];
        const long double sa = (a > 0.0L) ? std::sqrt(a) : 0.0L;
        const long double sb = (b > 0.0L) ? std::sqrt(b) : 0.0L;
        s += 0.5L * h * (sa + sb);
        if(s > kDecayCut) return i;
    }
    return N - 1;
}

/*!
 * \brief 等間隔格子上の合成Simpson積分。区間数が奇数のときは末尾の1区間だけ
 *        台形則で足す。
 */
inline long double _integrate(const std::vector<long double> &f, long double h)
{
    const std::size_t n = f.size();
    if(n < 2) return 0.0L;
    std::size_t last = n - 1;                    // 使う最後の添字
    if((last % 2) != 0) --last;                  // Simpson は偶数区間を要求する
    long double s = 0.0L;
    if(last >= 2){
        s = f[0] + f[last];
        for(std::size_t i = 1; i < last; ++i){
            s += ((i % 2) ? 4.0L : 2.0L) * f[i];
        }
        s *= h / 3.0L;
    }
    if(last != n - 1){                           // 余った1区間
        s += 0.5L * h * (f[n-2] + f[n-1]);
    }
    return s;
}

//! Numerov を外向きに回す。y[0], y[1] は呼び出し側が与える。to まで埋める。
inline void _numerov_out(const std::vector<long double> &g, long double h,
                         int to, std::vector<long double> &y)
{
    const long double c = h * h / 12.0L;
    for(int i = 1; i < to; ++i){
        const std::size_t im = static_cast<std::size_t>(i-1);
        const std::size_t i0 = static_cast<std::size_t>(i);
        const std::size_t ip = static_cast<std::size_t>(i+1);
        const long double den = 1.0L - c * g[ip];
        y[ip] = ( 2.0L * (1.0L + 5.0L * c * g[i0]) * y[i0]
                - (1.0L - c * g[im]) * y[im] ) / den;
    }
}

//! Numerov を内向きに回す。y[from], y[from-1] は呼び出し側が与える。to まで埋める。
inline void _numerov_in(const std::vector<long double> &g, long double h,
                        int from, int to, std::vector<long double> &y)
{
    const long double c = h * h / 12.0L;
    for(int i = from - 1; i > to; --i){
        const std::size_t im = static_cast<std::size_t>(i-1);
        const std::size_t i0 = static_cast<std::size_t>(i);
        const std::size_t ip = static_cast<std::size_t>(i+1);
        const long double den = 1.0L - c * g[im];
        y[im] = ( 2.0L * (1.0L + 5.0L * c * g[i0]) * y[i0]
                - (1.0L - c * g[ip]) * y[ip] ) / den;
    }
}

//! y の符号反転の回数を数える。厳密な 0 は跨がない。
inline int _count_nodes(const std::vector<long double> &y, int lo, int hi)
{
    int nodes = 0;
    long double prev = 0.0L;
    for(int i = lo; i <= hi; ++i){
        const long double v = y[static_cast<std::size_t>(i)];
        if(v == 0.0L) continue;
        if(prev != 0.0L && ((v > 0.0L) != (prev > 0.0L))) ++nodes;
        prev = v;
    }
    return nodes;
}

// ---------------------------------------------------------------------
//  第2段の本体
// ---------------------------------------------------------------------
/*!
 * \brief 種 eps_seed から Numerov で固有値を研磨し、規格化した u を返す。
 *
 * 反復1回の中身は次である。
 *   1. g を組み、古典転回点 m と内向き積分の開始点 ic を決める。
 *   2. 外向きに 0 から m+1 まで、内向きに ic から m-1 まで積分する。
 *   3. 内向き解を y_in(m) = y_out(m) となるよう定数倍する。
 *   4. d(eps) = y_m { y'_out - y'_in } / Integral[2 r^2 y^2 dx] を足す。
 *
 * 補正量は |eps| の半分で頭打ちにする。種が O(h^2) の精度を持つので、通常は
 * 数回で収束する。
 */
inline Level _polish(const std::vector<long double> &ln_r_bohr,
                     const std::vector<long double> &V_hartree,
                     int l, long double eps_seed,
                     long double eps_tol, int max_iter)
{
    const int N = static_cast<int>(ln_r_bohr.size());
    const long double h = ln_r_bohr[1] - ln_r_bohr[0];

    Level lv;
    lv.l = l;
    lv.eps_seed = eps_seed;
    lv.eps_hartree = eps_seed;

    std::vector<long double> g, y_out(static_cast<std::size_t>(N)),
                                y_in(static_cast<std::size_t>(N)),
                                y(static_cast<std::size_t>(N)),
                                w(static_cast<std::size_t>(N));
    int m = -1, ic = N - 1;

    for(int it = 1; it <= max_iter; ++it){
        lv.iterations = it;
        if(!(lv.eps_hartree < 0.0L)) return lv;          // 束縛していない

        _fill_g(ln_r_bohr, V_hartree, l, lv.eps_hartree, g);
        m = _turning_point(g);
        if(m < 2 || m > N - 3) return lv;                // 接続点が取れない
        ic = _decay_cut_index(g, m, h);
        if(ic < m + 2) ic = std::min(N - 1, m + 2);

        std::fill(y_out.begin(), y_out.end(), 0.0L);
        std::fill(y_in.begin(),  y_in.end(),  0.0L);

        //  内端の主要な振る舞いは y ~ r^{l+1/2} である。全体の定数倍は自由なので
        //  y_0 = 1 と置く。これで r_0^{l+1/2} のアンダーフローを避けられる。
        y_out[0] = 1.0L;
        y_out[1] = std::exp((static_cast<long double>(l) + 0.5L) * h);
        _numerov_out(g, h, m + 1, y_out);

        y_in[static_cast<std::size_t>(ic)]     = 0.0L;
        y_in[static_cast<std::size_t>(ic - 1)] = 1.0L;
        _numerov_in(g, h, ic, m - 1, y_in);

        const long double ym_out = y_out[static_cast<std::size_t>(m)];
        const long double ym_in  = y_in [static_cast<std::size_t>(m)];
        if(!(std::fabs(ym_in) > 0.0L) || !std::isfinite(ym_in) || !std::isfinite(ym_out)){
            return lv;
        }
        const long double s = ym_out / ym_in;
        for(int i = m - 1; i <= ic; ++i){
            y_in[static_cast<std::size_t>(i)] *= s;
        }

        for(int i = 0; i <= m; ++i)      y[static_cast<std::size_t>(i)] = y_out[static_cast<std::size_t>(i)];
        for(int i = m + 1; i < N; ++i)   y[static_cast<std::size_t>(i)] = (i <= ic) ? y_in[static_cast<std::size_t>(i)] : 0.0L;

        for(int i = 0; i < N; ++i){
            const long double r = std::exp(ln_r_bohr[static_cast<std::size_t>(i)]);
            const long double v = y[static_cast<std::size_t>(i)];
            w[static_cast<std::size_t>(i)] = 2.0L * r * r * v * v;
        }
        const long double denom = _integrate(w, h);
        if(!(denom > 0.0L) || !std::isfinite(denom)) return lv;

        const long double dy_out = (y_out[static_cast<std::size_t>(m+1)]
                                  - y_out[static_cast<std::size_t>(m-1)]) / (2.0L * h);
        const long double dy_in  = (y_in [static_cast<std::size_t>(m+1)]
                                  - y_in [static_cast<std::size_t>(m-1)]) / (2.0L * h);
        long double d_eps = ym_out * (dy_out - dy_in) / denom;
        if(!std::isfinite(d_eps)) return lv;

        const long double cap = 0.5L * std::fabs(lv.eps_hartree);
        if(d_eps >  cap) d_eps =  cap;
        if(d_eps < -cap) d_eps = -cap;

        lv.eps_hartree += d_eps;

        if(std::fabs(d_eps) <= eps_tol * std::max(1.0L, std::fabs(lv.eps_hartree))){
            lv.converged = true;
            break;
        }
    }

    if(!lv.converged) return lv;

    //  収束した eps で組み直し、u = sqrt(r) y を規格化する。
    //  節は必ず古典転回点の内側にある。転回点の外では解は単調に減衰するので、
    //  そこで符号が反転していれば丸め由来である。数える範囲を [0, m] に限る。
    lv.nodes = _count_nodes(y, 0, m);
    lv.u.assign(static_cast<std::size_t>(N), 0.0L);
    for(int i = 0; i < N; ++i){
        const long double r = std::exp(ln_r_bohr[static_cast<std::size_t>(i)]);
        lv.u[static_cast<std::size_t>(i)] = std::sqrt(r) * y[static_cast<std::size_t>(i)];
    }
    for(int i = 0; i < N; ++i){
        const long double r = std::exp(ln_r_bohr[static_cast<std::size_t>(i)]);
        //  Integral[u^2 dr] = Integral[u^2 r dx]
        w[static_cast<std::size_t>(i)] = lv.u[static_cast<std::size_t>(i)]
                                       * lv.u[static_cast<std::size_t>(i)] * r;
    }
    const long double nrm = _integrate(w, h);
    if(!(nrm > 0.0L) || !std::isfinite(nrm)){
        lv.converged = false;
        return lv;
    }
    const long double f = 1.0L / std::sqrt(nrm);
    for(int i = 0; i < N; ++i) lv.u[static_cast<std::size_t>(i)] *= f;
    //  節の数以外に符号の自由度が残る。u が内端で正になるよう揃える。
    if(lv.u[1] < 0.0L){
        for(int i = 0; i < N; ++i) lv.u[static_cast<std::size_t>(i)] = -lv.u[static_cast<std::size_t>(i)];
    }
    return lv;
}

// ---------------------------------------------------------------------
//  公開関数
// ---------------------------------------------------------------------
/*!
 * \brief 外から与えた種から束縛準位を研磨する。第1段を省く入口である。
 *
 * seeds[k] は n = l+1+k の種であり、負でなければ束縛していないものとして扱う。
 * SCF の2回目以降は前の反復の固有値がそのまま良い種になるので、O(N^2) の行列
 * 解法を毎回呼ばずに済む。行列解法が要るのは最初の1回だけである。
 *
 * 研磨に失敗した準位は converged = false で返る。呼び出し側は SeedEigenvalues
 * を呼び直して立て直すこと。
 */
inline std::vector<Level> PolishAll(const std::vector<long double> &ln_r_bohr,
                                    const std::vector<long double> &V_hartree,
                                    int l,
                                    const std::vector<long double> &seeds,
                                    long double eps_tol = 1.0e-13L,
                                    int max_iter = 200)
{
    _validate("PolishAll", ln_r_bohr, V_hartree, l);
    std::vector<Level> out;
    out.reserve(seeds.size());
    for(std::size_t k = 0; k < seeds.size(); ++k){
        const int n = l + 1 + static_cast<int>(k);
        Level lv;
        if(!(seeds[k] < 0.0L)){
            lv.n = n; lv.l = l; lv.converged = false;   // 束縛していない種
            out.push_back(lv);
            continue;
        }
        lv = _polish(ln_r_bohr, V_hartree, l, seeds[k], eps_tol, max_iter);
        lv.n = n;
        if(lv.converged && lv.nodes != n - l - 1){
            //  節の数が主量子数と整合しない。準位の取り違えである。
            lv.converged = false;
        }
        out.push_back(lv);
    }
    return out;
}

/*!
 * \brief 与えられた l について n = l+1 から n_max までの束縛準位をまとめて解く。
 *
 * Eigen の行列解法で種を作り、PolishAll へ渡す。
 *
 * \param ln_r_bohr 等間隔の対数格子 x = ln(r/Bohr)
 * \param V_hartree 同じ格子上のポテンシャル [Hartree]
 * \param l         方位量子数
 * \param n_max     主量子数の上限
 * \return          n の昇順。束縛しなかった準位は converged = false で返る
 */
inline std::vector<Level> SolveAll(const std::vector<long double> &ln_r_bohr,
                                   const std::vector<long double> &V_hartree,
                                   int l, int n_max,
                                   long double eps_tol = 1.0e-13L,
                                   int max_iter = 200)
{
    if(n_max <= l){
        throw std::invalid_argument("ThRadialBoundState::SolveAll: n_max must exceed l");
    }
    const std::vector<long double> all = SeedEigenvalues(ln_r_bohr, V_hartree, l);
    const std::size_t want = static_cast<std::size_t>(n_max - l);
    std::vector<long double> seeds(want, 0.0L);
    for(std::size_t k = 0; k < want && k < all.size(); ++k) seeds[k] = all[k];
    return PolishAll(ln_r_bohr, V_hartree, l, seeds, eps_tol, max_iter);
}


/*!
 * \brief 単一の (n, l) を解く。SolveAll の薄い包みである。
 */
inline Level Solve(const std::vector<long double> &ln_r_bohr,
                   const std::vector<long double> &V_hartree,
                   int n, int l,
                   long double eps_tol = 1.0e-13L,
                   int max_iter = 200)
{
    if(n <= l){
        throw std::invalid_argument("ThRadialBoundState::Solve: n must exceed l");
    }
    const std::vector<Level> v = SolveAll(ln_r_bohr, V_hartree, l, n, eps_tol, max_iter);
    return v.back();
}

} // namespace ThRadialBoundState

#endif // TH_RADIAL_BOUND_STATE_H
