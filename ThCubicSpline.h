#ifndef TH_CUBIC_SPLINE_H
#define TH_CUBIC_SPLINE_H

/*!
 * \file ThCubicSpline.h
 * \brief 数表から3次スプライン補間関数を作る。自然境界条件と固定境界条件。
 *
 * =========================================================
 *  単位系
 * =========================================================
 * 単位に依存しない。x と y の単位は呼び出し側が決める。
 * ThAtomicPotential から使う場合、x = ln{r}、y = r V(r) を想定する。
 *
 * =========================================================
 *  何を解いているか
 * =========================================================
 * 節点 x_0 < x_1 < ... < x_{n-1} と値 y_i が与えられたとき、各区間で3次
 * 多項式となり、節点で値・1階微分・2階微分が連続な関数 S(x) を作る。
 *
 * 未知数を節点の2階微分 m_i = S''(x_i) に取ると、区間 [x_j, x_{j+1}] の
 * 3次多項式は次の形に一意に書ける。h_j = x_{j+1} - x_j として
 *
 *     S = A y_j + B y_{j+1}
 *         + (h_j^2 / 6) [ (A^3 - A) m_j + (B^3 - B) m_{j+1} ]
 *     A = (x_{j+1} - x) / h_j,   B = 1 - A
 *
 * この形は、節点を通ることと、S'' が区間内で1次関数となって両端で m_j、m_{j+1} に
 * 一致することを構成上満たす。隣り合う区間は同じ m を共有するので
 * 残るのは1階微分の連続だけであり、内点 i = 1 ... n-2 で課すと
 * S'' の連続も自動である。 m_i に関する三重対角系になる。
 *
 *     (h_{i-1}/6) m_{i-1} + ((h_{i-1}+h_i)/3) m_i + (h_i/6) m_{i+1}
 *         = (y_{i+1} - y_i)/h_i - (y_i - y_{i-1})/h_{i-1}
 *
 * 未知数を 4(n-1) 個の多項式係数ではなく n 個の2階微分に取り替えたことで、
 * 解くべき系が O(n) で片付く形に落ちる。
 *
 * =========================================================
 *  端点条件
 * =========================================================
 * 内点の式は n-2 本しかないので2本足りない。両端の節点は片側にしか区間を
 * 持たず連続条件を課せないためである。不足を埋めるのが端点条件であり、
 * 求められているのは値ではなく微分の情報である。両端の値は数表が既に
 * 与えている。
 *
 * [ORIG]  *   Build         自然境界条件。m_0 = m_{n-1} = 0。
 * [ORIG]  *   BuildClamped  固定境界条件。S'(x_0) と S'(x_{n-1}) を与える。
 * [ORIG] 継続行は字下げのみ変更した。上記2件の見出し行に n の下限を書き足し、
 * [ORIG] Build を BuildNatural へ改名し、BuildNotAKnot と BuildPeriodic を加えた。
 *
 *   BuildNatural   自然境界条件。m_0 = m_{n-1} = 0。n >= 2。
 *                  曲げエネルギー ∫(S'')^2 dx を最小にする補間であり、両端が
 *                  自由な弾性梁に対応する。追加情報が要らないので既定に使う。
 *                  真の f'' が端で0でなければ、その近傍の精度が O(h^2) に落ちる。
 *                  厳密に再現できるのは1次以下の多項式に限られる。
 *
 *   BuildClamped   固定境界条件。S'(x_0) と S'(x_{n-1}) を与える。n >= 2。
 *                  (h_0/3) m_0 + (h_0/6) m_1 = (y_1-y_0)/h_0 - S'(x_0)
 *                  (h_{n-2}/6) m_{n-2} + (h_{n-2}/3) m_{n-1}
 *                      = S'(x_{n-1}) - (y_{n-1}-y_{n-2})/h_{n-2}
 *                  端の微分が分かっている場合はこれが最良である。与えた値が
 *                  厳密なら3次多項式を厳密に再現する。
 *
 *   BuildNotAKnot  not-a-knot。x_1 と x_{n-2} で S''' も連続とする。n >= 4。
 *                  S''' は区間 j で (m_{j+1} - m_j)/h_j なので、条件は
 *                      h_1 m_0 - (h_0+h_1) m_1 + h_0 m_2 = 0
 *                      h_{n-2} m_{n-3} - (h_{n-3}+h_{n-2}) m_{n-2}
 *                          + h_{n-3} m_{n-1} = 0
 *                  になる。端の1階微分が未知でも端の精度が O(h^4) に保たれ、
 *                  3次多項式を厳密に再現する。x_1 と x_{n-2} は節点ではあるが
 *                  多項式の切れ目 (knot) ではなくなる、というのが名の由来。
 *                  n = 3 では2つの条件が同一になり系が特異になるため n >= 4。
 *
 *   BuildPeriodic  周期境界条件。S'(x_0) = S'(x_{n-1}) と m_0 = m_{n-1}。
 *                  n >= 4 かつ y_0 == y_{n-1} を要求する。後者は厳密一致で
 *                  判定する。数表が周期的でなければ周期スプラインは存在しない。
 *                  m_{n-1} を m_0 と同一視すると未知数が n-1 個になり、節点0を
 *                  左区間 h_{n-2}、右区間 h_0 の内点として扱う行が入って、
 *                  系は巡回三重対角になる。
 *
 * V = -Z/r + v (v は原点で有限) に対して P = rV を x = ln r で補間する場合、
 * dP/dx = rV + r^2 V'、d^2P/dx^2 = rV + 3r^2 V' + r^3 V'' である。内側の端は
 * r0 -> 0 で両者とも0に収束するので自然と固定の差は O(r0) にとどまる。外側の
 * 端では V'(a) ≃ 0 として双方が a V(a) に近づくため、自然境界条件が正しいのは
 * V(a) = 0 のときに限る。
 *
 * =========================================================
 *  解法
 * =========================================================
 * 三重対角系を Thomas 法 (前進消去と後退代入) で解く。O(n) である。
 * 自然・固定・周期では係数行列が狭義優対角であり、内点の行は対角が非対角の和の
 * ちょうど2倍、境界の行も優対角になる。したがって枢軸選択は不要で、前進消去の
 * 分母 b_i - a_i c'_{i-1} が0になることもない。
 *
 * not-a-knot では、端の2式を m_0 と m_{n-1} について解いて内点の行へ代入し、
 * 大きさ n-2 の三重対角系へ縮約してから解く。縮約後の行1は対角が
 * (h_0+h_1)(1/3 + h_0/(6 h_1))、非対角が |h_1^2-h_0^2|/(6 h_1) であり、
 * 差は (h_0+h_1)/6 以上なので優対角が保たれる。行 n-2 も同様である。
 * 逆に端の行を残したまま帯の外の成分を隣接行で消す向きを取ると、等間隔格子で
 * 枢軸が厳密に0になる。縮約の向きは内側でなければならない。
 *
 * 周期境界条件は巡回三重対角になる。角の2成分を Sherman-Morrison 公式で
 * 外し、三重対角の求解2回に帰着させる。u = (gamma, 0, ..., 0, alpha)、
 * v = (1, 0, ..., 0, beta/gamma) と置き、gamma = -b_0 を選ぶ。この選び方は
 * 修正後の b_0 を 2 b_0 に、b_{N-1} を b_{N-1} + alpha beta / b_0 にするので、
 * どちらも優対角性を強める側に働く。
 *
 * [ORIG]  * 係数行列は狭義優対角であり、内点の行は対角が非対角の和のちょうど2倍、
 * [ORIG]  * 境界の行も自然・固定のいずれでも優対角になる。したがって枢軸選択は不要で、
 * [ORIG]  * 前進消去の分母 b_i - a_i c'_{i-1} が0になることもない。
 *
 * 評価では A を1回の除算で作り B = 1 - A とする。A と B を独立に除算すると
 * A + B が1から 1 ulp ずれうるためである。
 *
 * =========================================================
 *  例外の規約
 * =========================================================
 * 定義域外と契約違反は std::invalid_argument を送出する。無言で外挿しない。
 * 検査するのは、節点数が下限未満 (自然と固定は2、not-a-knot と周期は4)、
 * in_x と in_y のサイズ不一致、in_x が狭義単調増加でないこと、周期境界条件で
 * y_0 != y_{n-1} であること、構築前の Eval の呼び出し、x が [x_0, x_{n-1}] の
 * 外にあること (NaN を含む) である。
 * 加えて、前進消去の分母が0になった場合も送出する。自然・固定・周期では
 * 優対角性により到達しない。
 *
 * in_y の値が有限であることは検査しない。Inf や NaN を渡した場合、それらは
 * 右辺を通って m_i 全体に伝播する。呼び出し側の責務とする。
 *
 * [ORIG]  * 検査するのは、節点数が2未満、in_x と in_y のサイズ不一致、in_x が狭義単調
 * [ORIG]  * 増加でないこと、構築前の Eval の呼び出し、x が [x_0, x_{n-1}] の外にあること
 * [ORIG]  * (NaN を含む) である。
 *
 * =========================================================
 *  状態とスレッド安全性
 * =========================================================
 * 数表と2階微分をインスタンスが保持する。呼び出し側が3本のベクタを同期させる
 * 責任を負わない。Build を終えたインスタンスは const であり、複数スレッドから
 * 同時に Eval してよい。Build 中の共有は不可である。
 *
 * =========================================================
 *  ここに無いもの
 * =========================================================
 * 等間隔格子に対する O(1) の区間索引と、1階微分 S'(x) の評価は持たない。
 * 前者は S2b、後者は S2c で追加する。現状の索引は毎回の二分探索である。
 */

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

/*!
 * \brief 数表 (x_i, y_i) から3次スプライン S(x) を構築して評価する。
 */
class ThCubicSpline
{
private:
    std::vector<long double> x_; //!< 節点
    std::vector<long double> y_; //!< 節点での値
    std::vector<long double> m_; //!< 節点での2階微分

public:
    ThCubicSpline() {}

    //! 端点条件の種別。
    enum EndCondition { kNatural, kClamped, kNotAKnot, kPeriodic };

    /*!
     * \brief 自然境界条件で構築する。S''(x_0) = S''(x_{n-1}) = 0。
     *
     * \param in_x 節点。狭義単調増加であること。2点以上
     * \param in_y 節点での値。in_x と同じ長さ
     */
    void BuildNatural(
        const std::vector<long double> &in_x, const std::vector<long double> &in_y)
    {
        _build("BuildNatural", kNatural, in_x, in_y, 0.0L, 0.0L);
    }

    /*!
     * \brief 固定境界条件で構築する。節点は2点以上。
     *
     * \param yp_front S'(x_0)
     * \param yp_back  S'(x_{n-1})
     */
    void BuildClamped(
        const std::vector<long double> &in_x,
        const std::vector<long double> &in_y,
        long double yp_front, long double yp_back)
    {
        _build("BuildClamped", kClamped, in_x, in_y, yp_front, yp_back);
    }

    /*!
     * \brief not-a-knot で構築する。x_1 と x_{n-2} で S''' も連続とする。
     *
     * 節点は4点以上。端の1階微分が未知でも端の精度が落ちない。
     */
    void BuildNotAKnot(
        const std::vector<long double> &in_x, const std::vector<long double> &in_y)
    {
        _build("BuildNotAKnot", kNotAKnot, in_x, in_y, 0.0L, 0.0L);
    }

    /*!
     * \brief 周期境界条件で構築する。S'(x_0) = S'(x_{n-1})、S''(x_0) = S''(x_{n-1})。
     *
     * 節点は4点以上で、y_0 == y_{n-1} を厳密に満たすこと。
     */
    void BuildPeriodic(
        const std::vector<long double> &in_x, const std::vector<long double> &in_y)
    {
        _build("BuildPeriodic", kPeriodic, in_x, in_y, 0.0L, 0.0L);
    }

    // [ORIG]     void Build(const std::vector<long double> &in_x, const std::vector<long double> &in_y)
    // [ORIG]     {
    // [ORIG]         _build("Build", in_x, in_y, false, 0.0L, 0.0L);
    // [ORIG]     }
    // [ORIG]     void BuildClamped(... ) { _build("BuildClamped", in_x, in_y, true, yp_front, yp_back); }
    // [ORIG] 旧 _build は bool clamped で2条件を切り替えていた。EndCondition へ置き換えた。

    /*!
     * \brief S(x) を返す。定義域外は std::invalid_argument。
     */
    long double Eval(long double x) const
    {
        if(!IsReady()){
            throw std::invalid_argument("ThCubicSpline::Eval: not built");
        }
        if(!(x >= x_.front() && x <= x_.back())){
            throw std::invalid_argument("ThCubicSpline::Eval: x is out of range");
        }
        const std::size_t j = _find_interval(x);
        const long double h = x_[j+1] - x_[j];
        const long double A = (x_[j+1] - x) / h;
        const long double B = 1.0L - A;
        return A*y_[j] + B*y_[j+1]
             + ((A*A*A - A)*m_[j] + (B*B*B - B)*m_[j+1]) * (h*h) / 6.0L;
    }

    //! x が定義域 [x_0, x_{n-1}] にあるか。構築前は false。
    bool IsInRange(long double x) const
    {
        if(!IsReady()) { return false; }
        return (x >= x_.front() && x <= x_.back());
    }

    //! 構築済みか。節点が2点以上あることをもって判定する。
    bool IsReady() const { return x_.size() >= 2; }

    //! 節点数。
    std::size_t Size() const { return x_.size(); }

    long double NodeX(std::size_t i) const {
        if(i >= x_.size()){
            throw std::invalid_argument(
                std::string("ThCubicSpline::NodeX: index out of range"));
        }
        return x_[i];
    }

    long double NodeY(std::size_t i) const {
        if(i >= y_.size()){
            throw std::invalid_argument(
                std::string("ThCubicSpline::NodeY: index out of range"));
        }
        return y_[i];
    }

    //! m_i = S''(x_i)。
    long double SecondDeriv(std::size_t i) const {
        if(i >= m_.size()){
            throw std::invalid_argument(
                std::string("ThCubicSpline::SecondDeriv: index out of range"));
        }
        return m_[i];
}

private:    
    //! x_[j] <= x <= x_[j+1] を満たす j を二分探索で返す。0 <= j <= n-2。
    std::size_t _find_interval(long double x) const
    {
        std::size_t lo = 0;
        std::size_t hi = x_.size() - 1;
        while(hi - lo > 1){
            const std::size_t mid = (lo + hi) / 2;
            if(x_[mid] <= x) lo = mid;
            else             hi = mid;
        }
        return lo;
    }

    /*!
     * \brief Thomas法。三重対角系 a_i m_{i-1} + b_i m_i + c_i m_{i+1} = d_i を解く。
     *
     * 分母が0になった場合は invalid_argument を送出する。自然・固定・周期では
     * 係数行列が狭義優対角なので到達しない。not-a-knot は消去後に優対角性を
     * 失いうるため、この検査が意味を持つ。
     */
    static void _thomas(
        const std::string &tag,
        const std::vector<long double> &a, const std::vector<long double> &b,
        const std::vector<long double> &c, const std::vector<long double> &d,
        std::vector<long double> &out)
    {
        const std::size_t n = b.size();
        std::vector<long double> cp(n, 0.0L), dp(n, 0.0L);
        if(b[0] == 0.0L){
            throw std::invalid_argument(tag + "singular system");
        }
        cp[0] = c[0] / b[0];
        dp[0] = d[0] / b[0];
        for(std::size_t i = 1; i < n; ++i){
            const long double den = b[i] - a[i]*cp[i-1];
            if(den == 0.0L){
                throw std::invalid_argument(tag + "singular system");
            }
            cp[i] = c[i] / den;
            dp[i] = (d[i] - a[i]*dp[i-1]) / den;
        }
        out.assign(n, 0.0L);
        out[n-1] = dp[n-1];
        for(std::size_t k = n - 1; k-- > 0; ){
            out[k] = dp[k] - cp[k]*out[k+1];
        }
    }

    /*!
     * \brief 周期境界条件の巡回三重対角系を Sherman-Morrison で解く。
     *
     * 未知数は m_0 ... m_{n-2} の n-1 個であり、m_{n-1} は m_0 と同一である。
     * 節点0を左区間 h_{n-2}、右区間 h_0 の内点として扱う行が角の成分を生む。
     */
    static void _solve_periodic(
        const std::string &tag,
        const std::vector<long double> &in_x, const std::vector<long double> &in_y,
        std::vector<long double> &m)
    {
        const std::size_t n = in_x.size();
        const std::size_t N = n - 1;
        std::vector<long double> a(N, 0.0L), b(N, 0.0L), c(N, 0.0L), d(N, 0.0L);
        for(std::size_t k = 1; k < N; ++k){
            const long double hm = in_x[k]   - in_x[k-1];
            const long double hp = in_x[k+1] - in_x[k];
            a[k] = hm / 6.0L;
            b[k] = (hm + hp) / 3.0L;
            c[k] = hp / 6.0L;
            d[k] = (in_y[k+1] - in_y[k]) / hp - (in_y[k] - in_y[k-1]) / hm;
        }
        const long double h_last  = in_x[n-1] - in_x[n-2];
        const long double h_first = in_x[1]   - in_x[0];
        b[0] = (h_last + h_first) / 3.0L;
        c[0] = h_first / 6.0L;
        d[0] = (in_y[1] - in_y[0]) / h_first
             - (in_y[n-1] - in_y[n-2]) / h_last;

        // 角の成分。行 N-1 の c は m_{n-1} = m_0 の係数なので列0へ移る。
        const long double alpha = h_last / 6.0L; // A[N-1][0]
        const long double beta  = h_last / 6.0L; // A[0][N-1]
        c[N-1] = 0.0L;

        const long double gamma = -b[0];
        std::vector<long double> bb = b;
        bb[0]   = b[0]   - gamma;
        bb[N-1] = b[N-1] - alpha*beta/gamma;
        std::vector<long double> u(N, 0.0L);
        u[0]   = gamma;
        u[N-1] = alpha;

        std::vector<long double> sy, sz;
        _thomas(tag, a, bb, c, d, sy);
        _thomas(tag, a, bb, c, u, sz);

        const long double vb  = beta / gamma;
        const long double den = 1.0L + sz[0] + vb*sz[N-1];
        if(den == 0.0L){
            throw std::invalid_argument(tag + "singular cyclic system");
        }
        const long double fac = (sy[0] + vb*sy[N-1]) / den;
        m.assign(n, 0.0L);
        for(std::size_t k = 0; k < N; ++k){
            m[k] = sy[k] - fac*sz[k];
        }
        m[n-1] = m[0];
    }

    void _build(
        const char *who, EndCondition cond,
        const std::vector<long double> &in_x,
        const std::vector<long double> &in_y,
        long double yp_front, long double yp_back)
    {
        const std::string tag = std::string("ThCubicSpline::") + who + ": ";
        const std::size_t n = in_x.size();
        const std::size_t nmin = (cond == kNatural || cond == kClamped) ? 2u : 4u;
        if(n < nmin){
            throw std::invalid_argument(tag + "too few nodes for this end condition");
        }
        if(in_y.size() != n){
            throw std::invalid_argument(tag + "in_x and in_y have different sizes");
        }
        for(std::size_t i = 1; i < n; ++i){
            if(!(in_x[i] > in_x[i-1])){
                throw std::invalid_argument(tag + "in_x is not strictly increasing");
            }
        }
        if(cond == kPeriodic && !(in_y[0] == in_y[n-1])){
            throw std::invalid_argument(tag + "in_y is not periodic (y_0 != y_{n-1})");
        }

        std::vector<long double> m;
        if(cond == kPeriodic){
            _solve_periodic(tag, in_x, in_y, m);
        }else{
            // 三重対角系 a_i m_{i-1} + b_i m_i + c_i m_{i+1} = d_i を組む。
            std::vector<long double> a(n, 0.0L), b(n, 0.0L), c(n, 0.0L), d(n, 0.0L);
            for(std::size_t i = 1; i + 1 < n; ++i){
                const long double hm = in_x[i]   - in_x[i-1];
                const long double hp = in_x[i+1] - in_x[i];
                a[i] = hm / 6.0L;
                b[i] = (hm + hp) / 3.0L;
                c[i] = hp / 6.0L;
                d[i] = (in_y[i+1] - in_y[i]) / hp - (in_y[i] - in_y[i-1]) / hm;
            }
            if(cond == kClamped){
                const long double h0 = in_x[1]   - in_x[0];
                const long double he = in_x[n-1] - in_x[n-2];
                b[0]   = h0 / 3.0L;
                c[0]   = h0 / 6.0L;
                d[0]   = (in_y[1] - in_y[0]) / h0 - yp_front;
                a[n-1] = he / 6.0L;
                b[n-1] = he / 3.0L;
                d[n-1] = yp_back - (in_y[n-1] - in_y[n-2]) / he;
            }else if(cond == kNotAKnot){
                /*
                 * 端の2式を m_0 と m_{n-1} について解き、内点の行へ代入して
                 * 大きさ n-2 の系へ縮約する。
                 *
                 *   m_0     = ((h_0+h_1) m_1 - h_0 m_2) / h_1
                 *   m_{n-1} = ((h_L+h_R) m_{n-2} - h_R m_{n-3}) / h_L
                 *
                 * 端の行を残したまま帯の外の成分を隣接行で消す向きだと、等間隔
                 * 格子で枢軸が厳密に0になる。縮約の向きを内側へ取ればこれを避け、
                 * 行1と行 n-2 の対角優位も保たれる。
                 */
                const long double h0 = in_x[1]   - in_x[0];
                const long double h1 = in_x[2]   - in_x[1];
                const long double hL = in_x[n-2] - in_x[n-3];
                const long double hR = in_x[n-1] - in_x[n-2];
                b[1] += a[1] * (h0 + h1) / h1;
                c[1] -= a[1] * h0 / h1;
                a[1]  = 0.0L;
                a[n-2] -= c[n-2] * hR / hL;
                b[n-2] += c[n-2] * (hL + hR) / hL;
                c[n-2]  = 0.0L;

                const std::size_t nr = n - 2;
                std::vector<long double> ra(nr), rb(nr), rc(nr), rd(nr), rm;
                for(std::size_t i = 0; i < nr; ++i){
                    ra[i] = a[i+1]; rb[i] = b[i+1];
                    rc[i] = c[i+1]; rd[i] = d[i+1];
                }
                _thomas(tag, ra, rb, rc, rd, rm);

                m.assign(n, 0.0L);
                for(std::size_t i = 0; i < nr; ++i) m[i+1] = rm[i];
                m[0]   = ((h0 + h1) * m[1]   - h0 * m[2])   / h1;
                m[n-1] = ((hL + hR) * m[n-2] - hR * m[n-3]) / hL;
                x_ = in_x;
                y_ = in_y;
                m_.swap(m);
                return;
            }else{
                b[0]   = 1.0L; // m_0 = 0
                b[n-1] = 1.0L; // m_{n-1} = 0
            }
            _thomas(tag, a, b, c, d, m);
        }

        x_ = in_x;
        y_ = in_y;
        m_.swap(m);
    }

    // [ORIG] 旧 _build は次であった。bool clamped で2条件を切り替え、Thomas法を
    // [ORIG] 関数内に直書きしていた。EndCondition による4分岐へ広げ、Thomas法を
    // [ORIG] _thomas へ、周期境界条件を _solve_periodic へ切り出した。
    // [ORIG]     void _build(const char *who, const std::vector<long double> &in_x,
    // [ORIG]                 const std::vector<long double> &in_y,
    // [ORIG]                 bool clamped, long double yp_front, long double yp_back)
    // [ORIG]     {
    // [ORIG]         const std::string tag = std::string("ThCubicSpline::") + who + ": ";
    // [ORIG]         const std::size_t n = in_x.size();
    // [ORIG]         if(n < 2){ throw std::invalid_argument(tag + "node count < 2"); }
    // [ORIG]         if(in_y.size() != n){ throw ... "in_x and in_y have different sizes"; }
    // [ORIG]         for(std::size_t i = 1; i < n; ++i){
    // [ORIG]             if(!(in_x[i] > in_x[i-1])){ throw ... "in_x is not strictly increasing"; }
    // [ORIG]         }
    // [ORIG]         (内点ループは現行と同一)
    // [ORIG]         if(clamped){ (現行の kClamped 分岐と同一) }
    // [ORIG]         else       { b[0] = 1.0L; b[n-1] = 1.0L; }
    // [ORIG]         // Thomas法。優対角なので枢軸選択は不要である。
    // [ORIG]         std::vector<long double> cp(n, 0.0L), dp(n, 0.0L);
    // [ORIG]         cp[0] = c[0] / b[0];
    // [ORIG]         dp[0] = d[0] / b[0];
    // [ORIG]         for(std::size_t i = 1; i < n; ++i){
    // [ORIG]             const long double den = b[i] - a[i]*cp[i-1];
    // [ORIG]             cp[i] = c[i] / den;
    // [ORIG]             dp[i] = (d[i] - a[i]*dp[i-1]) / den;
    // [ORIG]         }
    // [ORIG]         std::vector<long double> m(n, 0.0L);
    // [ORIG]         m[n-1] = dp[n-1];
    // [ORIG]         for(std::size_t k = n - 1; k-- > 0; ){ m[k] = dp[k] - cp[k]*m[k+1]; }
    // [ORIG]         x_ = in_x; y_ = in_y; m_.swap(m);
    // [ORIG]     }
};

#endif // TH_CUBIC_SPLINE_H
