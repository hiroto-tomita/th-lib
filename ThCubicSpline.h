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
 *   Build         自然境界条件。m_0 = m_{n-1} = 0。
 *                 曲げエネルギー ∫(S'')^2 dx を最小にする補間であり、両端が
 *                 自由な弾性梁に対応する。追加情報が要らないので既定に使う。
 *                 真の f'' が端で0でなければ、その近傍の精度が O(h^2) に落ちる。
 *                 厳密に再現できるのは1次以下の多項式に限られる。
 *
 *   BuildClamped  固定境界条件。S'(x_0) と S'(x_{n-1}) を与える。
 *                 (h_0/3) m_0 + (h_0/6) m_1 = (y_1-y_0)/h_0 - S'(x_0)
 *                 (h_{n-2}/6) m_{n-2} + (h_{n-2}/3) m_{n-1}
 *                     = S'(x_{n-1}) - (y_{n-1}-y_{n-2})/h_{n-2}
 *                 端の微分が分かっている場合はこれが最良である。与えた値が
 *                 厳密なら3次多項式を厳密に再現する。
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
 * 係数行列は狭義優対角であり、内点の行は対角が非対角の和のちょうど2倍、
 * 境界の行も自然・固定のいずれでも優対角になる。したがって枢軸選択は不要で、
 * 前進消去の分母 b_i - a_i c'_{i-1} が0になることもない。
 *
 * 評価では A を1回の除算で作り B = 1 - A とする。A と B を独立に除算すると
 * A + B が1から 1 ulp ずれうるためである。
 *
 * =========================================================
 *  例外の規約
 * =========================================================
 * 定義域外と契約違反は std::invalid_argument を送出する。無言で外挿しない。
 * 検査するのは、節点数が2未満、in_x と in_y のサイズ不一致、in_x が狭義単調
 * 増加でないこと、構築前の Eval の呼び出し、x が [x_0, x_{n-1}] の外にあること
 * (NaN を含む) である。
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

    /*!
     * \brief 自然境界条件で構築する。S''(x_0) = S''(x_{n-1}) = 0。
     *
     * \param in_x 節点。狭義単調増加であること。2点以上
     * \param in_y 節点での値。in_x と同じ長さ
     */
    void Build(const std::vector<long double> &in_x, const std::vector<long double> &in_y)
    {
        _build("Build", in_x, in_y, false, 0.0L, 0.0L);
    }

    /*!
     * \brief 固定境界条件で構築する。
     *
     * \param yp_front S'(x_0)
     * \param yp_back  S'(x_{n-1})
     */
    void BuildClamped(
        const std::vector<long double> &in_x,
        const std::vector<long double> &in_y,
        long double yp_front, long double yp_back)
    {
        _build("BuildClamped", in_x, in_y, true, yp_front, yp_back);
    }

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

    void _build(
        const char *who,
        const std::vector<long double> &in_x,
        const std::vector<long double> &in_y,
        bool clamped, long double yp_front, long double yp_back)
    {
        const std::string tag = std::string("ThCubicSpline::") + who + ": ";
        const std::size_t n = in_x.size();
        if(n < 2){
            throw std::invalid_argument(tag + "node count < 2");
        }
        if(in_y.size() != n){
            throw std::invalid_argument(tag + "in_x and in_y have different sizes");
        }
        for(std::size_t i = 1; i < n; ++i){
            if(!(in_x[i] > in_x[i-1])){
                throw std::invalid_argument(tag + "in_x is not strictly increasing");
            }
        }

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
        if(clamped){
            const long double h0 = in_x[1]   - in_x[0];
            const long double he = in_x[n-1] - in_x[n-2];
            b[0]   = h0 / 3.0L;
            c[0]   = h0 / 6.0L;
            d[0]   = (in_y[1] - in_y[0]) / h0 - yp_front;
            a[n-1] = he / 6.0L;
            b[n-1] = he / 3.0L;
            d[n-1] = yp_back - (in_y[n-1] - in_y[n-2]) / he;
        }else{
            b[0]   = 1.0L; // m_0 = 0
            b[n-1] = 1.0L; // m_{n-1} = 0
        }

        // Thomas法。優対角なので枢軸選択は不要である。
        std::vector<long double> cp(n, 0.0L), dp(n, 0.0L);
        cp[0] = c[0] / b[0];
        dp[0] = d[0] / b[0];
        for(std::size_t i = 1; i < n; ++i){
            const long double den = b[i] - a[i]*cp[i-1];
            cp[i] = c[i] / den;
            dp[i] = (d[i] - a[i]*dp[i-1]) / den;
        }
        std::vector<long double> m(n, 0.0L);
        m[n-1] = dp[n-1];
        for(std::size_t k = n - 1; k-- > 0; ){
            m[k] = dp[k] - cp[k]*m[k+1];
        }

        x_ = in_x;
        y_ = in_y;
        m_.swap(m);
    }
};

#endif // TH_CUBIC_SPLINE_H
