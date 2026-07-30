#ifndef TH_BESSEL_H
#define TH_BESSEL_H

#include <cmath>
#include <stdexcept>


/*!
 * \brief Calculate the Bessel and spherical Bessel functions
 *
 * =========================================================
 *  FUNCTIONS
 * =========================================================
 * - Bessel function (integer order): J_n(x)
 * - Bessel function (half integer order): J_{n+1/2}(x)
 * - Neumann function (integer order): Y_n(x)
 * - Neumann function (half integer order): Y_{n+1/2}(x)
 * - spherical Bessel function: j_l(x)
 * - spherical Neumann function: y_l(x)
 *
 */

class ThBessel
{
public:
    // =========================================================
    // Bessel functions of the first kind: J_n(x)
    // =========================================================

    /*!
     * \brief Bessel functions of the first kind
     *
     * x <  bessel_series_limit のとき級数展開
     * x >= bessel_series_limit のとき漸近展開 + 上昇漸化式を使用
     *
     * raising relation: J_{n+1} = (2n/x) J_n - J_{n-1} (x>nで安定)
     * 本実装は n <= 10 程度の用途を想定
     *
     * \param n: degree (integer)
     * \param x: argument (x >= 0)
     * \return J_n(x)
     */
    static long double Bessel(int n, long double x)
    {
        if(n<0) return ( (-n % 2 == 0) ? 1.0L : -1.0L ) * Bessel(-n,x);
        if(x<0.0L) throw std::invalid_argument("ThBessel::Bessel: x < 0");
        if(x==0.0L) return (n==0) ? 1.0L : 0.0L;
        long double J_0, J_1;
        if(x < bessel_series_limit){
            J_0 = _BesselJ0Series(x);
            if(n==0) return J_0;
            J_1 = _BesselJ1Series(x);
        }else{
            J_0 = _BesselAsymp(0,x);
            if(n==0) return J_0;
            J_1 = _BesselAsymp(1,x);
        }
        if(n==1) return J_1;
        //raising relation: J_{n+1} = (2n/x) * J_{n} - J_{n-1}
        long double J_l = 0.0L;
        long double Jp = J_0, Jc = J_1;
        for(int ell=2; ell<=n; ++ell){
            J_l = (2.0L*(ell-1)/x) * Jc - Jp;
            Jp = Jc;
            Jc = J_l;
        }
        return J_l;
    }

    // =========================================================
    // Bessel functions of the second kind (Neumann function): Y_n(x)
    // =========================================================

    /*!
     * \brief Neumann
     * \param n
     * \param x
     * \return
     */
    static long double Neumann(int n, long double x)
    {
        if(n<0) return ( (-n % 2 == 0) ? 1.0L : -1.0L ) * Neumann(-n,x);
        if(x<=0.0L) throw std::invalid_argument("ThBessel::Neumann: x <= 0");
        long double Y_0, Y_1;
        if(x < bessel_series_limit){
            Y_0 = _NeumannY0Series(x);
            if(n==0) return Y_0;
            Y_1 = _NeumannY1Series(x);
        }else{
            Y_0 = _NeumannAsymp(0,x);
            if(n==0) return Y_0;
            Y_1 = _NeumannAsymp(1,x);
        }
        if(n==1) return Y_1;
        //raising relation: Y_{n+1} = (2n/x) * Y_{n} - Y_{n-1}
        long double Y_l = 0.0L;
        long double Yp = Y_0, Yc = Y_1;
        for(int ell=2; ell<=n; ++ell){
            Y_l = (2.0L*(ell-1)/x) * Yc - Yp;
            Yp = Yc;
            Yc = Y_l;
        }
        return Y_l;
    }

    // =========================================================
    // Half-integer order Bessel functions: J_{n+1/2}(x)
    // =========================================================

    /*!
     * \brief BesselHalfInt
     * \param n
     * \param x
     * \return
     */
    static long double BesselHalfInt(int n, long double x)
    {
        if(n<0){
            throw std::invalid_argument("ThBessel::BesselHalfInt: n < 0");
        }
        if(x<0.0L){
            throw std::invalid_argument("ThBessel::BesselHalfInt: x < 0");
        }
        if(x==0.0L) return 0.0L;
        const long double pi = std::acos(-1.0L);
        long double ret = std::sqrt(2.0L*x/pi) * SphBessel(n,x);
        return ret;
    }

    // =========================================================
    // Half-integer order Neumann functions: Y_{n+1/2}(x)
    // =========================================================

    /*!
     * \brief NeumannHalfInt
     * \param n
     * \param x
     * \return
     */
    static long double NeumannHalfInt(int n, long double x)
    {
        if(n<0) throw std::invalid_argument("ThBessel::NeumannHalfInt: n < 0");
        if(x<=0.0L) throw std::invalid_argument("ThBessel::NeumannHalfInt: x <= 0");
        const long double pi = std::acos(-1.0L);
        long double ret = std::sqrt(2.0L*x/pi) * SphNeumann(n,x);
        return ret;
    }

    // =========================================================
    // j_l(x) Spherical Bessel functions
    // =========================================================

    /*!
     * \brief Bessel functions of the first kind
     *
     * x <  small_x_threshold のとき Taylor 展開を使用して桁落ちを防ぐ。
     * x >= small_x_threshold のとき j_0, j_1 から上昇漸化式を使用する。
     * \param l: degree   (l >= 0)
     * \param x: argument (x >= 0)
     * \return j_l(x)
     */
    static long double SphBessel(int l, long double x)
    {
        if(l<0) throw std::invalid_argument("ThBessel::SphBessel: l < 0");
        if(x<0.0L) throw std::invalid_argument("ThBessel::SphBessel: x < 0");
        if(x<small_x_threshold) return _SphBesselSmallX(l,x);
        return _SphBesselRecurrence(l,x);
    }

    // =========================================================
    // y_l(x) Spherical Neumann functions
    // =========================================================

    /*!
     * \brief Spherical Neumann functions
     *
     * \param l: degree   (l >= 0)
     * \param x: argument (x >= 0)
     * \return y_l(x)
     */
    static long double SphNeumann(int l, long double x)
    {
        if(l<0) throw std::invalid_argument("ThBessel::SphNeumann: l < 0");
        if(x<=0.0L) throw std::invalid_argument("ThBessel::SphNeumann: x <= 0");
        long double y_0 = -std::cos(x) / x;
        if(l==0) return y_0;
        long double y_1 = -std::cos(x) / (x*x) - std::sin(x) / x;
        if(l==1) return y_1;
        //raising relation
        long double y_l = 0.0L;
        for(int ell=2; ell<=l; ++ell){
            y_l = (2.0L*ell-1.0L) / x*y_1 - y_0;
            y_0 = y_1;
            y_1 = y_l;
        }
        return y_l;
    }

    // =========================================================
    // Derivatives of the spherical Bessel functions j_l(x)
    // =========================================================

    static long double SphBesselDerivative(int l, long double x)
    {
        if(l<0){
            throw std::invalid_argument("ThBessel::SphBesselDerivative: l < 0");
        }
        if(x<=0.0L){
            //x->0 の極限: j_0'(0) = 0,  j_1'(0) = 1/3,  j_l'(0) = 0 (l >= 2)
            return (l==1) ? (1.0L/3.0L) : 0.0L;
        }
        if(l==0) return -SphBessel(1,x);
        long double ret = SphBessel(l-1,x) - (long double)(l+1)/x*SphBessel(l,x);
        return ret;
    }




private:
    //--- Threshold, Constants ---
    //Spherical Bessel: x < 0.1 で Taylor 展開 (桁落ち回避)
    static constexpr long double small_x_threshold = 0.1L;
    //Bessel: x < 15 で級数、 x >= 15 で漸近展開
    //long double の有効桁(~19桁)で13桁以上の精度が保証
    static constexpr long double bessel_series_limit = 15.0L;
    //Euler-Mascheroni 定数 \gamma_E = -\Gamma'(1)
    static constexpr long double euler_mascheroni_cnst =
        0.5772156649015328606065120900824024310421593359L;

    // =========================================================
    // Spherical Bessel functions: Private helper
    // =========================================================

    //--- Taylor 展開 (x が小さいとき) ---
    //j_l(x) = x^l / (2l+1)!! * \sum_{k=0}^{N} (-x^2/2)^k / (k! * prod_{i=1}^{k}(2l+2i+1))
    //x < 0.1 において30項いないで 10e-20 精度まで収束
    static long double _SphBesselSmallX(int l, long double x)
    {
        //(2l+1)!!
        long double ddf = 1.0L;
        for(int i=1; i<=l; ++i) { ddf*=(long double)(2*i+1); }
        //x^l / (2l+1)!!
        long double term = std::pow(x, (long double)l) / ddf;
        long double sum = term;
        const long double x2half = -0.5L * x * x;
        for(int k=0; k<30; ++k){
            term *= x2half / ((long double)(k+1) * (long double)(2*l + 2*k + 3));
            sum += term;
            if(std::fabs(term) < std::fabs(sum)*1.0e-20L) break;
        }
        return sum;
    }

    //--- 上昇漸化式 (x > l+1/2 のとき安定) ---
    //j_{l+1}(x) = (2l+1)/x * j_l(x) - j_{l-1}(x)
    static long double _SphBesselRecurrence(int l, long double x)
    {
        long double j0 = std::sin(x)/x;
        if(l==0) return j0;
        long double j1 = std::sin(x)/(x*x) - std::cos(x)/x;
        if(l==1) return j1;
        long double jl = 0.0L;
        for(int ell=2; ell<=l; ++ell){
            jl = ((2.0L*ell - 1.0L)/x)*j1 - j0;
            j0 = j1;
            j1 = jl;
        }
        return jl;
    }

    //--------------------------------------------------------
    // Bessel functions: Series expansion (Small x)
    //--------------------------------------------------------

    //J_0(x) = sum_{k=0}^{\infty} (-1)^k (x/2)^{2k} / (k!)^2
    static long double _BesselJ0Series(long double x)
    {
        long double term = 1.0L;
        long double sum  = 1.0L;
        const long double coeff = -0.25L*x*x;
        for(int k=0; k<80; ++k){
            term *= coeff / ( (long double)(k+1) * (long double)(k+1) );
            sum  += term;
            if(std::fabs(term) < std::fabs(sum)*1.0e-21L) break;
        }
        return sum;
    }

    //J_1(x) = (x/2) sum_{k=0}^{\infty} (-1)^k (x/2)^{2k} / (k!(k+1)!)
    static long double _BesselJ1Series(long double x)
    {
        const long double xh = 0.5L*x;
        long double term = xh;
        long double sum  = xh;
        const long double coeff = -xh*xh;
        for(int k=0; k<80; ++k){
            term *= coeff / ( (long double)(k+1) * (long double)(k+2) );
            sum  += term;
            if(std::fabs(term) < std::fabs(sum)*1.0e-21L) break;
        }
        return sum;
    }

    //H_k = 1 + 1/2 + ... + 1/k (Harmonic series)
    static long double _NeumannY0Series(long double x)
    {
        const long double pi = std::acos(-1.0L);
        const long double coeff = -0.25L*x*x;
        long double term = 1.0L;  //k=0 の j_0 項
        long double J0   = 1.0L;
        long double corr = 0.0L;
        long double Hk   = 0.0L;
        for(int k=1; k<=80; ++k){
            term *= coeff / ( (long double)k * (long double)k );
            J0   += term;
            Hk   += 1.0L / (long double)k;
            corr -= Hk*term;
            if(std::fabs(term) < 1.0e-22L) break;
        }
        return (2.0L/pi)*(J0*(std::log(0.5L*x) + euler_mascheroni_cnst) + corr);
    }

    // 導出: DLMF 10.8.2 より
    //   Y_1(x) = -2/(pi*x) + (2/pi) ln(x/2) J_1(x)
    //            - (1/pi)(x/2) sum_k [psi(k+1)+psi(k+2)]/(k!(k+1)!) (-x^2/4)^k
    // psi(k+1) = -gamma_E + H_k, psi(k+2) = -gamma_E + H_{k+1}
    // を代入して整理。
    static long double _NeumannY1Series(long double x)
    {
        const long double pi = std::acos(-1.0L);
        const long double xh = 0.5L*x;
        const long double coeff = -xh*xh;
        long double term = xh;  //k=0 の j_0 項
        long double J1   = xh;
        long double corr = 0.0L;
        long double Hk   = 0.0L;  //H_0
        long double Hkp1 = 1.0L;  //H_1
        corr = term * (Hk + Hkp1);
        for(int k=1; k<=80; ++k){
            term *= coeff / ( (long double)k * (long double)(k+1) );
            J1 += term;
            Hk = Hkp1;
            Hkp1 = Hk + 1.0L/(long double)(k+1);
            corr += term*(Hk + Hkp1);
            if(std::fabs(term)<1.0e-22L) break;
        }
        long double ret = (2.0L/pi)*(J1*(std::log(xh)+euler_mascheroni_cnst) - 1.0L/x)
                          - corr/pi;
        return ret;
    }

    //--------------------------------------------------------
    // Bessel functions: Asymptotic expansion (Big x)
    //--------------------------------------------------------

    /*!
     * \brief P_n(x), Q_n(x) を漸近級数で計算。
     *
     * P_n(x) = sum_{s=0}^{S} (-1)^s \frac{ a_{2s}(n) }{ x^{2s} }
     * Q_n(x) = sum_{s=0}^{S} (-1)^s \frac{ a_{2s+1}(n) }{ x^{2s+1} }
     *
     * a_0(n) = 1
     * a_{k+1}(n) = a_k(n) * \frac{ 4n^2 - (2k+1)^2 }{ (k+1)*8 }
     * k = 2s
     * \param n
     * \param x
     * \param P_out
     * \param Q_out
     */
    static void _BesselPQ(
        int n, long double x,
        long double &P_out, long double &Q_out)
    {
        const long double mu = 4.0L*(long double)n*(long double)n;  //4n^2
        long double P = 0.0L, Q = 0.0L;
        long double a_k = 1.0L;  //a_0 = 1
        long double sign = 1.0L;
        long double xpow2s = 1.0L;  //x^{2s}
        long double prev_sum_abs = 0.0L;
        for(int s=0; s<25; ++s){
            long double Pterm = sign*a_k/xpow2s;
            //k=2s
            long double f1 = mu - (long double)( (4*s+1)*(4*s+1) );
            a_k *= f1 / ( (long double)(2*s+1) * 8.0L );
            //Q 項
            long double Qterm = sign * a_k / (xpow2s*x);
            //発散検出、項の絶対値が増加したら打ち切る
            long double cur_abs = std::fabs(Pterm) + std::fabs(Qterm);
            if(s>0 && cur_abs > prev_sum_abs) break;
            prev_sum_abs = cur_abs;

            P += Pterm;
            Q += Qterm;
            if(cur_abs < (std::fabs(P)+std::fabs(Q))*1.0e-21L) break;
            //k=2s+1
            long double f2 = mu - (long double)( (4*s+3)*(4*s+3) );
            a_k *= f2 / ( (long double)(2*s+2) * 8.0L );
            xpow2s *= x*x;
            sign = -sign;
        }
        P_out = P;
        Q_out = Q;
    }

    //Bessel: J_n(x) の漸近展開
    static long double _BesselAsymp(int n, long double x)
    {
        const long double pi = std::acos(-1.0L);
        long double P, Q;
        _BesselPQ(n, x, P, Q);
        const long double chi = x - (long double)n * 0.5L * pi - 0.25L * pi;
        long double ret = std::sqrt(2.0L/(pi*x)) * (P*std::cos(chi) - Q*std::sin(chi));
        return ret;
    }

    //Neumann: N_n(x) の漸近展開
    static long double _NeumannAsymp(int n, long double x)
    {
        const long double pi = std::acos(-1.0L);
        long double P, Q;
        _BesselPQ(n, x, P, Q);
        const long double chi = x - (long double)n * 0.5L * pi - 0.25L * pi;
        long double ret = std::sqrt(2.0L/(pi*x)) * (P*std::sin(chi) + Q*std::cos(chi));
        return ret;
    }
};

#endif // TH_BESSEL_H
