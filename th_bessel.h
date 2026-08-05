#ifndef TH_BESSEL_H
#define TH_BESSEL_H

#include <cmath>
#include <complex>
#include <stdexcept>
#include <string>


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
 * - Hankel function (integer order): H_n^{(1)}(x), H_n^{(2)}(x)
 * - spherical Bessel function: j_l(x)
 * - spherical Neumann function: y_l(x)
 * - spherical Hankel function: h_l^{(1)}(x), h_l^{(2)}(x)
 * - derivatives of the spherical functions: j_l'(x), y_l'(x), h_l^{(1,2)'}(x)
 *
 * =========================================================
 *  微分の規約
 * =========================================================
 * 接尾辞 _deriv を持つ関数が返すのは、すべて引数についての微分である。
 *
 *     j_l'(x) = d j_l / dx
 *
 * 動径座標 r についての微分が必要な場合は、連鎖律の因子 k を
 * 呼び出し側で掛けること。
 *
 *     d/dr j_l(kr) = k * j_l'(kr)
 *
 * 両者は k 倍だけ異なり、混同すると位相シフトが k 倍ずれる。
 * ThElectronScattering.h の tan(delta_l) の式に k が陽に現れているのは
 * この連鎖律の分である。
 *
 * =========================================================
 *  [ORIG] 命名規則の変更 (S1)
 * =========================================================
 * 特殊関数とその微分形の関数名をスネークケースへ統一した。
 * 実装本体は変更していない。変更したのは識別子と、それに伴う
 * 例外メッセージおよびコメントのみである。
 *
 *   [ORIG] Bessel              -> sf_bessel
 *   [ORIG] Neumann             -> sf_neumann
 *   [ORIG] BesselHalfInt       -> sf_bessel_half_int
 *   [ORIG] NeumannHalfInt      -> sf_neumann_half_int
 *   [ORIG] SphBessel           -> sf_sph_bessel
 *   [ORIG] SphNeumann          -> sf_sph_neumann
 *   [ORIG] SphBesselDerivative -> sf_sph_bessel_deriv
 *
 * private な補助関数も同じ規則に揃えた。
 *
 *   [ORIG] _SphBesselSmallX     -> _sph_bessel_small_x
 *   [ORIG] _SphBesselRecurrence -> _sph_bessel_recurrence
 *   [ORIG] _BesselJ0Series      -> _bessel_j0_series
 *   [ORIG] _BesselJ1Series      -> _bessel_j1_series
 *   [ORIG] _NeumannY0Series     -> _neumann_y0_series
 *   [ORIG] _NeumannY1Series     -> _neumann_y1_series
 *   [ORIG] _BesselPQ            -> _bessel_pq
 *   [ORIG] _BesselAsymp         -> _bessel_asymp
 *   [ORIG] _NeumannAsymp        -> _neumann_asymp
 *
 * 旧名は非推奨の転送エイリアスとしてファイル末尾に残してある。
 * 既存の呼び出し元 (ThElectronScattering.h, ThMultipleScattering.h,
 * ThRadialWaveFunc.h, MSPEA/mspea_ms.h, Photoionization/dlg_Bessel_*)
 * を編集せずに済ませるためであり、新規のコードでは新名を使うこと。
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
    //! [ORIG] static long double Bessel(int n, long double x)
    static long double sf_bessel(int n, long double x)
    {
        if(n<0) return ( (-n % 2 == 0) ? 1.0L : -1.0L ) * sf_bessel(-n,x);
        if(x<0.0L) throw std::invalid_argument("ThBessel::sf_bessel: x < 0");
        if(x==0.0L) return (n==0) ? 1.0L : 0.0L;
        long double J_0, J_1;
        if(x < bessel_series_limit){
            J_0 = _bessel_j0_series(x);
            if(n==0) return J_0;
            J_1 = _bessel_j1_series(x);
        }else{
            J_0 = _bessel_asymp(0,x);
            if(n==0) return J_0;
            J_1 = _bessel_asymp(1,x);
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
    //! [ORIG] static long double Neumann(int n, long double x)
    static long double sf_neumann(int n, long double x)
    {
        if(n<0) return ( (-n % 2 == 0) ? 1.0L : -1.0L ) * sf_neumann(-n,x);
        if(x<=0.0L) throw std::invalid_argument("ThBessel::sf_neumann: x <= 0");
        long double Y_0, Y_1;
        if(x < bessel_series_limit){
            Y_0 = _neumann_y0_series(x);
            if(n==0) return Y_0;
            Y_1 = _neumann_y1_series(x);
        }else{
            Y_0 = _neumann_asymp(0,x);
            if(n==0) return Y_0;
            Y_1 = _neumann_asymp(1,x);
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
    //! [ORIG] static long double BesselHalfInt(int n, long double x)
    static long double sf_bessel_half_int(int n, long double x)
    {
        if(n<0){
            throw std::invalid_argument("ThBessel::sf_bessel_half_int: n < 0");
        }
        if(x<0.0L){
            throw std::invalid_argument("ThBessel::sf_bessel_half_int: x < 0");
        }
        if(x==0.0L) return 0.0L;
        const long double pi = std::acos(-1.0L);
        long double ret = std::sqrt(2.0L*x/pi) * sf_sph_bessel(n,x);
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
    //! [ORIG] static long double NeumannHalfInt(int n, long double x)
    static long double sf_neumann_half_int(int n, long double x)
    {
        if(n<0) throw std::invalid_argument("ThBessel::sf_neumann_half_int: n < 0");
        if(x<=0.0L) throw std::invalid_argument("ThBessel::sf_neumann_half_int: x <= 0");
        const long double pi = std::acos(-1.0L);
        long double ret = std::sqrt(2.0L*x/pi) * sf_sph_neumann(n,x);
        return ret;
    }

    // =========================================================
    // Hankel functions (integer order): H_n^{(1)}(x), H_n^{(2)}(x)
    // =========================================================

    /*!
     * \brief Hankel function of the first kind
     *
     * H_n^{(1)}(x) = J_n(x) + i Y_n(x)
     *
     * 外向き円筒波を表す。Y_n が原点で発散するため x > 0 が必要。
     *
     * \param n: degree (integer)
     * \param x: argument (x > 0)
     * \return H_n^{(1)}(x)
     */
    static std::complex<long double> sf_hankel1(int n, long double x)
    {
        return std::complex<long double>(sf_bessel(n,x), sf_neumann(n,x));
    }

    /*!
     * \brief Hankel function of the second kind
     *
     * H_n^{(2)}(x) = J_n(x) - i Y_n(x)
     *
     * 内向き円筒波を表す。実引数に対して H^{(2)} = conj(H^{(1)}) である。
     *
     * \param n: degree (integer)
     * \param x: argument (x > 0)
     * \return H_n^{(2)}(x)
     */
    static std::complex<long double> sf_hankel2(int n, long double x)
    {
        return std::complex<long double>(sf_bessel(n,x), -sf_neumann(n,x));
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
    //! [ORIG] static long double SphBessel(int l, long double x)
    static long double sf_sph_bessel(int l, long double x)
    {
        if(l<0) throw std::invalid_argument("ThBessel::sf_sph_bessel: l < 0");
        if(x<0.0L) throw std::invalid_argument("ThBessel::sf_sph_bessel: x < 0");
        if(x<small_x_threshold) return _sph_bessel_small_x(l,x);
        return _sph_bessel_recurrence(l,x);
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
    //! [ORIG] static long double SphNeumann(int l, long double x)
    static long double sf_sph_neumann(int l, long double x)
    {
        if(l<0) throw std::invalid_argument("ThBessel::sf_sph_neumann: l < 0");
        if(x<=0.0L) throw std::invalid_argument("ThBessel::sf_sph_neumann: x <= 0");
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

    /*!
     * \brief 球Bessel関数の引数微分 j_l'(x) = d j_l / dx
     *
     * 漸化式: j_0'(x) = -j_1(x),  j_l'(x) = j_{l-1}(x) - (l+1)/x * j_l(x)
     *
     * j_l は原点で正則なので x -> 0 の極限値を返せる。
     * 球Neumann側 (sf_sph_neumann_deriv) は y_l が原点で発散するため
     * 同じ扱いができず、例外を投げる。この非対称性は関数の性質の差に由来する。
     *
     * 返すのは引数微分である。r 微分が必要なら k を掛けること。
     *
     * \param l: degree   (l >= 0)
     * \param x: argument
     * \return j_l'(x)
     */
    //! [ORIG] static long double SphBesselDerivative(int l, long double x)
    static long double sf_sph_bessel_deriv(int l, long double x)
    {
        if(l<0){
            throw std::invalid_argument("ThBessel::sf_sph_bessel_deriv: l < 0");
        }
        if(x<=0.0L){
            //x->0 の極限: j_0'(0) = 0,  j_1'(0) = 1/3,  j_l'(0) = 0 (l >= 2)
            return (l==1) ? (1.0L/3.0L) : 0.0L;
        }
        if(l==0) return -sf_sph_bessel(1,x);
        long double ret = sf_sph_bessel(l-1,x) - (long double)(l+1)/x*sf_sph_bessel(l,x);
        return ret;
    }

    // =========================================================
    // Derivatives of the spherical Neumann functions y_l(x)
    // =========================================================

    /*!
     * \brief 球Neumann関数の引数微分 y_l'(x) = d y_l / dx
     *
     * 漸化式: y_0'(x) = -y_1(x),  y_l'(x) = y_{l-1}(x) - (l+1)/x * y_l(x)
     * 球Bessel関数と同じ形である。
     *
     * y_l は原点で発散するため x <= 0 は受け付けない。
     * sf_sph_neumann と規約を揃えて invalid_argument を投げる。
     *
     * 小さい x では y_l(x) ~ -(2l-1)!! / x^{l+1},
     * y_l'(x) ~ (l+1)(2l-1)!! / x^{l+2} と急増する。
     * 上昇漸化式は小さい x で第1項が支配するため桁落ちは起きず、
     * 問題になるのは精度ではなくオーバーフローのみである。
     * long double の上限 1.19e4932 に対し l = 4 で発散するのは
     * x < 1e-986 程度であり、通常の利用では到達しない。
     * 以下の isfinite 検査は、大きな l と極小 x の誤用に対する保険であり、
     * inf や NaN を黙って返して呼び出し元の遠くで破綻させないためのものである。
     *
     * 返すのは引数微分である。r 微分が必要なら k を掛けること。
     *
     * \param l: degree   (l >= 0)
     * \param x: argument (x > 0)
     * \return y_l'(x)
     */
    static long double sf_sph_neumann_deriv(int l, long double x)
    {
        if(l<0){
            throw std::invalid_argument("ThBessel::sf_sph_neumann_deriv: l < 0");
        }
        if(x<=0.0L){
            throw std::invalid_argument("ThBessel::sf_sph_neumann_deriv: x <= 0");
        }
        long double ret;
        if(l==0){
            ret = -sf_sph_neumann(1,x);
        }else{
            ret = sf_sph_neumann(l-1,x) - (long double)(l+1)/x*sf_sph_neumann(l,x);
        }
        if(!std::isfinite(ret)){
            throw std::overflow_error(
                "ThBessel::sf_sph_neumann_deriv: overflow at l=" + std::to_string(l)
                + ", x=" + std::to_string((double)x));
        }
        return ret;
    }

    // =========================================================
    // Spherical Hankel functions: h_l^{(1)}(x), h_l^{(2)}(x)
    // =========================================================

    /*!
     * \brief 球Hankel関数 (第1種) h_l^{(1)}(x) = j_l(x) + i y_l(x)
     *
     * 遠方で exp(ikr)/r の外向き球面波に漸近する。
     * Photoionization.tex の RadialWaveFunc_4 で
     * R_l^out = A_l h_l^{(1)}(kr) + B_l h_l^{(2)}(kr) として使う形である。
     *
     * 閉形式の例:
     *   h_0^{(1)}(x) = -i exp(ix) / x
     *   h_1^{(1)}(x) = -exp(ix)/x * (1 + i/x)
     *
     * \param l: degree   (l >= 0)
     * \param x: argument (x > 0)
     * \return h_l^{(1)}(x)
     */
    static std::complex<long double> sf_sph_hankel1(int l, long double x)
    {
        return std::complex<long double>(sf_sph_bessel(l,x), sf_sph_neumann(l,x));
    }

    /*!
     * \brief 球Hankel関数 (第2種) h_l^{(2)}(x) = j_l(x) - i y_l(x)
     *
     * 遠方で exp(-ikr)/r の内向き球面波に漸近する。
     * 実引数に対して h^{(2)} = conj(h^{(1)}) が厳密に成り立つ。
     *
     * \param l: degree   (l >= 0)
     * \param x: argument (x > 0)
     * \return h_l^{(2)}(x)
     */
    static std::complex<long double> sf_sph_hankel2(int l, long double x)
    {
        return std::complex<long double>(sf_sph_bessel(l,x), -sf_sph_neumann(l,x));
    }

    /*!
     * \brief 球Hankel関数 (第1種) の引数微分 h_l^{(1)'}(x) = j_l'(x) + i y_l'(x)
     *
     * 返すのは引数微分である。r 微分が必要なら k を掛けること。
     * Photoionization.tex の RadialWaveFunc_5
     *   exp(2 i delta_l) = -[gamma_l h^{(2)} - k h^{(2)'}] / [gamma_l h^{(1)} - k h^{(1)'}]
     * における h^{(1)'} がこれにあたる。式に k が陽に現れるのは連鎖律の分である。
     *
     * \param l: degree   (l >= 0)
     * \param x: argument (x > 0)
     * \return h_l^{(1)'}(x)
     */
    static std::complex<long double> sf_sph_hankel1_deriv(int l, long double x)
    {
        return std::complex<long double>(sf_sph_bessel_deriv(l,x),
                                         sf_sph_neumann_deriv(l,x));
    }

    /*!
     * \brief 球Hankel関数 (第2種) の引数微分 h_l^{(2)'}(x) = j_l'(x) - i y_l'(x)
     *
     * 返すのは引数微分である。r 微分が必要なら k を掛けること。
     * 実引数に対して h^{(2)'} = conj(h^{(1)'}) が厳密に成り立つ。
     *
     * \param l: degree   (l >= 0)
     * \param x: argument (x > 0)
     * \return h_l^{(2)'}(x)
     */
    static std::complex<long double> sf_sph_hankel2_deriv(int l, long double x)
    {
        return std::complex<long double>(sf_sph_bessel_deriv(l,x),
                                         -sf_sph_neumann_deriv(l,x));
    }

    // =========================================================
    // [ORIG] 旧名 (非推奨)
    // =========================================================
    // 既存の呼び出し元を編集せずに済ませるための転送エイリアスである。
    // 新規のコードでは上のスネークケース名を使うこと。

    //! [ORIG] deprecated: use sf_bessel
    static long double Bessel(int n, long double x){ return sf_bessel(n,x); }
    //! [ORIG] deprecated: use sf_neumann
    static long double Neumann(int n, long double x){ return sf_neumann(n,x); }
    //! [ORIG] deprecated: use sf_bessel_half_int
    static long double BesselHalfInt(int n, long double x){ return sf_bessel_half_int(n,x); }
    //! [ORIG] deprecated: use sf_neumann_half_int
    static long double NeumannHalfInt(int n, long double x){ return sf_neumann_half_int(n,x); }
    //! [ORIG] deprecated: use sf_sph_bessel
    static long double SphBessel(int l, long double x){ return sf_sph_bessel(l,x); }
    //! [ORIG] deprecated: use sf_sph_neumann
    static long double SphNeumann(int l, long double x){ return sf_sph_neumann(l,x); }
    //! [ORIG] deprecated: use sf_sph_bessel_deriv
    static long double SphBesselDerivative(int l, long double x){ return sf_sph_bessel_deriv(l,x); }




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
    //! [ORIG] static long double _SphBesselSmallX(int l, long double x)
    static long double _sph_bessel_small_x(int l, long double x)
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
    //! [ORIG] static long double _SphBesselRecurrence(int l, long double x)
    static long double _sph_bessel_recurrence(int l, long double x)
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
    //! [ORIG] static long double _BesselJ0Series(long double x)
    static long double _bessel_j0_series(long double x)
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
    //! [ORIG] static long double _BesselJ1Series(long double x)
    static long double _bessel_j1_series(long double x)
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
    //! [ORIG] static long double _NeumannY0Series(long double x)
    static long double _neumann_y0_series(long double x)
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
    //! [ORIG] static long double _NeumannY1Series(long double x)
    static long double _neumann_y1_series(long double x)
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
    //! [ORIG] static void _BesselPQ(int n, long double x, long double &P_out, long double &Q_out)
    static void _bessel_pq(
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
    //! [ORIG] static long double _BesselAsymp(int n, long double x)
    static long double _bessel_asymp(int n, long double x)
    {
        const long double pi = std::acos(-1.0L);
        long double P, Q;
        _bessel_pq(n, x, P, Q);
        const long double chi = x - (long double)n * 0.5L * pi - 0.25L * pi;
        long double ret = std::sqrt(2.0L/(pi*x)) * (P*std::cos(chi) - Q*std::sin(chi));
        return ret;
    }

    //Neumann: N_n(x) の漸近展開
    //! [ORIG] static long double _NeumannAsymp(int n, long double x)
    static long double _neumann_asymp(int n, long double x)
    {
        const long double pi = std::acos(-1.0L);
        long double P, Q;
        _bessel_pq(n, x, P, Q);
        const long double chi = x - (long double)n * 0.5L * pi - 0.25L * pi;
        long double ret = std::sqrt(2.0L/(pi*x)) * (P*std::sin(chi) + Q*std::cos(chi));
        return ret;
    }
};

#endif // TH_BESSEL_H
