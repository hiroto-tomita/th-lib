#ifndef TH_BESSEL_H
#define TH_BESSEL_H

#include "PhysicalConst.h"

#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>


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
 *  インターフェイスの規約
 * =========================================================
 * すべての関数は void を返し、結果は第3引数の参照で受け取る。
 *
 *     std::vector<long double> j;
 *     ThBessel::sph_bessel(lmax, x, j);   // j[0] .. j[lmax] が埋まる
 *
 * out は呼び出し側で用意し、関数が lmax+1 要素へ resize する。
 * 同じ x で次数を走査する用途では、これらの関数はいずれも
 * 漸化式を1回まわすだけで全次数を得るため O(lmax) で済む。
 * スカラを1つずつ取る旧インターフェイスは、次数ごとに漸化式を
 * 登り直すため O(lmax^2) になっていた。
 *
 * 固定の次数で x を走査する用途では、out を呼び出し側でループの外に
 * 置いて使い回すこと。関数内で確保を繰り返さずに済む。
 *
 * 次数は 0 以上に限る。負の次数が必要な場合は反転公式を呼び出し側で使う。
 *
 *     J_{-n}(x) = (-1)^n J_n(x),   Y_{-n}(x) = (-1)^n Y_n(x)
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
 * ThPhaseShift.h の tan(delta_l) の式に k が陽に現れているのは
 * この連鎖律の分である。
 *
 * =========================================================
 *  例外の規約
 * =========================================================
 * [ORIG] 次数が負のとき、および定義域外の x に対して invalid_argument を投げる。
 * [ORIG]
 * [ORIG] 真値が long double の表現範囲 (最大 1.19e4932) を超える場合は
 * [ORIG] overflow_error を投げる。全関数がこの規約に従い、inf や NaN を
 * [ORIG] 黙って返すことはしない。呼び出し元の遠くで NaN が伝播してから
 * [ORIG] 破綻するより、発生した箇所で止める方が原因の特定が容易だからである。
 * [ORIG]
 * [ORIG] 発散しうるのは、原点で発散する y_l と Y_n 、それらの導関数、
 * [ORIG] およびそれらを虚部に持つHankel関数である。
 * [ORIG] J_n と j_l は実引数に対して絶対値が 1 を超えないため発散しない。
 * [ORIG] ただし規約を一様に保つため、これらにも同じ検査を通している。
 * 次数が負のとき、および x < 0 に対して invalid_argument を投げる。
 * ただし sph_bessel_deriv は、x < 0 (-inf を含む) で x -> 0 の極限を返す。
 *
 * x が NaN か +inf のときも invalid_argument を投げる。+inf での極限は 0 だが、
 * 有限の x の公式では計算できない (sin(inf) が NaN になる) ため、
 * NaN と同じく引数の誤りとして扱う。
 *
 * 発散点と、long double の表現範囲 (最大 1.19e4932) を超える値は、
 * 符号付きの inf を返す。
 *   - x = 0 では、Y_n、Y_{n+1/2}、y_l は全次数で -inf、y_l' は全次数で +inf を返す。
 *   - x > 0 で真値が範囲を超えた次数から上は、同じ符号の inf を返す。
 *   - Hankel関数は、これらを虚部に持つので、虚部が inf になる。
 * 範囲より小さい値は IEEE の段階的アンダーフローに従い、最後は 0 になる。
 *
 * 計算の途中で NaN が生じた場合は runtime_error を投げる。
 * NaN を返すと呼び出し元の遠くで初めて破綻し、原因の特定が難しくなるため、
 * 発生した次数と引数を添えて知らせる。
 *
 * 発散しうるのは、原点で発散する y_l と Y_n 、それらの導関数、
 * およびそれらを虚部に持つHankel関数である。
 * J_n と j_l は実引数に対して絶対値が 1 を超えないため発散しない。
 *
 * =========================================================
 *  下降漸化式を通る場合の精度
 * =========================================================
 * j_l と J_n は、次数が引数より大きい領域で下降漸化式 (Miller法) を通る。
 * このとき配列全体が1回の掃引と1つの規格化定数で埋まるため、
 * 各要素の誤差は配列内の最大値に対する相対量として決まる。
 *
 * すなわち絶対精度は配列最大値を基準として保証されるが、
 * 個々の要素の相対精度は、その要素自身が零点に近いところで劣化する。
 * 詳細と実測値は _sph_bessel_downward_all の説明を参照。
 */

class ThBessel
{
public:
    // =========================================================
    // Bessel functions of the first kind: J_n(x)
    // =========================================================

    /*!
     * \brief Bessel functions of the first kind. out[n] = J_n(x), n = 0..nmax
     *
     * J_0, J_1 は x < bessel_series_limit のとき級数展開、
     * x >= bessel_series_limit のとき漸近展開で評価する。
     * そこから先は nmax と x で経路を分ける。
     *
     *   x <  bessel_small_x_threshold : 昇べき級数を次数ごとに直接評価
     *   nmax >= x                     : 下降漸化式 (Miller法) で一括
     *   それ以外                        : 上昇漸化式 J_{n+1} = (2n/x) J_n - J_{n-1}
     *
     * 上昇漸化式が安定なのは x > n の領域に限られる。J_n は3項漸化式の
     * minimal solutionであり、n > x ではdominant solutionである Y_n の
     * 混入で破綻する。たとえば x = 0.01 、n = 6 では符号まで失われる。
     *
     * 微小引数を級数へ回すのは、下降漸化式の1ステップの増大率が 2k/x であり、
     * x <= 1e-248 では1回の再スケールで追随できず inf から NaN へ落ちるためである。
     *
     * nmax >= x で下降漸化式を通る場合、n < x の低次要素の相対精度は
     * その要素自身の零点近傍で劣化する。理由は _sph_bessel_downward_all を参照。
     *
     * \param nmax: 最大次数 (nmax >= 0)
     * \param x:    argument (x >= 0)
     * \param out:  [out] nmax+1 要素に resize され out[n] = J_n(x) が入る
     */
    static void bessel(int nmax, long double x, std::vector<long double> &out)
    {
        if(nmax<0) throw std::invalid_argument("ThBessel::bessel: nmax < 0");
        _check_arg("bessel", x);
        if(x<0.0L) throw std::invalid_argument("ThBessel::bessel: x < 0");
        out.assign(nmax+1, 0.0L);
        if(x==0.0L) { out[0] = 1.0L; return; }  //J_0(0)=1、それ以外は0
        long double J_0, J_1;
        if(x < bessel_series_limit){
            J_0 = _bessel_j0_series(x);
            J_1 = _bessel_j1_series(x);
        }else{
            J_0 = _bessel_asymp(0,x);
            J_1 = _bessel_asymp(1,x);
        }
        out[0] = J_0;
        if(nmax>=1){
            out[1] = J_1;
            if(nmax>=2){
                if(x < bessel_small_x_threshold){
                    for(int n=2; n<=nmax; ++n) out[n] = _bessel_small_x(n,x);
                }else if((long double)nmax >= x){
                    _bessel_downward_all(nmax, x, J_0, J_1, out);
                }else{
                    //raising relation: J_{n+1} = (2n/x) * J_{n} - J_{n-1}
                    long double Jp = J_0, Jc = J_1;
                    for(int n=2; n<=nmax; ++n){
                        const long double J_l = (2.0L*(long double)(n-1)/x) * Jc - Jp;
                        out[n] = J_l;
                        Jp = Jc;
                        Jc = J_l;
                    }
                }
            }
        }
        _check_no_nan("bessel", "n", x, out);
    }

    // =========================================================
    // Bessel functions of the second kind (Neumann function): Y_n(x)
    // =========================================================

    /*!
     * \brief Neumann functions. out[n] = Y_n(x), n = 0..nmax
     *
     * Y_n は3項漸化式の dominant solution であるため、上昇漸化式が全域で安定である。
     * 下降漸化式は使わない。
     *
     * [ORIG] 小さい x では Y_1(x) ~ -2/(pi x) と急増する。真値が long double の
     * [ORIG] 表現範囲を超えると overflow_error を投げる。x = 1e-100 では n = 49 、
     * [ORIG] x = 1e-300 では n = 17 で範囲を超える。
     * 小さい x では Y_1(x) ~ -2/(pi x) と急増する。真値が long double の
     * 表現範囲を超えた次数から上は -inf を返す。x = 1e-100 では n = 49 、
     * x = 1e-300 では n = 17 で範囲を超える。x = 0 では全次数 -inf を返す。
     *
     * \param nmax: 最大次数 (nmax >= 0)
     * [ORIG] \param x:    argument (x > 0)
     * \param x:    argument (x >= 0)
     * \param out:  [out] nmax+1 要素に resize され out[n] = Y_n(x) が入る
     */
    static void neumann(int nmax, long double x, std::vector<long double> &out)
    {
        if(nmax<0) throw std::invalid_argument("ThBessel::neumann: nmax < 0");
        _check_arg("neumann", x);
// [ORIG]         if(x<=0.0L) throw std::invalid_argument("ThBessel::neumann: x <= 0");
        if(x<0.0L) throw std::invalid_argument("ThBessel::neumann: x < 0");
        if(x==0.0L){  //原点で全次数が -inf に発散する
            out.assign(nmax+1, -std::numeric_limits<long double>::infinity());
            return;
        }
        out.assign(nmax+1, 0.0L);

        long double Y_0, Y_1;
        if(x < bessel_series_limit){
            Y_0 = _neumann_y0_series(x);
            Y_1 = _neumann_y1_series(x);
        }else{
            Y_0 = _neumann_asymp(0,x);
            Y_1 = _neumann_asymp(1,x);
        }
        out[0] = Y_0;
        if(nmax>=1){
            out[1] = Y_1;
            //raising relation: Y_{n+1} = (2n/x) * Y_{n} - Y_{n-1}
            long double Yp = Y_0, Yc = Y_1;
            for(int n=2; n<=nmax; ++n){
// [ORIG]                 const long double Y_l = (2.0L*(long double)(n-1)/x) * Yc - Yp;
                //前の要素が inf なら、それを引き継ぐ (-inf - (-inf) の NaN を防ぐ)
                const long double Y_l = std::isinf(Yc) ? Yc : (2.0L*(long double)(n-1)/x) * Yc - Yp;
                out[n] = Y_l;
                Yp = Yc;
                Yc = Y_l;
            }
        }
        _check_no_nan("neumann", "n", x, out);
    }

    // =========================================================
    // Half-integer order Bessel functions: J_{n+1/2}(x)
    // =========================================================

    /*!
     * \brief out[n] = J_{n+1/2}(x) = sqrt(2x/pi) * j_n(x), n = 0..nmax
     *
     * 既知の限界: j_n を経由するため、x > pi/2 (sqrt(2x/pi) > 1) では j_n が先に
     * アンダーフローし、真値より最大 sqrt(2x/pi) 倍早く 0 になる。
     *
     * \param nmax: 最大次数 (nmax >= 0)
     * \param x:    argument (x >= 0)
     * \param out:  [out] nmax+1 要素
     */
    static void bessel_half_int(int nmax, long double x, std::vector<long double> &out)
    {
        if(nmax<0){
            throw std::invalid_argument("ThBessel::bessel_half_int: nmax < 0");
        }
        _check_arg("bessel_half_int", x);
        if(x<0.0L){
            throw std::invalid_argument("ThBessel::bessel_half_int: x < 0");
        }
        if(x==0.0L){
            out.assign((std::size_t)nmax + 1, 0.0L);
        }else{
            sph_bessel(nmax, x, out);
            const long double pi = std::acos(-1.0L);
// [ORIG]             const long double f  = std::sqrt(2.0L*x/pi);
            long double f  = std::sqrt(2.0L*x/pi);
            //2x が long double の範囲を超える x > LDBL_MAX/2 では f が inf になるので、
            //sqrt(2/pi)*sqrt(x) の順で計算し直す (それ以外の x の値は変えない)
            if(std::isinf(f)) f = std::sqrt(2.0L/pi)*std::sqrt(x);
            for(int i=0; i<(int)out.size(); ++i) out[i] *= f;
        }
        _check_no_nan("bessel_half_int", "n", x, out);
    }

    // =========================================================
    // Half-integer order Neumann functions: Y_{n+1/2}(x)
    // =========================================================

    /*!
     * \brief out[n] = Y_{n+1/2}(x) = sqrt(2x/pi) * y_n(x), n = 0..nmax
     *
     * x = 0 では全次数 -inf を返す。
     *
     * x < pi/2 では sqrt(2x/pi) < 1 なので、y_n が long double の範囲を超えても
     * Y_{n+1/2} は表せることがある。y_n が inf になった要素だけを、閉形式
     *   Y_{1/2}(x) = -sqrt(2/(pi x)) cos x
     *   Y_{3/2}(x) = -sqrt(2/(pi x)) (cos x / x + sin x)
     * と上昇漸化式 Y_{l+1/2} = (2l-1)/x Y_{l-1/2} - Y_{l-3/2} で計算し直す。
     * それでも範囲を超えた次数から上は -inf を返す。
     *
     * \param nmax: 最大次数 (nmax >= 0)
     * [ORIG] \param x:    argument (x > 0)
     * \param x:    argument (x >= 0)
     * \param out:  [out] nmax+1 要素
     */
    static void neumann_half_int(int nmax, long double x, std::vector<long double> &out)
    {
        if(nmax<0) throw std::invalid_argument("ThBessel::neumann_half_int: nmax < 0");
        _check_arg("neumann_half_int", x);
// [ORIG]         if(x<=0.0L) throw std::invalid_argument("ThBessel::neumann_half_int: x <= 0");
        if(x<0.0L) throw std::invalid_argument("ThBessel::neumann_half_int: x < 0");
        if(x==0.0L){  //原点で全次数が -inf に発散する
            out.assign(nmax+1, -std::numeric_limits<long double>::infinity());
            return;
        }
        sph_neumann(nmax, x, out);
        const long double pi = std::acos(-1.0L);
        const long double f  = std::sqrt(2.0L*x/pi);
        for(int i=0; i<(int)out.size(); ++i) out[i] *= f;
        //y_n が inf になった要素を計算し直す。inf は高次へ引き継がれるので、
        //inf があれば最高次の要素は inf である。
        if(std::isinf(out[nmax])){
            //sqrt(2/(pi x)) は、2/(pi x) が範囲を超える非正規化数の x でも表せるよう
            //sqrt(2/pi)/sqrt(x) の順で計算する
            const long double g = std::sqrt(2.0L/pi)/std::sqrt(x);
            long double zp = -g*std::cos(x);                  //Y_{1/2}
            long double zc = -g*(std::cos(x)/x + std::sin(x)); //Y_{3/2}
            if(std::isinf(out[0])) out[0] = zp;
            if(nmax>=1 && std::isinf(out[1])) out[1] = zc;
            for(int l=2; l<=nmax; ++l){
                //前の要素が inf なら、それを引き継ぐ (-inf - (-inf) の NaN を防ぐ)
                const long double zl = std::isinf(zc) ? zc : ((2.0L*(long double)l-1.0L)/x)*zc - zp;
                if(std::isinf(out[l])) out[l] = zl;
                zp = zc;
                zc = zl;
            }
        }
        _check_no_nan("neumann_half_int", "n", x, out);
    }

    // =========================================================
    // Hankel functions (integer order): H_n^{(1)}(x), H_n^{(2)}(x)
    // =========================================================

    /*!
     * \brief out[n] = H_n^{(1)}(x) = J_n(x) + i Y_n(x), n = 0..nmax
     *
     * [ORIG] 外向き円筒波を表す。Y_n が原点で発散するため x > 0 が必要。
     * [ORIG] 虚部の Y_n が long double の表現範囲を超える場合は overflow_error を投げる。
     * 外向き円筒波を表す。x = 0 と、Y_n が long double の表現範囲を超える次数では、
     * 虚部が -inf になる (neumann の規約に従う)。
     */
    static void hankel1(int nmax, long double x, std::vector<std::complex<long double> > &out)
    {
        _check_arg("hankel1", x);
        _hankel_impl("hankel1", nmax, x, +1.0L, out);
    }

    /*!
     * \brief out[n] = H_n^{(2)}(x) = J_n(x) - i Y_n(x), n = 0..nmax
     *
     * 内向き円筒波を表す。実引数に対して H^{(2)} = conj(H^{(1)}) である。
     */
    static void hankel2(int nmax, long double x, std::vector<std::complex<long double> > &out)
    {
        _check_arg("hankel2", x);
        _hankel_impl("hankel2", nmax, x, -1.0L, out);
    }

    // =========================================================
    // j_l(x) Spherical Bessel functions
    // =========================================================

    /*!
     * \brief Spherical Bessel functions. out[l] = j_l(x), l = 0..lmax
     *
     * 3つの経路を x と lmax で使い分ける。
     *
     *   x <  small_x_threshold : Taylor展開を次数ごとに直接評価 (桁落ち回避)
     *   lmax >= x              : 下降漸化式 (Miller法) で一括
     *   それ以外               : j_0, j_1 からの上昇漸化式
     *
     * j_l は3項漸化式の minimal solution であるため、上昇漸化式は l > x の
     * 領域で dominant solution である y_l の混入により破綻する。
     * 混入は l が1つ上がるごとに増幅され、たとえば x = 0.2 では l = 6 で
     * 相対誤差 1.7e-2、l = 10 で 4.3e+13 に達する (符号も失われる)。
     *
     * 下降漸化式は配列全体を1回の掃引と1つの規格化で埋める。
     * 得られた out は3項漸化式 j_{l-1} + j_{l+1} = (2l+1)/x j_l を
     * 丸め誤差の範囲で厳密に満たす。次数ごとに個別の掃引を行うと
     * 規格化が独立になるため、この関係は近似的にしか成り立たない。
     *
     * ただし規格化定数が配列全体で1つであるため、絶対精度は配列内の
     * 最大値を基準に保証される一方、個々の要素の相対精度は、その要素が
     * 零点に近いところで劣化する。lmax の指定によって同じ out[l] の値が
     * 変わりうるのはこのためである。詳細と実測値は
     * _sph_bessel_downward_all の説明を参照。
     *
     * \param lmax: 最大次数 (lmax >= 0)
     * \param x:    argument (x >= 0)
     * \param out:  [out] lmax+1 要素
     */
    static void sph_bessel(int lmax, long double x, std::vector<long double> &out)
    {
        if(lmax<0) throw std::invalid_argument("ThBessel::sph_bessel: lmax < 0");
        _check_arg("sph_bessel", x);
        if(x<0.0L) throw std::invalid_argument("ThBessel::sph_bessel: x < 0");
        out.assign(lmax+1, 0.0L);
        if(x<small_x_threshold){
            for(int l=0; l<=lmax; ++l) out[l] = _sph_bessel_small_x(l,x);
        }else if((long double)lmax >= x){
            _sph_bessel_downward_all(lmax, x, out);
        }else{
            //raising relation: j_{l+1} = (2l+1)/x * j_l - j_{l-1}
            long double j0 = std::sin(x)/x;
            out[0] = j0;
            if(lmax>=1){
                long double j1 = std::sin(x)/(x*x) - std::cos(x)/x;
                out[1] = j1;
                for(int l=2; l<=lmax; ++l){
                    const long double jl = ((2.0L*(long double)l - 1.0L)/x)*j1 - j0;
                    out[l] = jl;
                    j0 = j1;
                    j1 = jl;
                }
            }
        }
        _check_no_nan("sph_bessel", "l", x, out);
    }

    // =========================================================
    // y_l(x) Spherical Neumann functions
    // =========================================================

    /*!
     * \brief Spherical Neumann functions. out[l] = y_l(x), l = 0..lmax
     *
     * y_l は dominant solution であるため上昇漸化式が全域で安定である。
     *
     * 小さい x では y_l(x) ~ -(2l-1)!! / x^{l+1} と急増する。
     * [ORIG] 真値が long double の表現範囲を超えると overflow_error を投げる。
     * 真値が long double の表現範囲を超えた次数から上は -inf を返す。
     * x = 0 では全次数 -inf を返す。
     *
     * \param lmax: 最大次数 (lmax >= 0)
     * [ORIG] \param x:     argument (x > 0)
     * \param x:    argument (x >= 0)
     * \param out:  [out] lmax+1 要素
     */
    static void sph_neumann(int lmax, long double x, std::vector<long double> &out)
    {
        if(lmax<0) throw std::invalid_argument("ThBessel::sph_neumann: lmax < 0");
        _check_arg("sph_neumann", x);
// [ORIG]         if(x<=0.0L) throw std::invalid_argument("ThBessel::sph_neumann: x <= 0");
        if(x<0.0L) throw std::invalid_argument("ThBessel::sph_neumann: x < 0");
        if(x==0.0L){  //原点で全次数が -inf に発散する
            out.assign(lmax+1, -std::numeric_limits<long double>::infinity());
            return;
        }
        out.assign(lmax+1, 0.0L);
        long double y_0 = -std::cos(x) / x;
        out[0] = y_0;
        if(lmax>=1){
            long double y_1 = -std::cos(x) / (x*x) - std::sin(x) / x;
            out[1] = y_1;
            //raising relation
            for(int l=2; l<=lmax; ++l){
// [ORIG]                 const long double y_l = (2.0L*(long double)l-1.0L) / x*y_1 - y_0;
                //前の要素が inf なら、それを引き継ぐ (-inf - (-inf) の NaN を防ぐ)
                const long double y_l = std::isinf(y_1) ? y_1 : (2.0L*(long double)l-1.0L) / x*y_1 - y_0;
                out[l] = y_l;
                y_0 = y_1;
                y_1 = y_l;
            }
        }
        _check_no_nan("sph_neumann", "l", x, out);
    }

    // =========================================================
    // Derivatives of the spherical Bessel functions j_l(x)
    // =========================================================

    /*!
     * \brief out[l] = j_l'(x) = d j_l / dx, l = 0..lmax
     *
     * 漸化式: j_0'(x) = -j_1(x),  j_l'(x) = j_{l-1}(x) - (l+1)/x * j_l(x)
     *
     * j_l の表を1回だけ作り、そこから全次数の微分を構成する。
     * 隣り合う2次数を同じ掃引から取るため、次数ごとに独立に j_{l-1} と j_l を
     * 求める場合に生じる規格化の不整合がない。
     *
     * j_l は原点で正則なので x -> 0 の極限値を返せる。
     * [ORIG] 球Neumann側 (sph_neumann_deriv) は y_l が原点で発散するため
     * [ORIG] 同じ扱いができず、例外を投げる。この非対称性は関数の性質の差に由来する。
     * 球Neumann側 (sph_neumann_deriv) は y_l が原点で発散するため
     * 同じ扱いができず、+inf を返す。この非対称性は関数の性質の差に由来する。
     *
     * [ORIG] j_l 自身は絶対値が 1 を超えないが、漸化式の係数 (l+1)/x は
     * [ORIG] 極小の x で発散しうる。x = 1e-4930 では l = 118 でこの係数が
     * [ORIG] long double の範囲を超え、j_l = 0 との積が NaN になる。
     * [ORIG] このため他の関数と同じ overflow_error 検査を通している。
     * j_l 自身は絶対値が 1 を超えないが、漸化式の係数 (l+1)/x は
     * 極小の x で発散しうる。x = 1e-4930 では l = 118 でこの係数が
     * long double の範囲を超える。係数が inf になる次数では、
     * j_l(x) ~ x^l / (2l+1)!! による主要項 j_l'(x) ~ l/(2l+1) j_{l-1}(x) を返す。
     * 係数が inf になるのは x < (l+1)/LDBL_MAX の場合で、そこでの主要項の
     * 相対誤差は O(x^2) である。
     *
     * 返すのは引数微分である。r 微分が必要なら k を掛けること。
     *
     * \param lmax: 最大次数 (lmax >= 0)
     * \param x:    argument
     * \param out:  [out] lmax+1 要素
     */
    static void sph_bessel_deriv(int lmax, long double x, std::vector<long double> &out)
    {
        if(lmax<0){
            throw std::invalid_argument("ThBessel::sph_bessel_deriv: lmax < 0");
        }
        _check_arg("sph_bessel_deriv", x);
        if(x<=0.0L){
            //x->0 の極限: j_0'(0) = 0,  j_1'(0) = 1/3,  j_l'(0) = 0 (l >= 2)
            out.assign(lmax+1, 0.0L);
            if(lmax>=1) out[1] = 1.0L/3.0L;
        }else{
            std::vector<long double> j;
            sph_bessel((lmax>=1) ? lmax : 1, x, j);
            out.assign(lmax+1, 0.0L);
            out[0] = -j[1];
// [ORIG]             for(int l=1; l<=lmax; ++l)
// [ORIG]                 out[l] = j[l-1] - (long double)(l+1)/x*j[l];
            for(int l=1; l<=lmax; ++l){
                const long double c = (long double)(l+1)/x;
                //係数が inf のときは主要項を返す (inf と j_l の積の NaN や inf を防ぐ)
                if(std::isinf(c)) out[l] = (long double)l/(long double)(2*l+1)*j[l-1];
                else              out[l] = j[l-1] - c*j[l];
            }
        }
        _check_no_nan("sph_bessel_deriv", "l", x, out);
    }

    // =========================================================
    // Derivatives of the spherical Neumann functions y_l(x)
    // =========================================================

    /*!
     * \brief out[l] = y_l'(x) = d y_l / dx, l = 0..lmax
     *
     * 漸化式: y_0'(x) = -y_1(x),  y_l'(x) = y_{l-1}(x) - (l+1)/x * y_l(x)
     * 球Bessel関数と同じ形である。
     *
     * [ORIG] y_l は原点で発散するため x <= 0 は受け付けない。
     * [ORIG] sph_neumann と規約を揃えて invalid_argument を投げる。
     * y_l は原点で発散するため、x = 0 では全次数 +inf を返す。
     * x < 0 には、sph_neumann と規約を揃えて invalid_argument を投げる。
     *
     * 小さい x では y_l(x) ~ -(2l-1)!! / x^{l+1},
     * y_l'(x) ~ (l+1)(2l-1)!! / x^{l+2} と急増する。
     * 上昇漸化式は小さい x で第1項が支配するため桁落ちは起きず、
     * 問題になるのは精度ではなくオーバーフローのみである。
     * long double の上限 1.19e4932 に対し l = 4 の導関数が発散するのは
     * x < 1e-822 程度であり、通常の利用では到達しない。
     * [ORIG] 以下の isfinite 検査は、大きな l と極小 x の誤用に対する保険であり、
     * [ORIG] inf や NaN を黙って返して呼び出し元の遠くで破綻させないためのものである。
     * 真値が範囲を超えた次数から上は +inf を返す。y_l が -inf の要素は、
     * y_l' = -y_l (+inf) とする (y_{l-1} も -inf のときの -inf - (-inf) の NaN を防ぐ)。
     *
     * 返すのは引数微分である。r 微分が必要なら k を掛けること。
     *
     * \param lmax: 最大次数 (lmax >= 0)
     * [ORIG] \param x:    argument (x > 0)
     * \param x:    argument (x >= 0)
     * \param out:  [out] lmax+1 要素
     */
    static void sph_neumann_deriv(int lmax, long double x, std::vector<long double> &out)
    {
        if(lmax<0){
            throw std::invalid_argument("ThBessel::sph_neumann_deriv: lmax < 0");
        }
        _check_arg("sph_neumann_deriv", x);
// [ORIG]         if(x<=0.0L){
// [ORIG]             throw std::invalid_argument("ThBessel::sph_neumann_deriv: x <= 0");
// [ORIG]         }
        if(x<0.0L){
            throw std::invalid_argument("ThBessel::sph_neumann_deriv: x < 0");
        }
        if(x==0.0L){  //原点で全次数が +inf に発散する
            out.assign(lmax+1, std::numeric_limits<long double>::infinity());
            return;
        }
        std::vector<long double> y;
        sph_neumann(((lmax>=1) ? lmax : 1), x, y);
        out.assign(lmax+1, 0.0L);
        out[0] = -y[1];
// [ORIG]         for(int l=1; l<=lmax; ++l)
// [ORIG]             out[l] = y[l-1] - (long double)(l+1)/x*y[l];
        for(int l=1; l<=lmax; ++l)
            out[l] = std::isinf(y[l]) ? -y[l] : y[l-1] - (long double)(l+1)/x*y[l];
        _check_no_nan("sph_neumann_deriv", "l", x, out);
    }

    // =========================================================
    // Spherical Hankel functions: h_l^{(1)}(x), h_l^{(2)}(x)
    // =========================================================

    /*!
     * \brief out[l] = h_l^{(1)}(x) = j_l(x) + i y_l(x), l = 0..lmax
     *
     * 遠方で exp(ikr)/r の外向き球面波に漸近する。
     * Photoionization.tex の RadialWaveFunc_4 で
     * R_l^out = A_l h_l^{(1)}(kr) + B_l h_l^{(2)}(kr) として使う形である。
     *
     * 閉形式の例:
     *   h_0^{(1)}(x) = -i exp(ix) / x
     *   h_1^{(1)}(x) = -exp(ix)/x * (1 + i/x)
     */
    static void sph_hankel1(int lmax, long double x, std::vector<std::complex<long double> > &out)
    {
        _check_arg("sph_hankel1", x);
        _sph_hankel_impl("sph_hankel1", lmax, x, +1.0L, false, out);
    }

    /*!
     * \brief out[l] = h_l^{(2)}(x) = j_l(x) - i y_l(x), l = 0..lmax
     *
     * 実引数に対して h^{(2)} = conj(h^{(1)}) が厳密に成り立つ。
     */
    static void sph_hankel2(int lmax, long double x, std::vector<std::complex<long double> > &out)
    {
        _check_arg("sph_hankel2", x);
        _sph_hankel_impl("sph_hankel2", lmax, x, -1.0L, false, out);
    }

    /*!
     * \brief out[l] = h_l^{(1)'}(x) = j_l'(x) + i y_l'(x), l = 0..lmax
     *
     * 返すのは x 微分である. x=kr の r 微分が必要なら k を掛けること。
     */
    static void sph_hankel1_deriv(int lmax, long double x, std::vector<std::complex<long double> > &out)
    {
        _check_arg("sph_hankel1_deriv", x);
        _sph_hankel_impl("sph_hankel1_deriv", lmax, x, +1.0L, true, out);
    }

    /*!
     * \brief out[l] = h_l^{(2)'}(x) = j_l'(x) - i y_l'(x), l = 0..lmax
     *
     * 実引数に対して h^{(2)'} = conj(h^{(1)'}) が厳密に成り立つ。
     */
    static void sph_hankel2_deriv(int lmax, long double x, std::vector<std::complex<long double> > &out)
    {
        _check_arg("sph_hankel2_deriv", x);
        _sph_hankel_impl("sph_hankel2_deriv", lmax, x, -1.0L, true, out);
    }




private:
    //--- Threshold, Constants ---
    //Spherical Bessel: x < 0.1 でTaylor展開 (桁落ち回避)
    static constexpr long double small_x_threshold = 0.1L;
    //Bessel: x < 15 で級数、 x >= 15 で漸近展開
    //long double の有効桁(~19桁)で13桁以上の精度が保証
    static constexpr long double bessel_series_limit = 15.0L;
    //Bessel: n >= 2 かつ x < 0.1 で昇べき級数を直接評価 (下降漸化式の破綻回避)
    static constexpr long double bessel_small_x_threshold = 0.1L;
    //Euler-Mascheroni 定数 \gamma_E = -\Gamma'(1)。実体は PhysicalConst.h にある
    static constexpr long double euler_mascheroni_cnst = cnst::euler_mascheroni;
// [ORIG]     static constexpr long double euler_mascheroni_cnst =
// [ORIG]         0.5772156649015328606065120900824024310421593359L;

    //例外メッセージ用の指数表記。std::to_string は小数6桁固定のため、
    //極小の x が 0.000000 になってしまう。
    static std::string _fmt_exp(long double x)
    {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.6Le", x);
        return std::string(buf);
    }

    // =========================================================
// [ORIG]     // 非有限値の検査
    // 引数と出力の検査
    // =========================================================

    /*!
     * \brief x が NaN か +inf なら invalid_argument を投げる。
     *
     * -inf は各関数の x < 0 の検査で扱う。
     *
     * \param fn:  関数名 (メッセージ用)
     */
    static void _check_arg(const char *fn, long double x)
    {
        if(std::isnan(x) || (std::isinf(x) && x>0.0L)){
            throw std::invalid_argument(std::string("ThBessel::")+fn+": x is NaN or +inf");
        }
    }

// [ORIG]     /*!
// [ORIG]      * \brief out に非有限値が含まれていれば overflow_error を投げる。
// [ORIG]      *
// [ORIG]      * 真値が long double の表現範囲を超えた場合、値を返す手段がない。
// [ORIG]      * inf や NaN を返すと呼び出し元の遠くで初めて破綻し、原因の特定が
// [ORIG]      * 難しくなるため、発生した次数と引数を添えて例外で知らせる。
// [ORIG]      *
// [ORIG]      * \param fn:  関数名 (メッセージ用)
// [ORIG]      * \param idx: 次数の記号 "n" または "l" (メッセージ用)
// [ORIG]      */
// [ORIG]     static void _check_finite(const char *fn, const char *idx, long double x, const std::vector<long double> &out)
// [ORIG]     {
// [ORIG]         for(std::size_t i=0; i<out.size(); ++i){
// [ORIG]             if(!std::isfinite(out[i])){
// [ORIG]                 throw std::overflow_error(
// [ORIG]                     std::string("ThBessel::")+fn+": overflow at "+idx+"="+std::to_string(i)+", x="+_fmt_exp(x));
// [ORIG]             }
// [ORIG]         }
// [ORIG]     }
// [ORIG]
// [ORIG]     static void _check_finite(const char *fn, const char *idx, long double x, const std::vector<std::complex<long double> > &out)
// [ORIG]     {
// [ORIG]         for(std::size_t i=0; i<out.size(); ++i){
// [ORIG]             if(!std::isfinite(out[i].real()) || !std::isfinite(out[i].imag())){
// [ORIG]                 throw std::overflow_error(
// [ORIG]                     std::string("ThBessel::")+fn+": overflow at "+idx+"="+std::to_string(i)+", x="+_fmt_exp(x));
// [ORIG]             }
// [ORIG]         }
// [ORIG]     }

    /*!
     * \brief out に NaN が含まれていれば runtime_error を投げる。
     *
     * 発散点の ±inf と、範囲を超えた値の符号付きの inf は、値として返す
     * (クラスの説明の例外の規約を参照)。NaN は値が定まらなかったことを表す。
     * NaN を返すと呼び出し元の遠くで初めて破綻し、原因の特定が難しくなるため、
     * 発生した次数と引数を添えて例外で知らせる。
     *
     * \param fn:  関数名 (メッセージ用)
     * \param idx: 次数の記号 "n" または "l" (メッセージ用)
     */
    static void _check_no_nan(const char *fn, const char *idx, long double x, const std::vector<long double> &out)
    {
        for(int i=0; i<(int)out.size(); ++i){
            if(std::isnan(out[i])){
                throw std::runtime_error(
                    std::string("ThBessel::")+fn+": NaN at "+idx+"="+std::to_string(i)+", x="+_fmt_exp(x));
            }
        }
    }

    static void _check_no_nan(const char *fn, const char *idx, long double x, const std::vector<std::complex<long double> > &out)
    {
        for(int i=0; i<(int)out.size(); ++i){
            if(std::isnan(out[i].real()) || std::isnan(out[i].imag())){
                throw std::runtime_error(
                    std::string("ThBessel::")+fn+": NaN at "+idx+"="+std::to_string(i)+", x="+_fmt_exp(x));
            }
        }
    }

    // =========================================================
    // Hankel: 共通実装 (sign = +1 で第1種、-1 で第2種)
    // =========================================================

    static void _hankel_impl(
        const char *fn,
        int nmax,
        long double x,
        long double sign,
        std::vector<std::complex<long double>> &out)
    {
        std::vector<long double> J, Y;
        bessel(nmax, x, J);
        neumann(nmax, x, Y);
        out.assign(nmax+1, std::complex<long double>(0.0L, 0.0L));
        for(int i=0; i<(int)out.size(); ++i)
            out[i] = std::complex<long double>(J[i], sign*Y[i]);
        _check_no_nan(fn, "n", x, out);
    }

    static void _sph_hankel_impl(
        const char *fn,
        int lmax,
        long double x,
        long double sign,
        bool deriv,
        std::vector<std::complex<long double>> &out)
    {
        std::vector<long double> j, y;
        if(deriv){ sph_bessel_deriv(lmax, x, j); sph_neumann_deriv(lmax, x, y); }
        else     { sph_bessel      (lmax, x, j); sph_neumann      (lmax, x, y); }
        out.assign(lmax+1, std::complex<long double>(0.0L, 0.0L));
        for(int i=0; i<(int)out.size(); ++i)
            out[i] = std::complex<long double>(j[i], sign*y[i]);
        _check_no_nan(fn, "l", x, out);
    }

    // =========================================================
    // Spherical Bessel functions: Private helper
    // =========================================================

    //--- Taylor 展開 (x が小さいとき) ---
    //j_l(x) = x^l / (2l+1)!! * \sum_{k=0}^{N} (-x^2/2)^k / (k! * prod_{i=1}^{k}(2l+2i+1))
    //x < 0.1 において30項いないで 10e-20 精度まで収束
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

    /*!
     * \brief 下降漸化式 (Miller法) で j_0 .. j_lmax を一括に求める。
     *
     * j_{n-1}(x) = (2n+1)/x * j_n(x) - j_{n+1}(x)
     *
     * 十分高い次数 lstart から j_{lstart+1} = 0, j_{lstart} = 任意の微小値
     * として下降させる。下降方向ではminimal solutionである j が相対的に
     * 増大するため、初期値に含まれる y 成分は減衰し、真の j に比例した
     * 数列へ収束する。最後に既知の j_0 または j_1 で規格化して絶対値を定める。
     *
     * 規格化には j_0 = sin(x)/x と j_1 = sin(x)/x^2 - cos(x)/x のうち
     * 絶対値の大きい方を使う。x が pi の整数倍の近傍では j_0 が0に近づき、
     * 比が悪条件になるためである。スケールは全体に掛かるだけなので、
     * 計算途中の値の大小で選んでよい。
     *
     * 開始次数は lmax + 25 + sqrt(40 lmax) + x とした。下降のたびに y 成分が
     * およそ (2n+1)/x 倍で減衰するため、この余裕があればlong doubleの
     * 精度では初期値の影響が完全に消える。
     *
     * ---- 精度の契約 ----
     * 規格化定数 scale は配列全体で1つである。掃引の各要素はこの1つの定数で
     * 一斉に較正されるため、誤差は配列内の最大値 max_l |j_l(x)| に対する
     * 相対量として決まる。すなわち保証されるのは配列最大値を基準とした
     * 絶対精度であり、個々の要素の相対精度ではない。
     *
     * したがって out[l] は、j_l(x) 自身が零点に近いところで相対精度を失う。
     * 実測 (x = pi は j_0 の零点、真値 j_0(pi) = -1.725561e-20):
     *
     *   lmax = 30 を指定  out[0] = -2.009866e-20   相対差 1.65e-01
     *   lmax = 0  を指定  out[0] = -1.725561e-20   相対差 0
     *
     * lmax = 0 では lmax < x となり上昇経路 (閉形式 sin(x)/x) を通るため、
     * 同じ out[0] でも lmax の指定によって値が変わる。
     * 零点から離れれば劣化は急速に収まり、x = pi + d の相対差は
     * d = 1e-9 で 8.2e-11 、1e-6 で 3.2e-14 、1e-3 で 4.9e-17 である。
     *
     * 低次の要素を零点近傍で相対精度よく必要とする場合は、その次数までを
     * lmax に指定して別に呼ぶこと。
     *
     * この性質はMiller法に固有であり、回避するには低次側を上昇経路で
     * 別に埋める必要がある。そうすると配列全体で3項漸化式が厳密に
     * 成り立つという性質 (sph_bessel の説明を参照) が接続点で崩れる。
     */
    static void _sph_bessel_downward_all(int lmax, long double x, std::vector<long double> &out)
    {
        const int lstart = lmax + 25 + (int)std::sqrt(40.0*(double)(lmax>0?lmax:1)) + (int)x;
        long double jnp1 = 0.0L;        // j_{n+1}
        long double jn   = 1.0e-280L;   // j_n  (n = lstart、スケールは任意)
        long double j0s  = 0.0L;        // j_0 (スケール込み)
        long double j1s  = 0.0L;        // j_1 (スケール込み)
        for(int n = lstart; n >= 1; --n){
            const long double jnm1 = (2.0L*(long double)n + 1.0L)/x*jn - jnp1;
            jnp1 = jn;
            jn   = jnm1;                // ここで jn = j_{n-1}
            const int idx = n - 1;
            if(idx <= lmax) out[idx] = jn;
            if(idx == 1) j1s = jn;
            if(idx == 0) j0s = jn;
            //オーバーフロー回避のための再スケール (比には影響しない)
            if(std::fabs(jn) > 1.0e250L){
                jn *= 1.0e-250L;  jnp1 *= 1.0e-250L;
                j1s *= 1.0e-250L; j0s  *= 1.0e-250L;
                for(int i=0; i<(int)out.size(); ++i) out[i] *= 1.0e-250L;
            }
        }
        const long double j0t = std::sin(x)/x;
        const long double j1t = std::sin(x)/(x*x) - std::cos(x)/x;
        long double scale;
        if(std::fabs(j0s) >= std::fabs(j1s)) scale = j0t / j0s;
        else                                 scale = j1t / j1s;
        for(int i=0; i<(int)out.size(); ++i) out[i] *= scale;
    }

    //--------------------------------------------------------
    // Bessel functions: Series expansion (Small x)
    //--------------------------------------------------------

    /*!
     * \brief 微小引数での J_n(x) を昇べき級数で直接評価する。
     *
     * J_n(x) = sum_{k=0}^{inf} (-1)^k / (k! (n+k)!) * (x/2)^{2k+n}
     *
     * 先頭項 (x/2)^n / n! は逐次に積んで作る。n! を陽に作らないため、
     * 大きな n でも中間結果が桁あふれしない。真値がアンダーフローする
     * 領域では先頭項が 0 になり、そのまま 0 を返す。
     * x が小さいほど交代級数の打ち切りが早く、桁落ちも生じない。
     */
    static long double _bessel_small_x(int n, long double x)
    {
        //(x/2)^n / n!
        long double term = 1.0L;
        for(int i=1; i<=n; ++i) term *= (0.5L*x) / (long double)i;
        long double sum = term;
        const long double coeff = -0.25L*x*x;
        for(int k=0; k<80; ++k){
            term *= coeff / ( (long double)(k+1) * (long double)(n+k+1) );
            sum += term;
            if(std::fabs(term) < std::fabs(sum)*1.0e-21L) break;
        }
        return sum;
    }

    /*!
     * \brief 下降漸化式 (Miller法) で J_0 .. J_nmax を一括に求める。
     *
     * J_{n-1}(x) = (2n/x) J_n(x) - J_{n+1}(x)
     *
     * 球Bessel関数と同じ理由で、上昇漸化式は n > x で破綻する。
     * 規格化には呼び出し側が既に得ている J_0, J_1 のうち絶対値の大きい方を使う。
     *
     * 精度の契約は _sph_bessel_downward_all と同じである。
     * 規格化定数が配列で1つであるため、絶対精度は配列最大値を基準に
     * 保証されるが、個々の要素の相対精度はその要素の零点近傍で劣化する。
     */
    static void _bessel_downward_all(int nmax, long double x, long double J0t, long double J1t, std::vector<long double> &out)
    {
        const int nstart = nmax + 25 + (int)std::sqrt(40.0*(double)(nmax>0?nmax:1)) + (int)x;
        long double Jnp1 = 0.0L;
        long double Jn   = 1.0e-280L;
        long double J0s  = 0.0L;
        long double J1s  = 0.0L;
        for(int k = nstart; k >= 1; --k){
            const long double Jnm1 = (2.0L*(long double)k/x)*Jn - Jnp1;
            Jnp1 = Jn;
            Jn   = Jnm1;
            const int idx = k - 1;
            if(idx <= nmax) out[idx] = Jn;
            if(idx == 1) J1s = Jn;
            if(idx == 0) J0s = Jn;
            if(std::fabs(Jn) > 1.0e250L){
                Jn *= 1.0e-250L;  Jnp1 *= 1.0e-250L;
                J1s *= 1.0e-250L; J0s  *= 1.0e-250L;
                for(int i=0; i<(int)out.size(); ++i) out[i] *= 1.0e-250L;
            }
        }
        long double scale;
        if(std::fabs(J0s) >= std::fabs(J1s)) scale = J0t / J0s;
        else                                 scale = J1t / J1s;
        for(int i=0; i<(int)out.size(); ++i) out[i] *= scale;
    }

    //J_0(x) = sum_{k=0}^{\infty} (-1)^k (x/2)^{2k} / (k!)^2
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
// [ORIG]         return (2.0L/pi)*(J0*(std::log(0.5L*x) + euler_mascheroni_cnst) + corr);
        //x が最小の非正規化数のときは 0.5L*x が 0 に丸まり、log が -inf になる。
        //そのときだけ log(x) - log(2) を使う (それ以外の x の値は変えない)
        const long double xh = 0.5L*x;
        const long double lg = (xh==0.0L) ? std::log(x) - std::log(2.0L) : std::log(xh);
        return (2.0L/pi)*(J0*(lg + euler_mascheroni_cnst) + corr);
    }

    // 導出: DLMF 10.8.2 より
    //   Y_1(x) = -2/(pi*x) + (2/pi) ln(x/2) J_1(x)
    //            - (1/pi)(x/2) sum_k [psi(k+1)+psi(k+2)]/(k!(k+1)!) (-x^2/4)^k
    // psi(k+1) = -gamma_E + H_k, psi(k+2) = -gamma_E + H_{k+1}
    // を代入して整理。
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
// [ORIG]         long double ret = (2.0L/pi)*(J1*(std::log(xh)+euler_mascheroni_cnst) - 1.0L/x) - corr/pi;
        //1/x が inf になる x < 1/LDBL_MAX (8.4e-4933) でも、主要項 -2/(pi x) は
        //x > 2/(pi LDBL_MAX) (5.4e-4933) なら表せる。1/x が inf のときは主要項を返す
        //(残りの項は 1e-4928 程度で、主要項に比べて無視できる)。
        const long double inv_x = 1.0L/x;
        if(std::isinf(inv_x)) return -(2.0L/pi)/x;
        long double ret = (2.0L/pi)*(J1*(std::log(xh)+euler_mascheroni_cnst) - inv_x) - corr/pi;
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
     */
    static void _bessel_pq(int n, long double x, long double &P_out, long double &Q_out)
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
