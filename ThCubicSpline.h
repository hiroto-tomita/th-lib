#ifndef TH_CUBIC_SPLINE_H
#define TH_CUBIC_SPLINE_H

/*!
 * \file ThCubicSpline.h
 * [ORIG]  * \brief 数表から3次スプライン補間関数を作る。自然境界条件と固定境界条件。
 * [ORIG] S2dで端点条件を4種に広げたが \brief が2種のままであった。
 * \brief 数表から3次スプライン補間関数を作る。自然・固定・not-a-knot・周期の4種の端点条件。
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
 * 外し、三重対角の右辺2本に帰着させる。行列は2本で共通なので前進消去は1回で
 * よく、除算の回数は 4n から 3n に下がる。
 * [ORIG]  * 外し、三重対角の求解2回に帰着させる。u = (gamma, 0, ..., 0, alpha)、
 * [ORIG] 求解2回とは書いていたが、実装は分解も2回行っていた。
 * u = (gamma, 0, ..., 0, alpha)、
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
 *  1階微分
 * =========================================================
 * 上の S を x で微分する。dA/dx = -1/h_j、dB/dx = +1/h_j なので
 *
 *     S' = (y_{j+1} - y_j)/h_j
 *          + (h_j/6) [ -(3A^2 - 1) m_j + (3B^2 - 1) m_{j+1} ]
 *
 * になる。係数の h^2/6 に 1/h が掛かって h/6 へ1次下がる。第1項は区間の
 * 平均傾きであり、m を0に置けば折れ線の傾きに戻る。
 *
 * EvalDeriv が返すのは片側極限である。_find_interval が返すのは x_j <= x を
 * 満たす最大の j (n-2 で頭打ち) なので、内点 x_i (i <= n-2) では区間 i すなわち
 * 右側極限、x_{n-1} では区間 n-2 すなわち左側極限になる。S' は節点で連続なので
 * 両者の差は丸めの水準にとどまるが、評価する式は同じではない。
 *
 * S^(k) の収束次数は 4-k である。S が O(h^4)、S' が O(h^3)、S'' が O(h^2) で、
 * S''' は節点で不連続になる。S' を中心差分で代用すると、打ち切りと丸めの釣り
 * 合いから相対 eps^(2/3) = 2.3e-13 の床が加わる。加えて定義域の端では中心差分
 * が取れず、評価が2回になって区間索引も2回走る。閉形式を持つ意味はここにある。
 *
 * =========================================================
 *  区間の索引
 * =========================================================
 * x の属する区間 [x_j, x_{j+1}] を探す。既定は二分探索で O(log n) である。
 * 節点が等間隔とみなせる場合は、候補 k = floor((x - x_0)/hbar) を作ってから
 * x_k と x_{k+1} との比較で補正する O(1) の経路を通る。
 *
 * 等間隔かどうかの判定は Build* の中で1回だけ行い、結果を保持する。判定は
 * hbar = (x_{n-1} - x_0)/(n-1) として (n-1) max_i |h_i - hbar| <= hbar/2 とする。
 * 左辺は節点位置 x_i が等間隔位置 x_0 + i hbar からずれうる量の上界であり、
 * この条件下で候補の誤差は高々1区間に収まる。走査は in_x の検証ループが兼ねる。
 *
 * hbar または 1/hbar が非有限になる数表は等間隔とみなさず、二分探索へ落とす。
 * in_x の要素がすべて有限でも、差と逆数はオーバーフローしうるためである。
 * 詳細は _uniform_step のdocにある。
 *
 * 補正はwhileループなので、判定が甘くても返る区間は二分探索と同じである。
 * 判定は補正の歩数を縛るためだけにあり、正しさは判定に依存しない。
 * 返すのは x_j <= x を満たす最大の j (ただし n-2 で頭打ち) であり、二分探索と
 * 同じ規約である。
 *
 * ln r 等間隔グリッド上の RK4 は1ステップあたり4回の評価を行うため、この経路が
 * 主要な呼び出し元になる。
 *
 * =========================================================
 *  例外の規約
 * =========================================================
 * 定義域外と契約違反は std::invalid_argument を送出する。無言で外挿しない。
 * 検査するのは、節点数が下限未満 (自然と固定は2、not-a-knot と周期は4)、
 * in_x と in_y のサイズ不一致、in_x に非有限値があること、in_x が狭義単調増加で
 * ないこと、in_y に非有限値があること、周期境界条件で y_0 != y_{n-1} であること、
 * 構築前の Eval と EvalDeriv の呼び出し、x が [x_0, x_{n-1}] の外にあること
 * (NaN を含む) である。加えて、前進消去の分母が0になった場合も送出する。
 * 自然・固定・周期では優対角性により到達しない。
 *
 * Eval と EvalDeriv は同じ検査を _locate で共有する。定義域の規約を2箇所に
 * 分けない。メッセージの関数名だけが呼び出し側から渡る。
 *
 * [ORIG]  * 構築前の Eval の呼び出し、x が [x_0, x_{n-1}] の外にあること (NaN を含む) である。
 * [ORIG]  * 加えて、前進消去の分母が0になった場合も送出する。自然・固定・周期では
 * [ORIG]  * 優対角性により到達しない。
 * [ORIG] S2c で EvalDeriv を追加し、同じ契約を負わせた。
 *
 * in_x と in_y の有限性は、いずれも全要素を std::isfinite で検査する。in_y 側は
 * 周期性の検査 y_0 == y_{n-1} とは独立であり、NaN が周期性の検査で偶然弾かれること
 * (NaN 同士の比較が偽になること) に依存しない。
 *
 * 要素の有限性を検査しても、そこから作られる量の有限性は保証されない。等間隔判定
 * が使う hbar と 1/hbar はいずれもオーバーフローしうるので、_uniform_step が別に
 * 確かめる。契約違反ではないので送出はせず、二分探索へ落とす。
 *
 * [ORIG]  * 検査するのは、節点数が下限未満 (自然と固定は2、not-a-knot と周期は4)、
 * [ORIG]  * in_x と in_y のサイズ不一致、in_x が狭義単調増加でないこと、in_y に非有限値が
 * [ORIG]  * あること、周期境界条件で y_0 != y_{n-1} であること、構築前の Eval の呼び出し、
 * [ORIG]  * x が [x_0, x_{n-1}] の外にあること (NaN を含む) である。
 * [ORIG]  *
 * [ORIG]  * in_y の有限性は全要素を std::isfinite で検査する。周期性の検査 y_0 == y_{n-1}
 * [ORIG]  * とは独立した検査であり、NaN が周期性の検査で偶然弾かれること (NaN 同士の比較が
 * [ORIG]  * 偽になること) に依存しない。in_x の NaN は狭義単調増加の検査が弾く。
 * [ORIG] S2b-2 で in_x の有限性を明示的に検査する形へ改めた。NaN を含む in_x は
 * [ORIG] 従来 in_x is not strictly increasing を送出していたが、メッセージが変わる。
 *
 * [ORIG]  * 検査するのは、節点数が下限未満 (自然と固定は2、not-a-knot と周期は4)、
 * [ORIG]  * in_x と in_y のサイズ不一致、in_x が狭義単調増加でないこと、周期境界条件で
 * [ORIG]  * y_0 != y_{n-1} であること、構築前の Eval の呼び出し、x が [x_0, x_{n-1}] の
 * [ORIG]  * 外にあること (NaN を含む) である。
 * [ORIG]  *
 * [ORIG]  * in_y の値が有限であることは検査しない。Inf や NaN を渡した場合、それらは
 * [ORIG]  * 右辺を通って m_i 全体に伝播する。呼び出し側の責務とする。
 * [ORIG] S2eで有限性の検査を追加し、周期性の検査から分離した。
 *
 * [ORIG]  * 検査するのは、節点数が2未満、in_x と in_y のサイズ不一致、in_x が狭義単調
 * [ORIG]  * 増加でないこと、構築前の Eval の呼び出し、x が [x_0, x_{n-1}] の外にあること
 * [ORIG]  * (NaN を含む) である。
 *
 * =========================================================
 *  状態とスレッド安全性
 * =========================================================
 * 数表と2階微分をインスタンスが保持する。呼び出し側が3本のベクタを同期させる
 * 責任を負わない。Build* を終えたインスタンスは const であり、複数スレッドから
 * 同時に Eval してよい。Build* 中の共有は不可である。
 *
 * 3本のメンバはまとめて差し替える。Build* が例外を送出した場合、インスタンスは
 * 呼び出し前の状態のまま (未構築なら未構築、構築済みなら前の数表のまま) である。
 * 等間隔の判定結果 uniform_ と inv_h_ も、3本の差し替えと同じ場所で更新する。
 *
 * [ORIG]  * 責任を負わない。Build を終えたインスタンスは const であり、複数スレッドから
 * [ORIG]  * 同時に Eval してよい。Build 中の共有は不可である。
 * [ORIG] Build は S2d で BuildNatural へ改名済みであり、この名前の関数は存在しない。
 *
 * =========================================================
 *  ここに無いもの
 * =========================================================
 * 2階微分と3階微分の任意点評価は持たない。節点での2階微分は SecondDeriv が
 * 返す。S'' は O(h^2)、S''' は節点で不連続なので、これらを要する経路が出た
 * 場合はスプラインの次数を上げる話になる。
 *
 * [ORIG]  * 1階微分 S'(x) の評価は持たない。S2c で追加する。
 * [ORIG] S2c で EvalDeriv を追加した。
 *
 * [ORIG]  * 等間隔格子に対する O(1) の区間索引と、1階微分 S'(x) の評価は持たない。
 * [ORIG]  * 前者は S2b、後者は S2c で追加する。現状の索引は毎回の二分探索である。
 * [ORIG] S2b で O(1) の区間索引を追加した。
 */

#include <cmath>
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
    bool uniform_;               //!< 節点が等間隔とみなせるか。Build* で1回だけ判定する
    long double inv_h_;          //!< 等間隔とみなせる場合の 1/hbar。それ以外では0

public:
    ThCubicSpline() : uniform_(false), inv_h_(0.0L) {}
    // [ORIG]     ThCubicSpline() {}
    // [ORIG] uniform_ と inv_h_ を S2b で追加した。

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
        const std::size_t j = _locate("Eval", x);
        const long double h = x_[j+1] - x_[j];
        const long double A = (x_[j+1] - x) / h;
        const long double B = 1.0L - A;
        return A*y_[j] + B*y_[j+1]
             + ((A*A*A - A)*m_[j] + (B*B*B - B)*m_[j+1]) * (h*h) / 6.0L;
    }

    // [ORIG]         if(!IsReady()){
    // [ORIG]             throw std::invalid_argument("ThCubicSpline::Eval: not built");
    // [ORIG]         }
    // [ORIG]         if(!(x >= x_.front() && x <= x_.back())){
    // [ORIG]             throw std::invalid_argument("ThCubicSpline::Eval: x is out of range");
    // [ORIG]         }
    // [ORIG]         const std::size_t j = _find_interval(x);
    // [ORIG] EvalDeriv が同じガードと索引を要するので _locate へ括り出した。
    // [ORIG] 生成される例外メッセージと算術の3行は変えていない。

    /*!
     * \brief S'(x) を返す。定義域外は std::invalid_argument。
     *
     * 節点では片側極限を返す。内点 x_i (i <= n-2) は右側極限、x_{n-1} は左側極限
     * である。式の導出と片側極限の規約はファイル冒頭の 1階微分 の節にある。
     *
     * A は Eval と同じく1回の除算で作り B = 1 - A とする。A + B が1からずれると
     * 節点での係数 (A = 1 で 3A^2-1 = 2、B = 0 で 3B^2-1 = -1) が厳密でなくなる。
     */
    long double EvalDeriv(long double x) const
    {
        const std::size_t j = _locate("EvalDeriv", x);
        const long double h = x_[j+1] - x_[j];
        const long double A = (x_[j+1] - x) / h;
        const long double B = 1.0L - A;
        return (y_[j+1] - y_[j]) / h
             + (h / 6.0L) * (-(3.0L*A*A - 1.0L)*m_[j] + (3.0L*B*B - 1.0L)*m_[j+1]);
    }

    //! x が定義域 [x_0, x_{n-1}] にあるか。構築前は false。
    bool IsInRange(long double x) const
    {
        if(!IsReady()) { return false; }
        return (x >= x_.front() && x <= x_.back());
    }

    //! 構築済みか。節点が2点以上あることをもって判定する。
    bool IsReady() const { return x_.size() >= 2; }

    /*!
     * \brief 節点が等間隔とみなされ、O(1) の区間索引を使うか。構築前は false。
     *
     * 返る区間はこの値によらず同一である。索引の経路を外から観測するために置く。
     */
    bool IsUniformGrid() const { return uniform_; }

    /*!
     * \brief O(1) 索引が仮定する刻み hbar。等間隔とみなされない場合は0。
     *
     * 候補 k = floor((x - x_0)/hbar) の作り方を外から確かめるために置く。
     * この値が (x_{n-1} - x_0)/(n-1) から外れると、補正が正しい区間へ walk する
     * ため結果は変わらないが、歩数が O(n) に伸びて索引の意味が失われる。
     */
    long double UniformStep() const { return uniform_ ? (1.0L / inv_h_) : 0.0L; }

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
    /*!
     * \brief 構築済みと定義域を検査してから区間の索引を返す。
     *
     * Eval と EvalDeriv が共有する。who は例外メッセージに入れる関数名である。
     * std::string の構築は送出の枝でしか起きないので、通常経路に割り当ては無い。
     *
     * 定義域の判定を否定形で書くのは、x が NaN のときに安全側 (送出) へ落とす
     * ためである。IEEE754 の比較は less / equal / greater / unordered の4値で
     * あり、NaN は任意の値と unordered になるので、肯定形では素通りする。
     */
    std::size_t _locate(const char *who, long double x) const
    {
        if(!IsReady()){
            throw std::invalid_argument(
                std::string("ThCubicSpline::") + who + ": not built");
        }
        if(!(x >= x_.front() && x <= x_.back())){
            throw std::invalid_argument(
                std::string("ThCubicSpline::") + who + ": x is out of range");
        }
        return _find_interval(x);
    }

    /*!
     * \brief x_[j] <= x <= x_[j+1] を満たす j を返す。0 <= j <= n-2。
     *
     * 返すのは x_[j] <= x を満たす最大の j (ただし n-2 で頭打ち) である。
     * 等間隔とみなせる場合は候補 k = floor((x - x_0)/hbar) を作ってから、
     * x_[k] と x_[k+1] との比較で補正する。それ以外は二分探索である。
     *
     * 補正はwhileループなので、_is_uniform の判定が甘くても返る区間は変わらない。
     * 判定は補正の歩数を縛るためだけにあり、正しさは判定に依存しない。
     */
    std::size_t _find_interval(long double x) const
    {
        const std::size_t jmax = x_.size() - 2;
        if(uniform_){
            const long double t = (x - x_[0]) * inv_h_;
            // 否定形で書く。IEEE754 の比較は less / equal / greater / unordered の4値で
            // あり、NaN はすべてと unordered になるので、肯定形の t <= 0 と t >= jmax は
            // ともに偽になって static_cast へ落ちる。NaN の整数変換は未定義動作である。
            // 否定形なら unordered は最初の枝へ入る。
            std::size_t k;
            if(!(t > 0.0L))                                k = 0;
            else if(!(t < static_cast<long double>(jmax))) k = jmax;
            else                                           k = static_cast<std::size_t>(t);
            while(k > 0    && x <  x_[k])   --k;
            while(k < jmax && x >= x_[k+1]) ++k;
            return k;
            // [ORIG]             std::size_t k = (t <= 0.0L) ? 0
            // [ORIG]                           : ((t >= static_cast<long double>(jmax)) ? jmax
            // [ORIG]                                                                   : static_cast<std::size_t>(t));
        }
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
     * \brief 節点を等間隔とみなしてよいかを判定し、1/hbar を返す。
     *
     * hbar = (x_{n-1} - x_0)/(n-1)、worst = max_i |h_i - hbar| を受ける。走査は
     * _build の検証ループが行う。ここは判定だけを持つ。
     *
     * 判定は
     *
     *     (n-1) worst <= hbar/2
     *
     * である。左辺は節点位置 x_i が等間隔位置 x_0 + i hbar からずれうる量の上界
     * なので、この条件下で候補 k = floor((x - x_0)/hbar) の誤差は高々1区間に
     * 収まる。実装は worst を tol = hbar/(2(n-1)) と比べる。同値である。
     *
     * x_i = x_0 + (x_1 - x_0) i/(n-1) の形で作った格子は、丸めにより
     * |h_i - hbar| が n eps hbar 程度になる。eps = 2^-63 = 1.08e-19 なので、
     * 判定式が破れるのは n が (2 eps)^{-1/2} すなわち 2e9 程度に達したときである。
     *
     * hbar と 1/hbar の有限性を要求する。要素がすべて有限でも、差は表現範囲を
     * 超えうるし (x_0 = -1e4932、x_{n-1} = 1e4932 で hbar = inf)、有限な hbar の
     * 逆数も表現範囲を超えうる (間隔が非正規化数のとき 1/hbar = inf)。有限性は
     * 算術で保存されないので、オーバーフローしうる演算の結果を使う地点で確かめる。
     * 非有限なら false を返し、二分探索へ落ちる。二分探索は hbar にも 1/hbar にも
     * 依存しない。
     *
     * 比較はすべて否定形で書く。NaN が混じった場合に安全側 (等間隔とみなさない)
     * へ落とすためである。
     */
    static bool _uniform_step(
        long double hbar, long double worst, std::size_t n, long double &out_inv_h)
    {
        out_inv_h = 0.0L;
        if(!(hbar > 0.0L))       { return false; }
        if(!std::isfinite(hbar)) { return false; }
        const long double tol = 0.5L * hbar / static_cast<long double>(n - 1);
        if(!(worst <= tol))      { return false; }
        const long double inv = 1.0L / hbar;
        if(!std::isfinite(inv))  { return false; }
        out_inv_h = inv;
        return true;
    }

    // [ORIG] S2b の _is_uniform は判定と走査の双方を持っていた。走査を _build の
    // [ORIG] 検証ループへ移し、判定だけを _uniform_step に残した。hbar と 1/hbar の
    // [ORIG] 有限性を要求しなかったため、非有限の hbar で全区間が許容内と判定され、
    // [ORIG] 候補が NaN になって未定義動作に至っていた。
    // [ORIG]     static bool _is_uniform(const std::vector<long double> &in_x, long double &out_inv_h)
    // [ORIG]     {
    // [ORIG]         const std::size_t n = in_x.size();
    // [ORIG]         const long double hbar = (in_x[n-1] - in_x[0]) / static_cast<long double>(n - 1);
    // [ORIG]         if(!(hbar > 0.0L)){ return false; }
    // [ORIG]         const long double tol = 0.5L * hbar / static_cast<long double>(n - 1);
    // [ORIG]         for(std::size_t i = 0; i + 1 < n; ++i){
    // [ORIG]             const long double dev = (in_x[i+1] - in_x[i]) - hbar;
    // [ORIG]             if(dev > tol || dev < -tol){ return false; }
    // [ORIG]         }
    // [ORIG]         out_inv_h = 1.0L / hbar;
    // [ORIG]         return true;
    // [ORIG]     }
    // [ORIG] 旧docの「h_i のばらつきが丸めの水準 (相対 10^-16 台) にとどまるため、
    // [ORIG] n が 10^15 程度まで通る」は、long double の eps と格子の作り方の
    // [ORIG] いずれとも合っていなかった。上のdocで置き換えた。

    /*!
     * \brief Thomas法の前進消去。三重対角行列を分解する。右辺に依存しない。
     *
     * 消去係数 out_cp[i] = c_i / (b_i - a_i cp_{i-1}) と、その分母 out_den[i] を返す。
     * 同じ行列に対して右辺が複数ある場合、この段は1回で足りる。周期境界条件が
     * Sherman-Morrison で右辺2本を解くのがその場合にあたる。
     *
     * 分母が0になった場合は invalid_argument を送出する。自然・固定・周期では
     * 係数行列が狭義優対角なので到達しない。not-a-knot は消去後に優対角性を
     * 失いうるため、この検査が意味を持つ。
     */
    static void _thomas_factor(
        const std::string &tag,
        const std::vector<long double> &a, const std::vector<long double> &b,
        const std::vector<long double> &c,
        std::vector<long double> &out_cp, std::vector<long double> &out_den)
    {
        const std::size_t n = b.size();
        out_cp.assign(n, 0.0L);
        out_den.assign(n, 0.0L);
        if(b[0] == 0.0L){
            throw std::invalid_argument(tag + "singular system");
        }
        out_den[0] = b[0];
        out_cp[0]  = c[0] / b[0];
        for(std::size_t i = 1; i < n; ++i){
            const long double den = b[i] - a[i]*out_cp[i-1];
            if(den == 0.0L){
                throw std::invalid_argument(tag + "singular system");
            }
            out_den[i] = den;
            out_cp[i]  = c[i] / den;
        }
    }

    // [ORIG] 単一右辺の _thomas_solve は呼び出し元が無くなったので削除した。
    // [ORIG] _thomas を融合形へ戻した結果、右辺1本の経路は _thomas_factor を
    // [ORIG] 経由しなくなり、この関数を呼ぶ経路が残らない。
    // [ORIG]     static void _thomas_solve(
    // [ORIG]         const std::vector<long double> &a, const std::vector<long double> &cp,
    // [ORIG]         const std::vector<long double> &den, const std::vector<long double> &d,
    // [ORIG]         std::vector<long double> &out)
    // [ORIG]     {
    // [ORIG]         const std::size_t n = den.size();
    // [ORIG]         out.assign(n, 0.0L);
    // [ORIG]         out[0] = d[0] / den[0];
    // [ORIG]         for(std::size_t i = 1; i < n; ++i){
    // [ORIG]             out[i] = (d[i] - a[i]*out[i-1]) / den[i];
    // [ORIG]         }
    // [ORIG]         for(std::size_t k = n - 1; k-- > 0; ){
    // [ORIG]             out[k] = out[k] - cp[k]*out[k+1];
    // [ORIG]         }
    // [ORIG]     }

    /*!
     * \brief 同一の分解に対して右辺2本を1つのループで解く。
     *
     * 右辺ごとに別のループで解くのと値は同一である。ループを分けない理由は依存の鎖に
     * ある。前進代入の out[i] は out[i-1] を待つので、鎖1本あたり1反復につき除算
     * 1回分の遅延が乗る。2本の鎖は互いに独立なので、同じループに置けば遅延が重なり、
     * 前進代入の段に限れば分けた場合の半分の反復遅延で済む。
     * 実測は S2e と S2b の実装記録にある。周期境界条件はこの経路しか使わない。
     */
    static void _thomas_solve2(
        const std::vector<long double> &a, const std::vector<long double> &cp,
        const std::vector<long double> &den,
        const std::vector<long double> &d1, const std::vector<long double> &d2,
        std::vector<long double> &out1, std::vector<long double> &out2)
    {
        const std::size_t n = den.size();
        out1.assign(n, 0.0L);
        out2.assign(n, 0.0L);
        out1[0] = d1[0] / den[0];
        out2[0] = d2[0] / den[0];
        for(std::size_t i = 1; i < n; ++i){
            out1[i] = (d1[i] - a[i]*out1[i-1]) / den[i];
            out2[i] = (d2[i] - a[i]*out2[i-1]) / den[i];
        }
        for(std::size_t k = n - 1; k-- > 0; ){
            out1[k] = out1[k] - cp[k]*out1[k+1];
            out2[k] = out2[k] - cp[k]*out2[k+1];
        }
    }

    /*!
     * \brief Thomas法。三重対角系 a_i m_{i-1} + b_i m_i + c_i m_{i+1} = d_i を解く。
     *
     * 右辺が1本の場合に使う。分解と前進代入を1つのループで行う。
     * 分解を _thomas_factor に、前進代入と後退代入を別の段に分ける形も書けるが、
     * そうすると cp の鎖と dp の鎖が別々のループに入って除算の遅延が重ならず、
     * 除算の回数を減らしたにもかかわらず実行時間が伸びる。S2e がその形を採り、
     * 自然・固定・not-a-knot の3経路が -O3 で1.13倍から1.32倍、-O2 で1.50倍から
     * 1.58倍に遅くなった。分解の使い回しに意味があるのは右辺が複数ある場合だけで
     * あり、それは _solve_periodic の経路に限られる。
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

    // [ORIG] S2e の _thomas は次であった。分解と求解の2段に分けていた。
    // [ORIG]     static void _thomas(const std::string &tag, ... , std::vector<long double> &out)
    // [ORIG]     {
    // [ORIG]         std::vector<long double> cp, den;
    // [ORIG]         _thomas_factor(tag, a, b, c, cp, den);
    // [ORIG]         _thomas_solve(a, cp, den, d, out);
    // [ORIG]     }
    // [ORIG] 上の融合形は S2d 以前 (5372d8b) の _thomas と逐語で同一である。

    // [ORIG] 旧 _thomas は分解と求解を1つの関数に持っていた。同一行列に対して右辺
    // [ORIG] ごとに cp を作り直すため、周期境界条件で前進消去が2回走っていた。
    // [ORIG]     static void _thomas(const std::string &tag, ... , std::vector<long double> &out)
    // [ORIG]     {
    // [ORIG]         const std::size_t n = b.size();
    // [ORIG]         std::vector<long double> cp(n, 0.0L), dp(n, 0.0L);
    // [ORIG]         if(b[0] == 0.0L){ throw std::invalid_argument(tag + "singular system"); }
    // [ORIG]         cp[0] = c[0] / b[0];
    // [ORIG]         dp[0] = d[0] / b[0];
    // [ORIG]         for(std::size_t i = 1; i < n; ++i){
    // [ORIG]             const long double den = b[i] - a[i]*cp[i-1];
    // [ORIG]             if(den == 0.0L){ throw std::invalid_argument(tag + "singular system"); }
    // [ORIG]             cp[i] = c[i] / den;
    // [ORIG]             dp[i] = (d[i] - a[i]*dp[i-1]) / den;
    // [ORIG]         }
    // [ORIG]         out.assign(n, 0.0L);
    // [ORIG]         out[n-1] = dp[n-1];
    // [ORIG]         for(std::size_t k = n - 1; k-- > 0; ){ out[k] = dp[k] - cp[k]*out[k+1]; }
    // [ORIG]     }
    // [ORIG] 分割後も演算の順序と式は同一である。den[0] = b[0] なので dp[0] = d[0]/b[0]、
    // [ORIG] den[i] = b[i] - a[i]*cp[i-1] なので cp[i] と dp[i] も同じ値を同じ順に作る。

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

        // 右辺は d と u の2本だが行列 (a, bb, c) は共通である。分解は1回でよい。
        // pivot は前進消去の分母である。下の den (Sherman-Morrison の分母) とは別物。
        std::vector<long double> cp, pivot;
        _thomas_factor(tag, a, bb, c, cp, pivot);
        std::vector<long double> sy, sz;
        _thomas_solve2(a, cp, pivot, d, u, sy, sz);
        // [ORIG]         std::vector<long double> sy, sz;
        // [ORIG]         _thomas(tag, a, bb, c, d, sy);
        // [ORIG]         _thomas(tag, a, bb, c, u, sz);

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
        /*
         * in_x の検証と等間隔の判定を1回の走査で行う。hbar は端の2点と n だけで
         * 決まるのでループの前に作れる。in_x が非有限の要素を含む場合 hbar も
         * 非有限になりうるが、IEEE算術は既定で捕捉可能な例外を上げないため計算して
         * 構わない。非有限の hbar は _uniform_step が弾く。
         *
         * 走査を1回にしたので、_is_uniform が持っていた早期脱出は無い。単調増加の
         * 検査を最後まで回す必要があるためである。
         */
        const long double hbar = (in_x[n-1] - in_x[0]) / static_cast<long double>(n - 1);
        long double worst = 0.0L;
        if(!std::isfinite(in_x[0])){
            throw std::invalid_argument(tag + "in_x has a non-finite value");
        }
        for(std::size_t i = 1; i < n; ++i){
            if(!std::isfinite(in_x[i])){
                throw std::invalid_argument(tag + "in_x has a non-finite value");
            }
            if(!(in_x[i] > in_x[i-1])){
                throw std::invalid_argument(tag + "in_x is not strictly increasing");
            }
            const long double dev = std::fabs((in_x[i] - in_x[i-1]) - hbar);
            if(dev > worst) worst = dev;
        }
        // [ORIG]         for(std::size_t i = 1; i < n; ++i){
        // [ORIG]             if(!(in_x[i] > in_x[i-1])){
        // [ORIG]                 throw std::invalid_argument(tag + "in_x is not strictly increasing");
        // [ORIG]             }
        // [ORIG]         }
        // [ORIG] in_x の有限性は検査していなかった。また等間隔の判定は _is_uniform が
        // [ORIG] 別に in_x を走査していた。両者をこの1回の走査へ統合した。
        // 有限性の検査。周期性の検査とは独立に行う。両者を分けないと、周期境界条件
        // でのみ端の NaN が y_0 == y_{n-1} の否定で弾かれ、他の端点条件では素通りする。
        for(std::size_t i = 0; i < n; ++i){
            if(!std::isfinite(in_y[i])){
                throw std::invalid_argument(tag + "in_y has a non-finite value");
            }
        }
        if(cond == kPeriodic && !(in_y[0] == in_y[n-1])){
            throw std::invalid_argument(tag + "in_y is not periodic (y_0 != y_{n-1})");
        }

        std::vector<long double> m;
        bool solved = false;
        if(cond == kPeriodic){
            _solve_periodic(tag, in_x, in_y, m);
            solved = true;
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
                solved = true;
                // [ORIG]                 x_ = in_x;
                // [ORIG]                 y_ = in_y;
                // [ORIG]                 m_.swap(m);
                // [ORIG]                 return;
                // [ORIG] not-a-knot 分岐だけが途中で返り、メンバ状態を関数末尾とは別に
                // [ORIG] 更新していた。solved を立てて分岐は m を作るまでに閉じ、状態
                // [ORIG] 更新を1箇所へ集約した。
            }else{
                b[0]   = 1.0L; // m_0 = 0
                b[n-1] = 1.0L; // m_{n-1} = 0
            }
            if(!solved){ _thomas(tag, a, b, c, d, m); }
            // [ORIG]             _thomas(tag, a, b, c, d, m);
        }

        // 等間隔かどうかの判定はここで1回だけ行い、結果を保持する。評価のたびに
        // 走査しない。走査は上の検証ループで済んでおり、ここは判定だけである。
        long double inv_h = 0.0L;
        const bool uni = _uniform_step(hbar, worst, n, inv_h);
        // [ORIG]         const bool uni = _is_uniform(in_x, inv_h);

        // 状態更新はここ1箇所である。送出しうる複製を先に済ませてから swap するので、
        // 例外が飛んだ場合もメンバは呼び出し前のまま (3本の長さが揃ったまま) である。
        std::vector<long double> xx = in_x;
        std::vector<long double> yy = in_y;
        x_.swap(xx);
        y_.swap(yy);
        m_.swap(m);
        uniform_ = uni;
        inv_h_   = inv_h;
        // [ORIG]         x_ = in_x;
        // [ORIG]         y_ = in_y;
        // [ORIG]         m_.swap(m);
        // [ORIG] x_ = in_x の成功後に y_ = in_y が bad_alloc を送出すると、長さの
        // [ORIG] 揃わない状態で IsReady() が true を返した。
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
