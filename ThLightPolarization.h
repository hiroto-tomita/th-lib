/*!
 * \file ThLightPolarization.h
 * \brief Polarization state of photon in spherical tensor representation.
 *        Header-only. Supports LinearX/Y, RCP (σ+), LCP (σ-), Elliptical, Unpolarized, Custom.
 *        Default coordinate: propagation direction = +Z axis, X-linear = E along x-axis.
 *        Rotation: ZYZ Euler angles via Eigen.
 *
 * Spherical tensor convention (same as TmLightPolarization):
 *   ε_{-1} = (1/√2)(Ex + iEy)
 *   ε_0    = Ez
 *   ε_{+1} = (1/√2)(-Ex + iEy)
 * Inverse:
 *   Ex = (1/√2)(ε_{-1} - ε_{+1})
 *   Ey = (-i/√2)(ε_{-1} + ε_{+1})
 *   Ez = ε_0
 */

#ifndef TH_LIGHT_POLARIZATION_H
#define TH_LIGHT_POLARIZATION_H

#include <complex>
#include <vector>
#include <cmath>
#include <Eigen/Dense>

/*!
 * \brief 光の偏光状態を球面テンソル表現で保持するクラス。
 *
 * LE_[index][q+1]: 外側インデックス index = 光コンポーネント番号
 *                    (偏光: size=1, 非偏光: size=2)
 *                  内側インデックス q+1: 球面成分 ε_q (q ∈ {-1, 0, +1})
 *
 * デフォルト: vec_k=+z, SetLinearX() → E=Ex (ε_{-1}=1/√2, ε_0=0, ε_{+1}=-1/√2)
 * ZYZ Euler 角回転: R = Rz(γ)·Ry(β)·Rz(α) (α を最初に作用させる), Eigen::Matrix3d を使用
 * [ORIG] ZYZ Euler 角回転: R = Rz(α)·Ry(β)·Rz(γ), Eigen::Matrix3d を使用
 */
class ThLightPolarization
{
public:
    // デフォルトコンストラクタ: X直線偏光 (k_vec = z_vec, E_vec = x_vec)
    ThLightPolarization() { SetLinearX(); }

    //---- モード設定（デフォルト座標系: k_vec = z_vec） ----

    /*!
     * \brief X直線偏光: E_vec = x_vec
     *        eps_{-1}=1/sqrt{2}, eps_0=0, eps_{+1}=-1/sqrt{2}
     */
    void SetLinearX()
    {
        const long double inv = 1.0L / std::sqrt(2.0L);
        LE_ = {{std::complex<long double>(inv),
                std::complex<long double>(0.0L),
                std::complex<long double>(-inv)}};
    }

    /*!
     * \brief Y直線偏光: E_vec = y_vec
     *        eps_{-1}=i/sqrt{2}, eps_0=0, eps_{+1}=-i/sqrt{2}
     */
    void SetLinearY()
    {
        const long double inv = 1.0L / std::sqrt(2.0L);
        LE_ = {{std::complex<long double>(0.0L, inv),
                std::complex<long double>(0.0L),
                std::complex<long double>(0.0L, inv)}};
    }

    /*!
     * \brief 右円偏光 sigma_{+}: eps_{+1}=1
     */
    void SetRCP()
    {
        LE_ = {{std::complex<long double>(0.0L),
                std::complex<long double>(0.0L),
                std::complex<long double>(1.0L)}};
    }

    /*!
     * \brief 左円偏光 sigma_{-}: eps_{-1}=1
     */
    void SetLCP()
    {
        LE_ = {{std::complex<long double>(1.0L),
                std::complex<long double>(0.0L),
                std::complex<long double>(0.0L)}};
    }

    /*!
     * \brief 楕円偏光（デフォルト座標系 k̂=ẑ, e1=x̂, e2=ŷ）
     * E = cos(χ)·[cos(ψ)·x̂+sin(ψ)·ŷ] + i·sin(χ)·[-sin(ψ)·x̂+cos(ψ)·ŷ]
     * \param psi  偏光方位角 [rad]; χ=0 のとき psi が E 方向
     * \param chi  楕円率 [rad]; chi=0 → 直線, chi=±π/4 → 円偏光
     */
    void SetElliptical(long double psi, long double chi)
    {
        const long double cc = std::cos(chi), sc = std::sin(chi);
        const long double cp = std::cos(psi), sp = std::sin(psi);
        const std::complex<long double> ex_val(cc * cp, -sc * sp);
        const std::complex<long double> ey_val(cc * sp,  sc * cp);
        LE_.assign(1, std::vector<std::complex<long double>>(3));
        CalcFromCartesian(LE_[0], ex_val, ey_val, std::complex<long double>(0.0L));
    }

    //無偏光: X直線 + Y直線の2成分 (LE_.Size()==2)
    void SetUnpolarized()
    {
        LE_.assign(2, std::vector<std::complex<long double>>(3));
        CalcFromCartesian(LE_[0],
                          std::complex<long double>(1.0L),
                          std::complex<long double>(0.0L),
                          std::complex<long double>(0.0L));
        CalcFromCartesian(LE_[1],
                          std::complex<long double>(0.0L),
                          std::complex<long double>(1.0L),
                          std::complex<long double>(0.0L));
    }

    // カスタム: Cartesian 複素成分を直接指定
    void SetCustom(
        const std::complex<long double> ex_,
        const std::complex<long double> ey_,
        const std::complex<long double> ez_)
    {
        LE_.assign(1, std::vector<std::complex<long double>>(3));
        CalcFromCartesian(LE_[0], ex_, ey_, ez_);
    }

    // ---- 回転 ----

    /*!
     * \brief ZYZ Euler 角によるグローバル座標回転 [rad]
     * R = Rz(γ) · Ry(β) · Rz(α)。α を最初に作用させる (MultipleScattering.tex L2460、ThWignerMatrix.h と同じ)。
     * [ORIG] \brief ZYZ Euler 角によるグローバル座標回転 [deg]
     * [ORIG] R = Rz(α) · Ry(β) · Rz(γ)
     * 実部・虚部を別々に回転（R は実行列）し、球面成分に再変換する。
     */
    // [ORIG] void RotateByEulerAngle_deg(
    // [ORIG]     long double alpha,
    // [ORIG]     long double beta,
    // [ORIG]     long double gamma)
    void RotateByEulerAngleRad(
        long double alpha_rad,
        long double beta_rad,
        long double gamma_rad)
    {
        // [ORIG] const long double a = alpha * pi / 180.0L;
        // [ORIG] const long double b = beta  * pi / 180.0L;
        // [ORIG] const long double g = gamma * pi / 180.0L;
        const long double a = alpha_rad;
        const long double b = beta_rad;
        const long double g = gamma_rad;
        //Rotation matrix
        Eigen::Matrix<long double, 3, 3> Rza, Ryb, Rzg;
        Rza << std::cos(a), -std::sin(a), 0.0L,
               std::sin(a),  std::cos(a), 0.0L,
               0.0L,         0.0L,        1.0L;
        Ryb << std::cos(b),  0.0L, std::sin(b),
               0.0L,         1.0L,        0.0L,
               -std::sin(b), 0.0L, std::cos(b);
        Rzg << std::cos(g), -std::sin(g), 0.0L,
               std::sin(g),  std::cos(g), 0.0L,
               0.0L,         0.0L,        1.0L;
        // [ORIG] const Eigen::Matrix<long double, 3, 3> R = Rza*Ryb*Rzg;
        // R = Rz(gamma) Ry(beta) Rz(alpha): alpha を最初に作用させる
        const Eigen::Matrix<long double, 3, 3> R = Rzg*Ryb*Rza;
        for(auto &E : LE_){
            const std::complex<long double> ex_c = CartEx(E);
            const std::complex<long double> ey_c = CartEy(E);
            const std::complex<long double> ez_c = CartEz(E);
            Eigen::Vector<long double, 3> er(ex_c.real(), ey_c.real(), ez_c.real());
            Eigen::Vector<long double, 3> ei(ex_c.imag(), ey_c.imag(), ez_c.imag());
            er = R * er;
            ei = R * ei;
            CalcFromCartesian(E,
                {er(0), ei(0)},
                {er(1), ei(1)},
                {er(2), ei(2)});
        }
    }

    //---- accessor ----

    // 光コンポーネント数（偏光=1, 無偏光=2）
    int Size() const { return static_cast<int>(LE_.size()); }

    bool IsUnpolarized() const { return LE_.size() == 2; }

    //
    /*!
     * \brief 球面成分 eps_m (m in {-1, 0, +1}) を返す。
     *        偏光光: index=0 のみ
     *        無偏光光: index=0 X直線成分, index=1 Y直線成分
     * \param m 光の球面成分インデックス{-1, 0, +1}。光子吸収に伴う磁気量子数変化に対応。
     * \param index {0, 1}
     * \return
     */
    std::complex<long double> GetE(int m, int index=0) const
    {
        if(m<-1 || m>1){ throw(std::invalid_argument("Argument q must be -1, 0, or +1.")); }
        return LE_[static_cast<std::size_t>(index)][static_cast<std::size_t>(m+1)];
    }

    std::complex<long double> GetEx(int index = 0) const
    {
        return CartEx(LE_[static_cast<std::size_t>(index)]);
    }
    std::complex<long double> GetEy(int index = 0) const
    {
        return CartEy(LE_[static_cast<std::size_t>(index)]);
    }
    std::complex<long double> GetEz(int index = 0) const
    {
        return CartEz(LE_[static_cast<std::size_t>(index)]);
    }

private:
    // [ORIG] const long double pi = std::acos(-1.0L);
    // [TL-3] pi は RotateByEulerAngle_deg の度からラジアンへの変換だけが使っていた。π が要る呼び出し側は標準ライブラリの std::numbers::pi を使う。
    //LE_[index][m+1]
    //偏光光: index=0 のみ
    //無偏光光: index=0 X直線成分, index=1 Y直線成分
    //m in {-1, 0, +1}
    std::vector<std::vector<std::complex<long double>>> LE_;

    //Cartesian (Ex,Ey,Ez) -> 球面成分 eps_q を E[m+1] に格納
    static void CalcFromCartesian(
        std::vector<std::complex<long double>> &E,
        const std::complex<long double> ex,
        const std::complex<long double> ey,
        const std::complex<long double> ez)
    {
        const long double inv = 1.0L / std::sqrt(2.0L);
        const std::complex<long double> I(0.0L, 1.0L);
        E.resize(3);
        E[0] = inv * ( ex + I*ey);  // eps_{-1} = (1/sqrt{2})( Ex + iEy)
        E[1] = ez;                  // eps_0    = Ez
        E[2] = inv * (-ex + I*ey);  // eps_{+1} = (1/sqrt{2})(-Ex + iEy)
    }

    //球面成分 -> Cartesian 逆変換
    static std::complex<long double> CartEx(
        const std::vector<std::complex<long double>> &E)
    {
        const long double inv = 1.0L / std::sqrt(2.0L);
        std::complex<long double> Ex = inv*(E[0] - E[2]); // (1/sqrt{2})(eps_{-1} - eps_{+1})
        return Ex;
    }

    static std::complex<long double> CartEy(
        const std::vector<std::complex<long double>> &E)
    {
        const std::complex<long double> I(0.0L, 1.0L);
        const long double inv = 1.0L / std::sqrt(2.0L);
        std::complex<long double> Ey = -I*inv*(E[0] + E[2]); // (-i/sqrt{2})(eps_{-1} + eps_{+1})
        return Ey;
    }

    static std::complex<long double> CartEz(
        const std::vector<std::complex<long double>> &E)
    {
        std::complex<long double> Ez = E[1]; // eps_0
        return Ez;
    }

};

#endif // TH_LIGHT_POLARIZATION_H
