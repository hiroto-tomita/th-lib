#ifndef THWIGNERMATRIX_H
#define THWIGNERMATRIX_H

/**
 * @file ThWignerMatrix.h
 * @brief Wigner の d-matrix / D-matrix (Fourier 級数展開による高精度計算, ヘッダオンリ)
 *
 * 規約 (右手系の固定座標系での能動的回転, ZYZ):
 *   R(alpha, beta, gamma) = Rz(gamma) Ry(beta) Rz(alpha)
 *   D^j_{m'm}(alpha, beta, gamma) = exp(-i*m'*gamma) d^j_{m'm}(beta) exp(-i*m*alpha)
 *   d^j_{m'm}(beta) = <j m'| exp(-i beta J_y / hbar) |j m>   (実数)
 *
 * アルゴリズム (X. M. Feng et al., Phys. Rev. E 92, 043307 (2015)):
 *   1. J_y の固有状態 |j mu>_y を挿入すると、d は beta の (2j+1) 項の Fourier 級数になる。
 *        d^j_{m'm}(beta) = sum_mu exp(-i mu beta) <j m'|j mu>_y <j mu|j m>     (Feng 式(4))
 *      係数の絶対値は 1 以下なので、Wigner の明示式 (Feng 式(1)) のような桁落ちが起きない。
 *   2. J_y の代わりに、|jm> 基底で実対称3重対角になる J_x を対角化する。
 *        J_x V = V diag(mu),  mu = -j, ..., +j
 *      J_y = P J_x P^dagger (P = diag(exp(-i m pi/2))) なので U = P V が J_y の固有ベクトルになり、
 *        d^j_{m'm}(beta) = sum_mu V_{m'mu} V_{m mu} cos(mu beta + (m'-m) pi/2)
 *      と実数だけで書ける。V の列は符号を除いて d^j_{m mu}(pi/2) に等しい (Feng 式(5))。
 *   3. k 階導関数も同じ係数から得る (Feng 式(7))。
 *        d^k/dbeta^k d^j_{m'm}(beta) = sum_mu mu^k V_{m'mu} V_{m mu} cos(mu beta + (m'-m+k) pi/2)
 *   j ごとに1回だけ対角化し、任意の beta と (m', m) に使い回す。
 *   対角化は Work 型 (既定 long double) で行い、固有ベクトルを Real 型に丸めて保持する。
 *   MinGW の 80 ビット long double では、double で対角化するより d の誤差が1桁以上小さい。
 *
 * 添字: 角運動量は 2j, 2m の整数で受け取る (半整数 j も扱う)。
 *       行列の行・列の番号 i は m = -j + i (i = 0, ..., 2j) に対応する。
 * 角度: 任意の実数を受け付け、2pi で丸めない (半整数 j では D(alpha + 2pi) = -D(alpha))。
 * 精度: j = 100 の絶対誤差は 1e-14 未満 (Work = long double)。厳密値が極めて小さい要素の相対精度は保証しない。
 */

#include <cmath>
#include <complex>
#include <stdexcept>
#include <Eigen/Dense>


class ThWignerMatrix
{
public:
    using Real    = double;  //授受する数値のデータ型
    using Work    = long double;  //中の計算で使用するデータ型
    using Complex = std::complex<Real>;
    using Matrix  = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;
    using Vector  = Eigen::Matrix<Real, Eigen::Dynamic, 1>;
    using WMatrix = Eigen::Matrix<Work, Eigen::Dynamic, Eigen::Dynamic>;
    using WVector = Eigen::Matrix<Work, Eigen::Dynamic, 1>;
    using CMatrix = Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic>;

private:
    int    two_j_;  //次数 j の2倍. 奇数は j が半整数の場合.
    Matrix V_;  //固有ベクトル v_{mu} を ( v_{-j}  ...  v_{+j} ) のように横に並べたユニタリ行列.
    Vector mu_;  //厳密値 -j, ..., +j (m の並びと一致)
    Real   residual_;

public:
    /**
     * @brief j = two_j/2 のHermite行列 J_x/hbar を対角化し, 固有ベクトルを保持する.
     * @param two_j 2j (>= 0)
     */
    explicit ThWignerMatrix(int two_j) : two_j_(two_j), residual_(0)
    {
        if(two_j < 0){
            throw std::invalid_argument("ThWignerMatrix: two_j must be >= 0");
        }
        const int n = two_j + 1;
        mu_.resize(n);
        for(int i=0; i<n; ++i){
            mu_(i) = static_cast<Real>(2*i-two_j) / Real(2);
        }
        if(n == 1){
            V_ = Matrix::Ones(1, 1);
            return;
        }
        // J_x/hbar の副対角 (J_x/hbar)_{i+1,i} = X_{-m}/2 (m = -j + i、対角は 0)
        //   X_{-m} = sqrt((j-m)(j+m+1)) = sqrt((2j-i)(i+1))
        WVector diag = WVector::Zero(n);
        WVector subdiag(n-1);
        WVector muw(n);
        for(int i=0; i<n-1; ++i){
            const long long p = static_cast<long long>(two_j-i) * static_cast<long long>(i+1);
            subdiag(i) = std::sqrt(static_cast<Work>(p)) / Work(2);
        }
        for(int i=0; i<n; ++i){
            muw(i) = static_cast<Work>(2*i-two_j) / Work(2);
        }
        // 実対称3重対角行列の固有値分解。固有値は昇順なので、列 i が mu = -j + i に対応する
        Eigen::SelfAdjointEigenSolver<WMatrix> solver;
        solver.computeFromTridiagonal(diag, subdiag, Eigen::ComputeEigenvectors);
        if(solver.info() != Eigen::Success){
            throw std::runtime_error("ThWignerMatrix: eigensolver did not converge");
        }
        // 位相には厳密な固有ベクトル mu を使う。固有値の間隔は 1 なので、ずれが 1/4 を超えたら対応が崩れている
        const Work res = (solver.eigenvalues() - muw).cwiseAbs().maxCoeff();
        if(!(res < Work(0.25))){
            throw std::runtime_error("ThWignerMatrix: eigenvalues do not match -j, ..., +j");
        }
        residual_ = static_cast<Real>(res);
        V_ = solver.eigenvectors().template cast<Real>();
    }

    int TwoJ() const { return two_j_; }
    int Dim()  const { return two_j_+1; }

    /**
     * @brief d^j_{m'm}(beta)
     * @param twoMf 2m' Final state jm'
     * @param twoMi 2m Initial state jm
     * @param beta  Rotation angle [rad] (任意の実数. 周期は整数 j で [0,2pi], 半整数 j で [0,4pi])
     * @return |m'| > j または |m| > j なら 0
     */
    Real SmallD(int twoMf, int twoMi, Real beta) const
    {
        return SmallDDerivative(twoMf, twoMi, beta, 0);
    }

    /**
     * @brief d^j_{m'm}(beta) の beta についての k 階導関数 (k = 0 で d そのもの)
     *        sum_mu mu^k V_{m'mu} V_{m mu} cos(mu beta + (m'-m+k) pi/2)
     * @param twoMf 2m' Final state jm'
     * @param twoMi 2m Initial state jm
     * @param beta  Rotation angle [rad] (実数. 周期は整数 j で [0,2pi], 半整数 j で [0,4pi])
     * @return |m'| > j または |m| > j なら 0
     */
    Real SmallDDerivative(int twoMf, int twoMi, Real beta, int k) const
    {
        if(k < 0){
            throw std::invalid_argument("ThWignerMatrix: k must be >= 0");
        }
        CheckParity(twoMf);  CheckParity(twoMi);
        if(!InRange(twoMf) || !InRange(twoMi)) return Real(0);
        const int r = Index(twoMf);
        const int c = Index(twoMi);
        const int q = Mod4(r-c+k);   // (m'-m+k) mod 4
        Real sum = 0;
        for(int i=0; i<Dim(); ++i){
            Real w = V_(r,i) * V_(c,i);
            for(int p=0; p<k; ++p) w *= mu_(i);
            sum += w*CosShift(mu_(i)*beta, q);
        }
        return sum;
    }

    /**
     * @brief D^j_{m'm}(alpha, beta, gamma) = exp(-i*m'*gamma) d^j_{m'm}(beta) exp(-i*m*alpha)
     * @param twoMp 2m'
     * @param twoM  2m
     * @param alpha Rotation angle [rad] (任意の実数. 周期は整数 j で [0,2pi], 半整数 j で [0,4pi])
     * @param beta  Rotation angle [rad] (任意の実数. 周期は整数 j で [0,2pi], 半整数 j で [0,4pi])
     * @param gamma Rotation angle [rad] (任意の実数. 周期は整数 j で [0,2pi], 半整数 j で [0,4pi])
     * @return |m'| > j または |m| > j なら 0
     */
    Complex BigD(int twoMp, int twoM, Real alpha, Real beta, Real gamma) const
    {
        const Real d = SmallD(twoMp, twoM, beta);
        const Real phase = (static_cast<Real>(twoMp)*gamma + static_cast<Real>(twoM)*alpha) / Real(2);
        return Complex(std::cos(phase), -std::sin(phase))*d;
    }

    /**
     * @brief Wigner d-matrix の全要素.
     *        (2j+1) 次元の実数正方行列.
     *        行 r が m' = -j + r, 列 c が m = -j + c.
     *        A = V diag(cos(mu*beta)) V^T と B = V diag(sin(mu*beta)) V^T から、
     *        cos(x + q*pi/2) = cos(x), -sin(x), -cos(x), sin(x) の4通りを選ぶ。
     * @param beta Rotation angle [rad] (実数. 周期は整数 j で [0,2pi], 半整数 j で [0,4pi])
     */
    Matrix SmallDMatrix(Real beta) const
    {
        const int n = Dim();
        Vector cs(n), sn(n);
        for(int i=0; i<n; ++i){
            cs(i) = std::cos(mu_(i)*beta);
            sn(i) = std::sin(mu_(i)*beta);
        }
        const Matrix A = V_ * cs.asDiagonal() * V_.transpose();
        const Matrix B = V_ * sn.asDiagonal() * V_.transpose();
        Matrix d(n, n);
        for(int r=0; r<n; ++r){
            for(int c=0; c<n; ++c){
                switch(Mod4(r-c)){
                case 0:  d(r,c) =  A(r,c); break;
                case 1:  d(r,c) = -B(r,c); break;
                case 2:  d(r,c) = -A(r,c); break;
                default: d(r,c) =  B(r,c); break;
                }
            }
        }
        return d;
    }

    /**
     * @brief Wigner D-matrix の全要素.
     *        (2j+1) 次元の複素数正方行列.
     *        行 r が m' = -j + r, 列 c が m = -j + c.
     *        D^j_{m'm}(alpha, beta, gamma) = exp(-i*m'*gamma) d^j_{m'm}(beta) exp(-i*m*alpha)
     * @param alpha Rotation angle [rad] (実数. 周期は整数 j で [0,2pi], 半整数 j で [0,4pi])
     * @param beta  Rotation angle [rad] (実数. 周期は整数 j で [0,2pi], 半整数 j で [0,4pi])
     * @param gamma Rotation angle [rad] (実数. 周期は整数 j で [0,2pi], 半整数 j で [0,4pi])
     * @return |m'| > j または |m| > j なら 0
     */
    CMatrix BigDMatrix(Real alpha, Real beta, Real gamma) const
    {
        const int n = Dim();
        const Matrix d = SmallDMatrix(beta);
        CMatrix D(n, n);
        for(int r=0; r<n; ++r){
            for(int c=0; c<n; ++c){
                const Real phase = mu_(r)*gamma + mu_(c)*alpha;   // m'*gamma + m*alpha
                D(r,c) = Complex(std::cos(phase), -std::sin(phase)) * d(r,c);
            }
        }
        return D;
    }

    /**
     * @brief Fourier 係数の実部分 c_mu = V_{m'mu} V_{m mu} (mu = -j + i の順)
     *        複素 Fourier 係数は F_{m'm,mu} = (-i)^{m'-m} c_mu、和は delta_{m'm}。
     */
    Vector FourierCoeff(int twoMf, int twoMi) const
    {
        CheckParity(twoMf);  CheckParity(twoMi);
        if(!InRange(twoMf) || !InRange(twoMi)) return Vector::Zero(Dim());
        return V_.row(Index(twoMf)).transpose().cwiseProduct(V_.row(Index(twoMi)).transpose());
    }

    /// J_x/hbar の固有ベクトルを横に並べたユニタリ行列 (列 i が mu = -j + i)。各列の符号は不定。
    const Matrix& EigenVectors() const { return V_; }

    /// 数値の固有値と厳密値 -j, ..., +j の差の最大値。
    Real EigenvalueResidual() const { return residual_; }

private:
    int  Index(int twoM) const { return (twoM + two_j_) / 2; }
    bool InRange(int twoM) const { return (-two_j_ <= twoM) && (twoM <= two_j_); }

    void CheckParity(int twoM) const
    {
        if((two_j_ - twoM) % 2 != 0){
            throw std::invalid_argument("ThWignerMatrix: 2m and 2j must have the same parity");
        }
    }

    static int Mod4(int x) { return ((x % 4) + 4) % 4; }

    /// cos(x + q*pi/2) (q = 0, 1, 2, 3)
    static Real CosShift(Real x, int q)
    {
        switch(q){
        case 0:  return  std::cos(x);
        case 1:  return -std::sin(x);
        case 2:  return -std::cos(x);
        default: return  std::sin(x);
        }
    }
};



#endif // THWIGNERMATRIX_H
