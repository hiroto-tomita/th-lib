#ifndef TH_SPHERICAL_HARMONICS_H
#define TH_SPHERICAL_HARMONICS_H

#include "th_legendre.h"

#include <complex>
#include <cmath>


/*!
 * @class ThSphericalHarmonics
 * @brief 球面調和関数 (複素関数・実関数形) の計算および展開係数の変換を行うためのユーティリティクラス。
 * 与えられた点(theta, phi)における球面調和関数の値を計算し、
 * 複素形と実形の展開係数を相互変換する機能を提供する。
 * 内部で ThLegendre クラスを保持し、 Legendre 陪関数計算を効率化。
 * l=400 までの正規直交性を確認済み。
 */
class ThSphericalHarmonics
{
private:
    ThLegendre Legendre_;
    const long double pi = std::acos(-1.0L);

public:
    ThSphericalHarmonics() = default;

    /**
     * @brief 指定された(l,m)の複素関数形球面調和関数 Y_l^m の値を計算
     */
    // std::complex<long double> operator()(int l, int m, long double theta_rad, long double phi_rad) const;

    /**
     * @brief 正規化Legendre陪関数 P_l^m(cos(theta)) を
     * l = 0...lmax の全成分について計算。
     * 球面調和関数の θ 依存部を一括計算。
     * @param out: 計算結果を格納するコンテナ
     * @param lmax: 計算する最大次数
     * @param theta_rad: 極角θ (rad.)
     */
    void GetLTheta(
        ThCoeffSH<long double>& out,
        long lmax,
        long double theta_rad)
    {
        Legendre_.legendre_Plm_cos_norm(out, lmax, theta_rad);
    }

    /**
     * @brief 複素指数関数 e^(i*m*phi) に正規化係数を乗じた値をまとめて計算。
     * 球面調和関数の φ 依存部のみを計算する。
     * m >= 0 について計算し、 m < 0 には複素共役を格納。
     * @param[out] out: 計算結果を格納するコンテナ
     * @param[in] lmax: 計算する最大次数l
     * @param[in] phi_rad: 方位角φ (rad.)
     */
    void GetMPhi(
        ThCoeffSH<std::complex<long double>>& out,
        long lmax,
        long double phi_rad)
    {
        out.Resize(lmax);
        const long double coeff = 1.0L / std::sqrt(2.0L*pi);
        for(int m=0; m<=lmax; m++)
        {
            long double re = coeff * std::cos(m*phi_rad);
            long double im = coeff * std::sin(m*phi_rad);
            for(int l=m; l<=lmax; l++)
            {
                out(l,m) = std::complex<long double>(re,im);
                //m=0の二重書き込みを避ける
                if(m!=0) {out(l,-m) = std::conj(out(l,m));}
            }
        }
    }

    /**
     * @brief 複素形球面調和関数 Y_l^m(θ,φ) の値を
     * l = 0 から lmax までの全成分について計算。
     * Y_l^m(theta,phi) = (極角θ依存部) * (方位角φ依存部) として計算。
     * 最初にθ依存部である正規化済みルジャンドル陪多項式を一括計算し、
     * 次にφ依存部である複素指数関数を乗じることで、全球面調和関数の値を効率的に算出する。
     * @param[out] out: 計算した展開係数を格納するコンテナ
     * @param[in] lmax: 最大次数
     * @param[in] theta_rad: 極角 θ (rad.)
     * @param[in] phi_rad: 方位角 φ (rad.)
     */
    void GetSphericalHarmonics(
        ThCoeffSH<std::complex<long double>>& out,
        long lmax,
        long double theta_rad,
        long double phi_rad )
    {
        ThCoeffSH<long double> nPlm;  //正規化されたLegendre陪関数の計算値を格納するコンテナ
        Legendre_.legendre_Plm_cos_norm(nPlm, lmax, theta_rad);
        out.Resize(lmax);
        const long double coeff = 1.0L / std::sqrt(2.0L*pi);
        //m=0
        for(int l=0; l<=lmax; l++) {out(l,0) = coeff * nPlm(l,0);}
        //m!=0
        for(int m=1; m<=lmax; m++)
        {
            long double re = coeff * std::cos((long double)m*phi_rad);
            long double im = coeff * std::sin((long double)m*phi_rad);
            for(int l=m; l<=lmax; l++)
            {
                out(l, m) = std::complex<long double>(re*nPlm(l,m), im*nPlm(l,m));
                out(l,-m) = (m%2==0) ? std::conj(out(l,m)) : -std::conj(out(l,m));
            }
        }
    }

    /**
     * @brief 実形球面調和関数の値を
     * l = 0 から lmax までの全成分について計算。
     * 実数値データの展開や可視化に適している。
     * @param[out] out: 計算した展開係数を格納するコンテナ
     * @param[in] lmax: 最大次数
     * @param[in] theta_rad: 極角 θ (rad.)
     * @param[in] phi_rad: 方位角 φ (rad.)
     */
    void GetSphericalHarmonicsReal(
        ThCoeffSH<long double>& out,
        long lmax,
        long double theta_rad,
        long double phi_rad )
    {
        ThCoeffSH<long double> nPlm; //正規Legendre陪関数の計算値を格納するコンテナ
        Legendre_.legendre_Plm_cos_norm(nPlm, lmax, theta_rad);
        out.Resize(lmax);
        const long double coeff = 1.0L / std::sqrt(2.0L*pi);  //e^{i*m*phi} の正規化係数
        const long double r2 = std::sqrt(2.0L);
        //m=0
        for(int l=0; l<=lmax; l++) out(l,0) = coeff * nPlm(l,0);
        //m!=0
        for(int m=1; m<=lmax; m++)
        {
            long double re = r2 * coeff * std::cos((long double)m*phi_rad);
            long double im = r2 * coeff * std::sin((long double)m*phi_rad);
            for(int l=m; l<=lmax; l++)
            {
                out(l, m) = re * nPlm(l, m);
                out(l,-m) = im * nPlm(l,-m);
            }
        }
    }

    /**
     * @brief 実球面調和関数の展開係数を、複素球面調和関数の展開係数に変換
     * 実数基底で表現された球面上の分布を、複素基底での表現に変換する。
     * これは基底変換の一種であり、物理的な意味合いを持つ波動関数などを扱う際に必要となる。
     * @param out: 変換後の複素球面調和関数の展開係数を格納するコンテナ
     * @param in: 実球面調和関数の展開係数を格納するコンテナ
     */
    void ConvertRealIntoComplex(
        ThCoeffSH<std::complex<long double>>& out,
        const ThCoeffSH<std::complex<long double>>& in)
    {
        const long lmax = in.GetLMax();
        out.Resize(lmax);
        const long double rsqrt2 = 1.0L / std::sqrt(2.0L);
        for(int l=0; l<=lmax; l++){
            //m=0
            out(l,0) = in(l,0);
            //m!=0
            for(int m=1; m<=l; m++){
                long double sign = ( (m%2 == 0) ? (1.0L) : (-1.0L) );
                const auto& c_pm = in(l, m);  //C_{l,m}
                const auto& c_mm = in(l,-m);  //C_{l,-m}
                out(l, m) = sign * rsqrt2*(c_pm - std::complex<long double>(0.0L,1.0L)*c_mm);  //Z_{l,m}
                out(l,-m) =        rsqrt2*(c_pm + std::complex<long double>(0.0L,1.0L)*c_mm);  //Z_{l,-m}
            }
        }
    }

    /**
     * @brief 複素球面調和関数の展開係数を、実球面調和関数の展開係数に変換
     * ConvertRealIntoComplexの逆変換。複素基底で表現された分布を、
     * 実数値のみで扱える実数基底の表現に変換する。
     * @param out: 変換後の実球面調和関数の展開係数を格納するコンテナ
     * @param in: 複素球面調和関数の展開係数を格納するコンテナ
     */
    void ConvertComplexIntoReal(
        ThCoeffSH<std::complex<long double>>& out,
        const ThCoeffSH<std::complex<long double>>& in)
    {
        const long lmax = in.GetLMax();
        out.Resize(lmax);
        const long double rsqrt2 = 1.0L / std::sqrt(2.0L);
        for(int l=0; l<=lmax; l++){
            //m=0
            out(l,0) = in(l,0);
            //m!=0
            for(int m=1; m<=l; m++){
                long double sign = (m%2==0)?(1.0L):(-1.0L);
                const auto& c_pm = in(l,m);   //C_{l,m}
                const auto& c_mm = in(l,-m);  //C_{l,-m}
                out(l, m) = rsqrt2*(sign*c_pm+c_mm);
                out(l,-m) = rsqrt2*(sign*c_pm-c_mm)*std::complex<long double>(0.0L,1.0L);
            }
        }
    }

    /**
     * @brief 次数 l の成分のみの球面調和関数の展開係数を計算。
     * パワースペクトル解析など、特定次数の寄与を個別に評価する場合に使用する。
     * @param src: 複素球面調和関数の展開係数を格納したコンテナ
     * @param l: 評価する次数l
     * @param theta_rad: 評価点となる球面座標 (極角θ) [rad]
     * @param phi_rad: 評価点となる球面座標 (方位角φ) [rad]
     * @return 点(θ,φ)における、次数lの成分の総和 (複素数)
     */
    std::complex<long double> GetWaveFunctionAtL(
        const ThCoeffSH<std::complex<long double>>& src,
        long l,
        long double theta_rad,
        long double phi_rad )
    {
        ThCoeffSH<std::complex<long double>> table;
        GetSphericalHarmonics(table, l, theta_rad, phi_rad);
        std::complex<long double> total=0;
        for(int m=-l; m<=l; m++){
            total += src(l,m) * table(l,m);
        }
        return total;
    }


    /**
     * @brief 複素形展開係数から球面上の点 (θ, φ) における関数値を計算。
     * @param src: 複素球面調和関数の展開係数 Z_lm を格納したコンテナ
     * @param theta_rad: 極角θ (rad.)
     * @param phi_rad: 方位角φ (rad.)
     * @return 点 (θ, φ) における関数値 (複素数)
     * @details
     */
    std::complex<long double> GetWaveFunction(
        const ThCoeffSH<std::complex<long double>>& src,
        long double theta_rad,
        long double phi_rad )
    {
        const long lmax = src.GetLMax();
        ThCoeffSH<std::complex<long double>> table;
        GetSphericalHarmonics(table, lmax, theta_rad, phi_rad);
        std::complex<long double> total = 0.0L;
        for(int l=0; l<=lmax; l++){
            for(int m=-l; m<=l; m++){
                total += src(l,m) * table(l,m);
            }
        }
        return total;
    }

    /**
     * @brief 実形展開係数から点 (θ,φ) における関数値を計算。
     * @param src: 実数球面調和関数の展開係数
     * @param theta_rad: 極角θ (rad.)
     * @param phi_rad: 方位角φ (rad.)
     * @return 点 (θ,φ) における関数値 (実数)
     */
    long double GetWaveFunctionReal(
        const ThCoeffSH<long double>& src,
        long double theta_rad,
        long double phi_rad )
    {
        const long lmax = src.GetLMax();
        ThCoeffSH<long double> table;
        GetSphericalHarmonicsReal(table, lmax, theta_rad, phi_rad);
        long double total = 0.0L;
        for(int l=0; l<=lmax; l++){
            for(int m=-l; m<=l; m++){
                total += src(l,m) * table(l,m);
            }
        }
        return total;
    }

    /**
     * @brief 2つの実関数形球面調和関数の積を全球にわたって数値積分する
     * @param l1, m1 1つ目の関数の次数とオーダー
     * @param l2, m2 2つ目の関数の次数とオーダー
     * @param n_theta θ方向の積分ステップ数
     * @param n_phi φ方向の積分ステップ数
     * @return 積分結果の近似値
     */
    long double IntegrateSH(
        long l1, long m1,
        long l2, long m2,
        long n_theta,
        long n_phi )
    {
        const long lmax = std::max(l1, l2);
        const long double d_theta = pi / n_theta;
        const long double d_phi = 2.0L * pi / n_phi;
        long double total = 0.0L;
        ThCoeffSH<long double> sh_table;
        //THETA [0, pi]
        for(int i=0; i<=n_theta; i++){
            long double theta = i*d_theta;
            long double phi_sum = 0.0L;
            //PHI [0, 2pi)
            for(int j=0; j<n_phi; j++){
                long double phi = j*d_phi;
                GetSphericalHarmonicsReal(sh_table, lmax, theta, phi);
                phi_sum += sh_table(l1,m1) * sh_table(l2,m2);
            }
            long double weight = std::sin(theta);
            if(i==0 || i==n_theta){
                weight *= 0.5L;
            }
            total += phi_sum * d_phi * weight;
        }
        return total * d_theta;
    }

    /**
     * @brief 実関数形球面調和関数の正規直交性をテストする
     * @param lmax テストする最大次数l
     */
    void TestOrthonormality(const unsigned int lmax)
    {
        std::cout << "\n--- Testing Orthonormality of Spherical Harmonics up to l_max = "
                  << lmax << " ---" << std::endl;
        //--- 代表的な (l,m) ペアでテストを実行 ---
        for (int l = 0; l <= lmax; l++) {
            //計算負荷が高いため、主要な次数のみ表示
            if(l!=0 && l!=1 && l!=2 && l%10!=0 && l!=lmax){ continue; }
            int m = l / 2; // 代表的なmとしてl/2を選ぶ
            try{
                //1.正規性のテスト (l1=l2, m1=m2)
                long double numerical_norm = IntegrateSH(l, m, l, m, 500, 1000);
                long double theoretical_norm = 1.0L;
                std::cout << "Normality Check : (l,m)=(" << std::setw(3) << l << "," << std::setw(3) << m << ")"
                          << " | Integral: " << std::setw(12) << std::scientific << numerical_norm
                          << " | Diff: " << std::setw(12) << std::scientific << std::abs(numerical_norm - theoretical_norm)
                          << std::endl;
                //2.直交性のテスト (l1!=l2 or m1!=m2)
                if(l<lmax){
                    //lが異なる場合 (l,m), (l+1,m)
                    long double numerical_ortho_l = IntegrateSH(l, m, l + 1, m, 500, 1000);
                    std::cout << "Orthog. Check   : (l,m)=(" << std::setw(3) << l << "," << std::setw(3) << m << ")"
                              << " vs (" << std::setw(3) << l+1 << "," << std::setw(3) << m << ")"
                              << " | Integral: " << std::setw(12) << std::scientific << numerical_ortho_l
                              << std::endl;
                }
            }catch(const std::exception& e){
                std::cerr << "l=" << l << ", m=" << m << " | EXCEPTION: " << e.what() << std::endl;
                return;
            }
        }
    }
};

#endif
