#ifndef TH_LEGENDRE_H
#define TH_LEGENDRE_H

#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <stdexcept>

#include "ThCoeffSH.h"


class ThLegendre
{
public:

    /**
     * @brief 正規化Legendre陪関数を全 (l,m) について計算
     * 引数 x = cos(theta) を受け取り、lmax 次までの
     * 正規化Legendre陪関数を out に格納。
     * @param out: 結果を格納
     * @param lmax: 計算する最大次数
     * @param x: cos(theta)
     */
    void legendre_Plm_norm(ThCoeffSH<long double>& out, long lmax, const long double x)
    {
        const long double st = std::sqrt(1.0L - x*x);
        out.Resize(lmax); out.Zero();
        out(0,0) = std::sqrt(0.5L); // \bar{P}_0^0
        if(lmax==0){return;}
        // x ~ +/-1 の場合、値を直接計算して返す
        const long double EPS = 1e-18L; //threshold for considering x exactly ±1
        if(fabsl(1.0L-x)<EPS || fabsl(1.0L+x)<EPS){
            for(int l=1; l<=lmax; l++){
                long double val = std::sqrt( (2.0L*l+1.0L) / 2.0L );
                if(x<0 && (l%2==1)) {out(l,0) = -val;}
                else                {out(l,0) =  val;}
            }
            return;
        }
        //一般的なケース、安定な前進漸化式を複数採用
        out(1,0) =  x * std::sqrt(1.5L); // \bar{P}_1^0
        out(1,1) = st * std::sqrt(3.0L) * 0.5L; // \bar{P}_1^1
        // \bar{P}_l^0成分 (Bonnetの漸化式)
        for(int l=2; l<=lmax; l++){
            long double a_l = std::sqrt( (2.0L*l+1.0L)*(2.0L*l-1.0L) ) / l;
            long double b_l = std::sqrt( (2.0L*l+1.0L)/(2.0L*l-3.0L) ) / l * (l-1.0L);
            out(l,0) = a_l * x * out(l-1,0) - b_l * out(l-2,0);
        }
        // \bar{P}_m^m 成分 (対角項)
        for(int l=2; l<=lmax; l++){
            out(l,l) = std::sqrt( (2.0L*l+1.0L) / (2.0L*l) ) * st * out(l-1,l-1);
        }
        // \bar{P}_{m+1}^m 成分 (副対角項)
        for(int l=1; l<lmax; l++){
            out(l+1,l) = std::sqrt(2.0L*l+3.0L) * x * out(l,l);
        }
        //その他の成分（一般漸化式）
        for(int l=3; l<=lmax; l++){
            for(int m=1; m<l-1; m++){
                long double a_lm = std::sqrt( (2.0L*l+1.0L)*(2.0L*l-1.0L) / (long double)((l+m)*(l-m)) );
                long double b_lm = std::sqrt( (l+m-1.0L)*(l-m-1.0L)*(2.0L*l+1.0L) / ((l+m)*(l-m)*(2.0L*l-3.0L)) );
                out(l,m) = a_lm * x * out(l-1,m) - b_lm * out(l-2,m);
            }
        }
        //--- 後処理 ---
        for(int l=1; l<=lmax; l++){
            for(int m=1; m<=l; m++){
                if(m%2==1){out(l,m) *= -1.0L;} //Condon-Shortley位相因子の適用
                out(l,-m) = out(l,m); ////m<0 領域へのコピー。球面調和関数用なので P_l^|m|
            }
        }
    }

    /**
     * @brief 正規化Legendre陪関数の (l,m) の1点に対応する値を計算
     * @param l_: 次数 (>= 0)
     * @param m_: 磁気量子数 (-l_ <= m_ <= l_)
     * @param x_: cos(theta)
     * @return
     */
    long double legendre_Plm_norm(long l_, long m_, long double x_)
    {
        ThCoeffSH<long double> table(l_);
        legendre_Plm_norm(table, l_, x_);
        return table(l_, m_);
    }


    /**
     * @brief 正規化Legendre陪関数を全 (l,m) について計算
     * @param out: Result object
     * @param lmax: Degree (>= 0)
     * @param theta_rad: Polar angle (rad.)
     */
    void legendre_Plm_cos_norm(ThCoeffSH<long double>& out, long lmax, long double theta_rad)
    {
        const long double  x = std::cos(theta_rad);
        const long double st = std::sin(theta_rad);
        out.Resize(lmax); out.Zero();
        out(0,0) = std::sqrt(0.5L); // \bar{P}_0^0
        if(lmax==0){return;}
        // x ~ +/-1 の場合、値を直接計算して返す
        const long double EPS = 1e-18L; //threshold for considering x exactly ±1
        if(fabsl(1.0L-x)<EPS || fabsl(1.0L+x)<EPS){
            for(int l=1; l<=lmax; l++){
                long double val = std::sqrt( (2.0L*l+1.0L) / 2.0L );
                if(x<0 && (l%2==1)) {out(l,0) = -val;}
                else                {out(l,0) =  val;}
            }
            return;
        }
        //一般的なケース、安定な前進漸化式を複数採用
        out(1,0) =  x * std::sqrt(1.5L); // \bar{P}_1^0
        out(1,1) = st * std::sqrt(3.0L) * 0.5L; // \bar{P}_1^1
        // \bar{P}_l^0成分 (Bonnetの漸化式)
        for(int l=2; l<=lmax; l++){
            long double a_l = std::sqrt( (2.0L*l+1.0L)*(2.0L*l-1.0L) ) / l;
            long double b_l = std::sqrt( (2.0L*l+1.0L)/(2.0L*l-3.0L) ) / l * (l-1.0L);
            out(l,0) = a_l * x * out(l-1,0) - b_l * out(l-2,0);
        }
        // \bar{P}_m^m 成分 (対角項)
        for(int l=2; l<=lmax; l++){
            out(l,l) = std::sqrt( (2.0L*l+1.0L) / (2.0L*l) ) * st * out(l-1,l-1);
        }
        // \bar{P}_{m+1}^m 成分 (副対角項)
        for(int l=1; l<lmax; l++){
            out(l+1,l) = std::sqrt(2.0L*l+3.0L) * x * out(l,l);
        }
        //その他の成分（一般漸化式）
        for(int l=3; l<=lmax; l++){
            for(int m=1; m<l-1; m++){
                long double a_lm = std::sqrt( (2.0L*l+1.0L)*(2.0L*l-1.0L) / (long double)((l+m)*(l-m)) );
                long double b_lm = std::sqrt( (l+m-1.0L)*(l-m-1.0L)*(2.0L*l+1.0L) / ((l+m)*(l-m)*(2.0L*l-3.0L)) );
                out(l,m) = a_lm * x * out(l-1,m) - b_lm * out(l-2,m);
            }
        }
        //--- 後処理 ---
        for(int l=1; l<=lmax; l++){
            for(int m=1; m<=l; m++){
                if(m%2==1){out(l,m) *= -1.0L;} //Condon-Shortley位相因子の適用
                out(l,-m) = out(l,m); ////m<0 領域へのコピー。球面調和関数用なので P_l^|m|
            }
        }
    }

    //球面調和関数用の正規Legendre陪関数
    long double legendre_Plm_cos_norm(long l_, long m_, long double theta_rad)
    {
        ThCoeffSH<long double> table(l_);
        legendre_Plm_cos_norm(table, l_, theta_rad);
        return table(l_, m_);
    }


    /**
     * @brief 2つの陪レジェンドル多項式の値をテーブルから取得して乗算するヘルパー
     */
    long double multiplication(
        const ThCoeffSH<long double>& table
        , const unsigned int l1
        , const int m1
        , const unsigned int l2
        , const int m2)
    {
        return table(l1,m1) * table(l2,m2);
    }


    /**
     * @brief 2つの陪レジェンドル多項式の積をシンプソン法で数値積分する
     * @param l1, m1 1つ目の関数の次数とオーダー
     * @param l2, m2 2つ目の関数の次数とオーダー
     * @param theta_a, theta_b 積分区間 (ラジアン)
     * @param n_steps 積分ステップ数
     * @return 積分結果の近似値
     */
    long double Simpson(
        long l1
        , long m1
        , long l2
        , long m2
        , long double theta_a
        , long double theta_b
        , long n_steps)
    {
        const long lmax = std::max(l1,l2);
        ThCoeffSH<long double> legendre_table(lmax);
        const long double h = (theta_b - theta_a) / n_steps;
        long double sum = 0.0L;

        // 積分区間の始点と終点の値を計算
        legendre_Plm_cos_norm(legendre_table, lmax, theta_a);
        sum += multiplication(legendre_table, l1, m1, l2, m2) * std::sin(theta_a);

        legendre_Plm_cos_norm(legendre_table, lmax, theta_b);
        sum += multiplication(legendre_table, l1, m1, l2, m2) * std::sin(theta_b);

        // 積分区間の中点を計算
        for (int i = 1; i < n_steps; i += 2) {
            long double current_theta = theta_a + i * h;
            legendre_Plm_cos_norm(legendre_table, lmax, current_theta);
            sum += 4.0L * multiplication(legendre_table, l1, m1, l2, m2) * std::sin(current_theta);
        }
        for (int i = 2; i < n_steps - 1; i += 2) {
            long double current_theta = theta_a + i * h;
            legendre_Plm_cos_norm(legendre_table, lmax, current_theta);
            sum += 2.0L * multiplication(legendre_table, l1, m1, l2, m2) * std::sin(current_theta);
        }
        return sum * h / 3.0L;
    }

    void TestOrthonormality(const unsigned int l_max_test)
    {
        const long double pi = std::acos(-1.0L);
        std::cout << "\n--- Testing Orthonormality of legendre_Plm_cos_norm up to l_max = "
                  << l_max_test << " ---" << std::endl;

        // --- 代表的な (l, m) ペアでテストを実行 ---
        for(int l=0; l<=l_max_test; l++){
            // 10刻みとl_max_testの時のみ結果を表示
            if(l%100!=0 && l!=l_max_test && l!=0){continue;}

            // for(int m=0; m<=l; m++){
            //     long double numerical_norm = Simpson(l, m, l, m, 0.0L, pi, 20000);
            //     long double theoretical_norm = 1.0L; // theta積分の理論値
            //     //結果の出力
            //     std::cout << "Norm. Check : l1=" << std::setw(3) << l << ", m1=" << std::setw(3) << m
            //               << " | Integral: " << std::setw(12) << std::scientific << numerical_norm
            //               << " | Theoretical: " << std::setw(12) << std::scientific << theoretical_norm
            //               << " | Diff: " << std::setw(12) << std::scientific << std::abs(numerical_norm - theoretical_norm)
            //               << std::endl;
            // }

            // int m = l;
            int m = l/2;
            try {
                // 1. 正規性のテスト (l1=l, m1=m, l2=l, m2=m)
                // SimpsonメソッドはThLegendreのメンバではないと仮定
                // もしメンバなら legendre_calculator.Simpson(...) と呼び出す
                long double numerical_norm = Simpson(l, m, l, m, 0.0L, pi, 20000);
                long double theoretical_norm = 1.0L; // theta積分の理論値

                std::cout << "Norm. Check : l1=" << std::setw(3) << l << ", m1=" << std::setw(3) << m
                          << " | Integral: " << std::setw(12) << std::scientific << numerical_norm
                          << " | Theoretical: " << std::setw(12) << std::scientific << theoretical_norm
                          << " | Diff: " << std::setw(12) << std::scientific << std::abs(numerical_norm - theoretical_norm)
                          << std::endl;

                //--- 2. 直交性のテスト ---
                // if (l < l_max_test) {
                //     int m = l / 2;
                //     //(a) l が違う場合 (l, m) と (l+1, m)
                //     long double numerical_ortho_l = Simpson(l, m, l + 1, m, 0.0L, pi, 20000);
                //     std::cout << "Ortho. Check: l1=" << std::setw(3) << l << ", m1=" << std::setw(3) << m
                //               << " | l2=" << std::setw(3) << l + 1 << ", m2=" << std::setw(3) << m
                //               << " | Integral: " << std::setw(12) << std::scientific << numerical_ortho_l
                //               << std::endl;
                //     //(b) m が違う場合 (l, m) と (l, m+1)
                //     if (m + 1 <= l) {
                //         long double numerical_ortho_m = Simpson(l, m, l, m + 1, 0.0L, pi, 20000);
                //         std::cout << "Ortho. Check: l1=" << std::setw(3) << l << ", m1=" << std::setw(3) << m
                //                   << " | l2=" << std::setw(3) << l << ", m2=" << std::setw(3) << m + 1
                //                   << " | Integral: " << std::setw(12) << std::scientific << numerical_ortho_m
                //                   << std::endl;
                //     }
                // }
            }
            catch(const std::exception& e){
                std::cerr << "l=" << l << ", m=" << m << " | EXCEPTION: " << e.what() << std::endl;
                return;
            }
        }
    }

};

#endif // TH_LEGENDRE_H
