#ifndef THWIGNER3J_H
#define THWIGNER3J_H

#include <cmath>
#include <vector>
#include <stdexcept>
#include <algorithm>


/**
 * @file ThWigner3j.h
 * @brief Wigner 3j 記号の計算
 *
 * Racah 公式と対数階乗テーブルを用いて Wigner 3j 記号を厳密計算する。
 * 比ゼロ条件:
 *   1. m1 + m2 + m3 = 0
 *   2. 三角条件 |j1-j2| <= j3 <= j1+j2
 *   3. |mi| <= ji (i=1,2,3)
 *   4. j1+j2+j3 が偶数かどうかは(0,0,0)行のみ追加拘束
 */

class ThWigner3j
{
public:
    static long double Compute(
        int j1, int m1,
        int j2, int m2,
        int j3, int m3)
    {
        //--- 選択則チェック ---
        if(m1+m2+m3 != 0)        return 0.0L;
        if(j1<0 || j2<0 || j3<0) return 0.0L;
        if(std::abs(m1)>j1)      return 0.0L;
        if(std::abs(m2)>j2)      return 0.0L;
        if(std::abs(m3)>j3)      return 0.0L;
        //三角条件
        if(j3 < std::abs(j1-j2)) return 0.0L;
        if(j3 > j1+j2)           return 0.0L;
        //--- 対数前置因子 ---
        long double logPre = 0.5L * (
            LogFact(j1+j2-j3) + LogFact(j1-j2+j3) + LogFact(-j1+j2+j3)
            - LogFact(j1+j2+j3+1)
            + LogFact(j1+m1) + LogFact(j1-m1)
            + LogFact(j2+m2) + LogFact(j2-m2)
            + LogFact(j3+m3) + LogFact(j3-m3)
        );
        //--- ループ範囲 ---
        //各階乗の引数が非負になる条件から s の範囲を決定
        int s_min = std::max({0, j2-j3-m1, j1-j3+m2});
        int s_max = std::min({j1+j2-j3, j1-m1, j2+m2});
        if(s_max < s_min) return 0.0L;
        //--- Racah 和 ---
        long double sum = 0.0L;
        for(int s=s_min; s<=s_max; ++s){
            long double logDenom =
                LogFact(s)
                + LogFact(j1+j2-j3-s)
                + LogFact(j1-m1-s)
                + LogFact(j2+m2-s)
                + LogFact(j3-j2+m1+s)
                + LogFact(j3-j1-m2+s);
            long double term = std::exp(logPre - logDenom);
            sum += (s%2 == 0) ? term : -term;
        }
        //--- 全体の位相 (-1)^{j1-j2-m3} ---
        int parity = std::abs(j1-j2-m3) % 2;
        return (parity == 1) ? -sum : sum;
    }

private:
    static long double LogFact(int n)
    {
        static std::vector<long double> table;
        if(n<0) throw std::invalid_argument("ThWigner3j::_LogFact: n < 0.");
        if((int)table.size() <= n){
            int old = (int)table.size();
            table.resize(n+1);
            if(old==0) { table[0] = 0.0L;  old=1; }
            for(int k=old; k<=n; ++k){
                table[k] = table[k-1] + std::log((long double)k);
            }
        }
        return table[n];
    }
};

#endif // THWIGNER3J_H
