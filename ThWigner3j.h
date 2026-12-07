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
 * [ORIG]  * Racah 公式と対数階乗テーブルを用いて Wigner 3j 記号を厳密計算する。
 * [ORIG]  * 比ゼロ条件:
 * [ORIG]  *   1. m1 + m2 + m3 = 0
 * [ORIG]  *   2. 三角条件 |j1-j2| <= j3 <= j1+j2
 * [ORIG]  *   3. |mi| <= ji (i=1,2,3)
 * [ORIG]  *   4. j1+j2+j3 が偶数かどうかは(0,0,0)行のみ追加拘束
 * DLMF §34.2、§34.3 に従い、整数の j の Wigner 3j 記号 (j1 j2 j3 | m1 m2 m3) を求める。
 * 半整数の j は扱わない。
 *
 * 非ゼロの必要条件 (当たれば計算せずに厳密な 0 を返す):
 *   1. m1 + m2 + m3 = 0 (DLMF 34.2.3)
 *   2. 三角条件 |j1-j2| <= j3 <= j1+j2 (34.2.1)
 *   3. |mi| <= ji (i=1,2,3) (34.2.2)
 *   4. m1 = m2 = m3 = 0 のときは j1+j2+j3 が偶数 (34.3.5)
 *
 * 計算法:
 *   - m1 = m2 = m3 = 0 は閉形式 34.3.5 で求める。符号交代の和を使わない。
 *   - それ以外は Racah の1重和 34.2.4 (Δ は 34.2.5) で求める。
 *     最初の項 (s = s_min) を n! と sqrt(n!) の表から作り、続く項は 34.2.6 の 3F2 の項比
 *       t_{s+1}/t_s = -(j1+j2-j3-s)(j1-m1-s)(j2+m2-s) / [(s+1)(j3-j2+m1+s+1)(j3-j1-m2+s+1)]
 *     を掛けて作る。項比の分子と分母は整数の積で、long double で厳密に表せる。exp と log は使わない。
 *   - n! と sqrt(n!) の表は、n! が long double に収まる n <= kFactMax (= 1754) で作る。
 *     関数内の static const として初回に1度だけ作る (C++11 の初期化の規則でスレッド安全) 。
 *   - J+1 > kFactMax (J = j1+j2+j3) のときは、旧の式 (対数階乗と exp) で計算する。
 *     対数階乗の表は呼び出しの中で作り、共有の可変状態を持たない。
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
        //(j1 j2 j3 | 0 0 0) は J が奇数なら 0 (34.3.5)
        const int J = j1+j2+j3;
        const bool zero_m = (m1==0 && m2==0 && m3==0);
        if(zero_m && J%2 != 0)   return 0.0L;
        //階乗が long double に収まらないときは対数で計算する
        if(J+1 > kFactMax) return ComputeLog(j1, m1, j2, m2, j3, m3);
        const FactTables &tb = Tables();
        const long double *F  = tb.f.data();
        const long double *SF = tb.sf.data();
        //--- (j1 j2 j3 | 0 0 0) の閉形式 (34.3.5) ---
        if(zero_m){
            const int g = J/2;
            const long double num[4] = { SF[J-2*j1], SF[J-2*j2], SF[J-2*j3], F[g] };
            const long double den[4] = { SF[J+1], F[g-j1], F[g-j2], F[g-j3] };
            const long double v = RatioOfProducts(num, 4, den, 4);
            return (g%2 == 0) ? v : -v;
        }
// [ORIG]         //--- 対数前置因子 ---
// [ORIG]         long double logPre = 0.5L * (
// [ORIG]             LogFact(j1+j2-j3) + LogFact(j1-j2+j3) + LogFact(-j1+j2+j3)
// [ORIG]             - LogFact(j1+j2+j3+1)
// [ORIG]             + LogFact(j1+m1) + LogFact(j1-m1)
// [ORIG]             + LogFact(j2+m2) + LogFact(j2-m2)
// [ORIG]             + LogFact(j3+m3) + LogFact(j3-m3)
// [ORIG]         );
        //--- ループ範囲 ---
        //各階乗の引数が非負になる条件から s の範囲を決定
        int s_min = std::max({0, j2-j3-m1, j1-j3+m2});
        int s_max = std::min({j1+j2-j3, j1-m1, j2+m2});
        if(s_max < s_min) return 0.0L;
// [ORIG]         //--- Racah 和 ---
// [ORIG]         long double sum = 0.0L;
// [ORIG]         for(int s=s_min; s<=s_max; ++s){
// [ORIG]             long double logDenom =
// [ORIG]                 LogFact(s)
// [ORIG]                 + LogFact(j1+j2-j3-s)
// [ORIG]                 + LogFact(j1-m1-s)
// [ORIG]                 + LogFact(j2+m2-s)
// [ORIG]                 + LogFact(j3-j2+m1+s)
// [ORIG]                 + LogFact(j3-j1-m2+s);
// [ORIG]             long double term = std::exp(logPre - logDenom);
// [ORIG]             sum += (s%2 == 0) ? term : -term;
// [ORIG]         }
        //--- Racah 和 (34.2.4) ---
        //最初の項 |t_{s_min}| = Δ sqrt(Π(j±m)!) / [s! (j1+j2-j3-s)! (j1-m1-s)! (j2+m2-s)! (j3-j2+m1+s)! (j3-j1-m2+s)!]
        const long double num[9] = {
            SF[j1+j2-j3], SF[j1-j2+j3], SF[-j1+j2+j3],
            SF[j1+m1], SF[j1-m1], SF[j2+m2], SF[j2-m2], SF[j3+m3], SF[j3-m3] };
        const long double den[7] = {
            SF[J+1],
            F[s_min], F[j1+j2-j3-s_min], F[j1-m1-s_min], F[j2+m2-s_min],
            F[j3-j2+m1+s_min], F[j3-j1-m2+s_min] };
        long double t = RatioOfProducts(num, 9, den, 7);
        if(s_min%2 != 0) t = -t;
        long double sum = t;
        //続く項は項比 (34.2.6) を掛けて作る
        for(int s=s_min; s<s_max; ++s){
            const long double a = (long double)(j1+j2-j3-s) * (long double)(j1-m1-s) * (long double)(j2+m2-s);
            const long double b = (long double)(s+1) * (long double)(j3-j2+m1+s+1) * (long double)(j3-j1-m2+s+1);
            t = -t * a / b;
            sum += t;
        }
        //--- 全体の位相 (-1)^{j1-j2-m3} ---
        int parity = std::abs(j1-j2-m3) % 2;
        return (parity == 1) ? -sum : sum;
    }

private:
// [ORIG]     static long double LogFact(int n)
// [ORIG]     {
// [ORIG]         static std::vector<long double> table;
// [ORIG]         if(n<0) throw std::invalid_argument("ThWigner3j::_LogFact: n < 0.");
// [ORIG]         if((int)table.size() <= n){
// [ORIG]             int old = (int)table.size();
// [ORIG]             table.resize(n+1);
// [ORIG]             if(old==0) { table[0] = 0.0L;  old=1; }
// [ORIG]             for(int k=old; k<=n; ++k){
// [ORIG]                 table[k] = table[k-1] + std::log((long double)k);
// [ORIG]             }
// [ORIG]         }
// [ORIG]         return table[n];
// [ORIG]     }

    //! n! が long double に収まる最大の n (1754! ≈ 1.98e4930 < LDBL_MAX ≈ 1.19e4932)
    static constexpr int kFactMax = 1754;

    //! n! と sqrt(n!) の表 (n = 0..kFactMax)
    struct FactTables{
        std::vector<long double> f;
        std::vector<long double> sf;
    };

    //! 表を初回の呼び出しで1度だけ作る (関数内の static const。C++11 の規則で初期化はスレッド安全)
    static const FactTables& Tables()
    {
        static const FactTables tables = []{
            FactTables t;
            t.f.resize(kFactMax+1);
            t.sf.resize(kFactMax+1);
            t.f[0]  = 1.0L;
            t.sf[0] = 1.0L;
            for(int n=1; n<=kFactMax; ++n){
                t.f[n]  = t.f[n-1] * (long double)n;
                t.sf[n] = std::sqrt(t.f[n]);
            }
            return t;
        }();
        return tables;
    }

    /*!
     * num[0..nn-1] の積を den[0..nd-1] の積で割る (各要素は 1 以上)。
     * 途中の値が long double の範囲を超えないよう、値が 1 以上なら割り、1 未満なら掛ける。
     */
    static long double RatioOfProducts(const long double *num, int nn, const long double *den, int nd)
    {
        long double v = 1.0L;
        int i = 0;
        int k = 0;
        while(i < nn || k < nd){
            if(k < nd && (v >= 1.0L || i >= nn)) v /= den[k++];
            else                                  v *= num[i++];
        }
        return v;
    }

    /*!
     * J+1 > kFactMax のときの経路。旧の Compute と同じ式と和の順で計算する。
     * 対数階乗の表 (旧の LogFact と同じ逐次和) は呼び出しの中で作る。
     */
    static long double ComputeLog(
        int j1, int m1,
        int j2, int m2,
        int j3, int m3)
    {
        std::vector<long double> lf(j1+j2+j3+2);
        lf[0] = 0.0L;
        for(int k=1; k<=j1+j2+j3+1; ++k){
            lf[k] = lf[k-1] + std::log((long double)k);
        }
        long double logPre = 0.5L * (
            lf[j1+j2-j3] + lf[j1-j2+j3] + lf[-j1+j2+j3]
            - lf[j1+j2+j3+1]
            + lf[j1+m1] + lf[j1-m1]
            + lf[j2+m2] + lf[j2-m2]
            + lf[j3+m3] + lf[j3-m3]
        );
        int s_min = std::max({0, j2-j3-m1, j1-j3+m2});
        int s_max = std::min({j1+j2-j3, j1-m1, j2+m2});
        if(s_max < s_min) return 0.0L;
        long double sum = 0.0L;
        for(int s=s_min; s<=s_max; ++s){
            long double logDenom =
                lf[s]
                + lf[j1+j2-j3-s]
                + lf[j1-m1-s]
                + lf[j2+m2-s]
                + lf[j3-j2+m1+s]
                + lf[j3-j1-m2+s];
            long double term = std::exp(logPre - logDenom);
            sum += (s%2 == 0) ? term : -term;
        }
        int parity = std::abs(j1-j2-m3) % 2;
        return (parity == 1) ? -sum : sum;
    }
};

#endif // THWIGNER3J_H
