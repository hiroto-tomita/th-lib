#ifndef THWIGNER3J_H
#define THWIGNER3J_H

#include <cmath>
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <mutex>
#include <shared_mutex>
#include "wigxjpf.h"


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
 * [ORIG]  * DLMF §34.2、§34.3 に従い、整数の j の Wigner 3j 記号 (j1 j2 j3 | m1 m2 m3) を求める。
 * [ORIG]  * 半整数の j は扱わない。
 * [ORIG]  *
 * [ORIG]  * 非ゼロの必要条件 (当たれば計算せずに厳密な 0 を返す):
 * [ORIG]  *   1. m1 + m2 + m3 = 0 (DLMF 34.2.3)
 * [ORIG]  *   2. 三角条件 |j1-j2| <= j3 <= j1+j2 (34.2.1)
 * [ORIG]  *   3. |mi| <= ji (i=1,2,3) (34.2.2)
 * [ORIG]  *   4. m1 = m2 = m3 = 0 のときは j1+j2+j3 が偶数 (34.3.5)
 * [ORIG]  *
 * [ORIG]  * 計算法:
 * [ORIG]  *   - m1 = m2 = m3 = 0 は閉形式 34.3.5 で求める。符号交代の和を使わない。
 * [ORIG]  *   - それ以外は Racah の1重和 34.2.4 (Δ は 34.2.5) で求める。
 * [ORIG]  *     最初の項 (s = s_min) を n! と sqrt(n!) の表から作り、続く項は 34.2.6 の 3F2 の項比
 * [ORIG]  *       t_{s+1}/t_s = -(j1+j2-j3-s)(j1-m1-s)(j2+m2-s) / [(s+1)(j3-j2+m1+s+1)(j3-j1-m2+s+1)]
 * [ORIG]  *     を掛けて作る。項比の分子と分母は整数の積で、long double で厳密に表せる。exp と log は使わない。
 * [ORIG]  *   - n! と sqrt(n!) の表は、n! が long double に収まる n <= kFactMax (= 1754) で作る。
 * [ORIG]  *     関数内の static const として初回に1度だけ作る (C++11 の初期化の規則でスレッド安全) 。
 * [ORIG]  *   - J+1 > kFactMax (J = j1+j2+j3) のときは、旧の式 (対数階乗と exp) で計算する。
 * [ORIG]  *     対数階乗の表は呼び出しの中で作り、共有の可変状態を持たない。
 * [S1.3.6-r2] 整数の j の Wigner 3j 記号 (j1 j2 j3 | m1 m2 m3) を、WIGXJPF の calc_3j_long_double で求める。
 * 半整数の j は扱わない。
 *
 * 非ゼロの必要条件 (満たさなければ計算せずに厳密な 0 を返す):
 *   1. m1 + m2 + m3 = 0 (DLMF 34.2.3)
 *   2. 三角条件 |j1-j2| <= j3 <= j1+j2 (34.2.1)
 *   3. |mi| <= ji (i=1,2,3) (34.2.2)
 *   4. m1 = m2 = m3 = 0 のときは j1+j2+j3 が偶数 (34.3.5)
 *
 * 計算法:
 *   - WIGXJPF は階乗を素因数の指数の列で表し、Racah の1重和 (34.2.4) の各項を多語長の整数で厳密に足す。
 *     丸めは、最後に平方根の因子を掛けて浮動小数点数にする段にだけ入る。符号の交代による桁落ちは起きない。
 *   - 出典: H. T. Johansson and C. Forssén, "Fast and Accurate Evaluation of Wigner 3j, 6j, and 9j Symbols
 *     Using Prime Factorization and Multiword Integer Arithmetic", SIAM J. Sci. Comput. 38(1), A376-A384 (2016),
 *     doi:10.1137/15M1021908。
 *   - ライブラリ: WIGXJPF 1.15 (C:/rep/cpp/wigxjpf-1.15、LGPL v3 以降)。
 *
 * 精度 (2026-12-08 実測。calc_3j_long_double を直接呼んだ値):
 *   - 参照は、DLMF 34.2.4 を Python の整数と有理数で厳密に評価し、平方根だけを 60 桁の decimal で取った値。
 *     34.2.6 で独立に作った値と、1,010 組で一致した。
 *   - 0 でない値の最大相対誤差は、max j <= 200 の 180,519 組で 1.815e-19、max j が 50-1000 の 1,000 組で 1.651e-19。
 *   - 厳密値が 0 の組では、厳密な 0 を返した。
 *
 * j の上限と記憶:
 *   - 選択則を満たし max(j1,j2,j3) > kJMax (= 2000) の組は、std::out_of_range を投げる。
 *   - 階乗の表はプロセスで1つ。必要な j まで広げ (新しい上限は max(j, 2*旧の上限, 32) を kJMax で抑えた値)、
 *     上限 2000 で 37.6 MB。作業配列はスレッドごとに1つで、上限 2000 で 6.3 MB。
 *
 * スレッド:
 *   - 表は std::shared_mutex で守る。計算中は共有ロックを取り、表を広げるときだけ排他ロックを取る。
 *   - 作業配列は thread_local で、表を広げた後の最初の呼び出しで作り直す。スレッドの終了で解放する。
 *
 * 注意:
 *   - WIGXJPF は誤りを exit(1) で扱う。表と作業配列はこのクラスが足りるように用意するので、
 *     残る exit(1) はメモリの確保の失敗だけである。
 *   - このヘッダを読む翻訳単位には、WIGXJPF の inc/ のインクルードパスと、ライブラリ wigxjpf のリンクが要る。
 *   - std::shared_mutex を使うので、C++17 以降が要る。
 *
 * Schulten-Gordon の漸化 (K. Schulten and R. G. Gordon, J. Math. Phys. 16, 1961 (1975)) は、試作で
 * 最大相対誤差が 1e-15 を超える区間 (max j が 31-60 と 151-200) があったので採らなかった。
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
        //--- [S1.3.6-r2] WIGXJPF で計算する ---
        if(std::max({j1, j2, j3}) > kJMax)
            throw std::out_of_range("ThWigner3j::Compute: max(j1,j2,j3) > 2000.");
        return ComputeWigxjpf(j1, m1, j2, m2, j3, m3);
// [ORIG]         //階乗が long double に収まらないときは対数で計算する
// [ORIG]         if(J+1 > kFactMax) return ComputeLog(j1, m1, j2, m2, j3, m3);
// [ORIG]         const FactTables &tb = Tables();
// [ORIG]         const long double *F  = tb.f.data();
// [ORIG]         const long double *SF = tb.sf.data();
// [ORIG]         //--- (j1 j2 j3 | 0 0 0) の閉形式 (34.3.5) ---
// [ORIG]         if(zero_m){
// [ORIG]             const int g = J/2;
// [ORIG]             const long double num[4] = { SF[J-2*j1], SF[J-2*j2], SF[J-2*j3], F[g] };
// [ORIG]             const long double den[4] = { SF[J+1], F[g-j1], F[g-j2], F[g-j3] };
// [ORIG]             const long double v = RatioOfProducts(num, 4, den, 4);
// [ORIG]             return (g%2 == 0) ? v : -v;
// [ORIG]         }
// [ORIG]         //--- 対数前置因子 ---
// [ORIG]         long double logPre = 0.5L * (
// [ORIG]             LogFact(j1+j2-j3) + LogFact(j1-j2+j3) + LogFact(-j1+j2+j3)
// [ORIG]             - LogFact(j1+j2+j3+1)
// [ORIG]             + LogFact(j1+m1) + LogFact(j1-m1)
// [ORIG]             + LogFact(j2+m2) + LogFact(j2-m2)
// [ORIG]             + LogFact(j3+m3) + LogFact(j3-m3)
// [ORIG]         );
// [ORIG]         //--- ループ範囲 ---
// [ORIG]         //各階乗の引数が非負になる条件から s の範囲を決定
// [ORIG]         int s_min = std::max({0, j2-j3-m1, j1-j3+m2});
// [ORIG]         int s_max = std::min({j1+j2-j3, j1-m1, j2+m2});
// [ORIG]         if(s_max < s_min) return 0.0L;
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
// [ORIG]         //--- Racah 和 (34.2.4) ---
// [ORIG]         //最初の項 |t_{s_min}| = Δ sqrt(Π(j±m)!) / [s! (j1+j2-j3-s)! (j1-m1-s)! (j2+m2-s)! (j3-j2+m1+s)! (j3-j1-m2+s)!]
// [ORIG]         const long double num[9] = {
// [ORIG]             SF[j1+j2-j3], SF[j1-j2+j3], SF[-j1+j2+j3],
// [ORIG]             SF[j1+m1], SF[j1-m1], SF[j2+m2], SF[j2-m2], SF[j3+m3], SF[j3-m3] };
// [ORIG]         const long double den[7] = {
// [ORIG]             SF[J+1],
// [ORIG]             F[s_min], F[j1+j2-j3-s_min], F[j1-m1-s_min], F[j2+m2-s_min],
// [ORIG]             F[j3-j2+m1+s_min], F[j3-j1-m2+s_min] };
// [ORIG]         long double t = RatioOfProducts(num, 9, den, 7);
// [ORIG]         if(s_min%2 != 0) t = -t;
// [ORIG]         long double sum = t;
// [ORIG]         //続く項は項比 (34.2.6) を掛けて作る
// [ORIG]         for(int s=s_min; s<s_max; ++s){
// [ORIG]             const long double a = (long double)(j1+j2-j3-s) * (long double)(j1-m1-s) * (long double)(j2+m2-s);
// [ORIG]             const long double b = (long double)(s+1) * (long double)(j3-j2+m1+s+1) * (long double)(j3-j1-m2+s+1);
// [ORIG]             t = -t * a / b;
// [ORIG]             sum += t;
// [ORIG]         }
// [ORIG]         //--- 全体の位相 (-1)^{j1-j2-m3} ---
// [ORIG]         int parity = std::abs(j1-j2-m3) % 2;
// [ORIG]         return (parity == 1) ? -sum : sum;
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

    //! [S1.3.6-r2] 扱う j の上限
    static constexpr int kJMax = 2000;

    //! [S1.3.6-r2] WIGXJPF の階乗の表の状態 (プロセスで1つ)
    struct WigxjpfTable{
        std::shared_mutex mtx;
        int maxJ = -1;      //表が覆う j の上限 (表の最大の階乗は 3*maxJ+1。wigxjpf.h L62)
        unsigned gen = 0;   //表を作り直した回数
    };

    //! クラスの中で定義した関数の static なので、すべての翻訳単位で1つになる
    static WigxjpfTable& WTable()
    {
        static WigxjpfTable t;
        return t;
    }

    //! [S1.3.6-r2] WIGXJPF の作業配列 (スレッドごとに1つ)
    struct WigxjpfTemp{
        wigxjpf_temp *p = nullptr;
        unsigned gen = 0;   //作ったときの表の gen
        ~WigxjpfTemp(){ wigxjpf_temp_free(p); }
    };

    static WigxjpfTemp& WTemp()
    {
        thread_local WigxjpfTemp t;
        return t;
    }

    /*!
     * [S1.3.6-r2] 選択則を満たす組を WIGXJPF の calc_3j_long_double で計算する。
     * 表と作業配列が足りなければ作り直す。max(j1,j2,j3) <= kJMax は呼び出し側が保証する。
     */
    static long double ComputeWigxjpf(
        int j1, int m1,
        int j2, int m2,
        int j3, int m3)
    {
        const int jmax = std::max({j1, j2, j3});
        WigxjpfTable &tb = WTable();
        std::shared_lock<std::shared_mutex> rd(tb.mtx);
        if(jmax > tb.maxJ){
            //表を広げる。排他ロックを取ってから、もう一度確かめる
            rd.unlock();
            {
                std::unique_lock<std::shared_mutex> wr(tb.mtx);
                if(jmax > tb.maxJ){
                    const int nj = std::min(kJMax, std::max({jmax, 2*tb.maxJ, 32}));
                    wigxjpf_fill_factors(3*nj + 1);
                    tb.maxJ = nj;
                    ++tb.gen;
                }
            }
            rd.lock();
        }
        //作業配列の大きさは表に依存するので、表を作り直した後は作り直す (max_iter は j+1。wigxjpf.h L62)
        WigxjpfTemp &tp = WTemp();
        if(tp.p == nullptr || tp.gen != tb.gen){
            wigxjpf_temp_free(tp.p);
            tp.p = wigxjpf_temp_alloc(tb.maxJ + 1);
            tp.gen = tb.gen;
        }
        long double r = 0.0L;
        calc_3j_long_double(&r, 2*j1, 2*j2, 2*j3, 2*m1, 2*m2, 2*m3, tp.p);
        return r;
    }

// [ORIG]     //! n! が long double に収まる最大の n (1754! ≈ 1.98e4930 < LDBL_MAX ≈ 1.19e4932)
// [ORIG]     static constexpr int kFactMax = 1754;

// [ORIG]     //! n! と sqrt(n!) の表 (n = 0..kFactMax)
// [ORIG]     struct FactTables{
// [ORIG]         std::vector<long double> f;
// [ORIG]         std::vector<long double> sf;
// [ORIG]     };

// [ORIG]     //! 表を初回の呼び出しで1度だけ作る (関数内の static const。C++11 の規則で初期化はスレッド安全)
// [ORIG]     static const FactTables& Tables()
// [ORIG]     {
// [ORIG]         static const FactTables tables = []{
// [ORIG]             FactTables t;
// [ORIG]             t.f.resize(kFactMax+1);
// [ORIG]             t.sf.resize(kFactMax+1);
// [ORIG]             t.f[0]  = 1.0L;
// [ORIG]             t.sf[0] = 1.0L;
// [ORIG]             for(int n=1; n<=kFactMax; ++n){
// [ORIG]                 t.f[n]  = t.f[n-1] * (long double)n;
// [ORIG]                 t.sf[n] = std::sqrt(t.f[n]);
// [ORIG]             }
// [ORIG]             return t;
// [ORIG]         }();
// [ORIG]         return tables;
// [ORIG]     }

// [ORIG]     /*!
// [ORIG]      * num[0..nn-1] の積を den[0..nd-1] の積で割る (各要素は 1 以上)。
// [ORIG]      * 途中の値が long double の範囲を超えないよう、値が 1 以上なら割り、1 未満なら掛ける。
// [ORIG]      */
// [ORIG]     static long double RatioOfProducts(const long double *num, int nn, const long double *den, int nd)
// [ORIG]     {
// [ORIG]         long double v = 1.0L;
// [ORIG]         int i = 0;
// [ORIG]         int k = 0;
// [ORIG]         while(i < nn || k < nd){
// [ORIG]             if(k < nd && (v >= 1.0L || i >= nn)) v /= den[k++];
// [ORIG]             else                                  v *= num[i++];
// [ORIG]         }
// [ORIG]         return v;
// [ORIG]     }

// [ORIG]     /*!
// [ORIG]      * J+1 > kFactMax のときの経路。旧の Compute と同じ式と和の順で計算する。
// [ORIG]      * 対数階乗の表 (旧の LogFact と同じ逐次和) は呼び出しの中で作る。
// [ORIG]      */
// [ORIG]     static long double ComputeLog(
// [ORIG]         int j1, int m1,
// [ORIG]         int j2, int m2,
// [ORIG]         int j3, int m3)
// [ORIG]     {
// [ORIG]         std::vector<long double> lf(j1+j2+j3+2);
// [ORIG]         lf[0] = 0.0L;
// [ORIG]         for(int k=1; k<=j1+j2+j3+1; ++k){
// [ORIG]             lf[k] = lf[k-1] + std::log((long double)k);
// [ORIG]         }
// [ORIG]         long double logPre = 0.5L * (
// [ORIG]             lf[j1+j2-j3] + lf[j1-j2+j3] + lf[-j1+j2+j3]
// [ORIG]             - lf[j1+j2+j3+1]
// [ORIG]             + lf[j1+m1] + lf[j1-m1]
// [ORIG]             + lf[j2+m2] + lf[j2-m2]
// [ORIG]             + lf[j3+m3] + lf[j3-m3]
// [ORIG]         );
// [ORIG]         int s_min = std::max({0, j2-j3-m1, j1-j3+m2});
// [ORIG]         int s_max = std::min({j1+j2-j3, j1-m1, j2+m2});
// [ORIG]         if(s_max < s_min) return 0.0L;
// [ORIG]         long double sum = 0.0L;
// [ORIG]         for(int s=s_min; s<=s_max; ++s){
// [ORIG]             long double logDenom =
// [ORIG]                 lf[s]
// [ORIG]                 + lf[j1+j2-j3-s]
// [ORIG]                 + lf[j1-m1-s]
// [ORIG]                 + lf[j2+m2-s]
// [ORIG]                 + lf[j3-j2+m1+s]
// [ORIG]                 + lf[j3-j1-m2+s];
// [ORIG]             long double term = std::exp(logPre - logDenom);
// [ORIG]             sum += (s%2 == 0) ? term : -term;
// [ORIG]         }
// [ORIG]         int parity = std::abs(j1-j2-m3) % 2;
// [ORIG]         return (parity == 1) ? -sum : sum;
// [ORIG]     }
};

#endif // THWIGNER3J_H
