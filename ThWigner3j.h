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
 * 整数の j の Wigner 3j 記号 (j1 j2 j3 | m1 m2 m3) を、WIGXJPF の calc_3j_long_double で求める。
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
    }

private:
    //扱う j の上限
    static constexpr int kJMax = 2000;

    //WIGXJPF の階乗テーブルの状態 (プロセスで1つ)
    struct WigxjpfTable{
        std::shared_mutex mtx;
        int maxJ = -1;      //表が覆う j の上限 (表の最大の階乗は 3*maxJ+1。wigxjpf.h L62)
        unsigned gen = 0;   //表を作り直した回数
    };

    //クラスの中で定義した関数の static なので、すべての翻訳単位で1つになる
    static WigxjpfTable& WTable()
    {
        static WigxjpfTable t;
        return t;
    }

    //WIGXJPF の作業配列 (スレッドごとに1つ)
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

    /*
     * 選択則を満たす組を WIGXJPF の calc_3j_long_double で計算する。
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
