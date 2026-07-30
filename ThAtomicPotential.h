#ifndef TH_ATOMIC_POTENTIAL_H
#define TH_ATOMIC_POTENTIAL_H

/*!
 * \file ThAtomicPotential.h
 * \brief Muffin-tin atomic potential in atomic units.
 *
 * Unit system: ATOMIC UNITS (a.u.)
 *   Length  : Bohr  (a0 = 5.29177e-11 m)
 *   Energy  : Hartree  (1 H = 27.2114 eV)
 *   Charge  : elementary charge  e = 1
 *   Mass    : electron mass  m_e = 1
 *   hbar    : 1
 *
 * Coulomb potential: V(r) = -Z / r  [Hartree],  r in Bohr
 * Muffin-tin model: V(r) = -Z/r for r <= a_bohr,  V(r) = 0 for r > a_bohr.
 *
 * Conversion constants (for display):
 *   1 Hartree = 27.2114 eV
 *   1 Bohr    = 0.529177 Angstrom
 */

#include <vector>
#include <cmath>
#include <stdexcept>

//! 変換定数 (表示用)
constexpr long double kHartreeToEV = 27.2114L;   // 1 Hartree = 27.2114 eV
constexpr long double kBohrToAngst = 0.529177L;  // 1 Bohr = 0.529177 Angstrom

/*!
 * \brief マフィンティン型原子ポテンシャルを保持するクラス（原子単位系）。
 *
 * 動径グリッド r_bohr[] とポテンシャル値 V_hartree[] を保持する。
 * GetV() で任意の r における V(r) を線形補間して返す。
 */
class ThAtomicPotential
{
public:
    int Z; //原子番号
    long double a_bohr; //マフィンティン球半径 [Bohr]
    std::vector<long double> r_bohr; //動径グリッド [Bohr]
    std::vector<long double> V_hartree; //ポテンシャル値 [Hartree]（引力は負）

    ThAtomicPotential() : Z(1), a_bohr(5.0L) {}

    /*!
     * \brief クーロンポテンシャル V(r) = -Z/r を等間隔グリッドで初期化する。
     *
     * \param Z_ 原子番号
     * \param a_bohr_ マフィンティン半径 [Bohr]
     * \param r0 グリッド開始点 [Bohr]（デフォルト 1e-4）
     * \param N グリッド点数（デフォルト 2000）
     */
    void InitCoulomb(
        int Z_, long double a_bohr_,
        long double r0 = 1.0e-4L, int N = 2000)
    {
        if(N<2){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: N < 2");
        }
        if(r0<=0.0L){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: r0 <= 0");
        }
        if(a_bohr_<=r0){
            throw std::invalid_argument("ThAtomicPotential::InitCoulomb: a_bohr <= r0");
        }
        Z = Z_;
        a_bohr = a_bohr_;
        r_bohr.resize(N);
        V_hartree.resize(N);
        const long double step = (a_bohr_ - r0) / static_cast<long double>(N-1);
        for(int i=0; i<N; ++i){
            long double r = r0 + static_cast<long double>(i) * step;
            r_bohr[i] = r;
            V_hartree[i] = -static_cast<long double>(Z_) / r;
        }
    }

    /*!
     * \brief r [Bohr] における V(r) [Hartree] を線形補間で返す。
     *
     * r < r_bohr.front() または r > a_bohr の場合は 0 を返す。
     */
    long double GetV(long double r) const
    {
        if(r_bohr.empty()) return 0.0L;
        if(r < r_bohr.front() || r > a_bohr) return 0.0L;
        // バイナリサーチで区間を特定
        int lo = 0, hi = static_cast<int>(r_bohr.size()) - 1;
        while(hi - lo > 1){
            int mid = (lo + hi) / 2;
            if(r_bohr[mid] <= r) lo = mid;
            else                 hi = mid;
        }
        // 線形補間
        long double dr = r_bohr[hi] - r_bohr[lo];
        if(dr <= 0.0L) return V_hartree[lo];
        long double t = (r - r_bohr[lo]) / dr;
        long double ret = V_hartree[lo]*(1.0L-t) + V_hartree[hi]*t;
        return ret;
    }
};

#endif // TH_ATOMIC_POTENTIAL_H
