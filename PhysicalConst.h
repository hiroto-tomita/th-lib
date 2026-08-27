#ifndef PHYSICAL_CONST_H
#define PHYSICAL_CONST_H

/*!
 * \file PhysicalConst.h
 * \brief th_lib で共有する不変な定数。名前空間 cnst に置く。
 *
 * =========================================================
 *  ここに置くもの
 * =========================================================
 * 値が実装の選択に依存しない量だけを置く。数学定数と、国際単位系と原子単位系の
 * 換算係数である。物理定数の出典は CODATA 2018 とする。
 *
 * =========================================================
 *  換算の向き
 * =========================================================
 * 名前が向きを表す。x_to_y は x の単位で表した値に掛けると y の単位になる乗数、
 * x_per_y は 1 y あたりの x の個数、すなわち y の単位で表した値に掛けると
 * x の単位になる乗数である。
 *
 *   V_eV     = V_hartree * cnst::hartree_to_ev
 *   V_hartree= V_eV      / cnst::hartree_to_ev
 *   r_angst  = r_bohr    * cnst::bohr_to_angst
 *   r_bohr   = r_angst   * cnst::bohr_per_angstrom
 *
 * 最後の2行は同じ変換を乗算と除算で書いたものであり、1 ulp の水準で結果が違う。
 * 混在が問題になる経路では、どちらで書くかを呼び出し側で揃えること。
 *
 * =========================================================
 *  ここに置かないもの
 * =========================================================
 * 格子の刻み、モデルの係数、アルゴリズムの切り替え閾値は、選択であって定数では
 * ない。同じ物理を別の刻みで解くこともできるし、別の係数を選ぶこともできる。
 * これらは、選択の根拠を書ける場所 (使う側のヘッダ) に置く。所在は次である。
 *
 *   ThRadialWaveFunction.h  scf_r_min_bohr, scf_r_max_bohr, scf_points (SCF 格子の選択)
 * [ORIG]  *   ThFinalStateRadial.h  kScfRMinBohr, kScfRMaxBohr, kScfPoints (SCF 格子の選択)
 *   ThXalphaPotential.h   kAlphaSlater, kAlphaGaspar, kAlphaEmpirical (モデルの係数)
 *                         kGridRMinMax, kGridRMaxMin (格子への要求)
 *   ThRadialBoundState.h  kDecayCut (打ち切り)
 *   th_bessel.h           small_x_threshold, bessel_series_limit,
 *                         bessel_small_x_threshold (級数と漸化式の切り替え)
 *   ThMapAPotential.h     kRootTag (XML の書式)
 *
 * =========================================================
 *  M_PI を持たない
 * =========================================================
 * 本ヘッダは S7a の時点では M_PI の互換シムを持っていたが、S7c で th_lib と
 * MSPEA の M_PI をすべて cnst::pi へ寄せたので廃止した。
 * double の式では static_cast<double>(cnst::pi) と書く。従来の M_PI のリテラル
 * 3.14159265358979323846 は pi との差が 2.6e-21 で double の ulp (4.4e-16) より
 * 遥かに小さく、double へ落とすと全ビット一致する。float も同じである。
 *
 * =========================================================
 *  依存
 * =========================================================
 * 他の th_lib ヘッダを1本も include しない。どのヘッダからも先頭で取り込めるよう、
 * 循環の余地を作らない。
 */

namespace cnst {

// ---------------------------------------------------------------------
//  数学定数
// ---------------------------------------------------------------------
//! 円周率。long double (仮数64ビット) の精度で持つ
inline constexpr long double pi = 3.14159265358979323846264338327950288L;

//! Euler-Mascheroni 定数 gamma_E = -Gamma'(1)
inline constexpr long double euler_mascheroni = 0.5772156649015328606065120900824024310421593359L;

// ---------------------------------------------------------------------
//  単位換算 (CODATA 2018)
// ---------------------------------------------------------------------
//! 1 Hartree = 27.211386245988(53) eV
inline constexpr long double hartree_to_ev = 27.211386245988L;

//! 1 Bohr = 0.529177210903(80) Angstrom
inline constexpr long double bohr_to_angst = 0.529177210903L;

// ---------------------------------------------------------------------
//  多重散乱層が使う double の逆数
// ---------------------------------------------------------------------
/*
 *  ThMultipleScattering と ThMspeaStage1 は double で計算する。
 *
 *  式を 1.0 / static_cast<double>(x) の形に固定するのは、S7a (3af24a3) が
 *  ThMultipleScattering へ導入し S7c (61acb07) がここへ移した式と字面が同一
 *  だからである。cnst への移設が値を保つことが、測定ではなく字面から従う。
 *  S7a より前 (74074cd) の式は 1.0 / 0.529177 と 1.0 / 27.2114 で、static_cast も
 *  無ければ被除数の桁数も違い、値も相対 4.0e-7 ずれる。参照先を取り違えないこと。
 *
 *  以下 A = 1.0 / static_cast<double>(x)、B = static_cast<double>(1.0L / x) と
 *  書く。この2定数については A と B が一致する。実測 (コンパイル時の定数畳み込みと
 *  volatile 経由の実行時評価の双方) で bohr が 3ffe3c5175faa1ce、hartree が
 *  3fa2d0cea1ca09c4 と全ビット一致する。ただしこれはこの2つの値の性質であって
 *  一般則ではない。x = 1 + i * 1e-7 を走査すると A != B になる x はすぐ見つかる
 *  (i = 1, 2, 3 など) 。式を変える場合は測り直すこと。
 *
 * [ORIG] *  式を 1.0 / static_cast<double>(x) の形に固定するのは、S7a 以前に
 * [ORIG] *  ThMultipleScattering が持っていた式と字面が同一だからである。cnst への移設が
 * [ORIG] *  値を保つことが、測定ではなく字面から従う。
 * [ORIG] *  この2定数については、long double で逆数を取ってから double へ落としても
 * [ORIG] *  結果は変わらない。実測 (コンパイル時の定数畳み込みと volatile 経由の実行時
 * [ORIG] *  評価の双方) で bohr が 3ffe3c5175faa1ce、hartree が 3fa2d0cea1ca09c4 と
 * [ORIG] *  全ビット一致する。ただしこれはこの2つの値の性質であって一般則ではない。
 * [ORIG] *  x = 1 + i * 1e-7 を走査すると A != B になる x はすぐ見つかる。式を変える
 * [ORIG] *  場合は測り直すこと。
 *
 * [ORIG] *  ThMultipleScattering と ThMspeaStage1 は double で計算する。逆数を long double
 * [ORIG] *  で取ってから double へ落とすと、double へ落としてから逆数を取る場合と 1 ulp
 * [ORIG] *  違う。後者を採り、式と型を上の2定数から独立に固定する。
 */
//! 1 Angstrom あたりの Bohr の個数。r_bohr = r_angst * bohr_per_angstrom
// [ORIG] //! 1 Bohr あたりの Angstrom の逆数。r_bohr = r_angst * bohr_per_angstrom
inline constexpr double bohr_per_angstrom = 1.0 / static_cast<double>(bohr_to_angst);

//! 1 eV あたりの Hartree の個数。E_hartree = E_eV * hartree_per_ev
// [ORIG] //! 1 Hartree あたりの eV の逆数。E_hartree = E_eV * hartree_per_ev
inline constexpr double hartree_per_ev = 1.0 / static_cast<double>(hartree_to_ev);

} // namespace cnst

#endif // PHYSICAL_CONST_H
