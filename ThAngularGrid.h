/*!
 * \file ThAngularGrid.h
 * \brief 正距円筒図法 (equidistant cylindrical) の角度グリッド生成。
 *
 * 規約 (TMSP62 / 3D-AIR-IMAGEのECマップと同一):
 *   - 行 = theta (0..180 deg、nTheta行、行irのtheta = 180*ir/(nTheta-1))
 *   - 列 = phi   (0..360 deg、nPhi列、列icのphi = 360*ic/nPhi)
 *   - stepで間引いたサブグリッドも同じ規約 (再構成用の画素削減)。
 *
 * [NEW 2026-07-17] MSPEA main.cppのMakeAngularGridを移設。
 */

#ifndef TH_ANGULAR_GRID_H
#define TH_ANGULAR_GRID_H

#include <Eigen/Dense>
#include <cmath>
#include <vector>

#include "PhysicalConst.h"

class ThAngularGrid
{
public:
    using MatR = Eigen::MatrixXd;
    using VecR = Eigen::VectorXd;

    /*!
     * \brief 正距円筒グリッド (間引き対応) を生成する。
     * \param nTheta [in]  行数 (theta 0..180 deg)
     * \param nPhi   [in]  列数 (phi 0..360 deg)
     * \param step   [in]  間引き幅 (1 = 全画素)
     * \param khat   [out] 単位方向ベクトル (3, Np)
     * \param th     [out] theta [rad] (Np)
     * \param ph     [out] phi [rad] (Np)
     * \param pixRow [out] 各点の元グリッド行番号
     * \param pixCol [out] 各点の元グリッド列番号
     */
    static void MakeEquidistantCylindrical(
        int nTheta, int nPhi, int step,
        MatR &khat, VecR &th, VecR &ph,
        std::vector<int> &pixRow, std::vector<int> &pixCol)
    {
        std::vector<double> thetas, phis;
        std::vector<int> rows, cols;
        for(int ir = 0; ir < nTheta; ir += step)
            for(int ic = 0; ic < nPhi; ic += step){
                thetas.push_back(static_cast<double>(cnst::pi)*ir/(nTheta - 1));
                phis.push_back(2.0*static_cast<double>(cnst::pi)*ic/nPhi);
                rows.push_back(ir); cols.push_back(ic);
            }
        const Eigen::Index Np = (Eigen::Index)thetas.size();
        khat.resize(3, Np); th.resize(Np); ph.resize(Np);
        for(Eigen::Index p = 0; p < Np; ++p){
            th(p) = thetas[(std::size_t)p]; ph(p) = phis[(std::size_t)p];
            khat(0, p) = std::sin(th(p))*std::cos(ph(p));
            khat(1, p) = std::sin(th(p))*std::sin(ph(p));
            khat(2, p) = std::cos(th(p));
        }
        pixRow = rows; pixCol = cols;
    }
};

#endif // TH_ANGULAR_GRID_H
