#ifndef THIMAGETOSPHERICALHARMONICS_H
#define THIMAGETOSPHERICALHARMONICS_H

#include <cmath>
#include <Eigen/Dense>

#include "th_spherical_harmonics.h"
#include "TmSphericalMappingConvert.h"


/**
 * @class ThImageToSphericalHarmonics
 * @brief 球面投影画像と球面調和関数係数との相互変換を行うクラス
 * @details
 * このクラスは、正距円筒図法などの2D画像で表現された球面上の強度マップを、
 * 実関数形の球面調和関数(SH)係数に展開(順変換)したり、逆にSH係数から
 * 強度マップを合成(逆変換)したりするための機能を提供する。
 * データが部分的に欠損した画像に対応するため、最小二乗法やマッチング追跡法も実装している。
 */
class ThImageToSphericalHarmonics
{
private:
    volatile int Current_, End_; //progress indicator
    const long double pi = std::acos(-1.0L);

protected:
    /**
     * @brief 指定された球面座標における実形SHの基底関数の値を計算する。
     *        コストの高いθ依存部分(正規化Legendre陪多項式)を全ての(l,m)について一括計算し、
     *        その結果を再利用して φ 依存部を乗じることで全成分を効率的に算出。
     * @param out_cos 計算されたコサイン成分の値を格納する行列
     * @param out_sin 計算されたサイン成分の値を格納する行列
     * @param lmax 計算する球面調和関数の最大次数
     * @param theta_rad 球面座標の極角θ (radians)
     * @param phi_rad 球面座標の方位角φ (radians)
     */
    void MapRealSphericalHarmonics(
        TmLDoubleMatrix &out_cos,
        TmLDoubleMatrix &out_sin,
        long lmax,
        long double theta_rad,
        long double phi_rad )
    {
        try
        {
            out_sin.Resize(lmax+1, lmax+1);
            out_cos.Resize(lmax+1, lmax+1);
            ThSphericalHarmonics sh;
            ThCoeffSH<long double> table_Plm;
            sh.GetLTheta(table_Plm, lmax, theta_rad);
            long double coeff = 1.0L / std::sqrt(2.0L*pi);
            long double sqrt2 = std::sqrt(2.0L);
            for(int l=0; l<=lmax; l++)
            {
                out_cos(l,0) = table_Plm(l,0) * coeff;
            }
            for(long m=1; m<=lmax; m++)
            {
                long double cs = std::cos((long double)m * phi_rad);
                long double ss = std::sin((long double)m * phi_rad);
                for(long l=m; l<=lmax; l++)
                {
                    out_cos(l,m) =  sqrt2 * table_Plm(l,m) * coeff * cs;
                    out_sin(l,m) = -sqrt2 * table_Plm(l,m) * coeff * ss;
                }
            }
        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief 球面投影図の各ピクセルに対応する球面座標 (θ,φ) と面積要素（重み）を計算。
     *        SH展開の積分は球面上の面積重みを含む加重和として実装される。
     *        このメソッドはその事前計算として、有効な全ピクセルの (θ, φ, weight) を行列に記録する。
     * @param out_theta  各ピクセルの極角 θ (rad.) を格納する行列
     * @param out_phi    各ピクセルの方位角 φ (rad.) を格納する行列
     * @param out_weight 各ピクセルが球面上で占める面積重みを格納する行列
     * @param in_hologram 球面投影画像（値が 0bのピクセルは欠損とみなし計算から除外）
     * @param projection 投影法を指定する文字列
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     */
    void CreateThetaPhiWeightMap(
        TmLDoubleMatrix &out_theta,
        TmLDoubleMatrix &out_phi,
        TmLDoubleMatrix &out_weight,
        TmLDoubleMatrix &in_hologram,
        const std::string projection )
    {
        try
        {
            long double ux, uy, uz, weight;
            TmConvertAzimuthalEquidistantMap caem;
            TmConvertEquidistantCylindricalMap cecm;
            TmSphericalMappingConvert *pcm;
            //Select Map Converter based on projection
            if(projection==SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT)
            {
                pcm = &caem;
            }else if(projection==SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL)
            {
                pcm = &cecm;
            }else
            {
                throw(std::runtime_error("Mapping type is not supported."));
            }
            //Initialize Output Matrices
            const long imgSizeX = in_hologram.GetColSize();
            const long imgSizeY = in_hologram.GetRowSize();
            out_theta.ResizeSameSize(in_hologram);  out_theta.Zero();
            out_phi.ResizeSameSize(in_hologram);    out_phi.Zero();
            out_weight.ResizeSameSize(in_hologram); out_weight.Zero();
            long double *p_theta  =   out_theta.GetContentPointer();
            long double *p_phi    =     out_phi.GetContentPointer();
            long double *p_weight =  out_weight.GetContentPointer();
            long double *p_img    = in_hologram.GetContentPointer();
            const long psize = in_hologram.GetContentPointerSize();
            //Loop through each pixel of the image
            for(long idx=0; idx<psize; idx++)
            {
                if(p_img[idx]==0.0L) continue;
                //1次元インデックスから2次元座標 (pixx, pixy) を復元
                long pixx = idx % imgSizeX;
                long pixy = idx / imgSizeX;
                bool flg = pcm->PixToUVec(
                    ux, uy, uz, weight,
                    (long double)pixx,
                    (long double)pixy,
                    imgSizeX, imgSizeY);
                if(!flg) continue;
                long double theta_rad = std::acos(uz);
                long double phi_rad = std::atan2(uy,ux);
                if(phi_rad<0) phi_rad += 2.0L * pi;
                p_theta[idx]  = theta_rad;
                p_phi[idx]    = phi_rad;
                p_weight[idx] = weight;
            }
        }catch(...)
        {
            throw;
        }
    }

public:
    ThImageToSphericalHarmonics()
    {
        Current_=0,  End_=0;
    }

    void status(int &current, int &end) const
    {
        current=Current_;  end=End_;
    }

    long GetIndexByLM(long l, long m)
    {
        long index = l*l+l+m;
        return index;
    }

    /**
     * @brief 実SHの展開係数から球面投影図を合成（逆変換）。
     *        各ピクセルに対応する球面座標を算出し、
     *        全基底 Y_lm と係数の積の和をピクセル値として書き込む。
     * @param out_hologram    合成された球面投影図
     * @param in_coeffRealSH  実SH展開係数
     * @param resolution      生成画像の解像度 (degree/pixel)
     * @param projection      生成画像の投影法
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param isTerminated 処理を中断するためのフラグ
     */
    void ConvertCoeffRealSHToHologram(
        TmFloatMatrix &out_hologram,
        const ThCoeffSH<long double> &in_coeffRealSH,
        long double resolution,
        const std::string projection,
        volatile bool &isTerminated )
    {
        try
        {
            //--- Select map converter and determine output image size ---
            TmConvertAzimuthalEquidistantMap   caem;
            TmConvertEquidistantCylindricalMap cecm;
            TmSphericalMappingConvert *pcm;
            auto &out = out_hologram;
            const auto &coeffs = in_coeffRealSH;
            const long lmax = coeffs.GetLMax();
            if(projection==SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT)
            {
                pcm = &caem;
                long size = std::floor((180.0L / resolution) + 1.5L);
                out.Resize(size,size);
            }else if(projection==SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL)
            {
                pcm = &cecm;
                long xsize = std::floor(360.0L / resolution + 0.5L);
                long ysize = std::floor(180.0L / resolution + 1.5L);
                out.Resize(xsize, ysize);
            }else
            {
                throw(std::runtime_error("Mapping type is not supported."));
            }
            out.Zero();
            //--- Loop through each pixel of the destination image ---
            long double ux, uy, uz, weight;
            const long imgSizeX = out.GetColSize();
            const long imgSizeY = out.GetRowSize();
            End_ = imgSizeY;
            for(long y=0; y<imgSizeY; y++)
            {
                Current_ = y;  //Update progress indicator
                if(isTerminated) break;
                for(long x=0; x<imgSizeX; x++)
                {
                    bool flg = pcm->PixToUVec(
                        ux, uy, uz, weight,
                        (long double)x,
                        (long double)y,
                        imgSizeX, imgSizeY);
                    if(!flg) continue;
                    //球面投影図の各ピクセルに対応する球面上の座標(x,y,z)を指す単位ベクトルと面積要素みを取得
                    //Convert 3D unit vector to spherical coordinates.
                    long double theta_rad = std::acos(uz);
                    long double phi_rad   = std::atan2(uy,ux);
                    ThSphericalHarmonics sh;
                    ThCoeffSH<long double> basis;
                    sh.GetSphericalHarmonicsReal(basis, lmax, theta_rad, phi_rad);
                    long double total = 0.0L;
                    //Spherical Harmonics of Real Part.
                    for(long l=0; l<=lmax; l++)
                    {
                        for(long m=-l; m<=l; m++)
                        {
                            total += basis(l,m) * coeffs(l,m);
                        }
                    }
                    out(x,y) = total;
                }
            }
        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief 複素SHの展開係数から球面投影図を合成（逆変換）。
     *        各ピクセルに対応する球面座標を算出し、
     *        全基底 Y_lm と係数の積の和をピクセル値として書き込む。
     * @param out_hologram    合成された球面投影図（複素行列）
     * @param in_coeffSH      複素SH展開係数
     * @param resolution      生成画像の解像度 (degree/pixel)
     * @param projection      生成画像の投影法
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param isTerminated 処理を中断するためのフラグ
     */
    void ConvertCoeffSHToHologram(
        TmLComplexMatrix &out_hologram,
        const ThCoeffSH<std::complex<long double>> &in_coeffSH,
        long double resolution,
        const std::string projection,
        volatile bool &isTerminated )
    {
        try
        {
            //Select map converter and determine output image size
            TmConvertAzimuthalEquidistantMap   caem;
            TmConvertEquidistantCylindricalMap cecm;
            TmSphericalMappingConvert *pcm;
            TmLComplexMatrix &out = out_hologram;
            const auto &coeffs = in_coeffSH;
            const long lmax = coeffs.GetLMax();
            if(projection==SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT)
            {
                pcm = &caem;
                long size = std::floor((180.0L / resolution) + 1.5L);
                out.Resize(size, size);
            }else if(projection==SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL)
            {
                pcm = &cecm;
                long xsize = std::floor(360.0L / resolution + 0.5L);
                long ysize = std::floor(180.0L / resolution + 1.5L);
                out.Resize(xsize, ysize);
            }else
            {
                throw(std::runtime_error("Mapping type is not supported."));
            }
            out.Zero();
            //Loop through each pixel of the destination image
            long double ux, uy, uz, weight;
            const long imgSizeX = out.GetColSize();
            const long imgSizeY = out.GetRowSize();
            End_ = imgSizeY;
            for(long y=0; y<imgSizeY; y++)
            {
                Current_ = y;  //Update progress indicator
                if(isTerminated) {break;}
                for(long x=0; x<imgSizeX; x++)
                {
                    //球面投影図の各ピクセルに対応する球面上の座標(x,y,z)を指す単位ベクトルと面積要素みを取得
                    bool flg = pcm->PixToUVec(
                        ux, uy, uz, weight,
                        (long double)x,
                        (long double)y,
                        imgSizeX, imgSizeY);
                    if(!flg) continue;
                    //Convert 3D unit vector to spherical coordinates.
                    long double theta_rad = std::acos(uz);
                    long double phi_rad   = std::atan2(uy,ux);
                    ThSphericalHarmonics sh;
                    ThCoeffSH<std::complex<long double>> basis;
                    sh.GetSphericalHarmonics(basis, lmax, theta_rad, phi_rad);
                    std::complex<long double> total = 0;
                    //Spherical Harmonics of Real Part.
                    for(long l=0; l<=lmax; l++)
                    {
                        for(long m=-l; m<=l; m++)
                        {
                            total += basis(l,m) * coeffs(l,m);
                        }
                    }
                    out(x,y) = total;
                }
            }

        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief 実SH展開係数を可視化用の2D画像にマッピングする。
     *        出力される画像は lmax+1 行 2*(lmax+1)+1 列であり、
     *        両端にバッファが1列ずつある。
     *        縦軸は方位量子数 l に、横軸は中心を0とした磁気量子数 m に対応する。
     * @param out_coeffImage      変換後の係数画像
     * @param in_coeffRealSH 実SH展開係数
     */
    void ConvertCoeffRealSHToCoeffSHImage(
        TmFloatMatrix &out_coeffImage,
        ThCoeffSH<long double> &in_coeffRealSH)
    {
        try
        {
            const long lmax = in_coeffRealSH.GetLMax();
            out_coeffImage.Resize(2*(lmax+1) + 1, lmax+1);
            out_coeffImage.Zero();
            for(long l=0; l<=lmax; l++)
            {
                for(long m=-l; m<=l; m++)
                {
                    out_coeffImage(lmax+1+m, l) = in_coeffRealSH(l,m);
                }
            }
        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief 複素SH展開係数を可視化用の2D画像にマッピングする。
     *        出力される画像は lmax+1 行 2*(lmax+1)+1 列であり、
     *        両端にバッファが1列ずつある。
     *        縦軸は方位量子数 l に、横軸は中心を0とした磁気量子数 m に対応する。
     * @param out_coeffImage 変換後の係数画像
     * @param in_coeffSH     複素SH展開係数
     */
    void ConvertCoeffSHToCoeffSHImage(
        TmLComplexMatrix &out_coeffImage,
        const ThCoeffSH<std::complex<long double>> &in_coeffSH)
    {
        try
        {
            const long lmax = in_coeffSH.GetLMax();
            out_coeffImage.Resize(2*(lmax+1)+1, lmax+1); out_coeffImage.Zero();
            for(long l=0; l<(lmax+1); l++)
            {
                for(long m=-l; m<=l; m++)
                {
                    out_coeffImage((lmax+1)+m, l) = in_coeffSH(l,m);
                }
            }
        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief 係数画像を実SH展開係数コンテナ（配列）に変換する。
     * @param out_coeffRealSH 実SH展開係数コンテナ
     * @param in_coeffImage 係数画像
     */
    void ConvertCoeffSHImageToCoeffRealSH(
        ThCoeffSH<long double> &out_coeffRealSH,
        TmFloatMatrix &in_coeffImage)
    {
        try
        {
            const long n_row = in_coeffImage.GetRowSize();
            const long n_col = in_coeffImage.GetColSize();
            if(2*n_row+1 != n_col)
            {
                throw(std::runtime_error("This image is not Spherical Harmonics data"));
            }
            out_coeffRealSH.Resize(n_row-1); //lmax
            out_coeffRealSH.Zero();
            for(long l=0; l<n_row; l++)
            {
                for(long m=-l; m<=l; m++)
                {
                    out_coeffRealSH(l,m) = in_coeffImage(n_row+m,l);
                }
            }

        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief 係数画像を複素SH展開係数コンテナ（配列）に変換する。
     * @param out_coeffSH 複素SH展開係数コンテナ
     * @param in_coeffImage （複素）係数画像
     */
    void ConvertCoeffSHImageToCoeffSH(
        ThCoeffSH<std::complex<long double>> &out_coeffSH,
        TmLComplexMatrix &in_coeffImage)
    {
        try
        {
            const long n_row = in_coeffImage.GetRowSize();
            const long n_col = in_coeffImage.GetColSize();
            if(2*n_row+1 != n_col)
            {
                throw(std::runtime_error("This image is not Spherical Harmonics data"));
            }
            out_coeffSH.Resize(n_row - 1); //lmax
            out_coeffSH.Zero();
            for(long l=0; l<n_row; l++)
            {
                for(long m=-l; m<=l; m++)
                {
                    out_coeffSH(l,m) = in_coeffImage(n_row+m,l);
                }
            }

        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief [順変換] 球面投影図から実SH展開係数を計算し、係数画像として返す。
     * @param[out] out_coeffImage 係数画像
     * @param[out] out_errorImage 残差画像
     * @param[in] in_hologram 入力となる球面投影図
     * @param[in] lmax 計算するSHの最大次数
     * @param[in] projection 画像の投影法
     *            "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *            "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param[in] isZeroMask データ欠損（ゼロマスク）を考慮するか
     *            (true: MP法、false: 積分法)
     * @param[in] isTerminated 処理を中断するためのフラグ
     * @details
     */
    void ConvertHologramToCoeffRealSHImage(
        TmFloatMatrix &out_coeffImage,
        TmFloatMatrix &out_errorImage,
        TmFloatMatrix &in_hologram,
        long lmax,
        const std::string projection,
        bool isZeroMask,
        volatile bool &isTerminated )
    {
        try
        {
            ThCoeffSH<long double> coeffRealSH;
            if(isZeroMask)
            {
                ConvertHologramToCoeffRealSHMP(
                    coeffRealSH,
                    in_hologram,
                    lmax,
                    projection,
                    isTerminated );
            }else
            {
                ConvertHologramToCoeffRealSHNormal(
                    coeffRealSH,
                    in_hologram,
                    lmax,
                    projection,
                    isTerminated );
            }
            ConvertCoeffRealSHToCoeffSHImage(out_coeffImage, coeffRealSH);

        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief [順変換] 球面投影図から複素SH展開係数を計算し、係数画像として返す。
     * @param[out] out_coeffImage 係数画像
     * @param[out] out_errorImage 残差画像
     * @param[in] in_hologram 入力となる球面投影図
     * @param[in] lmax 計算するSHの最大次数
     * @param[in] projection 画像の投影法
     *            "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *            "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param[in] isZeroMask データ欠損（ゼロマスク）を考慮するか
     *            (true: MP法、false: 積分法)
     * @param[in] isTerminated 処理を中断するためのフラグ
     * @details
     */
    void ConvertHologramToCoeffSHImage(
        TmLComplexMatrix &out_coeffImage,
        TmFloatMatrix &out_errorImage,
        TmFloatMatrix &in_hologram,
        long lmax,
        const std::string projection,
        const bool isZeroMask,
        volatile bool &isTerminated )
    {
        try
        {
            ThCoeffSH<std::complex<long double>> coeffSH;
            if(isZeroMask)
            {
                // ConvertHologramToCoeffSHZeroMask(
                //     coeffSH,
                //     in_hologram,
                //     lmax,
                //     projection,
                //     isTerminated );
                // 未実装
            }else
            {
                ConvertHologramToCoeffSHNormal(
                    coeffSH,
                    in_hologram,
                    lmax,
                    projection,
                    isTerminated );
            }
            ConvertCoeffSHToCoeffSHImage(out_coeffImage, coeffSH);

        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief 係数画像から実SH係数を復元し、球面投影図を合成。
     * @param out_hologram 合成された球面投影図
     * @param in_coeffRealSHImage 実SH係数画像
     * @param resolution 解像度 (degree/pixel)
     * @param projection 出力する画像の投影法
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param isTerminated 処理を中断するフラグ
     */
    void ConvertCoeffRealSHImageToHologram(
        TmFloatMatrix &out_hologram,
        TmFloatMatrix &in_coeffRealSHImage,
        long double resolution,
        const std::string projection,
        volatile bool &isTerminated )
    {
        try
        {
            ThCoeffSH<long double> coeffs;
            ConvertCoeffSHImageToCoeffRealSH(coeffs, in_coeffRealSHImage);
            ConvertCoeffRealSHToHologram(
                out_hologram,
                coeffs,
                resolution,
                projection,
                isTerminated);
        }
        catch(...)
        {
            throw;
        }
    }

    /**
     * @brief 球面投影図からパワースペクトルを計算。
     *        各次数 l のパワーを計算し、log10スケールで返す。
     *        偶数次数のみを出力する。
     * @param out_x 出力スペクトルのx軸（次数 l、偶数のみ）
     * @param out_y 出力スペクトルのy軸（log10 パワー）
     * @param in_hologram 入力球面投影図
     * @param lmax 展開する最大次数
     * @param projection 入力画像の投影法
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param isZeroMask
     * @param isTerminated 処理を中断するフラグ
     */
    void GetPowerSpectrum(
        std::vector<double> &out_x,
        std::vector<double> &out_y,
        TmFloatMatrix &in_hologram,
        long lmax,
        const std::string projection,
        const bool isZeroMask,
        volatile bool& isTerminated )
    {
        ThCoeffSH<long double> coeffRealSH;
        if(isZeroMask)
        {
            ConvertHologramToCoeffRealSHMP(
                coeffRealSH,
                in_hologram,
                lmax,
                projection,
                isTerminated );
        }else
        {
            ConvertHologramToCoeffRealSHNormal(
                coeffRealSH,
                in_hologram,
                lmax,
                projection,
                isTerminated );
        }
        //CALCULATE POWER SPECTRUM.
        const long lmax_ = coeffRealSH.GetLMax();
        out_x.clear();  out_y.clear();
        for(long l=0; l<=lmax_; l+=2)
        {
            long double total = 0.0L;
            for(int m=-l; m<=l; m++)
            {
                total += coeffRealSH(l,m) * coeffRealSH(l,m);
            }
            out_x.push_back(l);
            out_y.push_back(LOG10(total));
        }
    }

    /**
     * @brief [順変換/積分法] 球面投影図を積分法を用いて実SHで展開する。
     *        全球面データに欠損がない場合は直交性により正確に計算できる。
     * @param out_coeffRealSH 計算された実SH展開係数を格納するオブジェクト
     * @param in_hologram 入力球面投影図
     * @param lmax 展開する球面調和関数の最大次数
     * @param projection 出力する画像の投影法
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param isTerminated 処理を中断するフラグ
     */
    void ConvertHologramToCoeffRealSHNormal(
        ThCoeffSH<long double> &out_coeffRealSH,
        const TmFloatMatrix &in_hologram,
        long lmax,
        const std::string projection,
        volatile bool &isTerminated )
    {
        try
        {
            if(lmax>400) throw(std::runtime_error("Please correct Size of spherical harmonics"));
            TmLDoubleMatrix mt_img;
            TmMatrixOperator mo;  mo.Copy(mt_img, in_hologram);
            TmLDoubleMatrix mt_theta, mt_phi, mt_weight;
            CreateThetaPhiWeightMap(mt_theta, mt_phi, mt_weight, mt_img, projection);
            auto &out = out_coeffRealSH;
            out.Resize(lmax);  out.Zero();
            ThSphericalHarmonics sh;
            long double *p_theta  =  mt_theta.GetContentPointer();
            long double *p_phi    =    mt_phi.GetContentPointer();
            long double *p_weight = mt_weight.GetContentPointer();
            long double *p_img    =    mt_img.GetContentPointer();
            const long psize = mt_img.GetContentPointerSize();
            End_ = psize;
            for(long i=0; i<psize; ++i)
            {
                Current_ = i; //Indicator
                if(isTerminated) break;
                if(p_img[i]==0.0L || p_weight[i]==0.0L) continue;
                //(theta, phi)におけるl=0からlmaxまでの全ての基底SHの値を計算
                ThCoeffSH<long double> basis;
                sh.GetSphericalHarmonicsReal(basis, lmax, p_theta[i], p_phi[i]);
                for(long l=0; l<=lmax; l++)
                {
                    for(long m=-l; m<=l; m++)
                    {
                        out(l,m) += basis(l,m) * p_img[i] * p_weight[i];
                    }
                }
            }
        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief [順変換/積分法] 球面投影図を積分法を用いて複素SHで展開する。
     *        全球面データに欠損がない場合は直交性により正確に計算できる。
     * @param out_coeffSH 計算された複素SH展開係数を格納するオブジェクト
     * @param in_hologram 入力球面投影図
     * @param lmax 展開する球面調和関数の最大次数
     * @param projection 出力する画像の投影法
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param isTerminated 処理を中断するフラグ
     */
    void ConvertHologramToCoeffSHNormal(
        ThCoeffSH<std::complex<long double>> &out_coeffSH,
        const TmFloatMatrix &in_hologram,
        long lmax,
        const std::string projection,
        volatile bool &isTerminated )
    {
        try
        {
            if(lmax>400) throw(std::runtime_error("Please correct Size of spherical harmonics"));
            TmLDoubleMatrix mt_img;
            TmMatrixOperator mo;  mo.Copy(mt_img, in_hologram);
            TmLDoubleMatrix mt_theta, mt_phi, mt_weight;
            CreateThetaPhiWeightMap(mt_theta, mt_phi, mt_weight, mt_img, projection);
            auto &out = out_coeffSH;
            out.Resize(lmax);  out.Zero();
            ThSphericalHarmonics sh;
            long double *p_theta  =  mt_theta.GetContentPointer();
            long double *p_phi    =    mt_phi.GetContentPointer();
            long double *p_weight = mt_weight.GetContentPointer();
            long double *p_img    =    mt_img.GetContentPointer();
            const long psize = mt_img.GetContentPointerSize();
            End_ = psize;
            for(long i=0; i<psize; i++)
            {
                Current_ = i; //Indicator
                if(isTerminated) break;
                if(p_img[i]==0.0L || p_weight[i]==0.0L) continue;
                //(theta, phi)におけるl=0からlmaxまでの全ての基底SHの値を計算
                ThCoeffSH<std::complex<long double>> basis;
                sh.GetSphericalHarmonics(basis, lmax, p_theta[i], p_phi[i]);
                for(long l=0; l<=lmax; l++)
                {
                    for(long m=0; m<=l; m++)
                    {
                        std::complex<long double> pix(p_img[i], 0.0L);
                        std::complex<long double> weight(p_weight[i], 0.0L);
                        out(l,m) += std::conj(basis(l,m)) * pix * weight;
                    }
                }
            }
            for(long l=1; l<=lmax; l++)
            {
                for(long m=1; m<=l; m++)
                {
                    out(l,-m) = (m%2==0) ? std::conj(out(l,m)) : -std::conj(out(l,m));
                }
            }
        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief [順変換/最小二乗法] 欠損データを含む球面投影図を実SHで展開する。
     *        このメソッドは、最小二乗法を用いてデータが部分的に欠損した球面投影図を
     *        実関数形球面調和関数で展開する。
     *
     *        # 処理の流れ
     *        1. 問題の定式化:
     *        データが存在するピクセルiにおいて、再構成した関数と元の観測値との誤差の二乗和
     *        $E = \sum_{i \in \text{mask}} w_i ( f_i - \sum_{l,m} c_{lm} Y_{lm}(\theta_i, \phi_i) )^2$
     *        を最小化する係数 $c_{lm}$ を見つける問題として定式化する。
     *        2. 連立一次方程式の構築:
     *        上記の最小化問題は、係数cを未知数とする連立一次方程式 Ac = b に帰着する。
     *        このメソッドでは、データが存在するピクセルのみを走査し、行列Aとベクトルbを構築する。
     *        - **A**は、データが存在する領域におけるSH基底関数同士の内積（相関）を表すグラム行列。
     *        - **b**は、観測データを各SH基底関数に射影したベクトル。
     *        3. 求解:
     *        構築した連立一次方程式をLU分解を用いて解き、最適な係数ベクトルcを得る。
     *
     *        この方法は、逐次近似であるマッチング追跡法よりも数学的に厳密であり、
     *        全ての係数を同時に最適化するため、より精度の高い結果が期待できる。
     * @param out_coeffRealSH 計算された実SH展開係数
     * @param in_hologram 入力球面投影図（欠損領域は 0 でマスクすること）
     * @param lmax 展開する最大次数
     * @param projection 出力する画像の投影法
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param isTerminated 処理を中断するためのフラグ
     */
    void ConvertHologramToCoeffRealSHLeastSquare(
        ThCoeffSH<long double> &out_coeffRealSH,
        TmFloatMatrix &in_hologram,
        long lmax,
        const std::string projection,
        volatile bool& isTerminated )
    {
        try
        {
            if(lmax>200) throw(std::runtime_error("Please correct Size of spherical harmonics"));
            auto &out = out_coeffRealSH;
            out.Resize(lmax);  out.Zero();
            TmLDoubleMatrix mt_img;
            TmMatrixOperator mo;  mo.Copy(mt_img, in_hologram);
            TmLDoubleMatrix mt_theta, mt_phi, mt_weight;
            //Pre-calculate spherical coordinates and area weights for each valid pixel.
            CreateThetaPhiWeightMap(mt_theta, mt_phi, mt_weight, mt_img, projection);
            ThSphericalHarmonics sh;
            long double *p_theta  =  mt_theta.GetContentPointer();
            long double *p_phi    =    mt_phi.GetContentPointer();
            long double *p_weight = mt_weight.GetContentPointer();
            long double *p_img    =    mt_img.GetContentPointer();
            const long psize_img = mt_img.GetContentPointerSize();
            const long N = (lmax+1) * (lmax+1);
            using EigenMatLD = Eigen::Matrix<long double, Eigen::Dynamic, Eigen::Dynamic>;
            using EigenVecLD = Eigen::Matrix<long double, Eigen::Dynamic, 1>;
            EigenMatLD A = EigenMatLD::Zero(N, N);
            EigenVecLD b = EigenVecLD::Zero(N);
            ThCoeffSH<long double> basis(lmax);
            for(long i=0; i<psize_img; ++i){
                if(isTerminated) break;
                if(p_img[i]==0.0L || p_weight[i]==0.0L) continue;
                sh.GetSphericalHarmonicsReal(basis, lmax, p_theta[i], p_phi[i]);
                long double *p_basis = basis.GetContentPointer();
                for(long j1=0; j1<N; ++j1){
                    b(j1) += p_basis[j1] * p_img[i] * p_weight[i];
                    for(long j2=0; j2<N; ++j2){
                        A(j1,j2) += p_weight[i] * p_basis[j1] * p_basis[j2];
                    }
                }
            }
            EigenVecLD c = A.colPivHouseholderQr().solve(b);
            long double *p_out = out.GetContentPointer();
            const long psize_out = out.GetContentPointerSize();
            if(psize_out != N){
                throw(std::runtime_error("Output container size mismatch."));
            }
            for(long i=0; i<N; ++i) {p_out[i] = c(i);}
        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief [順変換/最小二乗法] 欠損データを含む球面投影図を複素SHで展開する。
     *        このメソッドは、最小二乗法を用いてデータが部分的に欠損した球面投影図を
     *        複素関数形球面調和関数で展開する。
     *
     *        # 処理の流れ
     *        1. 問題の定式化:
     *        データが存在するピクセルiにおいて、再構成した関数と元の観測値との誤差の二乗和
     *        $E = \sum_{i \in \text{mask}} w_i ( f_i - \sum_{l,m} c_{lm} Y_{lm}(\theta_i, \phi_i) )^2$
     *        を最小化する係数 $c_{lm}$ を見つける問題として定式化する。
     *        2. 連立一次方程式の構築:
     *        上記の最小化問題は、係数cを未知数とする連立一次方程式 Ac = b に帰着する。
     *        このメソッドでは、データが存在するピクセルのみを走査し、行列Aとベクトルbを構築する。
     *        - **A**は、データが存在する領域におけるSH基底関数同士の内積（相関）を表すグラム行列。
     *        - **b**は、観測データを各SH基底関数に射影したベクトル。
     *        3. 求解:
     *        構築した連立一次方程式をLU分解を用いて解き、最適な係数ベクトルcを得る。
     *
     *        この方法は、逐次近似であるマッチング追跡法よりも数学的に厳密であり、
     *        全ての係数を同時に最適化するため、より精度の高い結果が期待できる。
     * @param out_coeffSH 計算された複素SH展開係数
     * @param in_hologram 入力球面投影図（欠損領域は 0 でマスクすること）
     * @param lmax 展開する最大次数
     * @param projection 出力する画像の投影法
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param isTerminated 処理を中断するためのフラグ
     */
    void ConvertHologramToCoeffSHLeastSquare(
        ThCoeffSH<std::complex<long double>> &out_coeffSH,
        const TmFloatMatrix &in_hologram,
        long lmax,
        const std::string projection,
        volatile bool& isTerminated )
    {
        try
        {
            if(lmax > 200) throw(std::runtime_error("Please correct Size of spherical harmonics"));
            out_coeffSH.Resize(lmax);  out_coeffSH.Zero();
            TmLDoubleMatrix mt_img;  TmMatrixOperator mo;
            mo.Copy(mt_img, in_hologram);
            TmLDoubleMatrix mt_theta, mt_phi, mt_weight;
            CreateThetaPhiWeightMap(mt_theta, mt_phi, mt_weight, mt_img, projection);
            ThSphericalHarmonics sh;
            long double *p_theta  = mt_theta.GetContentPointer();
            long double *p_phi    = mt_phi.GetContentPointer();
            long double *p_weight = mt_weight.GetContentPointer();
            long double *p_img    = mt_img.GetContentPointer();
            const long psize_img = mt_img.GetContentPointerSize();
            const long N = (lmax+1) * (lmax+1);
            using CLD = std::complex<long double>;
            using EigenMatCLD = Eigen::Matrix<CLD, Eigen::Dynamic, Eigen::Dynamic>;
            using EigenVecCLD = Eigen::Matrix<CLD, Eigen::Dynamic, 1>;
            EigenMatCLD A = EigenMatCLD::Zero(N, N);
            EigenVecCLD b = EigenVecCLD::Zero(N);
            ThCoeffSH<CLD> basis(lmax);
            for(long i=0; i<psize_img; ++i){
                if(isTerminated) break;
                if(p_img[i]==0.0L || p_weight[i]==0.0L) continue;
                sh.GetSphericalHarmonics(basis, lmax, p_theta[i], p_phi[i]);
                CLD *p_basis = basis.GetContentPointer();
                CLD pix(p_img[i], 0.0L);
                CLD weight(p_weight[i], 0.0L);
                for(long j1=0; j1<N; ++j1){
                    b(j1) += weight * pix * std::conj(p_basis[j1]);
                    for(long j2=0; j2<N; ++j2){
                        A(j1,j2) += weight * std::conj(p_basis[j1]) * p_basis[j2];
                    }
                }
            }
            EigenVecCLD c = A.colPivHouseholderQr().solve(b);
            CLD *p_out = out_coeffSH.GetContentPointer();
            const long psize_out = out_coeffSH.GetContentPointerSize();
            if(psize_out != N){
                throw(std::runtime_error("Internal error: size mismatch after solve."));
            }
            for(long i=0; i<N; ++i) {p_out[i] = c(i);}

        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief データが欠損した球面投影図からマッチング追跡法を用いて実関数形SHの展開係数を計算
     * @param[out] out_coeffRealSH 計算された実数形球面調和関数の展開係数
     * @param[in] in_hologram 入力となる球面投影図（欠損領域は0でマスクされていること）
     * @param[in] lmax 計算する球面調和関数の最大次数
     * @param[in] projection 画像の投影法
     * @param[in,out] isTerminated 処理を中断するためのフラグ
     * @details
     * データが部分的にしか存在しない画像(ゼロマスク画像)から
     * 球面調和関数係数をロバストに推定するために、マッチング追跡(Matching Pursuit)
     * アルゴリズムを実装している。
     * 最初に次数l=0の係数を求め、その成分を画像から減算する。次に、その残差画像に
     * 対してl=1の係数を求め、同様に減算する。このプロセスを指定された最大次数まで
     * 繰り返すことで、各次数成分を逐次的に最適にフィットさせる。
     * これにより、単純な積分で発生するスペクトル漏れのような誤差を低減できる。
     */
    // void ConvertHologramToCoeffRealSHZeroMask(
    //     TmLDoubleCoeffSH& out_coeffRealSH,
    //     TmFloatMatrix& in_hologram,
    //     const unsigned int lmax,
    //     const std::string projection,
    //     volatile bool& isTerminated)
    // {
    //     try
    //     {
    //         if(lmax>400) throw(std::runtime_error("Please correct Size of spherical harmonics"));
    //         const long double pi = std::acos(-1.0L);
    //         const int imgSizeX = in_hologram.GetColSize();
    //         const int imgSizeY = in_hologram.GetRowSize();
    //         TmLDoubleMatrix work; TmMatrixOperator mo;
    //         mo.Copy(work, in_hologram);
    //         TmLDoubleMatrix mt_theta, mt_phi, mt_weight;
    //         //Pre-calculate spherical coordinates and area weights for each valid pixel.
    //         CreateThetaPhiWeightMap(mt_theta, mt_phi, mt_weight, work, projection);
    //         TmLDoubleCoeffSH &out = out_coeffRealSH;
    //         out.Resize(lmax+1); out.Zero();
    //         ThSphericalHarmonics sh;
    //         //Start of Matching Pursuit Algorithm
    //         //Iteratively find coefficients for each degree 'l'.
    //         End_ = lmax;
    //         for(int l=0; l<=lmax; l++)
    //         {
    //             if(isTerminated) continue;
    //             Current_ = l; //Update progress indicator.
    //             long double weightTotal = 0.0L;
    //             for(int iy=0; iy<imgSizeY; iy++)
    //             {
    //                 for(int ix=0; ix<imgSizeX; ix++)
    //                 {
    //                     long double &pix = work(ix,iy);
    //                     long double &weight = mt_weight(ix,iy);
    //                     if(pix==0.0L || weight==0.0L) continue; //Zero Mask.
    //                     long double &theta_rad = mt_theta(ix,iy);
    //                     long double &phi_rad = mt_phi(ix,iy);
    //                     TmLDoubleCoeffSH basis;
    //                     sh.GetSphericalHarmonicsReal(basis,l,theta_rad,phi_rad);
    //                     for(int m=-l; m<=l; m++)
    //                     {
    //                         out(l,m) += weight * pix * basis(l,m);
    //                     }
    //                     weightTotal += weight;
    //                 }
    //             }
    //             for(int m=-l; m<=l; m++)
    //             {
    //                 out(l,m) *= 4.0L*pi/weightTotal;
    //             }
    //             //Matching Puarsit
    //             for(int iy=0; iy<imgSizeY; iy++)
    //             {
    //                 for(int ix=0; ix<imgSizeX; ix++)
    //                 {
    //                     if(work(ix,iy)==0.0L) continue;
    //                     long double &theta_rad = mt_theta(ix,iy);
    //                     long double &phi_rad   = mt_phi(ix,iy);
    //                     TmLDoubleCoeffSH basis;
    //                     sh.GetSphericalHarmonicsReal(basis,l,theta_rad,phi_rad);
    //                     long double vt = 0.0L;
    //                     for(int m=-l; m<=l; m++){
    //                         vt += basis(l,m) * out(l,m);
    //                     }
    //                     work(ix,iy) -= vt;
    //                 }
    //             }
    //         }
    //     }catch(...)
    //     {
    //         throw;
    //     }
    // }

    /**
     * @brief [順変換/Matching pursuit] データが欠損した球面投影図から実関数形SHの展開係数を計算
     * @param[out] out_coeffRealSH 計算された実数形球面調和関数の展開係数
     * @param[in] in_hologram 入力となる球面投影図（欠損領域は0でマスクされていること）
     * @param[in] lmax 計算する球面調和関数の最大次数
     * @param[in] projection 画像の投影法
     * @param[in,out] isTerminated 処理を中断するためのフラグ
     * @details
     * データが部分的にしか存在しない画像(ゼロマスク画像)から
     * 球面調和関数係数をロバストに推定するために、マッチング追跡(Matching Pursuit)
     * アルゴリズムを実装している。
     * 最初に次数l=0の係数を求め、その成分を画像から減算する。次に、その残差画像に
     * 対してl=1の係数を求め、同様に減算する。このプロセスを指定された最大次数まで
     * 繰り返すことで、各次数成分を逐次的に最適にフィットさせる。
     * これにより、単純な積分で発生するスペクトル漏れのような誤差を低減できる。
     * このアルゴリズムの性質上、低次のlの係数が大きくなる。
     */


    /**
     * @brief [順変換/マッチング追跡法] 欠損データを含む球面投影図を実SHで展開する。
     *        l=0 の係数を積分で求め、その成分を画像から減算。
     *        その残差に対して l=1 を求め、同様に繰り返す。
     *        最小二乗法より計算コストは低いが、各 l で独立に最適化するため、
     *        全係数を同時に最適化する最小二乗法より精度が落ちる場合がある。
     * @param out_coeffRealSH 計算された実SH展開係数
     * @param in_hologram 入力球面投影図（欠損領域は 0 でマスクすること）
     * @param lmax 展開する最大次数
     * @param projection 出力する画像の投影法
     *        "SPHERICAL_MAP_NAME_AZIMUTHAL_EQUIDISTANT" or
     *        "SPHERICAL_MAP_NAME_EQUIDISTANT_CYLINDRICAL"
     * @param isTerminated 処理を中断するためのフラグ
     */

    void ConvertHologramToCoeffRealSHMP(
        ThCoeffSH<long double> &out_coeffRealSH,
        const TmFloatMatrix& in_hologram,
        long lmax,
        const std::string projection,
        volatile bool& isTerminated )
    {
        try
        {
            if(lmax>200) throw(std::runtime_error("Please correct Size of spherical harmonics"));
            TmLDoubleMatrix mt_img; TmMatrixOperator mo;
            mo.Copy(mt_img, in_hologram);
            TmLDoubleMatrix mt_theta, mt_phi, mt_weight;
            CreateThetaPhiWeightMap(mt_theta, mt_phi, mt_weight, mt_img, projection);
            auto &out = out_coeffRealSH;
            out.Resize(lmax); out.Zero();
            ThSphericalHarmonics sh;
            long double *p_theta  =  mt_theta.GetContentPointer();
            long double *p_phi    =    mt_phi.GetContentPointer();
            long double *p_weight = mt_weight.GetContentPointer();
            long double *p_img    =    mt_img.GetContentPointer();
            const long psize = mt_img.GetContentPointerSize();
            //Start of Matching Pursuit Algorithm
            //Iteratively find coefficients for each degree 'l'.
            End_ = lmax;
            for(long l=0; l<=lmax; l++)
            {
                if(isTerminated) continue;
                Current_ = l; //Update progress indicator.
                for(long i=0; i<psize; ++i)
                {
                    if(p_img[i]==0.0L || p_weight[i]==0.0L) continue;
                    ThCoeffSH<long double> basis;
                    sh.GetSphericalHarmonicsReal(basis, l, p_theta[i], p_phi[i]);
                    for(long m=-l; m<=l; m++)
                    {
                        out(l,m) += basis(l,m) * p_img[i] * p_weight[i];
                    }
                }
                for(long i=0; i<psize; ++i)
                {
                    if(p_img[i]==0.0L) continue;
                    ThCoeffSH<long double> basis;
                    sh.GetSphericalHarmonicsReal(basis, l, p_theta[i], p_phi[i]);
                    long double vt = 0.0L;
                    for(long m=-l; m<=l; m++)
                    {
                        vt += basis(l,m) * out(l,m);
                    }
                    p_img[i] -= vt;
                }
            }

        }catch(...)
        {
            throw;
        }
    }

    /**
     * @brief [順変換/高速版] データ欠損画像からマッチング追跡法でSH係数を計算 (OpenMP対応)
     * @details
     * OpenMPによる並列化が試みられていますが、`qDebug()`の存在などから、
     * スレッドセーフティに関する注意が必要です。
     * ConvertHologramToCoeffRealSHZeroMaskの高速版。
     * 各ピクセルにおける基底関数Y_lm(θ,φ)の値を事前に全(l,m)分計算してキャッシュ(shMap)し、
     * メモリを大量に消費する代わりに、係数計算ループでの再計算をなくして高速化を図っている。
     * ループが入れ子になっており複雑ですが、アルゴリズムの骨子は同じです。
     */
//     void ConvertHologramToCoeffRealSHZeroMaskFast(
//         TmLDoubleCoeffSH& dst_coeffSHReal
//         , const unsigned int l_size
//         , TmFloatMatrix& src_hologram
//         , const std::string mapping_type
//         , volatile bool& isTerminated )
//     {
//         try{
//             TmMatrixOperator mo;
//             if(l_size<0 || l_size>180){
//                 throw(std::runtime_error("Please correct Size of spherical harmonics"));
//             }

//             long imgSizeX = src_hologram.GetColSize();
//             long imgSizeY = src_hologram.GetRowSize();

//             TmLDoubleMatrix srcWork;
//             mo.Copy(srcWork,src_hologram);//ワークへコピー

//             TmLDoubleMatrix mtTheta, mtPhi, mtWeight;
//             //Theta, Phi, Weightの生成
//             CreateThetaPhiWeightMap(mtTheta, mtPhi, mtWeight, srcWork, mapping_type);

//             TmLDoubleCoeffSH& vTotal=dst_coeffSHReal;
//             vTotal.Resize(l_size);
//             vTotal.Zero();
//             ThSphericalHarmonics sh;
//             //Maching pursit method.
//             for(int vl=0; vl<l_size; vl++){
//                 if(isTerminated){continue;}
//                 Current_ = vl;  End_ = l_size; //Indicator.
//                 long double weightTotal = 0.0L;
//                 std::vector<TmFloatMatrix> shMap;
//                 shMap.resize(2*vl+1);
//                 for(int im=0; im<2*vl+1; im++){
//                     shMap[im].Resize(imgSizeX,imgSizeY);
//                 }
//                 //CreateMap
// #ifdef _OPENMP
//                 qDebug() << "OpenMP" << vl; //OpenMP: 2m50s@4core, 9m10s@single
// #pragma omp parallel for
// #endif
//                 for(int ir=0; ir<imgSizeY; ir++){
//                     if(isTerminated){continue;}
//                     qDebug() << ir; //これを入れるとOMPはエラーにならない。
//                     for(int ic=0; ic<imgSizeX; ic++){
//                         double theta_rad = mtTheta(ic,ir);
//                         double phi_rad = mtPhi(ic,ir);
//                         TmLDoubleCoeffSH value;
//                         sh.GetSphericalHarmonicsReal(value,vl+1,theta_rad,phi_rad);
//                         for(int m=-vl; m<=vl; m++){
//                             shMap[m+vl](ic,ir) = value(vl,m);
//                         }
//                     }
//                 }
//                 //caluculation
//                 for(int ir=0; ir<imgSizeY; ir++){
//                     if(isTerminated){continue;}
//                     for(int ic=0; ic<imgSizeX; ic++){
//                         long double& pix = srcWork(ic,ir);
//                         if(pix==0.0L){continue;} //Zero Mask.
//                         long double& weight = mtWeight(ic,ir);
//                         if(weight==0.0L){continue;}
//                         for(int m=-vl; m<=vl; m++){
//                             long double sh=shMap[m+vl](ic,ir);
//                             long double val=weight*pix*sh;
//                             vTotal(vl,m) += val;
//                         }
//                         weightTotal += weight;
//                     }
//                 }
//                 //divide by weight.
//                 for(int m=-vl; m<=vl; m++){
//                     vTotal(vl,m) /= weightTotal;
//                     vTotal(vl,m) *= 4*pi;
//                 }
//                 //Matching Puarsit: Remove obtained pattern.
//                 for(int ir=0; ir<imgSizeY; ir++){
//                     for(int ic=0; ic<imgSizeX; ic++){
//                         if(srcWork(ic,ir)==0.0){continue;}
//                         long double vt=0;
//                         for(int m=-vl; m<=vl; m++){
//                             long double val = shMap[m+vl](ic,ir);
//                             long double coe = vTotal(vl,m);
//                             vt += (val*coe);
//                         }
//                         srcWork(ic,ir) -= vt;
//                     }
//                 }
//             }
//         }catch(...){
//             throw;
//         }
//     }







};

#endif // THIMAGETOSPHERICALHARMONICS_H
