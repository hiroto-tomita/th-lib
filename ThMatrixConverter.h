#ifndef THMATRIXCONVERTER_H
#define THMATRIXCONVERTER_H


#include <Eigen/Dense>
#include <stdexcept>


/**
 * @brief TCUSTOM_MATRIX と Eigen::Matrix の相互変換クラス。
 *        本クラスはメンバ変数を持たないユーティリティクラスであるため、
 *        全メソッドを static にし、インスタンス生成なしで呼び出せるよう設計している。
 *
 * インデックス対応:
 *   TCUSTOM_MATRIX は operator()(col,row) の順でアクセスするが、
 *   Eigen は operator()(row,col) の順である。
 *   本クラスでは TCUSTOM_MATRIX(colB+j, rowB+i) <-> Eigen(i, j) の対応で変換する。
 *   変換後の Eigen 行列サイズは (rowS, colS) となる。
 *
 * メモリ配置:
 *   TCUSTOM_MATRIX の内部配列は行優先（row-major）: ves[(row-rowB)*colS + (col-colB)]
 *   Eigen のデフォルトは列優先（column-major）。
 *   ゼロコピー Map メソッドでは Eigen::RowMajor を明示して対応。
 * @tparam TMatrix: TmMatrix の派生クラス（例: TmLDoubleMatrix, TmLComplexMatrix）
 * @tparam TScalar: 行列要素の型（例: double, std::complex<double>）。TMatrix の ELEMENT 型と一致させること。
 *
 */
template <typename TMatrix, typename TScalar>
class ThMatrixConverter
{
public:
    using EigenMatrix = Eigen::Matrix<TScalar, Eigen::Dynamic, Eigen::Dynamic>;
    using EigenRowMajorMatrix = Eigen::Matrix<TScalar, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    using EigenColVector = Eigen::Matrix<TScalar, Eigen::Dynamic, 1>;
    using EigenRowVector = Eigen::Matrix<TScalar, 1, Eigen::Dynamic>;

    //--------------------------------
    // COPY: TCUSTOM_MATRIX -> Eigen
    //--------------------------------

    /**
     * @brief TmMatrix を Eigen::Matrix にコピー変換。
     *        colB/rowB（インデックスオフセット）は無視し、内部バッファ全体を変換対象とする。
     *        変換後の Eigen 行列サイズは (rowS, colS) となる。
     * @param src 変換元
     * @return EigenMatrix (column-major)
     */
    static EigenMatrix ToEigen(const TMatrix &src)
    {
        const long rowS = src.GetRowSize();
        const long colS = src.GetColSize();
        const TScalar *ptr = reinterpret_cast<const TScalar*>(src.GetContentPointer());
        EigenMatrix dst(rowS, colS);
        for(long i=0; i<rowS; i++){
            for(long j=0; j<colS; j++){
                dst(i,j) = static_cast<TScalar>(ptr[i * colS + j]);
            }
        }
        return dst;
    }

    /**
     * @brief TmMatrix のベクトルを Eigen 列ベクトルにコピー変換。
     *        行ベクトル・列ベクトルどちらも Eigen の列ベクトル (n,1) に変換される。
     *        colB/rowB（インデックスオフセット）は無視し、内部バッファ全体を変換対象とする。
     * @param src 変換元
     * @return EigenColVector
     */
    static EigenColVector ToEigenVector(const TMatrix &src)
    {
        if(!src.IsVector()){
            throw std::invalid_argument(
                "ThMatrixConverter::ToEigenVector: src is not a vector.");
        }
        const long n     = src.GetVectorSize();
        const TScalar *ptr = reinterpret_cast<const TScalar*>(src.GetContentPointer());
        EigenColVector dst(n);
        for(long i=0; i<n; i++){
            dst(i) = static_cast<TScalar>(ptr[i]);
        }
        return dst;
    }

    //--------------------------------
    // COPY: Eigen -> TCUSTOM_MATRIX
    //--------------------------------

    /**
     * @brief Eigen (column-major 行列) を TmMatrix にコピー変換。
     * @param dst 変換先の TmMatrix
     * @param src 変換元の EigenMatrix
     */
    static void ToTmMatrix(TMatrix &dst, const EigenMatrix &src)
    {
        const long rows = static_cast<long>(src.rows());
        const long cols = static_cast<long>(src.cols());
        dst.Resize(cols, rows);
        TScalar *ptr = reinterpret_cast<TScalar*>(dst.GetContentPointer());
        for(long i=0; i<rows; i++){
            for(long j=0; j<cols; j++){
                ptr[i * cols + j] = static_cast<TScalar>(src(i, j));
            }
        }
    }

    /**
     * @brief Eigen 列ベクトルを TmMatrix の行ベクトルにコピー変換。
     * @param dst 変換先の TmMatrix
     * @param src 変換元の EigenColVector
     */
    static void ToTmRowVector(TMatrix &dst, const EigenColVector &src)
    {
        const long n = static_cast<long>(src.size());
        dst.ResizeRowVector(n);
        TScalar *ptr = reinterpret_cast<TScalar*>(dst.GetContentPointer());
        for(long i=0; i<n; i++){
            ptr[i] = static_cast<TScalar>(src(i));
        }
    }

    //--------------------------------
    // MAP (zero-copy): TCUSTOM_MATRIX -> Eigen::Map
    //--------------------------------

    /**
     * @brief TmMatrix の内部バッファを Eigen::Map でゼロコピー参照する（読み取り専用）。
     *        colB/rowB（インデックスオフセット）は無視し、内部バッファ先頭から参照する。
     *        TmMatrix のrow-majorメモリ配置に対応するため Eigen::RowMajor を使用。
     *        map(i, j) <-> src(j, i) の対応が成立する。
     *        返り値は src の内部バッファの生ポインタを保持する。
     *        src の Resize・代入・デストラクト後に使用してはならない。
     * @param src 参照元のTmMatrix
     * @return 読み取り専用 Eigen::Map
     */
    static Eigen::Map<const EigenRowMajorMatrix> MapToEigenConst(const TMatrix &src)
    {
        const TScalar *ptr = reinterpret_cast<const TScalar*>(src.GetContentPointer());
        return Eigen::Map<const EigenRowMajorMatrix>(ptr, src.GetRowSize(), src.GetColSize());
    }

    /**
     * @brief TmMatrix の内部バッファを Eigen::Map でゼロコピー参照する（読み書き可能）。
     *        begin インデックスが両方とも 0 のときのみ使用可能。
     *        colB/rowB（インデックスオフセット）は無視し、内部バッファ先頭から参照する。
     *        TmMatrix のrow-majorメモリ配置に対応するため Eigen::RowMajor を使用。
     *        map(i, j) <-> src(j, i) の対応が成立する（begin==0 のとき）。
     *        返り値は src の内部バッファの生ポインタを保持する。
     *        src の Resize・代入・デストラクト後に使用してはならない。
     * @param src rowB==0 かつ colB==0 のTmMatrix
     * @return Eigen::Map<EigenRowMajorMatrix> （読み書き可能）
     */
    static Eigen::Map<EigenRowMajorMatrix> MapToEigen(TMatrix &src)
    {
        TScalar *ptr = reinterpret_cast<TScalar*>(src.GetContentPointer());
        return Eigen::Map<EigenRowMajorMatrix>(ptr, src.GetRowSize(), src.GetColSize());
    }
};

#endif // THMATRIXCONVERTER_H
