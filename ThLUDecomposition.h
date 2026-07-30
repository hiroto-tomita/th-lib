#ifndef THLUDECOMPOSITION_H
#define THLUDECOMPOSITION_H

#include <cmath>
#include <vector>
#include <numeric>
#include <stdexcept>
#include <complex>
#include <type_traits>


/**
 * @class ThLUDecomposition
 * @brief 実数および複素数行列のLU分解と求解を行うテンプレートクラス
 * @tparam T スカラー型 (exp: long double)
 * @details
 * Crout法に基づいて行列AをPA=LUの形に分解し、前方・後方代入によって
 * 連立一次方程式 Ax=b を解く。
 * テンプレートにより、実数と複素数の両方の行列に単一のコードで対応する（ポリモーフィズム）。
 */
template <typename T>
class ThLUDecomposition
{
private:
    std::vector<std::vector<T>> mat;  //matrix[row][col]
    std::vector<int> pivotIdx_; //ピボット選択の履歴(行交換の情報)
    int parity_ = 1;            //行交換の偶奇性(+/-1)
    bool isDecomposed_ = false; //分解が成功したかどうかのフラグ
    int matSize = 0;  //正方行列のサイズ

public:
    //デフォルトコンストラクタ
    ThLUDecomposition(){}

    /**
     * @brief コンストラクタ。与えられた行列を内部にコピーしてLU分解を実行。
     * 行列はメンバ変数として保持。
     * @param A: 正方行列（A[row][col]）。元の行列は変更されない。
     */
    explicit ThLUDecomposition(const std::vector<std::vector<T>>& A)
    {
        matSize = static_cast<int>(A.size());
        if(matSize==0 || static_cast<int>(A[0].size())!=matSize){
            throw std::invalid_argument("Matrix must be square for LU decomposition.");
        }
        mat = A; //Copy
        _decompose();
    }

    /**
     * @brief LU分解の結果を用いて Ax = b を解く。
     * @param[in,out] vec: 右辺ベクトルb。解xで上書きされる。
     */
    template <typename VT>
    void solve(std::vector<VT>& vec)
    {
        static_assert(std::is_same<T, VT>::value, "Vector element type must match matrix scalar type.");
        if(!isDecomposed_){
            throw std::runtime_error("Decomposition has not been performed or failed.");
        }
        if(static_cast<int>(vec.size())!=matSize){
            throw std::invalid_argument("Vector b has incorrect dimensions.");
        }

        const int n = matSize;
        std::vector<T> work(vec.begin(), vec.end());
        int ii = 0;
        // Ly = Pb を解く（前進代入）
        for(int i=0; i<n; i++){
            int ip = pivotIdx_[i];
            T sum = work[ip];
            work[ip] = work[i];
            if(ii != 0){
                for(int j=ii-1; j<i; j++) {sum -= mat[i][j]*work[j];}
            }else if(sum != T(0.0)){
                ii = i + 1;
            }
            work[i] = sum;
        }
        // Ux = y を解く（後退代入）
        for(int i=n-1; i>=0; i--){
            T sum = work[i];
            for(int j=i+1; j<n; j++) {sum -= mat[i][j]*work[j];}
            work[i] = sum / mat[i][i];
        }
        for(int i=0; i<n; i++) {vec[i] = work[i];}
    }

private:
    /**
     * @brief [private] LU分解を実行．インスタンス化する際に渡したメンバの行列は上書きされる．
     */
    void _decompose()
    {
        using RT = decltype(std::real(T()));
        const RT TINY = RT(1.0e-40);
        const int n = matSize;
        pivotIdx_.resize(n);
        std::iota(pivotIdx_.begin(), pivotIdx_.end(), 0);
        std::vector<RT> vv(n); //stores the implicit scaling of each row.
        isDecomposed_ = false;
        parity_ = 1;
        //1.ピボット選択のため各行のスケール因子を計算
        for(int j=0; j<n; j++){
            RT big = 0.0; //scaling factor
            for(int i=0; i<n; i++){
                RT temp = std::abs(mat[j][i]);
                if(temp>big) big=temp;
            }
            if(big==0.0){
                throw std::runtime_error("Singular matrix in LU decomposition.");
            }
            vv[j] = 1.0 / big;
        }
        //2.This is the loop over columns of Crout’s method.
        for(int j=0; j<n; j++){
            //U行列のj列目を計算
            for(int i=0; i<j; i++){
                T sum = mat[i][j];
                for(int k=0; k<i; k++) {sum -= mat[i][k]*mat[k][j];}
                mat[i][j] = sum;
            }
            //L行列のj列目とピボット選択
            //Initialize for the search for largest pivot element.
            RT big=0.0;
            int imax = j;
            for(int i=j; i<n; i++){
                T sum = mat[i][j];
                for(int k=0; k<j; k++) {sum -= mat[i][k]*mat[k][j];}
                mat[i][j] = sum;
                RT dum = vv[i] * std::abs(sum);
                if(dum>=big) {big=dum;  imax=i;}
            }
            //Do we need to interchange rows?
            if(j!=imax){
                //Yes, do so...
                for(int k=0; k<n; k++) {std::swap(mat[imax][k], mat[j][k]);}
                parity_ = -parity_;
                vv[imax] = vv[j];
            }
            pivotIdx_[j] = imax;
            //If the pivot element is zero the matrix is singular.
            if(mat[j][j]==T(0.0)) {mat[j][j]=T(TINY);}
            //Finally, divide by the pivot element.
            if(j!=n-1){
                T dum = T(1.0) / mat[j][j];
                for(int i=j+1; i<n; i++) {mat[i][j]*=dum;}
            }
        }
        isDecomposed_ = true;
    }
};


#endif // THLUDECOMPOSITION_H
