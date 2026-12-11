#ifndef THCOEFFSH_H
#define THCOEFFSH_H

#include <sstream>
#include <stdexcept>
#include <iostream>
#include <cstdlib>


/*!
 * @class ThCoeffSH
 * @brief 球面調和関数を取り扱う際に用いる1次元コンテナ。
 * 球面調和関数 Y_l^m にtheta,phiを渡して計算した値や展開係数を、
 * 各 (l, m) に対応したインデックスで格納する。
 * 最大次数 lmax を指定すると l = 0 から lmax までを扱い、
 * 配列長は (lmax+1)^2 になる。lmax = -1 は空状態を表す。
 * @tparam T 係数の型（例: double, std::complex<double>)
 */
template<typename T>
class ThCoeffSH
{
private:    
    long lmax_;  //最大次数
    T* arr;  //係数配列 (長さ size_l*2)
    bool BFastReturn;

    /**
     * @brief 係数配列をn要素分heapに確保。
     * @param n: 確保する要素数
     */
    void AllocMemory(long n)
    {
        if(n<=0){arr=nullptr; return;}
        arr = new T[n];
    }

    /**
     * @brief 係数配列を開放し、lmax_ を -1 にリセット
     */
    void DeleteMemory()
    {
        if(arr!=nullptr){
            delete[] arr;
            arr = nullptr;
            lmax_ = -1;
        }
    }

public:

    /**
     * @brief コンストラクタ。指定された最大次数でオブジェクトを初期化。
     * @param lmax: 最大次数。 l = 0 から lmax まで扱う。
     */
    explicit ThCoeffSH(long lmax=-1)
        : lmax_(-1)
        , arr(nullptr)
        , BFastReturn(false)
    {
        Resize(lmax);
    }

    ~ThCoeffSH()
    {
        DeleteMemory();
    }

    /**
     * @brief Copy constructor.
     * other の係数をすべて複製。
     * @param other: コピー元オブジェクト
     */
    ThCoeffSH(const ThCoeffSH<T>& other)
        : lmax_(other.lmax_)
        , arr(nullptr)
        , BFastReturn(false)
    {
        long n = other.GetContentPointerSize();
        if(n>0){
            AllocMemory(n);
            for(long i=0; i<n; i++){
                this->arr[i] = other.arr[i];
            }
        }
    }

    /**
     * @brief Move constructor.
     * other からリソースを奪い、 other を空にする。
     * @param other
     */
    ThCoeffSH(ThCoeffSH<T>&& other) noexcept
        : lmax_(other.lmax_)
        , arr(other.arr)
        , BFastReturn(other.BFastReturn)
    {
        other.lmax_       = -1;
        other.arr         = nullptr;
        other.BFastReturn = false;
    }

    /**
     * @brief コピー代入演算子。
     * other の係数をすべて複製。
     * @param other
     * @return *this
     */
    ThCoeffSH<T>& operator=(const ThCoeffSH<T>& other)
    {
        if(this != &other){
            Resize(other.lmax_);
            long n = GetContentPointerSize();
            for(long i=0; i<n; i++) {this->arr[i] = other.arr[i];}
            BFastReturn=false;
        }
        return *this;
    }

    ThCoeffSH<T>& operator=(ThCoeffSH<T>&& other) noexcept
    {
        if(this != &other) {
            DeleteMemory();
            this->lmax_       = other.lmax_;
            this->arr         = other.arr;
            this->BFastReturn = other.BFastReturn;
            other.lmax_       = -1;
            other.arr         = nullptr;
            other.BFastReturn = false;
        }
        return *this;
    }

    /**
     * @brief other と自身の最大次数が等しいか。
     * @param other
     * @return
     */
    bool CheckSameSize(const ThCoeffSH<T>& other) const
    {
        return (this->lmax_ == other.lmax_);
    }

    void SetFastReturn()
    {
        BFastReturn = true;
    }

    /**
     * @brief other の内容を自身に代入。
     * other.BFastReturn が false の場合は通常のコピーを行う。
     * other.BFastReturn が true の場合は other からリソースを奪い、other を空にする。
     * @param other
     */
    void Assign(ThCoeffSH<T>& other)
    {
        if(arr==other.arr){return;}
        if(!other.BFastReturn){
            Resize(other.lmax_);
            long n = GetContentPointerSize();
            for(long i=0; i<n; i++) {arr[i] = other.arr[i];}
        }else{
            DeleteMemory();
            this->lmax_       = other.lmax_;
            this->arr         = other.arr;
            other.arr         = nullptr;
            other.lmax_       = -1;
            other.BFastReturn = false;
        }
    }

    // --- Accessors ---

    /**
     * @brief 最大次数 lmax を返す。
     * 空のコンテナの場合は -1 を返す。
     */
    long GetLMax() const { return lmax_; }

    /**
     * @brief 係数配列の要素数を返す。
     * 空のコンテナの場合は 0 を返す。
     */
    long GetContentPointerSize() const
    {
        return (lmax_+1) * (lmax_+1);
    }

    /**
     * @brief 係数配列の先頭ポインタを返す。
     */
    T* GetContentPointer() { return arr; }

    /**
     * @brief 係数配列の先頭ポインタを返す（読み取り専用）
     */
    const T* GetContentPointer() const { return arr; }

    /**
     * @brief (l, m) に対応する配列インデックスを返す。
     * @param l: 次数 (0 <= l <= lmax)
     * @param m: 磁気量子数 (-l <= m <= l)
     * @return Array index.
     */
    long GetIndex(long l, long m) const
    {
        if(l < 0 || l > lmax_){
            std::stringstream ss;
            ss << "lmax=" << lmax_
               << ", l=" << l
               << ", m=" << m
               << ": Illegal l value";
            throw std::out_of_range(ss.str());
        }
        if(m < -l || m > l){
            std::stringstream ss;
            ss << "lmax=" << lmax_
               << ", l=" << l
               << ", m=" << m
               << ": Illegal m value";
            throw std::out_of_range(ss.str());
        }
        return l*l + (l+m);
    }

    // --- Accessors ---

    /**
     * @brief 最大次数を変更してコンテナを再確保し、全係数をゼロで初期化。
     * @param lmax: 新しい最大次数（ > -1）
     */
    void Resize(long lmax)
    {
        if(lmax < -1){
            throw std::invalid_argument("lmax must be >= -1.");
        }
        DeleteMemory();
        lmax_ = lmax;
        long n = GetContentPointerSize();
        if(n > 0){
            AllocMemory(n);
            Zero();
        }
    }

    /**
     * @brief 全係数をゼロで初期化
     */
    void Zero()
    {
        Fill(T());  //T() でT型のゼロ値を生成
    }

    void Fill(T value)
    {
        long n = GetContentPointerSize();
        for(long i=0; i<n; i++) {arr[i] = value;}
    }

    // --- Operators ---

    /**
     * @brief (l, m) に対応する係数への参照を返す。
     * @param l: 次数 (0 <= l <= lmax)
     * @param m: 磁気量子数 (-l <= m <= l)
     */
    T& operator()(long l, long m)
    {
        return arr[GetIndex(l,m)];
    }

    /**
     * @brief (l, m) に対応する係数への参照を返す（読み取り専用）
     * @param l: 次数 (0 <= l <= lmax)
     * @param m: 磁気量子数 (-l <= m <= l)
     */
    const T& operator()(long l, long m) const
    {
        return arr[GetIndex(l,m)];
    }

    ThCoeffSH<T>& operator+=(const ThCoeffSH<T>& other)
    {
        if(!CheckSameSize(other)){
            throw std::runtime_error("SizeError in operator '+='");
        }
        long n = GetContentPointerSize();
        for(long i=0; i<n; i++) {arr[i] += other.arr[i];}
        return *this;
    }

    ThCoeffSH<T>& operator-=(const ThCoeffSH<T>& other)
    {
        if(!CheckSameSize(other)){
            throw std::runtime_error("SizeError in operator '-='");
        }
        long n = GetContentPointerSize();
        for(long i=0; i<n; i++) {arr[i] -= other.arr[i];}
        return *this;
    }

    ThCoeffSH<T>& operator*=(const T& value)
    {
        long n = GetContentPointerSize();
        for(long i=0; i<n; i++) {arr[i] *= value;}
        return *this;
    }

    ThCoeffSH<T> operator+(const ThCoeffSH<T>& other) const
    {
        ThCoeffSH<T> u(*this);
        u += other;
        return u;
    }

    ThCoeffSH<T> operator-(const ThCoeffSH<T>& other) const
    {
        ThCoeffSH<T> u(*this);
        u -= other;
        return u;
    }

    ThCoeffSH<T> operator*(const T& value) const
    {
        ThCoeffSH<T> u(*this);
        u *= value;
        return u;
    }

    ThCoeffSH<T> operator/(const T& value) const
    {
        // 複素数なども考慮し、T() でゼロ値と比較
        if(value==T()){
            throw std::runtime_error("Division by zero in operator '/'");
        }
        ThCoeffSH<T> u(*this);
        long n = u.GetContentPointerSize();
        for(long i=0; i<n; i++) {u.arr[i] /= value;}
        return u;
    }
};



#endif // THCOEFFSH_H
