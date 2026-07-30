#ifndef THCALCRMSE_H
#define THCALCRMSE_H

#include "tm_lib_std.h"


/**
@class ThCalcImageRMSE
@brief 2枚の画像の二乗平均平方根誤差(RMSE)を計算するクラス
@details
基準となるtarget画像に対し、比較対象のcompare画像を評価します。
0値のピクセルはマスク（計算から除外）されます。
Fitモードでは、compare画像を線形変換(A*compare + B)してtarget画像に
最もよく一致するようにフィッティングした上で、RMSEを計算します。
*/
class ThCalcRMSE
{
protected:
    TmFloatMatrix target_, compare_, weight_, error_;
    long double a_; //coeff
    long double b_; //intercept
    int mode_;
    int func_;
    bool useWeight_;

public:
    ThCalcRMSE()
    {
        mode_=0;
        func_=0;
        a_=1.0; b_=0.0;
        useWeight_=false;
    }
    ThCalcRMSE(TmFloatMatrix &target, TmFloatMatrix &compare)
    {
        mode_=0;
        func_=0;
        a_=1.0; b_=0.0;
        useWeight_=false;
        target_=target; compare_=compare;
    }
    ThCalcRMSE(TmFloatMatrix &target, TmFloatMatrix &compare, TmFloatMatrix &weight)
    {
        mode_=0;
        func_=0;
        a_=1.0; b_=0.0;
        useWeight_=true;
        target_=target; compare_=compare; weight_=weight;
    }
    ~ThCalcRMSE(){ }
    void setTarget(TmFloatMatrix &mt){ target_=mt; }
    void setCompare(TmFloatMatrix &mt){ compare_=mt; }
    void setWeight(TmFloatMatrix &mt){ weight_=mt; useWeight_=true; }

    void setModeNormal(){ mode_ = modeNormal(); }
    void setModeFit(){ mode_ = modeFit(); }
    void setFuncRMSE(){ mode_ = funcRMSE(); }
    void setFuncNRMSE(){ mode_ = funcNRMSE(); }

    long double getFitA(){ return a_; }
    long double getFitB(){ return b_; }
    TmFloatMatrix &getErrorImage(){ return error_; }

protected:
    long modeNormal(){ return 0; }
    long modeFit(){ return 1; }
    long funcRMSE(){ return 0; }
    long funcNRMSE(){ return 1; }

    /**
     * @brief compare画像をtarget画像に線形フィッティング(target ≈ A*compare + B)します
     * @param target 基準となる画像
     * @param compare フィッティング対象の画像
     * @param weight 重みマップ
     * @return A*compare + B で計算された新しい画像
     */
    TmFloatMatrix FitToTarget(TmFloatMatrix &target, TmFloatMatrix &compare, TmFloatMatrix &weight)
    {
        try
        {
            int ny, nx;
            nx = compare.GetContentPointerSize();
            ny = target.GetContentPointerSize();
            if(nx!=ny) throw(std::runtime_error("Size is not same"));
            TmFloatMatrix ret;
            const float *py = target.GetContentPointer();
            const float *px = compare.GetContentPointer();
            const float *pw = weight.GetContentPointer();
            long double sum_w=0.0, sum_x=0.0, sum_x2=0.0, sum_y=0.0, sum_xy=0.0;
            for(int i=0; i<nx; i++,px++,py++,pw++)
            {
                if(*px==0.0 || *py==0.0) continue;
                sum_w  += (*pw);
                sum_x  += (*px) * (*pw);
                sum_y  += (*py) * (*pw);
                sum_x2 += (*px) * (*px) * (*pw);
                sum_xy += (*px) * (*py) * (*pw);
            }
            if(sum_w==0.0)
            {
                a_=1.0; b_=0.0; ret=compare;
                return compare;
            }
            long double nn = sum_w*sum_x2 - sum_x*sum_x;
            if(nn!=0.0)
            {
                a_ = (sum_w*sum_xy - sum_x*sum_y) / nn;
                b_ = (sum_y - sum_x*a_) / sum_w;
            }else
            {
                a_=0.0; b_=sum_y/sum_w; ret=compare;
                return ret;
            }
            ret.ResizeSameSize(compare);
            float *pr = ret.GetContentPointer();
            const float *pc = compare.GetContentPointer();
            const float fa=a_, fb=b_;
            for(int i=0; i<ny; i++,pr++,pc++)
            {
                *pr = (*pc) * fa + fb;
            }
            return ret;

        }catch(...)
        {
            throw;
        }
    }

public:
    // @brief 設定されたモードと関数に基づいて誤差計算を実行
    long double exec()
    {
        try
        {
            long double ret = 0.0l;
            TmFloatMatrix ncmp;
            if(!useWeight_)
            {
                weight_.ResizeSameSize(target_);
                weight_.Fill(1.0);
            }

            if(mode_==this->modeNormal())
            {
                a_=1.0; b_=0.0; ncmp=compare_;
            }else if(mode_==this->modeFit())
            {
                ncmp = FitToTarget(target_,compare_,weight_);
            }else
            {
                throw(std::runtime_error("RMSE* Mode is not defined."));
            }

            if(func_==this->funcRMSE()) ret=RMSE(error_,target_,ncmp,weight_);
            else if(func_==this->funcNRMSE()) ret=NRMSE(error_,target_,ncmp,weight_);

            return ret;

        }catch(...)
        {
            throw;
        }
    }

    /**
    @brief 重み付き二乗平均平方根誤差(RMSE)を計算します
    @param out_error 誤差画像 (target - compare)
    @param in_target 基準画像
    @param in_compare 比較画像
    @param in_weight 重みマップ
    @return 計算されたRMSE値
    */
    static long double RMSE(
        TmFloatMatrix &out_error,
        const TmFloatMatrix &in_target,
        const TmFloatMatrix &in_compare,
        const TmFloatMatrix &in_weight)
    {
        try
        {
            int nt, nc;
            nt = in_target.GetContentPointerSize();
            nc = in_compare.GetContentPointerSize();
            if(nt!=nc) throw(std::runtime_error("Size is not same"));
            out_error.ResizeSameSize(in_target); out_error.Zero();
            float *pe = out_error.GetContentPointer();
            const float *py = in_target.GetContentPointer();
            const float *px = in_compare.GetContentPointer();
            const float *pw = in_weight.GetContentPointer();
            long double sum_w=0.0, ret=0.0;
            for(int i=0; i<nt; i++,px++,py++,pe++,pw++)
            {
                if(*px==0.0 || *py==0.0) continue;
                sum_w += (*pw);
                long double diff = (*py) - (*px);
                *pe = diff;
                ret += diff * diff * (*pw);
            }
            if(sum_w>0)
            {
                ret = sqrt(ret / sum_w);
                return ret;
            }
            return 0.0;

        }catch(...)
        {
            throw;
        }
    }

    /**
    @brief 重み付き正規化二乗平均平方根誤差(NRMSE)を計算します
    @details RMSEをターゲット画像の標準偏差で正規化します
    @param out_error 誤差画像 (target - compare)
    @param in_target 基準画像
    @param in_compare 比較画像
    @param in_weight 重みマップ
    @return 計算されたNRMSE値
    */
    static long double NRMSE(
        TmFloatMatrix &out_error,
        const TmFloatMatrix &in_target,
        const TmFloatMatrix &in_compare,
        const TmFloatMatrix &in_weight)
    {
        try
        {
            int nt, nc;
            nt = in_target.GetContentPointerSize();
            nc = in_compare.GetContentPointerSize();
            if(nt!=nc) throw(std::runtime_error("Size is not same"));
            out_error.ResizeSameSize(in_target); out_error.Zero();
            float *pe = out_error.GetContentPointer();
            const float *px = in_compare.GetContentPointer();
            const float *py = in_target.GetContentPointer();
            const float *pw = in_weight.GetContentPointer();

            long double sum_y=0.0, sum_w=0.0;
            for(int i=0; i<nt; i++,px++,py++,pw++)
            {
                if(*px==0.0 || *py==0.0) continue;
                sum_y += (*py) * (*pw);
                sum_w += (*pw);
            }
            if(sum_w==0.0) return 0.0;
            sum_y /= sum_w;

            long double ret=0.0, tsigma=0.0;
            sum_w = 0.0;
            for(int i=0; i<nt; i++,px++,py++,pe++,pw++)
            {
                if(*px==0.0 || *py==0.0) continue;
                sum_w += (*pw);
                long double diff = (*py) - (*px);
                *pe = diff;
                ret += diff * diff * (*pw);
                long double v2 = (*py) - sum_y;
                tsigma += v2 * v2 * (*pw);
            }
            ret /= tsigma;
            ret = sqrt(ret);
            return ret;
        }catch(...)
        {
            throw;
        }
    }


};


#endif // THCALCRMSE_H
