/*!
 * @file ThComputeContext.h
 * @brief 長時間計算のログ出力・キャンセル通知の共通インターフェイス。
 * @details
 * 設計方針:
 *   - th_libの計算エンジンはGUIフレームワークに依存してはならない。
 *     ログとキャンセルだけをstd::functionで抽象化し、呼び出し側 (CLI / GUI) がアダプタを差し込む。
 *   - 既定はno-op (ログ破棄・キャンセルなし)。
 *   - GUI側のテンプレート: Log_ = [w](const std::string &s){ emit w->logLine(...); }
 *     (queued connectionでメインスレッドのQPlainTextEditへ)。
 *     IsCancelled_ = [w]{ return w->cancelFlag.load(); }
 *   - CLI側のテンプレート: ThComputeContext::StdOut() (printf相当)
 */

#ifndef TH_COMPUTE_CONTEXT_H
#define TH_COMPUTE_CONTEXT_H

#include <cstdio>
#include <functional>
#include <string>

class ThComputeContext
{
public:
    //! ログ1行を受け取るコールバック (改行は呼び出し側で付けない)
    std::function<void(const std::string&)> Log_;
    //! キャンセル要求が出ていればtrueを返すコールバック
    std::function<bool()> IsCancelled_;
    //! 詳細度: 0 = 要約のみ, 1以上でLogDetail()が有効
    //! 既定を0にしてあるため、CLIバッチの出力は詳細ログ導入前と完全に一致する。
    int Verbosity_ = 0;

    ThComputeContext() = default;

    //! ログ出力 (未設定なら破棄)
    void Log(const std::string &line) const
    {
        if(Log_) Log_(line);
    }

    //! 詳細ログ (Verbosity_ が0なら破棄)
    void LogDetail(const std::string &line) const
    {
        if(Verbosity_ >= 1) Log(line);
    }

    //! 詳細ログが有効か (重い集計を行う前の判定用)
    bool IsDetail() const { return Verbosity_ >= 1; }

    //! キャンセル問い合わせ (未設定なら常にfalse)
    bool IsCancelled() const
    {
        return IsCancelled_ ? IsCancelled_() : false;
    }

    //! 標準出力へ流す既定アダプタ (CLIバッチ用)
    static ThComputeContext StdOut()
    {
        ThComputeContext ctx;
        ctx.Log_ = [](const std::string &s){
            std::printf("%s\n", s.c_str());
            std::fflush(stdout);
        };
        return ctx;
    }
};

#endif // TH_COMPUTE_CONTEXT_H
