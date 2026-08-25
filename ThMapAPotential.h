#ifndef TH_MAP_A_POTENTIAL_H
#define TH_MAP_A_POTENTIAL_H

/*!
 * \file ThMapAPotential.h
 * \brief TMSP62形式の原子ポテンシャル数表 (XML) の読み書きと単位換算。
 *
 * =========================================================
 *  このヘッダは tm_lib に依存する
 * =========================================================
 * XML の読み書きに tm_lib の TmBarnXml / TmBarnFile を使う。
 * したがって本ヘッダを include する翻訳単位は次を要する。
 *
 *     -isystem <3d-air-image>/tm_lib
 *     <3d-air-image>/tm_lib/tm_lib_std.cpp のリンク
 *
 * 依存を広げないため、th_lib の他のヘッダから本ヘッダを include しない。
 * 呼び出し側が本ヘッダを include したときにだけ tm_lib が要る、という形に留める。
 *
 * tm_lib を使うのは XML の木の構築と走査だけである。tm_lib の例外型 TmError は
 * 公開 API の外へ出さない (下記「例外の規約」)。数値の文字列化と解析も tm_lib に
 * 任せない (下記「精度」)。
 *
 * =========================================================
 *  ファイル形式
 * =========================================================
 * XML である。ルート要素は tmsp_potential_file で、
 * その下に material / atom / comment と data がある。data の中に i 要素が点の数
 * だけ並び、各 i が r / ln_r / V を持つ。
 *
 *     <tmsp_potential_file><material>Cu</material>
 *     <atom>Cu</atom>
 *     <comment></comment>
 *     <data><i><r>1e-16</r>
 *     <ln_r>-36.8414</ln_r>
 *     <V>-1.5</V>
 *     </i>
 *     <i><r>2e-16</r>
 *     ...
 *     </data>
 *     </tmsp_potential_file>
 *
 * XML宣言も字下げも無く、改行は閉じタグの直後にだけ入る。空要素も<comment/>
 * ではなく開閉の対で書く。属性、コメント、CDATA、名前空間は現れない。
 * この字面はtm_libの TmBarnFile::SaveXmlSub が決めており、本ヘッダは同じ
 * シリアライザを通すので、字面の一致は再現ではなく構造から従う。
 *
 * 単位は r が meter、 ln_r が無次元、 V が eV で負は引力である。
 * 原子単位系 (ln(r/Bohr)、Hartree) への換算は ToAtomicUnits が行う。
 *
 * 書き手は TMSP62 に2つあり字面が2種類ある。TmDocCalcPotential::FileBox は
 * material / atom / comment を出し、TmAPotential::SaveToFile は出さない。
 * 本ヘッダはどちらも読め、書き出しは前者の形 (メタデータ付き) を出す。
 *
 * =========================================================
 *  精度
 * =========================================================
 * TMSP62の数値はlong doubleを名乗るが、ファイルを経由すると精度が2箇所で落ちる。
 * 書き出しは TProcessString::ToString のテンプレート実体が精度指定なしの
 * ss << value なので有効数字6桁になり、読み込みは ToLDouble が関数内で double を
 * 宣言して読むので仮数53ビットが上限になる。
 *
 * 本ヘッダは XML の構造だけを tm_lib に任せ、数値タグは BoxSafeString で生テキスト
 * として出し入れし、書き出しを max_digits10 (long double で21桁)、読み込みを
 * long double の istringstream で行う。TMSP62 の ToLDouble は21桁の文字列も
 * double として読めるので後方互換は保たれ、本ヘッダどうしの往復では丸めが入らない。
 *
 * 6桁で書かれた既存ファイルを読むと ln_r の量子は 10^-4 になる。刻み 0.01 に対して
 * 相対1%であり、ThCubicSpline の等間隔判定
 *
 *     (n-1) max_i |h_i - hbar| <= hbar/2
 *
 * を壊しそうに見える。実測すると壊れない。TMSP62 の既定 (r0 = 1e-16 m、刻み 0.01、
 * n = 1409) では max|h_i - hbar| が 1.9e-18 にとどまり、判定は通る。
 *
 * 理由は2つの条件が同時に成り立っているからである。第一に |ln r| が [22.7, 36.9] に
 * 収まるので、有効数字6桁は全域で小数第4位に固定される。第二に刻み 0.01 が量子
 * 10^-4 の整数倍である。この2つの下では、丸めが全要素を同じ 10^-4 格子へ吸着させ、
 * 丸め誤差が全要素で同一になるため差分に現れない。丸めは格子を壊すのではなく、
 * 厳密な10進格子へ揃える向きに働く。
 *
 * 壊れるのは上の条件が破れたときである。実測値を挙げる。
 *
 *   刻み 0.0100007 (量子の整数倍でない)  max|h_i - hbar| = 9.9e-5、判定は落ちる
 *   |ln r| = 10 をまたぐ (桁数が4桁から5桁へ変わる)  同 2.0e-5、判定は落ちる
 *
 * 一方で exp(ln_r_i) と r_i のずれは6桁の書式どおりに残る。TMSP62 の範囲で実測
 * 4.3e-5 である。r と ln_r が独立に丸められるためで、こちらは格子の等間隔性とは
 * 別の話である。どちらを正とするかは本ヘッダでは決めない。IsUniformLnRGrid と
 * MaxExpLnRMismatch で測れるようにしてある。
 *
 * =========================================================
 *  例外の規約
 * =========================================================
 * 公開 API が送出するのは std::runtime_error と std::invalid_argument だけである。
 * tm_lib の TmError は送出しない。シグネチャにも現れない。
 *
 *   std::runtime_error    ファイルが開けない。tm_lib 由来の入出力の失敗。
 *   std::invalid_argument 内容の契約違反。
 *
 * TmError は std::exception を継承しておらず what() が非 const なので、
 * catch(TmError &e) で受けて e.what() を取り、接頭辞を付けて runtime_error として
 * 送出し直す。素性の不明な送出も catch(...) で runtime_error に落とす。
 *
 * 契約違反として検査するのは次である。TMSP62 はいずれも検査していない。
 *
 *   - ルート要素 tmsp_potential_file が無い。
 *   - data 要素が無い。
 *   - i の中に r、ln_r、V のいずれかが無い。TMSP62 は無言で 0 を入れる。
 *   - 数値として解析できない。末尾に余分な文字がある場合を含む。
 *   - 数値が非有限である。
 *   - i が1つも無い。
 *   - 書き出し時に3本の長さが揃っていない。
 *   - ThMapAPotential::Find で未登録のキーを引いた。
 *
 * r の狭義単調増加は検査しない。読み取りは数表を忠実に写すことに徹し、格子として
 * 使えるかの判断は呼び出し側 (S3) で行う。診断は MeanLnRStep などで得られる。
 *
 * 解析側の非有限の検査 (_ToValue の isfinite) は、このツールチェーンでは到達しない。
 * libstdc++ の num_get は long double に対して inf も nan も受理せず、1e5000 の
 * ように溢れる指数も failbit を立てて有限の最大値を残すためである。解析に成功して
 * 非有限になる入力が作れない。他の実装や locale では受理されうるので検査は残すが、
 * 現状では未到達の防御である。書き出し側 (_ToText と _ValidateForWrite) の同じ検査は
 * 呼び出し側が値を直接入れられるので到達し、検査で押さえてある。
 *
 * 書き出しの契約違反は、ルートラックを作った後に送出する。TmBarnFile のデストラクタ
 * は書き込みモードで SaveXml() を呼び、SaveXml は BarnXmlRack->Child.front() を
 * 空検査なしで参照する。書き込みモードの TmBarnFile が生きている間に、ルートラックを
 * 作る前の例外が飛ぶと空の list に front() が掛かって未定義動作になる。
 * BarnBox は OpenRack(root_tag) を通してから _ValidateForWrite を呼ぶので、送出しうる
 * 契約違反はすべてこの窓の外にある。デストラクタは切り詰めた XML
 * (<tmsp_potential_file></tmsp_potential_file>) を書くが、落ちない。
 *
 * SaveToFile と ToXmlString は加えて tm_lib のオブジェクトを作る前にも検査する。
 * これは別の保証であり、不正な数表に対してファイルを作らないためである。
 *
 * 閉じられない窓が1つ残る。OpenRack 自身の new が std::bad_alloc を送出する場合で
 * ある。tm_lib を変更しない範囲では回避できない。
 *
 * [ORIG] 書き出しの契約違反は、tm_lib のオブジェクトを作る前に送出する。TmBarnFile の
 * [ORIG] デストラクタは書き込みモードで SaveXml() を呼び、SaveXml は Child.front() を
 * [ORIG] 空検査なしで参照する。書き込みモードの TmBarnFile が生きている間にルートラックを
 * [ORIG] 作る前の例外が飛ぶと、空の list に front() が掛かる。_ValidateForWrite を
 * [ORIG] SaveToFile と ToXmlString の先頭へ置くのはこのためである。
 *
 * 読み込みが例外を送出した場合、インスタンスは呼び出し前の状態のまま である。
 * 一時オブジェクトへ読んでから差し替えるためである。
 *
 * =========================================================
 *  ここに無いもの
 * =========================================================
 * スプライン補間 (TMSP62 の InitSpline、GetPotential_eV、Pr_、Pr2_) は持たない。
 * S3 で ThAtomicPotential 側に入れる。クラスタとの突き合わせも持たない。
 *
 * 書き出し中の入出力エラーは検出できない。TmBarnFile はデストラクタで SaveXml を
 * 呼ぶ形であり、デストラクタからは例外を出せず、SaveXmlSub も fprintf の戻り値を
 * 見ない。検出できるのは fopen の失敗までである。
 *
 * ToXmlString が返すのは SaveToFile が fprintf へ渡す文字列と同じものである。
 * ディスク上のバイト列は、TmBarnFile がテキストモードで開くため Windows では
 * 改行が CRLF になる。読み戻すときに逆変換されるので往復には影響しない。
 */

#include "TmBarnFile.h"

#include "PhysicalConst.h"
#include "ThAtomicPotential.h"

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

/*!
 * \brief 1原子分の TMSP62 ポテンシャル数表。
 *
 * TMSP62 の TmAPotential に対応する。3本の配列は同じ長さで、添字が同じ要素が
 * 同じ点を指す。
 */
class ThAPotential
{
public:
    //! TMSP62 のルートタグ。
    static constexpr const char *kRootTag = "tmsp_potential_file";

    std::string atom_name_;        //!< 呼び出し側が付ける名前。ファイルには入らない
    std::string atom_element_;     //!< 元素記号。ファイルの atom 要素
    std::string source_file_name_; //!< 読み込み元。ファイルには入らない
    std::string material_;         //!< ファイルの material 要素
    std::string comment_;          //!< ファイルの comment 要素

    std::vector<long double> r_meter_;  //!< 動径座標 [meter]
    // [ORIG] std::vector<long double> r_m_;  //!< 動径座標 [meter]
    std::vector<long double> ln_r_meter_; //!< ln(r/1 m)。無次元
    // [ORIG] std::vector<long double> ln_r_; //!< ln(r/1 m)。無次元
    std::vector<long double> V_eV_; //!< ポテンシャル [eV]。引力が負

    //! 数表を持っているか。
    bool IsReady() const { return !r_meter_.empty(); }
    // [ORIG] bool IsReady() const { return !r_m_.empty(); }

    //! 点数。
    std::size_t Size() const { return r_meter_.size(); }
    // [ORIG] std::size_t Size() const { return r_m_.size(); }

    //! マフィンティン境界の半径 [meter]。数表が空なら invalid_argument。
    long double GetEdgeR_meter() const
    // [ORIG] long double GetEdgeR_m() const
    {
        if(r_meter_.empty()){
        // [ORIG] if(r_m_.empty()){
            throw std::invalid_argument("ThAPotential::GetEdgeR_meter: no data");
            // [ORIG] throw std::invalid_argument("ThAPotential::GetEdgeR_m: no data");
        }
        return r_meter_.back();
        // [ORIG] return r_m_.back();
    }

    //! マフィンティン境界の ln r。数表が空なら invalid_argument。
    long double GetEdgeLnR_meter() const
    // [ORIG] long double GetEdgeLnR_m() const
    {
        if(ln_r_meter_.empty()){
        // [ORIG] if(ln_r_.empty()){
            throw std::invalid_argument("ThAPotential::GetEdgeLnR_meter: no data");
            // [ORIG] throw std::invalid_argument("ThAPotential::GetEdgeLnR_m: no data");
        }
        return ln_r_meter_.back();
        // [ORIG] return ln_r_.back();
    }

    /*!
     * \brief XML の読み書きを1つの関数で行う。TMSP62 の TmAPotential::BarnBox と同じ形。
     *
     * bf の モードが "r" なら読み、"w" なら書く。同じ OpenRack / Box / CloseRack の
     * 並びを通るので、読みと書きの形式が一致することが構造から従う。
     *
     * 読み書きの双方を1つの関数に持たせるため const にできない。したがって
     * SaveToFile と ToXmlString も非 const である。th_lib の他のヘッダとは異なる。
     *
     * bf が書き込みモードの TmBarnFile である場合、この関数が送出しても呼び出し側は
     * 落ちない。契約検査を OpenRack(root_tag) の後に置き、~TmBarnFile が空の
     * Child に front() を掛ける窓を通らないようにしてある (冒頭「例外の規約」)。
     * このとき bf のデストラクタは <tmsp_potential_file></tmsp_potential_file> だけ
     * を書く。
     */
    void BarnBox(TmBarnXml &bf, const std::string &root_tag)
    {
        const std::string tag = "ThAPotential::BarnBox: ";
        const bool writing = (bf.GetMode() == "w");

        // [ORIG] if(writing){
        // [ORIG]     // 呼び出し元が既に検査している。ここは BarnBox を直接呼ぶ経路のための
        // [ORIG]     // 防御であり、SaveToFile / ToXmlString からは到達しない。
        // [ORIG]     _ValidateForWrite(tag);
        // [ORIG] }else{
        if(!writing){
            r_meter_.clear();
            // [ORIG] r_m_.clear();
            ln_r_meter_.clear();
            // [ORIG] ln_r_.clear();
            V_eV_.clear();
            material_.clear();
            atom_element_.clear();
            comment_.clear();
        }

        if(!bf.OpenRack(root_tag)){
            throw std::invalid_argument(tag + "root element <" + root_tag + "> not found");
        }
        // 書き込みモードの契約検査はここに置く。OpenRack より前へ戻すと、呼び出し側が
        // 書き込みモードの TmBarnFile を持っている場合に ~TmBarnFile -> SaveXml が
        // 空の Child へ front() を掛ける。書き込みモードの OpenRack は常に真を返し
        // Current->AddChild() でルートラックを1つ積むので、この位置なら窓の外である。
        // 呼び出し元 SaveToFile / ToXmlString からは2度目の検査になる。
        if(writing){
            _ValidateForWrite(tag);
        }
        // 文字列タグは BoxString を使い、実体参照の扱いを tm_lib に任せる。
        // 読み込みで見つからなければ空文字列になる。TMSP62 の書き手の一方は
        // これらを出さないので、欠落を契約違反としない。
        bf.BoxString("material", material_,     "");
        bf.BoxString("atom",     atom_element_, "");
        bf.BoxString("comment",  comment_,      "");

        if(!bf.OpenRack("data")){
            throw std::invalid_argument(tag + "<data> not found");
        }
        for(std::size_t i = 0; ; ++i){
            std::string sr, sl, sv;
            if(writing){
                if(i >= r_meter_.size()) break;
                // [ORIG] if(i >= r_m_.size()) break;
                sr = _ToText(tag, "r",    r_meter_ [i]);
                // [ORIG] sr = _ToText(tag, "r",    r_m_ [i]);
                sl = _ToText(tag, "ln_r", ln_r_meter_[i]);
                // [ORIG] sl = _ToText(tag, "ln_r", ln_r_[i]);
                sv = _ToText(tag, "V",    V_eV_[i]);
            }
            if(!bf.OpenRack("i")) break;
            const bool fr = bf.BoxSafeString("r",    sr, "");
            const bool fl = bf.BoxSafeString("ln_r", sl, "");
            const bool fv = bf.BoxSafeString("V",    sv, "");
            bf.CloseRack();
            if(!writing){
                if(!fr || !fl || !fv){
                    throw std::invalid_argument(tag + "<i> lacks r, ln_r or V");
                }
                r_meter_ .push_back(_ToValue(tag, "r",    sr));
                // [ORIG] r_m_ .push_back(_ToValue(tag, "r",    sr));
                ln_r_meter_.push_back(_ToValue(tag, "ln_r", sl));
                // [ORIG] ln_r_.push_back(_ToValue(tag, "ln_r", sl));
                V_eV_.push_back(_ToValue(tag, "V",    sv));
            }
        }
        bf.CloseRack(); // data
        bf.CloseRack(); // root

        if(!writing && r_meter_.empty()){
        // [ORIG] if(!writing && r_m_.empty()){
            throw std::invalid_argument(tag + "<data> has no <i> element");
        }
    }

    /*!
     * \brief ファイルから読む。
     *
     * 一時オブジェクトへ読んでから差し替えるので、送出した場合のインスタンスは
     * 呼び出し前のままである。atom_name_ は引き継ぐ。
     */
    void LoadFromFile(const std::string &path)
    {
        const std::string tag = "ThAPotential::LoadFromFile: ";
        ThAPotential tmp;
        try{
            // 4引数コンストラクタは先頭4096バイトを NUL 終端せずに std::string へ
            // 渡すため使わない。ルートタグは BarnBox が OpenRack の戻り値で見る。
            TmBarnFile bf(path, "r");
            tmp.BarnBox(bf, kRootTag);
        }
        catch(const std::invalid_argument &)          { throw; }
        catch(const std::exception &e)                { throw std::runtime_error(tag + e.what()); }
        catch(TmError &e)                             { throw std::runtime_error(tag + std::string(e.what())); }
        catch(...)                                    { throw std::runtime_error(tag + "unknown error"); }
        tmp.atom_name_        = atom_name_;
        tmp.source_file_name_ = path;
        _Assign(tmp);
    }

    //! XML 文字列から読む。ファイルを作らずに字面を与えるために置く。
    void LoadFromString(const std::string &xml)
    {
        const std::string tag = "ThAPotential::LoadFromString: ";
        ThAPotential tmp;
        try{
            TmBarnXml bx("r");
            bx.SetXmlString(xml);
            tmp.BarnBox(bx, kRootTag);
        }
        catch(const std::invalid_argument &)          { throw; }
        catch(const std::exception &e)                { throw std::runtime_error(tag + e.what()); }
        catch(TmError &e)                             { throw std::runtime_error(tag + std::string(e.what())); }
        catch(...)                                    { throw std::runtime_error(tag + "unknown error"); }
        tmp.atom_name_        = atom_name_;
        tmp.source_file_name_ = source_file_name_;
        _Assign(tmp);
    }

    /*!
     * \brief ファイルへ書く。
     *
     * fopen の失敗は runtime_error になる。書き出し中の入出力エラーは検出できない。
     * TmBarnFile がデストラクタで書くためである。
     */
    void SaveToFile(const std::string &path)
    {
        const std::string tag = "ThAPotential::SaveToFile: ";
        // ファイルを開く前に検査する。TmBarnFile のデストラクタは書き込みモードで
        // SaveXml() を呼び、SaveXml は BarnXmlRack->Child.front() を空検査なしで
        // 参照する。書き込みモードの TmBarnFile が生きている間にルートラックを
        // 作る前の例外が飛ぶと、空の list に front() が掛かって未定義動作になる。
        // 契約違反の送出をここへ前倒しし、その窓に入らないようにする。
        _ValidateForWrite(tag);
        try{
            TmBarnFile bf(path, "w");
            BarnBox(bf, kRootTag);
        }
        catch(const std::invalid_argument &)          { throw; }
        catch(const std::exception &e)                { throw std::runtime_error(tag + e.what()); }
        catch(TmError &e)                             { throw std::runtime_error(tag + std::string(e.what())); }
        catch(...)                                    { throw std::runtime_error(tag + "unknown error"); }
    }

    /*!
     * \brief 書き出す XML を文字列として返す。
     *
     * SaveToFile が fprintf へ渡す文字列と同じものである。ディスク上のバイト列は
     * テキストモードの改行変換により Windows では CRLF になる。
     */
    std::string ToXmlString()
    {
        const std::string tag = "ThAPotential::ToXmlString: ";
        // SaveToFile と同じ順序にそろえる。TmBarnXml のデストラクタは SaveXml を
        // 呼ばないのでここでの前倒しは安全側の統一である。
        _ValidateForWrite(tag);
        std::string out;
        try{
            TmBarnXml bx("w");
            BarnBox(bx, kRootTag);
            bx.GetXmlString(out);
        }
        catch(const std::invalid_argument &)          { throw; }
        catch(const std::exception &e)                { throw std::runtime_error(tag + e.what()); }
        catch(TmError &e)                             { throw std::runtime_error(tag + std::string(e.what())); }
        catch(...)                                    { throw std::runtime_error(tag + "unknown error"); }
        return out;
    }

    /*!
     * \brief 原子単位系へ換算する。ln(r/m) -> ln(r/Bohr)、eV -> Hartree。
     *
     * 1 Bohr = cnst::bohr_to_angst * 1e-10 m、1 Hartree = cnst::hartree_to_ev eV である。
     * 定数は PhysicalConst.h にある。
     * [ORIG]      * 1 Bohr = kBohrToAngst * 1e-10 m、1 Hartree = kHartreeToEV eV である。
     * [ORIG]      * 定数は ThAtomicPotential.h にある。
     *
     * 返すのは r [Bohr] ではなく ln r である。ThAtomicPotential::InitParamsFromGrid が
     * ln r 格子を取るためで、r が要る側は exp で導ける。ln r を正とする方針に従う。
     *
     *     ln(r/Bohr) = ln(r/1 m) - ln(a0[m])
     *
     * 定数差だけで作る。exp と ln を往復させないので ln r 格子の等間隔性が丸めで
     * 崩れない。r_meter_ を経由しないため、6桁で書かれたファイルで r と ln_r が
     * 相対 4.3e-5 食い違っていても ln_r 側だけが使われる。
     *
     * S5 では out_r_bohr を返していた。S3a で出力を変えた。
     */
    void ToAtomicUnits(
        std::vector<long double> &out_ln_r_bohr,
        std::vector<long double> &out_V_hartree) const
    {
        const std::string tag = "ThAPotential::ToAtomicUnits: ";
        if(ln_r_meter_.empty()){
            throw std::invalid_argument(tag + "no data");
        }
        if(V_eV_.size() != ln_r_meter_.size()){
            throw std::invalid_argument(tag + "ln_r_meter_ and V_eV_ have different sizes");
        }
        const long double bohr_m    = cnst::bohr_to_angst * 1.0e-10L;
// [ORIG]         const long double bohr_m    = kBohrToAngst * 1.0e-10L;
        const long double ln_bohr_m = std::log(bohr_m);
        out_ln_r_bohr.assign(ln_r_meter_.size(), 0.0L);
        out_V_hartree.assign(ln_r_meter_.size(), 0.0L);
        for(std::size_t i = 0; i < ln_r_meter_.size(); ++i){
            out_ln_r_bohr[i] = ln_r_meter_[i] - ln_bohr_m;
            out_V_hartree[i] = V_eV_[i] / cnst::hartree_to_ev;
// [ORIG]             out_V_hartree[i] = V_eV_[i] / kHartreeToEV;
        }
        // [ORIG] /*!
        // [ORIG] * \brief 原子単位系へ換算する。meter -> Bohr、eV -> Hartree。
        // [ORIG] *
        // [ORIG] * 1 Bohr = kBohrToAngst * 1e-10 m、1 Hartree = kHartreeToEV eV である。
        // [ORIG] * 定数は ThAtomicPotential.h にある。
        // [ORIG] */
        // [ORIG] void ToAtomicUnits(
        // [ORIG] std::vector<long double> &out_r_bohr,
        // [ORIG] std::vector<long double> &out_V_hartree) const
        // [ORIG] {
        // [ORIG] const std::string tag = "ThAPotential::ToAtomicUnits: ";
        // [ORIG] if(r_meter_.empty()){
        // [ORIG] // [ORIG] if(r_m_.empty()){
        // [ORIG] throw std::invalid_argument(tag + "no data");
        // [ORIG] }
        // [ORIG] if(V_eV_.size() != r_meter_.size()){
        // [ORIG] // [ORIG] if(V_eV_.size() != r_m_.size()){
        // [ORIG] throw std::invalid_argument(tag + "r_meter_ and V_eV_ have different sizes");
        // [ORIG] // [ORIG] throw std::invalid_argument(tag + "r_m_ and V_eV_ have different sizes");
        // [ORIG] }
        // [ORIG] const long double bohr_m = kBohrToAngst * 1.0e-10L;
        // [ORIG] out_r_bohr   .assign(r_meter_.size(), 0.0L);
        // [ORIG] // [ORIG] out_r_bohr   .assign(r_m_.size(), 0.0L);
        // [ORIG] out_V_hartree.assign(r_meter_.size(), 0.0L);
        // [ORIG] // [ORIG] out_V_hartree.assign(r_m_.size(), 0.0L);
        // [ORIG] for(std::size_t i = 0; i < r_meter_.size(); ++i){
        // [ORIG] // [ORIG] for(std::size_t i = 0; i < r_m_.size(); ++i){
        // [ORIG] out_r_bohr[i]    = r_meter_ [i] / bohr_m;
        // [ORIG] // [ORIG] out_r_bohr[i]    = r_m_ [i] / bohr_m;
        // [ORIG] out_V_hartree[i] = V_eV_[i] / kHartreeToEV;
        // [ORIG] }
        // [ORIG] }
    }

    // -----------------------------------------------------------------
    //  格子の診断
    // -----------------------------------------------------------------
    /*!
     * \brief ln r の平均刻み hbar = (ln_r[n-1] - ln_r[0])/(n-1)。点が2未満なら0。
     */
    long double MeanLnRStep() const
    {
        const std::size_t n = ln_r_meter_.size();
        // [ORIG] const std::size_t n = ln_r_.size();
        if(n < 2) return 0.0L;
        return (ln_r_meter_[n-1] - ln_r_meter_[0]) / static_cast<long double>(n - 1);
        // [ORIG] return (ln_r_[n-1] - ln_r_[0]) / static_cast<long double>(n - 1);
    }

    //! max_i |h_i - hbar|。点が2未満なら0。
    long double MaxLnRDeviation() const
    {
        const std::size_t n = ln_r_meter_.size();
        // [ORIG] const std::size_t n = ln_r_.size();
        if(n < 2) return 0.0L;
        const long double hbar = MeanLnRStep();
        long double worst = 0.0L;
        for(std::size_t i = 1; i < n; ++i){
            const long double dev = std::fabs((ln_r_meter_[i] - ln_r_meter_[i-1]) - hbar);
            // [ORIG] const long double dev = std::fabs((ln_r_[i] - ln_r_[i-1]) - hbar);
            if(!(dev <= worst)) worst = dev;
        }
        return worst;
    }

    /*!
     * \brief ThCubicSpline が ln r 格子を等間隔とみなすか。
     *
     * 判定式は ThCubicSpline::_uniform_step と同じである。
     *
     *     hbar > 0、hbar が有限、(n-1) max|h_i - hbar| <= hbar/2、1/hbar が有限
     *
     * 比較はすべて否定形で書く。NaN が混じった場合に安全側 (等間隔とみなさない)
     * へ落とすためである。
     */
    bool IsUniformLnRGrid() const
    {
        const std::size_t n = ln_r_meter_.size();
        // [ORIG] const std::size_t n = ln_r_.size();
        if(n < 2) return false;
        const long double hbar = MeanLnRStep();
        if(!(hbar > 0.0L))       return false;
        if(!std::isfinite(hbar)) return false;
        const long double tol = 0.5L * hbar / static_cast<long double>(n - 1);
        if(!(MaxLnRDeviation() <= tol)) return false;
        if(!std::isfinite(1.0L / hbar)) return false;
        return true;
    }

    /*!
     * \brief max_i |exp(ln_r_i) - r_i| / |r_i|。r_i が0の点は飛ばす。
     *
     * r と ln_r は独立に丸められて書かれるので、6桁の既存ファイルではこの値が
     * 10^-4 程度になる。どちらを正とするかを決める材料である。
     */
    long double MaxExpLnRMismatch() const
    {
        const std::size_t n = r_meter_.size();
        // [ORIG] const std::size_t n = r_m_.size();
        if(n == 0 || ln_r_meter_.size() != n) return 0.0L;
        // [ORIG] if(n == 0 || ln_r_.size() != n) return 0.0L;
        long double worst = 0.0L;
        for(std::size_t i = 0; i < n; ++i){
            if(r_meter_[i] == 0.0L) continue;
            // [ORIG] if(r_m_[i] == 0.0L) continue;
            const long double rel =
                std::fabs(std::exp(ln_r_meter_[i]) - r_meter_[i]) / std::fabs(r_meter_[i]);
                // [ORIG] std::fabs(std::exp(ln_r_[i]) - r_m_[i]) / std::fabs(r_m_[i]);
            if(!(rel <= worst)) worst = rel;
        }
        return worst;
    }

private:
    /*!
     * \brief 書き出せる状態かを検査する。
     *
     * 3本の長さが揃っていること、点が1つ以上あること、すべて有限であることを見る。
     * 呼び出し元は tm_lib のオブジェクトを作る前にこれを呼ぶ。理由は SaveToFile の
     * コメントにある。
     */
    void _ValidateForWrite(const std::string &tag) const
    {
        if(r_meter_.empty()){
        // [ORIG] if(r_m_.empty()){
            throw std::invalid_argument(tag + "no data point to write");
        }
        if(ln_r_meter_.size() != r_meter_.size() || V_eV_.size() != r_meter_.size()){
        // [ORIG] if(ln_r_.size() != r_m_.size() || V_eV_.size() != r_m_.size()){
            throw std::invalid_argument(tag + "r_meter_, ln_r_meter_ and V_eV_ have different sizes");
            // [ORIG] throw std::invalid_argument(tag + "r_m_, ln_r_ and V_eV_ have different sizes");
        }
        for(std::size_t i = 0; i < r_meter_.size(); ++i){
        // [ORIG] for(std::size_t i = 0; i < r_m_.size(); ++i){
            if(!std::isfinite(r_meter_[i]) || !std::isfinite(ln_r_meter_[i]) || !std::isfinite(V_eV_[i])){
            // [ORIG] if(!std::isfinite(r_m_[i]) || !std::isfinite(ln_r_[i]) || !std::isfinite(V_eV_[i])){
                throw std::invalid_argument(tag + "non-finite value in the table");
            }
        }
    }

    //! 3本と文字列をまとめて差し替える。送出しうる複製を先に済ませてから swap する。
    void _Assign(ThAPotential &src)
    {
        r_meter_ .swap(src.r_meter_);
        // [ORIG] r_m_ .swap(src.r_m_);
        ln_r_meter_.swap(src.ln_r_meter_);
        // [ORIG] ln_r_.swap(src.ln_r_);
        V_eV_.swap(src.V_eV_);
        atom_name_        = src.atom_name_;
        atom_element_     = src.atom_element_;
        source_file_name_ = src.source_file_name_;
        material_         = src.material_;
        comment_          = src.comment_;
    }

    /*!
     * \brief long double を往復可能な桁数で文字列にする。
     *
     * max_digits10 (x87 拡張倍精度で21) を指定すると、値 -> 文字列 -> 値 の往復が
     * 厳密になる。tm_lib の BoxLDouble は精度指定が無く6桁になるので使わない。
     */
    static std::string _ToText(const std::string &tag, const char *who, long double v)
    {
        if(!std::isfinite(v)){
            throw std::invalid_argument(
                tag + "non-finite value in " + who);
        }
        std::ostringstream oss;
        oss << std::setprecision(std::numeric_limits<long double>::max_digits10) << v;
        return oss.str();
    }

    /*!
     * \brief 文字列を long double として解析する。
     *
     * tm_lib の ToLDouble は関数内で double を宣言して読むため仮数53ビットで
     * 頭打ちになる。ここは long double のまま読む。末尾に余分な文字が残る場合と
     * 非有限値は契約違反とする。
     */
    static long double _ToValue(const std::string &tag, const char *who, const std::string &text)
    {
        std::istringstream iss(text);
        long double v = 0.0L;
        if(!(iss >> v)){
            throw std::invalid_argument(
                tag + "cannot parse " + who + ": [" + text + "]");
        }
        char extra = 0;
        if(iss >> extra){
            throw std::invalid_argument(
                tag + "trailing characters after " + who + ": [" + text + "]");
        }
        if(!std::isfinite(v)){
            throw std::invalid_argument(
                tag + "non-finite value in " + who + ": [" + text + "]");
        }
        return v;
    }
};

/*!
 * \brief 原子名から ThAPotential を引くマップ。TMSP62 の TmMapAPotential に対応する。
 */
class ThMapAPotential : public std::map<std::string, ThAPotential>
{
public:
    //! 全消去。
    void Clear() { clear(); }

    //! atom_name_ をキーとして登録する。既存のキーは上書きしない。
    void Add(const ThAPotential &v)
    {
        insert(std::pair<std::string, ThAPotential>(v.atom_name_, v));
    }

    //! 登録済みの原子を引く。未登録なら invalid_argument。
    ThAPotential &Find(const std::string &atom_name)
    {
        iterator p = find(atom_name);
        if(p == end()){
            throw std::invalid_argument(
                "ThMapAPotential::Find: potential is not found: " + atom_name);
        }
        return p->second;
    }

    //! ファイルを読んで atom_name をキーに登録する。既存のキーがあれば置き換える。
    void LoadFile(const std::string &atom_name, const std::string &path)
    {
        ThAPotential ap;
        ap.atom_name_ = atom_name;
        ap.LoadFromFile(path);
        (*this)[atom_name] = ap;
    }
};

#endif // TH_MAP_A_POTENTIAL_H
