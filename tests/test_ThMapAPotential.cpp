/*!
 * \file test_ThMapAPotential.cpp
 * \brief ThMapAPotential の受け入れ検査。ctest から実行する。
 *
 * 検査関数は8本である。check() の呼び出しはこれより多い。
 *
 *   V1 往復 (SaveToFile -> LoadFromFile) の全ビット一致
 *   V2 TMSP62 が出す2種の字面の読み取り
 *   V3 例外契約
 *   V4 書き出しの字面
 *   V5 単位換算
 *   V6 格子の診断
 *   V7 ThMapAPotential
 *   V8 アクセサの契約
 *
 * tm_lib のヘッダを直接 include しない。ThMapAPotential.h 経由でのみ触る。
 * ただし TmBarnFile と TmBarnXml は BarnBox の公開シグネチャに現れる型なので、
 * V3e はこれらを名指しする。BarnBox を書き込みモードの TmBarnFile と直接使う経路
 * は、その形でしか検査できないためである。
 * tm_lib の例外型 TmError は名前を出さない。公開 API から出ないことを、
 * catch(const std::exception&) で受かることをもって確認する。
 *
 * [ORIG] 検査関数は7本である。check() の呼び出しはこれより多い。
 * [ORIG] tm_lib のヘッダを直接 include しない。ThMapAPotential.h 経由でのみ触る。
 * [ORIG] tm_lib の例外型 TmError も名前を出さない。公開 API から出ないことを、
 * [ORIG] catch(const std::exception&) で受かることをもって確認する。
 *
 * 終了コードは失敗0で0、それ以外で1である。
 */

#include "ThMapAPotential.h"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

typedef long double LD;

static int g_fail = 0;
static void check(bool ok, const char *tag)
{
    std::printf("%s %s\n", ok ? "[ OK ]" : "[FAIL]", tag);
    if(!ok) ++g_fail;
}

/*!
 * \brief long double 2値のビット比較。先頭10バイトを見る。
 *
 * x87 拡張倍精度は16バイト境界に80ビットで置かれる。== ではなくビットで見るのは、
 * 往復が厳密であることを主張するためである。
 */
static bool same_bits(LD a, LD b) { return std::memcmp(&a, &b, 10) == 0; }

//! スクラッチのファイル名。ctest の作業ディレクトリに作る。
static std::string tmp_path(const char *name)
{
    return std::string("test_ThMapAPotential_") + name + ".xml";
}

// =====================================================================
// 参照と道具
// =====================================================================
/*!
 * \brief TMSP62 と同じ作りの数表を組む。
 *
 * ln r を等間隔に取り r = exp(ln r)、V は切断クーロン -Z e^2/(4 pi eps0 r) を eV で
 * 与える。原子単位系での -Z/r [Hartree] を eV と meter へ直した形である。
 */
static ThAPotential make_table(std::size_t n, LD z = 29.0L,
                               LD ln_r0 = -36.841361487904734L, LD step = 0.01L)
{
    ThAPotential ap;
    ap.atom_name_    = "Cu1";
    ap.atom_element_ = "Cu";
    ap.material_     = "Cu";
    ap.comment_      = "generated for test";
    const LD bohr_m = cnst::bohr_to_angst * 1.0e-10L;
    for(std::size_t i = 0; i < n; ++i){
        const LD lnr = ln_r0 + step * static_cast<LD>(i);
        const LD r   = std::exp(lnr);
        const LD r_bohr = r / bohr_m;
        ap.ln_r_meter_.push_back(lnr);
        // [ORIG] ap.ln_r_.push_back(lnr);
        ap.r_meter_ .push_back(r);
        // [ORIG] ap.r_m_ .push_back(r);
        ap.V_eV_.push_back(-z / r_bohr * cnst::hartree_to_ev);
    }
    return ap;
}

//! 有効数字 d 桁へ丸めた文字列を経由した値を返す。TMSP62 の書式を模す。
static LD round_sig(LD v, int d)
{
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*Lg", d, v);
    return std::strtold(buf, nullptr);
}

// =====================================================================
// V1: 往復
// =====================================================================
static void testV1()
{
    const std::size_t nn[5] = { 2, 3, 5, 101, 1409 };
    long long compared = 0;
    long long mismatched = 0;
    bool meta_ok = true;
    for(int q = 0; q < 5; ++q){
        ThAPotential src = make_table(nn[q]);
        const std::string path = tmp_path("roundtrip");
        src.SaveToFile(path);

        ThAPotential dst;
        dst.atom_name_ = src.atom_name_;
        dst.LoadFromFile(path);

        if(dst.Size() != src.Size()){
            std::printf("      V1 n=%d: size %d != %d\n", (int)nn[q],
                        (int)dst.Size(), (int)src.Size());
            mismatched += 1;
            continue;
        }
        for(std::size_t i = 0; i < src.Size(); ++i){
            compared += 3;
            if(!same_bits(dst.r_meter_ [i], src.r_meter_ [i])) ++mismatched;
            // [ORIG] if(!same_bits(dst.r_m_ [i], src.r_m_ [i])) ++mismatched;
            if(!same_bits(dst.ln_r_meter_[i], src.ln_r_meter_[i])) ++mismatched;
            // [ORIG] if(!same_bits(dst.ln_r_[i], src.ln_r_[i])) ++mismatched;
            if(!same_bits(dst.V_eV_[i], src.V_eV_[i])) ++mismatched;
        }
        if(dst.material_     != src.material_)     meta_ok = false;
        if(dst.atom_element_ != src.atom_element_) meta_ok = false;
        if(dst.comment_      != src.comment_)      meta_ok = false;
        if(dst.atom_name_    != src.atom_name_)    meta_ok = false;
        if(dst.source_file_name_ != path)          meta_ok = false;
    }
    std::printf("      V1 compared %lld values, mismatched %lld\n", compared, mismatched);
    check(mismatched == 0, "V1a round trip through a file is bit exact");
    check(meta_ok, "V1b round trip preserves the metadata");

    // ToXmlString -> LoadFromString も同じ往復になる。
    {
        ThAPotential src = make_table(37);
        const std::string xml = src.ToXmlString();
        ThAPotential dst;
        dst.LoadFromString(xml);
        bool ok = (dst.Size() == src.Size());
        for(std::size_t i = 0; ok && i < src.Size(); ++i){
            ok = same_bits(dst.r_meter_[i],  src.r_meter_[i])
            // [ORIG] ok = same_bits(dst.r_m_[i],  src.r_m_[i])
              && same_bits(dst.ln_r_meter_[i], src.ln_r_meter_[i])
              // [ORIG] && same_bits(dst.ln_r_[i], src.ln_r_[i])
              && same_bits(dst.V_eV_[i], src.V_eV_[i]);
        }
        check(ok, "V1c round trip through a string is bit exact");
    }
}

// =====================================================================
// V2: TMSP62 が出す字面
// =====================================================================
/*!
 * \brief 実コードから起こした固定字面を読む。
 *
 * TmBarnFile::SaveXmlSub は <tag> + 内容 + 子 + </tag>\n を書くので、改行は閉じタグ
 * の直後にだけ入る。数値は6桁である。書き手は2つあり、TmDocCalcPotential::FileBox
 * は material / atom / comment を出し、TmAPotential::BarnBox は出さない。
 */
static void testV2()
{
    // 書き手1: メタデータ付き
    const std::string with_meta =
        "<tmsp_potential_file><material>Cu</material>\n"
        "<atom>Cu</atom>\n"
        "<comment>one dimensional potential</comment>\n"
        "<data><i><r>1e-16</r>\n"
        "<ln_r>-36.8414</ln_r>\n"
        "<V>-1.23457e+06</V>\n"
        "</i>\n"
        "<i><r>1.01005e-16</r>\n"
        "<ln_r>-36.8314</ln_r>\n"
        "<V>-1.22228e+06</V>\n"
        "</i>\n"
        "<i><r>1.0202e-16</r>\n"
        "<ln_r>-36.8214</ln_r>\n"
        "<V>-1.21011e+06</V>\n"
        "</i>\n"
        "</data>\n"
        "</tmsp_potential_file>\n";

    // 書き手2: メタデータ無し
    const std::string no_meta =
        "<tmsp_potential_file><data><i><r>1e-16</r>\n"
        "<ln_r>-36.8414</ln_r>\n"
        "<V>-1.23457e+06</V>\n"
        "</i>\n"
        "<i><r>1.01005e-16</r>\n"
        "<ln_r>-36.8314</ln_r>\n"
        "<V>-1.22228e+06</V>\n"
        "</i>\n"
        "</data>\n"
        "</tmsp_potential_file>\n";

    {
        ThAPotential ap;
        ap.LoadFromString(with_meta);
        const bool ok = (ap.Size() == 3)
                     && (ap.material_     == "Cu")
                     && (ap.atom_element_ == "Cu")
                     && (ap.comment_      == "one dimensional potential")
                     && same_bits(ap.r_meter_ [0], 1e-16L)
                     // [ORIG] && same_bits(ap.r_m_ [0], 1e-16L)
                     && same_bits(ap.ln_r_meter_[1], -36.8314L)
                     // [ORIG] && same_bits(ap.ln_r_[1], -36.8314L)
                     && same_bits(ap.V_eV_[2], -1.21011e+06L)
                     && same_bits(ap.GetEdgeR_meter(), 1.0202e-16L);
                     // [ORIG] && same_bits(ap.GetEdgeR_m(), 1.0202e-16L);
        std::printf("      V2 with meta: n=%d material=[%s] atom=[%s]\n",
                    (int)ap.Size(), ap.material_.c_str(), ap.atom_element_.c_str());
        check(ok, "V2a reads the TMSP62 layout with metadata");
    }
    {
        ThAPotential ap;
        ap.LoadFromString(no_meta);
        const bool ok = (ap.Size() == 2)
                     && ap.material_.empty()
                     && ap.atom_element_.empty()
                     && ap.comment_.empty()
                     && same_bits(ap.r_meter_[1], 1.01005e-16L)
                     // [ORIG] && same_bits(ap.r_m_[1], 1.01005e-16L)
                     && same_bits(ap.V_eV_[0], -1.23457e+06L);
        std::printf("      V2 no meta: n=%d\n", (int)ap.Size());
        check(ok, "V2b reads the TMSP62 layout without metadata");
    }
    // 実体参照が復元されること。tm_lib の BoxString が扱う。
    {
        const std::string amp =
            "<tmsp_potential_file><material>a &amp; b</material>\n"
            "<atom>X</atom>\n"
            "<comment>&lt;tag&gt;</comment>\n"
            "<data><i><r>1</r>\n<ln_r>0</ln_r>\n<V>-1</V>\n</i>\n"
            "</data>\n</tmsp_potential_file>\n";
        ThAPotential ap;
        ap.LoadFromString(amp);
        const bool ok = (ap.material_ == "a & b") && (ap.comment_ == "<tag>");
        std::printf("      V2 entity: material=[%s] comment=[%s]\n",
                    ap.material_.c_str(), ap.comment_.c_str());
        check(ok, "V2c restores the XML entity references");
    }
}

// =====================================================================
// V3: 例外契約
// =====================================================================
enum ExpectKind { kInvalid, kRuntime };

/*!
 * \brief body が期待した std の例外を送出するか。
 *
 * catch(const std::exception&) で受かることも同時に確かめる。tm_lib の TmError は
 * std::exception を継承していないので、これが受かれば TmError は外へ出ていない。
 */
static bool throws_expected(void (*body)(), ExpectKind kind)
{
    try{
        body();
    }
    catch(const std::invalid_argument &){ return kind == kInvalid; }
    catch(const std::runtime_error &)   { return kind == kRuntime; }
    catch(const std::exception &)       { return false; }
    catch(...)                          { return false; } // TmError はここへ来る
    return false;
}

/*!
 * \brief 送出された invalid_argument のメッセージに needle が含まれるか。
 *
 * 型だけを見ると、どの検査が発火したかを区別できない。たとえば <V> が欠けた入力は、
 * 欠落の検査を外しても空文字列の解析失敗として同じ型を送出する。どちらの経路を
 * 通ったかをメッセージで固定する。
 */
static bool throws_with(void (*body)(), const char *needle)
{
    try{
        body();
    }
    catch(const std::invalid_argument &e){
        return std::string(e.what()).find(needle) != std::string::npos;
    }
    catch(...){ return false; }
    return false;
}

static void load_str(const char *xml)
{
    ThAPotential ap;
    ap.LoadFromString(xml);
}

static void body_no_root()   { load_str("<other_root><data><i><r>1</r>\n<ln_r>0</ln_r>\n"
                                        "<V>-1</V>\n</i>\n</data>\n</other_root>\n"); }
static void body_no_data()   { load_str("<tmsp_potential_file><material>Cu</material>\n"
                                        "</tmsp_potential_file>\n"); }
static void body_no_v()      { load_str("<tmsp_potential_file><data><i><r>1</r>\n"
                                        "<ln_r>0</ln_r>\n</i>\n</data>\n"
                                        "</tmsp_potential_file>\n"); }
static void body_no_lnr()    { load_str("<tmsp_potential_file><data><i><r>1</r>\n"
                                        "<V>-1</V>\n</i>\n</data>\n"
                                        "</tmsp_potential_file>\n"); }
static void body_bad_num()   { load_str("<tmsp_potential_file><data><i><r>abc</r>\n"
                                        "<ln_r>0</ln_r>\n<V>-1</V>\n</i>\n</data>\n"
                                        "</tmsp_potential_file>\n"); }
static void body_trailing()  { load_str("<tmsp_potential_file><data><i><r>1.0x</r>\n"
                                        "<ln_r>0</ln_r>\n<V>-1</V>\n</i>\n</data>\n"
                                        "</tmsp_potential_file>\n"); }
static void body_non_finite(){ load_str("<tmsp_potential_file><data><i><r>inf</r>\n"
                                        "<ln_r>0</ln_r>\n<V>-1</V>\n</i>\n</data>\n"
                                        "</tmsp_potential_file>\n"); }
static void body_empty_data(){ load_str("<tmsp_potential_file><data></data>\n"
                                        "</tmsp_potential_file>\n"); }
static void body_no_file()   { ThAPotential ap;
                               ap.LoadFromFile("no_such_directory_xyz/no_such_file.xml"); }
static void body_save_empty(){ ThAPotential ap; ap.SaveToFile(tmp_path("empty")); }
static void body_size_gap()  { ThAPotential ap = make_table(5);
                               ap.V_eV_.pop_back();
                               ap.ToXmlString(); }
static void body_find_miss() { ThMapAPotential m; m.Find("no_such_atom"); }
static void body_edge_empty(){ ThAPotential ap; ap.GetEdgeR_meter(); }
// [ORIG] static void body_edge_empty(){ ThAPotential ap; ap.GetEdgeR_m(); }
static void body_edge_lnr_empty(){ ThAPotential ap; ap.GetEdgeLnR_meter(); }
// [ORIG] static void body_edge_lnr_empty(){ ThAPotential ap; ap.GetEdgeLnR_m(); }
static void body_units_empty(){ ThAPotential ap;
                                std::vector<LD> a, b;
                                ap.ToAtomicUnits(a, b); }
/*!
 * \brief 書き出し側の有限性の検査。
 *
 * 解析側の有限性の検査は、このツールチェーンでは到達しない。libstdc++ の num_get は
 * long double に対して inf も nan も受理せず、1e5000 のような溢れる指数も failbit を
 * 立てるので、解析に成功して非有限になる入力が作れないためである。書き出し側は
 * 呼び出し側が直接値を入れられるので到達する。
 */
static void body_write_nonfinite(){ ThAPotential ap = make_table(5);
                                    ap.V_eV_[2] = std::numeric_limits<LD>::infinity();
                                    ap.ToXmlString(); }

static void testV3()
{
    const bool ok = throws_expected(body_no_root,     kInvalid)
                 && throws_expected(body_no_data,     kInvalid)
                 && throws_expected(body_no_v,        kInvalid)
                 && throws_expected(body_no_lnr,      kInvalid)
                 && throws_expected(body_bad_num,     kInvalid)
                 && throws_expected(body_trailing,    kInvalid)
                 && throws_expected(body_non_finite,  kInvalid)
                 && throws_expected(body_empty_data,  kInvalid)
                 && throws_expected(body_no_file,     kRuntime)
                 && throws_expected(body_save_empty,  kInvalid)
                 && throws_expected(body_size_gap,    kInvalid)
                 && throws_expected(body_find_miss,   kInvalid)
                 && throws_expected(body_edge_empty,  kInvalid)
                 && throws_expected(body_edge_lnr_empty, kInvalid)
                 && throws_expected(body_units_empty, kInvalid)
                 && throws_expected(body_write_nonfinite, kInvalid);
    check(ok, "V3a exception contract (16 violations)");
    // [ORIG] check(ok, "V3a exception contract (15 violations)");

    // どの検査が発火したかをメッセージで固定する。型だけでは区別できない。
    check(throws_with(body_no_v,     "lacks r, ln_r or V")
       && throws_with(body_no_lnr,   "lacks r, ln_r or V")
       && throws_with(body_bad_num,  "cannot parse")
       && throws_with(body_trailing, "trailing characters")
       && throws_with(body_no_root,  "root element")
       && throws_with(body_no_data,  "<data> not found")
       && throws_with(body_empty_data, "no <i> element")
       && throws_with(body_write_nonfinite, "non-finite")
       && throws_with(body_edge_empty,     "GetEdgeR_meter")
       // [ORIG] && throws_with(body_edge_empty,     "GetEdgeR_m")
       && throws_with(body_edge_lnr_empty, "GetEdgeLnR_meter"),
       // [ORIG] && throws_with(body_edge_lnr_empty, "GetEdgeLnR_m"),
          "V3c the message identifies which check fired");

    // 送出後にインスタンスが変わっていないこと。
    {
        ThAPotential ap = make_table(7);
        const std::size_t n0 = ap.Size();
        const LD r0 = ap.r_meter_[0];
        // [ORIG] const LD r0 = ap.r_m_[0];
        bool threw = false;
        try{ ap.LoadFromString("<tmsp_potential_file><data></data>\n"
                               "</tmsp_potential_file>\n"); }
        catch(const std::invalid_argument &){ threw = true; }
        catch(...){ }
        check(threw && ap.Size() == n0 && same_bits(ap.r_meter_[0], r0),
        // [ORIG] check(threw && ap.Size() == n0 && same_bits(ap.r_m_[0], r0),
              "V3b a failed load leaves the instance unchanged");
    }

    /*
     * 書き出しは、tm_lib のオブジェクトを作る前に契約違反を送出する。
     *
     * TmBarnFile のデストラクタは書き込みモードで SaveXml() を呼び、SaveXml は
     * BarnXmlRack->Child.front() を空検査なしで参照する。書き込みモードの
     * TmBarnFile が生きている間にルートラックを作る前の例外が飛ぶと、空の list に
     * front() が掛かる。検査の順序が安全性そのものなので、ファイルが作られない
     * ことをもって順序を固定する。
     */
    {
        const char *names[2] = { "never_created_a", "never_created_b" };
        bool ok = true;
        for(int q = 0; q < 2; ++q){
            const std::string path = tmp_path(names[q]);
            std::remove(path.c_str());
            bool threw = false;
            try{
                ThAPotential ap;
                if(q == 1){
                    ap = make_table(5);
                    ap.V_eV_[2] = std::numeric_limits<LD>::infinity();
                }
                ap.SaveToFile(path);   // q=0 は空の数表、q=1 は非有限値
            }
            catch(const std::invalid_argument &){ threw = true; }
            catch(...){ }
            std::FILE *fp = std::fopen(path.c_str(), "r");
            const bool absent = (fp == nullptr);
            if(fp) std::fclose(fp);
            if(!threw || !absent){
                std::printf("      V3 %s: threw=%d absent=%d\n", names[q], (int)threw, (int)absent);
                ok = false;
            }
        }
        check(ok, "V3d SaveToFile rejects an invalid table before creating the file");
    }

    /*
     * 書き込みモードの TmBarnFile が生きている状態で BarnBox を直接呼ぶ。
     *
     * BarnBox は公開関数であり、TMSP62 の TmAPotential::BarnBox と同じ形をしている。
     * 呼び出し側が自分で TmBarnFile を開いて渡す使い方ができる。このとき契約違反で
     * 送出すると、巻き戻しで ~TmBarnFile が走り SaveXml() が BarnXmlRack->Child
     * .front() を空検査なしで参照する。ルートラックを作る前に送出していると空の
     * list に front() が掛かる。
     *
     * BarnBox は OpenRack(root_tag) を通してから契約検査を行うので、送出しても
     * デストラクタは切り詰めた XML を書いて正常に終わる。残るファイルの内容が
     * <tmsp_potential_file></tmsp_potential_file> であることが、ルートラックが送出
     * 前に作られていた証拠になる。検査の順序が安全性そのものなので字面で固定する。
     */
    {
        const char *names[2] = { "barnbox_empty", "barnbox_gap" };
        const std::string stub = "<tmsp_potential_file></tmsp_potential_file>\n";
        bool ok = true;
        for(int q = 0; q < 2; ++q){
            const std::string path = tmp_path(names[q]);
            std::remove(path.c_str());
            bool threw = false;
            {
                TmBarnFile bf(path, "w");
                ThAPotential ap;
                if(q == 1){
                    ap = make_table(5);
                    ap.V_eV_.pop_back();   // 長さ不一致
                }
                try{ ap.BarnBox(bf, ThAPotential::kRootTag); }
                catch(const std::invalid_argument &){ threw = true; }
                catch(...){ }
            }   // ここで ~TmBarnFile が走る。旧実装はここへ到達せず SIGSEGV
            std::string got;
            if(std::FILE *fp = std::fopen(path.c_str(), "r")){
                char buf[256];
                std::size_t n = std::fread(buf, 1, sizeof(buf) - 1, fp);
                buf[n] = '\0';
                got = buf;
                std::fclose(fp);
            }
            if(!threw || got != stub){
                std::printf("      V3 %s: threw=%d file=[%s]\n",
                            names[q], (int)threw, got.c_str());
                ok = false;
            }
        }
        check(ok, "V3e a direct BarnBox on a write-mode TmBarnFile survives a violation");
    }

    // 正常な数表なら直接 BarnBox で書いても TMSP62 形式のファイルになる。
    {
        const std::string path = tmp_path("barnbox_ok");
        ThAPotential src = make_table(9);
        {
            TmBarnFile bf(path, "w");
            src.BarnBox(bf, ThAPotential::kRootTag);
        }
        ThAPotential dst;
        dst.LoadFromFile(path);
        bool ok = (dst.Size() == src.Size());
        for(std::size_t i = 0; ok && i < src.Size(); ++i){
            ok = same_bits(dst.r_meter_[i],  src.r_meter_[i])
            // [ORIG] ok = same_bits(dst.r_m_[i],  src.r_m_[i])
              && same_bits(dst.ln_r_meter_[i], src.ln_r_meter_[i])
              // [ORIG] && same_bits(dst.ln_r_[i], src.ln_r_[i])
              && same_bits(dst.V_eV_[i], src.V_eV_[i]);
        }
        check(ok && dst.material_ == src.material_,
              "V3f a direct BarnBox writes a file that reads back bit exact");
    }
}

// =====================================================================
// V4: 書き出しの字面
// =====================================================================
/*!
 * \brief TmBarnFile::SaveXmlSub の規則を文字列比較で固定する。
 *
 * XML 宣言が無い、字下げが無い、改行は閉じタグの直後にだけ入る、空要素は開閉の対。
 */
static void testV4()
{
    ThAPotential ap;
    ap.material_     = "Cu";
    ap.atom_element_ = "Cu";
    ap.comment_      = "";              // 空要素になる
    ap.r_meter_  .push_back(1.0L);
    // [ORIG] ap.r_m_  .push_back(1.0L);
    ap.ln_r_meter_ .push_back(0.0L);
    // [ORIG] ap.ln_r_ .push_back(0.0L);
    ap.V_eV_ .push_back(-2.0L);
    ap.r_meter_  .push_back(2.0L);
    // [ORIG] ap.r_m_  .push_back(2.0L);
    ap.ln_r_meter_ .push_back(0.5L);
    // [ORIG] ap.ln_r_ .push_back(0.5L);
    ap.V_eV_ .push_back(-1.0L);
    const std::string xml = ap.ToXmlString();
    std::printf("      V4 xml =\n%s", xml.c_str());

    const std::string want =
        "<tmsp_potential_file><material>Cu</material>\n"
        "<atom>Cu</atom>\n"
        "<comment></comment>\n"
        "<data><i><r>1</r>\n"
        "<ln_r>0</ln_r>\n"
        "<V>-2</V>\n"
        "</i>\n"
        "<i><r>2</r>\n"
        "<ln_r>0.5</ln_r>\n"
        "<V>-1</V>\n"
        "</i>\n"
        "</data>\n"
        "</tmsp_potential_file>\n";
    check(xml == want, "V4a the emitted layout matches SaveXmlSub");
    check(xml.find("<?xml") == std::string::npos, "V4b no XML declaration");
    check(xml.find("<comment/>") == std::string::npos, "V4c empty element is an open-close pair");

    // 実体参照が生成されること。
    {
        ThAPotential a2 = ap;
        a2.material_ = "a & b";
        const std::string x2 = a2.ToXmlString();
        check(x2.find("<material>a &amp; b</material>") != std::string::npos,
              "V4d entity references are generated");
    }
    // 21桁で書かれること。6桁なら往復が壊れる値を使う。
    {
        ThAPotential a3;
        a3.r_meter_ .push_back(1.2345678901234567890L);
        // [ORIG] a3.r_m_ .push_back(1.2345678901234567890L);
        a3.ln_r_meter_.push_back(0.0L);
        // [ORIG] a3.ln_r_.push_back(0.0L);
        a3.V_eV_.push_back(-1.0L);
        const std::string x3 = a3.ToXmlString();
        ThAPotential a4;
        a4.LoadFromString(x3);
        check(same_bits(a4.r_meter_[0], a3.r_meter_[0]),
        // [ORIG] check(same_bits(a4.r_m_[0], a3.r_m_[0]),
              "V4e 21 significant digits keep the value exactly");
    }
}

// =====================================================================
// V5: 単位換算
// =====================================================================
static void testV5()
{
    ThAPotential ap;
    const LD bohr_m    = cnst::bohr_to_angst * 1.0e-10L;
    const LD ln_bohr_m = std::log(bohr_m);
    ap.r_meter_ .push_back(bohr_m);              // ちょうど 1 Bohr
    ap.ln_r_meter_.push_back(ln_bohr_m);
    ap.V_eV_.push_back(-cnst::hartree_to_ev);    // ちょうど -1 Hartree
    ap.r_meter_ .push_back(2.0L * bohr_m);
    ap.ln_r_meter_.push_back(ln_bohr_m + std::log(2.0L));
    ap.V_eV_.push_back(-0.5L * cnst::hartree_to_ev);

    std::vector<LD> lx, vh;
    ap.ToAtomicUnits(lx, vh);
    std::printf("      V5 ln_r_bohr = %.17Lg, %.17Lg   V_hartree = %.17Lg, %.17Lg\n",
                lx[0], lx[1], vh[0], vh[1]);
    /*
     * ln(1 Bohr / Bohr) = 0 は定数差が同じ値どうしで打ち消すので全ビットで出る。
     * V も割り算1回なので全ビットで出る。
     *
     * ln(2 Bohr / Bohr) = ln 2 は全ビットにならない。ln_r_meter_[1] は
     * ln(a0) + ln 2 を丸めた値であり、そこから ln(a0) を引いても元の ln 2 には
     * 戻らないためである。|ln(a0)| = 23.66 なので誤差は ulp 相当の 2.6e-18 に
     * とどまる。ここは絶対値で見る。
     */
    const LD dev_ln2 = std::fabs(lx[1] - std::log(2.0L));
    std::printf("      V5 |ln_r_bohr[1] - ln 2| = %.6Lg\n", dev_ln2);
    const bool known = same_bits(lx[0], 0.0L) && (dev_ln2 <= 1.0e-17L)
                    && same_bits(vh[0], -1.0L) && same_bits(vh[1], -0.5L);
    check(known, "V5a conversion matches the known values exactly");

    /*
     * 往復。ln(r/m) -> ln(r/Bohr) -> ln(r/m)。
     *
     * 定数差だけなので往復は絶対誤差で見る。ln r は 1 の桁の数なので、相対で見ると
     * 0 に近い点で発散し、換算の質ではなく格子の置き方を測ってしまう。
     */
    {
        ThAPotential src = make_table(101);
        std::vector<LD> lx2, vh2;
        src.ToAtomicUnits(lx2, vh2);
        LD worst = 0.0L;
        for(std::size_t i = 0; i < src.Size(); ++i){
            const LD back = lx2[i] + ln_bohr_m;
            const LD dev  = std::fabs(back - src.ln_r_meter_[i]);
            if(!(dev <= worst)) worst = dev;
        }
        std::printf("      V5 max |ln r -> bohr -> ln r| absolute = %.6Lg\n", worst);
        check(worst <= 1.0e-17L, "V5b the unit round trip is within 1e-17 absolute");
    }

    // 格子の刻みは基準の取り方に依存しない。定数差なので h_i がそのまま残る。
    {
        ThAPotential src = make_table(1409);
        std::vector<LD> lx3, vh3;
        src.ToAtomicUnits(lx3, vh3);
        LD worst = 0.0L;
        for(std::size_t i = 1; i < src.Size(); ++i){
            const LD h_m = src.ln_r_meter_[i] - src.ln_r_meter_[i-1];
            const LD h_b = lx3[i] - lx3[i-1];
            const LD dev = std::fabs(h_b - h_m);
            if(!(dev <= worst)) worst = dev;
        }
        std::printf("      V5 max |h_bohr - h_meter| = %.6Lg\n", worst);
        check(worst <= 1.0e-17L, "V5c the ln r step survives the unit shift");
    }

    /*
     * 換算が ln_r_meter_ を使い、r_meter_ を経由しないこと。
     *
     * 6桁で書かれたファイルでは r と ln_r が独立に丸められ、exp(ln_r) と r が相対
     * 4.3e-5 食い違う (V6e)。ln r を正とする方針なので、換算は ln_r 側だけを使う。
     * 同じ食い違いを持つ数表を作り、出力が ln_r_meter_ - ln(a0) に全ビットで一致
     * すること、および log(r_meter_) 経由の値とは食い違うことを見る。
     */
    {
        ThAPotential ap6 = make_table(401);
        for(std::size_t i = 0; i < ap6.Size(); ++i){
            ap6.ln_r_meter_[i] = round_sig(ap6.ln_r_meter_[i], 6);
            ap6.r_meter_ [i]   = round_sig(ap6.r_meter_ [i],   6);
        }
        std::vector<LD> lx4, vh4;
        ap6.ToAtomicUnits(lx4, vh4);
        bool from_lnr = true;
        LD gap = 0.0L;
        for(std::size_t i = 0; i < ap6.Size(); ++i){
            if(!same_bits(lx4[i], ap6.ln_r_meter_[i] - ln_bohr_m)) from_lnr = false;
            const LD via_r = std::log(ap6.r_meter_[i]) - ln_bohr_m;
            const LD d = std::fabs(lx4[i] - via_r);
            if(!(d <= gap)) gap = d;
        }
        std::printf("      V5 max |ln_r path - log(r) path| = %.6Lg\n", gap);
        check(from_lnr && gap >= 1.0e-6L,
              "V5d the conversion goes through ln_r_meter_, not through r_meter_");
    }
    // [ORIG] static void testV5()
    // [ORIG] {
    // [ORIG] ThAPotential ap;
    // [ORIG] const LD bohr_m = kBohrToAngst * 1.0e-10L;
    // [ORIG] ap.r_meter_ .push_back(bohr_m);          // ちょうど 1 Bohr
    // [ORIG] // [ORIG] ap.r_m_ .push_back(bohr_m);          // ちょうど 1 Bohr
    // [ORIG] ap.ln_r_meter_.push_back(std::log(bohr_m));
    // [ORIG] // [ORIG] ap.ln_r_.push_back(std::log(bohr_m));
    // [ORIG] ap.V_eV_.push_back(-kHartreeToEV);   // ちょうど -1 Hartree
    // [ORIG] ap.r_meter_ .push_back(2.0L * bohr_m);
    // [ORIG] // [ORIG] ap.r_m_ .push_back(2.0L * bohr_m);
    // [ORIG] ap.ln_r_meter_.push_back(std::log(2.0L * bohr_m));
    // [ORIG] // [ORIG] ap.ln_r_.push_back(std::log(2.0L * bohr_m));
    // [ORIG] ap.V_eV_.push_back(-0.5L * kHartreeToEV);
    // [ORIG]
    // [ORIG] std::vector<LD> rb, vh;
    // [ORIG] ap.ToAtomicUnits(rb, vh);
    // [ORIG] std::printf("      V5 r_bohr = %.17Lg, %.17Lg   V_hartree = %.17Lg, %.17Lg\n",
    // [ORIG] rb[0], rb[1], vh[0], vh[1]);
    // [ORIG] const bool known = same_bits(rb[0], 1.0L) && same_bits(rb[1], 2.0L)
    // [ORIG] && same_bits(vh[0], -1.0L) && same_bits(vh[1], -0.5L);
    // [ORIG] check(known, "V5a conversion matches the known values exactly");
    // [ORIG]
    // [ORIG] // 往復。r_m -> r_bohr -> r_m。
    // [ORIG] {
    // [ORIG] ThAPotential src = make_table(101);
    // [ORIG] std::vector<LD> rb2, vh2;
    // [ORIG] src.ToAtomicUnits(rb2, vh2);
    // [ORIG] LD worst = 0.0L;
    // [ORIG] for(std::size_t i = 0; i < src.Size(); ++i){
    // [ORIG] const LD back = rb2[i] * bohr_m;
    // [ORIG] const LD rel  = std::fabs(back - src.r_meter_[i]) / std::fabs(src.r_meter_[i]);
    // [ORIG] // [ORIG] const LD rel  = std::fabs(back - src.r_m_[i]) / std::fabs(src.r_m_[i]);
    // [ORIG] if(!(rel <= worst)) worst = rel;
    // [ORIG] }
    // [ORIG] std::printf("      V5 max |r -> bohr -> r| relative = %.6Lg\n", worst);
    // [ORIG] check(worst <= 1.0e-19L, "V5b the unit round trip is within 1e-19 relative");
    // [ORIG] }
    // [ORIG] }
}

// =====================================================================
// V6: 格子の診断
// =====================================================================
/*!
 * \brief 6桁の書式が ThCubicSpline の等間隔判定に効くかを測る。
 *
 * 判定式は (n-1) max|h_i - hbar| <= hbar/2 である。量子 10^-4 が刻み 0.01 の1%に
 * あたるので壊れそうに見えるが、TMSP62 の既定では壊れない。丸めが全要素を同じ
 * 10^-4 格子へ吸着させ、丸め誤差が全要素で同一になって差分に現れないためである。
 * 成り立つ条件は、|ln r| が同じ桁数帯に収まること (6桁が小数第4位に固定される) と、
 * 刻みが量子の整数倍であることの2つである。両方を個別に破って落ちることを見る。
 */
//! 格子の ln_r と r_m を d 桁へ丸める。TMSP62 の書式を模す。
static void round_table(ThAPotential &ap, int d)
{
    for(std::size_t i = 0; i < ap.Size(); ++i){
        ap.ln_r_meter_[i] = round_sig(ap.ln_r_meter_[i], d);
        // [ORIG] ap.ln_r_[i] = round_sig(ap.ln_r_[i], d);
        ap.r_meter_ [i] = round_sig(ap.r_meter_ [i], d);
        // [ORIG] ap.r_m_ [i] = round_sig(ap.r_m_ [i], d);
    }
}

static void report_grid(const char *name, const ThAPotential &ap)
{
    std::printf("      V6 %-28s n=%4d hbar=%.10Lg maxdev=%.6Lg uniform=%d "
                "expmismatch=%.6Lg\n",
                name, (int)ap.Size(), ap.MeanLnRStep(), ap.MaxLnRDeviation(),
                (int)ap.IsUniformLnRGrid(), ap.MaxExpLnRMismatch());
}

static void testV6()
{
    // 丸めない格子は等間隔と判定される。
    {
        ThAPotential ap = make_table(1409);
        report_grid("exact", ap);
        check(ap.IsUniformLnRGrid(), "V6a an exact ln r grid is judged uniform");
    }
    /*
     * TMSP62 の既定を6桁へ丸めても等間隔と判定される。n を振っても変わらない。
     * 事前の見立て (6桁では n-1 <= 50 でなければ通らない) は誤りであった。
     */
    {
        const std::size_t nn[6] = { 5, 17, 51, 101, 401, 1409 };
        bool all_uniform = true;
        LD worst_dev = 0.0L;
        for(int q = 0; q < 6; ++q){
            ThAPotential ap = make_table(nn[q]);
            round_table(ap, 6);
            report_grid("6 digits, TMSP62 default", ap);
            if(!ap.IsUniformLnRGrid()) all_uniform = false;
            if(!(ap.MaxLnRDeviation() <= worst_dev)) worst_dev = ap.MaxLnRDeviation();
        }
        std::printf("      V6 worst max|h_i - hbar| over the six sizes = %.6Lg\n", worst_dev);
        check(all_uniform && worst_dev <= 1.0e-17L,
              "V6b a 6-digit TMSP62 grid stays uniform because the rounding snaps it");
    }
    // 条件1を破る。刻みが量子 10^-4 の整数倍でない。
    {
        ThAPotential ap = make_table(1409, 29.0L, -36.841361487904734L, 0.0100007L);
        round_table(ap, 6);
        report_grid("6 digits, step 0.0100007", ap);
        check(!ap.IsUniformLnRGrid() && ap.MaxLnRDeviation() >= 1.0e-5L,
              "V6c a step that is not a multiple of the quantum breaks uniformity");
    }
    // 条件2を破る。|ln r| = 10 をまたぎ、6桁が小数第4位から第5位へ変わる。
    {
        ThAPotential ap = make_table(1001, 29.0L, -10.043216789L, 0.01L);
        round_table(ap, 6);
        report_grid("6 digits, crosses |ln r|=10", ap);
        check(!ap.IsUniformLnRGrid() && ap.MaxLnRDeviation() >= 1.0e-6L,
              "V6d crossing a %g digit boundary breaks uniformity");
    }
    // exp(ln_r) と r のずれは6桁の書式どおりに残る。等間隔性とは別の話である。
    {
        ThAPotential ap = make_table(401);
        round_table(ap, 6);
        const LD mm = ap.MaxExpLnRMismatch();
        std::printf("      V6 max |exp(ln_r) - r| / r for 6 digits = %.6Lg\n", mm);
        check(mm >= 1.0e-6L && mm <= 1.0e-2L,
              "V6e exp(ln_r) and r disagree at the level the 6-digit format implies");
    }
    // 退化した入力。
    {
        ThAPotential ap;
        check(ap.MeanLnRStep() == 0.0L && ap.MaxLnRDeviation() == 0.0L
              && !ap.IsUniformLnRGrid() && ap.MaxExpLnRMismatch() == 0.0L,
              "V6f the diagnostics are defined on an empty table");
    }
}

// =====================================================================
// V7: ThMapAPotential
// =====================================================================
static void testV7()
{
    ThMapAPotential m;
    ThAPotential cu = make_table(11);
    cu.atom_name_ = "Cu1";
    ThAPotential o  = make_table(13);
    o.atom_name_    = "O1";
    o.atom_element_ = "O";
    m.Add(cu);
    m.Add(o);
    bool ok = (m.size() == 2)
           && (m.Find("Cu1").Size() == 11)
           && (m.Find("O1").Size() == 13)
           && (m.Find("O1").atom_element_ == "O");
    check(ok, "V7a Add and Find work by atom name");

    // ファイル経由の登録。
    {
        const std::string path = tmp_path("map");
        cu.SaveToFile(path);
        ThMapAPotential m2;
        m2.LoadFile("Cu1", path);
        const bool ok2 = (m2.size() == 1)
                      && (m2.Find("Cu1").Size() == 11)
                      && (m2.Find("Cu1").atom_name_ == "Cu1")
                      && (m2.Find("Cu1").source_file_name_ == path);
        check(ok2, "V7b LoadFile registers the table under the given name");
    }

    m.Clear();
    check(m.empty(), "V7c Clear empties the map");

    /*
     * Add は既存のキーを上書きしない。std::map::insert の意味論である。
     * operator[] による代入に替えると後から入れた方が残るので、点数と comment_ の
     * 両方が異なる2件を同じ atom_name_ で入れて、先に入れた方が残ることを見る。
     */
    {
        ThAPotential a = make_table(5);
        a.atom_name_ = "Cu1";
        a.comment_   = "first";
        ThAPotential b = make_table(9);
        b.atom_name_ = "Cu1";
        b.comment_   = "second";
        ThMapAPotential m3;
        m3.Add(a);
        m3.Add(b);
        std::printf("      V7 after two Add: size=%d n=%d comment=[%s]\n",
                    (int)m3.size(), (int)m3.Find("Cu1").Size(),
                    m3.Find("Cu1").comment_.c_str());
        check(m3.size() == 1
           && m3.Find("Cu1").Size() == 5
           && m3.Find("Cu1").comment_ == "first",
              "V7d Add keeps the entry that was registered first");
    }
}

// =====================================================================
// V8: アクセサの契約
// =====================================================================
/*!
 * \brief 端点を返すアクセサと IsReady を固定する。
 *
 * GetEdgeLnR_meter はマフィンティン境界の ln r を返し、S3 の接続点として消費される。
 * [ORIG] GetEdgeLnR_m はマフィンティン境界の ln r を返し、S3 の接続点として消費される。
 * 両端の取り違えは数値を静かにずらすので、末尾と一致することと先頭と一致しないことを
 * 同時に見る。ln r は単調増加なのでこの2条件で back() と front() を区別できる。
 * 空の数表に対する送出は V3a と V3c にある。
 */
static void testV8()
{
    ThAPotential ap = make_table(11);
    const std::size_t n = ap.Size();
    std::printf("      V8 n=%d ln_r front=%.17Lg back=%.17Lg edge=%.17Lg\n",
                (int)n, ap.ln_r_meter_[0], ap.ln_r_meter_[n-1], ap.GetEdgeLnR_meter());
                // [ORIG] (int)n, ap.ln_r_[0], ap.ln_r_[n-1], ap.GetEdgeLnR_m());
    check(same_bits(ap.GetEdgeLnR_meter(), ap.ln_r_meter_[n-1])
    // [ORIG] check(same_bits(ap.GetEdgeLnR_m(), ap.ln_r_[n-1])
       && !same_bits(ap.GetEdgeLnR_meter(), ap.ln_r_meter_[0])
       // [ORIG] && !same_bits(ap.GetEdgeLnR_m(), ap.ln_r_[0])
       && same_bits(ap.GetEdgeR_meter(),  ap.r_meter_[n-1])
       // [ORIG] && same_bits(ap.GetEdgeR_m(),  ap.r_m_[n-1])
       && !same_bits(ap.GetEdgeR_meter(),  ap.r_meter_[0]),
       // [ORIG] && !same_bits(ap.GetEdgeR_m(),  ap.r_m_[0]),
          "V8a GetEdgeR_meter and GetEdgeLnR_meter return the last point");
          // [ORIG] "V8a GetEdgeR_m and GetEdgeLnR_m return the last point");

    ThAPotential empty;
    check(!empty.IsReady() && empty.Size() == 0
       && ap.IsReady() && ap.Size() == 11,
          "V8b IsReady tells whether the table is loaded");

    // 読み込んだ直後も同じであること。
    {
        const std::string path = tmp_path("edge");
        ap.SaveToFile(path);
        ThAPotential dst;
        check(!dst.IsReady(), "V8c a fresh instance is not ready");
        dst.LoadFromFile(path);
        check(dst.IsReady()
           && same_bits(dst.GetEdgeLnR_meter(), ap.GetEdgeLnR_meter())
           // [ORIG] && same_bits(dst.GetEdgeLnR_m(), ap.GetEdgeLnR_m())
           && same_bits(dst.GetEdgeR_meter(),   ap.GetEdgeR_meter()),
           // [ORIG] && same_bits(dst.GetEdgeR_m(),   ap.GetEdgeR_m()),
              "V8d the edge survives a round trip");
    }
}

// =====================================================================
// V9: ThAtomicPotential への橋渡し
// =====================================================================
/*!
 * \brief ToAtomicUnits が返す ln r 格子が計算層でそのまま使えることを見る。
 *
 * 入出力層 (meter / eV) から計算層 (Bohr / Hartree) へ渡す唯一の経路である。
 * 定数差だけで作っているので、ThCubicSpline の等間隔判定が meter 基準のときと
 * 同じ結果になることを確かめる。判定が落ちると S2b で入れた O(1) 区間索引が効かない。
 */
static void testV9()
{
    ThAPotential ap = make_table(1409);

    std::vector<LD> lx, vh;
    ap.ToAtomicUnits(lx, vh);

    // 入出力層側の判定 (meter 基準) と、換算後の格子を張ったスプラインの判定を比べる。
    ThCubicSpline sp;
    sp.BuildNotAKnot(lx, vh);
    std::printf("      V9 uniform: meter=%d bohr=%d   step=%.10Lg\n",
                (int)ap.IsUniformLnRGrid(), (int)sp.IsUniformGrid(), sp.UniformStep());
    check(ap.IsUniformLnRGrid() && sp.IsUniformGrid(),
          "V9a the converted ln r grid is still judged uniform");

    // 計算層が受理し、マフィンティン境界まで評価できること。
    {
        ThAtomicPotential pot;
        const LD ln_a_bohr = lx.back();
        pot.InitParamsFromGrid(lx, vh, ln_a_bohr, 29);
        const bool ok = (pot.ln_r_bohr_.size() == lx.size())
// [ORIG] pot.InitFromLnRGrid(lx, vh, ln_a_bohr, 29);
                     && same_bits(pot.ln_a_bohr_, ln_a_bohr)
                     && same_bits(pot.a_bohr_, std::exp(ln_a_bohr))
                     && std::isfinite(pot.GetPotential_hartree(std::exp(lx[0])))
                     && std::isfinite(pot.GetPotential_hartree(std::exp(lx[lx.size()/2])));
        std::printf("      V9 V(mid) = %.10Lg Hartree   a = %.10Lg Bohr\n",
                    pot.GetPotential_hartree(std::exp(lx[lx.size()/2])), pot.a_bohr_);
        // [ORIG]        const bool ok = (pot.mode_ == ThAtomicPotential::kSplineLnRV)
        // [ORIG]                     && (pot.ln_r_bohr_.size() == lx.size())
        // [ORIG]                     && same_bits(pot.ln_a_bohr_, ln_a_bohr)
        // [ORIG]                     && std::isfinite(pot.GetVFromLnR_hartree(lx[0]))
        // [ORIG]                     && std::isfinite(pot.GetVFromLnR_hartree(lx[lx.size()/2]));
        // [ORIG]                    pot.GetVFromLnR_hartree(lx[lx.size()/2]), pot.a_bohr_);
        check(ok, "V9b InitParamsFromGrid accepts the converted table");
// [ORIG] check(ok, "V9b InitFromLnRGrid accepts the converted table");
    }

    // 節点では P/r が数表の V に戻る。両層が同じ数を指していることの確認である。
    {
        ThAtomicPotential pot;
        pot.InitParamsFromGrid(lx, vh, lx.back(), 29);
// [ORIG] pot.InitFromLnRGrid(lx, vh, lx.back(), 29);
        LD worst = 0.0L;
        for(std::size_t i = 1; i + 1 < lx.size(); ++i){
            const LD got = pot.GetPotential_hartree(std::exp(lx[i]));
            // [ORIG]            const LD got = pot.GetVFromLnR_hartree(lx[i]);
            const LD rel = std::fabs(got - vh[i]) / std::fabs(vh[i]);
            if(!(rel <= worst)) worst = rel;
        }
        std::printf("      V9 max |V(node) - V_table| / |V_table| = %.6Lg\n", worst);
        check(worst <= 1.0e-16L, "V9c the spline reproduces the table at the nodes");
    }
}

// =====================================================================
int main()
{
    testV1();
    testV2();
    testV3();
    testV4();
    testV5();
    testV6();
    testV7();
    testV8();
    testV9();
    std::printf("%s  failures = %d\n", g_fail ? "RESULT FAIL" : "RESULT OK", g_fail);
    return g_fail ? 1 : 0;
}
