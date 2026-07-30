/*!
 * \file ThXyzFile.h
 * \brief XYZ形式 (原子構造ファイル) の読み書き。
 *
 * 対応形式 (標準XYZ):
 *   1行目: 原子数N
 *   2行目: コメント (任意文字列)
 *   3行目以降: <元素記号> <x> <y> <z>   (座標はAngstrom)
 *
 * 空行・行末空白は許容する。原子数行が実際の行数と食い違う場合は
 * 実際に読めた行数を採用し、少ない場合は例外を投げる。
 */

#ifndef TH_XYZ_FILE_H
#define TH_XYZ_FILE_H

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

class ThXyzFile
{
public:
    struct Atom
    {
        std::string element;   // 元素記号 (例 "C", "Si")
        double x = 0.0;        // [Angstrom]
        double y = 0.0;
        double z = 0.0;
    };

    std::string comment_;      // 2行目のコメント
    std::vector<Atom> atoms_;

    // ファイルから読み込む。失敗時はstd::runtime_error。
    void Load(const std::string &path)
    {
        std::ifstream ifs(path);
        if(!ifs) throw std::runtime_error("ThXyzFile::Load: cannot open " + path);
        std::string line;
        // 1行目: 原子数
        if(!std::getline(ifs, line))
            throw std::runtime_error("ThXyzFile::Load: empty file " + path);
        long n = 0;
        {
            std::istringstream iss(line);
            if(!(iss >> n) || n < 0)
                throw std::runtime_error("ThXyzFile::Load: bad atom count line: " + line);
        }
        // 2行目: コメント
        if(!std::getline(ifs, comment_)) comment_.clear();
        // 3行目以降
        atoms_.clear();
        while(std::getline(ifs, line)){
            std::istringstream iss(line);
            Atom a;
            if(!(iss >> a.element >> a.x >> a.y >> a.z)) continue;   // 空行等はスキップ
            atoms_.push_back(a);
        }
        if((long)atoms_.size() < n)
            throw std::runtime_error("ThXyzFile::Load: atom lines fewer than header count");
        if(n > 0 && (long)atoms_.size() > n)
            atoms_.resize((std::size_t)n);
    }

    //! ファイルへ書き出す。
    void Save(const std::string &path) const
    {
        std::ofstream ofs(path);
        if(!ofs) throw std::runtime_error("ThXyzFile::Save: cannot open " + path);
        ofs << atoms_.size() << "\n" << comment_ << "\n";
        for(const Atom &a : atoms_){
            ofs << a.element << " " << a.x << " " << a.y << " " << a.z << "\n";
        }
    }
};

#endif // TH_XYZ_FILE_H
