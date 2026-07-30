#ifndef TH_FGRAPH_H
#define TH_FGRAPH_H

/*!
 * \file ThFGraph.h
 * \brief 1D graph widget backed by QGraphicsView — standalone reimplementation
 *        of TmFGraph 1D mode (no TmFGraph dependency).
 *
 * Fixes the X-axis title overlap bug in TmFGraph.cpp:1069 (hardcoded by=0).
 *
 * Features (matching TmFGraph):
 *   - Right-click context menu:
 *       "Auto scale (double click)"
 *       "Copy Clipboard"
 *       "Save wave as CSV"
 *       "Save image as PDF"
 *       "Set axis range..."
 *   - Double-click → auto scale
 *   - Left-click + drag → rubber-band zoom
 *
 * Drawing: QPainter on QImage → QGraphicsScene QPixmap.
 * Coordinates: screen (y increases downward), natural for QPainter.
 * Default margins (pixels): left=65, right=15, top=15, bottom=50.
 *
 * Note: AxisRangeDialog (dlg_AxisRange.h) is used in ThFGraph.cpp only
 *       (forward-declared here).  ThFGraph.cpp must be compiled with the
 *       Photoionization/ source directory on the include path.
 *
 * ============================================================================
 * 必要な Qt モジュール (CMake / qmake でリンクが必要):
 *   Core, Gui, Widgets, PrintSupport
 *     CMake:  find_package(Qt6 REQUIRED COMPONENTS Core Gui Widgets PrintSupport)
 *             target_link_libraries(<target> PRIVATE
 *                 Qt::Core Qt::Gui Qt::Widgets Qt::PrintSupport)
 *     qmake:  QT += core gui widgets printsupport
 *   ※ QObject 派生クラスのため moc 対象（CMake の AUTOMOC 等を有効に）。
 *
 * 基本的な使用方法:
 *   // 1) QGraphicsView を用意して ThFGraph に紐付ける
 *   auto *view = new QGraphicsView(parentWidget);
 *   ThFGraph graph;
 *   graph.SetView(view);                 // イベントフィルタも自動 install
 *
 *   // 2) 波形データを投入（index は波形識別子。複数波形は別 index で）
 *   std::vector<double> x = {...}, y = {...};
 *   graph.SetWave(0.0f, x, y);
 *   graph.SetWaveColor(0.0f, Qt::blue);
 *
 *   // 3) 軸ラベル・対数軸など（任意）
 *   graph.SetXAxisTitle("Kinetic energy (eV)");
 *   graph.SetYAxisTitle("Intensity (arb. u.)");
 *   graph.SetYAxisLog(true);             //Y を対数軸に
 *
 *   // 4) 描画。以後ウィンドウのリサイズ時は自動で再描画される。
 *   graph.UpdateAll();
 *
 *   操作: 右クリック=メニュー(Auto scale / Copy / CSV / PDF / 軸範囲設定),
 *         ダブルクリック=オートスケール, 左ドラッグ=矩形ズーム。
 *
 *   注意: 波形に NaN/Inf（および対数軸での非正値）が含まれる場合、その点で折れ線を
 *         分割して描画する（不正点を線形補間で繋がない）。
 * ============================================================================
 */

#include <QObject>
#include <QEvent>
#include <QColor>
#include <QImage>
#include <vector>
#include <map>
#include <string>

class QGraphicsView;
class QGraphicsScene;
class QGraphicsRectItem;
class QPoint;


/*!
 * \brief TmFGraph の 1D 機能を独立実装したグラフクラス。
 *
 * SetView() で QGraphicsView を紐付けると各種インタラクションが有効になる。
 * SetWave() でデータをセットし UpdateAll() で描画を更新する。
 */
class ThFGraph : public QObject
{
    Q_OBJECT

public:
    explicit ThFGraph(QObject *parent = nullptr);
    ~ThFGraph() override = default;

    //--- View setup ---
    //QGraphicsView を紐付けてイベントフィルタをインストールする。
    void SetView(QGraphicsView *v);

    //--- 1D mode ---
    void SetMode_1D();
    //全波形データを消去する。
    void ClearAllWave();
    //波形データをセットする。index は波形識別子（0.0f, 1.0f, …）。
    void SetWave(float index, std::vector<double> &x, std::vector<double> &y);
    //波形の描画色を設定する。
    void SetWaveColor(float index, QColor color);
    //波形の表示/非表示を切り替える。
    void SetWaveLine(float index, bool visible);

    //--- Axis labels ---
    void SetXAxisTitle(std::string title);
    void SetYAxisTitle(std::string title);
    void SetXAxisIsWriteNumeral(bool v);
    void SetYAxisIsWriteNumeral(bool v);

    //--- Log axis --- [MODIFIED 2026-06-17] 対数軸描画用メソッド（新規）
    //X 軸を対数軸（log10）にする。非正値の点は描画時に分割境界として扱う。
    void SetXAxisLog(bool v);
    //Y 軸を対数軸（log10）にする。スペクトル等の桁をまたぐデータに有効。
    void SetYAxisLog(bool v);

    //--- Margins (pixels) ---
    void SetMarginLeft(float pix);
    void SetMarginRight(float pix);
    void SetMarginTop(float pix);
    void SetMarginBottom(float pix);

    //--- Axis range ---
    void SetAutoMinMax(bool flg);
    void SetXMin(float v);
    void SetXMax(float v);
    void SetYMin(float v);
    void SetYMax(float v);
    void SetExpandRatioX(float r);
    void SetExpandRatioY(float r);

    //--- Render ---
    //グラフを再描画してビューを更新する。
    void UpdateAll();

    //--- Event filter ---
    bool eventFilter(QObject *watched, QEvent *event) override;

private:
    struct Wave {
        std::vector<double> x, y;
        QColor color       = Qt::red;
        bool   lineVisible = true;
    };

    QGraphicsView  *view_  = nullptr;
    QGraphicsScene *scene_ = nullptr;

    std::map<float, Wave> waves_;

    std::string xTitle_, yTitle_;
    bool writeXNumeral_ = true;
    bool writeYNumeral_ = true;

    float marginLeft_   = 65.0f;
    float marginRight_  = 15.0f;
    float marginTop_    = 15.0f;
    float marginBottom_ = 50.0f;

    bool  autoMinMax_ = true;
    float xMin_ = 0.0f, xMax_ = 1.0f;
    float yMin_ = -1.0f, yMax_ = 0.0f;
    float expandX_ = 0.05f;
    float expandY_ = 0.05f;

    bool  xLog_ = false;   // [MODIFIED 2026-06-17] 対数軸フラグ
    bool  yLog_ = false;

    //--- Last rendered image (clipboard / PDF) ---
    QImage lastImage_;

    //--- Rubber-band drag zoom ---
    QWidget          *viewport_      = nullptr;  // view_->viewport(), stored for eventFilter guard
    bool              dragActive_    = false;
    int               dragX0_ = 0, dragY0_ = 0;
    int               dragX1_ = 0, dragY1_ = 0;
    QGraphicsRectItem *rubberBandItem_ = nullptr;

    //--- Drawing helpers ---
    void Draw1D(int W, int H);
    //autoMinMax_=true ならデータから範囲を計算、false なら格納値を返す。
    void calcAutoMinMax(double &xmin, double &xmax,
                        double &ymin, double &ymax) const;
    //log=true のとき内部で log10 を適用して線形マップする。
    static double toScrX(double x, double xMin, double xMax, int left, int right, bool log=false);
    static double toScrY(double y, double yMin, double yMax, int top,  int bottom, bool log=false);
    //range から適切な目盛り間隔（tickM）を求める。
    static void   tickParams(double range, double &tickM);
    // [MODIFIED 2026-06-17] 対数軸の目盛り（データ空間, 10^k と 2/5×10^k）を vmin,vmax(>0) から生成。
    static void   logTicks(double vmin, double vmax, std::vector<double> &ticks);
    //double を表示用文字列に変換する（%.4g 形式）。
    static std::string fmtNum(double v);

    // ---- Interactive actions ----
    void autoScale();
    void copyToClipboard();
    void saveAsCSV();
    void saveAsPDF();
    void updateRubberBand();
    void clearRubberBand();
    void applyDragZoom();

    //--- Context menu ---
    void showContextMenu(const QPoint &globalPos);
};

#endif // TH_FGRAPH_H
