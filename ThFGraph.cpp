/*!
 * \file ThFGraph.cpp
 * \brief Implementation of ThFGraph.
 *
 * Self-contained: no dependency on Photoionization-specific dialog files.
 * The "Set axis range..." dialog is constructed programmatically with Qt
 * widgets, so no .ui file or separate .h/.cpp is required.
 */

#include "ThFGraph.h"

#include <QGraphicsView>
#include <QGraphicsScene>
#include <QGraphicsRectItem>
#include <QImage>
#include <QPixmap>
#include <QPainter>
#include <QFont>
#include <QFontMetrics>
#include <QPen>
#include <QBrush>
#include <QMenu>
#include <QAction>
#include <QContextMenuEvent>
#include <QMouseEvent>
#include <QVector>
#include <QPointF>
#include <QApplication>
#include <QClipboard>
#include <QFileDialog>
#include <QFile>
#include <QTextStream>
#include <QFileInfo>     // [Photoionization S1.3.1] 既存ファイルの確認 (SaveAsCSV)
#include <QMessageBox>   // [Photoionization S1.3.1] 上書きの確認と書き出しの失敗の警告
#include <QStringList>   // [Photoionization S1.3.1]
#include <QtPrintSupport/QPrinter>
#include <QPageSize>

// --- inline axis-range dialog ---
#include <QDialog>
#include <QDialogButtonBox>
#include <QGridLayout>
#include <QVBoxLayout>
#include <QLabel>
#include <QDoubleSpinBox>
// --------------------------------

#include <cmath>
#include <algorithm>
#include <cstdio>
#include <limits>   // [MODIFIED 2026-06-17] std::numeric_limits (NaN / 正値最小の探索)

// ---------------------------------------------------------------------------
// Construction
// ---------------------------------------------------------------------------

ThFGraph::ThFGraph(QObject *parent)
    : QObject(parent)
{}

// ---------------------------------------------------------------------------
// View setup
// ---------------------------------------------------------------------------

void ThFGraph::SetView(QGraphicsView *v)
{
    view_ = v;
    if(!scene_){
        scene_ = new QGraphicsScene(this);
    }
    v->setScene(scene_);
    // Qt delivers mouse events to the viewport, not to the QGraphicsView widget itself.
    // Install the event filter on the viewport so drag/click events are actually intercepted.
    // Right-click is handled via MouseButtonPress+RightButton on the viewport (not ContextMenu).
    v->setContextMenuPolicy(Qt::NoContextMenu);
    viewport_ = v->viewport();
    viewport_->installEventFilter(this);
}

// ---------------------------------------------------------------------------
// 1D mode
// ---------------------------------------------------------------------------

void ThFGraph::SetMode_1D() {}

void ThFGraph::ClearAllWave()
{
    waves_.clear();
}

void ThFGraph::SetWave(float index, std::vector<double> &x, std::vector<double> &y)
{
    Wave &w = waves_[index];
    w.x = x;
    w.y = y;
}

void ThFGraph::SetWaveColor(float index, QColor color)
{
    waves_[index].color = color;
}

void ThFGraph::SetWaveLine(float index, bool visible)
{
    waves_[index].lineVisible = visible;
}

// ---------------------------------------------------------------------------
// Axis labels
// ---------------------------------------------------------------------------

void ThFGraph::SetXAxisTitle(std::string title) { xTitle_ = title; }
void ThFGraph::SetYAxisTitle(std::string title) { yTitle_ = title; }
void ThFGraph::SetXAxisIsWriteNumeral(bool v)   { writeXNumeral_ = v; }
void ThFGraph::SetYAxisIsWriteNumeral(bool v)   { writeYNumeral_ = v; }

// [MODIFIED 2026-06-17] 対数軸の設定
void ThFGraph::SetXAxisLog(bool v) { xLog_ = v; }
void ThFGraph::SetYAxisLog(bool v) { yLog_ = v; }

// ---------------------------------------------------------------------------
// Margins
// ---------------------------------------------------------------------------

void ThFGraph::SetMarginLeft(float pix)   { marginLeft_   = pix; }
void ThFGraph::SetMarginRight(float pix)  { marginRight_  = pix; }
void ThFGraph::SetMarginTop(float pix)    { marginTop_    = pix; }
void ThFGraph::SetMarginBottom(float pix) { marginBottom_ = pix; }

// ---------------------------------------------------------------------------
// Axis range
// ---------------------------------------------------------------------------

void ThFGraph::SetAutoMinMax(bool flg)  { autoMinMax_ = flg; }
void ThFGraph::SetXMin(float v)         { xMin_ = v; }
void ThFGraph::SetXMax(float v)         { xMax_ = v; }
void ThFGraph::SetYMin(float v)         { yMin_ = v; }
void ThFGraph::SetYMax(float v)         { yMax_ = v; }
void ThFGraph::SetExpandRatioX(float r) { expandX_ = r; }
void ThFGraph::SetExpandRatioY(float r) { expandY_ = r; }

//---------------------------------------------------------------------------
// Render
//---------------------------------------------------------------------------

void ThFGraph::UpdateAll()
{
    if(!view_ || !scene_) return;
    int W = std::max(view_->width(),  100);
    int H = std::max(view_->height(), 100);
    Draw1D(W, H);
}

//---------------------------------------------------------------------------
// Event filter
//---------------------------------------------------------------------------

bool ThFGraph::eventFilter(QObject *watched, QEvent *event)
{
    // Only handle events from our viewport (where Qt delivers mouse events for QGraphicsView)
    if(watched != viewport_) return QObject::eventFilter(watched, event);

    switch(event->type())
    {
    case QEvent::MouseButtonPress:
    {
        auto *me = static_cast<QMouseEvent *>(event);
        if(me->button() == Qt::RightButton){
            // Right-click: show context menu (replaces QEvent::ContextMenu which
            // would be swallowed by QGraphicsView's scene machinery)
            ShowContextMenu(me->globalPosition().toPoint());
            return true;
        }
        if(me->button() == Qt::LeftButton){
            // Begin rubber-band drag: record scene-coordinate start position
            QPointF sp = view_->mapToScene(me->pos());
            dragX0_ = dragX1_ = static_cast<int>(sp.x());
            dragY0_ = dragY1_ = static_cast<int>(sp.y());
            dragActive_ = true;
        }
        break;
    }

    case QEvent::MouseMove:
    {
        auto *me = static_cast<QMouseEvent *>(event);
        if(dragActive_ && (me->buttons() & Qt::LeftButton)){
            QPointF sp = view_->mapToScene(me->pos());
            dragX1_ = static_cast<int>(sp.x());
            dragY1_ = static_cast<int>(sp.y());
            UpdateRubberBand();
        } else if(!(me->buttons() & Qt::LeftButton)){
            // Button released outside the window — cancel drag
            if(dragActive_){
                dragActive_ = false;
                ClearRubberBand();
            }
        }
        break;
    }

    case QEvent::MouseButtonRelease:
    {
        auto *me = static_cast<QMouseEvent *>(event);
        if(me->button() == Qt::LeftButton && dragActive_){
            QPointF sp = view_->mapToScene(me->pos());
            dragX1_ = static_cast<int>(sp.x());
            dragY1_ = static_cast<int>(sp.y());
            dragActive_ = false;
            if(dragX0_ != dragX1_ && dragY0_ != dragY1_){
                ApplyDragZoom();
            }
            ClearRubberBand();
        }
        break;
    }

    case QEvent::MouseButtonDblClick:
    {
        auto *me = static_cast<QMouseEvent *>(event);
        if(me->button() == Qt::LeftButton){
            dragActive_ = false;
            ClearRubberBand();
            AutoScale();
            return true;
        }
        break;
    }

    // [MODIFIED 2026-06-17] ビューのリサイズで自動再描画（手動 UpdateAll 不要に）
    case QEvent::Resize:
    {
        UpdateAll();
        break;
    }

    default:
        break;
    }

    return QObject::eventFilter(watched, event);
}

// ---------------------------------------------------------------------------
// Drawing helpers — static utilities
// ---------------------------------------------------------------------------

// [ORIG]
// [ORIG] double ThFGraph::toScrX(double x, double xMin, double xMax, int left, int right)
// [ORIG] {
// [ORIG]     if(xMax == xMin) return (left + right) * 0.5;
// [ORIG]     return left + (x - xMin) / (xMax - xMin) * (right - left);
// [ORIG] }
// [ORIG]
// [ORIG] double ThFGraph::toScrY(double y, double yMin, double yMax, int top, int bottom)
// [ORIG] {
// [ORIG]     if(yMax == yMin) return (top + bottom) * 0.5;
// [ORIG]     return bottom - (y - yMin) / (yMax - yMin) * (bottom - top);
// [ORIG] }

// [MODIFIED 2026-06-17] log 引数追加。log=true のとき log10 を適用して線形マップ。
//   引数はデータ空間。非正値（log 時）は NaN を返し、呼び出し側がセグメント分割で扱う。
double ThFGraph::toScrX(double x, double xMin, double xMax, int left, int right, bool log)
{
    if(log){
        if(x <= 0.0 || xMin <= 0.0 || xMax <= 0.0)
            return std::numeric_limits<double>::quiet_NaN();
        const double lx = std::log10(x), lmin = std::log10(xMin), lmax = std::log10(xMax);
        if(lmax == lmin) return (left + right) * 0.5;
        return left + (lx - lmin) / (lmax - lmin) * (right - left);
    }
    if(xMax == xMin) return (left + right) * 0.5;
    return left + (x - xMin) / (xMax - xMin) * (right - left);
}

double ThFGraph::toScrY(double y, double yMin, double yMax, int top, int bottom, bool log)
{
    if(log){
        if(y <= 0.0 || yMin <= 0.0 || yMax <= 0.0)
            return std::numeric_limits<double>::quiet_NaN();
        const double ly = std::log10(y), lmin = std::log10(yMin), lmax = std::log10(yMax);
        if(lmax == lmin) return (top + bottom) * 0.5;
        return bottom - (ly - lmin) / (lmax - lmin) * (bottom - top);
    }
    if(yMax == yMin) return (top + bottom) * 0.5;
    return bottom - (y - yMin) / (yMax - yMin) * (bottom - top);
}

// [MODIFIED 2026-06-17] 対数軸の目盛り（データ空間）を生成。
//   各ディケード 10^k を主目盛りとし、2×10^k, 5×10^k をマイナー目盛りとして加える。
void ThFGraph::logTicks(double vmin, double vmax, std::vector<double> &ticks)
{
    ticks.clear();
    if(vmin <= 0.0 || vmax <= 0.0 || vmax <= vmin) return;
    int k0 = static_cast<int>(std::floor(std::log10(vmin)));
    int k1 = static_cast<int>(std::ceil (std::log10(vmax)));
    const double mant[3] = {1.0, 2.0, 5.0};
    for(int k = k0; k <= k1; ++k){
        const double dec = std::pow(10.0, k);
        for(double m : mant){
            const double v = m * dec;
            if(v >= vmin * (1.0 - 1e-9) && v <= vmax * (1.0 + 1e-9))
                ticks.push_back(v);
        }
    }
}

void ThFGraph::tickParams(double range, double &tickM)
{
    if(range <= 0){ tickM = 1.0; return; }
    double raw  = range / 5.0;
    double mag  = std::pow(10.0, std::floor(std::log10(raw)));
    double norm = raw / mag;
    double step;
    if     (norm < 1.5) step = 1.0 * mag;
    else if(norm < 3.5) step = 2.0 * mag;
    else if(norm < 7.5) step = 5.0 * mag;
    else                step = 10.0 * mag;
    tickM = step;
}

std::string ThFGraph::fmtNum(double v)
{
    char buf[48];
    std::snprintf(buf, sizeof(buf), "%.4g", v);
    return buf;
}

// ---------------------------------------------------------------------------
// calcAutoMinMax
// ---------------------------------------------------------------------------

void ThFGraph::calcAutoMinMax(double &xmin, double &xmax,
                               double &ymin, double &ymax) const
{
    if(!autoMinMax_){
        xmin = xMin_; xmax = xMax_;
        ymin = yMin_; ymax = yMax_;
        return;
    }

    // [MODIFIED 2026-06-17] NaN/Inf を除外して走査。対数軸用に正値の最小も追跡。
    bool first = true;
    double xpmin = std::numeric_limits<double>::infinity(); // 正値の最小 (x)
    double ypmin = std::numeric_limits<double>::infinity(); // 正値の最小 (y)
    for(auto &kv : waves_){
        auto &w = kv.second;
        const size_t n = std::min(w.x.size(), w.y.size());
        for(size_t i = 0; i < n; ++i){
            const double xv = w.x[i], yv = w.y[i];
            if(!std::isfinite(xv) || !std::isfinite(yv)) continue; // NaN/Inf 無視
            if(first){
                xmin = xmax = xv;
                ymin = ymax = yv;
                first = false;
            } else {
                if(xv < xmin) xmin = xv;
                if(xv > xmax) xmax = xv;
                if(yv < ymin) ymin = yv;
                if(yv > ymax) ymax = yv;
            }
            if(xv > 0.0 && xv < xpmin) xpmin = xv;
            if(yv > 0.0 && yv < ypmin) ypmin = yv;
        }
    }

    if(first){ xmin=0; xmax=1; ymin=-1; ymax=0; return; }

    if(!xLog_){
        double rx = (xmax - xmin) * static_cast<double>(expandX_);
        if(rx == 0.0) rx = std::abs(xmin) * 0.05 + 0.5;
        xmin -= rx; xmax += rx;
    } else {
        // 対数軸: 正値のみを使い、log10 空間で expandX_ ディケード分パディング
        if(!std::isfinite(xpmin)) { xpmin = 1.0e-3; }            // 正値が無い場合のフォールバック
        if(xmax <= 0.0) xmax = xpmin * 10.0;
        xmin = xpmin;
        const double pad = static_cast<double>(expandX_);
        xmin /= std::pow(10.0, pad);
        xmax *= std::pow(10.0, pad);
    }

    if(!yLog_){
        double ry = (ymax - ymin) * static_cast<double>(expandY_);
        if(ry == 0.0) ry = std::abs(ymin) * 0.05 + 0.5;
        ymin -= ry; ymax += ry;
    } else {
        if(!std::isfinite(ypmin)) { ypmin = 1.0e-3; }
        if(ymax <= 0.0) ymax = ypmin * 10.0;
        ymin = ypmin;
        const double pad = static_cast<double>(expandY_);
        ymin /= std::pow(10.0, pad);
        ymax *= std::pow(10.0, pad);
    }
}

// ---------------------------------------------------------------------------
// Draw1D — main drawing routine
// ---------------------------------------------------------------------------

void ThFGraph::Draw1D(int W, int H)
{
    QImage img(W, H, QImage::Format_ARGB32);
    img.fill(Qt::white);
    QPainter p(&img);
    p.setRenderHint(QPainter::Antialiasing, false);

    int left   = static_cast<int>(marginLeft_);
    int right  = W - static_cast<int>(marginRight_);
    int top    = static_cast<int>(marginTop_);
    int bottom = H - static_cast<int>(marginBottom_);
    if(left >= right || top >= bottom){ p.end(); return; }

    double xMin, xMax, yMin, yMax;
    calcAutoMinMax(xMin, xMax, yMin, yMax);
    if(xMax == xMin) xMax = xMin + 1.0;
    if(yMax == yMin) yMax = yMin + 1.0;

    // ---- font (same as TmFGraph: "Times New Roman", pixel size 12) ----
    QFont fnt("Times New Roman");
    fnt.setPixelSize(12);
    p.setFont(fnt);
    QFontMetrics fm(fnt);
    int fh      = fm.height();
    int asc     = fm.ascent();
    int tickLen = 5;

    // ---- plot frame ----
    p.setPen(QPen(Qt::black, 1));
    p.drawRect(left, top, right - left, bottom - top);

    // ---- X axis ticks & numerals ----
    // [ORIG]
    // [ORIG] double tmX;
    // [ORIG] tickParams(xMax - xMin, tmX);
    // [ORIG] if(tmX > 0){
    // [ORIG]     double vx = std::floor(xMin / tmX) * tmX;
    // [ORIG]     for(; vx <= xMax + tmX * 0.5; vx += tmX){
    // [ORIG]         int px = static_cast<int>(toScrX(vx, xMin, xMax, left, right));
    // [ORIG]         ... (linear のみ)
    // [ORIG]     }
    // [ORIG] }
    // [MODIFIED 2026-06-17] 対数軸では decade 目盛り、線形軸では 1-2-5 目盛りを生成。
    {
        std::vector<double> xticks;
        if(xLog_){
            logTicks(xMin, xMax, xticks);
        } else {
            double tmX; tickParams(xMax - xMin, tmX);
            if(tmX > 0)
                for(double vx = std::floor(xMin / tmX) * tmX; vx <= xMax + tmX * 0.5; vx += tmX)
                    xticks.push_back(vx);
        }
        for(double vx : xticks){
            int px = static_cast<int>(toScrX(vx, xMin, xMax, left, right, xLog_));
            if(px < left || px > right) continue;
            p.setPen(QPen(Qt::black, 1));
            p.drawLine(px, bottom, px, bottom + tickLen);
            p.drawLine(px, top,    px, top    - tickLen);
            if(writeXNumeral_){
                QString s  = QString::fromStdString(fmtNum(vx));
                int     tw = fm.horizontalAdvance(s);
                p.drawText(px - tw / 2, bottom + tickLen + asc + 2, s);
            }
        }
    }
    // X-axis title — below numerals (fixes TmFGraph by=0 overlap bug)
    if(!xTitle_.empty()){
        int cx = (left + right) / 2;
        int ty = bottom + tickLen + fh + asc + 4;
        QString xt = QString::fromStdString(xTitle_);
        p.drawText(cx - fm.horizontalAdvance(xt) / 2, ty, xt);
    }

    // ---- Y axis ticks & numerals ----
    // [ORIG]
    // [ORIG] double tmY;
    // [ORIG] tickParams(yMax - yMin, tmY);
    // [ORIG] if(tmY > 0){
    // [ORIG]     double vy = std::floor(yMin / tmY) * tmY;
    // [ORIG]     for(; vy <= yMax + tmY * 0.5; vy += tmY){
    // [ORIG]         int py = static_cast<int>(toScrY(vy, yMin, yMax, top, bottom));
    // [ORIG]         ... (linear のみ)
    // [ORIG]     }
    // [ORIG] }
    // [MODIFIED 2026-06-17] 対数軸では decade 目盛り、線形軸では 1-2-5 目盛りを生成。
    {
        std::vector<double> yticks;
        if(yLog_){
            logTicks(yMin, yMax, yticks);
        } else {
            double tmY; tickParams(yMax - yMin, tmY);
            if(tmY > 0)
                for(double vy = std::floor(yMin / tmY) * tmY; vy <= yMax + tmY * 0.5; vy += tmY)
                    yticks.push_back(vy);
        }
        for(double vy : yticks){
            int py = static_cast<int>(toScrY(vy, yMin, yMax, top, bottom, yLog_));
            if(py < top || py > bottom) continue;
            p.setPen(QPen(Qt::black, 1));
            p.drawLine(left - tickLen, py, left,           py);
            p.drawLine(right,          py, right + tickLen, py);
            if(writeYNumeral_){
                QString s  = QString::fromStdString(fmtNum(vy));
                int     tw = fm.horizontalAdvance(s);
                p.drawText(left - tickLen - tw - 3, py + asc / 2, s);
            }
        }
    }
    // Y-axis title — rotated 90°, centred on left margin
    if(!yTitle_.empty()){
        p.save();
        int cx = left - tickLen - fm.horizontalAdvance("00000") - 4;
        int cy = (top + bottom) / 2;
        p.translate(cx, cy);
        p.rotate(-90.0);
        QString yt = QString::fromStdString(yTitle_);
        p.drawText(-fm.horizontalAdvance(yt) / 2, asc / 2, yt);
        p.restore();
    }

    // ---- wave polylines ----
    // [ORIG]
    // [ORIG] for(auto &kv : waves_){
    // [ORIG]     auto &w = kv.second;
    // [ORIG]     if(!w.lineVisible || w.x.empty()) continue;
    // [ORIG]     p.setPen(QPen(w.color, 1));
    // [ORIG]     QVector<QPointF> pts;
    // [ORIG]     for(size_t i = 0; i < w.x.size(); ++i)
    // [ORIG]         pts.append(QPointF(toScrX(w.x[i], xMin, xMax, left, right),
    // [ORIG]                            toScrY(w.y[i], yMin, yMax, top,  bottom)));
    // [ORIG]     p.drawPolyline(pts);   // NaN/非正値も補間して接続（不正）。間引きなし。
    // [ORIG] }
    // [ORIG] // [MODIFIED 2026-06-17] (1) NaN/Inf・対数軸の非正値はセグメント境界として折れ線分割。
    // [Photoionization S1.3.1] (1) NaN・対数軸の非正値・非有限の x はセグメント境界として折れ線分割。
    //                       (2) 点数が描画幅の 4 倍超なら min/max エンベロープに間引き。
    // [Photoionization S1.3.1] (3) y の ±inf は枠のすぐ外 (+inf: top-1、-inf: bottom+1) に置き、
    //                       隣の点から枠まで線を引く。対数軸の -inf は (1) と同じく分割する。
    //                       符号の違う inf が隣り合うときは、その間を結ばない。
    p.setClipRect(left, top, right - left, bottom - top);
    const int plotW = right - left;
    // [Photoionization S1.3.1] y のスクリーン座標。±inf 以外は toScrY と同じ値を返す。
    auto mapY = [&](double y) -> double {
        if(std::isinf(y)){
            if(y > 0.0) return static_cast<double>(top - 1);
            if(yLog_)   return std::numeric_limits<double>::quiet_NaN();
            return static_cast<double>(bottom + 1);
        }
        return toScrY(y, yMin, yMax, top, bottom, yLog_);
    };
    // [Photoionization S1.3.1] y が +inf なら +1、-inf なら -1、それ以外は 0 を返す。
    auto infSign = [](double y) -> int {
        return std::isinf(y) ? (y > 0.0 ? 1 : -1) : 0;
    };
    for(auto &kv : waves_){
        auto &w = kv.second;
        if(!w.lineVisible || w.x.empty()) continue;
        p.setPen(QPen(w.color, 1));
        const size_t n = std::min(w.x.size(), w.y.size());
        const bool decimate = (plotW > 0) &&
                              (n > static_cast<size_t>(4 * plotW));

        QVector<QPointF> seg;                       // 現在の連続セグメント
        auto flushSeg = [&](){ if(seg.size() >= 2) p.drawPolyline(seg); seg.clear(); };

        if(!decimate){
            // 全点描画（NaN/非正で分割）
            int prevInf = 0;   // [Photoionization S1.3.1] 直前に足した点の infSign
            for(size_t i = 0; i < n; ++i){
                const double sx = toScrX(w.x[i], xMin, xMax, left, right, xLog_);
                // [ORIG] const double sy = toScrY(w.y[i], yMin, yMax, top,  bottom, yLog_);
                // [ORIG] if(!std::isfinite(sx) || !std::isfinite(sy)){ flushSeg(); continue; }
                const double sy = mapY(w.y[i]);
                if(!std::isfinite(sx) || !std::isfinite(sy)){ flushSeg(); prevInf = 0; continue; }
                const int curInf = infSign(w.y[i]);
                if(curInf != 0 && curInf == -prevInf) flushSeg();
                prevInf = curInf;
                seg.append(QPointF(sx, sy));
            }
            flushSeg();
        } else {
            // 間引き: ピクセル列ごとに min/max を 2 点へ縮約（NaN/非正で分割）
            int    curCol = 0; bool colHas = false;
            double colYmin = 0.0, colYmax = 0.0;
            auto flushCol = [&](){
                if(colHas){
                    seg.append(QPointF(curCol, colYmin));
                    if(colYmax != colYmin) seg.append(QPointF(curCol, colYmax));
                    colHas = false;
                }
            };
            int prevInf = 0;   // [Photoionization S1.3.1] 直前の点の infSign
            for(size_t i = 0; i < n; ++i){
                const double sx = toScrX(w.x[i], xMin, xMax, left, right, xLog_);
                // [ORIG] const double sy = toScrY(w.y[i], yMin, yMax, top,  bottom, yLog_);
                // [ORIG] if(!std::isfinite(sx) || !std::isfinite(sy)){ flushCol(); flushSeg(); continue; }
                const double sy = mapY(w.y[i]);
                if(!std::isfinite(sx) || !std::isfinite(sy)){ flushCol(); flushSeg(); prevInf = 0; continue; }
                const int curInf = infSign(w.y[i]);
                if(curInf != 0 && curInf == -prevInf){ flushCol(); flushSeg(); }
                prevInf = curInf;
                const int col = static_cast<int>(std::lround(sx));
                if(!colHas || col != curCol){
                    flushCol();
                    curCol = col; colYmin = colYmax = sy; colHas = true;
                } else {
                    if(sy < colYmin) colYmin = sy;
                    if(sy > colYmax) colYmax = sy;
                }
            }
            flushCol();
            flushSeg();
        }
    }
    p.setClipping(false);
    p.end();

    lastImage_ = img;

    scene_->clear();
    rubberBandItem_ = nullptr;   // scene_->clear() already deleted it
    scene_->addPixmap(QPixmap::fromImage(img));
    view_->setSceneRect(0, 0, W, H);
    view_->fitInView(0, 0, W, H, Qt::IgnoreAspectRatio);
}

// ---------------------------------------------------------------------------
// Interactive actions
// ---------------------------------------------------------------------------

void ThFGraph::AutoScale()
{
    autoMinMax_ = true;
    UpdateAll();
}

void ThFGraph::CopyToClipboard()
{
    if(lastImage_.isNull()) return;
    QApplication::clipboard()->setImage(lastImage_);
}

void ThFGraph::SaveAsCSV()
{
    if(!view_) return;
    // [ORIG] QString filename = QFileDialog::getSaveFileName(
    // [ORIG]     view_, "Save wave as CSV", "wave.csv", "CSV (*.csv)");
    // [ORIG] if(filename.isEmpty()) return;
    // [ORIG]
    // [ORIG] QFile file(filename);
    // [ORIG] if(!file.open(QIODevice::WriteOnly | QIODevice::Text)) return;
    // [ORIG] QTextStream ts(&file);
    // [ORIG]
    // [ORIG] for(auto &kv : waves_){
    // [ORIG]     ts << "# wave " << kv.first << "\n";
    // [ORIG]     ts << "x,y\n";
    // [ORIG]     auto &w = kv.second;
    // [ORIG]     int n = static_cast<int>(std::min(w.x.size(), w.y.size()));
    // [ORIG]     for(int i = 0; i < n; ++i){
    // [ORIG]         ts << QString::number(w.x[i], 'g', 12)
    // [ORIG]            << ","
    // [ORIG]            << QString::number(w.y[i], 'g', 12)
    // [ORIG]            << "\n";
    // [ORIG]     }
    // [ORIG]     ts << "\n";
    // [ORIG] }
    // [Photoionization S1.3.1] 曲線ごとに 1 ファイルを書く。ファイル名の規則は CsvPathForIndex、
    //   書式は SaveWavesAsCsv にある。ここではダイアログと上書きの確認だけを行う。
    // [ORIG] const QString pattern = QFileDialog::getSaveFileName(
    // [ORIG]     view_, "Save wave as CSV (# = wave number)", "wave#.csv", "CSV (*.csv)");
    // [Photoionization S1.3.1] 選んだ名前のファイルを書くとは限らない (wave0.csv を選ぶと
    //   wave00.csv、wave01.csv、… を書く) ので、ダイアログの上書きの確認を止め、下の 1 回にまとめる。
    const QString pattern = QFileDialog::getSaveFileName(
        view_, "Save wave as CSV (# = wave number)", "wave#.csv", "CSV (*.csv)",
        nullptr, QFileDialog::DontConfirmOverwrite);
    if(pattern.isEmpty() || waves_.empty()) return;

    //既存のファイルが 1 つでもあれば、まとめて 1 回だけ上書きを確かめる
    QStringList existing;
    const int nWave = static_cast<int>(waves_.size());
    for(int i = 0; i < nWave; ++i){
        const QString path = CsvPathForIndex(pattern, i);
        if(QFileInfo::exists(path)) existing << path;
    }
    if(!existing.isEmpty()){
        const QMessageBox::StandardButton ans = QMessageBox::question(
            view_, "Save wave as CSV",
            "The following files already exist. Overwrite them?\n" + existing.join("\n"),
            QMessageBox::Yes | QMessageBox::No, QMessageBox::No);
        if(ans != QMessageBox::Yes) return;
    }

    QString failed;
    if(!SaveWavesAsCsv(pattern, &failed)){
        QMessageBox::warning(view_, "Save wave as CSV", "Could not write the file:\n" + failed);
    }
}

// [Photoionization S1.3.1] ファイル名部分の最後の '#' を index に置き換える (ThFGraph.h の説明を参照)。
QString ThFGraph::CsvPathForIndex(const QString &pattern, int index)
{
    const qsizetype sep = std::max(pattern.lastIndexOf('/'), pattern.lastIndexOf('\\'));
    const QString dir  = pattern.left(sep + 1);   //区切りが無ければ sep = -1 で空になる
    QString       name = pattern.mid(sep + 1);
    const QString num  = QString::number(index);
    const qsizetype hash = name.lastIndexOf('#');
    if(hash >= 0){
        name.replace(hash, 1, num);
    } else {
        const qsizetype dot = name.lastIndexOf('.');
        if(dot >= 0) name.insert(dot, num);   //"data.csv" -> "data0.csv"
        else         name.append(num);        //"data" -> "data0"
    }
    return dir + name;
}

// [Photoionization S1.3.1] 1 波形 1 ファイル。各ファイルは 1 行目から "x,y" の値である。
bool ThFGraph::SaveWavesAsCsv(const QString &pattern, QString *failedPath) const
{
    int idx = 0;
    for(const auto &kv : waves_){
        const QString path = CsvPathForIndex(pattern, idx);
        ++idx;
        QFile file(path);
        if(!file.open(QIODevice::WriteOnly | QIODevice::Text)){
            if(failedPath) *failedPath = path;
            return false;
        }
        QTextStream ts(&file);
        const Wave &w = kv.second;
        const int n = static_cast<int>(std::min(w.x.size(), w.y.size()));
        for(int i = 0; i < n; ++i){
            ts << QString::number(w.x[i], 'g', 12)
               << ","
               << QString::number(w.y[i], 'g', 12)
               << "\n";
        }
        ts.flush();
        if(ts.status() != QTextStream::Ok){
            if(failedPath) *failedPath = path;
            return false;
        }
    }
    return true;
}

void ThFGraph::SaveAsPDF()
{
    if(!view_ || lastImage_.isNull()) return;
    QString filename = QFileDialog::getSaveFileName(view_, "Save image as PDF", "graph.pdf", "PDF (*.pdf)");
    if(filename.isEmpty()) return;

    QPrinter printer(QPrinter::HighResolution);
    printer.setOutputFormat(QPrinter::PdfFormat);
    printer.setOutputFileName(filename);
    QPageSize pageSize(
        QSize(view_->width(), view_->height()),
        QPageSize::Point, "Screen size", QPageSize::ExactMatch);
    printer.setPageSize(pageSize);
    printer.setPageMargins(QMarginsF(0, 0, 0, 0));

    QPainter pdfPainter(&printer);
    pdfPainter.drawImage(0, 0, lastImage_.scaled(
        printer.pageRect(QPrinter::DevicePixel).size().toSize(),
        Qt::IgnoreAspectRatio, Qt::SmoothTransformation));
    pdfPainter.end();
}

// ---------------------------------------------------------------------------
// Rubber-band drag zoom
// ---------------------------------------------------------------------------

void ThFGraph::UpdateRubberBand()
{
    if(!scene_) return;
    if(rubberBandItem_){
        scene_->removeItem(rubberBandItem_);
        delete rubberBandItem_;
        rubberBandItem_ = nullptr;
    }
    int x = std::min(dragX0_, dragX1_);
    int y = std::min(dragY0_, dragY1_);
    int w = std::abs(dragX1_ - dragX0_);
    int h = std::abs(dragY1_ - dragY0_);
    QPen pen(Qt::cyan, 1, Qt::SolidLine);
    rubberBandItem_ = scene_->addRect(x, y, w, h, pen, Qt::NoBrush);
}

void ThFGraph::ClearRubberBand()
{
    if(rubberBandItem_ && scene_){
        scene_->removeItem(rubberBandItem_);
        delete rubberBandItem_;
    }
    rubberBandItem_ = nullptr;
}

void ThFGraph::ApplyDragZoom()
{
    if(!view_) return;

    double xMin, xMax, yMin, yMax;
    calcAutoMinMax(xMin, xMax, yMin, yMax);

    int W      = std::max(view_->width(),  100);
    int H      = std::max(view_->height(), 100);
    int left   = static_cast<int>(marginLeft_);
    int right  = W - static_cast<int>(marginRight_);
    int top    = static_cast<int>(marginTop_);
    int bottom = H - static_cast<int>(marginBottom_);
    if(right <= left || bottom <= top) return;

    // [MODIFIED 2026-06-17] 対数軸ではピクセル→データ逆変換も log10 空間で行う。
    auto toDataX = [&](int px) -> double {
        const double t = (double)(px - left) / (right - left);
        if(xLog_ && xMin > 0.0 && xMax > 0.0){
            const double lmin = std::log10(xMin), lmax = std::log10(xMax);
            return std::pow(10.0, lmin + t * (lmax - lmin));
        }
        return xMin + t * (xMax - xMin);
    };
    auto toDataY = [&](int py) -> double {
        const double t = (double)(bottom - py) / (bottom - top);
        if(yLog_ && yMin > 0.0 && yMax > 0.0){
            const double lmin = std::log10(yMin), lmax = std::log10(yMax);
            return std::pow(10.0, lmin + t * (lmax - lmin));
        }
        return yMin + t * (yMax - yMin);
    };

    double newXMin = toDataX(std::min(dragX0_, dragX1_));
    double newXMax = toDataX(std::max(dragX0_, dragX1_));
    double newYMin = toDataY(std::max(dragY0_, dragY1_));
    double newYMax = toDataY(std::min(dragY0_, dragY1_));

    if(newXMax <= newXMin || newYMax <= newYMin) return;

    xMin_ = static_cast<float>(newXMin);
    xMax_ = static_cast<float>(newXMax);
    yMin_ = static_cast<float>(newYMin);
    yMax_ = static_cast<float>(newYMax);
    autoMinMax_ = false;
    UpdateAll();
}

// ---------------------------------------------------------------------------
// Context menu
// ---------------------------------------------------------------------------

void ThFGraph::ShowContextMenu(const QPoint &globalPos)
{
    QMenu menu;
    QAction *actAuto  = menu.addAction("Auto scale (double click)");
    QAction *actClip  = menu.addAction("Copy Clipboard");
    QAction *actCSV   = menu.addAction("Save wave as CSV");
    QAction *actPDF   = menu.addAction("Save image as PDF");
    menu.addSeparator();
    QAction *actRange = menu.addAction("Set axis range...");
    QAction *chosen   = menu.exec(globalPos);

    if(chosen == actAuto){
        AutoScale();
    } else if(chosen == actClip){
        CopyToClipboard();
    } else if(chosen == actCSV){
        SaveAsCSV();
    } else if(chosen == actPDF){
        SaveAsPDF();
    } else if(chosen == actRange){
        // Build axis-range dialog programmatically — no .ui file needed
        double cx0, cx1, cy0, cy1;
        calcAutoMinMax(cx0, cx1, cy0, cy1);

        QDialog dlg(view_);
        dlg.setWindowTitle("Set Axis Range");

        auto *sbXMin = new QDoubleSpinBox;
        auto *sbXMax = new QDoubleSpinBox;
        auto *sbYMin = new QDoubleSpinBox;
        auto *sbYMax = new QDoubleSpinBox;
        for(auto *sb : {sbXMin, sbXMax, sbYMin, sbYMax}){
            sb->setRange(-1.0e9, 1.0e9);
            sb->setDecimals(6);
            sb->setSingleStep(0.1);
        }
        sbXMin->setValue(cx0); sbXMax->setValue(cx1);
        sbYMin->setValue(cy0); sbYMax->setValue(cy1);

        auto *grid = new QGridLayout;
        grid->addWidget(new QLabel("X min"), 0, 0); grid->addWidget(sbXMin, 0, 1);
        grid->addWidget(new QLabel("X max"), 1, 0); grid->addWidget(sbXMax, 1, 1);
        grid->addWidget(new QLabel("Y min"), 2, 0); grid->addWidget(sbYMin, 2, 1);
        grid->addWidget(new QLabel("Y max"), 3, 0); grid->addWidget(sbYMax, 3, 1);

        auto *btns = new QDialogButtonBox(
            QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
        QObject::connect(btns, &QDialogButtonBox::accepted, &dlg, &QDialog::accept);
        QObject::connect(btns, &QDialogButtonBox::rejected, &dlg, &QDialog::reject);

        auto *vlay = new QVBoxLayout(&dlg);
        vlay->addLayout(grid);
        vlay->addWidget(btns);

        if(dlg.exec() == QDialog::Accepted){
            xMin_ = static_cast<float>(sbXMin->value());
            xMax_ = static_cast<float>(sbXMax->value());
            yMin_ = static_cast<float>(sbYMin->value());
            yMax_ = static_cast<float>(sbYMax->value());
            autoMinMax_ = false;
            UpdateAll();
        }
    }
}
