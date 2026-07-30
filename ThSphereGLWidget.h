/*!
 * \file ThSphereGLWidget.h
 * \brief QOpenGLWidget subclass that renders a 3-D sphere colored by
 *        photoelectron intensity I(theta, phi).
 *
 * Usage:
 *   1. Call SetIntensity(data, nTheta, nPhi) to upload intensity data.
 *      data[ith * nPhi + iph] = I(theta_i, phi_j)
 *   2. The widget normalises by the maximum value and rebuilds the VBO.
 *   3. Mouse left-drag rotates the sphere; scroll-wheel zooms.
 *
 * Rendering modes (RenderMode):
 *   RadialSphere : vertex r = normalised intensity (deformed sphere, default)
 *   ColoredSphere: vertex r = 1 (unit sphere), color encodes intensity
 *
 * Color maps (ColorMap): Rainbow, Grayscale, BlueWhiteRed, Hot, GreenYellow
 *
 */

#ifndef TH_SPHERE_GL_WIDGET_H
#define TH_SPHERE_GL_WIDGET_H

#include <QOpenGLWidget>
#include <QOpenGLFunctions>
#include <QOpenGLShaderProgram>
#include <QOpenGLBuffer>
#include <QOpenGLVertexArrayObject>
#include <QMatrix4x4>
#include <QQuaternion>
#include <QVector3D>
#include <QMouseEvent>
#include <QWheelEvent>
#include <QPoint>

#include <vector>


enum class ThColorMap{
    Rainbow,       // blue→cyan→green→yellow→red (デフォルト)
    Grayscale,     // black→white
    BlueWhiteRed,  // blue→white→red
    Hot,           // black→red→yellow→white
    GreenYellow    // green→yellow
};

enum class ThRenderMode{
    RadialSphere,   // 変形球: 半径 = 正規化強度
    ColoredSphere   // 着色球: 単位球 + 色のみで強度表示
};

class ThSphereGLWidget : public QOpenGLWidget, protected QOpenGLFunctions
{
    Q_OBJECT

public:
    explicit ThSphereGLWidget(QWidget *parent = nullptr);
    ~ThSphereGLWidget() override;

    /*!
     * \brief 強度データをセットし、球面メッシュを再構築して再描画する。
     * \param data   data[ith * nPhi + iph] = I(theta_i, phi_j)
     * \param nTheta theta グリッド数
     * \param nPhi   phi グリッド数
     */
    void SetIntensity(const std::vector<float> &data, int nTheta, int nPhi);

    void SetColorMap(ThColorMap cm);
    void SetRenderMode(ThRenderMode mode);
    void SetAutoContrast(bool on);
    void SetContrastRange(float vmin, float vmax);
    void SetShowAxes(bool on);

    /*!
     * 偏光可視化: 光軸（黄色線）と電場ベクトル（黄色両矢印）を設定。
     * \param kx,ky,kz   光の進行方向 k̂（正規化しなくてよい）
     * \param ex,ey,ez   電場ベクトル方向（Linear モード用; 実数成分）
     * \param showEField  true の場合に電場ベクトル矢印を描画（Linear モードのみ）
     */
    void SetPolVisualization(
        float kx, float ky, float kz,
        float ex, float ey, float ez,
        bool showEField);

protected:
    void initializeGL() override;
    void resizeGL(int w, int h) override;
    void paintGL() override;

    void mousePressEvent(QMouseEvent *e) override;
    void mouseMoveEvent(QMouseEvent *e) override;
    void mouseReleaseEvent(QMouseEvent *e) override;
    void wheelEvent(QWheelEvent *e) override;

private:
    //--- OpenGL objects (sphere) ---
    QOpenGLShaderProgram     *prog_ = nullptr;
    QOpenGLBuffer            vbo_;
    QOpenGLBuffer            ibo_;
    QOpenGLVertexArrayObject vao_;
    int                      idxCount_ = 0;

    //--- OpenGL objects (axis arrows) ---
    QOpenGLBuffer            axisVbo_;
    QOpenGLVertexArrayObject axisVao_;
    int                      axisLineVtx_ = 0;
    int                      axisConeVtx_ = 0;

    //--- OpenGL objects (polarization visualization) ---
    QOpenGLBuffer            polVbo_;
    QOpenGLVertexArrayObject polVao_;
    int                      polLineVtx_  = 0;
    int                      polConeVtx_  = 0;

    //GL 初期化フラグ (initializeGL 呼び出し前は false)
    bool glInitialized_ = false;

    //偏光パラメータのキャッシュ (initializeGL 後に遅延ビルド用)
    float polKx_ = 0.0f, polKy_ = 0.0f, polKz_ = 0.0f;
    float polEx_ = 0.0f, polEy_ = 0.0f, polEz_ = 0.0f;
    bool  polShowEField_ = false;

    //--- Camera / transform ---
    QMatrix4x4  proj_;
    QQuaternion rot_;
    float       zoom_         = 1.0f;

    //--- Mouse state ---
    QPoint lastMousePos_;
    bool   mousePressed_      = false;

    //--- Display settings ---
    ThColorMap   colorMap_      = ThColorMap::Rainbow;
    ThRenderMode renderMode_    = ThRenderMode::RadialSphere;
    bool         autoContrast_  = true;
    float        contrastMin_   = 0.0f;
    float        contrastMax_   = 1.0f;
    bool         showAxes_      = true;

    //--- Cached intensity data (for rebuild on settings change) ---
    std::vector<float> cachedData_;
    int                cachedNTheta_ = 0;
    int                cachedNPhi_   = 0;

    // --- Helpers ---
    void buildSphere(const std::vector<float> &data, int nTheta, int nPhi);
    void buildAxisGeometry();
    void buildPolGeometry(
        float kx, float ky, float kz,
        float ex, float ey, float ez,
        bool showEField);

    static QVector3D applyColorMap(float t, ThColorMap cm);
    static QVector3D rainbow(float t); // 既存 (applyColorMap から呼ばれる)
    //方向ベクトルに垂直な2基底を返す
    static void makePerp(const float dir[3], float u[3], float v[3]);
};

#endif // TH_SPHERE_GL_WIDGET_H
