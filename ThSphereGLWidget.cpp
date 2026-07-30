/*!
 * \file ThSphereGLWidget.cpp
 * \brief Implementation of ThSphereGLWidget.
 */

#include "ThSphereGLWidget.h"

#include <QOpenGLShader>
#include <QMatrix4x4>
#include <QVector3D>

#include <cmath>
#include <algorithm>
#include <vector>

#ifndef M_PI
#  define M_PI 3.14159265358979323846
#endif


// ============================================================
// GLSL shaders (GLSL 330 core)
// ============================================================
static const char *kVertSrc = R"(
#version 330 core
layout(location = 0) in vec3 aPos;
layout(location = 1) in vec3 aColor;
out vec3 fragColor;
uniform mat4 mvp;
void main() {
    gl_Position = mvp * vec4(aPos, 1.0);
    fragColor = aColor;
}
)";

static const char *kFragSrc = R"(
#version 330 core
in vec3 fragColor;
out vec4 outColor;
void main() {
    outColor = vec4(fragColor, 1.0);
}
)";

// ============================================================
// Constructor / Destructor
// ============================================================

ThSphereGLWidget::ThSphereGLWidget(QWidget *parent)
    : QOpenGLWidget(parent)
    , vbo_(QOpenGLBuffer::VertexBuffer)
    , ibo_(QOpenGLBuffer::IndexBuffer)
    , axisVbo_(QOpenGLBuffer::VertexBuffer)
    , polVbo_(QOpenGLBuffer::VertexBuffer)
{
    setFocusPolicy(Qt::StrongFocus);
}

ThSphereGLWidget::~ThSphereGLWidget()
{
    makeCurrent();
    vbo_.destroy();
    ibo_.destroy();
    vao_.destroy();
    axisVbo_.destroy();
    axisVao_.destroy();
    polVbo_.destroy();
    polVao_.destroy();
    delete prog_;
    doneCurrent();
}

// ============================================================
// Public API
// ============================================================

void ThSphereGLWidget::SetIntensity(
    const std::vector<float> &data, int nTheta, int nPhi)
{
    //データをキャッシュして設定変更時に再ビルドできるようにする
    cachedData_   = data;
    cachedNTheta_ = nTheta;
    cachedNPhi_   = nPhi;

    if(!glInitialized_) return;  //GL 未初期化ガード
    makeCurrent();
    buildSphere(data, nTheta, nPhi);
    doneCurrent();
    update();
}

// [MODIFIED 2026-05-25] --- 表示設定 API ---

void ThSphereGLWidget::SetColorMap(ThColorMap cm)
{
    colorMap_ = cm;
    if (!glInitialized_ || cachedData_.empty()) return;
    makeCurrent();
    buildSphere(cachedData_, cachedNTheta_, cachedNPhi_);
    doneCurrent();
    update();
}

void ThSphereGLWidget::SetRenderMode(ThRenderMode mode)
{
    renderMode_ = mode;
    if (!glInitialized_ || cachedData_.empty()) return;
    makeCurrent();
    buildSphere(cachedData_, cachedNTheta_, cachedNPhi_);
    doneCurrent();
    update();
}

void ThSphereGLWidget::SetAutoContrast(bool on)
{
    autoContrast_ = on;
    if (!glInitialized_ || cachedData_.empty()) return;
    makeCurrent();
    buildSphere(cachedData_, cachedNTheta_, cachedNPhi_);
    doneCurrent();
    update();
}

void ThSphereGLWidget::SetContrastRange(float vmin, float vmax)
{
    contrastMin_ = vmin;
    contrastMax_ = vmax;
    if (!glInitialized_ || cachedData_.empty()) return;
    makeCurrent();
    buildSphere(cachedData_, cachedNTheta_, cachedNPhi_);
    doneCurrent();
    update();
}

void ThSphereGLWidget::SetShowAxes(bool on)
{
    showAxes_ = on;
    update();
}

// [MODIFIED 2026-05-25]
void ThSphereGLWidget::SetPolVisualization(float kx, float ky, float kz,
                                            float ex, float ey, float ez,
                                            bool showEField)
{
    // パラメータを常にキャッシュ (GL 初期化前に呼ばれても initializeGL 後に使われる)
    polKx_ = kx; polKy_ = ky; polKz_ = kz;
    polEx_ = ex; polEy_ = ey; polEz_ = ez;
    polShowEField_ = showEField;

    // GL 未初期化なら GPU 転送をスキップ (initializeGL 内で遅延ビルドされる)
    if (!glInitialized_) return;

    makeCurrent();
    buildPolGeometry(kx, ky, kz, ex, ey, ez, showEField);
    doneCurrent();
    update();
}

// ============================================================
// OpenGL lifecycle
// ============================================================

void ThSphereGLWidget::initializeGL()
{
    initializeOpenGLFunctions();
    glEnable(GL_DEPTH_TEST);
    glClearColor(0.15f, 0.15f, 0.15f, 1.0f);

    // Compile shaders
    prog_ = new QOpenGLShaderProgram(this);
    prog_->addShaderFromSourceCode(QOpenGLShader::Vertex,   kVertSrc);
    prog_->addShaderFromSourceCode(QOpenGLShader::Fragment, kFragSrc);
    prog_->link();

    // Allocate GL objects (empty until SetIntensity is called)
    vbo_.create();
    ibo_.create();
    vao_.create();

    // [MODIFIED 2026-05-25] 座標軸ジオメトリを初期化
    axisVbo_.create();
    axisVao_.create();
    buildAxisGeometry();

    // [MODIFIED 2026-05-25] 偏光可視化 VBO を作成 (初期は空; SetPolVisualization で設定)
    polVbo_.create();
    polVao_.create();

    // [MODIFIED 2026-05-25] GL 初期化完了フラグを立て、キャッシュ済みパラメータで遅延ビルド
    glInitialized_ = true;
    buildPolGeometry(polKx_, polKy_, polKz_, polEx_, polEy_, polEz_, polShowEField_);

    // Default projection
    proj_.setToIdentity();
    proj_.perspective(45.0f, 1.0f, 0.1f, 100.0f);
}

void ThSphereGLWidget::resizeGL(int w, int h)
{
    const float aspect = (h > 0) ? static_cast<float>(w) / static_cast<float>(h) : 1.0f;
    proj_.setToIdentity();
    proj_.perspective(45.0f, aspect, 0.1f, 100.0f);
}

void ThSphereGLWidget::paintGL()
{
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    // Build MVP
    QMatrix4x4 view;
    view.lookAt(QVector3D(0, 0, 3), QVector3D(0, 0, 0), QVector3D(0, 1, 0));

    QMatrix4x4 model;
    model.rotate(rot_);
    model.scale(zoom_);

    const QMatrix4x4 mvp = proj_ * view * model;

    // 球面描画
    if (idxCount_ > 0 && prog_) {
        prog_->bind();
        prog_->setUniformValue("mvp", mvp);
        vao_.bind();
        glDrawElements(GL_TRIANGLES, idxCount_, GL_UNSIGNED_INT, nullptr);
        vao_.release();
        prog_->release();
    }

    // [MODIFIED 2026-05-25] 座標軸描画
    if (showAxes_ && axisLineVtx_ > 0 && prog_) {
        prog_->bind();
        prog_->setUniformValue("mvp", mvp);
        axisVao_.bind();
        glLineWidth(2.0f);
        glDrawArrays(GL_LINES, 0, axisLineVtx_);
        glDrawArrays(GL_TRIANGLES, axisLineVtx_, axisConeVtx_);
        axisVao_.release();
        prog_->release();
    }

    // [MODIFIED 2026-05-25] 偏光可視化描画 (光軸線 + E場矢印)
    if (polLineVtx_ > 0 && prog_) {
        prog_->bind();
        prog_->setUniformValue("mvp", mvp);
        polVao_.bind();
        glLineWidth(2.0f);
        glDrawArrays(GL_LINES, 0, polLineVtx_);
        if (polConeVtx_ > 0)
            glDrawArrays(GL_TRIANGLES, polLineVtx_, polConeVtx_);
        polVao_.release();
        prog_->release();
    }
}

// ============================================================
// Mouse / wheel interaction
// ============================================================

void ThSphereGLWidget::mousePressEvent(QMouseEvent *e)
{
    if (e->button() == Qt::LeftButton) {
        mousePressed_ = true;
        lastMousePos_ = e->pos();
        e->accept();
    }
}

void ThSphereGLWidget::mouseMoveEvent(QMouseEvent *e)
{
    if (!mousePressed_) return;
    const QPoint delta = e->pos() - lastMousePos_;
    lastMousePos_ = e->pos();

    const float angleX = static_cast<float>(delta.y()) * 0.5f;
    const float angleY = static_cast<float>(delta.x()) * 0.5f;

    const QQuaternion qx = QQuaternion::fromAxisAndAngle(1.0f, 0.0f, 0.0f, angleX);
    const QQuaternion qy = QQuaternion::fromAxisAndAngle(0.0f, 1.0f, 0.0f, angleY);
    rot_ = qy * qx * rot_;
    update();
    e->accept();
}

void ThSphereGLWidget::mouseReleaseEvent(QMouseEvent *e)
{
    if (e->button() == Qt::LeftButton) {
        mousePressed_ = false;
        e->accept();
    }
}

void ThSphereGLWidget::wheelEvent(QWheelEvent *e)
{
    const float steps = static_cast<float>(e->angleDelta().y()) / 120.0f;
    zoom_ *= std::pow(1.15f, steps);
    zoom_ = std::max(0.1f, std::min(10.0f, zoom_));
    update();
    e->accept();
}

// ============================================================
// Sphere mesh builder
// ============================================================

void ThSphereGLWidget::buildSphere(const std::vector<float> &data,
                                    int nTheta, int nPhi)
{
    if (nTheta < 2 || nPhi < 1 || data.empty()) {
        idxCount_ = 0;
        return;
    }

    // [MODIFIED 2026-05-25] コントラスト計算: autoContrast or 手動
    float vmin, vmax;
    if (autoContrast_) {
        vmin = 0.0f;
        vmax = *std::max_element(data.begin(), data.end());
    } else {
        vmin = contrastMin_;
        vmax = contrastMax_;
    }
    const float range = (vmax > vmin) ? (vmax - vmin) : 1.0f;

    // --- 頂点データ構築 (stride: pos3 + color3 = 6 float/vertex) ---
    const int nVerts = nTheta * nPhi;
    std::vector<float> vdata;
    vdata.reserve(static_cast<std::size_t>(nVerts * 6));

    for (int ith = 0; ith < nTheta; ++ith)
    {
        const float theta = static_cast<float>(M_PI) * ith / (nTheta - 1);
        const float st = std::sin(theta);
        const float ct = std::cos(theta);

        for (int iph = 0; iph < nPhi; ++iph)
        {
            const float phi = 2.0f * static_cast<float>(M_PI) * iph / nPhi;
            const float cp = std::cos(phi);
            const float sp = std::sin(phi);

            // [MODIFIED 2026-05-25] コントラスト正規化
            const float raw = data[static_cast<std::size_t>(ith * nPhi + iph)];
            const float t = std::max(0.0f, std::min(1.0f, (raw - vmin) / range));

            // [MODIFIED 2026-05-25] RenderMode: RadialSphere=変形球, ColoredSphere=単位球
            //const float r = t;  // 旧: RadialSphere のみ
            const float r = (renderMode_ == ThRenderMode::RadialSphere) ? t : 1.0f;

            // 位置
            vdata.push_back(r * st * cp);
            vdata.push_back(r * st * sp);
            vdata.push_back(r * ct);

            // [MODIFIED 2026-05-25] カラーマップ適用
            //const QVector3D col = rainbow(t);  // 旧: Rainbow のみ
            const QVector3D col = applyColorMap(t, colorMap_);
            vdata.push_back(col.x());
            vdata.push_back(col.y());
            vdata.push_back(col.z());
        }
    }

    // --- インデックスデータ構築 ---
    const int nTri = (nTheta - 1) * nPhi * 2;
    std::vector<unsigned int> idata;
    idata.reserve(static_cast<std::size_t>(nTri * 3));

    for (int ith = 0; ith < nTheta - 1; ++ith)
    {
        for (int iph = 0; iph < nPhi; ++iph)
        {
            const int iph1 = (iph + 1) % nPhi;
            const unsigned int v00 = static_cast<unsigned int>(ith       * nPhi + iph);
            const unsigned int v10 = static_cast<unsigned int>((ith + 1) * nPhi + iph);
            const unsigned int v01 = static_cast<unsigned int>(ith       * nPhi + iph1);
            const unsigned int v11 = static_cast<unsigned int>((ith + 1) * nPhi + iph1);

            // 三角形 1
            idata.push_back(v00);
            idata.push_back(v10);
            idata.push_back(v01);
            // 三角形 2
            idata.push_back(v10);
            idata.push_back(v11);
            idata.push_back(v01);
        }
    }

    idxCount_ = static_cast<int>(idata.size());

    // --- GPU 転送 ---
    vao_.bind();

    vbo_.bind();
    vbo_.allocate(vdata.data(),
                  static_cast<int>(vdata.size() * sizeof(float)));

    ibo_.bind();
    ibo_.allocate(idata.data(),
                  static_cast<int>(idata.size() * sizeof(unsigned int)));

    // 頂点属性設定 (location=0: pos, location=1: color)
    const int stride = 6 * static_cast<int>(sizeof(float));
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, stride,
                          reinterpret_cast<const void*>(0));
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, stride,
                          reinterpret_cast<const void*>(3 * sizeof(float)));

    vao_.release();
}

// ============================================================
// [MODIFIED 2026-05-25] Axis geometry builder
// L=1.3, cone_radius=0.04, cone_height=0.12, N_seg=16
// Layout: [0, axisLineVtx_): GL_LINES (6 vtx, 3 axes)
//         [axisLineVtx_, +axisConeVtx_): GL_TRIANGLES cones
// ============================================================

void ThSphereGLWidget::buildAxisGeometry()
{
    const float L            = 1.3f;
    const float CONE_RADIUS  = 0.04f;
    const float CONE_HEIGHT  = 0.12f;
    const int   N_SEG        = 16;

    // 軸色: X=赤, Y=緑, Z=青
    const float axisColors[3][3] = {
        {1.0f, 0.0f, 0.0f},  // X
        {0.0f, 1.0f, 0.0f},  // Y
        {0.0f, 0.0f, 1.0f}   // Z
    };

    // 各軸方向 (正側 tip方向)
    const float axisDirs[3][3] = {
        {1.0f, 0.0f, 0.0f},  // X
        {0.0f, 1.0f, 0.0f},  // Y
        {0.0f, 0.0f, 1.0f}   // Z
    };

    std::vector<float> vdata;
    // lines: 6 vtx × 6 float
    // cones: 3軸 × N_SEG三角形 × 3頂点 × 6 float
    vdata.reserve(static_cast<std::size_t>((6 + 3 * N_SEG * 3) * 6));

    // ---- Lines ----
    for (int a = 0; a < 3; ++a) {
        const float *col = axisColors[a];
        const float *dir = axisDirs[a];
        // 負側 → 正側
        vdata.push_back(-L * dir[0]); vdata.push_back(-L * dir[1]); vdata.push_back(-L * dir[2]);
        vdata.push_back(col[0]); vdata.push_back(col[1]); vdata.push_back(col[2]);
        vdata.push_back( L * dir[0]); vdata.push_back( L * dir[1]); vdata.push_back( L * dir[2]);
        vdata.push_back(col[0]); vdata.push_back(col[1]); vdata.push_back(col[2]);
    }
    axisLineVtx_ = 6;  // 3軸 × 2頂点

    // ---- Cones ----
    // 各軸: tip = L*dir, base_center = (L - CONE_HEIGHT)*dir
    // 横方向基底は軸に垂直な2方向
    for (int a = 0; a < 3; ++a) {
        const float *col = axisColors[a];
        const float *dir = axisDirs[a];

        // tip
        const float tipx = L * dir[0], tipy = L * dir[1], tipz = L * dir[2];
        // base center
        const float bcx = (L - CONE_HEIGHT) * dir[0];
        const float bcy = (L - CONE_HEIGHT) * dir[1];
        const float bcz = (L - CONE_HEIGHT) * dir[2];

        // 横方向基底 (dir と直交する2ベクトル)
        float u[3], v[3];
        if (a == 0) {         // X軸: 横はY, Z
            u[0]=0; u[1]=1; u[2]=0;
            v[0]=0; v[1]=0; v[2]=1;
        } else if (a == 1) {  // Y軸: 横はZ, X
            u[0]=0; u[1]=0; u[2]=1;
            v[0]=1; v[1]=0; v[2]=0;
        } else {              // Z軸: 横はX, Y
            u[0]=1; u[1]=0; u[2]=0;
            v[0]=0; v[1]=1; v[2]=0;
        }

        for (int s = 0; s < N_SEG; ++s) {
            const float a0 = 2.0f * static_cast<float>(M_PI) * s       / N_SEG;
            const float a1 = 2.0f * static_cast<float>(M_PI) * (s + 1) / N_SEG;
            const float c0 = std::cos(a0), s0 = std::sin(a0);
            const float c1 = std::cos(a1), s1 = std::sin(a1);

            // base ring vertices
            const float bx0 = bcx + CONE_RADIUS*(c0*u[0]+s0*v[0]);
            const float by0 = bcy + CONE_RADIUS*(c0*u[1]+s0*v[1]);
            const float bz0 = bcz + CONE_RADIUS*(c0*u[2]+s0*v[2]);
            const float bx1 = bcx + CONE_RADIUS*(c1*u[0]+s1*v[0]);
            const float by1 = bcy + CONE_RADIUS*(c1*u[1]+s1*v[1]);
            const float bz1 = bcz + CONE_RADIUS*(c1*u[2]+s1*v[2]);

            // 三角形: tip → base0 → base1
            vdata.push_back(tipx); vdata.push_back(tipy); vdata.push_back(tipz);
            vdata.push_back(col[0]); vdata.push_back(col[1]); vdata.push_back(col[2]);
            vdata.push_back(bx0);  vdata.push_back(by0);  vdata.push_back(bz0);
            vdata.push_back(col[0]); vdata.push_back(col[1]); vdata.push_back(col[2]);
            vdata.push_back(bx1);  vdata.push_back(by1);  vdata.push_back(bz1);
            vdata.push_back(col[0]); vdata.push_back(col[1]); vdata.push_back(col[2]);
        }
    }
    axisConeVtx_ = 3 * N_SEG * 3;  // 3軸 × N_SEG三角形 × 3頂点

    // GPU 転送
    axisVao_.bind();
    axisVbo_.bind();
    axisVbo_.allocate(vdata.data(), static_cast<int>(vdata.size() * sizeof(float)));

    const int stride = 6 * static_cast<int>(sizeof(float));
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, stride,
                          reinterpret_cast<const void*>(0));
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, stride,
                          reinterpret_cast<const void*>(3 * sizeof(float)));
    axisVao_.release();
}

// ============================================================
// [MODIFIED 2026-05-25] makePerp: dir に垂直な2基底を返す
// ============================================================

void ThSphereGLWidget::makePerp(const float dir[3], float u[3], float v[3])
{
    // 参照ベクトル: dir に平行でない方向を選ぶ
    float ref[3] = {0.0f, 0.0f, 1.0f};
    if (std::abs(dir[2]) > 0.9f) { ref[0]=1.0f; ref[2]=0.0f; }

    // u = dir × ref, 正規化
    u[0] = dir[1]*ref[2] - dir[2]*ref[1];
    u[1] = dir[2]*ref[0] - dir[0]*ref[2];
    u[2] = dir[0]*ref[1] - dir[1]*ref[0];
    float len = std::sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]);
    if (len > 1e-6f) { u[0]/=len; u[1]/=len; u[2]/=len; }

    // v = dir × u
    v[0] = dir[1]*u[2] - dir[2]*u[1];
    v[1] = dir[2]*u[0] - dir[0]*u[2];
    v[2] = dir[0]*u[1] - dir[1]*u[0];
}

// ============================================================
// [MODIFIED 2026-05-25] buildPolGeometry: 光軸と E 場矢印を構築
//   光軸 (k̂):  黄色実線, ±KAXIS_L
//   E 場矢印:  黄色両矢印, ±EVEC_L, コーン付き (showEField のときのみ)
// ============================================================

void ThSphereGLWidget::buildPolGeometry(
    float kx, float ky, float kz,
    float ex, float ey, float ez,
    bool showEField)
{
    //k を正規化
    float klen = std::sqrt(kx*kx + ky*ky + kz*kz);
    if(klen < 1e-6f) { polLineVtx_ = 0; polConeVtx_ = 0; return; }
    kx /= klen; ky /= klen; kz /= klen;
    //e を正規化 ---
    float elen = std::sqrt(ex*ex + ey*ey + ez*ez);
    bool hasE = (showEField && elen > 1e-6f);
    if(hasE){ ex /= elen; ey /= elen; ez /= elen; }

    const float YELLOW[3] = {1.0f, 1.0f, 0.0f};
    const float KAXIS_L   = 1.6f;   // 光軸線の半長
    const float EVEC_L    = 0.6f;  // E場矢印の半長 (tip まで)
    const float CONE_R    = 0.045f;
    const float CONE_H    = 0.12f;
    const int   N_SEG     = 12;
    std::vector<float> vdata;
    const int stride = 6;

    // ---- 光軸線: 2頂点 (GL_LINES) ----
    auto pushVtx = [&](float px, float py, float pz) {
        vdata.push_back(px); vdata.push_back(py); vdata.push_back(pz);
        vdata.push_back(YELLOW[0]); vdata.push_back(YELLOW[1]); vdata.push_back(YELLOW[2]);
    };
    pushVtx(-KAXIS_L*kx, -KAXIS_L*ky, -KAXIS_L*kz);
    pushVtx( KAXIS_L*kx,  KAXIS_L*ky,  KAXIS_L*kz);
    polLineVtx_ = 2;

    //E場矢印の中心を -k 方向にオフセット
    // 偏光ベクトルは光が到達する前の空間（入射側）に配置することで、
    // 光電子放出分布と矢印が重ならず視認性が向上する。
    const float KOFFSET = 1.2f;
    const float cx = hasE ? -KOFFSET * kx : 0.0f;
    const float cy = hasE ? -KOFFSET * ky : 0.0f;
    const float cz = hasE ? -KOFFSET * kz : 0.0f;
    //E場矢印ライン (showEField 時)
    if(hasE){
        pushVtx(cx - EVEC_L*ex, cy - EVEC_L*ey, cz - EVEC_L*ez);
        pushVtx(cx + EVEC_L*ex, cy + EVEC_L*ey, cz + EVEC_L*ez);
        polLineVtx_ = 4;
    }

    // ---- コーン (showEField 時のみ) ----
    polConeVtx_ = 0;
    if (hasE) {
        float eu[3], ev[3];
        const float eDir[3] = {ex, ey, ez};
        makePerp(eDir, eu, ev);

        // 両端 ±EVEC_L にコーンを追加
        for(int sign=-1; sign<=1; sign+=2){
            // tip はシャフト外端, base は内側
            const float tipx = cx + sign * EVEC_L * ex;
            const float tipy = cy + sign * EVEC_L * ey;
            const float tipz = cz + sign * EVEC_L * ez;
            const float bcx  = cx + sign * (EVEC_L - CONE_H) * ex;
            const float bcy  = cy + sign * (EVEC_L - CONE_H) * ey;
            const float bcz  = cz + sign * (EVEC_L - CONE_H) * ez;
            for (int s = 0; s < N_SEG; ++s) {
                const float a0 = 2.0f * static_cast<float>(M_PI) * s       / N_SEG;
                const float a1 = 2.0f * static_cast<float>(M_PI) * (s + 1) / N_SEG;
                const float c0 = std::cos(a0), s0 = std::sin(a0);
                const float c1 = std::cos(a1), s1 = std::sin(a1);
                const float bx0 = bcx + CONE_R*(c0*eu[0]+s0*ev[0]);
                const float by0 = bcy + CONE_R*(c0*eu[1]+s0*ev[1]);
                const float bz0 = bcz + CONE_R*(c0*eu[2]+s0*ev[2]);
                const float bx1 = bcx + CONE_R*(c1*eu[0]+s1*ev[0]);
                const float by1 = bcy + CONE_R*(c1*eu[1]+s1*ev[1]);
                const float bz1 = bcz + CONE_R*(c1*eu[2]+s1*ev[2]);
                // tip → base0 → base1
                pushVtx(tipx, tipy, tipz);
                pushVtx(bx0,  by0,  bz0);
                pushVtx(bx1,  by1,  bz1);
            }
        }
        polConeVtx_ = 2 * N_SEG * 3;
    }

    // ---- GPU 転送 ----
    polVao_.bind();
    polVbo_.bind();
    polVbo_.allocate(vdata.data(), static_cast<int>(vdata.size() * sizeof(float)));
    const int strd = stride * static_cast<int>(sizeof(float));
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, strd, reinterpret_cast<const void*>(0));
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, strd, reinterpret_cast<const void*>(3*sizeof(float)));
    polVao_.release();
}

// ============================================================
// [MODIFIED 2026-05-25] Color map dispatcher
// ============================================================

QVector3D ThSphereGLWidget::applyColorMap(float t, ThColorMap cm)
{
    t = std::max(0.0f, std::min(1.0f, t));
    switch (cm) {
        case ThColorMap::Rainbow:
            return rainbow(t);
        case ThColorMap::Grayscale:
            return QVector3D(t, t, t);
        case ThColorMap::BlueWhiteRed:
            if (t < 0.5f) {
                const float f = t * 2.0f;  // 0→1
                return QVector3D(f, f, 1.0f);  // blue→white
            } else {
                const float f = (t - 0.5f) * 2.0f;  // 0→1
                return QVector3D(1.0f, 1.0f - f, 1.0f - f);  // white→red
            }
        case ThColorMap::Hot:
            if (t < 0.333f) {
                return QVector3D(t * 3.0f, 0.0f, 0.0f);  // black→red
            } else if (t < 0.667f) {
                return QVector3D(1.0f, (t - 0.333f) * 3.0f, 0.0f);  // red→yellow
            } else {
                return QVector3D(1.0f, 1.0f, (t - 0.667f) * 3.0f);  // yellow→white
            }
        case ThColorMap::GreenYellow:
            return QVector3D(t, std::min(1.0f, 2.0f * t), 0.0f);
        default:
            return rainbow(t);
    }
}

// ============================================================
// Rainbow colormap
// ============================================================

QVector3D ThSphereGLWidget::rainbow(float t)
{
    t = std::max(0.0f, std::min(1.0f, t));

    float r, g, b;
    if (t < 0.25f) {
        r = 0.0f;
        g = 4.0f * t;
        b = 1.0f;
    } else if (t < 0.50f) {
        r = 0.0f;
        g = 1.0f;
        b = 1.0f - 4.0f * (t - 0.25f);
    } else if (t < 0.75f) {
        r = 4.0f * (t - 0.50f);
        g = 1.0f;
        b = 0.0f;
    } else {
        r = 1.0f;
        g = 1.0f - 4.0f * (t - 0.75f);
        b = 0.0f;
    }
    return QVector3D(r, g, b);
}
