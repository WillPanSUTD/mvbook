// 第 19 章 ROI 生成与位置补正（真实样图：Smart3「ROI 校正示例方案」）
// 样图：发光圆环 + 一个弧形凸耳（tab）的同一刚性零件，在 7 张图中平移/旋转。
// 流程：每张图定位零件位姿（圆环中心 = 平移原点；中心→凸耳方向 = 旋转角）
//   → 以基准图(001)的位姿定义一个套在凸耳上的检测 ROI
//   → Generate2DAlignMatrix 由 (基准位姿, 当前位姿) 求补正矩阵（注意角度取负，见下文）
//   → AlignROI 把检测 ROI 搬到当前位姿，验证 ROI 始终罩住凸耳
//   → 报告每张图的恢复平移/旋转与对齐残差；对照「回转整幅图像」的做法
#pragma warning(disable : 4828)   // SDK 头文件 GBK 编码，cl /utf-8 下抑制 C4828
#include "SciData.h"
#include "SciAxisTransform.h"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

static const double PI = 3.14159265358979323846;
static const int BRIGHT = 100;        // 发光区阈值（背景近黑 <30，发光环/凸耳 >200）

// ---------- 几何小工具 ----------
static double dist2D(double x0, double y0, double x1, double y1) {
    return std::sqrt((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0));
}

// Kasa 圆拟合：点集 -> (cx,cy,r)
static bool fitCircle(const std::vector<double>& xs, const std::vector<double>& ys,
                      double* cx, double* cy, double* r) {
    const size_t n = xs.size();
    if (n < 3) return false;
    double Sx=0,Sy=0,Sxx=0,Syy=0,Sxy=0,Sxz=0,Syz=0,Sz=0;
    for (size_t i=0;i<n;i++){ double x=xs[i],y=ys[i],z=x*x+y*y;
        Sx+=x; Sy+=y; Sxx+=x*x; Syy+=y*y; Sxy+=x*y; Sxz+=x*z; Syz+=y*z; Sz+=z; }
    double N=(double)n;
    // 解正规方程 [Sxx Sxy Sx; Sxy Syy Sy; Sx Sy N] [a;b;c] = [Sxz;Syz;Sz]
    double a11=Sxx,a12=Sxy,a13=Sx, a21=Sxy,a22=Syy,a23=Sy, a31=Sx,a32=Sy,a33=N;
    double b1=Sxz,b2=Syz,b3=Sz;
    double det=a11*(a22*a33-a23*a32)-a12*(a21*a33-a23*a31)+a13*(a21*a32-a22*a31);
    if (std::fabs(det)<1e-9) return false;
    double A=(b1*(a22*a33-a23*a32)-a12*(b2*a33-a23*b3)+a13*(b2*a32-a22*b3))/det;
    double B=(a11*(b2*a33-a23*b3)-b1*(a21*a33-a23*a31)+a13*(a21*b3-b2*a31))/det;
    double C=(a11*(a22*b3-b2*a32)-a12*(a21*b3-b2*a31)+b1*(a21*a32-a22*a31))/det;
    *cx=A/2; *cy=B/2; *r=std::sqrt(C+(*cx)*(*cx)+(*cy)*(*cy));
    return true;
}

// ---------- 绘制 ----------
static void drawCross(std::vector<unsigned char>& buf, int W, int H, double x, double y, int len, unsigned char v) {
    const int cx=(int)(x+0.5), cy=(int)(y+0.5);
    for (int d=-len; d<=len; ++d) {
        if (cx+d>=0&&cx+d<W&&cy>=0&&cy<H) buf[cy*W+cx+d]=v;
        if (cy+d>=0&&cy+d<H&&cx>=0&&cx<W) buf[(cy+d)*W+cx]=v;
    }
}
static void drawCircleOutline(std::vector<unsigned char>& buf, int W, int H,
                              double cx, double cy, double r, unsigned char v) {
    const int x0=(int)std::floor(cx-r-2), x1=(int)std::ceil(cx+r+2);
    const int y0=(int)std::floor(cy-r-2), y1=(int)std::ceil(cy+r+2);
    for (int y=y0;y<=y1;++y) for (int x=x0;x<=x1;++x) {
        if (x<0||x>=W||y<0||y>=H) continue;
        double d=std::sqrt((x-cx)*(x-cx)+(y-cy)*(y-cy));
        if (std::fabs(d-r)<=0.7) buf[y*W+x]=v;
    }
}
static void drawLine(std::vector<unsigned char>& buf, int W, int H,
                     double x0, double y0, double x1, double y1, unsigned char v) {
    double dx=x1-x0, dy=y1-y0; int steps=(int)(std::max(std::fabs(dx),std::fabs(dy))+1);
    for (int i=0;i<=steps;i++){ double t=(double)i/steps; int x=(int)(x0+t*dx+0.5), y=(int)(y0+t*dy+0.5);
        if (x>=0&&x<W&&y>=0&&y<H) buf[y*W+x]=v; }
}
static bool saveBuf(const std::vector<unsigned char>& buf, int W, int H, const char* name) {
    std::vector<unsigned char> tmp(buf);
    SciImage img(tmp.data(), W, H, W, 1, SCI_IMAGE_8U);  // (data, step=W, rows=H, cols=W)
    char path[512];
    std::snprintf(path, sizeof(path), "..\\..\\figures\\roi_and_fixturing\\%s.png", name);
    if (!img.SaveImage(path)) { std::printf("save %s failed\n", name); return false; }
    return true;
}

// ---------- 位姿 ----------
struct Pose {
    double cx, cy;     // 圆环中心（平移原点）—— SDK EllipseLocator
    double deg;        // 中心 -> 凸耳方向（y 向下像素坐标 atan2），即旋转角
    double tabx, taby; // 凸耳质心（图像坐标）
    double innerR;     // 内孔半径（一致性核对）
};

// 定位：圆环中心(EllipseLocator) + 凸耳方向(径向亮带质心)
static bool locate(SciImage& img, const char* tag, Pose* p) {
    int W=img.Width(), H=img.Height(), step=img.Step();
    unsigned char* d=img.ImageData();

    // (a) 亮区质心作粗中心
    long cnt=0; double sx=0, sy=0;
    for (int y=0;y<H;++y) for (int x=0;x<W;++x)
        if (d[y*step+x]>=BRIGHT){ cnt++; sx+=x; sy+=y; }
    if (cnt<500){ std::printf("[%s] too few bright px=%ld\n",tag,cnt); return false; }
    double bcx=sx/cnt, bcy=sy/cnt;

    // (b) 手动径向求内孔边缘点 + Kasa 圆拟合（确定性，作粗中心精化与 SDK 交叉核对）
    double cx=bcx, cy=bcy;
    std::vector<double> ex, ey;
    for (int iter=0; iter<3; ++iter) {
        ex.clear(); ey.clear();
        for (int a=0;a<360;a++){
            double ang=a*PI/180.0, dx=std::cos(ang), dy=std::sin(ang);
            int prev=0; double found=-1;
            for (double r=15;r<120;r+=0.5){
                int xx=(int)(cx+dx*r+0.5), yy=(int)(cy+dy*r+0.5);
                if (xx<0||xx>=W||yy<0||yy>=H) break;
                int v=d[yy*step+xx];
                if (prev<BRIGHT && v>=BRIGHT){ found=r; break; }
                prev=v;
            }
            if (found>0){ ex.push_back(cx+dx*found); ey.push_back(cy+dy*found); }
        }
        double fcx,fcy,fr;
        if (!fitCircle(ex,ey,&fcx,&fcy,&fr)){ std::printf("[%s] inner circle fit failed\n",tag); return false; }
        cx=fcx; cy=fcy; p->innerR=fr;
    }
    // 位姿原点 = 内孔圆心（确定性 Kasa 拟合）。
    // 备注：曾试 SciSvEllipseLocator 拟合该圆，但它在本样图上选边不稳定——
    // 001/006 返回 123501012，002-005 锁到外环边(r≈87)而非内孔(r≈74)、中心偏约 24px，
    // 跨图不一致会污染相对位姿；故改用径向边缘点 + 圆拟合，innerR 全图稳定为 74.0。
    p->cx=cx; p->cy=cy;

    // (d) 凸耳方向：亮像素中半径 [innerR+60 .. 210] 的质心相对中心的角度
    long tc=0; double tsx=0, tsy=0; double rlo=p->innerR+60.0, rhi=210.0;
    for (int y=0;y<H;++y) for (int x=0;x<W;++x)
        if (d[y*step+x]>=BRIGHT){
            double r=dist2D(x,y,p->cx,p->cy);
            if (r>=rlo && r<=rhi){ tc++; tsx+=x; tsy+=y; }
        }
    if (tc<100){ std::printf("[%s] too few tab px=%ld\n",tag,tc); return false; }
    p->tabx=tsx/tc; p->taby=tsy/tc;
    p->deg=std::atan2(p->taby-p->cy, p->tabx-p->cx)*180.0/PI;
    std::printf("[%s] pose: center=(%.2f,%.2f) tabAngle=%.3f deg  tab=(%.2f,%.2f) R=%.2f innerR=%.2f\n",
        tag, p->cx, p->cy, p->deg, p->tabx, p->taby, dist2D(p->tabx,p->taby,p->cx,p->cy), p->innerR);
    return true;
}

// 读 3x3 SciMatrix -> double[9]（行优先）
static void readMatrix3(SciMatrix& M, double m[9]) {
    for (int r=0;r<3;++r) for (int c=0;c<3;++c){ SciVar v; M.Select(r,c,&v); m[r*3+c]=v.D(); }
}
// 载入图像 -> 灰度缓冲 + SciImage
static bool load(const char* name, SciImage* img, std::vector<unsigned char>* buf, int* W, int* H) {
    char path[256]; std::snprintf(path,sizeof(path),"sample\\%s.jpg",name);
    if (!img->ReadImage(path)){ std::printf("read %s FAIL\n",name); return false; }
    *W=img->Width(); *H=img->Height(); int step=img->Step();
    buf->assign((size_t)(*W)*(*H), 0);
    unsigned char* d=img->ImageData();
    for (int y=0;y<*H;++y) for (int x=0;x<*W;++x) (*buf)[y*(*W)+x]=d[y*step+x];
    return true;
}
// ROI 内亮像素覆盖率（圆 ROI）—— 检测 ROI 是否罩住凸耳的可观测量
static double brightFrac(const std::vector<unsigned char>& buf, int W, int H,
                         double cx, double cy, double r) {
    long inside=0, bright=0;
    int x0=(int)(cx-r), x1=(int)(cx+r), y0=(int)(cy-r), y1=(int)(cy+r);
    for (int y=y0;y<=y1;++y) for (int x=x0;x<=x1;++x){
        if (x<0||x>=W||y<0||y>=H) continue;
        if (dist2D(x,y,cx,cy)<=r){ inside++; if (buf[y*W+x]>=BRIGHT) bright++; }
    }
    return inside? (double)bright/inside : 0.0;
}

int main() {
    const char* names[7]={"001","002","003","004","005","006","007"};
    // ---- 1) 全部 7 张图各定位一次 ----
    Pose pose[7]; SciImage img[7]; std::vector<unsigned char> buf[7]; int W=0,H=0;
    for (int i=0;i<7;i++){
        int w,h; if (!load(names[i], &img[i], &buf[i], &w, &h)) return 1; W=w; H=h;
        if (!locate(img[i], names[i], &pose[i])) return 1;
    }
    std::printf("\n");

    // ---- 2) 基准位姿 = 001；定义检测 ROI（套在 001 凸耳上的圆） ----
    const int REF=0;
    const double INSP_R=46.0;
    SciROI inspROI; SciPoint inspCenter(pose[REF].tabx, pose[REF].taby);
    inspROI.GenCircle(inspCenter, (float)INSP_R);
    std::printf("REF=001 center=(%.2f,%.2f) angle=%.3f  inspection ROI: circle@(%.2f,%.2f) r=%.1f\n\n",
        pose[REF].cx, pose[REF].cy, pose[REF].deg, pose[REF].tabx, pose[REF].taby, INSP_R);

    // 基准场景图：圆环中心十字 + 中心->凸耳连线 + 检测 ROI
    {
        auto vis=buf[REF];
        drawCross(vis,W,H,pose[REF].cx,pose[REF].cy,7,255);
        drawLine(vis,W,H,pose[REF].cx,pose[REF].cy,pose[REF].tabx,pose[REF].taby,200);
        drawCircleOutline(vis,W,H,pose[REF].tabx,pose[REF].taby,INSP_R,255);
        if (!saveBuf(vis,W,H,"scene_ref")) return 2;
    }

    SCIMV::SciAxisTransform xform;
    // 用于图示的「当前」样图：002（平移+约 +90° 旋转），对照 007（约 -90°）
    const int MOVED=1;  // 002

    // ---- 3) 对每张图求补正矩阵、变换 ROI、报告平移/旋转/残差 ----
    std::printf("img |  recovered translation  | dRot(deg) | ROI->tab residual | brightFrac fixed/unfixed\n");
    std::printf("----+--------------------------+-----------+-------------------+-------------------------\n");
    double maxResidual=0; int worst=0;
    for (int i=0;i<7;i++){
        // 角度符号坑：Generate2DAlignMatrix 取视觉逆时针为正 = y 向下像素 atan2 的负值
        SciMatrix M;
        SciPoint refPt(pose[REF].cx,pose[REF].cy), curPt(pose[i].cx,pose[i].cy);
        long rc=xform.Generate2DAlignMatrix(refPt, curPt,
            (float)(-pose[REF].deg), (float)(-pose[i].deg), &M);
        if (rc!=0){ std::printf("[%s] Generate2DAlignMatrix rc=%ld\n",names[i],rc); return 1; }
        double m[9]; readMatrix3(M,m);

        // 手算刚体矩阵交叉核对：p_cur = R(dRot)*(p_ref - refC) + curC
        double dRot=pose[i].deg-pose[REF].deg;
        while (dRot>180) dRot-=360; while (dRot<=-180) dRot+=360;
        {
            double dd=dRot*PI/180.0, c=std::cos(dd), s=std::sin(dd);
            double tx=pose[i].cx-(c*pose[REF].cx - s*pose[REF].cy);
            double ty=pose[i].cy-(s*pose[REF].cx + c*pose[REF].cy);
            double mm[9]={c,-s,tx, s,c,ty, 0,0,1};
            double maxd=0; for (int k=0;k<9;k++) maxd=std::fmax(maxd,std::fabs(m[k]-mm[k]));
            if (maxd>1e-3) std::printf("[%s] WARN SDK vs manual matrix maxdiff=%.5f\n",names[i],maxd);
        }

        // 变换检测 ROI
        SciROI fixedROI; rc=xform.AlignROI(inspROI,M,&fixedROI);
        if (rc!=0){ std::printf("[%s] AlignROI rc=%ld\n",names[i],rc); return 1; }
        SciPoint fc; double fr=0;
        if (!fixedROI.GetCircle(&fc,&fr)){ std::printf("[%s] fixed ROI not circle\n",names[i]); return 1; }

        // 残差：补正后 ROI 中心 vs 当前图独立测得的凸耳质心
        double residual=dist2D(fc.x,fc.y,pose[i].tabx,pose[i].taby);
        if (residual>maxResidual){ maxResidual=residual; worst=i; }
        // 检测量：当前图上 补正ROI / 未补正(原 REF 位置)ROI 的亮像素覆盖率
        double ffix=brightFrac(buf[i],W,H,fc.x,fc.y,INSP_R);
        double funf=brightFrac(buf[i],W,H,pose[REF].tabx,pose[REF].taby,INSP_R);
        double tx=pose[i].cx-pose[REF].cx, ty=pose[i].cy-pose[REF].cy;
        std::printf("%s | (%+8.2f,%+8.2f) px |  %+7.2f  |     %6.3f px    |   %.3f / %.3f\n",
            names[i], tx, ty, dRot, residual, ffix, funf);

        // 图示：MOVED(002) 上画 未补正/补正 ROI；并存「当前场景」定位图
        if (i==MOVED){
            { auto vis=buf[i]; drawCross(vis,W,H,pose[i].cx,pose[i].cy,7,255);
              drawLine(vis,W,H,pose[i].cx,pose[i].cy,pose[i].tabx,pose[i].taby,200);
              saveBuf(vis,W,H,"scene_moved"); }
            { auto vis=buf[i]; // 未补正：ROI 留在 REF 的凸耳位置
              drawCircleOutline(vis,W,H,pose[REF].tabx,pose[REF].taby,INSP_R,255);
              drawCross(vis,W,H,pose[REF].tabx,pose[REF].taby,7,255);
              saveBuf(vis,W,H,"roi_unfixed"); }
            { auto vis=buf[i]; // 补正：ROI 跟随凸耳
              drawCircleOutline(vis,W,H,fc.x,fc.y,fr,255);
              drawCross(vis,W,H,fc.x,fc.y,7,255);
              saveBuf(vis,W,H,"roi_fixed"); }

            // TransformPointAndAngle 自检：基准中心应映射到当前中心
            SciPoint chk; double chkDeg=0;
            rc=xform.TransformPointAndAngle(refPt,M,(float)(-pose[REF].deg),&chk,&chkDeg);
            std::printf("[%s] TransformPointAndAngle(center) rc=%ld -> (%.3f,%.3f) residual=%.4f px\n",
                names[i], rc, chk.x, chk.y, dist2D(chk.x,chk.y,pose[i].cx,pose[i].cy));

            // ---- 4) 对照：把当前图按补正矩阵逆映射回基准位姿，用原 ROI 测量 ----
            std::vector<unsigned char> unrot((size_t)W*H,0);
            for (int y=0;y<H;++y) for (int x=0;x<W;++x){
                double sx=m[0]*x+m[1]*y+m[2], sy=m[3]*x+m[4]*y+m[5];
                int x0=(int)std::floor(sx), y0=(int)std::floor(sy);
                if (x0<0||x0+1>=W||y0<0||y0+1>=H) continue;
                double fx=sx-x0, fy=sy-y0;
                double v=buf[i][y0*W+x0]*(1-fx)*(1-fy)+buf[i][y0*W+x0+1]*fx*(1-fy)
                        +buf[i][(y0+1)*W+x0]*(1-fx)*fy+buf[i][(y0+1)*W+x0+1]*fx*fy;
                unrot[y*W+x]=(unsigned char)(v+0.5);
            }
            double fracWarp=brightFrac(unrot,W,H,pose[REF].tabx,pose[REF].taby,INSP_R);
            std::printf("[%s] rotate-image route: original ROI brightFrac on unwarped=%.3f "
                "(vs fixed-ROI %.3f); image route costs one full-frame resample\n",
                names[i], fracWarp, ffix);
            auto vis=unrot;
            drawCircleOutline(vis,W,H,pose[REF].tabx,pose[REF].taby,INSP_R,255);
            drawCross(vis,W,H,pose[REF].tabx,pose[REF].taby,7,255);
            saveBuf(vis,W,H,"scene_unrotated");
        }
    }
    std::printf("\nCH19 OK: 7 real images located; worst ROI->tab residual=%.3f px (img %s); "
        "fixturing makes the tab-inspection ROI track the part across translation+rotation.\n",
        maxResidual, names[worst]);
    return 0;
}
