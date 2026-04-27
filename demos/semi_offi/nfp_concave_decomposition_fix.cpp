#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstring>   // for memcpy if needed

using namespace std;

#define likely(x)   __builtin_expect(!!(x), 1)
#define unlikely(x) __builtin_expect(!!(x), 0)

// ==========================================
// 1. 极速潮汐 I/O (33.5MB 内存一波流)
// ==========================================
constexpr int MAX_Q = 50005;
constexpr double MIN_CELL_SIZE = 0.04;
constexpr double EPS = 1e-9;

alignas(64) double queriesX[MAX_Q];
alignas(64) double queriesY[MAX_Q];

char outBuf[1 << 25];
char* outPtr = outBuf;

inline double readDouble() {
    double f = 1.0; int ch = getchar();
    while (ch < '0' || ch > '9') { if (ch == EOF) return 0; if (ch == '-') f = -1.0; ch = getchar(); }
    uint64_t int_part = 0;
    while (ch >= '0' && ch <= '9') { int_part = int_part * 10 + (ch & 15); ch = getchar(); }
    if (ch == '.') {
        uint64_t frac_part = 0; double div = 1.0; ch = getchar();
        while (ch >= '0' && ch <= '9') { frac_part = frac_part * 10 + (ch & 15); div *= 10.0; ch = getchar(); }
        return f * (int_part + frac_part / div);
    }
    return f * int_part;
}

inline void skipOK() {
    int ch;
    while ((ch = getchar()) != 'O' && ch != EOF);
    while ((ch = getchar()) != 'K' && ch != EOF);
}

inline void writeDouble5(double v) {
    if (v < 0) { *outPtr++ = '-'; v = -v; }
    uint64_t val = (uint64_t)(v * 100000.0 + 0.5);
    uint32_t int_part = val / 100000, frac_part = val % 100000;
    if (int_part == 0) { *outPtr++ = '0'; }
    else {
        char temp[12]; int t_idx = 0;
        while (int_part > 0) { temp[t_idx++] = (int_part % 10) | 48; int_part /= 10; }
        while (t_idx > 0) *outPtr++ = temp[--t_idx];
    }
    *outPtr++ = '.';
    outPtr[4] = (frac_part % 10) | 48; frac_part /= 10;
    outPtr[3] = (frac_part % 10) | 48; frac_part /= 10;
    outPtr[2] = (frac_part % 10) | 48; frac_part /= 10;
    outPtr[1] = (frac_part % 10) | 48; frac_part /= 10;
    outPtr[0] = (frac_part) | 48;
    outPtr += 5;
}

inline void pushZero() {
    *outPtr++ = '0'; *outPtr++ = '.'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = ' ';
    *outPtr++ = '0'; *outPtr++ = '.'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '\n';
}

// ==========================================
// 2. 16轴真神底座
// ==========================================
alignas(64) const double ax_px[16] = {1, 0, 1, 1, 2, 2, 1, 1, 3, 3, 1, 1, 3, 3, 2, 2};
alignas(64) const double ax_py[16] = {0, 1, 1, -1, 1, -1, 2, -2, 1, -1, 3, -3, 2, -2, 3, -3};

alignas(64) const double ax_sq_inv[16] = {
    1.0, 1.0, 0.5, 0.5, 0.2, 0.2, 0.2, 0.2,
    0.1, 0.1, 0.1, 0.1, 0.0769230769230769, 0.0769230769230769, 0.0769230769230769, 0.0769230769230769
};

alignas(64) const double ax_inv_norm[16] = {
    1.0, 1.0, 0.7071067811865475, 0.7071067811865475, 0.4472135954999579, 0.4472135954999579,
    0.4472135954999579, 0.4472135954999579, 0.3162277660168379, 0.3162277660168379,
    0.3162277660168379, 0.3162277660168379, 0.2773500981126146, 0.2773500981126146,
    0.2773500981126146, 0.2773500981126146
};

// ==========================================
// 3. 凹多边形凸分解 + NFP并集 数据结构
// ==========================================
struct Rect {
    double x1, y1, x2, y2;
};

struct Interval {
    double l, r;
    bool operator<(const Interval& o) const { return l < o.l; }
};

struct SubNFP {
    alignas(64) double min[16];
    alignas(64) double max[16];
};

vector<SubNFP> subNFPs;
vector<Interval> unionIntervals[16];
double globalNfpMin[16];
double globalNfpMax[16];
alignas(64) double cx[16], cy[16], px[16], py[16];

// === 新增：真外边界数据结构 ===
struct BoundarySeg {
    double x1, y1, x2, y2;   // 线段端点
    double nx, ny;           // 单位外法向
};
vector<Rect> nfpRects;                     // 所有子 NFP 矩形
vector<BoundarySeg> outerBoundary;         // 合并后的外边界线段

// ==========================================
// 4. 几何辅助函数
// ==========================================
inline bool pointInPolygon(double x, double y, const vector<pair<double,double>>& poly) {
    bool inside = false;
    int n = (int)poly.size();
    for (int i = 0, j = n - 1; i < n; j = i++) {
        double xi = poly[i].first, yi = poly[i].second;
        double xj = poly[j].first, yj = poly[j].second;
        if (((yi > y) != (yj > y)) && (x < (xj - xi) * (y - yi) / (yj - yi + 1e-15) + xi))
            inside = !inside;
    }
    return inside;
}

inline int orient(double ax, double ay, double bx, double by, double cx, double cy) {
    double val = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
    if (fabs(val) < 1e-12) return 0;
    return val > 0 ? 1 : -1;
}

inline bool segmentsIntersect(double a1x, double a1y, double a2x, double a2y,
                              double b1x, double b1y, double b2x, double b2y) {
    int o1 = orient(a1x, a1y, a2x, a2y, b1x, b1y);
    int o2 = orient(a1x, a1y, a2x, a2y, b2x, b2y);
    int o3 = orient(b1x, b1y, b2x, b2y, a1x, a1y);
    int o4 = orient(b1x, b1y, b2x, b2y, a2x, a2y);
    return (o1 != o2 && o3 != o4);
}

inline bool rectIntersectsPolygon(const Rect& r, const vector<pair<double,double>>& poly) {
    double rx[4] = {r.x1, r.x2, r.x2, r.x1};
    double ry[4] = {r.y1, r.y1, r.y2, r.y2};
    int n = (int)poly.size();
    for (int i = 0; i < 4; ++i) {
        double x1 = rx[i], y1 = ry[i];
        double x2 = rx[(i + 1) & 3], y2 = ry[(i + 1) & 3];
        for (int j = 0; j < n; ++j) {
            double px1 = poly[j].first, py1 = poly[j].second;
            double px2 = poly[(j + 1) % n].first, py2 = poly[(j + 1) % n].second;
            if (segmentsIntersect(x1, y1, x2, y2, px1, py1, px2, py2)) return true;
        }
    }
    return false;
}

inline bool rectInsidePolygon(const Rect& r, const vector<pair<double,double>>& poly) {
    double cx = (r.x1 + r.x2) * 0.5;
    double cy = (r.y1 + r.y2) * 0.5;
    if (!pointInPolygon(cx, cy, poly)) return false;
    return !rectIntersectsPolygon(r, poly);
}

inline bool rectOutsidePolygon(const Rect& r, const vector<pair<double,double>>& poly) {
    double cx = (r.x1 + r.x2) * 0.5;
    double cy = (r.y1 + r.y2) * 0.5;
    if (pointInPolygon(cx, cy, poly)) return false;
    return !rectIntersectsPolygon(r, poly);
}

void subdivide(const Rect& r, const vector<pair<double,double>>& poly,
               vector<Rect>& result, double min_cell) {
    if (rectInsidePolygon(r, poly)) {
        result.push_back(r);
        return;
    }
    if (rectOutsidePolygon(r, poly)) return;

    double w = r.x2 - r.x1;
    double h = r.y2 - r.y1;
    if (w <= min_cell && h <= min_cell) {
        result.push_back(r);
        return;
    }

    double mx = (r.x1 + r.x2) * 0.5;
    double my = (r.y1 + r.y2) * 0.5;
    Rect subs[4] = {
        {r.x1, r.y1, mx, my},
        {mx, r.y1, r.x2, my},
        {mx, my, r.x2, r.y2},
        {r.x1, my, mx, r.y2}
    };
    for (int i = 0; i < 4; ++i) {
        if (subs[i].x2 - subs[i].x1 > EPS && subs[i].y2 - subs[i].y1 > EPS)
            subdivide(subs[i], poly, result, min_cell);
    }
}

inline bool canMergeH(const Rect& a, const Rect& b) {
    if (fabs((a.y2 - a.y1) - (b.y2 - b.y1)) > EPS) return false;
    if (fabs(a.y1 - b.y1) > EPS || fabs(a.y2 - b.y2) > EPS) return false;
    if (fabs(a.x2 - b.x1) > EPS) return false;
    return true;
}

inline bool canMergeV(const Rect& a, const Rect& b) {
    if (fabs((a.x2 - a.x1) - (b.x2 - b.x1)) > EPS) return false;
    if (fabs(a.x1 - b.x1) > EPS || fabs(a.x2 - b.x2) > EPS) return false;
    if (fabs(a.y2 - b.y1) > EPS) return false;
    return true;
}

vector<Rect> mergeRectangles(vector<Rect> rects) {
    if (rects.size() <= 1) return rects;

    sort(rects.begin(), rects.end(), [](const Rect& a, const Rect& b) {
        if (fabs(a.x1 - b.x1) > EPS) return a.x1 < b.x1;
        if (fabs(a.y1 - b.y1) > EPS) return a.y1 < b.y1;
        if (fabs(a.x2 - b.x2) > EPS) return a.x2 < b.x2;
        return a.y2 < b.y2;
    });
    rects.erase(unique(rects.begin(), rects.end(), [](const Rect& a, const Rect& b) {
        return fabs(a.x1 - b.x1) < EPS && fabs(a.y1 - b.y1) < EPS &&
               fabs(a.x2 - b.x2) < EPS && fabs(a.y2 - b.y2) < EPS;
    }), rects.end());

    bool changed = true;
    int iter = 0;
    while (changed && iter < 10) {
        changed = false;
        // 水平合并
        sort(rects.begin(), rects.end(), [](const Rect& a, const Rect& b) {
            if (fabs(a.y1 - b.y1) > EPS) return a.y1 < b.y1;
            if (fabs(a.y2 - b.y2) > EPS) return a.y2 < b.y2;
            return a.x1 < b.x1;
        });
        vector<Rect> merged;
        for (size_t i = 0; i < rects.size(); ) {
            Rect cur = rects[i];
            size_t j = i + 1;
            while (j < rects.size() && canMergeH(cur, rects[j])) {
                cur.x2 = rects[j].x2;
                changed = true;
                ++j;
            }
            merged.push_back(cur);
            i = j;
        }
        // 垂直合并
        sort(merged.begin(), merged.end(), [](const Rect& a, const Rect& b) {
            if (fabs(a.x1 - b.x1) > EPS) return a.x1 < b.x1;
            if (fabs(a.x2 - b.x2) > EPS) return a.x2 < b.x2;
            return a.y1 < b.y1;
        });
        rects.clear();
        for (size_t i = 0; i < merged.size(); ) {
            Rect cur = merged[i];
            size_t j = i + 1;
            while (j < merged.size() && canMergeV(cur, merged[j])) {
                cur.y2 = merged[j].y2;
                changed = true;
                ++j;
            }
            rects.push_back(cur);
            i = j;
        }
        ++iter;
    }
    return rects;
}

vector<Rect> decomposePolygon(const vector<pair<double,double>>& poly, double min_cell) {
    double minx = 1e18, miny = 1e18, maxx = -1e18, maxy = -1e18;
    for (auto& p : poly) {
        minx = min(minx, p.first);
        miny = min(miny, p.second);
        maxx = max(maxx, p.first);
        maxy = max(maxy, p.second);
    }
    vector<Rect> raw;
    subdivide({minx, miny, maxx, maxy}, poly, raw, min_cell);
    return mergeRectangles(raw);
}

inline bool isConcave(const vector<pair<double,double>>& poly) {
    int n = (int)poly.size();
    if (n < 4) return false;
    double area = 0;
    for (int i = 0, j = n - 1; i < n; j = i++) {
        area += poly[j].first * poly[i].second - poly[i].first * poly[j].second;
    }
    int s = area > 0 ? 1 : -s;
    for (int i = 0; i < n; ++i) {
        double x1 = poly[i].first, y1 = poly[i].second;
        double x2 = poly[(i + 1) % n].first, y2 = poly[(i + 1) % n].second;
        double x3 = poly[(i + 2) % n].first, y3 = poly[(i + 2) % n].second;
        double cross = (x2 - x1) * (y3 - y2) - (y2 - y1) * (x3 - x2);
        if (cross * s < -EPS) return true;
    }
    return false;
}

// ==========================================
// 新增：提取矩形并集真外边界
// ==========================================
void buildOuterBoundary() {
    struct RawEdge {
        double x1, y1, x2, y2;
        double nx, ny;
        bool isVert;  // true 垂直, false 水平
    };
    vector<RawEdge> rawEdges;
    const double EPS_EDGE = 1e-8;
    const double DELTA = 1e-6;  // 用于检测是否在其他矩形内部

    // 遍历每个矩形，收集所有四条边，检查是否为外边界
    for (auto& r : nfpRects) {
        double xmin = r.x1, ymin = r.y1, xmax = r.x2, ymax = r.y2;
        // 左边 (法向 (-1,0))
        double mx = xmin, my = (ymin + ymax) * 0.5;
        bool outside = true;
        for (auto& r2 : nfpRects) {
            if (&r == &r2) continue;
            if (r2.x1 - EPS_EDGE <= mx && r2.x2 + EPS_EDGE >= mx - DELTA &&
                r2.y1 - EPS_EDGE < my && r2.y2 + EPS_EDGE > my) {
                outside = false; break;
            }
        }
        if (outside) rawEdges.push_back({xmin, ymin, xmin, ymax, -1.0, 0.0, true});

        // 右边 (法向 (1,0))
        mx = xmax; my = (ymin + ymax) * 0.5;
        outside = true;
        for (auto& r2 : nfpRects) {
            if (&r == &r2) continue;
            if (r2.x1 - EPS_EDGE <= mx + DELTA && r2.x2 + EPS_EDGE >= mx &&
                r2.y1 - EPS_EDGE < my && r2.y2 + EPS_EDGE > my) {
                outside = false; break;
            }
        }
        if (outside) rawEdges.push_back({xmax, ymin, xmax, ymax, 1.0, 0.0, true});

        // 下边 (法向 (0,-1))
        mx = (xmin + xmax) * 0.5; my = ymin;
        outside = true;
        for (auto& r2 : nfpRects) {
            if (&r == &r2) continue;
            if (r2.y1 - EPS_EDGE <= my && r2.y2 + EPS_EDGE >= my - DELTA &&
                r2.x1 - EPS_EDGE < mx && r2.x2 + EPS_EDGE > mx) {
                outside = false; break;
            }
        }
        if (outside) rawEdges.push_back({xmin, ymin, xmax, ymin, 0.0, -1.0, false});

        // 上边 (法向 (0,1))
        mx = (xmin + xmax) * 0.5; my = ymax;
        outside = true;
        for (auto& r2 : nfpRects) {
            if (&r == &r2) continue;
            if (r2.y1 - EPS_EDGE <= my + DELTA && r2.y2 + EPS_EDGE >= my &&
                r2.x1 - EPS_EDGE < mx && r2.x2 + EPS_EDGE > mx) {
                outside = false; break;
            }
        }
        if (outside) rawEdges.push_back({xmin, ymax, xmax, ymax, 0.0, 1.0, false});
    }

    // 合并垂直边
    sort(rawEdges.begin(), rawEdges.end(), [](const RawEdge& a, const RawEdge& b) {
        if (!a.isVert && !b.isVert) return false; // will be handled later
        if (a.isVert != b.isVert) return a.isVert; // vertical first
        if (fabs(a.x1 - b.x1) > EPS) return a.x1 < b.x1;
        if (a.nx != b.nx) return a.nx < b.nx;
        return a.y1 < b.y1;
    });

    outerBoundary.clear();
    for (size_t i = 0; i < rawEdges.size() && rawEdges[i].isVert; ) {
        double x = rawEdges[i].x1;
        double nx = rawEdges[i].nx, ny = rawEdges[i].ny;
        double cy1 = rawEdges[i].y1, cy2 = rawEdges[i].y2;
        size_t j = i + 1;
        while (j < rawEdges.size() && rawEdges[j].isVert &&
               fabs(rawEdges[j].x1 - x) < EPS &&
               fabs(rawEdges[j].nx - nx) < EPS && fabs(rawEdges[j].ny - ny) < EPS) {
            if (rawEdges[j].y1 <= cy2 + EPS) {
                cy2 = max(cy2, rawEdges[j].y2);
            } else {
                outerBoundary.push_back({x, cy1, x, cy2, nx, ny});
                cy1 = rawEdges[j].y1;
                cy2 = rawEdges[j].y2;
            }
            ++j;
        }
        outerBoundary.push_back({x, cy1, x, cy2, nx, ny});
        i = j;
    }

    // 处理水平边
    vector<RawEdge> horizEdges;
    for (auto& e : rawEdges) if (!e.isVert) horizEdges.push_back(e);
    sort(horizEdges.begin(), horizEdges.end(), [](const RawEdge& a, const RawEdge& b) {
        if (fabs(a.y1 - b.y1) > EPS) return a.y1 < b.y1;
        if (a.ny != b.ny) return a.ny < b.ny;
        return a.x1 < b.x1;
    });

    for (size_t i = 0; i < horizEdges.size(); ) {
        double y = horizEdges[i].y1;
        double nx = horizEdges[i].nx, ny = horizEdges[i].ny;
        double cx1 = horizEdges[i].x1, cx2 = horizEdges[i].x2;
        size_t j = i + 1;
        while (j < horizEdges.size() && fabs(horizEdges[j].y1 - y) < EPS &&
               fabs(horizEdges[j].nx - nx) < EPS && fabs(horizEdges[j].ny - ny) < EPS) {
            if (horizEdges[j].x1 <= cx2 + EPS) {
                cx2 = max(cx2, horizEdges[j].x2);
            } else {
                outerBoundary.push_back({cx1, y, cx2, y, nx, ny});
                cx1 = horizEdges[j].x1;
                cx2 = horizEdges[j].x2;
            }
            ++j;
        }
        outerBoundary.push_back({cx1, y, cx2, y, nx, ny});
        i = j;
    }
}

// ==========================================
// 5. 主函数
// ==========================================
int main() {
    int nA = (int)readDouble(), nB = (int)readDouble();
    if (nA == 0) return 0;

    vector<pair<double,double>> polyA(nA), polyB(nB);
    for (int i = 0; i < nA; ++i) { polyA[i] = {readDouble(), readDouble()}; }
    for (int i = 0; i < nB; ++i) { polyB[i] = {readDouble(), readDouble()}; }
    skipOK();

    bool concaveA = isConcave(polyA);
    bool concaveB = isConcave(polyB);
    bool useDecomp = concaveA || concaveB;

    if (!useDecomp) {
        // ===== 精确凸NFP路径 =====
        double minA[16], maxA[16], minB[16], maxB[16];
        for (int a = 0; a < 16; ++a) {
            minA[a] = 1e18; maxA[a] = -1e18;
            minB[a] = 1e18; maxB[a] = -1e18;
        }
        for (auto& p : polyA) {
            for (int a = 0; a < 16; ++a) {
                double v = p.first * ax_px[a] + p.second * ax_py[a];
                if (v < minA[a]) minA[a] = v;
                if (v > maxA[a]) maxA[a] = v;
            }
        }
        for (auto& p : polyB) {
            for (int a = 0; a < 16; ++a) {
                double v = p.first * ax_px[a] + p.second * ax_py[a];
                if (v < minB[a]) minB[a] = v;
                if (v > maxB[a]) maxB[a] = v;
            }
        }
        subNFPs.resize(1);
        for (int a = 0; a < 16; ++a) {
            subNFPs[0].min[a] = globalNfpMin[a] = minA[a] - maxB[a];
            subNFPs[0].max[a] = globalNfpMax[a] = maxA[a] - minB[a];
        }
    } else {
        // ===== 凹多边形分解路径 =====
        vector<vector<pair<double,double>>> subAs, subBs;

        if (concaveA) {
            auto rects = decomposePolygon(polyA, MIN_CELL_SIZE);
            for (auto& r : rects)
                subAs.push_back({{r.x1,r.y1},{r.x2,r.y1},{r.x2,r.y2},{r.x1,r.y2}});
        } else {
            subAs.push_back(polyA);
        }

        if (concaveB) {
            auto rects = decomposePolygon(polyB, MIN_CELL_SIZE);
            for (auto& r : rects)
                subBs.push_back({{r.x1,r.y1},{r.x2,r.y1},{r.x2,r.y2},{r.x1,r.y2}});
        } else {
            subBs.push_back(polyB);
        }

        subNFPs.clear();
        nfpRects.clear();

        for (auto& sa : subAs) {
            // 计算sa的包围盒
            double sax1 = 1e18, say1 = 1e18, sax2 = -1e18, say2 = -1e18;
            for (auto& v : sa) {
                sax1 = min(sax1, v.first); sax2 = max(sax2, v.first);
                say1 = min(say1, v.second); say2 = max(say2, v.second);
            }
            for (auto& sb : subBs) {
                double sbx1 = 1e18, sby1 = 1e18, sbx2 = -1e18, sby2 = -1e18;
                for (auto& v : sb) {
                    sbx1 = min(sbx1, v.first); sbx2 = max(sbx2, v.first);
                    sby1 = min(sby1, v.second); sby2 = max(sby2, v.second);
                }
                // 计算子NFP矩形: A - B
                Rect nfpRect;
                nfpRect.x1 = sax1 - sbx2;
                nfpRect.y1 = say1 - sby2;
                nfpRect.x2 = sax2 - sbx1;
                nfpRect.y2 = say2 - sby1;
                nfpRects.push_back(nfpRect);

                // 同时构建16轴子NFP区间（用于全局粗筛等，可保留）
                double minA_sub[16], maxA_sub[16];
                for (int a = 0; a < 16; ++a) { minA_sub[a] = 1e18; maxA_sub[a] = -1e18; }
                for (auto& v : sa) {
                    for (int a = 0; a < 16; ++a) {
                        double p = v.first * ax_px[a] + v.second * ax_py[a];
                        if (p < minA_sub[a]) minA_sub[a] = p;
                        if (p > maxA_sub[a]) maxA_sub[a] = p;
                    }
                }
                double minB_sub[16], maxB_sub[16];
                for (int a = 0; a < 16; ++a) { minB_sub[a] = 1e18; maxB_sub[a] = -1e18; }
                for (auto& v : sb) {
                    for (int a = 0; a < 16; ++a) {
                        double p = v.first * ax_px[a] + v.second * ax_py[a];
                        if (p < minB_sub[a]) minB_sub[a] = p;
                        if (p > maxB_sub[a]) maxB_sub[a] = p;
                    }
                }
                SubNFP sub;
                for (int a = 0; a < 16; ++a) {
                    sub.min[a] = minA_sub[a] - maxB_sub[a];
                    sub.max[a] = maxA_sub[a] - minB_sub[a];
                }
                subNFPs.push_back(sub);
            }
        }

        // 提取真外边界
        buildOuterBoundary();

        // 构建全局AABB（基于矩形并集）
        double globx1 = 1e18, globy1 = 1e18, globx2 = -1e18, globy2 = -1e18;
        for (auto& r : nfpRects) {
            globx1 = min(globx1, r.x1); globx2 = max(globx2, r.x2);
            globy1 = min(globy1, r.y1); globy2 = max(globy2, r.y2);
        }
        globalNfpMin[0] = globx1; globalNfpMax[0] = globx2;
        globalNfpMin[1] = globy1; globalNfpMax[1] = globy2;
        // 其他轴保留粗筛区间（仍用区间并集），但碰撞检测将用矩形判定替代
        for (int a = 2; a < 16; ++a) {
            vector<Interval> segs;
            for (auto& nfp : subNFPs) segs.push_back({nfp.min[a], nfp.max[a]});
            sort(segs.begin(), segs.end());
            vector<Interval> merged;
            for (auto& s : segs) {
                if (merged.empty() || s.l > merged.back().r + EPS) {
                    merged.push_back(s);
                } else {
                    if (s.r > merged.back().r) merged.back().r = s.r;
                }
            }
            unionIntervals[a] = merged;
            globalNfpMin[a] = merged.empty() ? 1e18 : merged.front().l;
            globalNfpMax[a] = merged.empty() ? -1e18 : merged.back().r;
        }
    }

    // PAD 与方向向量预计算
    const double PAD = 4e-7;
    for (int a = 0; a < 16; ++a) {
        cx[a] = ax_sq_inv[a] * ax_px[a];
        cy[a] = ax_sq_inv[a] * ax_py[a];
        px[a] = PAD * ax_inv_norm[a] * ax_px[a];
        py[a] = PAD * ax_inv_norm[a] * ax_py[a];
    }

    fputs("OK\n", stdout);
    fflush(stdout);

    int m = (int)readDouble();
    for (int i = 0; i < m; ++i) {
        queriesX[i] = readDouble();
        queriesY[i] = readDouble();
    }
    skipOK();

    char m_buf[16];
    int m_len = sprintf(m_buf, "%d\n", m);
    for (int i = 0; i < m_len; ++i) *outPtr++ = m_buf[i];

    bool singleNFP = (subNFPs.size() == 1);

    for (int i = 0; i < m; ++i) {
        double qx = queriesX[i];
        double qy = queriesY[i];

        // 全局AABB拦截
        if (qx < globalNfpMin[0] || qx > globalNfpMax[0] ||
            qy < globalNfpMin[1] || qy > globalNfpMax[1]) {
            pushZero();
            continue;
        }

        bool outside = false;
        #pragma GCC unroll 14
        for (int a = 2; a < 16; ++a) {
            double qu = qx * ax_px[a] + qy * ax_py[a];
            if (qu < globalNfpMin[a] || qu > globalNfpMax[a]) {
                outside = true;
                break;
            }
        }

        if (likely(outside)) {
            pushZero();
        } else {
            // 精确验证与分离
            if (singleNFP) {
                // 凸多边形，原方法
                double min_d = 1e18;
                int best_a = 0;
                double best_d_val = 0;
                int best_sign = 0;
                #pragma GCC unroll 16
                for (int a = 0; a < 16; ++a) {
                    double qu = qx * ax_px[a] + qy * ax_py[a];
                    double d_min = qu - subNFPs[0].min[a];
                    double d_max = subNFPs[0].max[a] - qu;
                    if (d_min < d_max) {
                        double dist = d_min * ax_inv_norm[a];
                        if (dist < min_d) {
                            min_d = dist; best_a = a; best_sign = -1; best_d_val = d_min;
                        }
                    } else {
                        double dist = d_max * ax_inv_norm[a];
                        if (dist < min_d) {
                            min_d = dist; best_a = a; best_sign = 1; best_d_val = d_max;
                        }
                    }
                }
                if (min_d >= 1e17) {
                    pushZero();
                } else {
                    double outX = best_sign * (best_d_val * cx[best_a] + px[best_a]);
                    double outY = best_sign * (best_d_val * cy[best_a] + py[best_a]);
                    writeDouble5(outX); *outPtr++ = ' ';
                    writeDouble5(outY); *outPtr++ = '\n';
                }
            } else {
                // 凹多边形：矩形精确碰撞检测 + 外边界推出
                bool inAny = false;
                for (auto& r : nfpRects) {
                    if (qx >= r.x1 - EPS && qx <= r.x2 + EPS &&
                        qy >= r.y1 - EPS && qy <= r.y2 + EPS) {
                        inAny = true;
                        break;
                    }
                }
                if (!inAny) {
                    pushZero();
                    continue;
                }

                // 计算最小分离向量（点到外边界线段最近点）
                double min_dist_sq = 1e18;
                double best_vx = 0.0, best_vy = 0.0;
                for (auto& seg : outerBoundary) {
                    double dx = seg.x2 - seg.x1;
                    double dy = seg.y2 - seg.y1;
                    double len2 = dx*dx + dy*dy;
                    double t = ((qx - seg.x1)*dx + (qy - seg.y1)*dy) / (len2 + 1e-15);
                    if (t < 0.0) t = 0.0;
                    if (t > 1.0) t = 1.0;
                    double cx_seg = seg.x1 + t*dx;
                    double cy_seg = seg.y1 + t*dy;
                    double vx = cx_seg - qx;
                    double vy = cy_seg - qy;
                    double d2 = vx*vx + vy*vy;
                    if (d2 < min_dist_sq) {
                        min_dist_sq = d2;
                        best_vx = vx;
                        best_vy = vy;
                    }
                }
                // 如果还在边界上（距离小于EPS）返回零向量
                if (min_dist_sq < EPS) {
                    pushZero();
                } else {
                    // 加入微小平移，保证分离
                    double len_out = sqrt(min_dist_sq);
                    if (len_out > EPS) {
                        best_vx += (best_vx > 0 ? PAD : -PAD);
                        best_vy += (best_vy > 0 ? PAD : -PAD);
                    }
                    writeDouble5(best_vx); *outPtr++ = ' ';
                    writeDouble5(best_vy); *outPtr++ = '\n';
                }
            }
        }
    }

    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);
    return 0;
}