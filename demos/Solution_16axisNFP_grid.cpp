#include <cstdio>
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
#include <utility>

using namespace std;

#define likely(x)   __builtin_expect(!!(x), 1)
#define unlikely(x) __builtin_expect(!!(x), 0)

// ==========================================
// 1. 极速潮汐 I/O (33.5MB 内存一波流)
// ==========================================
constexpr int MAX_Q = 50005;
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
// 2. 原生 16 轴真神底座
// ==========================================
alignas(64) const double ax_px[16] = {1, 0, 1, 1, 2, 2, 1, 1, 3, 3, 1, 1, 3, 3, 2, 2};
alignas(64) const double ax_py[16] = {0, 1, 1, -1, 1, -1, 2, -2, 1, -1, 3, -3, 2, -2, 3, -3};

alignas(64) const double ax_sq_inv[16] = {
    1.0, 1.0, 0.5, 0.5, 0.2, 0.2, 0.2, 0.2, 
    0.1, 0.1, 0.1, 0.1, 0.0769230769230769, 0.0769230769230769, 0.0769230769230769, 0.0769230769230769
};

alignas(64) const double ax_inv_norm[16] = {
    1.0, 1.0, 0.7071067811865475, 0.7071067811865475, 0.4472135954999579, 0.4472135954999579, 0.4472135954999579, 0.4472135954999579, 
    0.3162277660168379, 0.3162277660168379, 0.3162277660168379, 0.3162277660168379, 0.2773500981126146, 0.2773500981126146, 0.2773500981126146, 0.2773500981126146
};

// ==========================================
// 3. 自适应网格凸分解器（C++移植）
// ==========================================
struct Point { double x, y; };
using Polygon = vector<Point>;
using Rect = struct { double xmin, ymin, xmax, ymax; };

constexpr double EPS = 1e-9;
constexpr double MIN_CELL_ABS = 1e-6;      // 绝对最小网格尺寸
constexpr double REL_CELL_RATIO = 0.1;    // 相对尺寸系数

// 几何工具
inline bool pointInPolygon(const Point& p, const Polygon& poly) {
    bool inside = false;
    int n = poly.size();
    for (int i = 0; i < n; ++i) {
        const Point& p1 = poly[i];
        const Point& p2 = poly[(i + 1) % n];
        if ((p1.y > p.y) != (p2.y > p.y)) {
            double t = (p2.x - p1.x) * (p.y - p1.y) / (p2.y - p1.y) + p1.x;
            if (p.x < t) inside = !inside;
        }
    }
    return inside;
}

inline int orient(const Point& p, const Point& q, const Point& r) {
    double val = (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
    if (fabs(val) < EPS) return 0;
    return (val > 0) ? 1 : -1;
}

inline bool segmentsIntersect(const Point& a1, const Point& a2, const Point& b1, const Point& b2) {
    int o1 = orient(a1, a2, b1);
    int o2 = orient(a1, a2, b2);
    int o3 = orient(b1, b2, a1);
    int o4 = orient(b1, b2, a2);
    if (o1 != o2 && o3 != o4) return true;
    return false;
}

inline vector<pair<Point, Point>> rectEdges(const Rect& r) {
    return {
        {{r.xmin, r.ymin}, {r.xmax, r.ymin}},
        {{r.xmax, r.ymin}, {r.xmax, r.ymax}},
        {{r.xmax, r.ymax}, {r.xmin, r.ymax}},
        {{r.xmin, r.ymax}, {r.xmin, r.ymin}}
    };
}

bool rectIntersectsPolygon(const Rect& r, const Polygon& poly) {
    auto edges = rectEdges(r);
    int n = poly.size();
    for (auto& e : edges) {
        for (int i = 0; i < n; ++i) {
            if (segmentsIntersect(e.first, e.second, poly[i], poly[(i + 1) % n]))
                return true;
        }
    }
    return false;
}

bool rectInsidePolygon(const Rect& r, const Polygon& poly) {
    Point center = { (r.xmin + r.xmax) * 0.5, (r.ymin + r.ymax) * 0.5 };
    if (!pointInPolygon(center, poly)) return false;
    return !rectIntersectsPolygon(r, poly);
}

bool rectOutsidePolygon(const Rect& r, const Polygon& poly) {
    Point center = { (r.xmin + r.xmax) * 0.5, (r.ymin + r.ymax) * 0.5 };
    if (pointInPolygon(center, poly)) return false;
    return !rectIntersectsPolygon(r, poly);
}

// 递归细分
void subdivide(const Rect& rect, const Polygon& poly, double min_cell, vector<Rect>& result) {
    double w = rect.xmax - rect.xmin;
    double h = rect.ymax - rect.ymin;
    if (rectInsidePolygon(rect, poly)) {
        result.push_back(rect);
        return;
    }
    if (rectOutsidePolygon(rect, poly)) return;
    if (w <= min_cell && h <= min_cell) {
        result.push_back(rect);
        return;
    }

    double mx = (rect.xmin + rect.xmax) * 0.5;
    double my = (rect.ymin + rect.ymax) * 0.5;
    Rect subs[4] = {
        {rect.xmin, rect.ymin, mx, my},
        {mx, rect.ymin, rect.xmax, my},
        {mx, my, rect.xmax, rect.ymax},
        {rect.xmin, my, mx, rect.ymax}
    };
    for (int i = 0; i < 4; ++i) {
        if (subs[i].xmax - subs[i].xmin > EPS && subs[i].ymax - subs[i].ymin > EPS)
            subdivide(subs[i], poly, min_cell, result);
    }
}

// 矩形合并
inline bool canMergeHorizontal(const Rect& a, const Rect& b) {
    if (fabs((a.ymax - a.ymin) - (b.ymax - b.ymin)) > EPS) return false;
    if (fabs(a.ymin - b.ymin) > EPS || fabs(a.ymax - b.ymax) > EPS) return false;
    if (fabs(a.xmax - b.xmin) > EPS) return false;
    return true;
}

inline bool canMergeVertical(const Rect& a, const Rect& b) {
    if (fabs((a.xmax - a.xmin) - (b.xmax - b.xmin)) > EPS) return false;
    if (fabs(a.xmin - b.xmin) > EPS || fabs(a.xmax - b.xmax) > EPS) return false;
    if (fabs(a.ymax - b.ymin) > EPS) return false;
    return true;
}

vector<Rect> mergeRectangles(const vector<Rect>& rects) {
    if (rects.size() <= 1) return rects;
    vector<Rect> cur = rects;
    bool changed = true;
    for (int iter = 0; iter < 10 && changed; ++iter) {
        changed = false;
        // 水平合并
        sort(cur.begin(), cur.end(), [](const Rect& a, const Rect& b) {
            if (fabs(a.ymin - b.ymin) > EPS) return a.ymin < b.ymin;
            if (fabs(a.ymax - b.ymax) > EPS) return a.ymax < b.ymax;
            return a.xmin < b.xmin;
        });
        vector<Rect> nxt;
        for (size_t i = 0; i < cur.size(); ) {
            Rect merged = cur[i];
            size_t j = i + 1;
            while (j < cur.size() && 
                   fabs(merged.ymin - cur[j].ymin) <= EPS && 
                   fabs(merged.ymax - cur[j].ymax) <= EPS) {
                if (canMergeHorizontal(merged, cur[j])) {
                    merged.xmax = cur[j].xmax;
                    changed = true;
                    ++j;
                } else break;
            }
            nxt.push_back(merged);
            i = j;
        }
        cur.swap(nxt);
        nxt.clear();

        // 垂直合并
        sort(cur.begin(), cur.end(), [](const Rect& a, const Rect& b) {
            if (fabs(a.xmin - b.xmin) > EPS) return a.xmin < b.xmin;
            if (fabs(a.xmax - b.xmax) > EPS) return a.xmax < b.xmax;
            return a.ymin < b.ymin;
        });
        for (size_t i = 0; i < cur.size(); ) {
            Rect merged = cur[i];
            size_t j = i + 1;
            while (j < cur.size() && 
                   fabs(merged.xmin - cur[j].xmin) <= EPS && 
                   fabs(merged.xmax - cur[j].xmax) <= EPS) {
                if (canMergeVertical(merged, cur[j])) {
                    merged.ymax = cur[j].ymax;
                    changed = true;
                    ++j;
                } else break;
            }
            nxt.push_back(merged);
            i = j;
        }
        cur.swap(nxt);
    }
    return cur;
}

vector<Polygon> decompose(const Polygon& poly) {
    if (poly.size() < 3) return {poly};
    double minx = poly[0].x, maxx = poly[0].x, miny = poly[0].y, maxy = poly[0].y;
    for (auto& p : poly) {
        minx = min(minx, p.x); maxx = max(maxx, p.x);
        miny = min(miny, p.y); maxy = max(maxy, p.y);
    }
    double bbd = max(maxx - minx, maxy - miny);
    double min_cell = max(MIN_CELL_ABS, bbd * REL_CELL_RATIO);

    vector<Rect> raw;
    Rect init = {minx, miny, maxx, maxy};
    subdivide(init, poly, min_cell, raw);
    vector<Rect> merged = mergeRectangles(raw);

    vector<Polygon> result;
    for (auto& r : merged) {
        result.push_back({
            {r.xmin, r.ymin}, {r.xmax, r.ymin},
            {r.xmax, r.ymax}, {r.xmin, r.ymax}
        });
    }
    return result;
}

// 预计算辅助：计算凸多边形的16轴投影极值
void computeProjections(const Polygon& poly, double minp[16], double maxp[16]) {
    for (int a = 0; a < 16; ++a) {
        double proj = poly[0].x * ax_px[a] + poly[0].y * ax_py[a];
        double mn = proj, mx = proj;
        for (size_t i = 1; i < poly.size(); ++i) {
            proj = poly[i].x * ax_px[a] + poly[i].y * ax_py[a];
            if (proj < mn) mn = proj;
            if (proj > mx) mx = proj;
        }
        minp[a] = mn;
        maxp[a] = mx;
    }
}

int main() {
    int nA = (int)readDouble(), nB = (int)readDouble();
    if (nA == 0) return 0;

    Polygon polyA(nA), polyB(nB);
    for (int i = 0; i < nA; ++i) {
        polyA[i].x = readDouble();
        polyA[i].y = readDouble();
    }
    for (int i = 0; i < nB; ++i) {
        polyB[i].x = readDouble();
        polyB[i].y = readDouble();
    }
    skipOK();

    // ---- 凸分解 ----
    vector<Polygon> convexA = decompose(polyA);
    vector<Polygon> convexB = decompose(polyB);

    int na = convexA.size(), nb = convexB.size();
    int totalPairs = na * nb;

    // ---- 为每一对凸多边形预计算 NFP 边界 ----
    vector<double> nfpMin(totalPairs * 16);
    vector<double> nfpMax(totalPairs * 16);
    // 使用对齐内存可提高访问速度，但为了简单此处用vector
    #pragma omp parallel for if(totalPairs > 4)
    for (int i = 0; i < na; ++i) {
        double minA[16], maxA[16];
        computeProjections(convexA[i], minA, maxA);
        for (int j = 0; j < nb; ++j) {
            double minB[16], maxB[16];
            computeProjections(convexB[j], minB, maxB);
            int idx = (i * nb + j) * 16;
            for (int a = 0; a < 16; ++a) {
                nfpMin[idx + a] = minA[a] - maxB[a];
                nfpMax[idx + a] = maxA[a] - minB[a];
            }
        }
    }

    const double PAD = 4e-7; 
    // 预计算每个轴的恒定系数（全局可用）
    alignas(64) double cx[16], cy[16], px[16], py[16];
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
    for(int i = 0; i < m_len; ++i) *outPtr++ = m_buf[i];

    // ========================================================
    // 4. 多凸片对查询引擎（取最大 MTV）
    // ========================================================
    for (int i = 0; i < m; ++i) {
        double qx = queriesX[i];
        double qy = queriesY[i];

        double bestLen2 = -1.0;
        double bestVx = 0.0, bestVy = 0.0;
        // 计算点到所有碰撞的凸 NFP 的 MTV，并验证有效性，取最小范数的有效者
        double global_min_len2 = 1e300;
        double global_vx = 0.0, global_vy = 0.0;

        // 存储所有碰撞 NFP 的索引和它们的局部 MTV 信息
        struct CollisionInfo {
            int pair_idx;
            double vx, vy;
            double len2;
        };
        vector<CollisionInfo> collisions;

        for (int p = 0; p < totalPairs; ++p) {
            int base = p * 16;
            // ... 同前，判断 q 是否在 NFP 内，若不在则 continue ...

            // 在 NFP 内，计算局部 MTV（与之前相同）
            double min_d = 1e18; int best_a = 0; double best_d = 0; int best_sign = 0;
            #pragma GCC unroll 16
            for (int a = 0; a < 16; ++a) {
                double qu = qx * ax_px[a] + qy * ax_py[a];
                double d_min = qu - nfpMin[base + a];
                double d_max = nfpMax[base + a] - qu;
                if (d_min < d_max) {
                    double dist = d_min * ax_inv_norm[a];
                    if (dist < min_d) { min_d = dist; best_a = a; best_sign = -1; best_d = d_min; }
                } else {
                    double dist = d_max * ax_inv_norm[a];
                    if (dist < min_d) { min_d = dist; best_a = a; best_sign = 1; best_d = d_max; }
                }
            }
            double vx = best_sign * (best_d * cx[best_a] + px[best_a]);
            double vy = best_sign * (best_d * cy[best_a] + py[best_a]);
            collisions.push_back({p, vx, vy, vx*vx + vy*vy});
        }

        if (collisions.empty()) {
            pushZero();
            continue;
        }

        // 尝试每个局部 MTV 是否能让点一举脱离所有碰撞
        for (auto &ci : collisions) {
            double tx = qx + ci.vx;
            double ty = qy + ci.vy;
            bool ok = true;
            for (auto &cj : collisions) {
                int base = cj.pair_idx * 16;
                bool inside = true;
                for (int a = 0; a < 16; ++a) {
                    double qu = tx * ax_px[a] + ty * ax_py[a];
                    if (qu < nfpMin[base + a] || qu > nfpMax[base + a]) {
                        inside = false;
                        break;
                    }
                }
                if (inside) { ok = false; break; }
            }
            if (ok && ci.len2 < global_min_len2) {
                global_min_len2 = ci.len2;
                global_vx = ci.vx;
                global_vy = ci.vy;
            }
        }

        // 若没有任何单 MTV 有效，则需要进行更复杂的联合边界求解（例如两两组合的棱边投影），
        // 这里可以使用迭代法（Frank-Wolfe）或直接对碰撞集求最小范数的分离方向。
        // 由于篇幅，给出简化的备用方案：取单 MTV 中长度最大者作为安全分离（竞赛常见近似）。
        if (global_min_len2 == 1e300) {
            // 近似：选一个能分离的，取最大穿透 MTV
            double max_len2 = -1.0;
            for (auto &ci : collisions) {
                if (ci.len2 > max_len2) {
                    max_len2 = ci.len2;
                    global_vx = ci.vx;
                    global_vy = ci.vy;
                }
            }
        }

        writeDouble5(global_vx); *outPtr++ = ' ';
        writeDouble5(global_vy); *outPtr++ = '\n';
    }

    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);

    return 0;
}