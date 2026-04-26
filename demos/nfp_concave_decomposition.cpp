#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cmath>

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
    int s = area > 0 ? 1 : -1;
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
        for (auto& sa : subAs) {
            double sAMin[16], sAMax[16];
            for (int a = 0; a < 16; ++a) { sAMin[a] = 1e18; sAMax[a] = -1e18; }
            for (auto& v : sa) {
                for (int a = 0; a < 16; ++a) {
                    double p = v.first * ax_px[a] + v.second * ax_py[a];
                    if (p < sAMin[a]) sAMin[a] = p;
                    if (p > sAMax[a]) sAMax[a] = p;
                }
            }
            for (auto& sb : subBs) {
                double sBMin[16], sBMax[16];
                for (int a = 0; a < 16; ++a) { sBMin[a] = 1e18; sBMax[a] = -1e18; }
                for (auto& v : sb) {
                    for (int a = 0; a < 16; ++a) {
                        double p = v.first * ax_px[a] + v.second * ax_py[a];
                        if (p < sBMin[a]) sBMin[a] = p;
                        if (p > sBMax[a]) sBMax[a] = p;
                    }
                }
                SubNFP nfp;
                for (int a = 0; a < 16; ++a) {
                    nfp.min[a] = sAMin[a] - sBMax[a];
                    nfp.max[a] = sAMax[a] - sBMin[a];
                }
                subNFPs.push_back(nfp);
            }
        }

        // 构建16轴区间并集
        for (int a = 0; a < 16; ++a) {
            vector<Interval> segs;
            segs.reserve(subNFPs.size());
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

    // ==========================================
    // 6. O(N) 乘法腰斩查询引擎
    // ==========================================
    bool singleNFP = (subNFPs.size() == 1);

    for (int i = 0; i < m; ++i) {
        double qx = queriesX[i];
        double qy = queriesY[i];

        // 全局AABB拦截（并集最外层边界）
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
            // 精确验证：对于单NFP（凸）跳过；对于多NFP（凹并集）必须检验
            if (!singleNFP) {
                bool inAny = false;
                for (auto& nfp : subNFPs) {
                    if (qx < nfp.min[0] || qx > nfp.max[0] || qy < nfp.min[1] || qy > nfp.max[1]) continue;
                    bool inside = true;
                    #pragma GCC unroll 14
                    for (int a = 2; a < 16; ++a) {
                        double qu = qx * ax_px[a] + qy * ax_py[a];
                        if (qu < nfp.min[a] || qu > nfp.max[a]) { inside = false; break; }
                    }
                    if (inside) { inAny = true; break; }
                }
                if (!inAny) { pushZero(); continue; }
            }

            double min_d = 1e18;
            int best_a = 0;
            double best_d = 0;
            int best_sign = 0;

            if (singleNFP) {
                // 精确凸NFP：直接访问单区间
                #pragma GCC unroll 16
                for (int a = 0; a < 16; ++a) {
                    double qu = qx * ax_px[a] + qy * ax_py[a];
                    double d_min = qu - subNFPs[0].min[a];
                    double d_max = subNFPs[0].max[a] - qu;
                    if (d_min < d_max) {
                        double dist = d_min * ax_inv_norm[a];
                        if (dist < min_d) {
                            min_d = dist; best_a = a; best_sign = -1; best_d = d_min;
                        }
                    } else {
                        double dist = d_max * ax_inv_norm[a];
                        if (dist < min_d) {
                            min_d = dist; best_a = a; best_sign = 1; best_d = d_max;
                        }
                    }
                }
            } else {
                // 凹并集NFP：区间并集二分查找
                #pragma GCC unroll 16
                for (int a = 0; a < 16; ++a) {
                    double qu = qx * ax_px[a] + qy * ax_py[a];
                    const auto& vec = unionIntervals[a];
                    int lo = 0, hi = (int)vec.size() - 1;
                    int sign = 0;
                    double d = 1e18;
                    while (lo <= hi) {
                        int mid = (lo + hi) >> 1;
                        if (qu < vec[mid].l) hi = mid - 1;
                        else if (qu > vec[mid].r) lo = mid + 1;
                        else {
                            double dmin = qu - vec[mid].l;
                            double dmax = vec[mid].r - qu;
                            if (dmin < dmax) { sign = -1; d = dmin; }
                            else { sign = 1; d = dmax; }
                            break;
                        }
                    }
                    if (sign == 0) continue;
                    double dist = d * ax_inv_norm[a];
                    if (dist < min_d) {
                        min_d = dist; best_a = a; best_sign = sign; best_d = d;
                    }
                }
            }

            if (min_d >= 1e17) {
                pushZero();
            } else {
                double outX = best_sign * (best_d * cx[best_a] + px[best_a]);
                double outY = best_sign * (best_d * cy[best_a] + py[best_a]);
                writeDouble5(outX); *outPtr++ = ' ';
                writeDouble5(outY); *outPtr++ = '\n';
            }
        }
    }

    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);
    return 0;
}
