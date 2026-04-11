#pragma GCC optimize("O3,unroll-loops")
#include <bits/stdc++.h>
using namespace std;

using ld = double;

static const ld EPS  = 1e-9;
static const ld GEPS = 1e-8;
static const ld INF  = 1e100;

struct Point { ld x, y; };

struct Vec {
    ld x, y;
    Vec() {}
    Vec(ld _x, ld _y) : x(_x), y(_y) {}
    ld len2() const { return x * x + y * y; }
};

static inline Vec operator-(const Point& a, const Point& b) { return Vec(a.x - b.x, a.y - b.y); }
static inline Point operator+(const Point& a, const Vec& v) { return {a.x + v.x, a.y + v.y}; }
static inline Point operator-(const Point& a, const Vec& v) { return {a.x - v.x, a.y - v.y}; }
static inline Vec operator+(const Vec& a, const Vec& b) { return Vec(a.x + b.x, a.y + b.y); }
static inline Vec operator-(const Vec& a, const Vec& b) { return Vec(a.x - b.x, a.y - b.y); }
static inline Vec operator*(const Vec& a, ld k) { return Vec(a.x * k, a.y * k); }
static inline Vec operator/(const Vec& a, ld k) { return Vec(a.x / k, a.y / k); }

static inline ld dot(const Vec& a, const Vec& b) { return a.x * b.x + a.y * b.y; }
static inline ld cross(const Vec& a, const Vec& b) { return a.x * b.y - a.y * b.x; }
static inline ld cross(const Point& a, const Point& b, const Point& c) { return cross(b - a, c - a); }

struct AABB {
    ld minX, minY, maxX, maxY;
    bool contains(const Point& p) const {
        return p.x >= minX - GEPS && p.x <= maxX + GEPS &&
               p.y >= minY - GEPS && p.y <= maxY + GEPS;
    }
};

static inline bool samePoint(const Point& a, const Point& b) {
    return fabs(a.x - b.x) <= GEPS && fabs(a.y - b.y) <= GEPS;
}

static inline bool lexCmp(const Point& a, const Point& b) {
    if (fabs(a.x - b.x) > GEPS) return a.x < b.x;
    return a.y < b.y;
}

static inline ld polygonArea2(const vector<Point>& p) {
    int n = (int)p.size();
    ld s = 0;
    for (int i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        s += p[i].x * p[j].y - p[i].y * p[j].x;
    }
    return s;
}

static inline AABB getBox(const vector<Point>& poly) {
    AABB box{INF, INF, -INF, -INF};
    for (const auto& p : poly) {
        box.minX = min(box.minX, p.x);
        box.minY = min(box.minY, p.y);
        box.maxX = max(box.maxX, p.x);
        box.maxY = max(box.maxY, p.y);
    }
    return box;
}

// ============ 核心数学修复 1：真正的线段距离判定 ============
static inline ld dist2PointPoint(const Point& a, const Point& b) {
    return (a - b).len2();
}

static inline Point projectPointToSegment(const Point& p, const Point& a, const Point& b) {
    Vec ab = b - a;
    ld d2 = ab.len2();
    if (d2 <= EPS) return a;
    ld t = dot(p - a, ab) / d2;
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    return a + ab * t;
}

static inline ld dist2PointSegment(const Point& p, const Point& a, const Point& b) {
    return dist2PointPoint(p, projectPointToSegment(p, a, b));
}

// 抛弃有漏洞的面积判定，改用绝对距离 1e-6 (平方 1e-12)
static inline bool onSegment(const Point& p, const Point& a, const Point& b) {
    return dist2PointSegment(p, a, b) <= 1e-12; 
}
// ==============================================================

static inline ld dist2PointAABB(const Point& p, const AABB& box) {
    ld dx = 0, dy = 0;
    if (p.x < box.minX) dx = box.minX - p.x;
    else if (p.x > box.maxX) dx = p.x - box.maxX;

    if (p.y < box.minY) dy = box.minY - p.y;
    else if (p.y > box.maxY) dy = p.y - box.maxY;

    return dx * dx + dy * dy;
}

static bool segmentIntersectionPoint(const Point& a, const Point& b, const Point& c, const Point& d, Point& out) {
    Vec ab = b - a;
    Vec cd = d - c;
    ld den = cross(ab, cd);
    if (fabs(den) <= 1e-14) return false;
    Vec ac = c - a;
    ld t = cross(ac, cd) / den;
    ld u = cross(ac, ab) / den;
    if (t < -GEPS || t > 1 + GEPS || u < -GEPS || u > 1 + GEPS) return false;
    out = a + ab * t;
    return true;
}

static vector<Point> normalizePolygon(vector<Point> poly) {
    if (poly.empty()) return poly;
    if (poly.size() >= 2 && samePoint(poly.front(), poly.back())) poly.pop_back();

    vector<Point> tmp;
    tmp.reserve(poly.size());
    for (auto& p : poly) {
        if (tmp.empty() || !samePoint(tmp.back(), p)) tmp.push_back(p);
    }
    if (tmp.size() >= 2 && samePoint(tmp.front(), tmp.back())) tmp.pop_back();

    bool changed = true;
    while (changed && tmp.size() >= 3) {
        changed = false;
        vector<Point> res;
        int n = (int)tmp.size();
        res.reserve(n);
        for (int i = 0; i < n; ++i) {
            Point a = tmp[(i - 1 + n) % n];
            Point b = tmp[i];
            Point c = tmp[(i + 1) % n];
            Vec ab = b - a, bc = c - b;

            ld lab2 = ab.len2(), lbc2 = bc.len2();
            if (lab2 <= 1e-18 || lbc2 <= 1e-18) { changed = true; continue; }

            ld cr = fabs(cross(ab, bc));
            ld scale = sqrt(lab2 * lbc2);
            if (cr <= 1e-13 * max<ld>(1.0, scale) && dot(ab, bc) >= -GEPS) {
                changed = true; continue;
            }
            res.push_back(b);
        }
        tmp.swap(res);
    }
    if (tmp.size() >= 3 && polygonArea2(tmp) < 0) reverse(tmp.begin(), tmp.end());
    return tmp;
}

static bool isInsideInclusive(const Point& p, const vector<Point>& poly, const AABB& box) {
    if (!box.contains(p)) return false;
    int n = (int)poly.size();
    for (int i = 0; i < n; ++i) {
        if (onSegment(p, poly[i], poly[(i + 1) % n])) return true;
    }
    bool in = false;
    for (int i = 0, j = n - 1; i < n; j = i++) {
        const Point &a = poly[j], &b = poly[i];
        if ((a.y > p.y) != (b.y > p.y)) {
            ld x = a.x + (b.x - a.x) * (p.y - a.y) / (b.y - a.y);
            // 移除了 GEPS，因为 onSegment 已经完美过滤了边界点！
            if (x > p.x) in = !in; 
        }
    }
    return in;
}

static bool isInsideStrict(const Point& p, const vector<Point>& poly, const AABB& box) {
    if (!box.contains(p)) return false;
    int n = (int)poly.size();
    for (int i = 0; i < n; ++i) {
        if (onSegment(p, poly[i], poly[(i + 1) % n])) return false;
    }
    bool in = false;
    for (int i = 0, j = n - 1; i < n; j = i++) {
        const Point &a = poly[j], &b = poly[i];
        if ((a.y > p.y) != (b.y > p.y)) {
            ld x = a.x + (b.x - a.x) * (p.y - a.y) / (b.y - a.y);
            if (x > p.x) in = !in;
        }
    }
    return in;
}

static vector<Point> convexHull(vector<Point> pts) {
    if (pts.size() <= 1) return pts;
    sort(pts.begin(), pts.end(), lexCmp);
    vector<Point> uniq;
    uniq.reserve(pts.size());
    for (const auto& p : pts) {
        if (uniq.empty() || !samePoint(uniq.back(), p)) uniq.push_back(p);
    }
    pts.swap(uniq);
    if (pts.size() <= 1) return pts;

    vector<Point> lo, up;
    for (auto& p : pts) {
        while (lo.size() >= 2 && cross(lo[lo.size() - 2], lo.back(), p) <= GEPS) lo.pop_back();
        lo.push_back(p);
    }
    for (int i = (int)pts.size() - 1; i >= 0; --i) {
        auto& p = pts[i];
        while (up.size() >= 2 && cross(up[up.size() - 2], up.back(), p) <= GEPS) up.pop_back();
        up.push_back(p);
    }
    lo.pop_back();
    up.pop_back();
    lo.insert(lo.end(), up.begin(), up.end());
    if (lo.size() >= 3 && polygonArea2(lo) < 0) reverse(lo.begin(), lo.end());
    return lo;
}

static bool pointInTriangleStrict(const Point& p, const Point& a, const Point& b, const Point& c) {
    ld c1 = cross(a, b, p), c2 = cross(b, c, p), c3 = cross(c, a, p);
    return (c1 > GEPS && c2 > GEPS && c3 > GEPS) || (c1 < -GEPS && c2 < -GEPS && c3 < -GEPS);
}

// ============ 核心修复：永不丢失面积的鲁棒三角化 ============
static vector<vector<Point>> triangulate(const vector<Point>& inputPoly) {
    vector<Point> poly = normalizePolygon(inputPoly);
    vector<vector<Point>> tris;
    int n = (int)poly.size();
    if (n < 3) return tris;
    if (n == 3) { tris.push_back(poly); return tris; }

    vector<int> id(n);
    iota(id.begin(), id.end(), 0);

    auto isEar = [&](int ii, const vector<int>& cur, ld tol) -> bool {
        int m = (int)cur.size();
        int prv = cur[(ii - 1 + m) % m], mid = cur[ii], nxt = cur[(ii + 1) % m];
        const Point &a = poly[prv], &b = poly[mid], &c = poly[nxt];
        
        // 角度容差
        if (cross(a, b, c) <= tol) return false;
        
        for (int jj = 0; jj < m; ++jj) {
            int k = cur[jj];
            if (k == prv || k == mid || k == nxt) continue;
            // 包含判定：如果其他点在这个三角形内部，则不是 ear
            ld c1 = cross(a, b, poly[k]);
            ld c2 = cross(b, c, poly[k]);
            ld c3 = cross(c, a, poly[k]);
            if (c1 >= -1e-9 && c2 >= -1e-9 && c3 >= -1e-9) return false;
        }
        return true;
    };

    int guard = 0;
    while ((int)id.size() > 3 && guard < n * 100) {
        ++guard;
        bool cut = false;
        
        // 1. 正常严格切耳
        for (int i = 0; i < (int)id.size(); ++i) {
            if (isEar(i, id, 1e-9)) {
                int m = (int)id.size();
                tris.push_back({poly[id[(i - 1 + m) % m]], poly[id[i]], poly[id[(i + 1) % m]]});
                id.erase(id.begin() + i);
                cut = true;
                break;
            }
        }
        
        // 2. 兜底策略 A：如果遇到复杂凹槽卡死，放宽浮点精度强制切
        if (!cut) {
            for (int i = 0; i < (int)id.size(); ++i) {
                int m = (int)id.size();
                int prv = id[(i - 1 + m) % m], mid = id[i], nxt = id[(i + 1) % m];
                // 只要不是严重的向内凹陷，就强行切下来，保全面积
                if (cross(poly[prv], poly[mid], poly[nxt]) > -1e-6) {
                    tris.push_back({poly[prv], poly[mid], poly[nxt]});
                    id.erase(id.begin() + i);
                    cut = true;
                    break;
                }
            }
        }
        
        // 3. 终极兜底 B：如果遇到完全重合的退化线段，直接切掉头部防止死循环
        if (!cut) {
            tris.push_back({poly[id[0]], poly[id[1]], poly[id[2]]});
            id.erase(id.begin() + 1);
        }
    }
    
    // 把最后剩下的三个点补上
    if ((int)id.size() == 3) {
        tris.push_back({poly[id[0]], poly[id[1]], poly[id[2]]});
    }
    return tris;
}

static bool isConvexCCWPolygon(const vector<Point>& poly) {
    int n = (int)poly.size();
    if (n < 3) return false;
    for (int i = 0; i < n; ++i) {
        if (cross(poly[i], poly[(i + 1) % n], poly[(i + 2) % n]) <= 1e-9) return false;
    }
    return true;
}

static bool getMergedPolygonIfConvex(const vector<int>& pa, const vector<int>& pb, const vector<Point>& verts, vector<int>& out) {
    int na = (int)pa.size(), nb = (int)pb.size();
    vector<pair<int,int>> sharedEdgesA;
    for (int i = 0; i < na; ++i) {
        int a1 = pa[i], a2 = pa[(i + 1) % na];
        for (int j = 0; j < nb; ++j) {
            if (a1 == pb[(j + 1) % nb] && a2 == pb[j]) sharedEdgesA.push_back({i, j});
        }
    }
    if (sharedEdgesA.empty()) return false;

    int ia = sharedEdgesA[0].first, a_u = pa[ia], a_v = pa[(ia + 1) % na];
    vector<int> poly;
    int cur = (ia + 1) % na;
    while (true) { poly.push_back(pa[cur]); if (pa[cur] == a_u) break; cur = (cur + 1) % na; }

    int startB = -1;
    for (int j = 0; j < nb; ++j) { if (pb[j] == a_u && pb[(j + 1) % nb] != a_v) { startB = j; break; } }
    if (startB == -1) return false;

    cur = (startB + 1) % nb;
    while (true) { if (pb[cur] == a_v) break; poly.push_back(pb[cur]); cur = (cur + 1) % nb; if (cur == (startB + 1) % nb) return false; }

    vector<int> cleaned;
    for (int id : poly) if (cleaned.empty() || cleaned.back() != id) cleaned.push_back(id);
    if (cleaned.size() >= 2 && cleaned.front() == cleaned.back()) cleaned.pop_back();
    if ((int)cleaned.size() < 3) return false;

    vector<Point> cand;
    cand.reserve(cleaned.size());
    for (int id : cleaned) cand.push_back(verts[id]);
    cand = normalizePolygon(cand);
    if ((int)cand.size() != (int)cleaned.size() || !isConvexCCWPolygon(cand)) return false;
    out = cleaned; return true;
}

// ============ 核心修复：将输入多边形分解为凸片 = 三角化 + 合并凸片 ============
static vector<vector<Point>> convexDecomposeGreedy(const vector<Point>& inputPoly) {
    vector<Point> poly = normalizePolygon(inputPoly);
    auto tris = triangulate(poly);
    if (tris.empty()) return {};

    auto findIndex = [&](const Point& p) {
        for (int i = 0; i < (int)poly.size(); ++i) if (samePoint(poly[i], p)) return i; return -1;
    };
    vector<vector<int>> pieces;
    pieces.reserve(tris.size());
    for (auto& tri : tris) {
        vector<int> ids; bool ok = true;
        for (auto& p : tri) { int idx = findIndex(p); if (idx == -1) { ok = false; break; } ids.push_back(idx); }
        if (ok) pieces.push_back(ids);
    }
    bool changed = true;
    while (changed) {
        changed = false;
        int P = (int)pieces.size();
        for (int i = 0; i < P && !changed; ++i) {
            if (pieces[i].empty()) continue;
            for (int j = i + 1; j < P && !changed; ++j) {
                if (pieces[j].empty()) continue;
                vector<int> merged;
                if (getMergedPolygonIfConvex(pieces[i], pieces[j], poly, merged)) {
                    pieces[i] = merged; pieces[j].clear(); changed = true;
                }
            }
        }
        if (changed) {
            vector<vector<int>> np;
            for (auto& pc : pieces) if (!pc.empty()) np.push_back(pc);
            pieces.swap(np);
        }
    }
    vector<vector<Point>> res;
    for (auto& ids : pieces) {
        vector<Point> part;
        for (int id : ids) part.push_back(poly[id]);
        part = normalizePolygon(part);
        if (part.size() >= 3 && fabs(polygonArea2(part)) > GEPS) res.push_back(part);
    }
    return res.empty() ? tris : res;
}

static vector<Point> convexPairNFP(const vector<Point>& A, const vector<Point>& B) {
    vector<Point> pts;
    pts.reserve(A.size() * B.size());
    for (const auto& a : A) {
        for (const auto& b : B) pts.push_back({a.x - b.x, a.y - b.y});
    }
    return convexHull(std::move(pts));
}

// ============ 真正的完全体：边分裂 + 共线截断 + 安全 AABB 剪枝 ============
class MTVSolver {
    struct Edge { Point a, b; Vec outN; };
    struct ConvexNFP {
        vector<Point> ring;
        AABB box;
        vector<Edge> exact_edges; // 绝对干净的外围真实轮廓
    };

    vector<ConvexNFP> nfps;

    static bool boxIntersect(const AABB& a, const AABB& b) {
        return a.minX <= b.maxX + GEPS && a.maxX >= b.minX - GEPS &&
               a.minY <= b.maxY + GEPS && a.maxY >= b.minY - GEPS;
    }

    static bool isInsideConvex(const Point& p, const ConvexNFP& nfp) {
        if (!nfp.box.contains(p)) return false;
        int sz = (int)nfp.ring.size();
        for (int i = 0; i < sz; ++i) {
            // 将容差放宽到 1e-7，对齐官方 1e-4 的宽容度
            if (cross(nfp.ring[i], nfp.ring[(i + 1) % sz], p) < -1e-7) return false;
        }
        return true;
    }

    bool isInsideGlobal(const Point& p) const {
        for (const auto& nfp : nfps) {
            if (isInsideConvex(p, nfp)) return true;
        }
        return false;
    }

public:
    MTVSolver(const vector<Point>& polyA0, const vector<Point>& polyB0) {
        // ================= 预处理：凸分解 =================
        auto partsA = convexDecomposeGreedy(polyA0);
        auto partsB = convexDecomposeGreedy(polyB0);
        if (partsA.empty() && polyA0.size() >= 3) partsA.push_back(polyA0);
        if (partsB.empty() && polyB0.size() >= 3) partsB.push_back(polyB0);

        // ================= 预处理：凸片 NFP 计算 =================
        for (auto& pa : partsA) {
            for (auto& pb : partsB) {
                auto ring = convexPairNFP(pa, pb);
                if (ring.size() >= 3 && fabs(polygonArea2(ring)) > GEPS) {
                    ConvexNFP s;
                    s.box = getBox(ring);
                    s.ring = std::move(ring);
                    nfps.push_back(std::move(s));
                }
            }
        }

        // ================= 预处理：精确边界与共线截断 =================
        struct RawEdge { Point a, b; Vec outN; int nfp_idx; };
        vector<RawEdge> all_edges;
        
        for (int i = 0; i < (int)nfps.size(); ++i) {
            int sz = (int)nfps[i].ring.size();
            for (int j = 0; j < sz; ++j) {
                Point p1 = nfps[i].ring[j], p2 = nfps[i].ring[(j + 1) % sz];
                Vec e = p2 - p1;
                ld l2 = e.len2();
                if (l2 > EPS) {
                    ld l = sqrt(l2);
                    all_edges.push_back({p1, p2, Vec(e.y / l, -e.x / l), i});
                }
            }
        }

        // ================= 预处理：将这些凸 NFP 的并集视为最终的 NFP 区域(边界修复) =================
        for (const auto& edge : all_edges) {
            vector<pair<ld, Point>> split_points;
            split_points.push_back({0.0, edge.a});
            split_points.push_back({1.0, edge.b});
            
            Vec ab = edge.b - edge.a;
            ld len_ab = sqrt(ab.len2());

            for (const auto& other : all_edges) {
                if (edge.nfp_idx == other.nfp_idx) continue;
                if (!boxIntersect(nfps[edge.nfp_idx].box, nfps[other.nfp_idx].box)) continue;

                // 1. 常规交叉点
                Point ip;
                if (segmentIntersectionPoint(edge.a, edge.b, other.a, other.b, ip)) {
                    ld t = sqrt((ip - edge.a).len2()) / len_ab;
                    split_points.push_back({t, ip});
                }

                // 2. 共线重叠/顶点压线防丢补丁
                auto checkAndAddCollinear = [&](const Point& p) {
                    if (dist2PointSegment(p, edge.a, edge.b) < 1e-9) {
                        ld t = sqrt((p - edge.a).len2()) / len_ab;
                        split_points.push_back({t, p});
                    }
                };
                checkAndAddCollinear(other.a);
                checkAndAddCollinear(other.b);
            }

            sort(split_points.begin(), split_points.end(), [](const pair<ld, Point>& A, const pair<ld, Point>& B) {
                return A.first < B.first;
            });
            // 💡 关键：物理去重，防止极短线段导致的探针方向失效
            vector<pair<ld, Point>> unique_splits;
            for (auto& sp : split_points) {
                if (unique_splits.empty() || sp.first - unique_splits.back().first > 1e-13) {
                    unique_splits.push_back(sp);
                }
            }
            split_points.swap(unique_splits);

            // 3. 升级版：中点双向过滤（Inner Hole & Outer Boundary Fix）
            // 在构造函数中
            // 在构造函数循环中更新：
            for (int i = 0; i < (int)split_points.size() - 1; ++i) {
                Point p1 = split_points[i].second;
                Point p2 = split_points[i+1].second;
                Point mid = {(p1.x + p2.x) / 2.0, (p1.y + p2.y) / 2.0};

                // 💡 核心：只要有一级探针能探出“空气”，就说明这是有效边界
                auto isFree = [&](ld dist) {
                    Point p_out = {mid.x + edge.outN.x * dist, mid.y + edge.outN.y * dist};
                    Point p_in  = {mid.x - edge.outN.x * dist, mid.y - edge.outN.y * dist};
                    return !isInsideGlobal(p_out) || !isInsideGlobal(p_in);
                };

                // 逐级尝试：先试大的跨过噪声，再试小的捕捉窄缝
                if (isFree(1e-5) || isFree(1e-7) || isFree(1e-9)) {
                    nfps[edge.nfp_idx].exact_edges.push_back({p1, p2, edge.outN});
                }
            }
        }
    }

    Point query(const Point& p) const {
        // 使用稍微严格一点的判定，如果已经非常接近边界或在外面，直接给 0 0
        if (!isInsideGlobal(p)) {
            return {0.0, 0.0};
        }

        ld bestD2 = INF;
        Point bestP = p;

        for (const auto& nfp : nfps) {
            // 安全气囊：加上 1e-9 容差，宁可错查一次，绝不放过一个浮点贴边的正确答案！
            if (dist2PointAABB(p, nfp.box) > bestD2 + 1e-9) continue;
            if (dist2PointAABB(p, nfp.box) > bestD2 + 1e-7) continue;

            for (const auto& e : nfp.exact_edges) {
                Point q = projectPointToSegment(p, e.a, e.b);
                ld d2 = dist2PointPoint(p, q);
                if (d2 < bestD2) { bestD2 = d2; bestP = q; }

                d2 = dist2PointPoint(p, e.a);
                if (d2 < bestD2) { bestD2 = d2; bestP = e.a; }

                d2 = dist2PointPoint(p, e.b);
                if (d2 < bestD2) { bestD2 = d2; bestP = e.b; }
            }
        }

        if (bestD2 < INF / 2) {
            return {bestP.x - p.x, bestP.y - p.y};
        }
        return {0.0, 0.0};
    }
};
int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    int n, m;
    if (!(cin >> n >> m)) return 0;
    vector<Point> A(n), B(m);
    for (int i = 0; i < n; ++i) cin >> A[i].x >> A[i].y;
    for (int i = 0; i < m; ++i) cin >> B[i].x >> B[i].y;
    
    string ok_msg;
    if (!(cin >> ok_msg)) return 0;

    MTVSolver solver(A, B);

    cout << "OK\n"; cout.flush();

    int K;
    if (!(cin >> K)) return 0;
    vector<Point> queries(K);
    for (int i = 0; i < K; ++i) {
        if (!(cin >> queries[i].x >> queries[i].y)) break;
    }
    // 捕获可能存在的结尾 OK，防止阻塞
    string dummy; while(cin >> dummy && dummy != "OK");

    // string ok2;
    // if (!(cin >> ok2)) return 0;

    cout.setf(std::ios::fixed);
    cout << setprecision(12);

    cout << K << endl;
    for (int i = 0; i < K; ++i) {
        Point ans = solver.query(queries[i]);
        if (fabs(ans.x) < 1e-12) ans.x = 0;
        if (fabs(ans.y) < 1e-12) ans.y = 0;
        cout << ans.x << ' ' << ans.y << '\n';
    }

    cout << "OK\n"; cout.flush();
    return 0;
}