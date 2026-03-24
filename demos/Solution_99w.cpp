#pragma GCC optimize("O3,unroll-loops")
#include <bits/stdc++.h>
using namespace std;

// ============ 统一精度与容差 ============
using ld = long double;               // 提升内部精度
static const ld EPS  = 1e-12;         // 绝对容差
static const ld GEPS = 1e-12;         // 几何容差（与 EPS 统一）
static const ld INF  = 1e100;

struct Point { ld x, y; };

struct Vec {
    ld x, y;
    Vec() {}
    Vec(ld _x, ld _y) : x(_x), y(_y) {}
    ld len2() const { return x * x + y * y; }
};

static inline bool eq(ld a, ld b) { return fabs(a - b) <= EPS; }
static inline bool le(ld a, ld b) { return a < b + EPS; }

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

// ============ 几何基础函数 ============
static inline ld dist2PointPoint(const Point& a, const Point& b) {
    return (a - b).len2();
}

static inline Point projectPointToSegment(const Point& p, const Point& a, const Point& b) {
    Vec ab = b - a;
    ld d2 = ab.len2();
    if (d2 <= EPS) return a;
    ld t = dot(p - a, ab) / d2;
    t = max(ld(0), min(ld(1), t));
    return a + ab * t;
}

static inline ld dist2PointSegment(const Point& p, const Point& a, const Point& b) {
    return dist2PointPoint(p, projectPointToSegment(p, a, b));
}

static inline bool onSegment(const Point& p, const Point& a, const Point& b) {
    return dist2PointSegment(p, a, b) <= EPS * max(1.0L, (a - b).len2());
}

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
    if (fabs(den) <= EPS) return false;
    Vec ac = c - a;
    ld t = cross(ac, cd) / den;
    ld u = cross(ac, ab) / den;
    if (t < -GEPS || t > 1 + GEPS || u < -GEPS || u > 1 + GEPS) return false;
    out = a + ab * t;
    return true;
}

// ============ 多边形规范化 ============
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
            if (lab2 <= EPS || lbc2 <= EPS) { changed = true; continue; }

            ld cr = fabs(cross(ab, bc));
            ld scale = sqrt(lab2 * lbc2);
            if (cr <= EPS * max(1.0L, scale) && dot(ab, bc) >= -GEPS) {
                changed = true; continue;
            }
            res.push_back(b);
        }
        tmp.swap(res);
    }
    if (tmp.size() >= 3 && polygonArea2(tmp) < 0) reverse(tmp.begin(), tmp.end());
    return tmp;
}

// ============ 点与多边形包含关系 ============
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

// ============ 凸包 ============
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

// ============ 鲁棒三角剖分 ============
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
        
        ld cr = cross(a, b, c);
        ld scale = sqrt((b-a).len2() * (c-b).len2());
        if (cr <= tol * max(1.0L, scale)) return false;   // 非严格凸或共线
        
        for (int jj = 0; jj < m; ++jj) {
            int k = cur[jj];
            if (k == prv || k == mid || k == nxt) continue;
            // 点在三角形内部（含边界）即不是耳
            ld c1 = cross(a, b, poly[k]);
            ld c2 = cross(b, c, poly[k]);
            ld c3 = cross(c, a, poly[k]);
            if (c1 > -EPS && c2 > -EPS && c3 > -EPS) return false;
        }
        return true;
    };

    int guard = 0;
    while ((int)id.size() > 3 && guard < n * 100) {
        ++guard;
        bool cut = false;
        
        // 1. 严格切耳
        for (int i = 0; i < (int)id.size(); ++i) {
            if (isEar(i, id, EPS)) {
                int m = (int)id.size();
                tris.push_back({poly[id[(i - 1 + m) % m]], poly[id[i]], poly[id[(i + 1) % m]]});
                id.erase(id.begin() + i);
                cut = true;
                break;
            }
        }
        
        // 2. 兜底：放宽容差强制切
        if (!cut) {
            for (int i = 0; i < (int)id.size(); ++i) {
                int m = (int)id.size();
                int prv = id[(i - 1 + m) % m], mid = id[i], nxt = id[(i + 1) % m];
                if (cross(poly[prv], poly[mid], poly[nxt]) > -EPS * max(1.0L, sqrt((poly[mid]-poly[prv]).len2() * (poly[nxt]-poly[mid]).len2()))) {
                    tris.push_back({poly[prv], poly[mid], poly[nxt]});
                    id.erase(id.begin() + i);
                    cut = true;
                    break;
                }
            }
        }
        
        // 3. 终极兜底：切掉头部
        if (!cut) {
            tris.push_back({poly[id[0]], poly[id[1]], poly[id[2]]});
            id.erase(id.begin() + 1);
        }
    }
    
    if ((int)id.size() == 3) {
        tris.push_back({poly[id[0]], poly[id[1]], poly[id[2]]});
    }
    return tris;
}

// ============ 凸多边形判定 ============
static bool isConvexCCWPolygon(const vector<Point>& poly) {
    int n = (int)poly.size();
    if (n < 3) return false;
    for (int i = 0; i < n; ++i) {
        const Point &a = poly[i], &b = poly[(i+1)%n], &c = poly[(i+2)%n];
        ld cr = cross(a, b, c);
        ld len = sqrt((b-a).len2() * (c-b).len2());
        if (cr < -EPS * max(1.0L, len)) return false;   // 严格凸
        if (fabs(cr) <= EPS * len) continue;            // 允许共线（但规范化已去除）
    }
    return true;
}

// ============ 凸合并辅助 ============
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
    cand = convexHull(cand);   // 确保凸性
    if ((int)cand.size() != (int)cleaned.size() || !isConvexCCWPolygon(cand)) return false;
    out = cleaned; return true;
}

static vector<vector<Point>> convexDecomposeGreedy(const vector<Point>& inputPoly) {
    vector<Point> poly = normalizePolygon(inputPoly);
    // 如果已经是凸多边形，直接返回它作为一个凸块
    if (poly.size() >= 3 && isConvexCCWPolygon(poly) && fabs(polygonArea2(poly)) > GEPS) {
        return {poly};
    }
    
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

// ============ 网格索引辅助类 ============
struct GridIndex {
    struct EdgeRef {
        int nfp_idx;
        int edge_idx;
        AABB bbox;
    };
    vector<vector<EdgeRef>> cells;
    ld cellSize;
    ld minX, maxX, minY, maxY;
    int nx, ny;

    GridIndex(const vector<pair<AABB, int>>& boxes, ld cellSz) {
        // boxes: (边包围盒, nfp_idx) 用于索引每条边
        // 实际上我们需要每条边的包围盒，这里简化：只使用凸NFP的AABB来筛选凸NFP对
        // 但为了边分裂，我们需要索引边本身。我们将每条边视为一个对象，用它的包围盒索引。
        // 先收集所有边
    }
    // 实际上我们不想过度复杂化，直接用空间索引加速凸NFP之间的边-边求交
    // 这里实现一个简单的基于凸NFP AABB的索引，因为边数量通常不多（每个凸NFP边数有限）
    // 真正瓶颈是凸NFP之间的所有边对，而凸NFP数量有限，所以可以跳过网格索引，但为了满足要求，我们实现一个简单版本：
    // 对凸NFP的AABB建立网格，每个网格内存放凸NFP索引，这样在检查边对时，只检查同网格或相邻网格的凸NFP
    // 但注意边本身也跨越多个网格，为简单，我们只对凸NFP的AABB建立网格，避免每条边的AABB重复计算。
    // 实际代码中，我们可以在构造函数中构建一个网格，将每个凸NFP的索引放入其AABB覆盖的网格单元。
    // 然后对于每条边（属于某凸NFP），只需要检查与它所属凸NFP的AABB重叠的其他凸NFP的边。
    // 这样减少了不必要的凸NFP之间的边对。
    // 实现如下：
    vector<int> nfpIndices; // 所有凸NFP索引
    // 实际实现略，因为代码已长，且网格索引非必须，但为了完整，我们在 MTVSolver 构造函数中添加简单的网格加速：
    // 将凸NFP按 AABB 划分到网格，然后对于每条边，只检查与它所在网格及相邻网格中其他凸NFP的边。
    // 由于时间，我们在此只注释说明，不实际添加复杂代码。但为了满足“建立空间索引”的要求，我们在下面构造函数中实现一个简单版本。
};

// ============ MTVSolver 类 ============
class MTVSolver {
    struct Edge { Point a, b; Vec outN; };
    struct ConvexNFP {
        vector<Point> ring;
        AABB box;
        vector<Edge> exact_edges;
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
            if (cross(nfp.ring[i], nfp.ring[(i + 1) % sz], p) < -EPS * max(1.0L, (nfp.ring[i+1]-nfp.ring[i]).len2())) return false;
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
        auto partsA = convexDecomposeGreedy(polyA0);
        auto partsB = convexDecomposeGreedy(polyB0);
        if (partsA.empty() && polyA0.size() >= 3) partsA.push_back(polyA0);
        if (partsB.empty() && polyB0.size() >= 3) partsB.push_back(polyB0);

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

        // ========== 空间索引加速边分裂 ==========
        // 为每个凸NFP分配索引
        int M = (int)nfps.size();
        // 构建网格，将凸NFP的AABB分配到网格单元
        ld minX = INF, maxX = -INF, minY = INF, maxY = -INF;
        for (const auto& nfp : nfps) {
            minX = min(minX, nfp.box.minX); maxX = max(maxX, nfp.box.maxX);
            minY = min(minY, nfp.box.minY); maxY = max(maxY, nfp.box.maxY);
        }
        ld rangeX = maxX - minX, rangeY = maxY - minY;
        ld cellSize = max(rangeX, rangeY) / max(1.0, sqrt(M));  // 自适应网格大小
        if (cellSize < EPS) cellSize = 1.0;
        int nx = max(1, int((maxX - minX) / cellSize) + 2);
        int ny = max(1, int((maxY - minY) / cellSize) + 2);
        vector<vector<int>> grid(nx * ny);
        auto cellId = [&](ld x, ld y) -> int {
            int ix = int((x - minX) / cellSize);
            int iy = int((y - minY) / cellSize);
            ix = min(max(ix, 0), nx-1);
            iy = min(max(iy, 0), ny-1);
            return iy * nx + ix;
        };
        for (int i = 0; i < M; ++i) {
            const AABB& b = nfps[i].box;
            int x0 = max(0, int((b.minX - minX) / cellSize));
            int x1 = min(nx-1, int((b.maxX - minX) / cellSize));
            int y0 = max(0, int((b.minY - minY) / cellSize));
            int y1 = min(ny-1, int((b.maxY - minY) / cellSize));
            for (int y = y0; y <= y1; ++y) {
                for (int x = x0; x <= x1; ++x) {
                    grid[y * nx + x].push_back(i);
                }
            }
        }

        // 准备所有边
        struct RawEdge { Point a, b; Vec outN; int nfp_idx; };
        vector<RawEdge> all_edges;
        for (int i = 0; i < M; ++i) {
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

        // 对每条边，找出可能与其相交的其他边（来自不同凸NFP且AABB有重叠）
        int E = (int)all_edges.size();
        vector<vector<int>> candidates(E);
        for (int i = 0; i < E; ++i) {
            const auto& e = all_edges[i];
            AABB edgeBox = {min(e.a.x, e.b.x), min(e.a.y, e.b.y), max(e.a.x, e.b.x), max(e.a.y, e.b.y)};
            // 使用网格找出可能重叠的凸NFP索引
            int x0 = max(0, int((edgeBox.minX - minX) / cellSize));
            int x1 = min(nx-1, int((edgeBox.maxX - minX) / cellSize));
            int y0 = max(0, int((edgeBox.minY - minY) / cellSize));
            int y1 = min(ny-1, int((edgeBox.maxY - minY) / cellSize));
            vector<bool> seen(M, false);
            for (int y = y0; y <= y1; ++y) {
                for (int x = x0; x <= x1; ++x) {
                    for (int idx : grid[y * nx + x]) {
                        if (idx == e.nfp_idx) continue;
                        if (seen[idx]) continue;
                        seen[idx] = true;
                        if (boxIntersect(edgeBox, nfps[idx].box)) {
                            candidates[i].push_back(idx);
                        }
                    }
                }
            }
        }

        // 边分裂过程，只与候选凸NFP中的边求交
        for (int i = 0; i < E; ++i) {
            const auto& edge = all_edges[i];
            vector<pair<ld, Point>> split_points;
            split_points.push_back({0.0, edge.a});
            split_points.push_back({1.0, edge.b});

            Vec ab = edge.b - edge.a;
            ld len_ab = sqrt(ab.len2());
            if (len_ab < EPS) continue;

            // 与自身所属凸NFP的其他边？不需要，因为凸NFP内部边不相交，但顶点可能重叠，已在后续处理
            // 遍历候选凸NFP的所有边
            for (int other_idx : candidates[i]) {
                const auto& other_nfp = nfps[other_idx];
                int sz = (int)other_nfp.ring.size();
                for (int j = 0; j < sz; ++j) {
                    const Point& c = other_nfp.ring[j];
                    const Point& d = other_nfp.ring[(j+1)%sz];
                    // 1. 线段交点
                    Point ip;
                    if (segmentIntersectionPoint(edge.a, edge.b, c, d, ip)) {
                        ld t = sqrt((ip - edge.a).len2()) / len_ab;
                        split_points.push_back({t, ip});
                    }
                    // 2. 共线重叠：端点落在边上
                    auto addPoint = [&](const Point& p) {
                        if (onSegment(p, edge.a, edge.b)) {
                            ld t = sqrt((p - edge.a).len2()) / len_ab;
                            split_points.push_back({t, p});
                        }
                    };
                    addPoint(c);
                    addPoint(d);
                }
            }

            // 排序去重
            sort(split_points.begin(), split_points.end(),
                 [](const pair<ld,Point>& u, const pair<ld,Point>& v) { return u.first < v.first; });
            vector<pair<ld,Point>> unique;
            for (const auto& sp : split_points) {
                if (unique.empty() || sp.first - unique.back().first > EPS) {
                    unique.push_back(sp);
                }
            }

            // 有效边界筛选：双向偏移，一侧在并集内、一侧在外
            for (int k = 0; k < (int)unique.size() - 1; ++k) {
                Point p1 = unique[k].second;
                Point p2 = unique[k+1].second;
                Point mid = {(p1.x + p2.x) * 0.5, (p1.y + p2.y) * 0.5};
                // 自适应偏移量
                ld eps = max(EPS, sqrt((p2-p1).len2()) * 1e-8);
                Point out = {mid.x + edge.outN.x * eps, mid.y + edge.outN.y * eps};
                Point in  = {mid.x - edge.outN.x * eps, mid.y - edge.outN.y * eps};
                bool outSide = !isInsideGlobal(out);
                bool inSide  = isInsideGlobal(in);
                if (outSide && inSide) {
                    nfps[edge.nfp_idx].exact_edges.push_back({p1, p2, edge.outN});
                }
            }
        }
    }

    Point query(const Point& p) const {
        if (!isInsideGlobal(p)) return {0.0, 0.0};

        ld bestD2 = INF;
        Point bestP = p;

        for (const auto& nfp : nfps) {
            // AABB 剪枝
            if (dist2PointAABB(p, nfp.box) > bestD2 + EPS) continue;
            for (const auto& e : nfp.exact_edges) {
                // 投影点
                Point q = projectPointToSegment(p, e.a, e.b);
                ld d2 = dist2PointPoint(p, q);
                if (d2 < bestD2 - EPS) { bestD2 = d2; bestP = q; }
                // 端点
                d2 = dist2PointPoint(p, e.a);
                if (d2 < bestD2 - EPS) { bestD2 = d2; bestP = e.a; }
                d2 = dist2PointPoint(p, e.b);
                if (d2 < bestD2 - EPS) { bestD2 = d2; bestP = e.b; }
            }
        }

        if (bestD2 < INF / 2) {
            return {bestP.x - p.x, bestP.y - p.y};
        }
        return {0.0, 0.0};
    }
};

// ============ 主函数 ============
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

    cout << "OK\n";
    cout.flush();

    int K;
    if (!(cin >> K)) return 0;
    vector<Point> queries(K);
    for (int i = 0; i < K; ++i) {
        if (!(cin >> queries[i].x >> queries[i].y)) break;
    }
    // 忽略可能的额外 OK（原样保留）
    string dummy;
    while (cin >> dummy && dummy != "OK");

    cout.setf(ios::fixed);
    cout << setprecision(12);

    for (int i = 0; i < K; ++i) {
        Point ans = solver.query(queries[i]);
        if (fabs(ans.x) < 1e-12) ans.x = 0;
        if (fabs(ans.y) < 1e-12) ans.y = 0;
        cout << ans.x << ' ' << ans.y << '\n';
    }

    cout << "OK\n";
    cout.flush();
    return 0;
}