#pragma GCC optimize("O3,unroll-loops")
#include <bits/stdc++.h>
using namespace std;

using ld = long double;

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

static vector<vector<Point>> triangulate(const vector<Point>& inputPoly) {
    vector<Point> poly = normalizePolygon(inputPoly);
    vector<vector<Point>> tris;
    int n = (int)poly.size();
    if (n < 3) return tris;
    if (n == 3) { tris.push_back(poly); return tris; }

    vector<int> id(n);
    iota(id.begin(), id.end(), 0);

    auto isEar = [&](int ii, const vector<int>& cur) -> bool {
        int m = (int)cur.size();
        int prv = cur[(ii - 1 + m) % m], mid = cur[ii], nxt = cur[(ii + 1) % m];
        const Point &a = poly[prv], &b = poly[mid], &c = poly[nxt];
        if (cross(a, b, c) <= GEPS) return false;
        for (int jj = 0; jj < m; ++jj) {
            int k = cur[jj];
            if (k == prv || k == mid || k == nxt) continue;
            if (pointInTriangleStrict(poly[k], a, b, c)) return false;
        }
        return true;
    };

    int guard = 0;
    while ((int)id.size() > 3 && guard < n * n * 15) {
        ++guard;
        bool cut = false;
        for (int i = 0; i < (int)id.size(); ++i) {
            if (isEar(i, id)) {
                int m = (int)id.size();
                tris.push_back({poly[id[(i - 1 + m) % m]], poly[id[i]], poly[id[(i + 1) % m]]});
                id.erase(id.begin() + i);
                cut = true;
                break;
            }
        }
        if (!cut) break;
    }
    if ((int)id.size() == 3) tris.push_back({poly[id[0]], poly[id[1]], poly[id[2]]});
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

// ============ 核心数学修复 2：连通块架构 ============
class MTVSolver {
    struct Edge { Point a, b; Vec outN; };
    struct SubNFP {
        vector<Point> ring;
        vector<Edge> edges;
        AABB box;
    };
    struct Component {
        vector<SubNFP> subs;
        AABB box;
    };

    vector<Component> comps;

    static bool boxIntersect(const AABB& a, const AABB& b) {
        return a.minX <= b.maxX + GEPS && a.maxX >= b.minX - GEPS &&
               a.minY <= b.maxY + GEPS && a.maxY >= b.minY - GEPS;
    }

    static vector<Edge> buildEdges(const vector<Point>& ring) {
        vector<Edge> es;
        int n = (int)ring.size();
        for (int i = 0; i < n; ++i) {
            Point a = ring[i], b = ring[(i + 1) % n];
            Vec e = b - a;
            ld l2 = e.len2();
            if (l2 > EPS) {
                ld l = sqrt(l2);
                es.push_back({a, b, Vec(e.y / l, -e.x / l)});
            }
        }
        return es;
    }

public:
    MTVSolver(const vector<Point>& polyA0, const vector<Point>& polyB0) {
        auto partsA = convexDecomposeGreedy(polyA0);
        auto partsB = convexDecomposeGreedy(polyB0);
        if (partsA.empty() && polyA0.size() >= 3) partsA.push_back(polyA0);
        if (partsB.empty() && polyB0.size() >= 3) partsB.push_back(polyB0);

        vector<SubNFP> raw_subs;
        for (auto& pa : partsA) {
            for (auto& pb : partsB) {
                auto ring = convexPairNFP(pa, pb);
                if (ring.size() >= 3 && fabs(polygonArea2(ring)) > GEPS) {
                    SubNFP s;
                    s.box = getBox(ring);
                    s.edges = buildEdges(ring);
                    s.ring = std::move(ring);
                    raw_subs.push_back(std::move(s));
                }
            }
        }

        // 把相互重叠（甚至靠近）的多边形融合为"连通块"
        // 从而完美解决逃出 A 却不小心掉进 B 的错误！
        int n = raw_subs.size();
        if (n == 0) return;
        vector<int> parent(n);
        iota(parent.begin(), parent.end(), 0);
        function<int(int)> find = [&](int i) { return parent[i] == i ? i : parent[i] = find(parent[i]); };
        
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                if (boxIntersect(raw_subs[i].box, raw_subs[j].box)) {
                    parent[find(i)] = find(j);
                }
            }
        }
        
        unordered_map<int, vector<SubNFP>> groups;
        for (int i = 0; i < n; ++i) groups[find(i)].push_back(std::move(raw_subs[i]));

        for (auto& kv : groups) {
            Component c;
            c.subs = std::move(kv.second);
            c.box = {INF, INF, -INF, -INF};
            for (auto& s : c.subs) {
                c.box.minX = min(c.box.minX, s.box.minX);
                c.box.minY = min(c.box.minY, s.box.minY);
                c.box.maxX = max(c.box.maxX, s.box.maxX);
                c.box.maxY = max(c.box.maxY, s.box.maxY);
            }
            comps.push_back(std::move(c));
        }
    }

    Point query(const Point& p) const {
        for (const auto& comp : comps) {
            if (!comp.box.contains(p)) continue;

            bool inside = false;
            for (const auto& sub : comp.subs) {
                if (isInsideInclusive(p, sub.ring, sub.box)) {
                    inside = true;
                    break;
                }
            }
            if (!inside) continue; // 如果不在这个连通块里，去下一个找

            // 如果在，那就必须逃离整个连通块！
            auto compContainsStrict = [&](const Point& q) -> bool {
                for (const auto& sub : comp.subs) {
                    if (isInsideStrict(q, sub.ring, sub.box)) return true;
                }
                return false;
            };

            Vec best(0, 0);
            ld bestD2 = INF;

            auto tryCand = [&](const Point& cand, const Vec& outN) {
                Vec v = cand - p;
                ld d2 = v.len2();
                if (d2 >= bestD2) return;

                Point probe;
                if (d2 < 1e-12) probe = cand + outN * 1e-5;
                else            probe = cand + (v / sqrt(d2)) * 1e-5;

                // 检验探针是否踩进了当前连通块内的其他任何多边形
                if (compContainsStrict(probe)) return;

                bestD2 = d2;
                best = v;
            };

            // 1. 测试所有线段和端点
            for (int i = 0; i < comp.subs.size(); ++i) {
                if (dist2PointAABB(p, comp.subs[i].box) >= bestD2) continue;
                for (const auto& e : comp.subs[i].edges) {
                    Point q = projectPointToSegment(p, e.a, e.b);
                    tryCand(q, e.outN);
                    ld da = dist2PointPoint(p, e.a), db = dist2PointPoint(p, e.b);
                    if (da < db) tryCand(e.a, e.outN);
                    else         tryCand(e.b, e.outN);
                }
            }

            // 2. 测试交点（无上限限制，依靠包围盒极速剪枝）
            for (int i = 0; i < comp.subs.size(); ++i) {
                if (dist2PointAABB(p, comp.subs[i].box) >= bestD2) continue;
                for (int j = i + 1; j < comp.subs.size(); ++j) {
                    if (dist2PointAABB(p, comp.subs[j].box) >= bestD2) continue;
                    
                    for (const auto& e1 : comp.subs[i].edges) {
                        if (dist2PointSegment(p, e1.a, e1.b) >= bestD2) continue;
                        for (const auto& e2 : comp.subs[j].edges) {
                            if (dist2PointSegment(p, e2.a, e2.b) >= bestD2) continue;
                            Point ip;
                            if (segmentIntersectionPoint(e1.a, e1.b, e2.a, e2.b, ip)) {
                                tryCand(ip, e1.outN);
                                tryCand(ip, e2.outN);
                            }
                        }
                    }
                }
            }
            if (bestD2 < INF / 2) return {best.x, best.y};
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
    for (int i = 0; i < K; ++i) cin >> queries[i].x >> queries[i].y;

    string ok2;
    if (!(cin >> ok2)) return 0;

    cout.setf(std::ios::fixed);
    cout << setprecision(12);

    for (int i = 0; i < K; ++i) {
        Point ans = solver.query(queries[i]);
        if (fabs(ans.x) < 1e-12) ans.x = 0;
        if (fabs(ans.y) < 1e-12) ans.y = 0;
        cout << ans.x << ' ' << ans.y << '\n';
    }

    cout << "OK\n"; cout.flush();
    return 0;
}