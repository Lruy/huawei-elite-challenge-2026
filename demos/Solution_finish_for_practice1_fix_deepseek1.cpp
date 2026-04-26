#pragma GCC optimize("O3,unroll-loops,fast-math,inline")
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <set>
#include <queue>
#include <cstdint>

using namespace std;

const double EPS = 1e-9;
const double INF = 1e100;

// ---------- 通用几何基类 ----------
struct Vector2D {
    double x, y;
    Vector2D(double x = 0, double y = 0) : x(x), y(y) {}
    Vector2D operator-(const Vector2D& o) const { return Vector2D(x - o.x, y - o.y); }
    Vector2D operator+(const Vector2D& o) const { return Vector2D(x + o.x, y + o.y); }
    Vector2D operator*(double s) const { return Vector2D(x * s, y * s); }
    double Dot(const Vector2D& o) const { return x * o.x + y * o.y; }
    double Cross(const Vector2D& o) const { return x * o.y - y * o.x; }
    double Length() const { return sqrt(x * x + y * y); }
    double Length2() const { return x * x + y * y; }
    Vector2D Normalize() const {
        double len = Length();
        return (len < EPS) ? *this : Vector2D(x / len, y / len);
    }
    Vector2D Perp() const { return Vector2D(-y, x); }
    bool operator<(const Vector2D& o) const {
        if (fabs(x - o.x) > EPS) return x < o.x;
        return y < o.y - EPS;
    }
    bool operator==(const Vector2D& o) const {
        return fabs(x - o.x) < EPS && fabs(y - o.y) < EPS;
    }
};

double Cross(const Vector2D& o, const Vector2D& a, const Vector2D& b) {
    return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

struct Polygon {
    vector<Vector2D> vertices;
    Polygon() = default;
    Polygon(initializer_list<Vector2D> lst) : vertices(lst) {}
    Polygon(vector<Vector2D> vts) : vertices(vts) {}

    Vector2D GetCenter() const {
        Vector2D c(0, 0);
        for (auto& v : vertices) c = c + v;
        return c * (1.0 / vertices.size());
    }

    void MoveByVec(const Vector2D& d) {
        for (auto& v : vertices) v = v + d;
    }

    double SignedArea() const {
        double area = 0;
        int n = vertices.size();
        for (int i = 0; i < n; ++i) {
            const auto& a = vertices[i];
            const auto& b = vertices[(i + 1) % n];
            area += a.x * b.y - a.y * b.x;
        }
        return area * 0.5;
    }

    void EnsureCounterClockwise() {
        if (SignedArea() < 0) reverse(vertices.begin(), vertices.end());
    }
};

// ---------- 全局变量 ----------
int n1, n2, m;
Polygon polygon1, polygon2;
vector<Vector2D> testCases;

// ---------- 通用几何工具 ----------
vector<Vector2D> ConvexHull(vector<Vector2D> pts) {
    int n = pts.size();
    if (n <= 1) return pts;
    sort(pts.begin(), pts.end(), [](const Vector2D& a, const Vector2D& b) {
        if (fabs(a.x - b.x) > EPS) return a.x < b.x;
        return a.y < b.y - EPS;
    });
    vector<Vector2D> lower, upper;
    for (int i = 0; i < n; ++i) {
        while (lower.size() >= 2) {
            auto& a = lower[lower.size() - 2];
            auto& b = lower.back();
            if ((b - a).Cross(pts[i] - a) <= EPS)
                lower.pop_back();
            else
                break;
        }
        lower.push_back(pts[i]);
    }
    for (int i = n - 1; i >= 0; --i) {
        while (upper.size() >= 2) {
            auto& a = upper[upper.size() - 2];
            auto& b = upper.back();
            if ((b - a).Cross(pts[i] - a) <= EPS)
                upper.pop_back();
            else
                break;
        }
        upper.push_back(pts[i]);
    }
    lower.pop_back();
    upper.pop_back();
    lower.insert(lower.end(), upper.begin(), upper.end());
    return lower;
}

bool PointInPolygon(const Vector2D& p, const Polygon& poly) {
    bool inside = false;
    int n = poly.vertices.size();
    for (int i = 0; i < n; ++i) {
        const Vector2D& a = poly.vertices[i];
        const Vector2D& b = poly.vertices[(i + 1) % n];
        if (((a.y > p.y) != (b.y > p.y)) &&
            (p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x))
            inside = !inside;
    }
    return inside;
}

bool PointInConvexPolygonStrict(const Vector2D& p, const Polygon& poly) {
    int n = poly.vertices.size();
    if (n < 3) return false;
    double sign = 0;
    for (int i = 0; i < n; ++i) {
        const Vector2D& a = poly.vertices[i];
        const Vector2D& b = poly.vertices[(i + 1) % n];
        double cr = Cross(a, b, p);
        if (fabs(cr) < EPS) continue;
        if (sign == 0) sign = cr;
        else if (sign * cr < -EPS) return false;
    }
    return true;
}

bool PointInConvexPolygon(const Vector2D& p, const Polygon& poly) {
    int n = poly.vertices.size();
    if (n < 3) return false;
    double sign = 0;
    for (int i = 0; i < n; ++i) {
        const Vector2D& a = poly.vertices[i];
        const Vector2D& b = poly.vertices[(i + 1) % n];
        double cr = Cross(a, b, p);
        if (fabs(cr) < EPS) continue;
        if (sign == 0) sign = cr;
        else if (sign * cr < -EPS) return false;
    }
    return true;
}

Vector2D ClosestPointOnSegment(const Vector2D& pt, const Vector2D& a, const Vector2D& b) {
    Vector2D ab = b - a;
    double denom = ab.Dot(ab);
    if (denom < EPS) return a;
    double t = (pt - a).Dot(ab) / denom;
    t = max(0.0, min(1.0, t));
    return a + ab * t;
}

// ---------- 耳切法三角剖分 ----------
namespace EarClipping {
    void CleanPolygon(Polygon& p) {
        int n = p.vertices.size();
        if (n < 3) return;
        double area = 0;
        for (int i = 0; i < n; ++i)
            area += p.vertices[i].Cross(p.vertices[(i + 1) % n]);
        if (area < 0) reverse(p.vertices.begin(), p.vertices.end());

        vector<Vector2D> res;
        for (int i = 0; i < n; ++i) {
            Vector2D prev = p.vertices[(i - 1 + n) % n];
            Vector2D curr = p.vertices[i];
            Vector2D next = p.vertices[(i + 1) % n];
            if (fabs(Cross(prev, curr, next)) > EPS)
                res.push_back(curr);
        }
        p.vertices = res;
    }

    bool IsInsideTriangle(const Vector2D& pt, const Vector2D& v1,
                          const Vector2D& v2, const Vector2D& v3) {
        double d1 = Cross(v1, v2, pt);
        double d2 = Cross(v2, v3, pt);
        double d3 = Cross(v3, v1, pt);
        bool has_neg = (d1 < -EPS) || (d2 < -EPS) || (d3 < -EPS);
        bool has_pos = (d1 > EPS) || (d2 > EPS) || (d3 > EPS);
        return !(has_neg && has_pos);
    }

    vector<Polygon> Triangulate(const Polygon& poly) {
        vector<Polygon> triangles;
        vector<Vector2D> V = poly.vertices;
        int n = V.size();
        if (n < 3) return triangles;
        if (n == 3) { triangles.push_back(poly); return triangles; }

        int count = 2 * n;
        for (int v = n - 1; V.size() > 2;) {
            if (count-- <= 0) break;
            int u = v; if (u >= (int)V.size()) u = 0;
            v = u + 1; if (v >= (int)V.size()) v = 0;
            int w = v + 1; if (w >= (int)V.size()) w = 0;

            if (Cross(V[u], V[v], V[w]) > EPS) {
                bool isEar = true;
                for (size_t i = 0; i < V.size(); i++) {
                    if (i == u || i == v || i == w) continue;
                    if (IsInsideTriangle(V[i], V[u], V[v], V[w])) {
                        isEar = false; break;
                    }
                }
                if (isEar) {
                    triangles.push_back(Polygon({V[u], V[v], V[w]}));
                    V.erase(V.begin() + v);
                    v = u;
                }
            }
        }
        return triangles;
    }

    vector<Polygon> Decompose(const Polygon& poly) {
        Polygon p = poly;
        CleanPolygon(p);
        return Triangulate(p);
    }
}

// ---------- 自适应网格分解 ----------
namespace AdaptiveGrid {
    struct Rect {
        double xmin, ymin, xmax, ymax;
        bool operator<(const Rect& o) const {
            if (fabs(xmin - o.xmin) > EPS) return xmin < o.xmin;
            if (fabs(ymin - o.ymin) > EPS) return ymin < o.ymin;
            if (fabs(xmax - o.xmax) > EPS) return xmax < o.xmax;
            return ymax < o.ymax - EPS;
        }
    };

    static bool SegmentsIntersect(const Vector2D& a1, const Vector2D& a2,
                                   const Vector2D& b1, const Vector2D& b2) {
        auto orient = [](const Vector2D& p, const Vector2D& q, const Vector2D& r) -> int {
            double val = (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
            if (fabs(val) < 1e-12) return 0;
            return (val > 0) ? 1 : -1;
        };
        int o1 = orient(a1, a2, b1);
        int o2 = orient(a1, a2, b2);
        int o3 = orient(b1, b2, a1);
        int o4 = orient(b1, b2, a2);
        if (o1 != o2 && o3 != o4) return true;
        return false;
    }

    static vector<pair<Vector2D, Vector2D>> RectEdges(const Rect& r) {
        return {
            {{r.xmin, r.ymin}, {r.xmax, r.ymin}},
            {{r.xmax, r.ymin}, {r.xmax, r.ymax}},
            {{r.xmax, r.ymax}, {r.xmin, r.ymax}},
            {{r.xmin, r.ymax}, {r.xmin, r.ymin}}
        };
    }

    static bool RectIntersectsPolygon(const Rect& r, const Polygon& poly) {
        auto edges = RectEdges(r);
        int n = poly.vertices.size();
        for (const auto& re : edges) {
            for (int i = 0; i < n; ++i) {
                if (SegmentsIntersect(re.first, re.second,
                                      poly.vertices[i], poly.vertices[(i+1)%n]))
                    return true;
            }
        }
        return false;
    }

    static bool RectInsidePolygon(const Rect& r, const Polygon& poly) {
        Vector2D center((r.xmin + r.xmax) * 0.5, (r.ymin + r.ymax) * 0.5);
        if (!PointInPolygon(center, poly)) return false;
        return !RectIntersectsPolygon(r, poly);
    }

    static bool RectOutsidePolygon(const Rect& r, const Polygon& poly) {
        Vector2D center((r.xmin + r.xmax) * 0.5, (r.ymin + r.ymax) * 0.5);
        if (PointInPolygon(center, poly)) return false;
        return !RectIntersectsPolygon(r, poly);
    }

    static void Subdivide(const Rect& rect, const Polygon& poly,
                          double min_cell_size, vector<Rect>& result) {
        double width = rect.xmax - rect.xmin;
        double height = rect.ymax - rect.ymin;

        if (RectInsidePolygon(rect, poly)) {
            result.push_back(rect);
            return;
        }
        if (RectOutsidePolygon(rect, poly)) {
            return;
        }
        if (width <= min_cell_size && height <= min_cell_size) {
            result.push_back(rect);
            return;
        }

        double mid_x = (rect.xmin + rect.xmax) * 0.5;
        double mid_y = (rect.ymin + rect.ymax) * 0.5;
        Rect subs[4] = {
            {rect.xmin, rect.ymin, mid_x, mid_y},
            {mid_x, rect.ymin, rect.xmax, mid_y},
            {mid_x, mid_y, rect.xmax, rect.ymax},
            {rect.xmin, mid_y, mid_x, rect.ymax}
        };
        for (const auto& sub : subs) {
            if (sub.xmax - sub.xmin > 1e-12 && sub.ymax - sub.ymin > 1e-12)
                Subdivide(sub, poly, min_cell_size, result);
        }
    }

    static bool CanMergeHorizontally(const Rect& r1, const Rect& r2) {
        double h1 = r1.ymax - r1.ymin;
        double h2 = r2.ymax - r2.ymin;
        if (fabs(h1 - h2) > 1e-12) return false;
        if (fabs(r1.ymin - r2.ymin) > 1e-12 || fabs(r1.ymax - r2.ymax) > 1e-12) return false;
        if (fabs(r1.xmax - r2.xmin) > 1e-12) return false;
        return true;
    }

    static bool CanMergeVertically(const Rect& r1, const Rect& r2) {
        double w1 = r1.xmax - r1.xmin;
        double w2 = r2.xmax - r2.xmin;
        if (fabs(w1 - w2) > 1e-12) return false;
        if (fabs(r1.xmin - r2.xmin) > 1e-12 || fabs(r1.xmax - r2.xmax) > 1e-12) return false;
        if (fabs(r1.ymax - r2.ymin) > 1e-12) return false;
        return true;
    }

    static vector<Rect> MergeRectangles(vector<Rect> rects) {
        if (rects.size() <= 1) return rects;
        set<Rect> rectSet(rects.begin(), rects.end());

        bool changed = true;
        int max_iter = 10, iter = 0;

        while (changed && iter < max_iter) {
            changed = false;

            map<pair<long long, long long>, vector<Rect>> hgroups;
            for (const auto& r : rectSet) {
                long long y1 = llround(r.ymin * 1e10);
                long long y2 = llround(r.ymax * 1e10);
                hgroups[{y1, y2}].push_back(r);
            }

            set<Rect> afterHoriz;
            for (auto& kv : hgroups) {
                auto& group = kv.second;
                sort(group.begin(), group.end(), [](const Rect& a, const Rect& b) {
                    return a.xmin < b.xmin - EPS;
                });
                Rect cur = group[0];
                for (size_t i = 1; i < group.size(); ++i) {
                    if (CanMergeHorizontally(cur, group[i])) {
                        cur.xmax = group[i].xmax;
                        changed = true;
                    } else {
                        afterHoriz.insert(cur);
                        cur = group[i];
                    }
                }
                afterHoriz.insert(cur);
            }

            map<pair<long long, long long>, vector<Rect>> vgroups;
            for (const auto& r : afterHoriz) {
                long long x1 = llround(r.xmin * 1e10);
                long long x2 = llround(r.xmax * 1e10);
                vgroups[{x1, x2}].push_back(r);
            }

            rectSet.clear();
            for (auto& kv : vgroups) {
                auto& group = kv.second;
                sort(group.begin(), group.end(), [](const Rect& a, const Rect& b) {
                    return a.ymin < b.ymin - EPS;
                });
                Rect cur = group[0];
                for (size_t i = 1; i < group.size(); ++i) {
                    if (CanMergeVertically(cur, group[i])) {
                        cur.ymax = group[i].ymax;
                        changed = true;
                    } else {
                        rectSet.insert(cur);
                        cur = group[i];
                    }
                }
                rectSet.insert(cur);
            }
            iter++;
        }

        return vector<Rect>(rectSet.begin(), rectSet.end());
    }

    vector<Polygon> Decompose(const Polygon& poly, double min_cell_size = 0.04) {
        if (poly.vertices.size() < 3) return {poly};
        double min_x = INF, max_x = -INF, min_y = INF, max_y = -INF;
        for (const auto& v : poly.vertices) {
            min_x = min(min_x, v.x); max_x = max(max_x, v.x);
            min_y = min(min_y, v.y); max_y = max(max_y, v.y);
        }
        vector<Rect> raw;
        Subdivide({min_x, min_y, max_x, max_y}, poly, min_cell_size, raw);
        auto merged = MergeRectangles(raw);
        vector<Polygon> result;
        for (const auto& r : merged) {
            Polygon p;
            p.vertices = {
                {r.xmin, r.ymin}, {r.xmax, r.ymin},
                {r.xmax, r.ymax}, {r.xmin, r.ymax}
            };
            result.push_back(p);
        }
        return result;
    }
}

// ---------- 真正的二维几何布尔并集 ----------
namespace BooleanUnion {
    struct EdgeInfo {
        Vector2D a, b;
        bool isHole;
        bool visited;
        EdgeInfo() : isHole(false), visited(false) {}
        EdgeInfo(const Vector2D& a_, const Vector2D& b_, bool hole=false)
            : a(a_), b(b_), isHole(hole), visited(false) {}
    };

    struct PolygonWithHoles {
        Polygon outer;
        vector<Polygon> holes;
    };

    static long long HashPoint(const Vector2D& p) {
        long long hx = llround(p.x * 1e9);
        long long hy = llround(p.y * 1e9);
        return (hx * 1000003LL) ^ (hy + 0x9e3779b97f4a7c15LL);
    }

    static void CollectIntersections(const Vector2D& a1, const Vector2D& a2,
                                     const Vector2D& b1, const Vector2D& b2,
                                     vector<double>& outT) {
        Vector2D r = a2 - a1;
        Vector2D s = b2 - b1;
        double rxs = r.Cross(s);
        Vector2D diff = b1 - a1;

        if (fabs(rxs) < EPS) {
            if (fabs(diff.Cross(r)) < EPS) {
                double rdotr = r.Dot(r);
                if (rdotr < EPS) return;
                double t0 = (b1 - a1).Dot(r) / rdotr;
                double t1 = (b2 - a1).Dot(r) / rdotr;
                if (t0 > t1) swap(t0, t1);
                double lo = max(0.0, t0);
                double hi = min(1.0, t1);
                if (hi > lo + EPS) {
                    if (lo > EPS) outT.push_back(lo);
                    if (hi < 1.0 - EPS) outT.push_back(hi);
                }
            }
        } else {
            double t = diff.Cross(s) / rxs;
            double u = diff.Cross(r) / rxs;
            if (t > EPS && t < 1.0 - EPS && u > -EPS && u < 1.0 + EPS) {
                outT.push_back(t);
            }
        }
    }

    static vector<EdgeInfo> BuildBoundaryEdges(const vector<Polygon>& polys) {
        vector<pair<Vector2D, Vector2D>> rawEdges;
        for (const auto& poly : polys) {
            int n = poly.vertices.size();
            for (int i = 0; i < n; ++i) {
                rawEdges.push_back({poly.vertices[i], poly.vertices[(i+1)%n]});
            }
        }

        int M = rawEdges.size();
        vector<vector<double>> splits(M);
        for (int i = 0; i < M; ++i) splits[i] = {0.0, 1.0};

        for (int i = 0; i < M; ++i) {
            for (int j = i + 1; j < M; ++j) {
                vector<double> tvals, uvals;
                CollectIntersections(rawEdges[i].first, rawEdges[i].second,
                                     rawEdges[j].first, rawEdges[j].second, tvals);
                CollectIntersections(rawEdges[j].first, rawEdges[j].second,
                                     rawEdges[i].first, rawEdges[i].second, uvals);
                for (double t : tvals)
                    if (t > EPS && t < 1.0 - EPS) splits[i].push_back(t);
                for (double u : uvals)
                    if (u > EPS && u < 1.0 - EPS) splits[j].push_back(u);
            }
        }

        map<pair<long long, long long>, int> edgeMap;
        vector<EdgeInfo> candidates;

        for (int i = 0; i < M; ++i) {
            auto& ts = splits[i];
            sort(ts.begin(), ts.end());
            for (size_t k = 0; k + 1 < ts.size(); ++k) {
                if (ts[k+1] - ts[k] < EPS) continue;
                Vector2D p1 = rawEdges[i].first + (rawEdges[i].second - rawEdges[i].first) * ts[k];
                Vector2D p2 = rawEdges[i].first + (rawEdges[i].second - rawEdges[i].first) * ts[k+1];
                if ((p2 - p1).Length2() < EPS * EPS) continue;

                long long h1 = HashPoint(p1);
                long long h2 = HashPoint(p2);
                auto key = make_pair(h1, h2);
                if (edgeMap.count(key)) continue;
                edgeMap[key] = 1;
                candidates.emplace_back(p1, p2);
            }
        }

        vector<EdgeInfo> boundary;
        for (auto& e : candidates) {
            Vector2D mid = (e.a + e.b) * 0.5;
            Vector2D dir = e.b - e.a;
            double len = dir.Length();
            if (len < EPS) continue;
            Vector2D normal(-dir.y / len, dir.x / len);

            Vector2D left = mid + normal * 1e-5;
            Vector2D right = mid - normal * 1e-5;

            bool leftIn = false, rightIn = false;
            for (const auto& poly : polys) {
                if (!leftIn && PointInConvexPolygonStrict(left, poly)) leftIn = true;
                if (!rightIn && PointInConvexPolygonStrict(right, poly)) rightIn = true;
                if (leftIn && rightIn) break;
            }

            if (leftIn && !rightIn) {
                e.isHole = false;
                boundary.push_back(e);
            } else if (!leftIn && rightIn) {
                e.isHole = true;
                boundary.push_back(e);
            }
        }
        return boundary;
    }

    static vector<PolygonWithHoles> ComputeUnion(const vector<Polygon>& polys) {
        auto edges = BuildBoundaryEdges(polys);
        int E = edges.size();
        if (E == 0) return {};

        unordered_map<long long, vector<int>> adj;
        for (int i = 0; i < E; ++i) {
            adj[HashPoint(edges[i].a)].push_back(i);
        }

        vector<bool> used(E, false);
        vector<Polygon> outerLoops, holeLoops;

        for (int start = 0; start < E; ++start) {
            if (used[start]) continue;

            vector<Vector2D> loop;
            int cur = start;
            used[cur] = true;
            loop.push_back(edges[cur].a);
            bool isHole = edges[cur].isHole;

            const int MAX_STEP = E * 2;
            int step = 0;

            while (step++ < MAX_STEP) {
                Vector2D currPt = edges[cur].b;
                loop.push_back(currPt);

                if ((currPt - edges[start].a).Length2() < EPS * EPS) {
                    break;
                }

                long long h = HashPoint(currPt);
                auto it = adj.find(h);
                if (it == adj.end()) break;

                int nextEdge = -1;
                Vector2D inDir = edges[cur].b - edges[cur].a;
                double bestAngle = isHole ? 1e100 : -1e100;

                for (int idx : it->second) {
                    if (used[idx]) continue;
                    if (edges[idx].isHole != isHole) continue;
                    if ((edges[idx].a - currPt).Length2() > EPS * EPS) continue;

                    Vector2D outDir = edges[idx].b - edges[idx].a;
                    double cross = inDir.Cross(outDir);
                    double dot = inDir.Dot(outDir);
                    double angle = atan2(cross, dot);

                    if (isHole) {
                        if (angle < bestAngle) { bestAngle = angle; nextEdge = idx; }
                    } else {
                        if (angle > bestAngle) { bestAngle = angle; nextEdge = idx; }
                    }
                }

                if (nextEdge == -1) break;
                cur = nextEdge;
                used[cur] = true;
            }

            if (loop.size() >= 3) {
                if ((loop.back() - loop.front()).Length2() < EPS * EPS)
                    loop.pop_back();
                if (loop.size() >= 3) {
                    Polygon p; p.vertices = loop;
                    if (isHole) holeLoops.push_back(p);
                    else outerLoops.push_back(p);
                }
            }
        }

        vector<PolygonWithHoles> result;
        for (auto& outer : outerLoops) {
            PolygonWithHoles pwh;
            pwh.outer = outer;
            for (auto& hole : holeLoops) {
                if (PointInPolygon(hole.vertices[0], outer))
                    pwh.holes.push_back(hole);
            }
            result.push_back(pwh);
        }
        return result;
    }
}

// ---------- 快速查询数据结构 ----------
struct FastEdge {
    double ax, ay, bx, by;
    double dx, dy;
    double invLen2;
};

alignas(64) vector<FastEdge> g_edges;
alignas(64) vector<double> g_aabb_minx, g_aabb_miny, g_aabb_maxx, g_aabb_maxy;

void BuildFastEdges(const vector<BooleanUnion::PolygonWithHoles>& unions) {
    g_edges.clear();
    g_aabb_minx.clear(); g_aabb_miny.clear();
    g_aabb_maxx.clear(); g_aabb_maxy.clear();

    for (const auto& pwh : unions) {
        double minx = INF, miny = INF, maxx = -INF, maxy = -INF;

        // 外边界
        const auto& outer = pwh.outer.vertices;
        int n = outer.size();
        for (int i = 0; i < n; ++i) {
            const Vector2D& a = outer[i];
            const Vector2D& b = outer[(i+1)%n];
            if (a.x < minx) minx = a.x; if (a.y < miny) miny = a.y;
            if (a.x > maxx) maxx = a.x; if (a.y > maxy) maxy = a.y;
            double dx = b.x - a.x, dy = b.y - a.y;
            double len2 = dx*dx + dy*dy;
            if (len2 < 1e-18) continue;
            g_edges.push_back({a.x, a.y, b.x, b.y, dx, dy, 1.0/len2});
        }

        // 洞边界
        for (const auto& hole : pwh.holes) {
            const auto& verts = hole.vertices;
            int m = verts.size();
            for (int i = 0; i < m; ++i) {
                const Vector2D& a = verts[i];
                const Vector2D& b = verts[(i+1)%m];
                if (a.x < minx) minx = a.x; if (a.y < miny) miny = a.y;
                if (a.x > maxx) maxx = a.x; if (a.y > maxy) maxy = a.y;
                double dx = b.x - a.x, dy = b.y - a.y;
                double len2 = dx*dx + dy*dy;
                if (len2 < 1e-18) continue;
                g_edges.push_back({a.x, a.y, b.x, b.y, dx, dy, 1.0/len2});
            }
        }

        g_aabb_minx.push_back(minx); g_aabb_miny.push_back(miny);
        g_aabb_maxx.push_back(maxx); g_aabb_maxy.push_back(maxy);
    }
}

// ---------- 合并查询（inside + closest）----------
Vector2D QueryInsideAndPush(const Vector2D& q) {
    // 快速AABB拒绝
    int numComp = g_aabb_minx.size();
    bool inAABB = false;
    #pragma GCC unroll 4
    for (int i = 0; i < numComp; ++i) {
        if (q.x >= g_aabb_minx[i] && q.x <= g_aabb_maxx[i] &&
            q.y >= g_aabb_miny[i] && q.y <= g_aabb_maxy[i]) {
            inAABB = true;
            break;
        }
    }
    if (!inAABB) return Vector2D(0, 0);

    bool inside = false;
    double minDistSq = INF;
    Vector2D bestPt(0, 0);

    const FastEdge* edges = g_edges.data();
    size_t E = g_edges.size();

    #pragma GCC ivdep
    for (size_t i = 0; i < E; ++i) {
        const FastEdge& e = edges[i];

        // 射线法（向右水平）
        if ((e.ay > q.y) != (e.by > q.y)) {
            double intersectX = e.ax + e.dx * (q.y - e.ay) / e.dy;
            if (q.x < intersectX) inside = !inside;
        }

        // 线段最近点
        double lx = q.x - e.ax;
        double ly = q.y - e.ay;
        double t = (lx * e.dx + ly * e.dy) * e.invLen2;
        double ct = (t > 1.0) ? 1.0 : (t < 0.0 ? 0.0 : t);
        double cx = e.ax + ct * e.dx;
        double cy = e.ay + ct * e.dy;
        double dx = q.x - cx, dy = q.y - cy;
        double dsq = dx*dx + dy*dy;
        if (dsq < minDistSq) {
            minDistSq = dsq;
            bestPt = Vector2D(cx, cy);
        }
    }

    if (inside)
        return bestPt - q;
    return Vector2D(0, 0);
}

// ---------- 极速输出系统 ----------
constexpr size_t OUTBUF_SIZE = 1 << 25;   // 33 MB
alignas(64) char outBuf[OUTBUF_SIZE];
char* outPtr = outBuf;

void fastWrite5(double v) {
    double factor = 1e5;
    long long scaled;
    if (v >= 0) {
        scaled = (long long)ceil(v * factor - 1e-9);
    } else {
        scaled = (long long)floor(v * factor + 1e-9);
    }
    if (v < 0) {
        *outPtr++ = '-';
        scaled = -scaled;
    }
    int int_part = (int)(scaled / 100000);
    int frac_part = (int)(scaled % 100000);

    if (int_part == 0) {
        *outPtr++ = '0';
    } else {
        char tmp[12]; int pos = 0;
        while (int_part) { tmp[pos++] = '0' + (int_part % 10); int_part /= 10; }
        while (pos--) *outPtr++ = tmp[pos];
    }
    *outPtr++ = '.';
    for (int div = 10000; div >= 1; div /= 10)
        *outPtr++ = '0' + ((frac_part / div) % 10);
}

// ---------- 预处理 ----------
vector<BooleanUnion::PolygonWithHoles> g_unionResult;

vector<Polygon> DecomposePolygon(const Polygon& poly) {
    int n = poly.vertices.size();
    if (n < 30)
        return EarClipping::Decompose(poly);
    else
        return AdaptiveGrid::Decompose(poly, 0.1);
}

Polygon MinkowskiDifferenceConvex(const Polygon& A, const Polygon& B) {
    vector<Vector2D> pts;
    pts.reserve(A.vertices.size() * B.vertices.size());
    for (const auto& a : A.vertices)
        for (const auto& b : B.vertices)
            pts.push_back(a - b);
    auto hull = ConvexHull(pts);
    Polygon res;
    res.vertices = hull;
    if (res.vertices.size() >= 3)
        res.EnsureCounterClockwise();
    return res;
}

void PreProcess() {
    auto pieces1 = DecomposePolygon(polygon1);
    auto pieces2 = DecomposePolygon(polygon2);

    vector<Polygon> subNFPs;
    for (const auto& p1 : pieces1)
        for (const auto& p2 : pieces2) {
            auto nfp = MinkowskiDifferenceConvex(p1, p2);
            if (nfp.vertices.size() >= 3)
                subNFPs.push_back(nfp);
        }

    g_unionResult = BooleanUnion::ComputeUnion(subNFPs);
    BuildFastEdges(g_unionResult);
}

// ---------- 主函数 ----------
int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    cin >> n1 >> n2;
    if (n1 <= 0 || n2 <= 0) {
        cerr << "Input error: invalid polygon size\n";
        return 1;
    }
    polygon1.vertices.resize(n1);
    for (int i = 0; i < n1; ++i) cin >> polygon1.vertices[i].x >> polygon1.vertices[i].y;
    polygon2.vertices.resize(n2);
    for (int i = 0; i < n2; ++i) cin >> polygon2.vertices[i].x >> polygon2.vertices[i].y;

    string okResp;
    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Protocol error: expected OK\n";
        return 0;
    }

    PreProcess();

    // 输出第一个 OK 到缓冲区
    outPtr += sprintf(outPtr, "OK\n");

    cin >> m;
    testCases.resize(m);
    for (int i = 0; i < m; ++i) cin >> testCases[i].x >> testCases[i].y;
    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Protocol error: expected OK after testcases\n";
        return 0;
    }

    outPtr += sprintf(outPtr, "%d\n", m);

    // 查询循环（计时核心）
    for (int i = 0; i < m; ++i) {
        Vector2D res = QueryInsideAndPush(testCases[i]);
        fastWrite5(res.x);
        *outPtr++ = ' ';
        fastWrite5(res.y);
        *outPtr++ = '\n';
    }

    outPtr += sprintf(outPtr, "OK\n");
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);

    return 0;
}