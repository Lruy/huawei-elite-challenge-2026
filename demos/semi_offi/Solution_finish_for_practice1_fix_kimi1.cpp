#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <set>
#include <queue>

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

// 输出向上取整至5位小数
double ceil_to_5decimals(double val) {
    double factor = 1e5;
    if (val >= 0)
        return ceil(val * factor - EPS) / factor;
    else
        return floor(val * factor + EPS) / factor;
}

// ---------- 全局变量 ----------
int n1, n2, m;
Polygon polygon1, polygon2;
vector<Vector2D> testCases;

// ---------- 通用几何工具 ----------

// 凸包（单调链）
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

// 点在简单多边形内（射线法）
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

// 点在凸多边形内（严格内部，用于布尔并集边筛选）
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

// 点在凸多边形内或边上（用于查询）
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

// 线段最近点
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

            // 水平合并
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

            // 垂直合并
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
        bool isHole;      // true: 洞边界（顺时针方向）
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

    // 收集边 a1->a2 与 b1->b2 的交点参数 t（在 a 边上，0<t<1）
    static void CollectIntersections(const Vector2D& a1, const Vector2D& a2,
                                     const Vector2D& b1, const Vector2D& b2,
                                     vector<double>& outT) {
        Vector2D r = a2 - a1;
        Vector2D s = b2 - b1;
        double rxs = r.Cross(s);
        Vector2D diff = b1 - a1;

        if (fabs(rxs) < EPS) {
            // 平行或共线
            if (fabs(diff.Cross(r)) < EPS) {
                // 共线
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

    // 构建并集边界边（含洞边界）
    static vector<EdgeInfo> BuildBoundaryEdges(const vector<Polygon>& polys) {
        // 1. 收集所有原始边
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

        // 2. 两两求交，收集打断参数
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

        // 3. 生成打断后的小边，去重同向边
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
                if (edgeMap.count(key)) continue; // 同向重复，跳过
                edgeMap[key] = 1;
                candidates.emplace_back(p1, p2);
            }
        }

        // 4. 左右测试筛选真正的边界边
        vector<EdgeInfo> boundary;
        for (auto& e : candidates) {
            Vector2D mid = (e.a + e.b) * 0.5;
            Vector2D dir = e.b - e.a;
            double len = dir.Length();
            if (len < EPS) continue;
            Vector2D normal(-dir.y / len, dir.x / len); // 左侧单位法向量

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
                e.isHole = true;  // 洞边界：左侧外部，右侧内部（顺时针）
                boundary.push_back(e);
            }
        }
        return boundary;
    }

    // 追踪多边形环
    static vector<PolygonWithHoles> ComputeUnion(const vector<Polygon>& polys) {
        auto edges = BuildBoundaryEdges(polys);
        int E = edges.size();
        if (E == 0) return {};

        // 构建邻接表：顶点hash -> 出边索引列表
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
                    break; // 环闭合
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
                // 移除首尾重复的闭合点
                if ((loop.back() - loop.front()).Length2() < EPS * EPS)
                    loop.pop_back();
                if (loop.size() >= 3) {
                    Polygon p; p.vertices = loop;
                    if (isHole) holeLoops.push_back(p);
                    else outerLoops.push_back(p);
                }
            }
        }

        // 将洞分配到对应的外边界内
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

    // 查询点是否在并集内部（不在洞内）
    static bool PointInUnion(const Vector2D& p, const vector<PolygonWithHoles>& unions) {
        for (const auto& pwh : unions) {
            if (PointInPolygon(p, pwh.outer)) {
                bool inHole = false;
                for (const auto& hole : pwh.holes) {
                    if (PointInPolygon(p, hole)) { inHole = true; break; }
                }
                if (!inHole) return true;
            }
        }
        return false;
    }

    // 查询点到并集边界的最近点
    static Vector2D ClosestPointOnUnionBoundary(const Vector2D& p,
                                                 const vector<PolygonWithHoles>& unions) {
        double minDistSq = INF;
        Vector2D bestPt(0, 0);
        for (const auto& pwh : unions) {
            int n = pwh.outer.vertices.size();
            for (int i = 0; i < n; ++i) {
                Vector2D c = ClosestPointOnSegment(p, pwh.outer.vertices[i],
                                                      pwh.outer.vertices[(i+1)%n]);
                double dsq = (c - p).Length2();
                if (dsq < minDistSq) { minDistSq = dsq; bestPt = c; }
            }
            for (const auto& hole : pwh.holes) {
                int m = hole.vertices.size();
                for (int i = 0; i < m; ++i) {
                    Vector2D c = ClosestPointOnSegment(p, hole.vertices[i],
                                                          hole.vertices[(i+1)%m]);
                    double dsq = (c - p).Length2();
                    if (dsq < minDistSq) { minDistSq = dsq; bestPt = c; }
                }
            }
        }
        return bestPt;
    }
}

// ---------- 竞赛级查询优化（内存换时间，极致常数） ----------
extern vector<BooleanUnion::PolygonWithHoles> g_unionResult;
namespace QueryOpt {
    struct EdgeRef {
        Vector2D a, b;
    };

    struct Grid {
        double min_x, min_y, cell_size;
        int W, H;
        vector<int> cells;
        vector<int> edges;
        vector<EdgeRef> pool;

        inline pair<int,int> cellRange(int x, int y) const {
            int idx = y * W + x;
            return {cells[idx], cells[idx + 1]};
        }
    } g_grid;

    struct BBox {
        double min_x, min_y, max_x, max_y;
    };
    vector<BBox> g_bboxes;

    inline bool inBBox(double x, double y, const BBox& b) {
        return x >= b.min_x && x <= b.max_x && y >= b.min_y && y <= b.max_y;
    }

    void Build(const vector<BooleanUnion::PolygonWithHoles>& unions) {
        g_bboxes.clear();
        vector<EdgeRef> all_edges;

        for (const auto& pwh : unions) {
            BBox box{INF, INF, -INF, -INF};
            int n = pwh.outer.vertices.size();
            for (int i = 0; i < n; ++i) {
                Vector2D a = pwh.outer.vertices[i];
                Vector2D b = pwh.outer.vertices[(i+1)%n];
                all_edges.push_back({a, b});
                box.min_x = min(box.min_x, min(a.x, b.x));
                box.min_y = min(box.min_y, min(a.y, b.y));
                box.max_x = max(box.max_x, max(a.x, b.x));
                box.max_y = max(box.max_y, max(a.y, b.y));
            }
            for (const auto& hole : pwh.holes) {
                int m = hole.vertices.size();
                for (int i = 0; i < m; ++i) {
                    Vector2D a = hole.vertices[i];
                    Vector2D b = hole.vertices[(i+1)%m];
                    all_edges.push_back({a, b});
                    box.min_x = min(box.min_x, min(a.x, b.x));
                    box.min_y = min(box.min_y, min(a.y, b.y));
                    box.max_x = max(box.max_x, max(a.x, b.x));
                    box.max_y = max(box.max_y, max(a.y, b.y));
                }
            }
            g_bboxes.push_back(box);
        }

        int E = (int)all_edges.size();
        if (E == 0) {
            g_grid.W = g_grid.H = 0;
            return;
        }

        double gxmin = INF, gymin = INF, gxmax = -INF, gymax = -INF;
        for (const auto& e : all_edges) {
            gxmin = min(gxmin, min(e.a.x, e.b.x));
            gymin = min(gymin, min(e.a.y, e.b.y));
            gxmax = max(gxmax, max(e.a.x, e.b.x));
            gymax = max(gymax, max(e.a.y, e.b.y));
        }
        double pad = 1.0;
        gxmin -= pad; gymin -= pad; gxmax += pad; gymax += pad;

        double area = (gxmax - gxmin) * (gymax - gymin);
        double cell_area = area / (E * 2.0 + 1.0);
        double cs = sqrt(cell_area);
        int GW = max(1, (int)((gxmax - gxmin) / cs));
        int GH = max(1, (int)((gymax - gymin) / cs));
        GW = min(max(GW, 32), 1024);
        GH = min(max(GH, 32), 1024);
        cs = max((gxmax - gxmin) / GW, (gymax - gymin) / GH);

        g_grid.min_x = gxmin;
        g_grid.min_y = gymin;
        g_grid.cell_size = cs;
        g_grid.W = GW;
        g_grid.H = GH;
        g_grid.pool = move(all_edges);

        vector<vector<int>> temp(GW * GH);
        for (int i = 0; i < E; ++i) {
            const auto& e = g_grid.pool[i];
            double ex1 = min(e.a.x, e.b.x);
            double ex2 = max(e.a.x, e.b.x);
            double ey1 = min(e.a.y, e.b.y);
            double ey2 = max(e.a.y, e.b.y);
            int x1 = max(0, (int)((ex1 - gxmin) / cs));
            int x2 = min(GW - 1, (int)((ex2 - gxmin) / cs));
            int y1 = max(0, (int)((ey1 - gymin) / cs));
            int y2 = min(GH - 1, (int)((ey2 - gymin) / cs));
            for (int y = y1; y <= y2; ++y)
                for (int x = x1; x <= x2; ++x)
                    temp[y * GW + x].push_back(i);
        }

        g_grid.cells.resize(GW * GH + 1);
        g_grid.cells[0] = 0;
        for (int i = 0; i < GW * GH; ++i)
            g_grid.cells[i + 1] = g_grid.cells[i] + (int)temp[i].size();

        g_grid.edges.resize(g_grid.cells[GW * GH]);
        vector<int> write_pos = g_grid.cells;
        for (int i = 0; i < GW * GH; ++i) {
            for (int eid : temp[i]) {
                g_grid.edges[write_pos[i]++] = eid;
            }
        }
    }

    inline Vector2D ClosestPoint(const Vector2D& p) {
        if (g_grid.pool.empty()) return p;

        double best_dsq = INF;
        Vector2D best = p;

        int cx = (int)((p.x - g_grid.min_x) / g_grid.cell_size);
        int cy = (int)((p.y - g_grid.min_y) / g_grid.cell_size);
        cx = max(0, min(g_grid.W - 1, cx));
        cy = max(0, min(g_grid.H - 1, cy));

        for (int r = 0; ; ++r) {
            bool any = false;
            bool all_pruned = true;

            int ys = max(0, cy - r);
            int ye = min(g_grid.H - 1, cy + r);
            int xs = max(0, cx - r);
            int xe = min(g_grid.W - 1, cx + r);

            for (int gy = ys; gy <= ye; ++gy) {
                for (int gx = xs; gx <= xe; ++gx) {
                    if (abs(gx - cx) != r && abs(gy - cy) != r) continue;
                    any = true;

                    double cminx = g_grid.min_x + gx * g_grid.cell_size;
                    double cmaxx = cminx + g_grid.cell_size;
                    double cminy = g_grid.min_y + gy * g_grid.cell_size;
                    double cmaxy = cminy + g_grid.cell_size;

                    double dx = 0, dy = 0;
                    if (p.x < cminx) dx = p.x - cminx;
                    else if (p.x > cmaxx) dx = p.x - cmaxx;
                    if (p.y < cminy) dy = p.y - cminy;
                    else if (p.y > cmaxy) dy = p.y - cmaxy;
                    double d2 = dx * dx + dy * dy;

                    if (d2 >= best_dsq) continue;
                    all_pruned = false;

                    pair<int,int> lr = g_grid.cellRange(gx, gy);
                    int L = lr.first;
                    int R = lr.second;
                    for (int idx = L; idx < R; ++idx) {
                        const auto& e = g_grid.pool[g_grid.edges[idx]];
                        Vector2D c = ClosestPointOnSegment(p, e.a, e.b);
                        double dsq = (c - p).Length2();
                        if (dsq < best_dsq) {
                            best_dsq = dsq;
                            best = c;
                        }
                    }
                }
            }

            if (!any) break;
            if (r > 0 && all_pruned) break;
        }
        return best;
    }

    inline bool PointInUnion(const Vector2D& p) {
        // 声明全局变量（定义在全局命名空间）
        extern vector<BooleanUnion::PolygonWithHoles> g_unionResult;
        for (size_t i = 0; i < g_bboxes.size(); ++i) {
            if (!inBBox(p.x, p.y, g_bboxes[i])) continue;
            if (PointInPolygon(p, ::g_unionResult[i].outer)) {
                bool in_hole = false;
                for (const auto& hole : ::g_unionResult[i].holes) {
                    if (PointInPolygon(p, hole)) { in_hole = true; break; }
                }
                if (!in_hole) return true;
            }
        }
        return false;
    }
}

// ---------- 主算法管线 ----------

// 凸分解选择器
vector<Polygon> DecomposePolygon(const Polygon& poly) {
    int n = poly.vertices.size();
    if (n < 30) {
        return EarClipping::Decompose(poly);
    } else {
        return AdaptiveGrid::Decompose(poly, 0.1);
    }
}

// 计算两个凸多边形的 Minkowski 差（结果也是凸多边形）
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

// 全局 NFP 并集结果
vector<BooleanUnion::PolygonWithHoles> g_unionResult;

void PreProcess() {
    // 1. 凸分解
    auto pieces1 = DecomposePolygon(polygon1);
    auto pieces2 = DecomposePolygon(polygon2);

    // 2. 计算所有子 NFP（凸的）
    vector<Polygon> subNFPs;
    for (const auto& p1 : pieces1) {
        for (const auto& p2 : pieces2) {
            auto nfp = MinkowskiDifferenceConvex(p1, p2);
            if (nfp.vertices.size() >= 3)
                subNFPs.push_back(nfp);
        }
    }

    // 3. 真正的二维布尔并集
    g_unionResult = BooleanUnion::ComputeUnion(subNFPs);

    // 4. 构建查询加速结构（所有重活前置）
    QueryOpt::Build(g_unionResult);
}

Vector2D GenSolution(const Vector2D& vec) {
    if (g_unionResult.empty()) return Vector2D(0, 0);

    // O(连通分量数) 的 AABB 预筛，常数极小
    if (!QueryOpt::PointInUnion(vec))
        return Vector2D(0, 0);

    // 均匀网格最近点，平均 O(1) ~ O(几十条边)，不再遍历全部边
    Vector2D closest = QueryOpt::ClosestPoint(vec);
    return closest - vec;
}

// ==========================================
// 1. 极速潮汐 I/O (33.5MB 内存一波流)
// ==========================================
constexpr int MAX_Q = 50005;

char outBuf[1 << 25]; 
char* outPtr = outBuf;

inline void skipOK() {
    int ch;
    while ((ch = getchar()) != 'O' && ch != EOF);
    while ((ch = getchar()) != 'K' && ch != EOF);
}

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

// ---------- 主函数 ----------
int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);
    cout << fixed << setprecision(5);

    cin >> n1 >> n2;
    if (n1 <= 0 || n2 <= 0) {
        cerr << "Input data error: the number of vertices of both polygons should be greater than 2\n";
        return 1;
    }
    polygon1.vertices.resize(n1);
    for (int i = 0; i < n1; ++i) cin >> polygon1.vertices[i].x >> polygon1.vertices[i].y;
    polygon2.vertices.resize(n2);
    for (int i = 0; i < n2; ++i) cin >> polygon2.vertices[i].x >> polygon2.vertices[i].y;

    string okResp;
    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Input data error: waiting for OK after obtaining polygons but I get " << okResp << "\n";
        return 0;
    }

    PreProcess();

    testCases.resize(MAX_Q);

    cout << "OK\n";
    cout.flush();

    // cin >> m;
    // testCases.resize(m);
    // for (int i = 0; i < m; ++i) cin >> testCases[i].x >> testCases[i].y;
    // cin >> okResp;
    // if (okResp != "OK") {
    //     cerr << "Input data error: waiting for OK after that I have received all test points but I get " << okResp << "\n";
    //     return 0;
    // }

    // cout << m << "\n";

    // // 批量输出缓冲，内存预分配
    // string out_buf;
    // out_buf.reserve(m * 24);

    // for (int i = 0; i < m; ++i) {
    //     Vector2D res = GenSolution(testCases[i]);
    //     double outX = ceil_to_5decimals(res.x);
    //     double outY = ceil_to_5decimals(res.y);

    //     char tmp[64];
    //     int len = snprintf(tmp, sizeof(tmp), "%.5f %.5f\n", outX, outY);
    //     out_buf.append(tmp, len);
    // }

    // cout << out_buf;

    // cout << "OK\n";
    // cout.flush();

    int m = (int)readDouble();
    for (int i = 0; i < m; ++i) { 
        testCases[i].x = readDouble(); 
        testCases[i].y = readDouble(); 
    }
    skipOK();

    char m_buf[16];
    int m_len = sprintf(m_buf, "%d\n", m);
    for(int i = 0; i < m_len; ++i) *outPtr++ = m_buf[i];

    for (int i = 0; i < m; ++i) {
        Vector2D res = GenSolution(testCases[i]);
        double outX = ceil_to_5decimals(res.x);
        double outY = ceil_to_5decimals(res.y);
        writeDouble5(outX); *outPtr++ = ' ';
        writeDouble5(outY); *outPtr++ = '\n';
    }

    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);

    return 0;
}
