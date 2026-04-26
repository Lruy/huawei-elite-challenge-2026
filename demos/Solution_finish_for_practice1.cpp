#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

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

// 算法选择标志：true 表示使用第二种算法（适用于小边数多边形）
bool useAlgo2 = false;

// ---------- 算法1：直接凸包 + 叉积二分 ----------
namespace Algo1 {
    Polygon D;
    Vector2D polyCenter;
    vector<Vector2D> dirs;
    int polyN;
    double boundingRadiusSq;
    const int LINEAR_THRESHOLD = 16;

    vector<double> edge_A, edge_B, edge_C;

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

    Polygon ComputeMinkowskiDifference(const Polygon& A, const Polygon& B) {
        vector<Vector2D> pts;
        pts.reserve(A.vertices.size() * B.vertices.size());
        for (const auto& a : A.vertices)
            for (const auto& b : B.vertices)
                pts.push_back(a - b);
        vector<Vector2D> hull = ConvexHull(pts);
        Polygon res;
        res.vertices = hull;
        res.EnsureCounterClockwise();
        return res;
    }

    void PreProcess() {
        D = ComputeMinkowskiDifference(polygon1, polygon2);
        polyN = D.vertices.size();
        edge_A.resize(polyN);
        edge_B.resize(polyN);
        edge_C.resize(polyN);

        for (int i = 0; i < polyN; ++i) {
            Vector2D a = D.vertices[i];
            Vector2D b = D.vertices[(i + 1) % polyN];
            Vector2D e = b - a;
            double len = e.Length();
            double nx = -e.y / len;
            double ny = e.x / len;
            edge_A[i] = nx;
            edge_B[i] = ny;
            edge_C[i] = -(nx * a.x + ny * a.y);
        }

        polyCenter = D.GetCenter();
        double maxDistSq = 0;
        for (auto& v : D.vertices) {
            double dx = v.x - polyCenter.x;
            double dy = v.y - polyCenter.y;
            double dsq = dx * dx + dy * dy;
            if (dsq > maxDistSq) maxDistSq = dsq;
        }
        boundingRadiusSq = maxDistSq;

        dirs.resize(polyN);
        for (int i = 0; i < polyN; ++i) {
            dirs[i] = D.vertices[i] - polyCenter;
        }
    }

    Vector2D GenSolution(const Vector2D& vec) {
        double dx = vec.x - polyCenter.x;
        double dy = vec.y - polyCenter.y;
        if (dx * dx + dy * dy > boundingRadiusSq + EPS)
            return Vector2D(0, 0);

        int n = polyN;
        double vx = vec.x, vy = vec.y;

        if (n <= LINEAR_THRESHOLD) {
            double minDist = INF;
            int bestIdx = -1;
            for (int i = 0; i < n; ++i) {
                double dist = edge_A[i] * vx + edge_B[i] * vy + edge_C[i];
                if (dist < minDist) {
                    minDist = dist;
                    bestIdx = i;
                }
            }
            if (minDist >= -EPS && bestIdx != -1) {
                if (minDist < EPS) return Vector2D(0, 0);
                return Vector2D(-minDist * edge_A[bestIdx], -minDist * edge_B[bestIdx]);
            }
            return Vector2D(0, 0);
        }

        Vector2D toCenter = vec - polyCenter;
        if (toCenter.Length2() < EPS) return Vector2D(0, 0);

        int low = 0, high = n;
        while (high - low > 1) {
            int mid = low + (high - low) / 2;
            if (dirs[mid].Cross(toCenter) >= -EPS)
                low = mid;
            else
                high = mid;
        }
        int idx1 = low;
        int idx2 = (low + 1) % n;

        double dist1 = edge_A[idx1] * vx + edge_B[idx1] * vy + edge_C[idx1];
        double dist2 = edge_A[idx2] * vx + edge_B[idx2] * vy + edge_C[idx2];

        if (dist1 >= -EPS && dist2 >= -EPS) {
            double minDist = (dist1 < dist2) ? dist1 : dist2;
            int bestIdx = (dist1 < dist2) ? idx1 : idx2;
            if (minDist < EPS) return Vector2D(0, 0);
            return Vector2D(-minDist * edge_A[bestIdx], -minDist * edge_B[bestIdx]);
        }
        return Vector2D(0, 0);
    }
}

// ---------- 算法2：三角剖分 + 边界融合 ----------
namespace Algo2 {
    struct AABB {
        double min_x, max_x, min_y, max_y;
        AABB() : min_x(1e9), max_x(-1e9), min_y(1e9), max_y(-1e9) {}
        void AddPoint(const Vector2D& p) {
            min_x = min(min_x, p.x); max_x = max(max_x, p.x);
            min_y = min(min_y, p.y); max_y = max(max_y, p.y);
        }
        bool Overlaps(const AABB& other) const {
            if (max_x < other.min_x - EPS || min_x > other.max_x + EPS) return false;
            if (max_y < other.min_y - EPS || min_y > other.max_y + EPS) return false;
            return true;
        }
        bool Contains(const Vector2D& p) const {
            return p.x >= min_x - EPS && p.x <= max_x + EPS &&
                   p.y >= min_y - EPS && p.y <= max_y + EPS;
        }
    };

    struct ConvexPoly {
        vector<Vector2D> vertices;
        AABB box;
        void CalcBounds() {
            for (const auto& v : vertices) box.AddPoint(v);
        }
        bool ContainsStrict(const Vector2D& p) const {
            if (!box.Contains(p)) return false;
            if (p.x <= box.min_x + EPS || p.x >= box.max_x - EPS ||
                p.y <= box.min_y + EPS || p.y >= box.max_y - EPS)
                return false;
            for (size_t i = 0; i < vertices.size(); ++i) {
                Vector2D p1 = vertices[i];
                Vector2D p2 = vertices[(i + 1) % vertices.size()];
                if (Cross(p1, p2, p) <= EPS) return false;
            }
            return true;
        }
    };

    struct Segment { Vector2D a, b; };

    vector<ConvexPoly> minkowski_diffs;
    vector<Segment> valid_boundaries;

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

    ConvexPoly GetConvexHull(vector<Vector2D>& pts) {
        sort(pts.begin(), pts.end(), [](const Vector2D& a, const Vector2D& b) {
            return a.x < b.x - EPS || (fabs(a.x - b.x) <= EPS && a.y < b.y - EPS);
        });
        vector<Vector2D> hull;
        for (int i = 0; i < 2; ++i) {
            int start = hull.size();
            for (const auto& pt : pts) {
                while (hull.size() >= start + 2 &&
                       Cross(hull[hull.size() - 2], hull.back(), pt) <= EPS) {
                    hull.pop_back();
                }
                hull.push_back(pt);
            }
            hull.pop_back();
            reverse(pts.begin(), pts.end());
        }
        if (hull.size() < 3) hull = pts;
        ConvexPoly poly;
        poly.vertices = hull;
        poly.CalcBounds();
        return poly;
    }

    bool GetIntersection(const Vector2D& a, const Vector2D& b,
                         const Vector2D& c, const Vector2D& d, double& t) {
        Vector2D r = b - a;
        Vector2D s = d - c;
        double denom = r.Cross(s);
        if (fabs(denom) < EPS) return false;
        Vector2D c_a = c - a;
        double t_val = c_a.Cross(s) / denom;
        double u_val = c_a.Cross(r) / denom;
        if (t_val >= -EPS && t_val <= 1.0 + EPS && u_val >= -EPS && u_val <= 1.0 + EPS) {
            t = max(0.0, min(1.0, t_val));
            return true;
        }
        return false;
    }

    Vector2D ClosestPointOnSegment(const Vector2D& pt, const Vector2D& a, const Vector2D& b) {
        Vector2D ab = b - a;
        double denom = ab.Dot(ab);
        if (denom < EPS) return a;
        double t = (pt - a).Dot(ab) / denom;
        t = max(0.0, min(1.0, t));
        return a + ab * t;
    }

    void PreProcess() {
        CleanPolygon(polygon1);
        CleanPolygon(polygon2);

        vector<Polygon> tri1 = Triangulate(polygon1);
        vector<Polygon> tri2 = Triangulate(polygon2);

        for (const auto& t1 : tri1) {
            for (const auto& t2 : tri2) {
                vector<Vector2D> pts;
                for (const auto& p1 : t1.vertices)
                    for (const auto& p2 : t2.vertices)
                        pts.push_back(p1 - p2);
                minkowski_diffs.push_back(GetConvexHull(pts));
            }
        }

        struct RawEdge { Vector2D a, b; AABB box; };
        vector<RawEdge> all_edges;
        for (const auto& poly : minkowski_diffs) {
            int sz = poly.vertices.size();
            for (int i = 0; i < sz; ++i) {
                RawEdge edge;
                edge.a = poly.vertices[i];
                edge.b = poly.vertices[(i + 1) % sz];
                edge.box.AddPoint(edge.a);
                edge.box.AddPoint(edge.b);
                all_edges.push_back(edge);
            }
        }

        for (size_t i = 0; i < all_edges.size(); ++i) {
            vector<double> t_vals = {0.0, 1.0};
            const auto& e1 = all_edges[i];
            for (size_t j = 0; j < all_edges.size(); ++j) {
                if (i == j || !e1.box.Overlaps(all_edges[j].box)) continue;
                double t;
                if (GetIntersection(e1.a, e1.b, all_edges[j].a, all_edges[j].b, t))
                    t_vals.push_back(t);
            }
            sort(t_vals.begin(), t_vals.end());
            for (size_t k = 0; k < t_vals.size() - 1; ++k) {
                if (t_vals[k + 1] - t_vals[k] < EPS) continue;
                double mid_t = (t_vals[k] + t_vals[k + 1]) / 2.0;
                Vector2D mid_pt = e1.a + (e1.b - e1.a) * mid_t;

                bool is_inside_any = false;
                for (const auto& poly : minkowski_diffs) {
                    if (poly.ContainsStrict(mid_pt)) {
                        is_inside_any = true;
                        break;
                    }
                }
                if (!is_inside_any) {
                    valid_boundaries.push_back({
                        e1.a + (e1.b - e1.a) * t_vals[k],
                        e1.a + (e1.b - e1.a) * t_vals[k + 1]
                    });
                }
            }
        }
    }

    Vector2D GenSolution(const Vector2D& vec) {
        bool is_colliding = false;
        for (const auto& poly : minkowski_diffs) {
            if (!poly.box.Contains(vec)) continue;
            bool inside_this = true;
            for (size_t i = 0; i < poly.vertices.size(); ++i) {
                Vector2D p1 = poly.vertices[i];
                Vector2D p2 = poly.vertices[(i + 1) % poly.vertices.size()];
                if (Cross(p1, p2, vec) < -EPS) {
                    inside_this = false; break;
                }
            }
            if (inside_this) {
                is_colliding = true;
                break;
            }
        }
        if (!is_colliding) return Vector2D(0, 0);

        double min_dist_sq = INF;
        Vector2D best_mtv(0, 0);
        for (const auto& seg : valid_boundaries) {
            Vector2D closest = ClosestPointOnSegment(vec, seg.a, seg.b);
            Vector2D mtv = closest - vec;
            double dist_sq = mtv.Dot(mtv);
            if (dist_sq < min_dist_sq) {
                min_dist_sq = dist_sq;
                best_mtv = mtv;
            }
        }
        return best_mtv;
    }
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

    // 根据边数选择算法
    useAlgo2 = (n1 < 30 && n2 < 30);

    if (useAlgo2)
        Algo2::PreProcess();
    else
        Algo1::PreProcess();

    cout << "OK\n";
    cout.flush();

    cin >> m;
    testCases.resize(m);
    for (int i = 0; i < m; ++i) cin >> testCases[i].x >> testCases[i].y;
    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Input data error: waiting for OK after that I have received all test points but I get " << okResp << "\n";
        return 0;
    }

    cout << m << "\n";
    for (int i = 0; i < m; ++i) {
        Vector2D res = useAlgo2 ? Algo2::GenSolution(testCases[i])
                                : Algo1::GenSolution(testCases[i]);
        double outX = ceil_to_5decimals(res.x);
        double outY = ceil_to_5decimals(res.y);
        cout << outX << " " << outY << "\n";
    }
    cout << "OK\n";
    cout.flush();

    return 0;
}