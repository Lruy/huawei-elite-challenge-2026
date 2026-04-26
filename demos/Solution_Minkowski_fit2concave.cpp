#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

struct Vector2D;
struct Polygon;

using namespace std;
const double EPS = 1e-9;

struct Vector2D {
    double x, y;

    Vector2D(double x = 0, double y = 0) : x(x), y(y) {}
    Vector2D operator-(const Vector2D& other) const { return Vector2D(x - other.x, y - other.y); }
    Vector2D operator+(const Vector2D& other) const { return Vector2D(x + other.x, y + other.y); }
    Vector2D operator*(double scalar) const { return Vector2D(x * scalar, y * scalar); }
    double Dot(const Vector2D& other) const { return x * other.x + y * other.y; }
    double Length() const { return std::sqrt(x * x + y * y); }
    Vector2D Normalize() const {
        double len = Length();
        if (len == 0) return *this;
        return Vector2D(x / len, y / len);
    }
    Vector2D Perp() const { return Vector2D(-y, x); }
};

struct Polygon {
    std::vector<Vector2D> vertices;
    Polygon() = default;
    Polygon(std::initializer_list<Vector2D> vts) : vertices(vts) {}
    Polygon(std::vector<Vector2D> vts) : vertices(vts) {}
};

int n1 = 0, n2 = 0, m = 0;
Polygon polygon1;
Polygon polygon2;
vector<Vector2D> testCases;

// --- 基础几何辅助函数 ---
double Cross(const Vector2D& a, const Vector2D& b) {
    return a.x * b.y - a.y * b.x;
}
double Cross(const Vector2D& o, const Vector2D& a, const Vector2D& b) {
    return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

// --- 预处理数据结构 ---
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
    // 检查点是否严格在多边形内部（边界不算）
    bool ContainsStrict(const Vector2D& p) const {
        if (!box.Contains(p)) return false;
        if (p.x <= box.min_x + EPS || p.x >= box.max_x - EPS ||
            p.y <= box.min_y + EPS || p.y >= box.max_y - EPS) return false;
        
        for (size_t i = 0; i < vertices.size(); ++i) {
            Vector2D p1 = vertices[i];
            Vector2D p2 = vertices[(i + 1) % vertices.size()];
            if (Cross(p1, p2, p) <= EPS) return false; 
        }
        return true;
    }
};

struct Segment {
    Vector2D a, b;
};

// 全局预处理缓存
vector<ConvexPoly> minkowski_diffs;
vector<Segment> valid_boundaries;

// --- 算法实现 ---

// 标准化为逆时针方向并移除共线点
void CleanPolygon(Polygon& p) {
    int n = p.vertices.size();
    if (n < 3) return;
    double area = 0;
    for (int i = 0; i < n; ++i) {
        area += Cross(p.vertices[i], p.vertices[(i + 1) % n]);
    }
    if (area < 0) std::reverse(p.vertices.begin(), p.vertices.end());

    vector<Vector2D> res;
    for (int i = 0; i < n; ++i) {
        Vector2D prev = p.vertices[(i - 1 + n) % n];
        Vector2D curr = p.vertices[i];
        Vector2D next = p.vertices[(i + 1) % n];
        if (abs(Cross(prev, curr, next)) > EPS) {
            res.push_back(curr);
        }
    }
    p.vertices = res;
}

bool IsInsideTriangle(const Vector2D& pt, const Vector2D& v1, const Vector2D& v2, const Vector2D& v3) {
    double d1 = Cross(v1, v2, pt);
    double d2 = Cross(v2, v3, pt);
    double d3 = Cross(v3, v1, pt);
    bool has_neg = (d1 < -EPS) || (d2 < -EPS) || (d3 < -EPS);
    bool has_pos = (d1 > EPS) || (d2 > EPS) || (d3 > EPS);
    return !(has_neg && has_pos);
}

// 耳切法三角剖分 (支持凹多边形)
vector<Polygon> Triangulate(const Polygon& poly) {
    vector<Polygon> triangles;
    vector<Vector2D> V = poly.vertices;
    int n = V.size();
    if (n < 3) return triangles;
    if (n == 3) { triangles.push_back(poly); return triangles; }

    int count = 2 * n; 
    for (int v = n - 1; V.size() > 2; ) {
        if (count-- <= 0) break; // 防止异常输入死循环
        int u = v; if (u >= V.size()) u = 0;
        v = u + 1; if (v >= V.size()) v = 0;
        int w = v + 1; if (w >= V.size()) w = 0;

        if (Cross(V[u], V[v], V[w]) > EPS) { // 凸角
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

// 凸包算法 (Graham Scan 变体 - 单调链)
ConvexPoly GetConvexHull(vector<Vector2D>& pts) {
    sort(pts.begin(), pts.end(), [](const Vector2D& a, const Vector2D& b) {
        return a.x < b.x - EPS || (abs(a.x - b.x) <= EPS && a.y < b.y - EPS);
    });
    vector<Vector2D> hull;
    for (int i = 0; i < 2; ++i) {
        int start = hull.size();
        for (const auto& pt : pts) {
            while (hull.size() >= start + 2 && Cross(hull[hull.size() - 2], hull.back(), pt) <= EPS) {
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

// 线段相交检测，求 t 参数
bool GetIntersection(const Vector2D& a, const Vector2D& b, const Vector2D& c, const Vector2D& d, double& t) {
    Vector2D r = b - a;
    Vector2D s = d - c;
    double denom = Cross(r, s);
    if (abs(denom) < EPS) return false; 
    Vector2D c_a = c - a;
    double t_val = Cross(c_a, s) / denom;
    double u_val = Cross(c_a, r) / denom;
    if (t_val >= -EPS && t_val <= 1.0 + EPS && u_val >= -EPS && u_val <= 1.0 + EPS) {
        t = std::max(0.0, std::min(1.0, t_val));
        return true;
    }
    return false;
}

// 选手在规定的时间内进行预处理，完成后返回OK
void PreProcess()
{
    CleanPolygon(polygon1);
    CleanPolygon(polygon2);

    vector<Polygon> tri1 = Triangulate(polygon1);
    vector<Polygon> tri2 = Triangulate(polygon2);

    // 1. 生成所有三角对的闵可夫斯基差
    for (const auto& t1 : tri1) {
        for (const auto& t2 : tri2) {
            vector<Vector2D> pts;
            for (const auto& p1 : t1.vertices) {
                for (const auto& p2 : t2.vertices) {
                    pts.push_back(p1 - p2);
                }
            }
            minkowski_diffs.push_back(GetConvexHull(pts));
        }
    }

    // 2. 提取 NFP 所有的原始边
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

    // 3. 边界融合与剔除 (提取真正暴露在外或构成孔洞的有效边界)
    for (size_t i = 0; i < all_edges.size(); ++i) {
        vector<double> t_vals = {0.0, 1.0};
        const auto& e1 = all_edges[i];

        // 寻找此线段被其他线段切割的点
        for (size_t j = 0; j < all_edges.size(); ++j) {
            if (i == j || !e1.box.Overlaps(all_edges[j].box)) continue;
            double t;
            if (GetIntersection(e1.a, e1.b, all_edges[j].a, all_edges[j].b, t)) {
                t_vals.push_back(t);
            }
        }
        sort(t_vals.begin(), t_vals.end());

        // 测试每一条子线段的中心点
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

// 获取点到线段的最近点
Vector2D ClosestPointOnSegment(const Vector2D& pt, const Vector2D& a, const Vector2D& b) {
    Vector2D ab = b - a;
    double denom = ab.Dot(ab);
    if (denom < EPS) return a;
    double t = (pt - a).Dot(ab) / denom;
    t = std::max(0.0, std::min(1.0, t));
    return a + ab * t;
}

Vector2D GenSolution(const Vector2D& vec)
{
    // 快速排查：如果点不在任何闵可夫斯基差包围盒/多边形内部，说明未碰撞
    bool is_colliding = false;
    for (const auto& poly : minkowski_diffs) {
        if (!poly.box.Contains(vec)) continue;
        
        bool inside_this = true;
        for (size_t i = 0; i < poly.vertices.size(); ++i) {
            Vector2D p1 = poly.vertices[i];
            Vector2D p2 = poly.vertices[(i + 1) % poly.vertices.size()];
            if (Cross(p1, p2, vec) < -EPS) { // 在某条边右侧
                inside_this = false; break;
            }
        }
        if (inside_this) {
            is_colliding = true;
            break;
        }
    }

    if (!is_colliding) {
        return {0.0, 0.0};
    }

    // 发生碰撞时，找到距离有效边界的最小逃逸向量
    double min_dist_sq = std::numeric_limits<double>::infinity();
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

int main()
{
    cout << fixed << setprecision(5);
    // =============== 1. read polygons ===================
    cin >> n1 >> n2;

    if (n1 <= 0 || n2 <= 0) {
        cerr << "Input data error: the number of vertices of both polygons should be greater than 2" << endl;
        return 1;
    }

    polygon1.vertices.resize(n1);
    for (int i = 0; i < n1; ++i) {
        cin >> polygon1.vertices[i].x >> polygon1.vertices[i].y;
    }

    polygon2.vertices.resize(n2);
    for (int i = 0; i < n2; ++i) {
        cin >> polygon2.vertices[i].x >> polygon2.vertices[i].y;
    }

    // wait for OK to ensure all polygon data is received
    string okResp;
    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Input data error: waiting for OK after obtaining polygons but I get " << okResp << endl;
        return 0;
    }

    // ============== 2. preprocess ===================
    PreProcess();
    // send OK after finishing preprocessing
    cout << "OK" << endl;
    cout.flush();

    // ============== 3. read test data ===================
    cin >> m;
    testCases.resize(m);

    for (int i = 0; i < m; ++i) {
        cin >> testCases[i].x >> testCases[i].y;
    }

    // wait for OK to ensure all test cases are received
    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Input data error: waiting for OK after that I have received all test points but I get " << okResp
             << endl;
        return 0;
    }

    cout << m << "\n";
    for (int i = 0; i < m; ++i) {
        Vector2D res = GenSolution(testCases[i]);
        cout << res.x << " " << res.y << "\n";
    }
    cout << "OK\n";
    cout.flush();

    return 0;
}