#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace std;
const long double EPS = 1e-9;
const long double INF = 1e100;

struct Vector2D {
    long double x, y;
    Vector2D(long double x = 0, long double y = 0) : x(x), y(y) {}
    Vector2D operator-(const Vector2D& o) const { return Vector2D(x - o.x, y - o.y); }
    Vector2D operator+(const Vector2D& o) const { return Vector2D(x + o.x, y + o.y); }
    Vector2D operator*(long double s) const { return Vector2D(x * s, y * s); }
    long double Dot(const Vector2D& o) const { return x * o.x + y * o.y; }
    long double Cross(const Vector2D& o) const { return x * o.y - y * o.x; }
    long double Length() const { return sqrtl(x * x + y * y); }
    long double Length2() const { return x * x + y * y; }
    Vector2D Normalize() const { long double len = Length(); return (len < EPS) ? *this : Vector2D(x/len, y/len); }
};

struct Polygon {
    vector<Vector2D> vertices;
    Polygon() = default;
    Polygon(initializer_list<Vector2D> lst) : vertices(lst) {}

    Vector2D GetCenter() const {
        Vector2D c(0,0);
        for (auto& v : vertices) c = c + v;
        return c * (1.0L / vertices.size());
    }

    void MoveByVec(const Vector2D& d) {
        for (auto& v : vertices) v = v + d;
    }

    long double SignedArea() const {
        long double area = 0;
        int n = vertices.size();
        for (int i = 0; i < n; ++i) {
            const auto& a = vertices[i];
            const auto& b = vertices[(i+1)%n];
            area += a.x * b.y - a.y * b.x;
        }
        return area * 0.5L;
    }

    void EnsureCounterClockwise() {
        if (SignedArea() < 0) reverse(vertices.begin(), vertices.end());
    }
};

// 对正负数都进行向上取整到 5 位小数
double ceil_to_5decimals(double val) {
    double factor = 1e5;          // 10^5
    if (val >= 0) {
        return std::ceil(val * factor) / factor;
    } else {
        // 负数的向上取整（例如 -0.000001 向上取整到 5 位小数为 -0.00000）
        return std::floor(val * factor) / factor;
    }
}

int n1, n2, m;
Polygon polygon1, polygon2;
vector<Vector2D> testCases;
Polygon D;   // Minkowski difference: D = polygon1 - polygon2

// ------------------------------------------------------------
// Andrew 凸包算法 (返回逆时针凸包，无重复点)
// ------------------------------------------------------------
vector<Vector2D> ConvexHull(vector<Vector2D> pts) {
    int n = pts.size();
    if (n <= 1) return pts;
    sort(pts.begin(), pts.end(), [](const Vector2D& a, const Vector2D& b) {
        return a.x < b.x - EPS || (fabs(a.x - b.x) < EPS && a.y < b.y - EPS);
    });
    vector<Vector2D> lower, upper;
    for (int i = 0; i < n; ++i) {
        while (lower.size() >= 2 && (lower[lower.size()-1] - lower[lower.size()-2]).Cross(pts[i] - lower[lower.size()-1]) <= EPS)
            lower.pop_back();
        lower.push_back(pts[i]);
    }
    for (int i = n-1; i >= 0; --i) {
        while (upper.size() >= 2 && (upper[upper.size()-1] - upper[upper.size()-2]).Cross(pts[i] - upper[upper.size()-1]) <= EPS)
            upper.pop_back();
        upper.push_back(pts[i]);
    }
    lower.pop_back(); upper.pop_back();
    lower.insert(lower.end(), upper.begin(), upper.end());
    return lower;
}

// ------------------------------------------------------------
// 构建 Minkowski 差 D = A - B (凸多边形减法)
// ------------------------------------------------------------
Polygon ComputeMinkowskiDifference(const Polygon& A, const Polygon& B) {
    // 收集所有顶点差
    vector<Vector2D> pts;
    pts.reserve(A.vertices.size() * B.vertices.size());
    for (const auto& a : A.vertices) {
        for (const auto& b : B.vertices) {
            pts.push_back(a - b);
        }
    }
    // 计算凸包
    vector<Vector2D> hull = ConvexHull(pts);
    Polygon res;
    res.vertices = hull;
    res.EnsureCounterClockwise();
    return res;
}

// ------------------------------------------------------------
// 判断点是否在凸多边形内 (包含边界)  O(n)
// ------------------------------------------------------------
bool IsPointInsideConvex(const Polygon& poly, const Vector2D& p) {
    const auto& v = poly.vertices;
    int n = v.size();
    if (n < 3) return false;
    for (int i = 0; i < n; ++i) {
        const Vector2D& a = v[i];
        const Vector2D& b = v[(i+1)%n];
        Vector2D edge = b - a;
        Vector2D toP = p - a;
        long double cross = edge.Cross(toP);
        if (cross < -EPS) return false;   // 严格在外部
    }
    return true;
}

// ------------------------------------------------------------
// 点到线段的最短距离平方，并返回最近点
// ------------------------------------------------------------
long double PointToSegmentSquared(const Vector2D& p, const Vector2D& a, const Vector2D& b, Vector2D& closest) {
    Vector2D ab = b - a, ap = p - a;
    long double t = ab.Dot(ap);
    if (t <= 0.0) {
        closest = a;
        return ap.Length2();
    }
    long double len2 = ab.Length2();
    if (t >= len2) {
        closest = b;
        return (p - b).Length2();
    }
    closest = a + ab * (t / len2);
    return (p - closest).Length2();
}

// ------------------------------------------------------------
// 凸多边形上距离点 p 最近的点（遍历所有边，O(n)）
// ------------------------------------------------------------
Vector2D ClosestPointOnConvex(const Polygon& poly, const Vector2D& p) {
    const auto& v = poly.vertices;
    int n = v.size();
    Vector2D bestPoint;
    long double bestDist2 = INF;
    for (int i = 0; i < n; ++i) {
        const Vector2D& a = v[i];
        const Vector2D& b = v[(i+1)%n];
        Vector2D cand;
        long double dist2 = PointToSegmentSquared(p, a, b, cand);
        if (dist2 < bestDist2 - EPS) {
            bestDist2 = dist2;
            bestPoint = cand;
        }
    }
    // 再检查顶点（理论上边已包含端点，但浮点误差可能漏掉）
    for (int i = 0; i < n; ++i) {
        long double d2 = (v[i] - p).Length2();
        if (d2 < bestDist2 - EPS) {
            bestDist2 = d2;
            bestPoint = v[i];
        }
    }
    return bestPoint;
}

// ------------------------------------------------------------
// 预处理：计算 Minkowski 差 D = polygon1 - polygon2
// ------------------------------------------------------------
void PreProcess() {
    D = ComputeMinkowskiDifference(polygon1, polygon2);
    // 可选：若 D 面积为零（退化），可特殊处理，但题目保证多边形非退化
}

// ------------------------------------------------------------
// 对每个测试向量返回最小平移向量（MTV）
// ------------------------------------------------------------
Vector2D GenSolution(const Vector2D& vec) {
    if (!IsPointInsideConvex(D, vec)) {
        return Vector2D(0.0L, 0.0L);
    }
    Vector2D closest = ClosestPointOnConvex(D, vec);
    Vector2D mtv = closest - vec;
    // 如果 mtv 长度极小，可能是点在边界上，返回零向量
    if (mtv.Length() < EPS) return Vector2D(0.0L, 0.0L);
    return mtv;
}

// ------------------------------------------------------------
// 主函数（完全保留原有 I/O 逻辑）
// ------------------------------------------------------------
int main() {
    // 1. 读入多边形
    cin >> n1 >> n2;
    if (n1 <= 0 || n2 <= 0) {
        cerr << "Input data error: the number of vertices of both polygons should be greater than 2" << endl;
        return 1;
    }
    polygon1.vertices.resize(n1);
    for (int i = 0; i < n1; ++i) cin >> polygon1.vertices[i].x >> polygon1.vertices[i].y;
    polygon2.vertices.resize(n2);
    for (int i = 0; i < n2; ++i) cin >> polygon2.vertices[i].x >> polygon2.vertices[i].y;

    string okResp;
    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Input data error: waiting for OK after obtaining polygons but I get " << okResp << endl;
        return 0;
    }

    // 2. 预处理
    PreProcess();
    cout << "OK" << endl;
    cout.flush();

    // 3. 读入测试数据
    cin >> m;
    testCases.resize(m);
    for (int i = 0; i < m; ++i) cin >> testCases[i].x >> testCases[i].y;
    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Input data error: waiting for OK after that I have received all test points but I get " << okResp << endl;
        return 0;
    }

    // 4. 求解并输出
    cout << m << endl;
    for (int i = 0; i < m; ++i) {
        const Vector2D& res = GenSolution(testCases[i]);
        // 向上取整到 5 位小数
        double outX = ceil_to_5decimals(res.x);
        double outY = ceil_to_5decimals(res.y);
        cout << fixed << setprecision(5) << outX << " " << outY << endl;
        cout.flush();
    }
    cout << "OK" << endl;
    cout.flush();

    return 0;
}