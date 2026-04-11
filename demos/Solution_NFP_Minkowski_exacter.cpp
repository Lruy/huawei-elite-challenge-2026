#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#define M_PI 3.14159265358979323846264338327950288419716939937510L

using namespace std;

typedef long double Real;
const Real EPS = 1e-12L;
const Real INF = 1e100L;

struct Vector2D {
    Real x, y;
    Vector2D(Real x = 0, Real y = 0) : x(x), y(y) {}
    Vector2D operator-(const Vector2D& o) const { return Vector2D(x - o.x, y - o.y); }
    Vector2D operator+(const Vector2D& o) const { return Vector2D(x + o.x, y + o.y); }
    Vector2D operator*(Real s) const { return Vector2D(x * s, y * s); }
    Real Dot(const Vector2D& o) const { return x * o.x + y * o.y; }
    Real Cross(const Vector2D& o) const { return x * o.y - y * o.x; }
    Real Length() const { return sqrtl(x * x + y * y); }
    Real Length2() const { return x * x + y * y; }
    Vector2D Normalize() const { Real len = Length(); return (len < EPS) ? *this : Vector2D(x/len, y/len); }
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

    Real SignedArea() const {
        Real area = 0;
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

// 向上取整到5位小数（原样保留）
Real ceil_to_5decimals(Real val) {
    Real factor = 1e5L;
    if (val >= 0)
        return ceill(val * factor) / factor;
    else
        return floorl(val * factor) / factor;
}

int n1, n2, m;
Polygon polygon1, polygon2;
vector<Vector2D> testCases;
Polygon D;
Vector2D polyCenter;
vector<Vector2D> dirs;          // 顶点相对于中心的向量（用于叉积二分）
vector<Real> vertexAnglesExt;   // 兼容原接口（实际未使用）
int polyN;
Real boundingRadiusSq;
const int LINEAR_THRESHOLD = 16;

// Struct of Arrays for edges
vector<Real> edge_A, edge_B, edge_C;

// ------------------------------------------------------------
// 精确凸包（单调链法，无角度计算）
// ------------------------------------------------------------
vector<Vector2D> ConvexHull(vector<Vector2D> pts) {
    int n = pts.size();
    if (n <= 1) return pts;
    // 按 (x, y) 字典序排序，完全避免角度
    sort(pts.begin(), pts.end(), [](const Vector2D& a, const Vector2D& b) {
        if (fabsl(a.x - b.x) > EPS) return a.x < b.x;
        return a.y < b.y - EPS;
    });
    vector<Vector2D> lower, upper;
    for (int i = 0; i < n; ++i) {
        while (lower.size() >= 2) {
            auto& a = lower[lower.size()-2];
            auto& b = lower.back();
            Vector2D ab = b - a;
            Vector2D ac = pts[i] - a;
            if (ab.Cross(ac) <= EPS)  // 非左转则弹出
                lower.pop_back();
            else
                break;
        }
        lower.push_back(pts[i]);
    }
    for (int i = n-1; i >= 0; --i) {
        while (upper.size() >= 2) {
            auto& a = upper[upper.size()-2];
            auto& b = upper.back();
            Vector2D ab = b - a;
            Vector2D ac = pts[i] - a;
            if (ab.Cross(ac) <= EPS)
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
    for (const auto& a : A.vertices) {
        for (const auto& b : B.vertices) {
            pts.push_back(a - b);
        }
    }
    vector<Vector2D> hull = ConvexHull(pts);
    Polygon res;
    res.vertices = hull;
    res.EnsureCounterClockwise();
    return res;
}

// ------------------------------------------------------------
// 预处理：边方程 + 用于叉积二分的方向向量
// ------------------------------------------------------------
void PreProcess() {
    D = ComputeMinkowskiDifference(polygon1, polygon2);
    polyN = D.vertices.size();
    edge_A.resize(polyN);
    edge_B.resize(polyN);
    edge_C.resize(polyN);
    
    // 内向法线（指向多边形内部）
    for (int i = 0; i < polyN; ++i) {
        Vector2D a = D.vertices[i];
        Vector2D b = D.vertices[(i+1)%polyN];
        Vector2D e = b - a;
        Real len = e.Length();
        Real nx = -e.y / len;
        Real ny =  e.x / len;
        edge_A[i] = nx;
        edge_B[i] = ny;
        edge_C[i] = -(nx * a.x + ny * a.y);
    }
    
    // 中心和外接圆半径
    polyCenter = D.GetCenter();
    Real maxDistSq = 0;
    for (auto& v : D.vertices) {
        Real dx = v.x - polyCenter.x;
        Real dy = v.y - polyCenter.y;
        Real dsq = dx*dx + dy*dy;
        if (dsq > maxDistSq) maxDistSq = dsq;
    }
    boundingRadiusSq = maxDistSq;
    
    // 预处理方向向量（用于叉积二分）
    dirs.resize(polyN);
    for (int i = 0; i < polyN; ++i) {
        dirs[i] = D.vertices[i] - polyCenter;
    }
}

// ------------------------------------------------------------
// 叉积二分：判断点是否在凸多边形内并计算 MTV
// ------------------------------------------------------------
bool IsPointInsideConvexFast(const Vector2D& p) {
    int n = D.vertices.size();
    if (n < 3) return false;
    Vector2D toP = p - D.vertices[0];
    // 检查是否在首尾两条射线之间（叉积符号）
    if (dirs[0].Cross(toP) < -EPS) return false;
    if (dirs[n-1].Cross(toP) > EPS) return false;
    
    int low = 1, high = n-1;
    while (high - low > 1) {
        int mid = low + (high - low) / 2;
        if (dirs[mid].Cross(toP) >= -EPS)
            low = mid;
        else
            high = mid;
    }
    // 最终检查三角形
    Vector2D edge = D.vertices[high] - D.vertices[low];
    Vector2D vp = p - D.vertices[low];
    return edge.Cross(vp) >= -EPS;
}

Vector2D GenSolution(const Vector2D& vec) {
    // 外接圆快速剔除
    Real dx = vec.x - polyCenter.x;
    Real dy = vec.y - polyCenter.y;
    if (dx*dx + dy*dy > boundingRadiusSq + EPS)
        return Vector2D(0, 0);
    
    int n = polyN;
    Real vx = vec.x, vy = vec.y;
    
    // 小多边形线性扫描
    if (n <= LINEAR_THRESHOLD) {
        Real minDist = INF;
        int bestIdx = -1;
        for (int i = 0; i < n; ++i) {
            Real dist = edge_A[i]*vx + edge_B[i]*vy + edge_C[i];
            if (dist < minDist) {
                minDist = dist;
                bestIdx = i;
            }
        }
        if (minDist >= -EPS && bestIdx != -1) {
            if (minDist < EPS) return Vector2D(0,0);
            return Vector2D(-minDist*edge_A[bestIdx], -minDist*edge_B[bestIdx]);
        }
        return Vector2D(0,0);
    }
    
    // 叉积二分查找方向区间（无 atan2）
    Vector2D toCenter = vec - polyCenter;
    // 特殊情况：向量正好为中心点
    if (toCenter.Length2() < EPS) {
        // 返回任意方向的最小距离（通常为0）
        return Vector2D(0,0);
    }
    // 二分查找 dirs 中与 toCenter 夹角最接近的两个方向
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
    
    Real dist1 = edge_A[idx1]*vx + edge_B[idx1]*vy + edge_C[idx1];
    Real dist2 = edge_A[idx2]*vx + edge_B[idx2]*vy + edge_C[idx2];
    
    if (dist1 >= -EPS && dist2 >= -EPS) {
        Real minDist = (dist1 < dist2) ? dist1 : dist2;
        int bestIdx = (dist1 < dist2) ? idx1 : idx2;
        if (minDist < EPS) return Vector2D(0,0);
        return Vector2D(-minDist*edge_A[bestIdx], -minDist*edge_B[bestIdx]);
    }
    return Vector2D(0,0);
}

// ------------------------------------------------------------
// 主函数（仅修改类型和调用）
// ------------------------------------------------------------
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
        Vector2D res = GenSolution(testCases[i]);
        Real outX = ceil_to_5decimals(res.x);
        Real outY = ceil_to_5decimals(res.y);
        cout << outX << " " << outY << "\n";
    }
    cout << "OK\n";
    cout.flush();
    
    return 0;
}