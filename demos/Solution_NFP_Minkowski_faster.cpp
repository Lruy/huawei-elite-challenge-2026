#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#define M_PI		3.14159265358979323846

using namespace std;
const double EPS = 1e-9;
const double INF = 1e100;


struct Vector2D {
    double x, y;
    Vector2D(double x = 0, double y = 0) : x(x), y(y) {}
    Vector2D operator-(const Vector2D& o) const { return Vector2D(x - o.x, y - o.y); }
    Vector2D operator+(const Vector2D& o) const { return Vector2D(x + o.x, y + o.y); }
    Vector2D operator*(double s) const { return Vector2D(x * s, y * s); }
    double Dot(const Vector2D& o) const { return x * o.x + y * o.y; }
    double Cross(const Vector2D& o) const { return x * o.y - y * o.x; }
    double Length() const { return sqrtl(x * x + y * y); }
    double Length2() const { return x * x + y * y; }
    Vector2D Normalize() const { double len = Length(); return (len < EPS) ? *this : Vector2D(x/len, y/len); }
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

    double SignedArea() const {
        double area = 0;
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

double ceil_to_5decimals(double val) {
    double factor = 1e5;
    if (val >= 0)
        return std::ceil(val * factor) / factor;
    else
        return std::floor(val * factor) / factor;
}

int n1, n2, m;
Polygon polygon1, polygon2;
vector<Vector2D> testCases;
Polygon D;
Vector2D polyCenter;           // 多边形 D 的中心
vector<double> vertexAnglesExt;  // 扩展极角数组，长度 N+1
int polyN;
double boundingRadiusSq;
const int LINEAR_THRESHOLD = 16;


// ============================================================
// 优化数据结构：预存所有边的标准方程参数以实现极致的 O(N) 查询
// 使用 Struct of Arrays (SoA) 内存布局，利于 SIMD 自动向量化
// ============================================================
vector<double> edge_A;
vector<double> edge_B;
vector<double> edge_C;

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
// 预处理：不仅计算 Minkowski 差，更预先计算出所有边的内向法向量
// ------------------------------------------------------------
// ------------------------------------------------------------
// 预处理：增加极角数组的构建
// ------------------------------------------------------------
void PreProcess() {
    D = ComputeMinkowskiDifference(polygon1, polygon2);
    polyN = D.vertices.size();
    edge_A.resize(polyN);
    edge_B.resize(polyN);
    edge_C.resize(polyN);
    
    // 计算每条边的内向法线（与原代码相同）
    for (int i = 0; i < polyN; ++i) {
        Vector2D a = D.vertices[i];
        Vector2D b = D.vertices[(i+1)%polyN];
        Vector2D e = b - a;
        double len = e.Length();
        double nx = -e.y / len;
        double ny =  e.x / len;
        edge_A[i] = nx;
        edge_B[i] = ny;
        edge_C[i] = -(nx * a.x + ny * a.y);
    }
    
    // 计算中心和外接圆半径
    polyCenter = D.GetCenter();
    double maxDistSq = 0;
    for (auto& v : D.vertices) {
        double dx = v.x - polyCenter.x;
        double dy = v.y - polyCenter.y;
        double dsq = dx*dx + dy*dy;
        if (dsq > maxDistSq) maxDistSq = dsq;
    }
    boundingRadiusSq = maxDistSq;
    
    // 计算极角并构建扩展数组
    vector<double> vertexAngles(polyN);
    for (int i = 0; i < polyN; ++i) {
        double dx = D.vertices[i].x - polyCenter.x;
        double dy = D.vertices[i].y - polyCenter.y;
        double ang = atan2(dy, dx);
        if (ang < 0) ang += 2 * M_PI;
        vertexAngles[i] = ang;
    }
    vertexAnglesExt = vertexAngles;
    vertexAnglesExt.push_back(vertexAngles[0] + 2 * M_PI);
}

// ------------------------------------------------------------
// O(log N) 判断点是否在凸多边形内
// 利用二分查找，将查询时间从 O(N) 降至 O(log N)
// ------------------------------------------------------------
bool IsPointInsideConvexFast(const Vector2D& p) {
    int n = D.vertices.size();
    if (n < 3) return false;
    
    Vector2D p0 = D.vertices[0];
    Vector2D toP = p - p0;
    Vector2D e1 = D.vertices[1] - p0;
    Vector2D en = D.vertices[n-1] - p0;

    // 过滤掉位于两极端射线外部的点
    if (e1.Cross(toP) < -EPS) return false;
    if (en.Cross(toP) > EPS) return false;

    // 二分查找夹角扇区
    int low = 1, high = n - 1;
    while (high - low > 1) {
        int mid = low + (high - low) / 2;
        if ((D.vertices[mid] - p0).Cross(toP) >= -EPS) {
            low = mid;
        } else {
            high = mid;
        }
    }
    
    // 判断是否在扇区对应的三角形外部
    Vector2D edge = D.vertices[high] - D.vertices[low];
    Vector2D vp = p - D.vertices[low];
    return edge.Cross(vp) >= -EPS;
}

// 查询函数（O(log N) 或 O(N) 小常数）
Vector2D GenSolution(const Vector2D& vec) {
    // 快速外部剔除：外接圆测试
    double dx = vec.x - polyCenter.x;
    double dy = vec.y - polyCenter.y;
    if (dx*dx + dy*dy > boundingRadiusSq + EPS)
        return Vector2D(0, 0);
    
    int n = polyN;
    double vx = vec.x, vy = vec.y;
    
    // 小多边形：线性扫描
    if (n <= LINEAR_THRESHOLD) {
        double minDist = INF;
        int bestIdx = -1;
        for (int i = 0; i < n; ++i) {
            double dist = edge_A[i]*vx + edge_B[i]*vy + edge_C[i];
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
    
    // 大多边形：二分查找扇形
    double theta = atan2(dy, dx);
    if (theta < 0) theta += 2 * M_PI;
    auto it = upper_bound(vertexAnglesExt.begin(), vertexAnglesExt.end() - 1, theta);
    int idx = it - vertexAnglesExt.begin();  // idx ∈ [0, n]
    
    int idx1, idx2;
    if (idx == 0 || idx == n) {
        idx1 = n-1; idx2 = 0;
    } else {
        idx1 = idx-1; idx2 = idx % n;
    }
    
    double dist1 = edge_A[idx1]*vx + edge_B[idx1]*vy + edge_C[idx1];
    double dist2 = edge_A[idx2]*vx + edge_B[idx2]*vy + edge_C[idx2];
    
    if (dist1 >= -EPS && dist2 >= -EPS) {
        double minDist = (dist1 < dist2) ? dist1 : dist2;
        int bestIdx = (dist1 < dist2) ? idx1 : idx2;
        if (minDist < EPS) return Vector2D(0,0);
        return Vector2D(-minDist*edge_A[bestIdx], -minDist*edge_B[bestIdx]);
    }
    return Vector2D(0,0);
}

// ------------------------------------------------------------
// 主函数
// ------------------------------------------------------------
int main() {
    // 开启 Fast I/O
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    // 1. 读入多边形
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

    // 2. 预处理
    PreProcess();
    cout << "OK\n";
    cout.flush(); // 必须保留这个flush响应判题机

    // 3. 读入测试数据
    cin >> m;
    testCases.resize(m);
    for (int i = 0; i < m; ++i) cin >> testCases[i].x >> testCases[i].y;
    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Input data error: waiting for OK after that I have received all test points but I get " << okResp << "\n";
        return 0;
    }

    // 4. 求解并输出（时间统计针对此步骤）
    cout << m << "\n";
    for (int i = 0; i < m; ++i) {
        const Vector2D& res = GenSolution(testCases[i]);
        double outX = ceil_to_5decimals(res.x);
        double outY = ceil_to_5decimals(res.y);
        
        // 严重警告：去掉了原有的 endl 和 flush()！避免操作系统频繁上下文切换
        cout << fixed << setprecision(5) << outX << " " << outY << "\n";
    }
    
    cout << "OK\n";
    // 等到几万次查询全部输出完，最后统一冲刷一次缓冲区
    cout.flush();

    return 0;
}