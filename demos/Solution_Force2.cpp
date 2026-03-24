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
const double EPS = 1e-6;
const double PI = std::acos(-1.0);

struct Vector2D {
    double x, y;

    Vector2D(double x = 0, double y = 0) : x(x), y(y) {}
    Vector2D operator-(const Vector2D& other) const { return Vector2D(x - other.x, y - other.y); }
    Vector2D operator+(const Vector2D& other) const { return Vector2D(x + other.x, y + other.y); }
    Vector2D operator*(double scalar) const { return Vector2D(x * scalar, y * scalar); }
    double Dot(const Vector2D& other) const { return x * other.x + y * other.y; }
    double Length() const { return std::sqrt(x * x + y * y); }
    Vector2D Normalize() const
    {
        double len = Length();
        if (len == 0) {
            return *this;
        }
        return Vector2D(x / len, y / len);
    }
    Vector2D Perp() const { return Vector2D(-y, x); }
};

struct Polygon {
    std::vector<Vector2D> vertices;

    Polygon() = default;
    Polygon(std::initializer_list<Vector2D> vts) : vertices(vts) {}
    Vector2D GetCenter() const
    {
        Vector2D center(0, 0);
        if (vertices.empty()) {
            return center;
        }
        for (const auto& v : vertices) {
            center = center + v;
        }
        return center * (1.0 / vertices.size());
    }
    void MoveByVec(const Vector2D& vec) {
        for (auto& v : vertices) {
            v = v + vec;
        }
    }
};

int n1 = 0, n2 = 0, m = 0;
Polygon polygon1;
Polygon polygon2;
vector<Vector2D> testCases;

struct Projection {
    double min, max;
};

Projection ProjectPolygon(const Polygon& poly, const Vector2D& axis)
{
    double minProj = poly.vertices[0].Dot(axis);
    double maxProj = minProj;

    for (size_t i = 1; i < poly.vertices.size(); ++i) {
        double proj = poly.vertices[i].Dot(axis);
        if (proj < minProj) {
            minProj = proj;
        }
        if (proj > maxProj) {
            maxProj = proj;
        }
    }
    return {minProj, maxProj};
}

// ==========================================
// 预处理与缓存区 (提升检测速度)
// ==========================================
vector<Vector2D> cachedAxes;
vector<Projection> cachedProjsA;
vector<Projection> cachedProjsB_base;

void AddUniqueAxis(const Vector2D& axis) {
    for (const auto& existing : cachedAxes) {
        if (std::abs(existing.x * axis.y - existing.y * axis.x) < 1e-5) {
            return;
        }
    }
    cachedAxes.push_back(axis);
}

void PreProcess()
{
    cachedAxes.clear();
    cachedProjsA.clear();
    cachedProjsB_base.clear();

    AddUniqueAxis(Vector2D(1, 0));
    AddUniqueAxis(Vector2D(0, 1));

    for (size_t i = 0; i < polygon1.vertices.size(); ++i) {
        Vector2D p1 = polygon1.vertices[i];
        Vector2D p2 = polygon1.vertices[(i + 1) % polygon1.vertices.size()];
        AddUniqueAxis((p2 - p1).Perp().Normalize());
    }

    for (size_t i = 0; i < polygon2.vertices.size(); ++i) {
        Vector2D p1 = polygon2.vertices[i];
        Vector2D p2 = polygon2.vertices[(i + 1) % polygon2.vertices.size()];
        AddUniqueAxis((p2 - p1).Perp().Normalize());
    }

    for (const auto& axis : cachedAxes) {
        cachedProjsA.push_back(ProjectPolygon(polygon1, axis));
        cachedProjsB_base.push_back(ProjectPolygon(polygon2, axis));
    }
}

// 快速碰撞检测：利用预处理好的投影偏移计算
bool IsIntersecting(const Vector2D& translation) {
    for (size_t i = 0; i < cachedAxes.size(); ++i) {
        double shift = translation.Dot(cachedAxes[i]);
        double minB = cachedProjsB_base[i].min + shift;
        double maxB = cachedProjsB_base[i].max + shift;

        // 加上 1e-9 的容差，避免浮点数精度在刚好接触时产生抖动
        if (cachedProjsA[i].max <= minB + 1e-9 || maxB <= cachedProjsA[i].min - 1e-9) {
            return false; // 找到分离轴，立刻判定为不相交
        }
    }
    return true; 
}

// ==========================================
// 核心暴力穷举算法 (射线扫描 + 二分查找)
// ==========================================
Vector2D GenSolution(const Vector2D& vec)
{
    // 如果初始状态下就不相交，MTV 为 0
    if (!IsIntersecting(vec)) {
        return {0.0, 0.0};
    }

    Vector2D best_V(0, 0);
    
    // 穷举参数设置
    int angle_steps = 360;      // 初始穷举方向数 (360个方向)
    int binary_search_iters = 40; // 距离精度的二分迭代次数 (40次达到约 1e-12 精度)
    int zoom_passes = 6;        // 局部放大细化角度的次数

    double theta_start = 0.0;
    double theta_end = 2 * PI;
    double theta_step = (2 * PI) / angle_steps;

    // 渐进式多级搜索：先大范围粗搜，再锁定最优区间局部放大细搜
    for (int pass = 0; pass < zoom_passes; ++pass) {
        double current_min_r = std::numeric_limits<double>::infinity();
        double current_best_theta = theta_start;

        for (double theta = theta_start; theta <= theta_end + EPS; theta += theta_step) {
            Vector2D dir(std::cos(theta), std::sin(theta));

            double r_low = 0.0;
            double r_high = 1.0;
            double max_safe_radius = 20000.0; // 超大安全界限，取代原来的 max_radius

            // 1. 指数级推测上限 (自动倍增距离直到分离，解决 max_radius 太小搜不到的问题)
            while (r_high <= max_safe_radius && IsIntersecting(vec + dir * r_high)) {
                r_high *= 2.0;
            }
            if (r_high > max_safe_radius) continue;

            // 2. 距离二分查找 (光速逼近精确边界)
            for (int i = 0; i < binary_search_iters; ++i) {
                double r_mid = (r_low + r_high) / 2.0;
                if (IsIntersecting(vec + dir * r_mid)) {
                    r_low = r_mid;  // 还在里面，推远一点
                } else {
                    r_high = r_mid; // 分开了，拉近一点试试
                }
            }

            // 更新当前层级的最小平移向量
            if (r_high < current_min_r) {
                current_min_r = r_high;
                current_best_theta = theta;
            }
        }

        // 保存迄今为止最优解
        best_V = Vector2D(std::cos(current_best_theta), std::sin(current_best_theta)) * current_min_r;
        
        // 准备下一轮细化：在最优角度的 ±两倍步长 范围内，切出 100 份进行微小级别的穷举
        double range = theta_step * 2.0; 
        theta_start = current_best_theta - range;
        theta_end = current_best_theta + range;
        theta_step = (range * 2.0) / 100.0; 
    }

    return best_V;
}

int main()
{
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
    cout << "OK" << endl;
    cout.flush();

    // ============== 3. read test data ===================
    cin >> m;
    testCases.resize(m);

    for (int i = 0; i < m; ++i) {
        cin >> testCases[i].x >> testCases[i].y;
    }

    cin >> okResp;
    if (okResp != "OK") {
        cerr << "Input data error: waiting for OK after that I have received all test points but I get " << okResp
             << endl;
        return 0;
    }

    // ================ 4. solve and output results ===================
    for (int i = 0; i < m; ++i) {
        const Vector2D& res = GenSolution(testCases[i]);
        cout << fixed << std::setprecision(5) << res.x << " " << res.y << endl;
        cout.flush();
    }

    cout << "OK" << endl;
    cout.flush();

    return 0;
}