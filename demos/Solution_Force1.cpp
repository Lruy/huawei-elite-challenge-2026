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
const double PI = std::acos(-1.0); // 跨平台兼容的圆周率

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
// 暴力搜索优化区：全局缓存变量
// ==========================================
vector<Vector2D> cachedAxes;
vector<Projection> cachedProjsA;
vector<Projection> cachedProjsB_base;

// 添加唯一轴（去重和平行轴过滤）
void AddUniqueAxis(const Vector2D& axis) {
    for (const auto& existing : cachedAxes) {
        // 利用叉乘判断是否共线（平行），忽略方向相反的冗余轴
        if (std::abs(existing.x * axis.y - existing.y * axis.x) < 1e-5) {
            return;
        }
    }
    cachedAxes.push_back(axis);
}

// 选手在规定的时间内进行预处理，完成后返回OK
void PreProcess()
{
    cachedAxes.clear();
    cachedProjsA.clear();
    cachedProjsB_base.clear();

    // 1. 优先压入 X 和 Y 轴，充当 AABB (包围盒) 快速过滤
    AddUniqueAxis(Vector2D(1, 0));
    AddUniqueAxis(Vector2D(0, 1));

    // 2. 收集 Polygon 1 的法向量
    for (size_t i = 0; i < polygon1.vertices.size(); ++i) {
        Vector2D p1 = polygon1.vertices[i];
        Vector2D p2 = polygon1.vertices[(i + 1) % polygon1.vertices.size()];
        AddUniqueAxis((p2 - p1).Perp().Normalize());
    }

    // 3. 收集 Polygon 2 的法向量
    for (size_t i = 0; i < polygon2.vertices.size(); ++i) {
        Vector2D p1 = polygon2.vertices[i];
        Vector2D p2 = polygon2.vertices[(i + 1) % polygon2.vertices.size()];
        AddUniqueAxis((p2 - p1).Perp().Normalize());
    }

    // 4. 预先计算并缓存所有轴上的投影范围，后续穷举不再需要移动顶点
    for (const auto& axis : cachedAxes) {
        cachedProjsA.push_back(ProjectPolygon(polygon1, axis));
        cachedProjsB_base.push_back(ProjectPolygon(polygon2, axis));
    }
}

// O(1) 级别的快速布尔碰撞检测（替代完整的 SAT 计算）
bool IsIntersecting(const Vector2D& translation) {
    for (size_t i = 0; i < cachedAxes.size(); ++i) {
        // 多边形平移等价于其投影边界的平移
        double shift = translation.Dot(cachedAxes[i]);
        double minB = cachedProjsB_base[i].min + shift;
        double maxB = cachedProjsB_base[i].max + shift;

        // 一旦在某个轴上存在缝隙，说明两者不再相交（分离轴成立）
        if (cachedProjsA[i].max <= minB + EPS || maxB <= cachedProjsA[i].min - EPS) {
            return false;
        }
    }
    return true; // 所有轴都重叠，确认为相交
}

Vector2D GenSolution(const Vector2D& vec)
{
    // 如果起初就没有相交，最短平移向量就是 (0, 0)
    if (!IsIntersecting(vec)) {
        return {0.0, 0.0};
    }

    // ==========================================
    // 暴力穷举参数配置 (可手动微调)
    // ==========================================
    double target_precision = 0.00001; // 最终精度（对应 setprecision(5)）
    double current_step = 0.5;         // 初始大步长（先用粗略网格扫描）
    double max_radius = 1.0;        // 合理的结束条件：最大搜索半径，防止死循环
    
    double r_start = 0.0;
    double r_end = max_radius;
    Vector2D best_V(0, 0);

    // 多级精度同心圆扫描算法 (Coarse-to-fine Radial Search)
    while (current_step >= target_precision) {
        bool found = false;
        double r = r_start;
        
        while (r <= r_end) {
            // 动态调整角步长，确保圆周上的扫描点间隔近似等于 current_step
            double d_theta = (r < EPS) ? 2 * PI : (current_step / r);
            
            for (double theta = 0; theta < 2 * PI; theta += d_theta) {
                Vector2D test_V(r * std::cos(theta), r * std::sin(theta));
                
                // 校验加上测试向量后是否解除碰撞
                if (!IsIntersecting(vec + test_V)) {
                    best_V = test_V;
                    found = true;
                    // 我们在这个半径找到了解，说明真正的最短向量长度必定 <= r
                    r_end = r; 
                    break;
                }
            }
            if (found) break; // 粗搜成功，跳出当前精度的循环，准备细化
            r += current_step;
        }

        // 如果在最大范围内都没找到解，触发防死循环结束条件
        if (!found && r_start == 0.0) {
            break; 
        }

        // --- 核心优化逻辑 ---
        // 既然在 r_end 处找到了解，说明最短向量长度介于 [r_end - current_step, r_end] 之间
        // 将下一次的搜索起点设为 r_end - current_step，并把精度提升 10 倍
        r_start = std::max(0.0, r_end - current_step);
        current_step /= 10.0; 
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

    // ================ 4. solve and output results ===================
    for (int i = 0; i < m; ++i) {
        const Vector2D& res = GenSolution(testCases[i]);
        cout << fixed << std::setprecision(5) << res.x << " " << res.y << endl;
        cout.flush();
    }

    // send OK after outputting all answer
    cout << "OK" << endl;
    cout.flush();

    return 0;
}