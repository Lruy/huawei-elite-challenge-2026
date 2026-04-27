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

struct Vector2D {
    double x, y;

    Vector2D(double x = 0, double y = 0) : x(x), y(y) {}
    Vector2D operator-(const Vector2D& other) const { return Vector2D(x - other.x, y - other.y); }
    Vector2D operator+(const Vector2D& other) const { return Vector2D(x + other.x, y + other.y); }
    Vector2D operator*(double scalar) const { return Vector2D(x * scalar, y * scalar); }
    Vector2D operator-() const { return Vector2D(-x, -y); }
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
    // 获取在 dir 方向上最远的点
    Vector2D GetSupport(const Vector2D& dir) const {
        double maxDot = -std::numeric_limits<double>::infinity();
        Vector2D bestV = vertices[0];
        for (const auto& v : vertices) {
            double dot = v.Dot(dir);
            if (dot > maxDot) {
                maxDot = dot;
                bestV = v;
            }
        }
        return bestV;
    }
};

// Minkowski 差集支撑点
Vector2D Support(const Polygon& p1, const Polygon& p2, Vector2D dir) {
    return p1.GetSupport(dir) - p2.GetSupport(-dir);
}

// 2D 叉乘辅助，用于获取垂直于线段且指向原点的方向
Vector2D TripleProduct(const Vector2D& a, const Vector2D& b, const Vector2D& c) {
    // (A x B) x C = B(A.Dot(C)) - A(B.Dot(C))
    return b * (a.Dot(c)) - a * (b.Dot(c));
}

// --- GJK 状态机 ---
bool SolveSimplex(std::vector<Vector2D>& simplex, Vector2D& d) {
    if (simplex.size() == 2) { // 线段
        Vector2D B = simplex[0];
        Vector2D A = simplex[1];
        Vector2D AB = B - A;
        Vector2D AO = -A;
        if (AB.Dot(AO) > 0) {
            d = TripleProduct(AB, AO, AB);
        } else {
            simplex.erase(simplex.begin());
            d = AO;
        }
    } else { // 三角形
        Vector2D C = simplex[0];
        Vector2D B = simplex[1];
        Vector2D A = simplex[2];
        Vector2D AB = B - A;
        Vector2D AC = C - A;
        Vector2D AO = -A;

        Vector2D ABperp = TripleProduct(AC, AB, AB);
        Vector2D ACperp = TripleProduct(AB, AC, AC);

        if (ABperp.Dot(AO) > 0) {
            simplex.erase(simplex.begin()); // 移除 C
            d = ABperp;
        } else if (ACperp.Dot(AO) > 0) {
            simplex.erase(simplex.begin() + 1); // 移除 B
            d = ACperp;
        } else {
            return true; // 包含原点
        }
    }
    return false;
}

// --- EPA 算法 (计算 MTV) ---
Vector2D EPA(std::vector<Vector2D>& simplex, const Polygon& p1, const Polygon& p2) {
    while (true) {
        double minDistance = std::numeric_limits<double>::infinity();
        Vector2D minNormal;
        size_t minIndex = 0;

        for (size_t i = 0; i < simplex.size(); ++i) {
            size_t j = (i + 1) % simplex.size();
            Vector2D a = simplex[i];
            Vector2D b = simplex[j];
            Vector2D edge = b - a;
            
            // 计算法线（向外）
            Vector2D n = Vector2D(edge.y, -edge.x).Normalize();
            double dist = n.Dot(a);

            if (dist < 0) { dist *= -1; n = -n; } // 确保法线背离原点

            if (dist < minDistance) {
                minDistance = dist;
                minNormal = n;
                minIndex = j;
            }
        }

        Vector2D p = Support(p1, p2, minNormal);
        double d = p.Dot(minNormal);

        if (std::abs(d - minDistance) < 0.0001) {
            return minNormal * d; // 找到 MTV
        }
        simplex.insert(simplex.begin() + minIndex, p);
    }
}

Polygon polygon1;
Polygon polygon2;

Vector2D GenSolution(const Vector2D& vec) {
    // 1. 复制并平移 polygon2
    Polygon polyB = polygon2;
    polyB.MoveByVec(vec);

    // 2. GJK 检测碰撞
    std::vector<Vector2D> simplex;
    Vector2D d(1, 0); // 初始搜寻方向
    simplex.push_back(Support(polygon1, polyB, d));
    d = -simplex[0];

    bool intersected = false;
    for (int i = 0; i < 32; ++i) { // 防止极端情况死循环
        Vector2D A = Support(polygon1, polyB, d);
        if (A.Dot(d) < 0) {
            intersected = false;
            break;
        }
        simplex.push_back(A);
        if (SolveSimplex(simplex, d)) {
            intersected = true;
            break;
        }
    }

    // 3. 如果碰撞，通过 EPA 计算最小平移向量 (MTV)
    if (intersected) {
        return EPA(simplex, polygon1, polyB);
    }

    return Vector2D(0, 0); // 无重叠
}

// 选手在规定的时间内进行预处理，完成后返回OK
void PreProcess()
{
    // player can perform preprocessing here
}

int n1 = 0, n2 = 0, m = 0;
vector<Vector2D> testCases;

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
    cout << m << "\n";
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