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

// 预计算的数据结构
struct AxisData {
    Vector2D axis;          // 单位法线轴
    double p1_min, p1_max;  // 多边形1在该轴上的投影区间
    double p2_min, p2_max;  // 多边形2在原位置时在该轴上的投影区间
};

vector<AxisData> axesData;   // 存储所有需要检查的轴及其投影数据
Vector2D center1;            // 多边形1的中心
Vector2D center2_original;   // 多边形2的原始中心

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

Vector2D GenSolution(const Vector2D& vec)
{
    double minOverlap = numeric_limits<double>::infinity();
    Vector2D smallestAxis;

    // 计算平移后的多边形2中心
    Vector2D centerB = center2_original + vec;

    // 遍历所有预计算的轴
    for (const auto& data : axesData) {
        // 平移后的多边形2投影 = 原投影 + 平移向量在轴上的投影
        double offset = vec.Dot(data.axis);
        double p2_min = data.p2_min + offset;
        double p2_max = data.p2_max + offset;

        // 检查是否分离（考虑浮点误差）
        if (data.p1_max + EPS < p2_min || p2_max + EPS < data.p1_min) {
            return {0.0, 0.0};  // 存在分离轴，不相交
        }

        // 计算重叠深度
        double overlap = min(data.p1_max, p2_max) - max(data.p1_min, p2_min);
        if (overlap < minOverlap) {
            minOverlap = overlap;
            smallestAxis = data.axis;
        }
    }

    // 根据中心连线方向调整轴方向
    Vector2D dir = centerB - center1;
    if (smallestAxis.Dot(dir) < 0.0) {
        smallestAxis = smallestAxis * -1.0;
    }

    return smallestAxis * minOverlap;
}

// 选手在规定的时间内进行预处理，完成后返回OK
// 预处理函数：计算所有轴以及对应的投影区间
void PreProcess()
{
    // 计算两个多边形的中心
    center1 = polygon1.GetCenter();
    center2_original = polygon2.GetCenter();

    // 辅助函数：计算多边形在给定轴上的投影
    auto project = [](const Polygon& poly, const Vector2D& axis) -> pair<double, double> {
        double minProj = poly.vertices[0].Dot(axis);
        double maxProj = minProj;
        for (size_t i = 1; i < poly.vertices.size(); ++i) {
            double proj = poly.vertices[i].Dot(axis);
            if (proj < minProj) minProj = proj;
            if (proj > maxProj) maxProj = proj;
        }
        return {minProj, maxProj};
    };

    // 1. 多边形1的所有边法线
    for (size_t i = 0; i < polygon1.vertices.size(); ++i) {
        Vector2D p1 = polygon1.vertices[i];
        Vector2D p2 = polygon1.vertices[(i + 1) % polygon1.vertices.size()];
        Vector2D edge = p2 - p1;
        Vector2D axis = edge.Perp().Normalize();

        auto p1_proj = project(polygon1, axis);
        auto p2_proj = project(polygon2, axis);
        axesData.push_back({axis, p1_proj.first, p1_proj.second, p2_proj.first, p2_proj.second});
    }

    // 2. 多边形2的所有边法线
    for (size_t i = 0; i < polygon2.vertices.size(); ++i) {
        Vector2D p1 = polygon2.vertices[i];
        Vector2D p2 = polygon2.vertices[(i + 1) % polygon2.vertices.size()];
        Vector2D edge = p2 - p1;
        Vector2D axis = edge.Perp().Normalize();

        auto p1_proj = project(polygon1, axis);
        auto p2_proj = project(polygon2, axis);
        axesData.push_back({axis, p1_proj.first, p1_proj.second, p2_proj.first, p2_proj.second});
    }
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