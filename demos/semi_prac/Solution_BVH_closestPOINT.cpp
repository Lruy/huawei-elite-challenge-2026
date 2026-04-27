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

struct Edge {
    Vector2D a, b;
    Vector2D dir;
    Vector2D normal;
};

vector<Edge> edges;

// 网格索引
const int GRID_SIZE = 128;
vector<vector<vector<int>>> grid;

double minX, maxX, minY, maxY;
double cellW, cellH;

double Cross(const Vector2D& a, const Vector2D& b) {
    return a.x * b.y - a.y * b.x;
}

double PointSegmentDistance(const Vector2D& p, const Edge& e, Vector2D& closest) {
    Vector2D ab = e.b - e.a;
    double t = (p - e.a).Dot(ab) / ab.Dot(ab);
    t = max(0.0, min(1.0, t));
    closest = e.a + ab * t;
    return (p - closest).Length();
}

pair<int,int> GetCell(const Vector2D& p) {
    int gx = (int)((p.x - minX) / cellW);
    int gy = (int)((p.y - minY) / cellH);
    gx = max(0, min(GRID_SIZE-1, gx));
    gy = max(0, min(GRID_SIZE-1, gy));
    return {gx, gy};
}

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

// 选手在规定的时间内进行预处理，完成后返回OK
void PreProcess()
{
    edges.clear();

    minX = minY = 1e18;
    maxX = maxY = -1e18;

    for (auto& v : polygon1.vertices) {
        minX = min(minX, v.x);
        maxX = max(maxX, v.x);
        minY = min(minY, v.y);
        maxY = max(maxY, v.y);
    }

    cellW = (maxX - minX) / GRID_SIZE + 1e-9;
    cellH = (maxY - minY) / GRID_SIZE + 1e-9;

    grid.assign(GRID_SIZE, vector<vector<int>>(GRID_SIZE));

    int n = polygon1.vertices.size();
    for (int i = 0; i < n; i++) {
        Vector2D a = polygon1.vertices[i];
        Vector2D b = polygon1.vertices[(i+1)%n];

        Edge e;
        e.a = a;
        e.b = b;
        e.dir = b - a;
        e.normal = e.dir.Perp().Normalize();

        edges.push_back(e);

        auto c1 = GetCell(a);
        auto c2 = GetCell(b);

        grid[c1.first][c1.second].push_back(i);
        grid[c2.first][c2.second].push_back(i);
    }
}

Vector2D GenSolution(const Vector2D& vec)
{
    Polygon polyB = polygon2;
    polyB.MoveByVec(vec);

    double minOverlap = 1e18;
    Vector2D bestAxis(0,0);

    // 收集候选边（来自 polygon1 + polygon2）
    vector<Vector2D> axes;

    // ==== 1. polygon2 自身边（必须）====
    for (int i = 0; i < polyB.vertices.size(); i++) {
        Vector2D a = polyB.vertices[i];
        Vector2D b = polyB.vertices[(i+1)%polyB.vertices.size()];
        Vector2D edge = b - a;
        axes.push_back(edge.Perp().Normalize());
    }

    // ==== 2. polygon1 局部边（用grid筛选）====
    for (auto& v : polyB.vertices) {
        auto cell = GetCell(v);

        for (int dx=-1; dx<=1; dx++) {
            for (int dy=-1; dy<=1; dy++) {
                int gx = cell.first + dx;
                int gy = cell.second + dy;
                if (gx<0||gx>=GRID_SIZE||gy<0||gy>=GRID_SIZE) continue;

                for (int idx : grid[gx][gy]) {
                    Vector2D edge = edges[idx].b - edges[idx].a;
                    axes.push_back(edge.Perp().Normalize());
                }
            }
        }
    }

    // ==== 3. 去重（避免数值爆炸）====
    vector<Vector2D> uniqueAxes;
    for (auto& a : axes) {
        bool ok = true;
        for (auto& b : uniqueAxes) {
            if (fabs(a.Dot(b)) > 0.999) {
                ok = false;
                break;
            }
        }
        if (ok) uniqueAxes.push_back(a);
    }

    // ==== 4. SAT on candidate axes ====
    for (auto& axis : uniqueAxes) {

        Projection projA = ProjectPolygon(polygon1, axis);
        Projection projB = ProjectPolygon(polyB, axis);

        if (projA.max <= projB.min || projB.max <= projA.min) {
            return {0,0}; // 已分离
        }

        double overlap = min(projA.max, projB.max) - max(projA.min, projB.min);

        if (overlap < minOverlap) {
            minOverlap = overlap;
            bestAxis = axis;
        }
    }

    // ==== 5. 方向修正 ====
    Vector2D centerA = polygon1.GetCenter();
    Vector2D centerB = polyB.GetCenter();
    Vector2D dir = centerB - centerA;

    if (bestAxis.Dot(dir) < 0) bestAxis = bestAxis * -1.0;

    return bestAxis * minOverlap;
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
    cout << m << endl;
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