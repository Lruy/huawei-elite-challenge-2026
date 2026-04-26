#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <cfloat>
#include <deque>

using namespace std;
const double EPS = 1e-6;

// ------------------------------------------------------------
// 2D 向量 / 点
// ------------------------------------------------------------
struct Vector2D {
    double x, y;

    Vector2D(double x = 0, double y = 0) : x(x), y(y) {}
    Vector2D operator-(const Vector2D& other) const { return Vector2D(x - other.x, y - other.y); }
    Vector2D operator+(const Vector2D& other) const { return Vector2D(x + other.x, y + other.y); }
    Vector2D operator*(double scalar) const { return Vector2D(x * scalar, y * scalar); }
    Vector2D operator-() const { return Vector2D(-x, -y); }
    bool operator==(const Vector2D& other) const { return fabs(x - other.x) < EPS && fabs(y - other.y) < EPS; }

    double Dot(const Vector2D& other) const { return x * other.x + y * other.y; }
    double Cross(const Vector2D& other) const { return x * other.y - y * other.x; }
    double Length() const { return std::sqrt(x * x + y * y); }
    double LengthSq() const { return x * x + y * y; }
    Vector2D Normalize() const {
        double len = Length();
        if (len < EPS) return *this;
        return Vector2D(x / len, y / len);
    }
    Vector2D Perp() const { return Vector2D(-y, x); }   // 逆时针旋转90°
};

// 全局多边形数据
int n1 = 0, n2 = 0, m = 0;
vector<Vector2D> polygon1_raw, polygon2_raw;
vector<Vector2D> testCases;

// ------------------------------------------------------------
// 基础几何工具
// ------------------------------------------------------------
inline double Cross(const Vector2D& a, const Vector2D& b) { return a.x * b.y - a.y * b.x; }

// 点 p 是否在线段 ab 左侧（严格）
inline bool IsLeft(const Vector2D& a, const Vector2D& b, const Vector2D& p) {
    return Cross(b - a, p - a) > EPS;
}

// 多边形有向面积，用于判断方向
double SignedArea(const vector<Vector2D>& poly) {
    double area = 0;
    for (size_t i = 0; i < poly.size(); ++i) {
        const Vector2D& a = poly[i];
        const Vector2D& b = poly[(i + 1) % poly.size()];
        area += a.Cross(b);
    }
    return area * 0.5;
}

// 确保多边形为逆时针顺序（若为顺时针则反转）
void EnsureCCW(vector<Vector2D>& poly) {
    if (SignedArea(poly) < 0)
        reverse(poly.begin(), poly.end());
}

// 去除共线的相邻点
void RemoveCollinear(vector<Vector2D>& poly) {
    if (poly.size() < 3) return;
    vector<Vector2D> res;
    for (size_t i = 0; i < poly.size(); ++i) {
        const Vector2D& a = poly[(i + poly.size() - 1) % poly.size()];
        const Vector2D& b = poly[i];
        const Vector2D& c = poly[(i + 1) % poly.size()];
        if (fabs(Cross(b - a, c - b)) > EPS)
            res.push_back(b);
    }
    poly = res;
}

// ------------------------------------------------------------
// 凸多边形类（顶点逆时针，无共线）
// ------------------------------------------------------------
struct ConvexPolygon {
    vector<Vector2D> vertices;

    ConvexPolygon() = default;
    ConvexPolygon(const vector<Vector2D>& v) : vertices(v) {
        EnsureCCW(vertices);
        RemoveCollinear(vertices);
    }

    // 计算 AABB
    void GetAABB(Vector2D& min, Vector2D& max) const {
        min = max = vertices[0];
        for (const auto& v : vertices) {
            if (v.x < min.x) min.x = v.x;
            if (v.y < min.y) min.y = v.y;
            if (v.x > max.x) max.x = v.x;
            if (v.y > max.y) max.y = v.y;
        }
    }

    // 点是否在凸多边形内（包含边界）
    bool Contains(const Vector2D& p) const {
        const size_t n = vertices.size();
        if (n < 3) return false;
        for (size_t i = 0; i < n; ++i) {
            const Vector2D& a = vertices[i];
            const Vector2D& b = vertices[(i + 1) % n];
            if (Cross(b - a, p - a) < -EPS)
                return false;
        }
        return true;
    }

    // 获取多边形中心（顶点平均）
    Vector2D GetCenter() const {
        Vector2D c(0, 0);
        if (vertices.empty()) return c;
        for (const auto& v : vertices) c = c + v;
        return c * (1.0 / vertices.size());
    }
};

// ------------------------------------------------------------
// 耳切法三角化（将简单多边形分解为三角形）
// ------------------------------------------------------------
bool IsEar(const vector<Vector2D>& poly, size_t u, size_t v, size_t w, const vector<size_t>& indices) {
    const Vector2D& a = poly[indices[u]];
    const Vector2D& b = poly[indices[v]];
    const Vector2D& c = poly[indices[w]];

    // 角必须为凸（逆时针方向）
    if (Cross(b - a, c - b) <= EPS)
        return false;

    // 检查其他顶点是否在三角形内部
    for (size_t i = 0; i < indices.size(); ++i) {
        if (i == u || i == v || i == w) continue;
        const Vector2D& p = poly[indices[i]];
        // 点是否在三角形内（使用重心坐标）
        double s1 = Cross(b - a, p - a);
        double s2 = Cross(c - b, p - b);
        double s3 = Cross(a - c, p - c);
        if (s1 >= -EPS && s2 >= -EPS && s3 >= -EPS) return false;
    }
    return true;
}

vector<ConvexPolygon> Triangulate(const vector<Vector2D>& poly) {
    vector<Vector2D> clean = poly;
    RemoveCollinear(clean);
    if (clean.size() < 3) return {};

    // 确保逆时针
    EnsureCCW(clean);
    const size_t n = clean.size();
    if (n == 3) return {ConvexPolygon(clean)};

    vector<size_t> indices(n);
    for (size_t i = 0; i < n; ++i) indices[i] = i;

    vector<ConvexPolygon> triangles;
    while (indices.size() > 3) {
        bool earFound = false;
        for (size_t i = 0; i < indices.size(); ++i) {
            size_t prev = (i + indices.size() - 1) % indices.size();
            size_t next = (i + 1) % indices.size();
            if (IsEar(clean, prev, i, next, indices)) {
                triangles.emplace_back(vector<Vector2D>{
                    clean[indices[prev]], clean[indices[i]], clean[indices[next]]
                });
                indices.erase(indices.begin() + i);
                earFound = true;
                break;
            }
        }
        if (!earFound) {
            // 如果没找到耳，可能是退化多边形，退回原顶点集
            break;
        }
    }
    if (indices.size() == 3) {
        triangles.emplace_back(vector<Vector2D>{
            clean[indices[0]], clean[indices[1]], clean[indices[2]]
        });
    }
    return triangles;
}

// ------------------------------------------------------------
// Minkowski 和（用于两个凸多边形，B 需传入 -B）
// ------------------------------------------------------------
ConvexPolygon MinkowskiSum(const ConvexPolygon& A, const ConvexPolygon& B) {
    // 寻找 A 和 B 中最低最左的点
    size_t ia = 0, ib = 0;
    for (size_t i = 1; i < A.vertices.size(); ++i)
        if (A.vertices[i].y < A.vertices[ia].y - EPS ||
           (fabs(A.vertices[i].y - A.vertices[ia].y) < EPS && A.vertices[i].x < A.vertices[ia].x))
            ia = i;
    for (size_t i = 1; i < B.vertices.size(); ++i)
        if (B.vertices[i].y < B.vertices[ib].y - EPS ||
           (fabs(B.vertices[i].y - B.vertices[ib].y) < EPS && B.vertices[i].x < B.vertices[ib].x))
            ib = i;

    vector<Vector2D> result;
    result.reserve(A.vertices.size() + B.vertices.size());
    size_t a = ia, b = ib;
    size_t aCount = 0, bCount = 0;
    const size_t nA = A.vertices.size(), nB = B.vertices.size();

    while (aCount < nA || bCount < nB) {
        result.push_back(A.vertices[a] + B.vertices[b]);

        if (aCount == nA) {
            b = (b + 1) % nB;
            bCount++;
            continue;
        }
        if (bCount == nB) {
            a = (a + 1) % nA;
            aCount++;
            continue;
        }

        Vector2D edgeA = A.vertices[(a + 1) % nA] - A.vertices[a];
        Vector2D edgeB = B.vertices[(b + 1) % nB] - B.vertices[b];
        double cross = Cross(edgeA, edgeB);
        if (cross > EPS) {
            a = (a + 1) % nA;
            aCount++;
        } else if (cross < -EPS) {
            b = (b + 1) % nB;
            bCount++;
        } else {
            // 共线，同时前进
            a = (a + 1) % nA;
            aCount++;
            b = (b + 1) % nB;
            bCount++;
        }
    }

    // 移除可能的冗余共线点
    ConvexPolygon resPoly(result);
    return resPoly;
}

// ------------------------------------------------------------
// 点到凸多边形的最小距离（内部返回正，外部返回负）
// 同时返回分离方向（从最近点指向外部）
// ------------------------------------------------------------
double PointToConvexDistance(const Vector2D& p, const ConvexPolygon& poly, Vector2D& outDir) {
    const size_t n = poly.vertices.size();
    if (n == 0) return -1.0;

    // 若点在内部
    bool inside = poly.Contains(p);
    double minDist = DBL_MAX;
    Vector2D bestDir(0, 0);

    for (size_t i = 0; i < n; ++i) {
        const Vector2D& a = poly.vertices[i];
        const Vector2D& b = poly.vertices[(i + 1) % n];
        Vector2D ab = b - a;
        Vector2D ap = p - a;
        double abLenSq = ab.LengthSq();
        double t = (abLenSq > EPS) ? max(0.0, min(1.0, ap.Dot(ab) / abLenSq)) : 0.0;
        Vector2D closest = a + ab * t;
        double dist = (p - closest).Length();
        Vector2D dir = (p - closest).Normalize();

        if (inside) {
            // 内部点到边的距离，方向为边法向向外
            Vector2D edge = b - a;
            Vector2D normal = edge.Perp().Normalize();  // 指向外部（因为顶点逆时针）
            // 确保法线指向外部
            Vector2D toCenter = poly.GetCenter(); - (a + b) * 0.5;
            if (normal.Dot(toCenter) > 0) normal = normal * -1.0;
            dist = (closest - p).Dot(normal); // 有符号距离（正表示外部）
            if (dist < minDist) {
                minDist = dist;
                bestDir = normal;
            }
        } else {
            // 外部点到边的最近距离
            if (dist < minDist - EPS) {
                minDist = dist;
                bestDir = dir;
            }
        }
    }

    outDir = bestDir;
    return inside ? minDist : -minDist;
}

// ------------------------------------------------------------
// BVH 节点（存储凸多边形列表，用于加速查询）
// ------------------------------------------------------------
struct BVHNode {
    Vector2D aabbMin, aabbMax;
    int start, end;          // 叶节点：在多边形列表中的区间 [start, end)
    int leftChild, rightChild; // -1 表示叶节点

    BVHNode() : start(0), end(0), leftChild(-1), rightChild(-1) {}
};

class BVHTree {
public:
    vector<ConvexPolygon> polys;
    vector<BVHNode> nodes;

    void Build() {
        if (polys.empty()) return;
        nodes.clear();
        // 构建所有对象的 AABB 并分配索引
        vector<int> indices(polys.size());
        for (size_t i = 0; i < polys.size(); ++i) indices[i] = i;
        nodes.reserve(polys.size() * 2);
        BuildRecursive(indices, 0, indices.size());
    }

    // 查询点 p，返回最小分离向量（若不相交则为零向量）
    Vector2D QueryMTV(const Vector2D& p) const {
        Vector2D bestMTV(0, 0);
        double bestDist = DBL_MAX;
        if (nodes.empty()) return bestMTV;

        vector<int> stack;
        stack.push_back(0);
        while (!stack.empty()) {
            int idx = stack.back();
            stack.pop_back();
            const BVHNode& node = nodes[idx];
            // 若点不在该节点的 AABB 内（扩展微小容差），直接跳过
            if (p.x < node.aabbMin.x - EPS || p.x > node.aabbMax.x + EPS ||
                p.y < node.aabbMin.y - EPS || p.y > node.aabbMax.y + EPS)
                continue;

            if (node.leftChild == -1) {
                // 叶节点
                for (int i = node.start; i < node.end; ++i) {
                    const ConvexPolygon& poly = polys[i];
                    Vector2D dir;
                    double dist = PointToConvexDistance(p, poly, dir);
                    if (dist > 0) { // 内部碰撞
                        if (dist < bestDist) {
                            bestDist = dist;
                            bestMTV = dir * dist;
                        }
                    }
                }
            } else {
                stack.push_back(node.rightChild);
                stack.push_back(node.leftChild);
            }
        }
        return bestMTV;
    }

private:
    int BuildRecursive(vector<int>& indices, int l, int r) {
        if (l >= r) return -1;
        int nodeIdx = nodes.size();
        nodes.emplace_back();
        BVHNode& node = nodes.back();

        // 计算整个区间的 AABB
        Vector2D minV(DBL_MAX, DBL_MAX), maxV(-DBL_MAX, -DBL_MAX);
        for (int i = l; i < r; ++i) {
            const ConvexPolygon& poly = polys[indices[i]];
            Vector2D pMin, pMax;
            poly.GetAABB(pMin, pMax);
            if (pMin.x < minV.x) minV.x = pMin.x;
            if (pMin.y < minV.y) minV.y = pMin.y;
            if (pMax.x > maxV.x) maxV.x = pMax.x;
            if (pMax.y > maxV.y) maxV.y = pMax.y;
        }
        node.aabbMin = minV;
        node.aabbMax = maxV;

        if (r - l <= 4) { // 叶子节点阈值
            node.start = l;
            node.end = r;
            return nodeIdx;
        }

        // 选择划分轴（取跨度最大的轴）
        double dx = maxV.x - minV.x;
        double dy = maxV.y - minV.y;
        int axis = (dx > dy) ? 0 : 1;

        // 按中心坐标排序
        sort(indices.begin() + l, indices.begin() + r,
             [&](int a, int b) {
                 Vector2D cA = polys[a].GetCenter();
                 Vector2D cB = polys[b].GetCenter();;
                 return (axis == 0) ? (cA.x < cB.x) : (cA.y < cB.y);
             });
        int mid = (l + r) / 2;
        node.leftChild = BuildRecursive(indices, l, mid);
        node.rightChild = BuildRecursive(indices, mid, r);
        return nodeIdx;
    }
};

// ------------------------------------------------------------
// 全局数据：凸分解结果、NFP BVH
// ------------------------------------------------------------
vector<ConvexPolygon> convex1, convex2;
BVHTree nfpBVH;

// ------------------------------------------------------------
// 预处理（在收到 "OK" 后执行一次）
// ------------------------------------------------------------
void PreProcess() {
    // 1. 凸分解
    convex1 = Triangulate(polygon1_raw);
    convex2 = Triangulate(polygon2_raw);

    // 2. 计算所有凸对 (A_i, -B_j) 的 Minkowski 和 (NFP)
    for (const auto& A : convex1) {
        for (const auto& B : convex2) {
            // 计算 -B
            vector<Vector2D> negB;
            negB.reserve(B.vertices.size());
            for (const auto& v : B.vertices)
                negB.push_back(-v);
            ConvexPolygon negBPoly(negB);
            ConvexPolygon nfp = MinkowskiSum(A, negBPoly);
            if (!nfp.vertices.empty())
                nfpBVH.polys.push_back(nfp);
        }
    }

    // 3. 构建 BVH
    nfpBVH.Build();
}

// ------------------------------------------------------------
// 查询 MTV（每个测试向量调用一次）
// ------------------------------------------------------------
Vector2D GenSolution(const Vector2D& vec) {
    return nfpBVH.QueryMTV(vec);
}

// ------------------------------------------------------------
// 主程序（保留原框架，只替换算法部分）
// ------------------------------------------------------------
int main() {
    // =============== 1. read polygons ===================
    cin >> n1 >> n2;

    if (n1 <= 0 || n2 <= 0) {
        cerr << "Input data error: the number of vertices of both polygons should be greater than 2" << endl;
        return 1;
    }

    polygon1_raw.resize(n1);
    for (int i = 0; i < n1; ++i) {
        cin >> polygon1_raw[i].x >> polygon1_raw[i].y;
    }

    polygon2_raw.resize(n2);
    for (int i = 0; i < n2; ++i) {
        cin >> polygon2_raw[i].x >> polygon2_raw[i].y;
    }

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
    cout << m << endl;
    for (int i = 0; i < m; ++i) {
        const Vector2D& res = GenSolution(testCases[i]);
        cout << fixed << std::setprecision(5) << res.x << " " << res.y << endl;
        cout.flush();
    }

    cout << "OK" << endl;
    cout.flush();

    return 0;
}