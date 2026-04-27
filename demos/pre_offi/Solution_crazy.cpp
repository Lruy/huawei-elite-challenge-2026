#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>
#include <algorithm>

using namespace std;

// 精度容忍度
const double EPSILON = 1e-8;

// 基础几何结构：点/向量
struct Point {
    double x, y;
    Point(double _x = 0, double _y = 0) : x(_x), y(_y) {}
    Point operator+(const Point& other) const { return Point(x + other.x, y + other.y); }
    Point operator-(const Point& other) const { return Point(x - other.x, y - other.y); }
    double dot(const Point& other) const { return x * other.x + y * other.y; }
    double cross(const Point& other) const { return x * other.y - y * other.x; }
    double length() const { return sqrt(x * x + y * y); }
    void normalize() {
        double len = length();
        if (len > EPSILON) { x /= len; y /= len; }
    }
};

// 轴对齐包围盒 (AABB)
struct AABB {
    double minX, minY, maxX, maxY;
    
    AABB() : minX(1e9), minY(1e9), maxX(-1e9), maxY(-1e9) {}
    
    void addPoint(const Point& p) {
        minX = min(minX, p.x); minY = min(minY, p.y);
        maxX = max(maxX, p.x); maxY = max(maxY, p.y);
    }
    
    AABB translate(const Point& offset) const {
        AABB res;
        res.minX = minX + offset.x; res.minY = minY + offset.y;
        res.maxX = maxX + offset.x; res.maxY = maxY + offset.y;
        return res;
    }
    
    bool intersect(const AABB& other) const {
        if (maxX < other.minX - EPSILON || minX > other.maxX + EPSILON) return false;
        if (maxY < other.minY - EPSILON || minY > other.maxY + EPSILON) return false;
        return true;
    }
};

// 简单多边形结构 (SoA / AoS 混合，方便计算)
struct Polygon {
    vector<Point> vertices;
    AABB bbox;
    
    void buildBBox() {
        for (const auto& p : vertices) bbox.addPoint(p);
    }
};

// --- 算法核心区域 ---

// 预处理阶段：在这里加入你的【凸分解】与【闵可夫斯基差】预计算逻辑
void preprocess(Polygon& polyA, Polygon& polyB) {
    polyA.buildBBox();
    polyB.buildBBox();
    
    // TODO: 1. 将 polyA 和 polyB 进行 Hertel-Mehlhorn 凸分解
    // TODO: 2. 计算并存储所有子凸包对的 NFP (闵氏差)
    // TODO: 3. 为生成的 NFP 构建 BVH / AABB Tree 以加速查询
}

// 求解最小平移向量 (MTV)
// 注意：这里提供的是一个基础的 SAT (分离轴) 碰撞检测与包围盒推挤逻辑
// 你需要在这里替换为你预处理好的 NFP 点定位与边界测距逻辑
Point computeMTV(const Polygon& polyA, const Polygon& polyB, const Point& offsetB) {
    // 1. Broad-Phase (粗筛)：包围盒快速拒绝
    AABB movedBBoxB = polyB.bbox.translate(offsetB);
    if (!polyA.bbox.intersect(movedBBoxB)) {
        return Point(0.0, 0.0); // 无重叠，不需要平移
    }
    
    // 2. Narrow-Phase (精筛)：精确计算 MTV
    // 以下为近似推挤逻辑（仅作框架演示）：寻找将 BBox 推出的最短距离
    // 实际比赛中，这里必须使用你通过 NFP 算出的精确到边界的投影向量！
    
    double overlapLeft = movedBBoxB.maxX - polyA.bbox.minX;
    double overlapRight = polyA.bbox.maxX - movedBBoxB.minX;
    double overlapBottom = movedBBoxB.maxY - polyA.bbox.minY;
    double overlapTop = polyA.bbox.maxY - movedBBoxB.minY;
    
    double minOverlap = overlapLeft;
    Point mtv(-overlapLeft, 0.0);
    
    if (overlapRight < minOverlap) { minOverlap = overlapRight; mtv = Point(overlapRight, 0.0); }
    if (overlapBottom < minOverlap) { minOverlap = overlapBottom; mtv = Point(0.0, -overlapBottom); }
    if (overlapTop < minOverlap) { mtv = Point(0.0, overlapTop); }
    
    // 加上极小的安全余量，防止被判题器的精度卡掉
    double len = mtv.length();
    if (len > 0) {
        mtv.x += (mtv.x / len) * 1e-7;
        mtv.y += (mtv.y / len) * 1e-7;
    }
    
    return mtv;
}

// --- 交互控制与主循环 ---
int main() {
    // 极致 I/O 优化
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    cout << fixed << setprecision(5);
    
    Polygon polyA, polyB;
    int nA, nB;
    string token;
    
    // ================= 第一轮交互：初始化数据 =================
    if (!(cin >> nA >> nB)) return 0;
    
    polyA.vertices.resize(nA);
    for (int i = 0; i < nA; ++i) {
        cin >> polyA.vertices[i].x >> polyA.vertices[i].y;
    }
    
    polyB.vertices.resize(nB);
    for (int i = 0; i < nB; ++i) {
        cin >> polyB.vertices[i].x >> polyB.vertices[i].y;
    }
    
    cin >> token; // 读取 "OK"
    
    // 执行 10 秒预处理
    preprocess(polyA, polyB);
    
    // 预处理完成，通知交互器
    cout << "OK\n";
    cout.flush(); // 必须 flush！
    
    // ================= 第二轮交互：全量测试点求解 =================
    int N;
    if (!(cin >> N)) return 0;
    
    vector<Point> offsets(N);
    for (int i = 0; i < N; ++i) {
        cin >> offsets[i].x >> offsets[i].y;
    }
    
    cin >> token; // 读取 "OK"
    
    // 输出结果总数
    cout << N << "\n";
    
    // 90秒内的性能压榨区：遍历测试点求解
    for (int i = 0; i < N; ++i) {
        Point mtv = computeMTV(polyA, polyB, offsets[i]);
        cout << mtv.x << " " << mtv.y << "\n";
    }
    
    // 求解完成，结束进程
    cout << "OK\n";
    cout.flush();
    
    return 0;
}