#pragma GCC optimize("Ofast,unroll-loops")
#pragma GCC target("avx2,bmi,bmi2,lzcnt,popcnt")

#include <cstdio>
#include <cmath>
#include <algorithm>

using namespace std;

constexpr int MAX_N = 100005;
constexpr int MAX_M = 100005;
constexpr int MAX_AXES = MAX_N * 2 + 5;   // 两个多边形的边法线总数上界

struct Vec2 { double x, y; };

struct AxisTmp {
    double ax, ay;
    double gap1, gap2;      // gap1 = p1_max - p2_min, gap2 = p2_max - p1_min
    double center_base;     // ((c2-c1) dot axis)
    double sep_gap;         // 原来排序用的 gap
};

struct AxisCache {
    alignas(64) double ax[MAX_AXES];
    alignas(64) double ay[MAX_AXES];
    alignas(64) double gap1[MAX_AXES];
    alignas(64) double gap2[MAX_AXES];
    alignas(64) double center_base[MAX_AXES];
    int size = 0;
} cache;

Vec2 poly1[MAX_N], poly2[MAX_N];
double qx[MAX_M], qy[MAX_M];

Vec2 all_axes[MAX_AXES];
Vec2 unique_axes[MAX_AXES];
AxisTmp temp_cache[MAX_AXES];

int n1, n2, m;
int all_axes_size = 0, unique_axes_size = 0, temp_cache_size = 0;
double c1x, c1y, c2x, c2y;

static inline double my_abs(double x) { return x < 0 ? -x : x; }

void precompute() {
    // 先算中心点（保持你当前选方向的语义）
    c1x = c1y = 0.0;
    c2x = c2y = 0.0;
    for (int i = 0; i < n1; ++i) { c1x += poly1[i].x; c1y += poly1[i].y; }
    for (int i = 0; i < n2; ++i) { c2x += poly2[i].x; c2y += poly2[i].y; }
    c1x /= n1; c1y /= n1;
    c2x /= n2; c2y /= n2;

    auto add_axes = [](const Vec2* p, int n) {
        for (int i = 0; i < n; ++i) {
            double dx = p[(i + 1) % n].x - p[i].x;
            double dy = p[(i + 1) % n].y - p[i].y;
            double len2 = dx * dx + dy * dy;
            if (len2 < 1e-24) continue;

            double inv_len = 1.0 / sqrt(len2);
            double nx = -dy * inv_len;
            double ny =  dx * inv_len;

            // 保持和你原来一样的法线方向统一方式
            if (ny < -1e-9 || (my_abs(ny) < 1e-9 && nx < -1e-9)) {
                nx = -nx;
                ny = -ny;
            }
            all_axes[all_axes_size++] = {nx, ny};
        }
    };

    all_axes_size = 0;
    add_axes(poly1, n1);
    add_axes(poly2, n2);

    // 保持你原本的排序/去重策略，尽量不动准确率画像
    sort(all_axes, all_axes + all_axes_size, [](const Vec2& a, const Vec2& b) {
        return my_abs(a.x - b.x) > 1e-9 ? a.x < b.x : a.y < b.y;
    });

    unique_axes_size = 0;
    for (int i = 0; i < all_axes_size; ++i) {
        const Vec2& a = all_axes[i];
        if (unique_axes_size == 0 ||
            my_abs(a.x - unique_axes[unique_axes_size - 1].x) > 1e-9 ||
            my_abs(a.y - unique_axes[unique_axes_size - 1].y) > 1e-9) {
            unique_axes[unique_axes_size++] = a;
        }
    }

    temp_cache_size = 0;
    const double dcx = c2x - c1x;
    const double dcy = c2y - c1y;

    for (int i = 0; i < unique_axes_size; ++i) {
        const double ax = unique_axes[i].x;
        const double ay = unique_axes[i].y;

        double p1m = 1e100, p1M = -1e100;
        double p2m = 1e100, p2M = -1e100;

        for (int k = 0; k < n1; ++k) {
            double d = poly1[k].x * ax + poly1[k].y * ay;
            if (d < p1m) p1m = d;
            if (d > p1M) p1M = d;
        }
        for (int k = 0; k < n2; ++k) {
            double d = poly2[k].x * ax + poly2[k].y * ay;
            if (d < p2m) p2m = d;
            if (d > p2M) p2M = d;
        }

        double sep_gap = max(0.0, p1m - p2M) + max(0.0, p2m - p1M);

        temp_cache[temp_cache_size++] = {
            ax, ay,
            p1M - p2m,           // gap1
            p2M - p1m,           // gap2
            dcx * ax + dcy * ay, // center_base
            sep_gap
        };
    }

    sort(temp_cache, temp_cache + temp_cache_size, [](const AxisTmp& a, const AxisTmp& b) {
        return a.sep_gap > b.sep_gap;
    });

    cache.size = temp_cache_size;
    for (int i = 0; i < temp_cache_size; ++i) {
        cache.ax[i] = temp_cache[i].ax;
        cache.ay[i] = temp_cache[i].ay;
        cache.gap1[i] = temp_cache[i].gap1;
        cache.gap2[i] = temp_cache[i].gap2;
        cache.center_base[i] = temp_cache[i].center_base;
    }
}

int main() {
    if (scanf("%d %d", &n1, &n2) != 2) return 0;

    for (int i = 0; i < n1; ++i) scanf("%lf %lf", &poly1[i].x, &poly1[i].y);
    for (int i = 0; i < n2; ++i) scanf("%lf %lf", &poly2[i].x, &poly2[i].y);

    char buf[32];
    scanf("%s", buf);

    precompute();

    printf("OK\n");
    fflush(stdout);

    if (scanf("%d", &m) != 1) return 0;
    for (int i = 0; i < m; ++i) scanf("%lf %lf", &qx[i], &qy[i]);
    scanf("%s", buf);

    const int axes_size = cache.size;
    const double* __restrict ax_ptr = cache.ax;
    const double* __restrict ay_ptr = cache.ay;
    const double* __restrict gap1_ptr = cache.gap1;
    const double* __restrict gap2_ptr = cache.gap2;
    const double* __restrict center_ptr = cache.center_base;

    const double EPS = 1e-9;
    const double ZERO_EPS = 1e-12;

    int last_sep = 0;

    for (int i = 0; i < m; ++i) {
        const double x = qx[i];
        const double y = qy[i];

        // 安全 warm-start：只用于提前判 0 0，不改变正确结果
        {
            const double s = x * ax_ptr[last_sep] + y * ay_ptr[last_sep];
            const double d1 = gap1_ptr[last_sep] - s;
            const double d2 = gap2_ptr[last_sep] + s;
            if (d1 <= EPS || d2 <= EPS) {
                printf("0.00000 0.00000\n");
                continue;
            }
        }

        double min_overlap = 1e100;
        double bx = 0.0, by = 0.0;
        double best_center = 0.0;
        bool collided = true;

        for (int j = 0; j < axes_size; ++j) {
            const double s  = x * ax_ptr[j] + y * ay_ptr[j];
            const double d1 = gap1_ptr[j] - s;
            const double d2 = gap2_ptr[j] + s;

            if (d1 <= EPS || d2 <= EPS) {
                collided = false;
                last_sep = j;
                break;
            }

            const double overlap = (d1 < d2 ? d1 : d2);

            if (overlap < min_overlap) {
                min_overlap = overlap;
                bx = ax_ptr[j];
                by = ay_ptr[j];
                best_center = center_ptr[j] + s;
            }
        }

        if (!collided) {
            printf("0.00000 0.00000\n");
        } else {
            // 保持你当前版本的“中心点决定方向”语义
            if (best_center < 0.0) {
                bx = -bx;
                by = -by;
            }

            double rx = bx * min_overlap;
            double ry = by * min_overlap;
            if (my_abs(rx) < ZERO_EPS) rx = 0.0;
            if (my_abs(ry) < ZERO_EPS) ry = 0.0;

            printf("%.5f %.5f\n", rx, ry);
        }
    }

    printf("OK\n");
    fflush(stdout);
    return 0;
}