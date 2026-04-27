#pragma GCC target("avx2","fma") 
#include <cstdio>
#include <cstdint>
#include <immintrin.h>

using namespace std;

#define likely(x)   __builtin_expect(!!(x), 1)
#define unlikely(x) __builtin_expect(!!(x), 0)

// ==========================================
// 1. 极速潮汐 I/O (不变)
// ==========================================
constexpr int MAX_Q = 50005;
alignas(64) double queriesX[MAX_Q];
alignas(64) double queriesY[MAX_Q];

char outBuf[1 << 25];
char* outPtr = outBuf;

inline double readDouble() {
    double f = 1.0; int ch = getchar();
    while (ch < '0' || ch > '9') { if (ch == EOF) return 0; if (ch == '-') f = -1.0; ch = getchar(); }
    uint64_t int_part = 0;
    while (ch >= '0' && ch <= '9') { int_part = int_part * 10 + (ch & 15); ch = getchar(); }
    if (ch == '.') {
        uint64_t frac_part = 0; double div = 1.0; ch = getchar();
        while (ch >= '0' && ch <= '9') { frac_part = frac_part * 10 + (ch & 15); div *= 10.0; ch = getchar(); }
        return f * (int_part + frac_part / div);
    }
    return f * int_part;
}

inline void skipOK() {
    int ch;
    while ((ch = getchar()) != 'O' && ch != EOF);
    while ((ch = getchar()) != 'K' && ch != EOF);
}

inline void writeDouble5(double v) {
    if (v < 0) { *outPtr++ = '-'; v = -v; }
    uint64_t val = (uint64_t)(v * 100000.0 + 0.5);
    uint32_t int_part = val / 100000, frac_part = val % 100000;
    if (int_part == 0) { *outPtr++ = '0'; }
    else {
        char temp[12]; int t_idx = 0;
        while (int_part > 0) { temp[t_idx++] = (int_part % 10) | 48; int_part /= 10; }
        while (t_idx > 0) *outPtr++ = temp[--t_idx];
    }
    *outPtr++ = '.';
    outPtr[4] = (frac_part % 10) | 48; frac_part /= 10;
    outPtr[3] = (frac_part % 10) | 48; frac_part /= 10;
    outPtr[2] = (frac_part % 10) | 48; frac_part /= 10;
    outPtr[1] = (frac_part % 10) | 48; frac_part /= 10;
    outPtr[0] = (frac_part) | 48;
    outPtr += 5;
}

inline void pushZero() {
    *outPtr++ = '0'; *outPtr++ = '.'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = ' ';
    *outPtr++ = '0'; *outPtr++ = '.'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '\n';
}

// ==========================================
// 2. 16 轴参数（AVX 友好布局）
// ==========================================
// 原始标量仍保留（用于小循环距离归约）
alignas(64) const double ax_px[16] = {1, 0, 1, 1, 2, 2, 1, 1, 3, 3, 1, 1, 3, 3, 2, 2};
alignas(64) const double ax_py[16] = {0, 1, 1, -1, 1, -1, 2, -2, 1, -1, 3, -3, 2, -2, 3, -3};

alignas(64) const double ax_sq_inv[16] = {
    1.0, 1.0, 0.5, 0.5, 0.2, 0.2, 0.2, 0.2,
    0.1, 0.1, 0.1, 0.1, 0.0769230769230769, 0.0769230769230769, 0.0769230769230769, 0.0769230769230769
};

alignas(64) const double ax_inv_norm[16] = {
    1.0, 1.0, 0.7071067811865475, 0.7071067811865475, 0.4472135954999579, 0.4472135954999579, 0.4472135954999579, 0.4472135954999579,
    0.3162277660168379, 0.3162277660168379, 0.3162277660168379, 0.3162277660168379, 0.2773500981126146, 0.2773500981126146, 0.2773500981126146, 0.2773500981126146
};

// 将 16 个轴分成 4 组，每组 4 个 double，适配 __m256d
alignas(32) const double px_grp0[4] = {ax_px[0], ax_px[1], ax_px[2], ax_px[3]};
alignas(32) const double px_grp1[4] = {ax_px[4], ax_px[5], ax_px[6], ax_px[7]};
alignas(32) const double px_grp2[4] = {ax_px[8], ax_px[9], ax_px[10], ax_px[11]};
alignas(32) const double px_grp3[4] = {ax_px[12], ax_px[13], ax_px[14], ax_px[15]};

alignas(32) const double py_grp0[4] = {ax_py[0], ax_py[1], ax_py[2], ax_py[3]};
alignas(32) const double py_grp1[4] = {ax_py[4], ax_py[5], ax_py[6], ax_py[7]};
alignas(32) const double py_grp2[4] = {ax_py[8], ax_py[9], ax_py[10], ax_py[11]};
alignas(32) const double py_grp3[4] = {ax_py[12], ax_py[13], ax_py[14], ax_py[15]};

alignas(32) const double inv_norm_grp0[4] = {ax_inv_norm[0], ax_inv_norm[1], ax_inv_norm[2], ax_inv_norm[3]};
alignas(32) const double inv_norm_grp1[4] = {ax_inv_norm[4], ax_inv_norm[5], ax_inv_norm[6], ax_inv_norm[7]};
alignas(32) const double inv_norm_grp2[4] = {ax_inv_norm[8], ax_inv_norm[9], ax_inv_norm[10], ax_inv_norm[11]};
alignas(32) const double inv_norm_grp3[4] = {ax_inv_norm[12], ax_inv_norm[13], ax_inv_norm[14], ax_inv_norm[15]};

// 最终坐标系转换系数（标量部分仍需）
alignas(64) double nfp_min[16];
alignas(64) double nfp_max[16];
alignas(64) double cx[16], cy[16], px[16], py[16];

int main() {
    int nA = (int)readDouble(), nB = (int)readDouble();
    if (nA == 0) return 0;

    // -------- 极小/极大向量 --------
    __m256d minA0 = _mm256_set1_pd(1e18), maxA0 = _mm256_set1_pd(-1e18);
    __m256d minA1 = minA0, maxA1 = maxA0;
    __m256d minA2 = minA0, maxA2 = maxA0;
    __m256d minA3 = minA0, maxA3 = maxA0;

    __m256d minB0 = minA0, maxB0 = maxA0;
    __m256d minB1 = minA0, maxB1 = maxA0;
    __m256d minB2 = minA0, maxB2 = maxA0;
    __m256d minB3 = minA0, maxB3 = maxA0;

    // 预加载常量向量
    __m256d vpx0 = _mm256_load_pd(px_grp0);
    __m256d vpx1 = _mm256_load_pd(px_grp1);
    __m256d vpx2 = _mm256_load_pd(px_grp2);
    __m256d vpx3 = _mm256_load_pd(px_grp3);

    __m256d vpy0 = _mm256_load_pd(py_grp0);
    __m256d vpy1 = _mm256_load_pd(py_grp1);
    __m256d vpy2 = _mm256_load_pd(py_grp2);
    __m256d vpy3 = _mm256_load_pd(py_grp3);

    // ================= 读取 A 集 =================
    for (int i = 0; i < nA; ++i) {
        double x = readDouble(), y = readDouble();
        __m256d vx = _mm256_set1_pd(x);
        __m256d vy = _mm256_set1_pd(y);

        __m256d p0 = _mm256_fmadd_pd(vx, vpx0, _mm256_mul_pd(vy, vpy0));
        __m256d p1 = _mm256_fmadd_pd(vx, vpx1, _mm256_mul_pd(vy, vpy1));
        __m256d p2 = _mm256_fmadd_pd(vx, vpx2, _mm256_mul_pd(vy, vpy2));
        __m256d p3 = _mm256_fmadd_pd(vx, vpx3, _mm256_mul_pd(vy, vpy3));

        minA0 = _mm256_min_pd(minA0, p0); maxA0 = _mm256_max_pd(maxA0, p0);
        minA1 = _mm256_min_pd(minA1, p1); maxA1 = _mm256_max_pd(maxA1, p1);
        minA2 = _mm256_min_pd(minA2, p2); maxA2 = _mm256_max_pd(maxA2, p2);
        minA3 = _mm256_min_pd(minA3, p3); maxA3 = _mm256_max_pd(maxA3, p3);
    }

    // ================= 读取 B 集 =================
    for (int i = 0; i < nB; ++i) {
        double x = readDouble(), y = readDouble();
        __m256d vx = _mm256_set1_pd(x);
        __m256d vy = _mm256_set1_pd(y);

        __m256d p0 = _mm256_fmadd_pd(vx, vpx0, _mm256_mul_pd(vy, vpy0));
        __m256d p1 = _mm256_fmadd_pd(vx, vpx1, _mm256_mul_pd(vy, vpy1));
        __m256d p2 = _mm256_fmadd_pd(vx, vpx2, _mm256_mul_pd(vy, vpy2));
        __m256d p3 = _mm256_fmadd_pd(vx, vpx3, _mm256_mul_pd(vy, vpy3));

        minB0 = _mm256_min_pd(minB0, p0); maxB0 = _mm256_max_pd(maxB0, p0);
        minB1 = _mm256_min_pd(minB1, p1); maxB1 = _mm256_max_pd(maxB1, p1);
        minB2 = _mm256_min_pd(minB2, p2); maxB2 = _mm256_max_pd(maxB2, p2);
        minB3 = _mm256_min_pd(minB3, p3); maxB3 = _mm256_max_pd(maxB3, p3);
    }
    skipOK();

    // 将向量 min/max 存回标量数组（用于后续 nfp_min/nfp_max 标量回退）
    _mm256_store_pd(nfp_min + 0, minA0); _mm256_store_pd(nfp_min + 4, minA1);
    _mm256_store_pd(nfp_min + 8, minA2); _mm256_store_pd(nfp_min + 12, minA3);

    _mm256_store_pd(nfp_max + 0, maxA0); _mm256_store_pd(nfp_max + 4, maxA1);
    _mm256_store_pd(nfp_max + 8, maxA2); _mm256_store_pd(nfp_max + 12, maxA3);

    // B 的 min/max 暂存到临时数组
    alignas(32) double minB_arr[16], maxB_arr[16];
    _mm256_store_pd(minB_arr + 0, minB0); _mm256_store_pd(minB_arr + 4, minB1);
    _mm256_store_pd(minB_arr + 8, minB2); _mm256_store_pd(minB_arr + 12, minB3);

    _mm256_store_pd(maxB_arr + 0, maxB0); _mm256_store_pd(maxB_arr + 4, maxB1);
    _mm256_store_pd(maxB_arr + 8, maxB2); _mm256_store_pd(maxB_arr + 12, maxB3);

    // 计算 NFP 边界及系数
    const double PAD = 4e-7;
    for (int a = 0; a < 16; ++a) {
        nfp_min[a] = nfp_min[a] - maxB_arr[a];
        nfp_max[a] = nfp_max[a] - minB_arr[a];
        cx[a] = ax_sq_inv[a] * ax_px[a];
        cy[a] = ax_sq_inv[a] * ax_py[a];
        px[a] = PAD * ax_inv_norm[a] * ax_px[a];
        py[a] = PAD * ax_inv_norm[a] * ax_py[a];
    }

    // 将 nfp_min / nfp_max 也打包成向量，供查询快速排除
    __m256d vnfp_min0 = _mm256_load_pd(nfp_min + 0);
    __m256d vnfp_min1 = _mm256_load_pd(nfp_min + 4);
    __m256d vnfp_min2 = _mm256_load_pd(nfp_min + 8);
    __m256d vnfp_min3 = _mm256_load_pd(nfp_min + 12);

    __m256d vnfp_max0 = _mm256_load_pd(nfp_max + 0);
    __m256d vnfp_max1 = _mm256_load_pd(nfp_max + 4);
    __m256d vnfp_max2 = _mm256_load_pd(nfp_max + 8);
    __m256d vnfp_max3 = _mm256_load_pd(nfp_max + 12);

    fputs("OK\n", stdout);
    fflush(stdout);

    int m = (int)readDouble();
    for (int i = 0; i < m; ++i) {
        queriesX[i] = readDouble();
        queriesY[i] = readDouble();
    }
    skipOK();

    char m_buf[16];
    int m_len = sprintf(m_buf, "%d\n", m);
    for (int i = 0; i < m_len; ++i) *outPtr++ = m_buf[i];

    // ========================================================
    // 3. 查询主循环：SIMD 判定 + 标量精确距离
    // ========================================================
    for (int i = 0; i < m; ++i) {
        double qx = queriesX[i];
        double qy = queriesY[i];

        // 首先使用轴 0/1（即 x,y）快速 AABB 排除
        if (qx < nfp_min[0] || qx > nfp_max[0] || qy < nfp_min[1] || qy > nfp_max[1]) {
            pushZero();
            continue;
        }

        __m256d vx = _mm256_set1_pd(qx);
        __m256d vy = _mm256_set1_pd(qy);

        // 计算全部 16 个轴的投影值
        __m256d qu0 = _mm256_fmadd_pd(vx, vpx0, _mm256_mul_pd(vy, vpy0));
        __m256d qu1 = _mm256_fmadd_pd(vx, vpx1, _mm256_mul_pd(vy, vpy1));
        __m256d qu2 = _mm256_fmadd_pd(vx, vpx2, _mm256_mul_pd(vy, vpy2));
        __m256d qu3 = _mm256_fmadd_pd(vx, vpx3, _mm256_mul_pd(vy, vpy3));

        // 检查是否有任何轴超出 nfp 范围
        __m256d cmp_min0 = _mm256_cmp_pd(qu0, vnfp_min0, _CMP_LT_OQ);
        __m256d cmp_max0 = _mm256_cmp_pd(qu0, vnfp_max0, _CMP_GT_OQ);
        __m256d any0 = _mm256_or_pd(cmp_min0, cmp_max0);

        __m256d cmp_min1 = _mm256_cmp_pd(qu1, vnfp_min1, _CMP_LT_OQ);
        __m256d cmp_max1 = _mm256_cmp_pd(qu1, vnfp_max1, _CMP_GT_OQ);
        __m256d any1 = _mm256_or_pd(cmp_min1, cmp_max1);

        __m256d cmp_min2 = _mm256_cmp_pd(qu2, vnfp_min2, _CMP_LT_OQ);
        __m256d cmp_max2 = _mm256_cmp_pd(qu2, vnfp_max2, _CMP_GT_OQ);
        __m256d any2 = _mm256_or_pd(cmp_min2, cmp_max2);

        __m256d cmp_min3 = _mm256_cmp_pd(qu3, vnfp_min3, _CMP_LT_OQ);
        __m256d cmp_max3 = _mm256_cmp_pd(qu3, vnfp_max3, _CMP_GT_OQ);
        __m256d any3 = _mm256_or_pd(cmp_min3, cmp_max3);

        // 合并所有组的掩码
        __m256d any01 = _mm256_or_pd(any0, any1);
        __m256d any23 = _mm256_or_pd(any2, any3);
        __m256d any_all = _mm256_or_pd(any01, any23);

        if (!_mm256_testz_pd(any_all, any_all)) { // 有任意一位为 outside
            pushZero();
            continue;
        }

        // -------- 点在内部：计算最小距离（标量回退，16 次无伤大雅）--------
        double qu_arr[16];
        _mm256_store_pd(qu_arr + 0, qu0);
        _mm256_store_pd(qu_arr + 4, qu1);
        _mm256_store_pd(qu_arr + 8, qu2);
        _mm256_store_pd(qu_arr + 12, qu3);

        double min_d = 1e18;
        int best_a = 0;
        double best_d = 0;
        int best_sign = 0;

        #pragma GCC unroll 16
        for (int a = 0; a < 16; ++a) {
            double qu = qu_arr[a];
            double d_min = qu - nfp_min[a];
            double d_max = nfp_max[a] - qu;

            if (d_min < d_max) {
                double dist = d_min * ax_inv_norm[a];
                if (dist < min_d) {
                    min_d = dist;
                    best_a = a;
                    best_sign = -1;
                    best_d = d_min;
                }
            } else {
                double dist = d_max * ax_inv_norm[a];
                if (dist < min_d) {
                    min_d = dist;
                    best_a = a;
                    best_sign = 1;
                    best_d = d_max;
                }
            }
        }

        double outX = best_sign * (best_d * cx[best_a] + px[best_a]);
        double outY = best_sign * (best_d * cy[best_a] + py[best_a]);

        writeDouble5(outX); *outPtr++ = ' ';
        writeDouble5(outY); *outPtr++ = '\n';
    }

    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);

    return 0;
}