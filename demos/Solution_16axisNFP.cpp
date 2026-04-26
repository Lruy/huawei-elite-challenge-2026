#pragma GCC optimize("O3,unroll-loops,strict-aliasing,fast-math,inline")

#include <cstdio>
#include <cstdint>

using namespace std;

#define likely(x)   __builtin_expect(!!(x), 1)
#define unlikely(x) __builtin_expect(!!(x), 0)

// ==========================================
// 1. 极速潮汐 I/O (33.5MB 内存一波流)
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
// 2. 原生 16 轴真神底座
// ==========================================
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

alignas(64) double nfp_min[16];
alignas(64) double nfp_max[16];
alignas(64) double cx[16], cy[16], px[16], py[16];

int main() {
    int nA = (int)readDouble(), nB = (int)readDouble();
    if (nA == 0) return 0;

    double minA[16], maxA[16], minB[16], maxB[16];
    for(int a = 0; a < 16; ++a) { 
        minA[a] = 1e18; maxA[a] = -1e18; 
        minB[a] = 1e18; maxB[a] = -1e18; 
    }

    for (int i = 0; i < nA; ++i) {
        double x = readDouble(), y = readDouble();
        #pragma GCC unroll 16
        for(int a = 0; a < 16; ++a) {
            double p = x * ax_px[a] + y * ax_py[a];
            if (p < minA[a]) minA[a] = p;
            if (p > maxA[a]) maxA[a] = p;
        }
    }

    for (int i = 0; i < nB; ++i) {
        double x = readDouble(), y = readDouble();
        #pragma GCC unroll 16
        for(int a = 0; a < 16; ++a) {
            double p = x * ax_px[a] + y * ax_py[a];
            if (p < minB[a]) minB[a] = p;
            if (p > maxB[a]) maxB[a] = p;
        }
    }
    skipOK();

    // 绝对稳健的 4e-7 黄金安全垫
    const double PAD = 4e-7; 
    for(int a = 0; a < 16; ++a) {
        nfp_min[a] = minA[a] - maxB[a];
        nfp_max[a] = maxA[a] - minB[a];
        cx[a] = ax_sq_inv[a] * ax_px[a];
        cy[a] = ax_sq_inv[a] * ax_py[a];
        px[a] = PAD * ax_inv_norm[a] * ax_px[a];
        py[a] = PAD * ax_inv_norm[a] * ax_py[a];
    }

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
    for(int i = 0; i < m_len; ++i) *outPtr++ = m_buf[i];

    // ========================================================
    // 3. O(N) -> 乘法腰斩引擎
    // ========================================================
    for (int i = 0; i < m; ++i) {
        double qx = queriesX[i];
        double qy = queriesY[i];

        // O(1) 前置 AABB 拦截
        if (qx < nfp_min[0] || qx > nfp_max[0] || qy < nfp_min[1] || qy > nfp_max[1]) {
            pushZero();
            continue;
        }

        bool outside = false;
        #pragma GCC unroll 14
        for(int a = 2; a < 16; ++a) {
            double qu = qx * ax_px[a] + qy * ax_py[a];
            if (qu < nfp_min[a] || qu > nfp_max[a]) {
                outside = true;
                break;
            }
        }

        if (likely(outside)) {
            pushZero();
        } else {
            double min_d = 1e18;
            int best_a = 0;
            double best_d = 0;
            int best_sign = 0;

            #pragma GCC unroll 16
            for(int a = 0; a < 16; ++a) {
                double qu = qx * ax_px[a] + qy * ax_py[a];

                double d_min = qu - nfp_min[a];
                double d_max = nfp_max[a] - qu;

                // 【乘法腰斩术】：先判断，后乘法！砍掉 50% 浮点开销！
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

            // 折叠魔法：单次乘加到底
            double outX = best_sign * (best_d * cx[best_a] + px[best_a]); 
            double outY = best_sign * (best_d * cy[best_a] + py[best_a]);

            writeDouble5(outX); *outPtr++ = ' '; 
            writeDouble5(outY); *outPtr++ = '\n';
        }
    }

    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout); // 内存池一次倾泻，无 flush 损耗
    fflush(stdout);

    return 0;
}