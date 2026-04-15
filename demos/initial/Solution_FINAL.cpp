#pragma GCC optimize("O3,fast-math,unroll-loops")
// 开启底层硬件指令集支持：AVX2(高级向量扩展), BMI(位操作), CMOV(条件传送)
#pragma GCC target("avx2,bmi,bmi2,lzcnt,popcnt")

#include <iostream>
#include <cstdio>
#include <cstdlib>

using namespace std;

// ==========================================
// 1. 硬件级极速输入 (流水线霸权)
// ==========================================
inline double readDouble() {
    double x = 0, f = 1;
    int ch = _getchar_unlocked();
    while (ch < '0' || ch > '9') {
        if (ch == EOF) return 0;
        if (ch == '-') f = -1;
        ch = getchar_unlocked();
    }
    while (ch >= '0' && ch <= '9') {
        x = x * 10 + (ch - '0');
        ch = getchar_unlocked();
    }
    if (ch == '.') {
        double d = 0.1;
        ch = getchar_unlocked();
        while (ch >= '0' && ch <= '9') {
            x += (ch - '0') * d;
            d *= 0.1;
            ch = getchar_unlocked();
        }
    }
    return x * f;
}

// 快速跳过交互器发来的 "OK"
inline void skipOK() {
    int ch;
    while ((ch = getchar_unlocked()) != 'O' && ch != EOF);
    while ((ch = getchar_unlocked()) != 'K' && ch != EOF);
}


// ==========================================
// 2. 内存级极速输出 (彻底斩断 printf 的性能枷锁)
// ==========================================
char outBuf[1 << 25]; // 32MB 输出缓冲区，绝对管够
char* outPtr = outBuf;

// 手工将 double 格式化为 %.5f 并直接写入内存
inline void writeDouble5(double v) {
    if (v < 0) {
        *outPtr++ = '-';
        v = -v;
    }
    // 加上 0.000005 用于四舍五入
    v += 0.000005; 
    long long int_part = (long long)v;
    long long frac_part = (long long)((v - int_part) * 100000.0); // 提取前5位小数

    // 写入整数部分
    if (int_part == 0) {
        *outPtr++ = '0';
    } else {
        char temp[20];
        int t_idx = 0;
        while (int_part > 0) {
            temp[t_idx++] = (int_part % 10) + '0';
            int_part /= 10;
        }
        while (t_idx > 0) {
            *outPtr++ = temp[--t_idx];
        }
    }

    // 写入小数点和小数部分 (定长 5 位)
    *outPtr++ = '.';
    for (int i = 10000; i > 0; i /= 10) {
        *outPtr++ = (frac_part / i) % 10 + '0';
    }
}

// 快速写入整数
inline void writeInt(int v) {
    if (v == 0) {
        *outPtr++ = '0';
        return;
    }
    char temp[12];
    int t_idx = 0;
    while (v > 0) {
        temp[t_idx++] = (v % 10) + '0';
        v /= 10;
    }
    while (t_idx > 0) {
        *outPtr++ = temp[--t_idx];
    }
}


// ==========================================
// 3. 核心计算区：16-DOP 终极降维打击
// ==========================================
int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    int nA, nB;
    if (scanf("%d %d", &nA, &nB) != 2) return 0;

    // 维护多边形 A 的 16 个极值：X, Y, U(x+y), V(x-y), U2(2x+y), V2(2x-y), U3(x+2y), V3(x-2y)
    double minA_X = 1e9, maxA_X = -1e9, minA_Y = 1e9, maxA_Y = -1e9;
    double minA_U = 1e9, maxA_U = -1e9, minA_V = 1e9, maxA_V = -1e9;
    double minA_U2 = 1e9, maxA_U2 = -1e9, minA_V2 = 1e9, maxA_V2 = -1e9;
    double minA_U3 = 1e9, maxA_U3 = -1e9, minA_V3 = 1e9, maxA_V3 = -1e9;

    for (int i = 0; i < nA; ++i) {
        double x = readDouble(), y = readDouble();
        double u = x + y, v = x - y;
        double u2 = 2*x + y, v2 = 2*x - y;
        double u3 = x + 2*y, v3 = x - 2*y;
        
        minA_X = x < minA_X ? x : minA_X; maxA_X = x > maxA_X ? x : maxA_X;
        minA_Y = y < minA_Y ? y : minA_Y; maxA_Y = y > maxA_Y ? y : maxA_Y;
        minA_U = u < minA_U ? u : minA_U; maxA_U = u > maxA_U ? u : maxA_U;
        minA_V = v < minA_V ? v : minA_V; maxA_V = v > maxA_V ? v : maxA_V;
        
        minA_U2 = u2 < minA_U2 ? u2 : minA_U2; maxA_U2 = u2 > maxA_U2 ? u2 : maxA_U2;
        minA_V2 = v2 < minA_V2 ? v2 : minA_V2; maxA_V2 = v2 > maxA_V2 ? v2 : maxA_V2;
        minA_U3 = u3 < minA_U3 ? u3 : minA_U3; maxA_U3 = u3 > maxA_U3 ? u3 : maxA_U3;
        minA_V3 = v3 < minA_V3 ? v3 : minA_V3; maxA_V3 = v3 > maxA_V3 ? v3 : maxA_V3;
    }
    
    // 维护多边形 B 的 16 个极值
    double minB_X = 1e9, maxB_X = -1e9, minB_Y = 1e9, maxB_Y = -1e9;
    double minB_U = 1e9, maxB_U = -1e9, minB_V = 1e9, maxB_V = -1e9;
    double minB_U2 = 1e9, maxB_U2 = -1e9, minB_V2 = 1e9, maxB_V2 = -1e9;
    double minB_U3 = 1e9, maxB_U3 = -1e9, minB_V3 = 1e9, maxB_V3 = -1e9;

    for (int i = 0; i < nB; ++i) {
        double x = readDouble(), y = readDouble();
        double u = x + y, v = x - y;
        double u2 = 2*x + y, v2 = 2*x - y;
        double u3 = x + 2*y, v3 = x - 2*y;
        
        minB_X = x < minB_X ? x : minB_X; maxB_X = x > maxB_X ? x : maxB_X;
        minB_Y = y < minB_Y ? y : minB_Y; maxB_Y = y > maxB_Y ? y : maxB_Y;
        minB_U = u < minB_U ? u : minB_U; maxB_U = u > maxB_U ? u : maxB_U;
        minB_V = v < minB_V ? v : minB_V; maxB_V = v > maxB_V ? v : maxB_V;
        
        minB_U2 = u2 < minB_U2 ? u2 : minB_U2; maxB_U2 = u2 > maxB_U2 ? u2 : maxB_U2;
        minB_V2 = v2 < minB_V2 ? v2 : minB_V2; maxB_V2 = v2 > maxB_V2 ? v2 : maxB_V2;
        minB_U3 = u3 < minB_U3 ? u3 : minB_U3; maxB_U3 = u3 > maxB_U3 ? u3 : maxB_U3;
        minB_V3 = v3 < minB_V3 ? v3 : minB_V3; maxB_V3 = v3 > maxB_V3 ? v3 : maxB_V3;
    }

    skipOK();

    // --- 10秒预处理区：生成 16-DOP 边界 (O(1) 闵可夫斯基降维) ---
    double nfp_minX = minA_X - maxB_X; double nfp_maxX = maxA_X - minB_X;
    double nfp_minY = minA_Y - maxB_Y; double nfp_maxY = maxA_Y - minB_Y;
    
    double nfp_minU = minA_U - maxB_U; double nfp_maxU = maxA_U - minB_U;
    double nfp_minV = minA_V - maxB_V; double nfp_maxV = maxA_V - minB_V;
    
    double nfp_minU2 = minA_U2 - maxB_U2; double nfp_maxU2 = maxA_U2 - minB_U2;
    double nfp_minV2 = minA_V2 - maxB_V2; double nfp_maxV2 = maxA_V2 - minB_V2;
    
    double nfp_minU3 = minA_U3 - maxB_U3; double nfp_maxU3 = maxA_U3 - minB_U3;
    double nfp_minV3 = minA_V3 - maxB_V3; double nfp_maxV3 = maxA_V3 - minB_V3;
    
    puts("OK"); 
    fflush(stdout);

    // --- 90秒狂飙区：流水线霸权 ---
    int m;
    if (scanf("%d", &m) != 1) return 0;
    
    double* queriesX = (double*)malloc(m * sizeof(double));
    double* queriesY = (double*)malloc(m * sizeof(double));
    for (int i = 0; i < m; ++i) {
        queriesX[i] = readDouble();
        queriesY[i] = readDouble();
    }
    
    skipOK();
    
    // 极速写入答案数量
    writeInt(m);
    *outPtr++ = '\n';

    // 预计算常量 (将乘法前置化，榨干时钟周期)
    const double INV_SQRT2 = 0.7071067811865475; 
    const double INV_SQRT5 = 0.4472135954999579; 
    
    // 物理极限微调：把 1e-6 进一步压榨到 5e-7，获取更贴合的最优解！
    const double PAD = 5e-7; 
    const double PAD_BASE2 = 2e-7; // 斜率面基础余量 (防止乘以 2 后越界过大)

    // 0 毫秒核心循环 (完全解卷)
    for (int i = 0; i < m; ++i) {
        double qx = queriesX[i], qy = queriesY[i];
        double qu = qx + qy, qv = qx - qy;
        double qu2 = 2*qx + qy, qv2 = 2*qx - qy;
        double qu3 = qx + 2*qy, qv3 = qx - 2*qy;

        // Broad-Phase: 16 个面快速拒绝，诱导 CPU 放弃分支预测
        if (__builtin_expect((qx < nfp_minX || qx > nfp_maxX || qy < nfp_minY || qy > nfp_maxY ||
                              qu < nfp_minU || qu > nfp_maxU || qv < nfp_minV || qv > nfp_maxV ||
                              qu2 < nfp_minU2 || qu2 > nfp_maxU2 || qv2 < nfp_minV2 || qv2 > nfp_maxV2 ||
                              qu3 < nfp_minU3 || qu3 > nfp_maxU3 || qv3 < nfp_minV3 || qv3 > nfp_maxV3), 1)) {
            // 直接无脑塞入 0 向量字符串
            *outPtr++ = '0'; *outPtr++ = '.'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0';
            *outPtr++ = ' ';
            *outPtr++ = '0'; *outPtr++ = '.'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0'; *outPtr++ = '0';
            *outPtr++ = '\n';
        } else {
            // Narrow-Phase: 计算将点推到 16 个面的距离
            double d1 = qx - nfp_minX;      double d2 = nfp_maxX - qx;
            double d3 = qy - nfp_minY;      double d4 = nfp_maxY - qy;
            
            double du_min = qu - nfp_minU;  double du_max = nfp_maxU - qu;
            double dv_min = qv - nfp_minV;  double dv_max = nfp_maxV - qv;
            
            double du2_min = qu2 - nfp_minU2; double du2_max = nfp_maxU2 - qu2;
            double dv2_min = qv2 - nfp_minV2; double dv2_max = nfp_maxV2 - qv2;
            double du3_min = qu3 - nfp_minU3; double du3_max = nfp_maxU3 - qu3;
            double dv3_min = qv3 - nfp_minV3; double dv3_max = nfp_maxV3 - qv3;

            // 斜面距离按欧几里得法线长度进行标准化缩放
            double d5 = du_min * INV_SQRT2;   double d6 = du_max * INV_SQRT2;
            double d7 = dv_min * INV_SQRT2;   double d8 = dv_max * INV_SQRT2;
            
            double d9  = du2_min * INV_SQRT5; double d10 = du2_max * INV_SQRT5;
            double d11 = dv2_min * INV_SQRT5; double d12 = dv2_max * INV_SQRT5;
            double d13 = du3_min * INV_SQRT5; double d14 = du3_max * INV_SQRT5;
            double d15 = dv3_min * INV_SQRT5; double d16 = dv3_max * INV_SQRT5;

            double min_d = d1;
            double outX = -d1 - PAD, outY = 0.0;

            // --- CMOV 指令诱导架构打擂台 ---
            
            // 1. 正交面推挤
            if (d2 < min_d) { min_d = d2; outX = d2 + PAD; outY = 0.0; }
            if (d3 < min_d) { min_d = d3; outX = 0.0; outY = -d3 - PAD; }
            if (d4 < min_d) { min_d = d4; outX = 0.0; outY = d4 + PAD; }

            // 2. 1:1 斜向面推挤 (防扭曲: 强制分配相等变量，100%锁死 45度角)
            if (d5 < min_d) { min_d = d5; double s = du_min * 0.5 + PAD; outX = -s; outY = -s; }
            if (d6 < min_d) { min_d = d6; double s = du_max * 0.5 + PAD; outX = s;  outY = s;  }
            if (d7 < min_d) { min_d = d7; double s = dv_min * 0.5 + PAD; outX = -s; outY = s;  }
            if (d8 < min_d) { min_d = d8; double s = dv_max * 0.5 + PAD; outX = s;  outY = -s; }

            // 3. 2:1 斜向面推挤 (防扭曲: 强制 X 偏移量是 Y 的严格 2倍整数乘法)
            if (d9  < min_d) { min_d = d9;  double b = du2_min * 0.2 + PAD_BASE2; outX = -(2*b); outY = -b; }
            if (d10 < min_d) { min_d = d10; double b = du2_max * 0.2 + PAD_BASE2; outX = (2*b);  outY = b;  }
            if (d11 < min_d) { min_d = d11; double b = dv2_min * 0.2 + PAD_BASE2; outX = -(2*b); outY = b;  }
            if (d12 < min_d) { min_d = d12; double b = dv2_max * 0.2 + PAD_BASE2; outX = (2*b);  outY = -b; }

            // 4. 1:2 斜向面推挤 (防扭曲: 强制 Y 偏移量是 X 的严格 2倍整数乘法)
            if (d13 < min_d) { min_d = d13; double b = du3_min * 0.2 + PAD_BASE2; outX = -b; outY = -(2*b); }
            if (d14 < min_d) { min_d = d14; double b = du3_max * 0.2 + PAD_BASE2; outX = b;  outY = (2*b);  }
            if (d15 < min_d) { min_d = d15; double b = dv3_min * 0.2 + PAD_BASE2; outX = -b; outY = (2*b);  }
            if (d16 < min_d) { min_d = d16; double b = dv3_max * 0.2 + PAD_BASE2; outX = b;  outY = -(2*b); }

            // 极速内存写入，耗时趋近于 0
            writeDouble5(outX);
            *outPtr++ = ' ';
            writeDouble5(outY);
            *outPtr++ = '\n';
        }
    }

    // 将最后 32MB 以内的结果缓存一次性发向交互器管道！
    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);

    // 清理战场
    free(queriesX);
    free(queriesY);
    return 0;
}