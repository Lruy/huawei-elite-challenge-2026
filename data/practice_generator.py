import random

# ==================== 参数设置（直接修改此处） ====================
OUTPUT_FILE = "./data/practice_8.in"        # 输出文件名
RANDOM_COUNT = 10000             # 随机向量个数，默认10000
RANDOM_LOW = -0.7                # 随机数下限
RANDOM_HIGH = 0.7                # 随机数上限

# 手动定义五角星顶点坐标 (10个点，xyxy...顺序)
# 所有坐标均在 [0,1] 范围内，中心约(0.5,0.5)，一个角朝上
STAR_VERTICES = [
    (0.00000,  0.00000),
    (0.20000,  0.00000),
    (0.35000,  0.30000),
    (0.50000,  0.00000),
    (0.70000,  0.00000),
    (0.55000, -0.20000),
    (0.60000, -0.45000),
    (0.35000, -0.30000),
    (0.10000, -0.45000),
    (0.15000, -0.20000)
]

CONCAVE_VERTICES = [
    (0.00000,  0.00000),
    (0.40000,  0.30000),
    (0.70000,  0.30000),
    (0.70000, -0.20000),
    (0.50000, -0.20000),
    (0.35000,  0.10000),
    (0.20000, -0.20000),
    (0.00000, -0.20000)
]

# 固定多边形 A (U形)
A = [(0,0), (1,0), (1,0.25), (0.75,0.25), (0.75,0.5), (0.25,0.5), (0.25,0.25), (0,0.25)]
# 移动多边形 B (小矩形)
B = [(0,0), (0.15,0), (0.15,0.15), (0,0.15)]
# ================================================================

def format_coord_list(vertices):
    """将顶点列表格式化为空格分隔的 x1 y1 x2 y2 ... 字符串，保留5位小数"""
    parts = []
    for x, y in vertices:
        parts.append(f"{x:.5f}")
        parts.append(f"{y:.5f}")
    return " ".join(parts)

def generate_random_vectors(n, low, high):
    """生成n个二维随机向量，每个分量在[low, high]内均匀分布"""
    vectors = []
    for _ in range(n):
        x = random.uniform(low, high)
        y = random.uniform(low, high)
        vectors.append((x, y))
    return vectors

def main():
    # 生成随机向量
    rand_vectors = generate_random_vectors(RANDOM_COUNT, RANDOM_LOW, RANDOM_HIGH)

    # 写入文件
    with open(OUTPUT_FILE, "w") as f:
        # 第一行：两个多边形的顶点个数
        f.write(f"{len(STAR_VERTICES)} {len(CONCAVE_VERTICES)}\n")
        # 第二行：五角星坐标序列
        f.write(format_coord_list(STAR_VERTICES) + "\n")
        # 第三行：凹多边形坐标序列
        f.write(format_coord_list(CONCAVE_VERTICES) + "\n")
        # 第四行：随机向量个数
        f.write(f"{RANDOM_COUNT}\n")
        # 后续每行：随机向量
        for x, y in rand_vectors:
            f.write(f"{x:.5f} {y:.5f}\n")

    print(f"文件已生成: {OUTPUT_FILE}")

if __name__ == "__main__":
    main()