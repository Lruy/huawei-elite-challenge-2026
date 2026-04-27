import sys
import matplotlib.pyplot as plt

def read_data(filename):
    """
    读取文件，返回多边形列表和向量列表。
    多边形列表：每个多边形为 (x,y) 点列表。
    向量列表：每个向量为 (x,y) 坐标对。
    """
    with open(filename, 'r') as f:
        lines = f.readlines()

    # 第一行：每个数字代表一个多边形的点数
    first_line = lines[0].strip().split()
    point_counts = [int(num) for num in first_line]

    # 后续所有坐标合并
    data_str = ' '.join(line.strip() for line in lines[1:])
    all_numbers = list(map(float, data_str.split()))

    polygons = []
    idx = 0
    for count in point_counts:
        points = []
        for _ in range(count):
            x = all_numbers[idx]
            y = all_numbers[idx+1]
            points.append((x, y))
            idx += 2
        polygons.append(points)

    # 读取向量个数
    if idx < len(all_numbers):
        vec_count = int(all_numbers[idx])
        idx += 1
    else:
        vec_count = 0

    vectors = []
    for _ in range(vec_count):
        if idx + 1 < len(all_numbers):
            x = all_numbers[idx]
            y = all_numbers[idx+1]
            vectors.append((x, y))
            idx += 2
        else:
            break   # 数据不足，提前结束

    return polygons, vectors

def plot_polygons(polygons, ax, title="Polygons"):
    """在子图上绘制多边形，返回ax对象"""
    colors = plt.cm.tab10.colors
    for i, poly in enumerate(polygons):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        xs.append(poly[0][0])   # 闭合
        ys.append(poly[0][1])

        color = colors[i % len(colors)]
        ax.plot(xs, ys, marker='o', color=color, linewidth=2, markersize=4,
                label=f'Polygon {i+1}')
        ax.fill(xs, ys, color=color, alpha=0.2)

    ax.set_title(title)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.legend()
    ax.axis('equal')
    ax.grid(True)
    return ax

def plot_vectors(vectors, ax, title="Vectors (points)"):
    """
    在子图上绘制向量终点（散点图），所有点使用统一颜色。
    向量起点均为原点 (0,0)，终点坐标为 (x,y)。
    """
    if not vectors:
        ax.set_title(title + " (no vectors)")
        ax.set_xlabel("X")
        ax.set_ylabel("Y")
        ax.grid(True)
        ax.axhline(0, color='black', linewidth=0.5)
        ax.axvline(0, color='black', linewidth=0.5)
        return ax

    xs = [v[0] for v in vectors]
    ys = [v[1] for v in vectors]

    # 绘制散点图，统一颜色（蓝色），点大小可根据需要调整
    ax.scatter(xs, ys, color='blue', s=1, alpha=0.6, label='Vector endpoints')

    # 可选：绘制从原点到各点的连线（如果点数太多可能影响性能，此处不画）
    # for v in vectors:
    #     ax.plot([0, v[0]], [0, v[1]], 'b-', linewidth=0.5, alpha=0.3)

    # 设置坐标范围，包含所有点并留出边距
    min_x = min(xs)
    max_x = max(xs)
    min_y = min(ys)
    max_y = max(ys)

    margin_x = (max_x - min_x) * 0.1 if max_x != min_x else 1.0
    margin_y = (max_y - min_y) * 0.1 if max_y != min_y else 1.0
    ax.set_xlim(min_x - margin_x, max_x + margin_x)
    ax.set_ylim(min_y - margin_y, max_y + margin_y)

    ax.set_title(title)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.legend()
    ax.grid(True)
    ax.axhline(0, color='black', linewidth=0.5)
    ax.axvline(0, color='black', linewidth=0.5)
    return ax

def process_file(filename, ax_poly, ax_vec):
    """
    处理单个文件，分别绘制多边形和向量。
    返回成功标志（True/False）
    """
    try:
        polygons, vectors = read_data(filename)
        print(f"文件 {filename}: 读取到 {len(polygons)} 个多边形, {len(vectors)} 个向量")
        for i, poly in enumerate(polygons):
            print(f"  多边形 {i+1}: {len(poly)} 个点")
        # 向量太多时只打印前几个作为示例
        if len(vectors) > 10:
            print(f"  向量前10个: {vectors[:10]}")
        else:
            for i, vec in enumerate(vectors):
                print(f"  向量 {i+1}: ({vec[0]}, {vec[1]})")

        # 绘制多边形
        plot_polygons(polygons, ax_poly, title=filename)
        # 绘制向量散点图
        plot_vectors(vectors, ax_vec, title=f"{filename} vectors")
        return True
    except Exception as e:
        print(f"处理文件 {filename} 时出错: {e}")
        return False

if __name__ == "__main__":
    # 确定要处理的文件列表
    if len(sys.argv) > 1:
        filenames = sys.argv[1:]
    else:
        filenames = [f"./data/semifinal/practice_{i}.in" for i in range(1, 4)]   # 默认1~7

    num_files = len(filenames)
    # 创建两个图形窗口：一个用于多边形，一个用于向量
    fig_poly, axs_poly = plt.subplots(nrows=1, ncols=3, figsize=(18, 6))
    fig_vec,  axs_vec  = plt.subplots(nrows=1, ncols=3, figsize=(18, 6))

    # 扁平化子图数组以便索引
    axs_poly = axs_poly.flatten()
    axs_vec  = axs_vec.flatten()

    success_count = 0
    for i, fname in enumerate(filenames):
        if i >= len(axs_poly):
            print(f"警告：文件数量超过子图数量（{len(axs_poly)}），跳过 {fname}")
            continue
        if process_file(fname, axs_poly[i], axs_vec[i]):
            success_count += 1
        else:
            # 如果处理失败，隐藏对应的子图
            axs_poly[i].axis('off')
            axs_vec[i].axis('off')

    # 隐藏多余的子图（如果有）
    for i in range(num_files, len(axs_poly)):
        axs_poly[i].axis('off')
        axs_vec[i].axis('off')

    plt.tight_layout()   # 调整多边形窗口布局
    fig_poly.tight_layout()  # 调整多边形窗口布局
    fig_vec.tight_layout()  # 调整向量窗口布局

    if success_count > 0:
        plt.show()   # 同时显示两个窗口
    else:
        print("没有成功处理任何文件。")