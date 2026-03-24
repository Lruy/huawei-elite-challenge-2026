#!/usr/bin/env python3
import sys
import math

# ---------- 几何函数 ----------
def point_on_segment(p, a, b, eps=1e-9):
    """判断点p是否在线段ab上（含端点）"""
    cross = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
    if abs(cross) > eps:
        return False
    min_x = min(a[0], b[0]) - eps
    max_x = max(a[0], b[0]) + eps
    min_y = min(a[1], b[1]) - eps
    max_y = max(a[1], b[1]) + eps
    return min_x <= p[0] <= max_x and min_y <= p[1] <= max_y


def point_in_polygon(p, poly):
    """射线法判断点是否在多边形内部（边界上的点不算内部）"""
    n = len(poly)
    if n < 3:
        return False
    # 边界检查
    for i in range(n):
        a = poly[i]
        b = poly[(i + 1) % n]
        if point_on_segment(p, a, b):
            return False
    count = 0
    for i in range(n):
        p1 = poly[i]
        p2 = poly[(i + 1) % n]
        if p1[1] > p2[1]:
            p1, p2 = p2, p1
        if p1[1] <= p[1] < p2[1]:
            x = p1[0] + (p[1] - p1[1]) / (p2[1] - p1[1]) * (p2[0] - p1[0])
            if x > p[0]:
                count += 1
    return count % 2 == 1


def segments_intersect(p1, p2, p3, p4):
    """检查两条线段是否严格相交（端点接触不算相交）"""
    def ccw(A, B, C):
        return (C[1] - A[1]) * (B[0] - A[0]) > (B[1] - A[1]) * (C[0] - A[0])
    return ccw(p1, p3, p4) != ccw(p2, p3, p4) and ccw(p1, p2, p3) != ccw(p1, p2, p4)


def polygons_overlap(poly1, poly2, test_point, mtv):
    """检查两个多边形是否重叠（边界接触不算重叠）"""
    moved_poly2 = [(p[0] + test_point[0] + mtv[0], p[1] + test_point[1] + mtv[1]) for p in poly2]
    # 顶点包含性检查
    for p in poly1:
        if point_in_polygon(p, moved_poly2):
            return True
    for p in moved_poly2:
        if point_in_polygon(p, poly1):
            return True
    # 边相交检查
    for i in range(len(poly1)):
        a1, a2 = poly1[i], poly1[(i + 1) % len(poly1)]
        for j in range(len(moved_poly2)):
            b1, b2 = moved_poly2[j], moved_poly2[(j + 1) % len(moved_poly2)]
            if segments_intersect(a1, a2, b1, b2):
                return True
    return False


def read_input(filename):
    """读取输入文件，返回多边形和测试点"""
    with open(filename, 'r') as f:
        lines = f.readlines()
    idx = 0
    parts = lines[idx].strip().split()
    n1, n2 = int(parts[0]), int(parts[1])
    idx += 1
    poly1 = []
    while len(poly1) < n1:
        parts = lines[idx].strip().split()
        for i in range(0, len(parts), 2):
            if len(poly1) < n1:
                x, y = float(parts[i]), float(parts[i+1])
                poly1.append((x, y))
        idx += 1
    poly2 = []
    while len(poly2) < n2:
        parts = lines[idx].strip().split()
        for i in range(0, len(parts), 2):
            if len(poly2) < n2:
                x, y = float(parts[i]), float(parts[i+1])
                poly2.append((x, y))
        idx += 1
    m = int(lines[idx].strip())
    idx += 1
    test_points = []
    while len(test_points) < m:
        parts = lines[idx].strip().split()
        for i in range(0, len(parts), 2):
            if len(test_points) < m:
                x, y = float(parts[i]), float(parts[i+1])
                test_points.append((x, y))
        idx += 1
    return poly1, poly2, test_points


def read_output(filename):
    """读取输出文件，返回测试点数量和结果向量列表"""
    with open(filename, 'r') as f:
        lines = f.readlines()
    n = int(lines[0].strip())
    vectors = []
    for i in range(1, n+1):
        parts = lines[i].strip().split()
        x, y = float(parts[0]), float(parts[1])
        vectors.append((x, y))
    return n, vectors


def check_separation_for_file(input_file, output_file, visualize=False):
    """
    对给定的输入文件和输出文件，统计使得多边形分离的测试点个数和比例。
    如果 visualize=True，则对每个测试点绘制图形（需安装 matplotlib）。
    返回 (分离个数, 总个数, 比例)
    """
    poly1, poly2, test_points = read_input(input_file)
    n, vectors = read_output(output_file)
    if n != len(test_points):
        print(f"Warning: output count {n} != test count {len(test_points)} in {output_file}")
    separated_count = 0
    total = len(test_points)

    # 如果需要可视化，则导入 matplotlib（仅在需要时导入）
    if visualize:
        import matplotlib.pyplot as plt
        import matplotlib.patches as patches
        from matplotlib.patches import Polygon as MplPolygon
        from matplotlib.patches import FancyArrowPatch

    for idx, (tp, vec) in enumerate(zip(test_points, vectors)):
        overlap = polygons_overlap(poly1, poly2, tp, vec)
        if not overlap:
            separated_count += 1
        # 可视化
        if visualize:
            # 计算移动后的多边形2
            moved_poly2 = [(p[0] + tp[0] + vec[0], p[1] + tp[1] + vec[1]) for p in poly2]

            fig, ax = plt.subplots(figsize=(8, 6))
            ax.set_aspect('equal')

            # 绘制多边形1（蓝色，填充半透明）
            poly1_patch = MplPolygon(poly1, closed=True, edgecolor='blue', facecolor='blue', alpha=0.3, linewidth=2)
            ax.add_patch(poly1_patch)

            # 绘制原始多边形2（绿色，虚线轮廓）
            poly2_patch = MplPolygon(poly2, closed=True, edgecolor='green', facecolor='none', linestyle='--', linewidth=2)
            ax.add_patch(poly2_patch)

            # 绘制移动后的多边形2（红色，填充半透明）
            moved_patch = MplPolygon(moved_poly2, closed=True, edgecolor='red', facecolor='red', alpha=0.2, linewidth=2)
            ax.add_patch(moved_patch)

            # 绘制测试点（红色圆点）
            ax.plot(tp[0], tp[1], 'ro', markersize=8, label='Test Point')

            # 绘制平移向量（从原始多边形2的某个参考点，比如第一个顶点，指向移动后的对应点）
            if poly2:
                start = poly2[0]
                end = moved_poly2[0]
                arrow = FancyArrowPatch(start, end, arrowstyle='->', color='purple', lw=1.5, mutation_scale=20)
                ax.add_patch(arrow)

            # 添加图例和标题
            ax.legend([poly1_patch, poly2_patch, moved_patch, ax.lines[0]],
                      ['Polygon 1', 'Polygon 2 (original)', 'Polygon 2 (moved)', 'Test Point'],
                      loc='upper right')
            ax.set_title(f'Test Point {idx+1}/{total}\nMTV = ({vec[0]:.3f}, {vec[1]:.3f})\n{"Overlapping" if overlap else "Separated"}',
                         color='red' if overlap else 'green')

            # 自动调整坐标轴范围
            all_x = [p[0] for p in poly1] + [p[0] for p in poly2] + [p[0] for p in moved_poly2] + [tp[0]]
            all_y = [p[1] for p in poly1] + [p[1] for p in poly2] + [p[1] for p in moved_poly2] + [tp[1]]
            margin = 0.1 * max(max(all_x)-min(all_x), max(all_y)-min(all_y), 1.0)
            ax.set_xlim(min(all_x)-margin, max(all_x)+margin)
            ax.set_ylim(min(all_y)-margin, max(all_y)+margin)
            ax.grid(True, linestyle='--', alpha=0.6)

            plt.show()  # 阻塞，直到用户关闭图形窗口
    return separated_count, total, separated_count / total if total > 0 else 0


# ---------- 主程序 ----------
if __name__ == "__main__":
    # 检查是否有命令行参数
    if len(sys.argv) == 3:
        input_file = sys.argv[1]
        output_file = sys.argv[2]
        try:
            separated, total, ratio = check_separation_for_file(input_file, output_file, visualize=True)
            print(f"{input_file} : separated = {separated}/{total} ({ratio:.2%})")
        except FileNotFoundError as e:
            print(f"文件不存在: {e.filename}")
        except Exception as e:
            print(f"处理时出错: {e}")
    else:
        # 无参数模式：处理所有 practice_1.in 到 practice_7.in
        for i in range(1, 8):
            input_file = f"./data/practice_{i}.in"
            output_file = f"./data/practice_{i}.out"
            try:
                separated, total, ratio = check_separation_for_file(input_file, output_file, visualize=False)
                print(f"{input_file} : separated = {separated}/{total} ({ratio:.2%})")
            except FileNotFoundError as e:
                print(f"文件不存在: {e.filename}，跳过")
            except Exception as e:
                print(f"处理 {input_file} 时出错: {e}")