#!/usr/bin/env python3
import sys
import math

# 尝试导入 shapely，若失败则报错
try:
    from shapely.geometry import Polygon
    SHAPELY_AVAILABLE = True
except ImportError:
    SHAPELY_AVAILABLE = False

# 尝试导入 tqdm（用于进度条），若失败则使用简单打印
try:
    from tqdm import tqdm
    TQDM_AVAILABLE = True
except ImportError:
    TQDM_AVAILABLE = False


# ---------- 几何函数 ----------
def polygon_area(poly):
    """鞋带公式计算多边形面积（顶点按顺序，可凹可凸）"""
    n = len(poly)
    if n < 3:
        return 0.0
    area = 0.0
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        area += x1 * y2 - x2 * y1
    return abs(area) / 2.0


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


def polygons_overlap_legacy(poly1, poly2, test_point, mtv):
    """旧版重叠检查（严格无重叠），保留作为备选"""
    moved_poly2 = [(p[0] + test_point[0] + mtv[0], p[1] + test_point[1] + mtv[1]) for p in poly2]
    for p in poly1:
        if point_in_polygon(p, moved_poly2):
            return True
    for p in moved_poly2:
        if point_in_polygon(p, poly1):
            return True
    for i in range(len(poly1)):
        a1, a2 = poly1[i], poly1[(i + 1) % len(poly1)]
        for j in range(len(moved_poly2)):
            b1, b2 = moved_poly2[j], moved_poly2[(j + 1) % len(moved_poly2)]
            if segments_intersect(a1, a2, b1, b2):
                return True
    return False


def check_separation_by_area(poly1, poly2, test_point, mtv, eps1=1e-8, eps2=1e-3):
    """
    基于重叠面积判断平移后多边形是否满足分离条件。
    返回: (满足条件布尔值, 交集面积, 较小多边形面积)
    """
    if not SHAPELY_AVAILABLE:
        raise RuntimeError("shapely 未安装，无法计算多边形交集面积。请执行: pip install shapely")

    # 平移后的多边形B坐标
    moved_poly2 = [(p[0] + test_point[0] + mtv[0], p[1] + test_point[1] + mtv[1]) for p in poly2]

    # 创建 shapely 多边形对象
    p1 = Polygon(poly1)
    p2 = Polygon(moved_poly2)

    # 计算交集面积
    intersection = p1.intersection(p2)
    area_o = intersection.area

    # 计算两个多边形的原始面积（用于相对阈值）
    area_a = polygon_area(poly1)
    area_b = polygon_area(poly2)
    min_area = min(area_a, area_b)

    # 判断条件
    cond_abs = area_o < eps1
    cond_rel = area_o < eps2 * min_area
    passed = cond_abs and cond_rel

    return passed, area_o, min_area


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
    对给定的输入文件和输出文件，统计满足分离条件的测试点个数和比例。
    如果 visualize=True，则对每个测试点绘制图形（需安装 matplotlib）。
    返回 (通过个数, 总个数, 比例)
    """
    poly1, poly2, test_points = read_input(input_file)
    n, vectors = read_output(output_file)
    if n != len(test_points):
        print(f"Warning: output count {n} != test count {len(test_points)} in {output_file}")

    total = len(test_points)
    area_a = polygon_area(poly1)
    area_b = polygon_area(poly2)
    min_area_overall = min(area_a, area_b)

    # 非可视化模式：使用进度条（仅全局批量运行时传入 visualize=False）
    if not visualize:
        # 创建迭代器（带进度条或简单打印）
        if TQDM_AVAILABLE:
            iterator = tqdm(zip(test_points, vectors), total=total, desc=f"Processing {input_file}", unit="test", leave=False)
        else:
            iterator = zip(test_points, vectors)

        passed_count = 0
        for i, (tp, vec) in enumerate(iterator):
            if not SHAPELY_AVAILABLE:
                raise RuntimeError("shapely required for area computation")
            moved_poly2 = [(p[0] + tp[0] + vec[0], p[1] + tp[1] + vec[1]) for p in poly2]
            p1 = Polygon(poly1)
            p2 = Polygon(moved_poly2)
            intersection = p1.intersection(p2)
            area_o = intersection.area
            if area_o < 1e-8 and area_o < 1e-3 * min_area_overall:
                passed_count += 1
            # 简单进度条（若未用 tqdm）
            if not TQDM_AVAILABLE and total > 1:
                percent = (i + 1) / total * 100
                print(f"\rProgress: {i+1}/{total} ({percent:.1f}%)", end="", flush=True)
        if not TQDM_AVAILABLE and total > 1:
            print()  # 换行
        ratio = passed_count / total if total > 0 else 0
        return passed_count, total, ratio

    # ---------- 可视化模式 ----------
    else:
                # ---------- 可视化模式 ----------
        import matplotlib.pyplot as plt
        from matplotlib.patches import Polygon as MplPolygon
        from matplotlib.patches import FancyArrowPatch

        plt.ion()
        fig, ax = plt.subplots(figsize=(10, 8))
        ax.set_aspect('equal')
        ax.grid(True, linestyle='--', alpha=0.6)

        current_idx = 0
        # 仅用于显示标题状态，最终统计时不依赖此列表
        # passed_list = [False] * total   # 不再需要，删除

        def update_plot(idx):
            tp, mtv = test_points[idx], vectors[idx]
            moved_poly2 = [(p[0] + tp[0] + mtv[0], p[1] + tp[1] + mtv[1]) for p in poly2]

            # 计算交集面积与通过状态
            if SHAPELY_AVAILABLE:
                p1 = Polygon(poly1)
                p2 = Polygon(moved_poly2)
                intersection = p1.intersection(p2)
                area_o = intersection.area
                passed = area_o < 1e-8 and area_o < 1e-3 * min_area_overall
            else:
                passed = not polygons_overlap_legacy(poly1, poly2, tp, mtv)
                area_o = 0.0 if passed else float('nan')

            # 中间多边形（仅TP）
            mid_poly2 = [(p[0] + tp[0], p[1] + tp[1]) for p in poly2]

            ax.clear()
            ax.set_aspect('equal')
            ax.grid(True, linestyle='--', alpha=0.6)

            # 绘制多边形A
            poly1_patch = MplPolygon(poly1, closed=True, edgecolor='blue', facecolor='blue', alpha=0.3, linewidth=2, label='Polygon A')
            ax.add_patch(poly1_patch)

            # 中间多边形B（仅TP）
            mid_patch = MplPolygon(mid_poly2, closed=True, edgecolor='green', facecolor='none', linestyle='--', linewidth=2, label='Polygon B after TP')
            ax.add_patch(mid_patch)

            # 最终多边形B（TP+MTV）
            final_patch = MplPolygon(moved_poly2, closed=True, edgecolor='red', facecolor='red', alpha=0.2, linewidth=2, label='Polygon B after TP+MTV')
            ax.add_patch(final_patch)

            # 向量箭头
            if poly2:
                start = poly2[0]
                mid_pt = mid_poly2[0]
                end_pt = moved_poly2[0]
                arrow_tp = FancyArrowPatch(start, mid_pt, arrowstyle='->', color='purple', lw=1.5, mutation_scale=20, label='TP Vector')
                arrow_mtv = FancyArrowPatch(mid_pt, end_pt, arrowstyle='->', color='brown', lw=1.5, mutation_scale=20, label='MTV Vector')
                ax.add_patch(arrow_tp)
                ax.add_patch(arrow_mtv)

            ax.legend(loc='upper right')

            # 标题
            status_str = "PASS" if passed else "FAIL"
            title_color = 'green' if passed else 'red'
            area_str = f"{area_o:.4e}" if not math.isnan(area_o) else "N/A"
            ax.set_title(
                f'Test Point {idx+1}/{total}  [{status_str}]\n'
                f'TP = ({tp[0]:.3f}, {tp[1]:.3f})  |  MTV = ({mtv[0]:.3f}, {mtv[1]:.3f})\n'
                f'Intersection Area = {area_str}  |  Thresholds: {1e-8:.0e} (abs), {1e-3:.0e}*min(Area)',
                color=title_color
            )

            # 自动调整坐标范围
            all_x = [p[0] for p in poly1] + [p[0] for p in poly2] + [p[0] for p in mid_poly2] + [p[0] for p in moved_poly2]
            all_y = [p[1] for p in poly1] + [p[1] for p in poly2] + [p[1] for p in mid_poly2] + [p[1] for p in moved_poly2]
            margin = 0.1 * max(max(all_x)-min(all_x), max(all_y)-min(all_y), 1.0)
            ax.set_xlim(min(all_x)-margin, max(all_x)+margin)
            ax.set_ylim(min(all_y)-margin, max(all_y)+margin)

            plt.draw()

        # 显示第一个测试点
        update_plot(0)

        should_exit = False

        def on_key(event):
            nonlocal current_idx, should_exit
            if event.key in (' ', 'right', 'down'):
                if current_idx + 1 < total:
                    current_idx += 1
                    update_plot(current_idx)
                else:
                    print("Already at the last test point.")
            elif event.key in ('left', 'up'):
                if current_idx - 1 >= 0:
                    current_idx -= 1
                    update_plot(current_idx)
                else:
                    print("Already at the first test point.")
            elif event.key == 'pageup':
                new_idx = min(current_idx + 100, total - 1)
                if new_idx != current_idx:
                    current_idx = new_idx
                    update_plot(current_idx)
                else:
                    print("Cannot go further forward.")
            elif event.key == 'pagedown':
                new_idx = max(current_idx - 100, 0)
                if new_idx != current_idx:
                    current_idx = new_idx
                    update_plot(current_idx)
                else:
                    print("Cannot go further backward.")
            elif event.key == 'enter':
                # 实时查找下一个未通过的测试点（从下一个索引开始）
                found = False
                for i in range(current_idx + 1, total):
                    tp, mtv = test_points[i], vectors[i]
                    moved_poly2 = [(p[0] + tp[0] + mtv[0], p[1] + tp[1] + mtv[1]) for p in poly2]
                    if SHAPELY_AVAILABLE:
                        p1 = Polygon(poly1)
                        p2 = Polygon(moved_poly2)
                        intersection = p1.intersection(p2)
                        area_o = intersection.area
                        passed = area_o < 1e-8 and area_o < 1e-3 * min_area_overall
                    else:
                        passed = not polygons_overlap_legacy(poly1, poly2, tp, mtv)
                    if not passed:
                        current_idx = i
                        update_plot(current_idx)
                        found = True
                        print(f"Jumped to next fail at index {i+1}")
                        break
                if not found:
                    if current_idx != total - 1:
                        current_idx = total - 1
                        update_plot(current_idx)
                        print("No more fails, jumped to the last test point.")
                    else:
                        print("Already at the last test point, no more fails.")
            elif event.key in ('escape', 'q'):
                should_exit = True

        cid = fig.canvas.mpl_connect('key_press_event', on_key)

        print("Controls: SPACE/Right/Down = next, Left/Up = previous, PageUp = +100, PageDown = -100, ENTER = jump to next fail, ESC/Q = exit")
        while not should_exit:
            plt.pause(0.1)

        fig.canvas.mpl_disconnect(cid)
        plt.ioff()
        plt.close(fig)

        # 最终统计：重新计算所有测试点的通过状态，确保结果准确
        passed_count = 0
        for tp, mtv in zip(test_points, vectors):
            moved_poly2 = [(p[0] + tp[0] + mtv[0], p[1] + tp[1] + mtv[1]) for p in poly2]
            if SHAPELY_AVAILABLE:
                p1 = Polygon(poly1)
                p2 = Polygon(moved_poly2)
                intersection = p1.intersection(p2)
                area_o = intersection.area
                if area_o < 1e-8 and area_o < 1e-3 * min_area_overall:
                    passed_count += 1
            else:
                if not polygons_overlap_legacy(poly1, poly2, tp, mtv):
                    passed_count += 1

        ratio = passed_count / total if total > 0 else 0
        return passed_count, total, ratio


# ---------- 主程序 ----------
if __name__ == "__main__":
    if len(sys.argv) == 3:
        input_file = sys.argv[1]
        output_file = sys.argv[2]
        try:
            passed, total, ratio = check_separation_for_file(input_file, output_file, visualize=True)
            print(f"{input_file} : passed = {passed}/{total} ({ratio:.2%})")
        except FileNotFoundError as e:
            print(f"文件不存在: {e.filename}")
        except Exception as e:
            print(f"处理时出错: {e}")
    else:
        # 无参数模式：批量处理 practice_1.in 到 practice_7.in
        for i in range(0, 9):
            input_file = f"./data/semifinal/practice_{i}.in"
            output_file = f"./data/semifinal/practice_{i}.out"
            try:
                passed, total, ratio = check_separation_for_file(input_file, output_file, visualize=False)
                print(f"{input_file} : passed = {passed}/{total} ({ratio:.2%})")
            except FileNotFoundError as e:
                pass
                # print(f"文件不存在: {e.filename}，跳过")
            except Exception as e:
                print(f"处理 {input_file} 时出错: {e}")