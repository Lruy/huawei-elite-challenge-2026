import os
import sys
import math

# ---------- 多边形分离判断函数（从原评分程序提取） ----------
def point_on_segment(p, a, b, eps=1e-9):
    """判断点p是否在线段ab上（含端点）"""
    # 先检查共线：叉积为0
    cross = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
    if abs(cross) > eps:
        return False
    # 再检查点是否在线段包围盒内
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

    # 先检查点是否在多边形任意边上，若是则直接返回False
    for i in range(n):
        a = poly[i]
        b = poly[(i + 1) % n]
        if point_on_segment(p, a, b):
            return False

    count = 0
    for i in range(n):
        p1 = poly[i]
        p2 = poly[(i + 1) % n]

        # 确保p1是较低的点
        if p1[1] > p2[1]:
            p1, p2 = p2, p1

        # 射线与边相交的条件：p1.y <= p.y < p2.y
        if p1[1] <= p[1] < p2[1]:
            # 计算交点横坐标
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
    # 移动poly2: 先移动test_point，再移动mtv
    moved_poly2 = [(p[0] + test_point[0] + mtv[0], p[1] + test_point[1] + mtv[1]) for p in poly2]

    # 检查poly1的顶点是否在moved_poly2内部（排除边界）
    for p in poly1:
        if point_in_polygon(p, moved_poly2):
            return True

    # 检查moved_poly2的顶点是否在poly1内部（排除边界）
    for p in moved_poly2:
        if point_in_polygon(p, poly1):
            return True

    # 检查边是否严格相交（端点接触不算）
    for i in range(len(poly1)):
        for j in range(len(moved_poly2)):
            a1, a2 = poly1[i], poly1[(i + 1) % len(poly1)]
            b1, b2 = moved_poly2[j], moved_poly2[(j + 1) % len(moved_poly2)]

            if segments_intersect(a1, a2, b1, b2):
                return True

    return False


# ---------- 读取输入文件 ----------
def read_input(filename):
    """读取输入文件，返回多边形和测试点"""
    with open(filename, 'r') as f:
        lines = f.readlines()

    idx = 0
    parts = lines[idx].strip().split()
    n1, n2 = int(parts[0]), int(parts[1])
    idx += 1

    # 读取多边形1的顶点
    poly1 = []
    while len(poly1) < n1:
        parts = lines[idx].strip().split()
        for i in range(0, len(parts), 2):
            if len(poly1) < n1:
                x, y = float(parts[i]), float(parts[i + 1])
                poly1.append((x, y))
        idx += 1

    # 读取多边形2的顶点
    poly2 = []
    while len(poly2) < n2:
        parts = lines[idx].strip().split()
        for i in range(0, len(parts), 2):
            if len(poly2) < n2:
                x, y = float(parts[i]), float(parts[i + 1])
                poly2.append((x, y))
        idx += 1

    # 读取测试点数量
    m = int(lines[idx].strip())
    idx += 1

    test_points = []
    while len(test_points) < m:
        parts = lines[idx].strip().split()
        for i in range(0, len(parts), 2):
            if len(test_points) < m:
                x, y = float(parts[i]), float(parts[i + 1])
                test_points.append((x, y))
        idx += 1

    return poly1, poly2, test_points


# ---------- 解析输出文件 ----------
def parse_output(filepath):
    """智能提取输出文件里的坐标向量和末尾的耗时"""
    vectors = []
    time_spent = None

    if not os.path.exists(filepath):
        return None, None

    try:
        with open(filepath, 'r') as f:
            lines = [l.strip() for l in f.readlines() if l.strip()]

        # 提取坐标
        for line in lines:
            parts = line.split()
            if len(parts) == 2:
                try:
                    vectors.append((float(parts[0]), float(parts[1])))
                except ValueError:
                    pass

        # 提取最后一行的时间（只要它是个纯数字且不是10000）
        if len(lines) > 0:
            last_word = lines[-1].split()[-1]
            if last_word.isdigit() and last_word != "10000":
                time_spent = int(last_word)

        return vectors, time_spent
    except Exception as e:
        print(f"[!] 读取文件 {filepath} 失败: {e}")
        return None, None


def compute_separation_rate(poly1, poly2, test_points, vectors):
    """
    计算用户输出的分离率
    返回 (separated_count, total_points, ratio)
    """
    if not test_points or not vectors:
        return 0, 0, 0.0

    # 确保只比较共同数量的点
    total = min(len(test_points), len(vectors))
    separated = 0
    for i in range(total):
        tp = test_points[i]
        vec = vectors[i]
        # 检查是否分离（即不重叠）
        if not polygons_overlap(poly1, poly2, tp, vec):
            separated += 1
    ratio = separated / total if total > 0 else 0.0
    return separated, total, ratio


# ---------- 主程序 ----------
def main():
    print("=" * 90)
    print(f"{'测试用例':<8} | {'准确率':<6} | {'分离率':<5} | {'官方耗时 (ns)':<11} | {'你的耗时 (ns)':<11} | {'速度对比':<5}")
    print("-" * 90)

    EPS = 1e-5  # 允许的浮点数误差
    total_cases = 7
    all_correct = True

    for i in range(1, total_cases + 1):
        input_file = f".\\data\\practice_{i}.in"
        truth_file = f".\\data\\practice_offical_{i}.out"
        fast_file = f".\\data\\practice_{i}.out"

        test_name = f"practice_{i}"

        # 读取输入文件
        try:
            poly1, poly2, test_points = read_input(input_file)
        except FileNotFoundError:
            print(f"{test_name:<12} | {'[输入缺失]':<10} | {'-':<8} | {'-':<15} | {'-':<15} | {'-':<10}")
            all_correct = False
            continue
        except Exception as e:
            print(f"{test_name:<12} | {'[输入错误]':<10} | {'-':<8} | {'-':<15} | {'-':<15} | {'-':<10}")
            all_correct = False
            continue

        # 解析两个输出文件
        truth_vectors, truth_time = parse_output(truth_file)
        fast_vectors, fast_time = parse_output(fast_file)

        # 检查文件是否存在且有数据
        if truth_vectors is None or fast_vectors is None:
            print(f"{test_name:<12} | {'[文件缺失]':<10} | {'-':<8} | {'-':<15} | {'-':<15} | {'-':<10}")
            all_correct = False
            continue

        compare_count = min(len(truth_vectors), len(fast_vectors))
        if compare_count == 0:
            print(f"{test_name:<12} | {'[数据为空]':<10} | {'-':<8} | {'-':<15} | {'-':<15} | {'-':<10}")
            all_correct = False
            continue

        # 逐行比对准确率
        correct = 0
        for j in range(compare_count):
            tx, ty = truth_vectors[j]
            fx, fy = fast_vectors[j]
            if abs(tx - fx) <= EPS and abs(ty - fy) <= EPS:
                correct += 1
        match_rate = (correct / compare_count) * 100
        if match_rate < 100.0:
            all_correct = False

        # 计算分离率（基于用户输出）
        sep_count, total_pts, sep_ratio = compute_separation_rate(poly1, poly2, test_points, fast_vectors)
        sep_percent = f"{sep_ratio*100:.2f}%" if total_pts > 0 else "-"

        # 处理时间输出和加速比
        t_str1 = f"{truth_time:,}" if truth_time else "未知"
        t_str2 = f"{fast_time:,}" if fast_time else "未知"

        speedup = "-"
        if truth_time and fast_time and fast_time > 0:
            ratio = truth_time / fast_time
            if ratio > 1:
                speedup = f"🚀 {ratio:.1f}x"
            else:
                speedup = f"🐢 {ratio:.1f}x"

        # 打印单行成绩
        print(f"{test_name:<12} | {match_rate:>8.2f}% | {sep_percent:>8} | {t_str1:>15} | {t_str2:>15} | {speedup:<10}")

    print("=" * 90)
    if all_correct:
        print("🎉 恭喜！所有 7 个测试用例准确率均为 100%！算法逻辑完美无瑕！")
    else:
        print("⚠️ 注意：有部分测试用例准确率未达到 100%，或者文件缺失。")

if __name__ == "__main__":
    main()