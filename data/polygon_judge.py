import sys

def read_points_from_args(args):
    """从命令行参数解析点列表，格式：x1 y1 x2 y2 ..."""
    if len(args) < 6:
        raise ValueError("坐标不足，至少需要3个点（6个数字）")
    if len(args) % 2 != 0:
        raise ValueError("坐标个数必须为偶数（每两个数字构成一个点）")
    points = [(float(args[i]), float(args[i+1])) for i in range(0, len(args), 2)]
    return points

def cross_product(o, a, b):
    """计算向量 OA 和 OB 的叉积"""
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

def is_convex_polygon(points):
    """判断多边形是否为凸多边形（点按顺序给出，首尾相连）"""
    n = len(points)
    if n < 3:
        return False

    signs = []
    for i in range(n):
        o = points[i]
        a = points[(i+1) % n]
        b = points[(i+2) % n]
        cp = cross_product(o, a, b)
        if cp != 0:
            signs.append(cp > 0)

    if not signs:
        print("警告：所有点共线，无法构成多边形。")
        return True  # 退化为共线，视为凸（可根据需要调整）

    first_sign = signs[0]
    return all(s == first_sign for s in signs)

def main():
    if len(sys.argv) < 3:  # 脚本名 + 至少3个点（6个数字）
        print("用法: python polygon_judge.py x1 y1 x2 y2 ...")
        print("示例: python polygon_judge.py 0 0 2 0 2 2 0 2")
        sys.exit(1)

    try:
        points = read_points_from_args(sys.argv[1:])
    except ValueError as e:
        print(f"参数错误：{e}")
        sys.exit(1)

    print(f"读取到 {len(points)} 个点：{points}")

    convex = is_convex_polygon(points)
    if convex:
        print("结果：多边形是凸多边形。")
    else:
        print("结果：多边形是凹多边形。")

if __name__ == "__main__":
    main()