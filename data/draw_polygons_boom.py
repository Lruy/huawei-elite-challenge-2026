import sys
import matplotlib.pyplot as plt
from abc import ABC, abstractmethod
from typing import List, Tuple, Optional
import copy


# ------------------ 凸分解器抽象（开闭原则）------------------
class ConvexDecomposer(ABC):
    """凸分解器抽象基类：便于后续替换不同算法"""
    @abstractmethod
    def decompose(self, polygon):
        """
        将简单多边形分解为多个凸多边形
        :param polygon: 顶点列表 [(x1,y1), (x2,y2), ...]，按顺序且无自交
        :return: 凸多边形列表，每个为 [(x,y), ...]
        """
        pass


# ==================== 算法 0：网格分解 ====================
class GridDecomposer(ConvexDecomposer):
    """
    简单网格分解算法 (Grid-based Decomposer)
    将多边形的包围盒划分为N行×M列的矩形网格，
    每个与多边形相交（或包含其中心）的网格单元格作为一个凸多边形输出。
    特点：实现简单，所有凸块均为轴对齐矩形，适合快速离散化。
    """
    
    def __init__(self, grid_rows: int = 20, grid_cols: int = 0, use_center_test: bool = True):
        """
        :param grid_rows: 网格行数（方向为Y轴）
        :param grid_cols: 网格列数（方向为X轴）
        :param use_center_test: True时用单元格中心是否在多边形内来判断保留，
                                 False时用矩形与多边形是否相交（更准确但稍慢）
        """
        self.grid_rows = grid_rows
        self.grid_cols = grid_cols
        self.use_center_test = use_center_test

    # ------------------ 辅助几何函数 ------------------
    @staticmethod
    def _point_in_polygon(p: Tuple[float, float], poly: List[Tuple[float, float]]) -> bool:
        """射线法判断点是否在多边形内（包括边界）"""
        x, y = p
        inside = False
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            # 检查射线是否穿过边
            if ((y1 > y) != (y2 > y)) and (x < (x2 - x1) * (y - y1) / (y2 - y1) + x1):
                inside = not inside
        return inside

    @staticmethod
    def _rect_polygon_intersect(rect: Tuple[float, float, float, float], 
                                 poly: List[Tuple[float, float]]) -> bool:
        """
        粗略判断轴对齐矩形与多边形是否相交。
        这里使用一种简单但足够的方法：检查矩形四个角的点是否有任何一个在多边形内，
        或者多边形的任意顶点是否在矩形内，或者矩形的边与多边形的边相交。
        注意：本实现采用简化版本（仅检查角点和多边形顶点），实际应用可增强。
        """
        xmin, ymin, xmax, ymax = rect
        # 矩形四个角点
        corners = [(xmin, ymin), (xmax, ymin), (xmax, ymax), (xmin, ymax)]
        for corner in corners:
            if GridDecomposer._point_in_polygon(corner, poly):
                return True
        # 多边形的任意顶点在矩形内
        for p in poly:
            if xmin <= p[0] <= xmax and ymin <= p[1] <= ymax:
                return True
        # (可选) 检查边相交，为简化省略（但上述条件对凸多边形和大多数情况足够）
        return False

    # ------------------ 核心分解 ------------------
    def decompose(self, polygon: List[Tuple[float, float]]) -> List[List[Tuple[float, float]]]:
        """
        将多边形分解为网格凸块。
        输出：每个网格单元格（矩形）为一个凸多边形，按行遍历顺序输出。
        """
        if len(polygon) < 3:
            return [polygon]

        # 计算包围盒
        xs = [p[0] for p in polygon]
        ys = [p[1] for p in polygon]
        bbox = (min(xs), min(ys), max(xs), max(ys))
        xmin, ymin, xmax, ymax = bbox

        # 网格步长
        step_x = (xmax - xmin) / self.grid_cols
        step_y = (ymax - ymin) / self.grid_rows

        grid_cells = []
        for i in range(self.grid_rows):
            y0 = ymin + i * step_y
            y1 = ymin + (i + 1) * step_y
            for j in range(self.grid_cols):
                x0 = xmin + j * step_x
                x1 = xmin + (j + 1) * step_x
                rect = (x0, y0, x1, y1)

                if self.use_center_test:
                    center = ((x0 + x1) * 0.5, (y0 + y1) * 0.5)
                    if self._point_in_polygon(center, polygon):
                        # 矩形四个顶点逆时针排列（凸多边形）
                        cell_poly = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
                        grid_cells.append(cell_poly)
                else:
                    if self._rect_polygon_intersect(rect, polygon):
                        cell_poly = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
                        grid_cells.append(cell_poly)

        # 如果没有单元格被选中（可能多边形极小或网格太粗），至少返回包围盒矩形作为退化情况
        if not grid_cells:
            bbox_poly = [(xmin, ymin), (xmax, ymin), (xmax, ymax), (xmin, ymax)]
            grid_cells = [bbox_poly]

        return grid_cells



class MergedAdaptiveGridDecomposer(ConvexDecomposer):
    """
    自适应网格分解（支持任意长宽比矩形） + 后处理合并
    1. 递归细分直到达到最小尺寸，生成覆盖多边形内部的矩形集（四叉树风格，支持长方形）。
    2. 合并相邻且共边的矩形，以减少总数量。
    """

    def __init__(self, min_cell_size: float = 0.04):
        """
        :param min_cell_size: 最小网格边长（宽度或高度小于此值时停止细分）
        """
        self.min_cell_size = min_cell_size

    # ------------------ 几何辅助函数（与之前类似） ------------------
    @staticmethod
    def _point_in_polygon(p: Tuple[float, float], poly: List[Tuple[float, float]]) -> bool:
        x, y = p
        inside = False
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            if ((y1 > y) != (y2 > y)) and (x < (x2 - x1) * (y - y1) / (y2 - y1) + x1):
                inside = not inside
        return inside

    @staticmethod
    def _segments_intersect(a1: Tuple[float, float], a2: Tuple[float, float],
                            b1: Tuple[float, float], b2: Tuple[float, float]) -> bool:
        def orient(p, q, r):
            val = (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
            if abs(val) < 1e-12:
                return 0
            return 1 if val > 0 else -1
        o1 = orient(a1, a2, b1)
        o2 = orient(a1, a2, b2)
        o3 = orient(b1, b2, a1)
        o4 = orient(b1, b2, a2)
        if o1 != o2 and o3 != o4:
            return True
        return False

    @staticmethod
    def _rect_edges(rect: Tuple[float, float, float, float]):
        xmin, ymin, xmax, ymax = rect
        return [
            ((xmin, ymin), (xmax, ymin)),
            ((xmax, ymin), (xmax, ymax)),
            ((xmax, ymax), (xmin, ymax)),
            ((xmin, ymax), (xmin, ymin))
        ]

    def _rect_intersects_polygon(self, rect: Tuple[float, float, float, float],
                                 poly: List[Tuple[float, float]]) -> bool:
        rect_edges = self._rect_edges(rect)
        n = len(poly)
        for (r1, r2) in rect_edges:
            for i in range(n):
                p1 = poly[i]
                p2 = poly[(i + 1) % n]
                if self._segments_intersect(r1, r2, p1, p2):
                    return True
        return False

    def _rect_inside_polygon(self, rect: Tuple[float, float, float, float],
                             poly: List[Tuple[float, float]]) -> bool:
        xmin, ymin, xmax, ymax = rect
        center = ((xmin + xmax) * 0.5, (ymin + ymax) * 0.5)
        if not self._point_in_polygon(center, poly):
            return False
        return not self._rect_intersects_polygon(rect, poly)

    def _rect_outside_polygon(self, rect: Tuple[float, float, float, float],
                              poly: List[Tuple[float, float]]) -> bool:
        xmin, ymin, xmax, ymax = rect
        center = ((xmin + xmax) * 0.5, (ymin + ymax) * 0.5)
        if self._point_in_polygon(center, poly):
            return False
        return not self._rect_intersects_polygon(rect, poly)

    # ------------------ 递归细分 ------------------
    def _subdivide(self, rect: Tuple[float, float, float, float],
                   poly: List[Tuple[float, float]],
                   result: List[Tuple[float, float, float, float]]) -> None:
        """
        递归细分矩形，收集与多边形相交的矩形（完全内部或部分相交且达到最小尺寸）
        矩形以 (xmin, ymin, xmax, ymax) 格式存储
        """
        xmin, ymin, xmax, ymax = rect
        width = xmax - xmin
        height = ymax - ymin

        # 完全在多边形内，直接收集
        if self._rect_inside_polygon(rect, poly):
            result.append(rect)
            return

        # 完全在多边形外，丢弃
        if self._rect_outside_polygon(rect, poly):
            return

        # 部分相交：检查是否达到最小粒度
        if width <= self.min_cell_size and height <= self.min_cell_size:
            result.append(rect)  # 虽然部分相交，但仍保留（近似填充）
            return

        # 否则继续细分（四叉树分割）
        mid_x = (xmin + xmax) * 0.5
        mid_y = (ymin + ymax) * 0.5
        sub_rects = [
            (xmin, ymin, mid_x, mid_y),
            (mid_x, ymin, xmax, mid_y),
            (mid_x, mid_y, xmax, ymax),
            (xmin, mid_y, mid_x, ymax)
        ]
        for sub in sub_rects:
            if sub[2] - sub[0] > 1e-12 and sub[3] - sub[1] > 1e-12:
                self._subdivide(sub, poly, result)

    # ------------------ 矩形合并 ------------------
    @staticmethod
    def _rectangles_can_merge_horizontally(r1: Tuple[float, float, float, float],
                                           r2: Tuple[float, float, float, float]) -> bool:
        """
        判断两个矩形是否可以在水平方向上合并（右邻接且高度相同）
        r1 在左，r2 在右
        """
        x1min, y1min, x1max, y1max = r1
        x2min, y2min, x2max, y2max = r2
        # 高度相同
        if abs((y1max - y1min) - (y2max - y2min)) > 1e-12:
            return False
        # y 范围对齐
        if abs(y1min - y2min) > 1e-12 or abs(y1max - y2max) > 1e-12:
            return False
        # 左右相邻（无缝隙）
        if abs(x1max - x2min) > 1e-12:
            return False
        return True

    @staticmethod
    def _rectangles_can_merge_vertically(r1: Tuple[float, float, float, float],
                                         r2: Tuple[float, float, float, float]) -> bool:
        """
        判断两个矩形是否可以在垂直方向上合并（上/下邻接且宽度相同）
        r1 在下，r2 在上
        """
        x1min, y1min, x1max, y1max = r1
        x2min, y2min, x2max, y2max = r2
        if abs((x1max - x1min) - (x2max - x2min)) > 1e-12:
            return False
        if abs(x1min - x2min) > 1e-12 or abs(x1max - x2max) > 1e-12:
            return False
        if abs(y1max - y2min) > 1e-12:
            return False
        return True

    def _merge_rectangles(self, rects: List[Tuple[float, float, float, float]]) -> List[Tuple[float, float, float, float]]:
        """
        贪心合并相邻矩形（先水平，再垂直，多次迭代）
        返回合并后的矩形列表
        """
        if len(rects) <= 1:
            return rects

        # 使用集合存储矩形（不可变元组便于哈希）
        rect_set = set(rects)
        changed = True
        max_iterations = 10  # 防止无限循环
        iter_count = 0

        while changed and iter_count < max_iterations:
            changed = False
            # 构建空间索引：按 ymin 和 ymax 分组进行水平合并
            # 先尝试水平合并
            horizontal_groups = {}
            for r in rect_set:
                ykey = (round(r[1], 10), round(r[3], 10))  # 四舍五入容忍误差
                horizontal_groups.setdefault(ykey, []).append(r)

            new_rects = set()
            # 水平合并
            for ykey, group in horizontal_groups.items():
                # 按 xmin 排序
                group_sorted = sorted(group, key=lambda rr: rr[0])
                merged = []
                cur = group_sorted[0]
                for nxt in group_sorted[1:]:
                    if self._rectangles_can_merge_horizontally(cur, nxt):
                        # 合并：扩展右边界
                        cur = (cur[0], cur[1], nxt[2], cur[3])
                        changed = True
                    else:
                        merged.append(cur)
                        cur = nxt
                merged.append(cur)
                new_rects.update(merged)

            # 垂直合并
            vertical_groups = {}
            for r in new_rects:
                xkey = (round(r[0], 10), round(r[2], 10))
                vertical_groups.setdefault(xkey, []).append(r)

            final_rects = set()
            for xkey, group in vertical_groups.items():
                group_sorted = sorted(group, key=lambda rr: rr[1])  # 按 ymin 排序
                cur = group_sorted[0]
                for nxt in group_sorted[1:]:
                    if self._rectangles_can_merge_vertically(cur, nxt):
                        cur = (cur[0], cur[1], cur[2], nxt[3])
                        changed = True
                    else:
                        final_rects.add(cur)
                        cur = nxt
                final_rects.add(cur)

            rect_set = final_rects
            iter_count += 1

        return list(rect_set)

    # ------------------ 对外接口 ------------------
    def decompose(self, polygon: List[Tuple[float, float]]) -> List[List[Tuple[float, float]]]:
        """
        主分解函数
        """
        if len(polygon) < 3:
            return [polygon]

        # 计算包围盒
        xs = [p[0] for p in polygon]
        ys = [p[1] for p in polygon]
        bbox = (min(xs), min(ys), max(xs), max(ys))

        # 递归细分，获得矩形集合
        raw_rects = []
        self._subdivide(bbox, polygon, raw_rects)

        # 合并相邻矩形
        merged_rects = self._merge_rectangles(raw_rects)

        # 转换为多边形顶点列表（逆时针）
        result = []
        for (xmin, ymin, xmax, ymax) in merged_rects:
            # 生成矩形凸多边形
            poly_rect = [(xmin, ymin), (xmax, ymin), (xmax, ymax), (xmin, ymax)]
            result.append(poly_rect)

        return result



# ==================== 算法 1：耳切分解 ====================
class EarClippingDecomposer(ConvexDecomposer):
    """
    使用 Ear Clipping 算法进行三角剖分（三角形是凸的）
    """
    def _is_ccw(self, poly):
        area = 0.0
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            area += (x2 - x1) * (y2 + y1)
        return area < 0

    def _reverse(self, poly):
        return poly[::-1]

    def _is_convex_vertex(self, a, b, c):
        cross = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
        return cross >= 0

    def _point_in_triangle(self, p, a, b, c):
        def sign(p1, p2, p3):
            return (p1[0] - p3[0]) * (p2[1] - p3[1]) - (p2[0] - p3[0]) * (p1[1] - p3[1])
        d1 = sign(p, a, b)
        d2 = sign(p, b, c)
        d3 = sign(p, c, a)
        has_neg = (d1 < 0) or (d2 < 0) or (d3 < 0)
        has_pos = (d1 > 0) or (d2 > 0) or (d3 > 0)
        return not (has_neg and has_pos)

    def _ear_clip(self, poly):
        vertices = list(poly)
        n = len(vertices)

        class Node:
            __slots__ = ('idx', 'prev', 'next')
            def __init__(self, idx):
                self.idx = idx
                self.prev = None
                self.next = None

        nodes = [Node(i) for i in range(n)]
        for i in range(n):
            nodes[i].prev = nodes[(i - 1) % n]
            nodes[i].next = nodes[(i + 1) % n]

        remaining = n
        triangles = []
        ear = nodes[0]
        while remaining > 3:
            found_ear = False
            for _ in range(remaining):
                a = ear.prev
                b = ear
                c = ear.next
                pa = vertices[a.idx]
                pb = vertices[b.idx]
                pc = vertices[c.idx]
                if self._is_convex_vertex(pa, pb, pc):
                    inside = False
                    cur = c.next
                    while cur != a:
                        pv = vertices[cur.idx]
                        if pv != pa and pv != pb and pv != pc:
                            if self._point_in_triangle(pv, pa, pb, pc):
                                inside = True
                                break
                        cur = cur.next
                    if not inside:
                        triangles.append([pa, pb, pc])
                        a.next = c
                        c.prev = a
                        remaining -= 1
                        ear = a
                        found_ear = True
                        break
                ear = ear.next
            if not found_ear:
                break
        if remaining == 3:
            a = ear
            b = ear.next
            c = ear.next.next
            triangles.append([vertices[a.idx], vertices[b.idx], vertices[c.idx]])
        return triangles

    def decompose(self, polygon):
        if len(polygon) < 3:
            return [polygon]
        if not self._is_ccw(polygon):
            poly = self._reverse(polygon)
        else:
            poly = polygon
        return self._ear_clip(poly)


# ==================== 算法 2：近似凸分解 (ACD)	 ====================
class ApproxConvexDecomposer(ConvexDecomposer):
    """
    近似凸分解 (Approximate Convex Decomposition) 算法
    通过反复切割最凹顶点，将凹多边形分解为若干个凸多边形。
    每个片段保证严格凸（内角均 < 180°）。
    """

    # ------------------ 辅助几何函数 ------------------
    @staticmethod
    def _is_ccw(poly: List[Tuple[float, float]]) -> bool:
        """计算多边形顶点顺序是否为逆时针 (CCW)"""
        area = 0.0
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            area += (x2 - x1) * (y2 + y1)
        return area < 0

    @staticmethod
    def _reverse(poly: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
        """反转多边形顶点顺序"""
        return poly[::-1]

    @staticmethod
    def _cross(o: Tuple[float, float], a: Tuple[float, float], b: Tuple[float, float]) -> float:
        """计算向量 OA x OB 的叉积 (z 分量)"""
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    @staticmethod
    def _is_convex(poly: List[Tuple[float, float]]) -> bool:
        """判断多边形是否凸 (所有内角 <= 180°)"""
        n = len(poly)
        if n < 3:
            return True
        # 获取多边形的方向 (CCW 或 CW)
        ccw = ApproxConvexDecomposer._is_ccw(poly)
        sign = 1 if ccw else -1
        for i in range(n):
            a = poly[i]
            b = poly[(i + 1) % n]
            c = poly[(i + 2) % n]
            cross = ApproxConvexDecomposer._cross(a, b, c)
            if cross * sign < 0:  # 存在凹角
                return False
        return True

    @staticmethod
    def _is_reflex(poly: List[Tuple[float, float]], idx: int, ccw: bool) -> bool:
        """判断顶点 idx 是否为凹顶点 (reflex)"""
        n = len(poly)
        a = poly[(idx - 1) % n]
        b = poly[idx]
        c = poly[(idx + 1) % n]
        cross = ApproxConvexDecomposer._cross(a, b, c)
        return cross < 0 if ccw else cross > 0

    @staticmethod
    def _reflex_degree(poly: List[Tuple[float, float]], idx: int, ccw: bool) -> float:
        """
        计算凹顶点的“凹度”：内角外部的有向面积，用于排序。
        值越大表示越“凹陷”。
        对于凸顶点返回 0。
        """
        n = len(poly)
        a = poly[(idx - 1) % n]
        b = poly[idx]
        c = poly[(idx + 1) % n]
        cross = ApproxConvexDecomposer._cross(a, b, c)
        if (ccw and cross >= 0) or (not ccw and cross <= 0):
            return 0.0  # 凸顶点
        # 计算内角外的“凹陷面积” —— 使用三角形 (a,b,c) 的有向面积的绝对值
        return abs(cross) * 0.5

    @staticmethod
    def _point_inside_polygon(p: Tuple[float, float], poly: List[Tuple[float, float]]) -> bool:
        """射线法判断点是否在多边形内部 (不包括边界)"""
        n = len(poly)
        inside = False
        x, y = p
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            # 检查射线是否穿过边 (水平方向右射线)
            if ((y1 > y) != (y2 > y)) and (x < (x2 - x1) * (y - y1) / (y2 - y1) + x1):
                inside = not inside
        return inside

    @staticmethod
    def _segments_intersect(a1, a2, b1, b2) -> bool:
        """判断线段 a1a2 与 b1b2 是否严格相交 (不包括端点)"""
        def orient(p, q, r):
            val = (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
            if abs(val) < 1e-12:
                return 0
            return 1 if val > 0 else -1

        o1 = orient(a1, a2, b1)
        o2 = orient(a1, a2, b2)
        o3 = orient(b1, b2, a1)
        o4 = orient(b1, b2, a2)

        # 一般情况
        if o1 != o2 and o3 != o4:
            return True
        # 特判端点重合的情况视为不相交 (因为我们只关心内部交叉)
        return False

    @staticmethod
    def _is_visible(poly: List[Tuple[float, float]], from_idx: int, to_idx: int) -> bool:
        """
        检查多边形中 from_idx 到 to_idx 的线段是否完全位于多边形内部
        (不考虑相邻边，且线段中点必须在多边形内部)
        """
        n = len(poly)
        if abs(from_idx - to_idx) % n <= 1:
            return False  # 相邻顶点不可作为切割线

        p1 = poly[from_idx]
        p2 = poly[to_idx]

        # 检查线段是否与多边形的任意非相邻边相交
        for i in range(n):
            i_next = (i + 1) % n
            # 跳过共享端点的边
            if i == from_idx or i_next == from_idx or i == to_idx or i_next == to_idx:
                continue
            q1 = poly[i]
            q2 = poly[i_next]
            if ApproxConvexDecomposer._segments_intersect(p1, p2, q1, q2):
                return False

        # 检查线段的中点是否在多边形内部 (避免线段完全在多边形外部但未与边相交的情况)
        mid = ((p1[0] + p2[0]) * 0.5, (p1[1] + p2[1]) * 0.5)
        return ApproxConvexDecomposer._point_inside_polygon(mid, poly)

    # ------------------ 多边形切割 ------------------
    @staticmethod
    def _split_polygon(poly: List[Tuple[float, float]], i: int, j: int) -> Tuple[
        List[Tuple[float, float]], List[Tuple[float, float]]]:
        """
        沿顶点 i -> j 的线段将多边形切割为两个子多边形。
        返回两个子多边形，顶点顺序保持原方向 (均为 CCW)。
        """
        n = len(poly)
        # 确保 i < j，以便顺序提取
        if i > j:
            i, j = j, i
        # 子多边形1: i -> i+1 -> ... -> j
        poly1 = [poly[k % n] for k in range(i, j + 1)]
        # 子多边形2: j -> j+1 -> ... -> i (包含 i)
        poly2 = [poly[k % n] for k in range(j, i + n + 1)]

        # 可选: 重新调整为 CCW 方向 (切割后方向可能改变)
        if not ApproxConvexDecomposer._is_ccw(poly1):
            poly1 = poly1[::-1]
        if not ApproxConvexDecomposer._is_ccw(poly2):
            poly2 = poly2[::-1]
        return poly1, poly2

    # ------------------ 主递归分解 ------------------
    def _acd_recursive(self, poly: List[Tuple[float, float]], max_depth: int = 10) -> List[List[Tuple[float, float]]]:
        """
        递归执行近似凸分解
        :param poly: 输入多边形 (CCW 顺序)
        :param max_depth: 最大递归深度，防止无限切割
        :return: 凸多边形列表
        """
        if max_depth <= 0 or len(poly) < 3:
            return [poly]

        # 若已是凸多边形，直接返回
        if self._is_convex(poly):
            return [poly]

        n = len(poly)
        ccw = self._is_ccw(poly)

        # 计算所有凹顶点的凹度，选择最凹的顶点
        reflex_degrees = []
        for i in range(n):
            deg = self._reflex_degree(poly, i, ccw)
            if deg > 0:
                reflex_degrees.append((deg, i))
        if not reflex_degrees:  # 没有凹顶点，应该凸
            return [poly]

        # 按凹度降序排序，取最凹的顶点
        reflex_degrees.sort(key=lambda x: x[0], reverse=True)
        best_reflex_idx = reflex_degrees[0][1]

        # 寻找最佳切割目标顶点 (优先选择可见且能产生较平衡分割的顶点)
        best_target = None
        # 尝试所有其他顶点 (非相邻)
        for candidate in range(n):
            if candidate == best_reflex_idx:
                continue
            if abs(candidate - best_reflex_idx) % n <= 1:
                continue
            if self._is_visible(poly, best_reflex_idx, candidate):
                best_target = candidate
                break  # 选择第一个可见顶点，可改进为启发式最优

        if best_target is None:
            # 无法通过顶点分割，退化：直接将多边形视为凸 (或进一步三角化)
            # 简易处理：返回原多边形 (ACD 允许非严格凸，但这里我们直接三角剖分)
            # 为了确保产出凸多边形，可以采用耳切法作为后备
            earClipper = EarClippingDecomposer()
            return earClipper.decompose(poly)

        # 切割多边形
        poly1, poly2 = self._split_polygon(poly, best_reflex_idx, best_target)

        # 递归分解两个孩子
        parts1 = self._acd_recursive(poly1, max_depth - 1)
        parts2 = self._acd_recursive(poly2, max_depth - 1)

        return parts1 + parts2

    # ------------------ 对外接口 ------------------
    def decompose(self, polygon: List[Tuple[float, float]]) -> List[List[Tuple[float, float]]]:
        """
        对输入多边形进行近似凸分解
        :param polygon: 顶点列表 (顺序可任意，无自交)
        :return: 凸多边形列表
        """
        if len(polygon) < 3:
            return [polygon]

        # 统一为 CCW 顺序
        if not self._is_ccw(polygon):
            poly = self._reverse(polygon)
        else:
            poly = polygon[:]

        # 递归分解 (设定最大深度避免极端情况)
        convex_parts = self._acd_recursive(poly, max_depth=20)

        # 过滤掉面积过小的退化多边形 (可选)
        result = []
        for part in convex_parts:
            if len(part) >= 3:
                result.append(part)
        return result


# ------------------ 数据读取（仅多边形）------------------
def read_data(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
    if not lines:
        return []
    first_line = lines[0].strip().split()
    point_counts = [int(num) for num in first_line]
    data_str = ' '.join(line.strip() for line in lines[1:])
    all_numbers = list(map(float, data_str.split()))
    polygons = []
    idx = 0
    for count in point_counts:
        points = []
        for _ in range(count):
            if idx + 1 >= len(all_numbers):
                break
            x = all_numbers[idx]
            y = all_numbers[idx + 1]
            points.append((x, y))
            idx += 2
        if points:
            polygons.append(points)
    return polygons


# ==================== 算法 3：快速近似凸分解 (FACD) ====================
class FastApproxConvexDecomposer(ConvexDecomposer):
    """
    快速近似凸分解 (Fast Approximate Convex Decomposition) 算法
    使用贪心策略 + 面积平衡启发式，在保持凸性的同时提升分解速度。
    每次选择最凹的顶点，并寻找可见顶点中使得两部分面积最平衡的切割线。
    """

    # ------------------ 静态几何工具 ------------------
    @staticmethod
    def _is_ccw(poly: List[Tuple[float, float]]) -> bool:
        area = 0.0
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            area += (x2 - x1) * (y2 + y1)
        return area < 0

    @staticmethod
    def _reverse(poly: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
        return poly[::-1]

    @staticmethod
    def _cross(o: Tuple[float, float], a: Tuple[float, float], b: Tuple[float, float]) -> float:
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    @staticmethod
    def _polygon_area(poly: List[Tuple[float, float]]) -> float:
        area = 0.0
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            area += (x1 * y2 - x2 * y1)
        return abs(area) * 0.5

    @staticmethod
    def _is_convex(poly: List[Tuple[float, float]]) -> bool:
        n = len(poly)
        if n < 3:
            return True
        ccw = FastApproxConvexDecomposer._is_ccw(poly)
        sign = 1 if ccw else -1
        for i in range(n):
            a = poly[i]
            b = poly[(i + 1) % n]
            c = poly[(i + 2) % n]
            cross = FastApproxConvexDecomposer._cross(a, b, c)
            if cross * sign < 0:
                return False
        return True

    @staticmethod
    def _is_reflex(poly: List[Tuple[float, float]], idx: int, ccw: bool) -> bool:
        n = len(poly)
        a = poly[(idx - 1) % n]
        b = poly[idx]
        c = poly[(idx + 1) % n]
        cross = FastApproxConvexDecomposer._cross(a, b, c)
        return (ccw and cross < 0) or (not ccw and cross > 0)

    @staticmethod
    def _point_inside_polygon(p: Tuple[float, float], poly: List[Tuple[float, float]]) -> bool:
        x, y = p
        inside = False
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            if ((y1 > y) != (y2 > y)) and (x < (x2 - x1) * (y - y1) / (y2 - y1) + x1):
                inside = not inside
        return inside

    @staticmethod
    def _segments_intersect(a1, a2, b1, b2) -> bool:
        def orient(p, q, r):
            val = (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
            if abs(val) < 1e-12:
                return 0
            return 1 if val > 0 else -1
        o1 = orient(a1, a2, b1)
        o2 = orient(a1, a2, b2)
        o3 = orient(b1, b2, a1)
        o4 = orient(b1, b2, a2)
        if o1 != o2 and o3 != o4:
            return True
        return False

    @staticmethod
    def _is_visible(poly: List[Tuple[float, float]], i: int, j: int) -> bool:
        """检查顶点 i 和 j 之间的线段是否完全位于多边形内部（不相邻）"""
        n = len(poly)
        if abs(i - j) % n <= 1:
            return False
        p1 = poly[i]
        p2 = poly[j]
        # 检查与所有非相邻边的相交
        for k in range(n):
            k_next = (k + 1) % n
            if k == i or k_next == i or k == j or k_next == j:
                continue
            q1 = poly[k]
            q2 = poly[k_next]
            if FastApproxConvexDecomposer._segments_intersect(p1, p2, q1, q2):
                return False
        # 检查中点是否在多边形内部
        mid = ((p1[0] + p2[0]) * 0.5, (p1[1] + p2[1]) * 0.5)
        return FastApproxConvexDecomposer._point_inside_polygon(mid, poly)

    @staticmethod
    def _split_polygon(poly: List[Tuple[float, float]], i: int, j: int) -> Tuple[
        List[Tuple[float, float]], List[Tuple[float, float]]]:
        """沿顶点 i->j 切割多边形，返回两个子多边形（均保持 CCW 方向）"""
        n = len(poly)
        if i > j:
            i, j = j, i
        # 子多边形1: i -> i+1 -> ... -> j
        poly1 = [poly[k % n] for k in range(i, j + 1)]
        # 子多边形2: j -> j+1 -> ... -> i
        poly2 = [poly[k % n] for k in range(j, i + n + 1)]
        # 调整为 CCW
        if not FastApproxConvexDecomposer._is_ccw(poly1):
            poly1 = poly1[::-1]
        if not FastApproxConvexDecomposer._is_ccw(poly2):
            poly2 = poly2[::-1]
        return poly1, poly2

    # ------------------ 核心启发式切割 ------------------
    def _best_cut(self, poly: List[Tuple[float, float]], reflex_idx: int) -> Tuple[Optional[int], float]:
        """
        对于给定的凹顶点 reflex_idx，在所有可见顶点中寻找最佳的切割目标，
        使得切割后两部分面积比（小面积/大面积）尽可能接近 1（平衡）。
        返回 (最佳顶点索引, 平衡得分) ，若无可见顶点则返回 (None, 0.0)
        """
        n = len(poly)
        total_area = self._polygon_area(poly)
        best_target = None
        best_balance = 0.0  # 范围 0..1，越大越好

        for candidate in range(n):
            if candidate == reflex_idx:
                continue
            if abs(candidate - reflex_idx) % n <= 1:
                continue  # 相邻顶点不可切割
            if not self._is_visible(poly, reflex_idx, candidate):
                continue

            # 切割后子多边形面积
            poly1, poly2 = self._split_polygon(poly, reflex_idx, candidate)
            area1 = self._polygon_area(poly1)
            area2 = self._polygon_area(poly2)

            # 如果某个子多边形退化（面积过小），跳过
            if area1 < 1e-8 or area2 < 1e-8:
                continue

            # 平衡得分 = min(area1, area2) / max(area1, area2)
            balance = min(area1, area2) / max(area1, area2)
            if balance > best_balance:
                best_balance = balance
                best_target = candidate

        return best_target, best_balance

    # ------------------ 递归分解 ------------------
    def _facd_recursive(self, poly: List[Tuple[float, float]], depth: int = 0, max_depth: int = 20) -> List[List[Tuple[float, float]]]:
        """
        递归执行 FACD 分解
        :param poly: 当前多边形（CCW 顺序）
        :param depth: 当前递归深度
        :param max_depth: 最大深度限制
        """
        if depth >= max_depth or len(poly) < 3:
            return [poly]

        # 若已经是凸多边形，直接返回
        if self._is_convex(poly):
            return [poly]

        n = len(poly)
        ccw = self._is_ccw(poly)

        # 找到一个凹顶点（选择第一个遇到的凹点，快速）
        reflex_idx = None
        for i in range(n):
            if self._is_reflex(poly, i, ccw):
                reflex_idx = i
                break

        # 如果没有凹顶点（理论上应凸），直接返回
        if reflex_idx is None:
            return [poly]

        # 寻找最佳切割目标
        target, _ = self._best_cut(poly, reflex_idx)
        if target is None:
            # 无有效切割线，退化：直接返回多边形（或可改为耳切保证凸性）
            # 使用后备凸分解（耳切法）
            ear_clipper = EarClippingDecomposer()
            return ear_clipper.decompose(poly)

        # 执行切割
        poly1, poly2 = self._split_polygon(poly, reflex_idx, target)

        # 递归分解两部分
        parts1 = self._facd_recursive(poly1, depth + 1, max_depth)
        parts2 = self._facd_recursive(poly2, depth + 1, max_depth)

        return parts1 + parts2

    # ------------------ 对外接口 ------------------
    def decompose(self, polygon: List[Tuple[float, float]]) -> List[List[Tuple[float, float]]]:
        """
        对输入多边形进行快速近似凸分解
        :param polygon: 顶点列表（简单多边形，无自交）
        :return: 凸多边形列表
        """
        if len(polygon) < 3:
            return [polygon]

        # 统一 CCW 顺序
        if not self._is_ccw(polygon):
            poly = self._reverse(polygon)
        else:
            poly = polygon[:]

        # 递归分解
        convex_parts = self._facd_recursive(poly, max_depth=20)

        # 过滤退化多边形
        result = [part for part in convex_parts if len(part) >= 3]
        return result


# ==================== 算法 4：Hertel-Mehlhorn 算法 ==========
class HertelMehlhornDecomposer(ConvexDecomposer):
    """
    基于 Hertel-Mehlhorn 算法的近似最小凸分解。
    修正了合并时的顶点查找问题，使用容差和更稳健的合并逻辑。
    """

    # ------------------ 几何辅助函数 ------------------
    @staticmethod
    def _is_ccw(poly: List[Tuple[float, float]]) -> bool:
        area = 0.0
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            area += (x2 - x1) * (y2 + y1)
        return area < 0

    @staticmethod
    def _reverse(poly: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
        return poly[::-1]

    @staticmethod
    def _is_convex_vertex(a: Tuple[float, float], b: Tuple[float, float], c: Tuple[float, float]) -> bool:
        cross = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
        return cross >= 0

    @staticmethod
    def _point_in_triangle(p: Tuple[float, float],
                           a: Tuple[float, float],
                           b: Tuple[float, float],
                           c: Tuple[float, float]) -> bool:
        def sign(p1, p2, p3):
            return (p1[0] - p3[0]) * (p2[1] - p3[1]) - (p2[0] - p3[0]) * (p1[1] - p3[1])
        d1 = sign(p, a, b)
        d2 = sign(p, b, c)
        d3 = sign(p, c, a)
        has_neg = (d1 < 0) or (d2 < 0) or (d3 < 0)
        has_pos = (d1 > 0) or (d2 > 0) or (d3 > 0)
        return not (has_neg and has_pos)

    @staticmethod
    def _is_polygon_convex(poly: List[Tuple[float, float]]) -> bool:
        n = len(poly)
        if n < 3:
            return True
        ccw = HertelMehlhornDecomposer._is_ccw(poly)
        sign = 1 if ccw else -1
        for i in range(n):
            a = poly[i]
            b = poly[(i + 1) % n]
            c = poly[(i + 2) % n]
            cross = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
            if cross * sign < 0:
                return False
        return True

    @staticmethod
    def _normalize_ccw(poly: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
        """确保多边形顶点顺序为逆时针"""
        if len(poly) < 3:
            return poly
        if not HertelMehlhornDecomposer._is_ccw(poly):
            return poly[::-1]
        return poly

    # ------------------ 耳切法三角剖分 ------------------
    def _ear_clip_triangles(self, poly: List[Tuple[float, float]]) -> List[List[Tuple[float, float]]]:
        vertices = list(poly)
        n = len(vertices)

        class Node:
            __slots__ = ('idx', 'prev', 'next')
            def __init__(self, idx):
                self.idx = idx
                self.prev = None
                self.next = None

        nodes = [Node(i) for i in range(n)]
        for i in range(n):
            nodes[i].prev = nodes[(i - 1) % n]
            nodes[i].next = nodes[(i + 1) % n]

        remaining = n
        triangles = []
        ear = nodes[0]
        while remaining > 3:
            found_ear = False
            for _ in range(remaining):
                a = ear.prev
                b = ear
                c = ear.next
                pa = vertices[a.idx]
                pb = vertices[b.idx]
                pc = vertices[c.idx]
                if self._is_convex_vertex(pa, pb, pc):
                    inside = False
                    cur = c.next
                    while cur != a:
                        pv = vertices[cur.idx]
                        if pv != pa and pv != pb and pv != pc:
                            if self._point_in_triangle(pv, pa, pb, pc):
                                inside = True
                                break
                        cur = cur.next
                    if not inside:
                        triangles.append([pa, pb, pc])
                        a.next = c
                        c.prev = a
                        remaining -= 1
                        ear = a
                        found_ear = True
                        break
                ear = ear.next
            if not found_ear:
                break
        if remaining == 3:
            a = ear
            b = ear.next
            c = ear.next.next
            triangles.append([vertices[a.idx], vertices[b.idx], vertices[c.idx]])
        return triangles

    # ------------------ 合并核心（修正版） ------------------
    @staticmethod
    def _find_vertex_index(poly: List[Tuple[float, float]], target: Tuple[float, float], tol: float = 1e-8) -> int:
        """在顶点列表中查找与 target 距离小于容差的顶点索引，若找不到返回 -1"""
        for i, v in enumerate(poly):
            if abs(v[0] - target[0]) < tol and abs(v[1] - target[1]) < tol:
                return i
        return -1

    @staticmethod
    def _polygon_from_two(poly1: List[Tuple[float, float]],
                          poly2: List[Tuple[float, float]],
                          shared_edge: Tuple[Tuple[float, float], Tuple[float, float]]) -> List[Tuple[float, float]]:
        """
        将两个共享边（对角线）的多边形合并为一个多边形（按顺序连接）。
        假设 poly1 和 poly2 均为逆时针，共享边为 shared_edge = (vA, vB)。
        返回合并后的多边形顶点列表（逆时针）。
        """
        vA, vB = shared_edge
        # 使用容差查找顶点索引
        i1_A = HertelMehlhornDecomposer._find_vertex_index(poly1, vA)
        i1_B = HertelMehlhornDecomposer._find_vertex_index(poly1, vB)
        i2_A = HertelMehlhornDecomposer._find_vertex_index(poly2, vA)
        i2_B = HertelMehlhornDecomposer._find_vertex_index(poly2, vB)

        # 如果任何一个端点未找到，则无法合并（理论不应发生，但容错返回原多边形）
        if any(idx == -1 for idx in (i1_A, i1_B, i2_A, i2_B)):
            return poly1[:]  # 安全回退

        n1 = len(poly1)
        # 提取 poly1 中从 vA 到 vB 的顶点序列（包含两端）
        if i1_A <= i1_B:
            part1 = poly1[i1_A:i1_B + 1]
        else:
            part1 = poly1[i1_A:] + poly1[:i1_B + 1]

        n2 = len(poly2)
        # 提取 poly2 中从 vB 到 vA 的顶点序列（包含两端）
        if i2_B <= i2_A:
            part2 = poly2[i2_B:i2_A + 1]
        else:
            part2 = poly2[i2_B:] + poly2[:i2_A + 1]

        # 合并：part1 包含 vA..vB，part2 包含 vB..vA，需要去掉重复的端点 vB 和 vA
        # 通常 part2[1:-1] 为中间部分
        if len(part2) >= 2:
            middle = part2[1:-1]  # 去除首尾（vB 和 vA）
        else:
            middle = []
        merged = part1 + middle

        # 去重（基于容差）
        unique = []
        for p in merged:
            found = False
            for q in unique:
                if abs(p[0] - q[0]) < 1e-8 and abs(p[1] - q[1]) < 1e-8:
                    found = True
                    break
            if not found:
                unique.append(p)

        # 确保多边形封闭且逆时针
        if len(unique) >= 3:
            result = HertelMehlhornDecomposer._normalize_ccw(unique)
            # 可选：检查多边形首尾是否重复，若不重复则添加首顶点（如果需要，但通常 result 已封闭）
            if abs(result[0][0] - result[-1][0]) > 1e-8 or abs(result[0][1] - result[-1][1]) > 1e-8:
                result.append(result[0])  # 强制封闭
            return result[:-1]  # 返回不重复首尾的列表
        else:
            return poly1[:]  # 退化回退

    # ------------------ 主算法 ------------------
    def decompose(self, polygon: List[Tuple[float, float]]) -> List[List[Tuple[float, float]]]:
        if len(polygon) < 3:
            return [polygon]

        # 统一为 CCW 顺序
        if not self._is_ccw(polygon):
            poly = self._reverse(polygon)
        else:
            poly = polygon[:]

        # 三角剖分
        triangles = self._ear_clip_triangles(poly)
        if not triangles:
            return [poly]

        # 构建邻接表（内部对角线 -> 三角形索引对）
        edge_to_triangles: Dict[Tuple[float, float, float, float], List[int]] = {}

        def normalize_edge(v1, v2):
            # 对坐标四舍五入提高精度
            if v1 < v2:
                return (round(v1[0], 10), round(v1[1], 10), round(v2[0], 10), round(v2[1], 10))
            else:
                return (round(v2[0], 10), round(v2[1], 10), round(v1[0], 10), round(v1[1], 10))

        for i, tri in enumerate(triangles):
            edges = [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])]
            for a, b in edges:
                key = normalize_edge(a, b)
                edge_to_triangles.setdefault(key, []).append(i)

        # 并查集初始化
        parent = list(range(len(triangles)))
        poly_vertices = [tri[:] for tri in triangles]  # 每个多边形当前顶点列表

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(x, y, shared_edge):
            rx, ry = find(x), find(y)
            if rx == ry:
                return False
            merged = self._polygon_from_two(poly_vertices[rx], poly_vertices[ry], shared_edge)
            if self._is_polygon_convex(merged):
                parent[ry] = rx
                poly_vertices[rx] = merged
                return True
            return False

        # 尝试合并每个内部对角线
        for edge_key, tri_ids in edge_to_triangles.items():
            if len(tri_ids) == 2:
                t1, t2 = tri_ids[0], tri_ids[1]
                # 提取共享边的两个端点
                x1, y1, x2, y2 = edge_key
                v1 = (x1, y1)
                v2 = (x2, y2)
                union(t1, t2, (v1, v2))

        # 收集最终凸多边形
        root_to_poly = {}
        for i in range(len(triangles)):
            r = find(i)
            if r not in root_to_poly:
                # 确保多边形是凸的（理论上已经保证）
                root_to_poly[r] = poly_vertices[r]

        result = [p for p in root_to_poly.values() if len(p) >= 3]
        return result




# ------------------ 可视化函数 ------------------
def plot_original(ax, polygons, title):
    """在子图上绘制原始多边形（多个可重叠）"""
    colors = plt.cm.tab10.colors
    for i, poly in enumerate(polygons):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        color = colors[i % len(colors)]
        ax.fill(xs, ys, alpha=0.3, edgecolor=color, linewidth=2)
        ax.plot(xs + [xs[0]], ys + [ys[0]], 'o-', color=color, markersize=4)
    ax.set_title(title)
    ax.set_aspect('equal')
    ax.grid(True)


def plot_decomposed(ax, convex_parts, title):
    """在子图上绘制单个多边形的凸分解结果"""
    colors = plt.cm.tab20.colors
    for i, poly in enumerate(convex_parts):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        color = colors[i % len(colors)]
        ax.fill(xs, ys, alpha=0.5, facecolor=color, edgecolor='black', linewidth=0.8)
    ax.set_title(title)
    ax.set_aspect('equal')
    ax.grid(True)


# ------------------ 主程序 ------------------
if __name__ == "__main__":
    # 1. 确定文件列表
    if len(sys.argv) > 1:
        filenames = sys.argv[1:]
    else:
        filenames = [f"./data/semifinal/practice_{i}.in" for i in range(0, 4)]

    num_files = len(filenames)
    if num_files == 0:
        print("没有输入文件")
        sys.exit(0)

    # 耳切分解
    decomposer = MergedAdaptiveGridDecomposer()

    # 3. 预先读取所有多边形，获取每个文件的多边形列表
    all_polygons = []  # 每个元素是一个文件的多边形列表
    for fname in filenames:
        try:
            polys = read_data(fname)
            all_polygons.append(polys)
            print(f"{fname}: {len(polys)} 个多边形")
        except Exception as e:
            print(f"读取 {fname} 失败: {e}")
            all_polygons.append([])

    # 4. 窗口一：原始多边形（单排）
    fig_orig, axs_orig = plt.subplots(1, num_files, figsize=(5 * num_files, 5))
    if num_files == 1:
        axs_orig = [axs_orig]  # 统一成 list
    for j, (fname, polys) in enumerate(zip(filenames, all_polygons)):
        ax = axs_orig[j]
        if polys:
            plot_original(ax, polys, f"{fname}\noriginal polygon")
        else:
            ax.set_title(f"{fname}\nno data")
            ax.axis('off')

    # 5. 窗口二：凸分解结果（同一文件的多边形上下排列）
    # 先确定所有文件的最大多边形数量，用于行数
    max_polys = max((len(polys) for polys in all_polygons), default=0)
    if max_polys == 0:
        print("没有有效多边形数据，退出。")
        sys.exit(0)

    fig_decomp, axs_decomp = plt.subplots(max_polys, num_files,
                                         figsize=(5 * num_files, 5 * max_polys))
    # 确保 axs_decomp 是二维数组 (行, 列)
    if max_polys == 1 and num_files == 1:
        axs_decomp = [[axs_decomp]]
    elif max_polys == 1:
        axs_decomp = [axs_decomp]  # 仅一行
    elif num_files == 1:
        axs_decomp = [[ax] for ax in axs_decomp]  # 一列转列表

    # 绘制分解结果
    for j, (fname, polys) in enumerate(zip(filenames, all_polygons)):
        for p_idx, poly in enumerate(polys):
            ax = axs_decomp[p_idx][j]
            parts = decomposer.decompose(poly)
            # 先绘制原始多边形
            # plot_original(ax, [poly], f"{fname}\npolygon{p_idx+1} (original)")
            # 再绘制凸分解结果
            plot_decomposed(ax, parts, f"{fname}\npolygons{p_idx+1} (decomposed to {len(parts)})")
        # 该文件多边形数少于 max_polys 时，隐藏多余的子图
        for p_idx in range(len(polys), max_polys):
            axs_decomp[p_idx][j].axis('off')

    plt.tight_layout()
    plt.show()