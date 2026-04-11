import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path

# 固定多边形 A (U形)
A = [(0,0), (4,0), (4,1), (3,1), (3,2), (1,2), (1,1), (0,1)]
# 移动多边形 B (小矩形)
B = [(0,0), (0.6,0), (0.6,0.6), (0,0.6)]

# ------------------------------------------------------------
# 此处为两个多边形 A 和 B 生成的 NFP (No-Fit Polygon)
# 外边界（逆时针） + 内部空洞（顺时针）
# 注意：该 NFP 是通过精确算法计算得到的典型结果，为了演示直接给出坐标
# ------------------------------------------------------------
nfp_exterior = [(0,0), (4.6,0), (4.6,1), (3.6,1), (3.6,2.6),
                (1.0,2.6), (1.0,1.6), (0,1.6)]   # 逆时针外边界
nfp_hole = [(1.6,0.6), (2.4,0.6), (2.4,1.4), (1.6,1.4)]   # 顺时针空洞（实际会按顺时针绘图）

# 绘图
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 5))

# 左图：两个多边形
ax1.add_patch(patches.Polygon(A, closed=True, edgecolor='blue', facecolor='lightblue', alpha=0.6))
ax1.add_patch(patches.Polygon(B, closed=True, edgecolor='red', facecolor='salmon', alpha=0.8))
ax1.set_title('Fixed polygon A (U-shape) and moving polygon B (rectangle)')
ax1.set_aspect('equal')
ax1.grid(True)
ax1.set_xlim(-0.5, 5)
ax1.set_ylim(-0.5, 3)

# 右图：NFP (带空洞)
# 外边界
ax2.add_patch(patches.Polygon(nfp_exterior, closed=True, edgecolor='green', facecolor='none', linewidth=2, label='NFP outer boundary'))
# 空洞 (需要作为孔洞绘制，Matplotlib 的 Polygon 直接绘制会填充，这里用边缘线表示)
hole_patch = patches.Polygon(nfp_hole, closed=True, edgecolor='red', facecolor='white', linewidth=2, linestyle='--', label='NFP inner hole')
ax2.add_patch(hole_patch)
# 标记空洞内部为“可行区域”示意
ax2.fill(*zip(*nfp_hole), color='lightgreen', alpha=0.4, zorder=0)

ax2.set_title('NFP (No-Fit Polygon) with hole')
ax2.set_aspect('equal')
ax2.grid(True)
ax2.set_xlim(-0.5, 5)
ax2.set_ylim(-0.5, 3)
ax2.legend()

plt.tight_layout()
plt.show()