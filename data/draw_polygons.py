import sys
import matplotlib.pyplot as plt

def read_polygons(filename):
    """读取文件，返回多边形列表（每个多边形为(x,y)点列表）"""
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
    return polygons

def plot_polygons(polygons, title="Polygons"):
    """在当前的matplotlib图形上绘制多边形，返回figure对象"""
    fig = plt.figure()
    colors = plt.cm.tab10.colors
    
    for i, poly in enumerate(polygons):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        xs.append(poly[0][0])   # 闭合多边形
        ys.append(poly[0][1])
        
        color = colors[i % len(colors)]
        plt.plot(xs, ys, marker='o', color=color, linewidth=2, markersize=4,
                 label=f'Polygon {i+1}')
        plt.fill(xs, ys, color=color, alpha=0.2)
    
    plt.title(title)
    plt.xlabel("X")
    plt.ylabel("Y")
    plt.legend()
    plt.axis('equal')
    plt.grid(True)
    return fig

def process_file(filename):
    """处理单个文件，返回figure对象；出错时返回None"""
    try:
        polygons = read_polygons(filename)
        print(f"文件 {filename}: 读取到 {len(polygons)} 个多边形")
        for i, poly in enumerate(polygons):
            print(f"  多边形 {i+1}: {len(poly)} 个点")
        fig = plot_polygons(polygons, title=filename)
        return fig
    except Exception as e:
        print(f"处理文件 {filename} 时出错: {e}")
        return None

if __name__ == "__main__":
    # 确定要处理的文件列表
    if len(sys.argv) > 1:
        filenames = sys.argv[1:]          # 命令行参数作为文件名
    else:
        filenames = [f"practice_{i}.in" for i in range(1, 8)]   # 默认1~7
    
    figs = []
    for fname in filenames:
        fig = process_file(fname)
        if fig:
            figs.append(fig)
    
    if figs:
        plt.show()   # 显示所有图形窗口
    else:
        print("没有成功绘制任何文件。")