import os

# 可修改的阈值
THRESHOLD = 0.00005

# 处理 1 到 7 组数据
indices = range(1, 8)
output_dir = ".\data\difference"
os.makedirs(output_dir, exist_ok=True)

for i in indices:
    file1 = f"./data/practice_{i}.out"
    file2 = f"./data/practice_offical_{i}.out"
    output_file = os.path.join(output_dir, f"difference_{i}.txt")

    try:
        with open(file1, 'r') as f1:
            lines1 = f1.readlines()
        with open(file2, 'r') as f2:
            lines2 = f2.readlines()

        if not lines1 or not lines2:
            print(f"警告：文件 {file1} 或 {file2} 为空，跳过组 {i}")
            continue

        n1 = int(lines1[0].strip())
        n2 = int(lines2[0].strip())

        if n1 != n2:
            print(f"警告：文件 {file1} 和 {file2} 的点数不一致（{n1} vs {n2}），使用较小的点数")
            n = min(n1, n2)
        else:
            n = n1

        diffs = []
        for j in range(n):
            parts1 = lines1[j + 1].strip().split()
            parts2 = lines2[j + 1].strip().split()
            if len(parts1) < 2 or len(parts2) < 2:
                print(f"警告：第 {j+1} 行坐标格式错误，跳过该行")
                continue
            x1, y1 = map(float, parts1[:2])
            x2, y2 = map(float, parts2[:2])
            diff_x = x1 - x2
            diff_y = y1 - y2
            diffs.append((diff_x, diff_y))

        with open(output_file, 'w') as out:
            out.write(f"{len(diffs)}\n")
            for dx, dy in diffs:
                line = f"{dx:.5f} {dy:.5f}"
                # 若 x 或 y 差值绝对值超过阈值，添加标记
                if abs(dx) > THRESHOLD or abs(dy) > THRESHOLD:
                    line += " *************"
                out.write(line + "\n")

        print(f"已处理组 {i}，输出到 {output_file}")

    except FileNotFoundError as e:
        print(f"错误：{e}，跳过组 {i}")
    except ValueError as e:
        print(f"错误：解析数字失败，组 {i} 文件格式可能不正确：{e}")
    except Exception as e:
        print(f"未知错误处理组 {i}：{e}")