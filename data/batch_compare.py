import os
import sys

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

def main():
    print("="*71)
    print(f"{'测试用例':<8} | {'准确率':<6} | {'官方耗时 (ns)':<11} | {'你的耗时 (ns)':<11} | {'速度对比':<5}")
    print("-" * 71)

    EPS = 1e-5 # 允许的浮点数误差
    total_cases = 7
    all_correct = True

    for i in range(1, total_cases + 1):
        truth_file = f".\data\practice_offical_{i}.out"  # 官方基准
        fast_file = f".\data\practice_{i}.out"   # 你的算法结果
        
        test_name = f"practice_{i}"

        # 解析两个文件
        truth_vectors, truth_time = parse_output(truth_file)
        fast_vectors, fast_time = parse_output(fast_file)

        # 检查文件是否存在且有数据
        if truth_vectors is None or fast_vectors is None:
            print(f"{test_name:<12} | {'[文件缺失]':<10} | {'-':<15} | {'-':<15} | {'-':<10}")
            all_correct = False
            continue
            
        compare_count = min(len(truth_vectors), len(fast_vectors))
        if compare_count == 0:
            print(f"{test_name:<12} | {'[数据为空]':<10} | {'-':<15} | {'-':<15} | {'-':<10}")
            all_correct = False
            continue

        # 逐行比对
        correct = 0
        for j in range(compare_count):
            tx, ty = truth_vectors[j]
            fx, fy = fast_vectors[j]
            if abs(tx - fx) <= EPS and abs(ty - fy) <= EPS:
                correct += 1

        match_rate = (correct / compare_count) * 100
        if match_rate < 100.0:
            all_correct = False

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
        print(f"{test_name:<12} | {match_rate:>8.2f}% | {t_str1:>15} | {t_str2:>15} | {speedup:<10}")

    print("="*71)
    if all_correct:
        print("🎉 恭喜！所有 7 个测试用例准确率均为 100%！算法逻辑完美无瑕！")
    else:
        print("⚠️ 注意：有部分测试用例准确率未达到 100%，或者文件缺失。")

if __name__ == "__main__":
    main()
