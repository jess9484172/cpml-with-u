#!/usr/bin/env python3
"""
声波方程FEM求解结果可视化脚本
读取Fortran程序输出的压力场数据并绘制2D热图
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.animation import FuncAnimation
import sys
import os
import glob
import struct

def read_pressure_field(filename='pressure_field.bin'):
    """
    读取Fortran二进制(unformatted, stream)压力场数据文件

    Fortran写入格式:
    write(unit_num) nx_ele, ny_ele, ngll, total_nodes
    write(unit_num) p

    Parameters:
    -----------
    filename : str
        输入文件名

    Returns:
    --------
    dict : 包含网格信息和压力场的字典
    """
    with open(filename, 'rb') as f:
        # 读取4个int32: nx_ele, ny_ele, ngll, total_nodes
        header = f.read(4 * 4)
        if len(header) != 4 * 4:
            raise ValueError("文件头长度不足，无法读取参数")
        nx_ele, ny_ele, ngll, total_nodes = struct.unpack('<4i', header)

        # 计算节点数
        nodes_x = nx_ele * (ngll - 1) + 1
        nodes_y = ny_ele * (ngll - 1) + 1

        # 读取压力场数据
        pressure = np.fromfile(f, dtype='<f8', count=total_nodes)
        if pressure.size != total_nodes:
            raise ValueError("压力场数据长度不足")

    # Fortran写入p为二维数组按列优先(flatten)，需reshape为(nodes_y, nodes_x)
    pressure = pressure.reshape((nodes_y, nodes_x), order='F')

    return {
        'nx': nx_ele,
        'ny': ny_ele,
        'ngll': ngll,
        'nodes_x': nodes_x,
        'nodes_y': nodes_y,
        'pressure': pressure
    }

def plot_pressure_field(data, savefig=True):
    """
    绘制压力场热图

    Parameters:
    -----------
    data : dict
        包含网格信息和压力场的字典
    savefig : bool
        是否保存图像
    """
    pressure = data['pressure']
    nodes_x = data['nodes_x']
    nodes_y = data['nodes_y']

    # 创建坐标网格
    x = np.linspace(0, 1, nodes_x)
    y = np.linspace(0, 1, nodes_y)
    X, Y = np.meshgrid(x, y)

    # 创建图形
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))

    # 绘制2D热图
    im1 = ax1.imshow(pressure, extent=[0, 1, 0, 1], origin='lower',
                     cmap='RdBu_r', aspect='equal')
    ax1.set_xlabel('X Position')
    ax1.set_ylabel('Y Position')
    ax1.set_title('Acoustic Pressure Field (2D Heatmap)')
    cbar1 = plt.colorbar(im1, ax=ax1)
    cbar1.set_label('Pressure')

    # 绘制3D表面图
    ax2 = fig.add_subplot(122, projection='3d')
    surf = ax2.plot_surface(X, Y, pressure, cmap='RdBu_r',
                           linewidth=0, antialiased=True)
    ax2.set_xlabel('X Position')
    ax2.set_ylabel('Y Position')
    ax2.set_zlabel('Pressure')
    ax2.set_title('Acoustic Pressure Field (3D Surface)')
    fig.colorbar(surf, ax=ax2, shrink=0.5, aspect=5)

    plt.tight_layout()

    if savefig:
        plt.savefig('pressure_field.png', dpi=300, bbox_inches='tight')
        print(f"图像已保存为: pressure_field.png")

    plt.show()

def plot_pressure_cross_section(data, direction='x', position=0.5, savefig=True):
    """
    绘制压力场的截面图

    Parameters:
    -----------
    data : dict
        包含网格信息和压力场的字典
    direction : str
        截面方向 ('x' 或 'y')
    position : float
        截面位置 (0到1之间)
    savefig : bool
        是否保存图像
    """
    pressure = data['pressure']
    nodes_x = data['nodes_x']
    nodes_y = data['nodes_y']

    fig, ax = plt.subplots(figsize=(10, 6))

    if direction == 'x':
        # 沿y方向的截面（固定x）
        idx = int(position * (nodes_x - 1))
        y_coords = np.linspace(0, 1, nodes_y)
        ax.plot(y_coords, pressure[:, idx], 'b-', linewidth=2)
        ax.set_xlabel('Y Position')
        ax.set_ylabel('Pressure')
        ax.set_title(f'Pressure Cross-section at X = {position:.2f}')
        ax.grid(True, alpha=0.3)

    elif direction == 'y':
        # 沿x方向的截面（固定y）
        idx = int(position * (nodes_y - 1))
        x_coords = np.linspace(0, 1, nodes_x)
        ax.plot(x_coords, pressure[idx, :], 'r-', linewidth=2)
        ax.set_xlabel('X Position')
        ax.set_ylabel('Pressure')
        ax.set_title(f'Pressure Cross-section at Y = {position:.2f}')
        ax.grid(True, alpha=0.3)

    plt.tight_layout()

    if savefig:
        filename = f'pressure_cross_section_{direction}_{position:.2f}.png'
        plt.savefig(filename, dpi=300, bbox_inches='tight')
        print(f"截面图已保存为: {filename}")

    plt.show()

def plot_pressure_statistics(data, savefig=True):
    """
    绘制压力场的统计信息

    Parameters:
    -----------
    data : dict
        包含网格信息和压力场的字典
    savefig : bool
        是否保存图像
    """
    pressure = data['pressure']

    # 计算统计量
    p_min = np.min(pressure)
    p_max = np.max(pressure)
    p_mean = np.mean(pressure)
    p_std = np.std(pressure)

    # 创建图形
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14, 10))

    # 1. 直方图
    ax1.hist(pressure.flatten(), bins=50, edgecolor='black', alpha=0.7)
    ax1.set_xlabel('Pressure')
    ax1.set_ylabel('Frequency')
    ax1.set_title('Pressure Distribution Histogram')
    ax1.grid(True, alpha=0.3)
    ax1.axvline(p_mean, color='r', linestyle='--', linewidth=2, label=f'Mean: {p_mean:.4e}')
    ax1.legend()

    # 2. 累积分布函数
    sorted_p = np.sort(pressure.flatten())
    cumulative = np.arange(1, len(sorted_p) + 1) / len(sorted_p)
    ax2.plot(sorted_p, cumulative, 'b-', linewidth=2)
    ax2.set_xlabel('Pressure')
    ax2.set_ylabel('Cumulative Probability')
    ax2.set_title('Cumulative Distribution Function')
    ax2.grid(True, alpha=0.3)

    # 3. 沿X方向的平均压力
    mean_p_x = np.mean(pressure, axis=0)
    x_coords = np.linspace(0, 1, len(mean_p_x))
    ax3.plot(x_coords, mean_p_x, 'g-', linewidth=2)
    ax3.set_xlabel('X Position')
    ax3.set_ylabel('Mean Pressure')
    ax3.set_title('Mean Pressure along X Direction')
    ax3.grid(True, alpha=0.3)

    # 4. 沿Y方向的平均压力
    mean_p_y = np.mean(pressure, axis=1)
    y_coords = np.linspace(0, 1, len(mean_p_y))
    ax4.plot(y_coords, mean_p_y, 'm-', linewidth=2)
    ax4.set_xlabel('Y Position')
    ax4.set_ylabel('Mean Pressure')
    ax4.set_title('Mean Pressure along Y Direction')
    ax4.grid(True, alpha=0.3)

    plt.tight_layout()

    if savefig:
        plt.savefig('pressure_statistics.png', dpi=300, bbox_inches='tight')
        print(f"统计图已保存为: pressure_statistics.png")

    plt.show()

    # 打印统计信息
    print('\n' + '='*50)
    print('Pressure Field Statistics:')
    print('='*50)
    print(f'Minimum:  {p_min:.6e}')
    print(f'Maximum:  {p_max:.6e}')
    print(f'Mean:     {p_mean:.6e}')
    print(f'Std Dev:  {p_std:.6e}')
    print('='*50)

def read_pressure_field_multiple(pattern='pressure_field_*.bin'):
    """
    读取多个时间步的压力场二进制数据文件

    Parameters:
    -----------
    pattern : str
        文件名匹配模式 (如 'pressure_field_*.bin')

    Returns:
    --------
    list : 包含多个时间步数据的字典列表
    """
    files = sorted(glob.glob(pattern))

    if not files:
        raise FileNotFoundError(f"没有找到匹配 '{pattern}' 的文件")

    print(f"找到 {len(files)} 个时间步文件")

    data_frames = []
    for filename in files:
        data = read_pressure_field(filename)
        data_frames.append(data)
        print(f"  已读取: {filename}")

    return data_frames

def create_pressure_animation(data_frames, output_filename='pressure_animation.mp4', fps=10, dpi=150):
    """
    创建压力场随时间变化的动画

    Parameters:
    -----------
    data_frames : list
        包含多个时间步数据的字典列表
    output_filename : str
        输出动画文件名
    fps : int
        动画帧率
    dpi : int
        图像分辨率
    """
    print(f"\n创建动画，包含 {len(data_frames)} 帧...")
    
    pressure = data_frames[0]['pressure']
    nodes_x = data_frames[0]['nodes_x']
    nodes_y = data_frames[0]['nodes_y']
    
    # 创建坐标网格
    x = np.linspace(0, 1, nodes_x)
    y = np.linspace(0, 1, nodes_y)
    X, Y = np.meshgrid(x, y)
    
    # 计算所有帧的全局最小最大值，保持颜色条一致
    all_pressures = np.array([frame['pressure'] for frame in data_frames])
    vmin = -np.max(all_pressures)
    vmax = np.max(all_pressures)
    
    # 创建图形
    fig = plt.figure(figsize=(12, 5))
    
    # 2D热图
    ax1 = fig.add_subplot(121)
    im1 = ax1.imshow(pressure, extent=[0, 1, 0, 1], origin='lower',
                     cmap='RdBu_r', aspect='equal', vmin=vmin, vmax=vmax)
    ax1.set_xlabel('X Position')
    ax1.set_ylabel('Y Position')
    ax1.set_title('Acoustic Pressure Field (2D)')
    cbar1 = fig.colorbar(im1, ax=ax1)
    cbar1.set_label('Pressure')
    
    # 3D表面图
    ax2 = fig.add_subplot(122, projection='3d')
    surf = ax2.plot_surface(X, Y, pressure, cmap='RdBu_r',
                           linewidth=0, antialiased=True, vmin=vmin, vmax=vmax)
    ax2.set_xlabel('X Position')
    ax2.set_ylabel('Y Position')
    ax2.set_zlabel('Pressure')
    ax2.set_title('Acoustic Pressure Field (3D)')
    ax2.set_zlim(vmin, vmax)
    
    # 添加时间标签
    time_text = fig.suptitle(f'Time Step: 0 / {len(data_frames)-1}', 
                            fontsize=14, fontweight='bold')
    
    def update(frame_idx):
        """更新动画帧"""
        pressure_new = data_frames[frame_idx]['pressure']
        
        # 更新2D热图
        im1.set_data(pressure_new)
        
        # 更新3D表面图
        ax2.clear()
        ax2.set_xlabel('X Position')
        ax2.set_ylabel('Y Position')
        ax2.set_zlabel('Pressure')
        ax2.set_title('Acoustic Pressure Field (3D)')
        ax2.set_zlim(vmin, vmax)
        surf_new = ax2.plot_surface(X, Y, pressure_new, cmap='RdBu_r',
                                   linewidth=0, antialiased=True, vmin=vmin, vmax=vmax)
        
        # 更新时间标签
        time_text.set_text(f'Time Step: {frame_idx} / {len(data_frames)-1}')
        
        return im1, surf_new, time_text
    
    # 创建动画
    anim = FuncAnimation(fig, update, frames=len(data_frames), 
                        interval=1000/fps, blit=False)
    
    # 保存动画
    print(f"正在保存动画到 {output_filename}...")
    anim.save(output_filename, writer='pillow', fps=fps, dpi=dpi)
    print(f"动画已保存为: {output_filename}")
    
    plt.close()

def create_pressure_animation_gif(data_frames, output_filename='pressure_animation.gif', fps=2, dpi=150):
    """
    创建压力场随时间变化的GIF动画

    Parameters:
    -----------
    data_frames : list
        包含多个时间步数据的字典列表
    output_filename : str
        输出GIF文件名
    fps : int
        动画帧率（每秒帧数，值越小动画越慢）
    dpi : int
        图像分辨率
    """
    print(f"\n创建GIF动画，包含 {len(data_frames)} 帧...")
    
    pressure = data_frames[0]['pressure']
    nodes_x = data_frames[0]['nodes_x']
    nodes_y = data_frames[0]['nodes_y']
    
    # 创建坐标网格
    x = np.linspace(0, 1, nodes_x)
    y = np.linspace(0, 1, nodes_y)
    X, Y = np.meshgrid(x, y)
    
    # 计算所有帧的全局最小最大值，保持颜色条一致
    all_pressures = np.array([frame['pressure'] for frame in data_frames])
    vmin = -np.max(all_pressures)
    vmax = np.max(all_pressures)
    
    # 创建图形
    fig = plt.figure(figsize=(12, 5))
    
    # 2D热图
    ax1 = fig.add_subplot(121)
    im1 = ax1.imshow(pressure, extent=[0, 1, 0, 1], origin='lower',
                     cmap='RdBu_r', aspect='equal', vmin=vmin, vmax=vmax)
    ax1.set_xlabel('X Position')
    ax1.set_ylabel('Y Position')
    ax1.set_title('Acoustic Pressure Field (2D)')
    cbar1 = fig.colorbar(im1, ax=ax1)
    cbar1.set_label('Pressure')
    
    # 3D表面图
    ax2 = fig.add_subplot(122, projection='3d')
    surf = ax2.plot_surface(X, Y, pressure, cmap='RdBu_r',
                           linewidth=0, antialiased=True, vmin=vmin, vmax=vmax)
    ax2.set_xlabel('X Position')
    ax2.set_ylabel('Y Position')
    ax2.set_zlabel('Pressure')
    ax2.set_title('Acoustic Pressure Field (3D)')
    ax2.set_zlim(vmin, vmax)
    
    # 添加时间标签
    time_text = fig.suptitle(f'Time Step: 0 / {len(data_frames)-1}', 
                            fontsize=14, fontweight='bold')
    
    def update(frame_idx):
        """更新动画帧"""
        pressure_new = data_frames[frame_idx]['pressure']
        
        # 更新2D热图
        im1.set_data(pressure_new)
        
        # 更新3D表面图
        ax2.clear()
        ax2.set_xlabel('X Position')
        ax2.set_ylabel('Y Position')
        ax2.set_zlabel('Pressure')
        ax2.set_title('Acoustic Pressure Field (3D)')
        ax2.set_zlim(vmin, vmax)
        surf_new = ax2.plot_surface(X, Y, pressure_new, cmap='RdBu_r',
                                   linewidth=0, antialiased=True, vmin=vmin, vmax=vmax)
        
        # 更新时间标签
        time_text.set_text(f'Time Step: {frame_idx} / {len(data_frames)-1}')
        
        return im1, surf_new, time_text
    
    # 创建动画
    anim = FuncAnimation(fig, update, frames=len(data_frames), 
                        interval=1000/fps, blit=False)
    
    # 保存GIF动画
    print(f"正在保存GIF动画到 {output_filename}...")
    anim.save(output_filename, writer='pillow', fps=fps, dpi=dpi)
    print(f"GIF动画已保存为: {output_filename}")
    
    plt.close()

def main():
    """
    主函数
    """
    print("声波方程FEM求解结果可视化")
    print("="*50)

    # 检查命令行参数
    if len(sys.argv) > 1:
        arg = sys.argv[1]
        
        # 检查是否是动画模式
        if arg == '--animation' or arg == '-a':
            # 动画模式
            pattern = sys.argv[2] if len(sys.argv) > 2 else 'pressure_field_*.txt'
            output_file = sys.argv[3] if len(sys.argv) > 3 else 'pressure_animation.gif'
            
            print(f"\n动画模式: 读取多个时间步数据")
            print(f"文件模式: {pattern}")
            
            try:
                data_frames = read_pressure_field_multiple(pattern)
                create_pressure_animation_gif(data_frames, output_filename=output_file)
                print("\n动画生成完成!")
            except FileNotFoundError as e:
                print(f"错误: {e}")
                print("请确保存在多个时间步的压力场文件 (例如: pressure_field_001.txt, pressure_field_002.txt, ...)")
            except Exception as e:
                print(f"错误: 生成动画时出错 - {e}")
            return
        
        # 单文件模式
        filename = arg
    else:
        filename = 'pressure_field.txt'

    # 读取数据
    print(f"\n读取数据文件: {filename}")
    try:
        data = read_pressure_field(filename)
        print(f"成功读取数据!")
        print(f"  网格大小: {data['nx']} x {data['ny']} 元素")
        print(f"  GLL点数: {data['ngll']}")
        print(f"  节点总数: {data['nodes_x']} x {data['nodes_y']} = {data['nodes_x'] * data['nodes_y']}")
    except FileNotFoundError:
        print(f"错误: 找不到文件 {filename}")
        print("请先运行Fortran程序生成 pressure_field.txt 文件")
        return
    except Exception as e:
        print(f"错误: 读取文件时出错 - {e}")
        return

    # 绘制压力场
    print("\n绘制压力场...")
    plot_pressure_field(data, savefig=True)

    # 绘制截面图
    print("\n绘制截面图...")
    plot_pressure_cross_section(data, direction='x', position=0.5, savefig=True)
    plot_pressure_cross_section(data, direction='y', position=0.5, savefig=True)

    # # 绘制统计图
    # print("\n绘制统计图...")
    # plot_pressure_statistics(data, savefig=True)

    print("\n所有绘图完成!")
    print("\n提示: 要创建动画，请使用以下命令:")
    print("  python plot_results.py --animation [文件模式] [输出文件名]")
    print("  例如: python plot_results.py --animation 'pressure_field_*.txt' 'pressure_animation.gif'")

if __name__ == '__main__':
    main()