#!/bin/bash

# Fortran 编译和运行脚本
# 用法: ./build_and_run.sh [选项] <源文件或模块文件>
# 选项:
#   -c, --compile    仅编译，不运行
#   -r, --run        仅运行已编译的程序
#   -m, --modules    编译模块文件
#   -h, --help       显示帮助信息
#   -o, --output     指定输出文件名
#   -f, --flags      指定编译器标志 (默认: -g -O2 -Wall)
#   --clean          清理编译生成的文件

# 默认设置
COMPILER="gfortran"
COMPILE_FLAGS="-g -O3 -std=f2008 -fcheck=all"
MODULE_DIR="modules"
OBJECT_DIR="obj"
EXECUTABLE_NAME="program"

# 解析命令行参数
COMPILE_ONLY=false
RUN_ONLY=false
COMPILE_MODULES=false
CLEAN_ONLY=false
OUTPUT_SPECIFIED=false
HELP_REQUESTED=false

# 创建必要的目录
mkdir -p $MODULE_DIR $OBJECT_DIR

# 显示帮助信息
show_help() {
    echo "Fortran 编译和运行脚本"
    echo ""
    echo "用法: $0 [选项] <源文件或模块文件>"
    echo ""
    echo "选项:"
    echo "  -c, --compile    仅编译，不运行"
    echo "  -r, --run        仅运行已编译的程序"
    echo "  -m, --modules    编译模块文件"
    echo "  -h, --help       显示帮助信息"
    echo "  -o, --output     指定输出文件名"
    echo "  -f, --flags      指定编译器标志 (默认: -g -O2 -Wall)"
    echo "  --clean          清理编译生成的文件"
    echo ""
    echo "示例:"
    echo "  $0 main.f90                    # 编译并运行 main.f90"
    echo "  $0 -c main.f90                 # 仅编译 main.f90"
    echo "  $0 -m mod_*.f90                # 编译所有模块文件"
    echo "  $0 -o myprog main.f90          # 编译并生成 myprog 可执行文件"
    echo "  $0 -f \"-O3 -fbounds-check\" main.f90  # 使用自定义编译标志"
    echo "  $0 --clean                     # 清理编译生成的文件"
}

# 清理函数
clean_files() {
    echo "清理编译生成的文件..."
    rm -f *.o *.mod *.exe $EXECUTABLE_NAME
    rm -rf $MODULE_DIR $OBJECT_DIR
    echo "清理完成。"
}

# 编译模块函数
compile_modules() {
    local module_files=("$@")
    echo "编译模块文件..."
    
    for module_file in "${module_files[@]}"; do
        if [[ ! -f "$module_file" ]]; then
            echo "错误: 模块文件 $module_file 不存在"
            return 1
        fi
        
        echo "编译模块: $module_file"
        $COMPILER $COMPILE_FLAGS -c "$module_file" -J $MODULE_DIR -o $OBJECT_DIR/$(basename "$module_file" .f90).o
        
        if [[ $? -ne 0 ]]; then
            echo "错误: 模块 $module_file 编译失败"
            return 1
        fi
    done
    
    echo "所有模块编译完成。"
}

# 编译主程序函数
compile_program() {
    local source_file="$1"
    local object_files=($(find $OBJECT_DIR -name "*.o" 2>/dev/null))
    
    echo "编译主程序: $source_file"
    
    if [[ ! -f "$source_file" ]]; then
        echo "错误: 源文件 $source_file 不存在"
        return 1
    fi
    
    # 构建编译命令
    local compile_cmd="$COMPILER $COMPILE_FLAGS"
    
    # 添加模块路径
    if [[ -d "$MODULE_DIR" ]]; then
        compile_cmd="$compile_cmd -I $MODULE_DIR"
    fi
    
    # 添加目标文件
    for obj in "${object_files[@]}"; do
        compile_cmd="$compile_cmd $obj"
    done
    
    # 添加源文件和输出选项
    compile_cmd="$compile_cmd $source_file -o $EXECUTABLE_NAME"
    
    echo "执行编译命令: $compile_cmd"
    eval $compile_cmd
    
    if [[ $? -ne 0 ]]; then
        echo "错误: 程序编译失败"
        return 1
    fi
    
    echo "编译成功: $EXECUTABLE_NAME"
}

# 运行程序函数
run_program() {
    if [[ ! -f "$EXECUTABLE_NAME" ]]; then
        echo "错误: 可执行文件 $EXECUTABLE_NAME 不存在"
        return 1
    fi
    
    echo "运行程序: $EXECUTABLE_NAME"
    echo "----------------------------------------"
    ./$EXECUTABLE_NAME
    echo "----------------------------------------"
    echo "程序运行完成。"
}

# 主函数
main() {
    # 如果没有参数，显示帮助
    if [[ $# -eq 0 ]]; then
        show_help
        return 0
    fi
    
    # 解析命令行参数
    while [[ $# -gt 0 ]]; do
        case $1 in
            -c|--compile)
                COMPILE_ONLY=true
                shift
                ;;
            -r|--run)
                RUN_ONLY=true
                shift
                ;;
            -m|--modules)
                COMPILE_MODULES=true
                shift
                ;;
            -h|--help)
                HELP_REQUESTED=true
                shift
                ;;
            -o|--output)
                OUTPUT_SPECIFIED=true
                EXECUTABLE_NAME="$2"
                shift 2
                ;;
            -f|--flags)
                COMPILE_FLAGS="$2"
                shift 2
                ;;
            --clean)
                CLEAN_ONLY=true
                shift
                ;;
            -*)
                echo "错误: 未知选项 $1"
                show_help
                return 1
                ;;
            *)
                # 剩余参数作为源文件
                break
                ;;
        esac
    done
    
    # 显示帮助信息
    if [[ "$HELP_REQUESTED" == true ]]; then
        show_help
        return 0
    fi
    
    # 清理文件
    if [[ "$CLEAN_ONLY" == true ]]; then
        clean_files
        return 0
    fi
    
    # 仅运行模式
    if [[ "$RUN_ONLY" == true ]]; then
        run_program
        return $?
    fi
    
    # 处理剩余参数作为文件
    if [[ $# -eq 0 ]]; then
        echo "错误: 请提供源文件或模块文件"
        show_help
        return 1
    fi
    
    local files=("$@")
    local module_files=()
    local source_files=()
    
    # 分类文件
    for file in "${files[@]}"; do
        if [[ "$file" == mod_*.f90 ]]; then
            module_files+=("$file")
        else
            source_files+=("$file")
        fi
    done
    
    # 编译模块
    if [[ "$COMPILE_MODULES" == true ]] || [[ ${#module_files[@]} -gt 0 ]]; then
        if [[ ${#module_files[@]} -eq 0 ]]; then
            # 如果指定了 -m 但没有提供模块文件，查找所有模块文件
            module_files=(mod_*.f90)
        fi
        compile_modules "${module_files[@]}"
        if [[ $? -ne 0 ]]; then
            return 1
        fi
    fi
    
    # 编译主程序
    if [[ ${#source_files[@]} -gt 0 ]]; then
        for source_file in "${source_files[@]}"; do
            compile_program "$source_file"
            if [[ $? -ne 0 ]]; then
                return 1
            fi
            
            # 如果不是仅编译模式，运行程序
            if [[ "$COMPILE_ONLY" != true ]]; then
                run_program
                if [[ $? -ne 0 ]]; then
                    return 1
                fi
            fi
        done
    fi
    
    echo "所有操作完成。"
}

# 执行主函数
main "$@"