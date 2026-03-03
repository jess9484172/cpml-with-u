module mod_source
implicit none

contains
! 给定坐标计算所属单元编号, 输入初始网格坐标列表和单元列表
subroutine search_for_source_element(x, y, dx, dy, coor, ele, node_order, ele_num)
    use mod_mesh
    real(8), intent(in) :: x, y, dx, dy
    real(8), intent(in) :: coor(:,:)
    integer, intent(in) :: ele(:,:)
    integer, intent(in) :: node_order(:)
    integer, intent(out) :: ele_num
    integer :: i, j, k, m, num_elements
    logical :: found, all_nodes_in_range
    
    num_elements = size(ele, 1)
    
    ! 第一步，二分法查找坐标的节点编号
    found = .false.
    call binary_search_node(x, y, dx, dy, coor, node_order, found, i)
    
    ! 第二步，根据节点编号找到其所属的所有单元编号
    ele_num = -1
    do j = 1, num_elements
        do k = 1, size(ele, 2)
            if (ele(j, k) == i) then
                ! 检查该单元内所有节点与给定坐标的距离是否都小于(dx, dy)
                all_nodes_in_range = .true.
                
                do m = 1, size(ele, 2)
                    if (abs(coor(ele(j, m), 1) - x) > dx .or. abs(coor(ele(j, m), 2) - y) > dy) then
                        all_nodes_in_range = .false.
                        exit  ! 发现不满足条件的节点，跳出节点检查循环
                    end if
                end do
                
                ! 如果单元内所有节点都满足条件，则记录单元编号并退出
                if (all_nodes_in_range) then
                    ele_num = j
                    return
                end if
                ! 如果有节点不满足条件，直接处理下一个单元
                exit  ! 跳出内层循环，处理下一个单元
            end if
        end do
    end do
    
end subroutine

! 二分法查找节点
subroutine binary_search_node(x, y, dx, dy, coor, node_order, found, node_idx)
    real(8), intent(in) :: x, y, dx, dy
    real(8), intent(in) :: coor(:,:)
    integer, intent(in) :: node_order(:)
    logical, intent(out) :: found
    integer, intent(out) :: node_idx
    integer :: left, right, mid, i
    real(8) :: tol = 1.0d-10
    
    left = 1
    right = size(node_order)
    found = .false.
    
    ! 先用二分法找到x坐标接近的区域
    do while (left <= right)
        mid = (left + right) / 2
        
        if (coor(node_order(mid), 1) < x - dx) then
            left = mid + 1
        else if (coor(node_order(mid), 1) > x + dx) then
            right = mid - 1
        else
            ! 找到了x坐标在范围内的区域，现在在这个区域内查找y坐标也满足条件的点
            found = .false.
            ! 向左搜索，找到第一个满足条件的点
            do i = mid, left, -1
                if (coor(node_order(i), 1) < x - dx) exit
                if (abs(coor(node_order(i), 2) - y) <= dy) then
                    found = .true.
                    node_idx = node_order(i)
                    exit
                end if
            end do
            
            ! 如果左边没找到，向右搜索
            if (.not. found) then
                do i = mid+1, right
                    if (coor(node_order(i), 1) > x + dx) exit
                    if (abs(coor(node_order(i), 2) - y) <= dy) then
                        found = .true.
                        node_idx = node_order(i)
                        exit
                    end if
                end do
            end if
            exit
        end if
    end do
end subroutine


! Ricker子波函数
function ricker_wavelet(t, f0) result(f)
    real(8), intent(in) :: t
    real(8) :: f, f0, a, pi
    

    pi = 3.141592653589793d0
    a = (pi * f0 * (t - 0.15))**2
    
    ! Ricker子波
    f = (1.0d0 - 2.0d0 * a) * exp(-a)
    
end function ricker_wavelet

end module mod_source