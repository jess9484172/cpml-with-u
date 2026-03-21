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
    integer :: i, j, k, num_elements
    logical :: found
    real(8) :: xmin_ele, xmax_ele, ymin_ele, ymax_ele
    real(8) :: xc, yc, d2, d2_best, tol
    
    num_elements = size(ele, 1)
    
    ! 第一步，二分法查找坐标的节点编号
    found = .false.
    call binary_search_node(x, y, dx, dy, coor, node_order, found, i)
    
    ! 第二步，直接用单元包围盒判断源点归属，避免因阈值设置漏检
    tol = 1.0d-10
    ele_num = -1
    do j = 1, num_elements
        xmin_ele = minval(coor(ele(j, :), 1))
        xmax_ele = maxval(coor(ele(j, :), 1))
        ymin_ele = minval(coor(ele(j, :), 2))
        ymax_ele = maxval(coor(ele(j, :), 2))

        if (x >= xmin_ele - tol .and. x <= xmax_ele + tol .and. &
            y >= ymin_ele - tol .and. y <= ymax_ele + tol) then
            ele_num = j
            return
        end if
    end do

    ! 兜底：若边界浮点误差导致未命中，选最近单元中心
    d2_best = huge(1.0d0)
    do j = 1, num_elements
        xc = 0.0d0
        yc = 0.0d0
        do k = 1, size(ele, 2)
            xc = xc + coor(ele(j, k), 1)
            yc = yc + coor(ele(j, k), 2)
        end do
        xc = xc / real(size(ele, 2), 8)
        yc = yc / real(size(ele, 2), 8)
        d2 = (xc - x) * (xc - x) + (yc - y) * (yc - y)
        if (d2 < d2_best) then
            d2_best = d2
            ele_num = j
        end if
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