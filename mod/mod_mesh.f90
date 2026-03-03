module mod_mesh
    implicit none
    integer, parameter :: dim = 2

    contains 
    
    ! nx, ny是节点数
    subroutine generate_mesh(xmin, xmax, ymin, ymax, nx, ny, dx, dy, coor, ele)
        implicit none

        real(8), intent(in) :: xmin, xmax, ymin, ymax
        integer, intent(in) :: nx, ny
        real(8), intent(out) :: dx, dy
        real(8), allocatable, intent(out) :: coor(:,:)
        integer, allocatable, intent(out) :: ele(:,:)
        integer :: i, j, temp, num
        
        dx = (xmax - xmin) / (nx-1)
        dy = (ymax - ymin) / (ny-1)
        
        allocate(coor(nx*ny, dim))
        allocate(ele((nx-1)*(ny-1),dim * dim))
        
        do j = 1, ny
            temp = nx*(j-1)
            do i = 1, nx
                coor(temp+i, :) = [(i-1)*dx, (j-1)*dy ]
            end do
        end do
        num = 0
        ! temp ：从左下角开始数，第 i + 1行，第 j 列  单元编号
        do i = 0, ny-2
            do j = 1, nx-1
                num = num + 1
                temp = i*nx + j
                ele(num, :) = [ temp, temp+1, nx+temp+1, nx+temp ]
            end do
        end do
        write(*,*) 'Mesh generated:'
        write(*,*) 'dx =', dx, ', dy =', dy
        write(*,*) 'Number of nodes: ', nx*ny
        write(*,*) 'Number of elements: ', (nx-1)*(ny-1)
    end subroutine generate_mesh

function ordering_for_searching_source_location(coor) result(node_order)
        real(8), intent(in) :: coor(:,:)
        integer, allocatable :: node_order(:)
        integer :: i, j, num_nodes
        real(8) :: tol = 1.0d-10
        integer :: temp
        
        num_nodes = size(coor, 1)
        allocate(node_order(num_nodes))
        
        ! 创建排序索引
        do i = 1, num_nodes
            node_order(i) = i
        end do
        
        ! 按x坐标排序，x相同时按y坐标排序
        do i = 1, num_nodes-1
            do j = i+1, num_nodes
                if (coor(node_order(j), 1) < coor(node_order(i), 1) .or. &
                    (abs(coor(node_order(j), 1) - coor(node_order(i), 1)) < tol .and. &
                     coor(node_order(j), 2) < coor(node_order(i), 2))) then
                    ! 交换索引
                    temp = node_order(i)
                    node_order(i) = node_order(j)
                    node_order(j) = temp
                end if
            end do
        end do
    end function ordering_for_searching_source_location
end module mod_mesh

    ! subroutine generate_mesh(xmin, xmax, ymin, ymax, nx, ny, dx, dy, num_pml_layers, num_of_ele_per_pml_layer, coor, ele, pml_ele)
    !     implicit none

    !     real(8), intent(in) :: xmin, xmax, ymin, ymax
    !     integer, intent(in) :: nx, ny, num_of_ele_per_pml_layer, num_pml_layers
    !     real(8), intent(out) :: dx, dy
    !     real(8), allocatable, intent(out) :: coor(:,:)
    !     integer, allocatable, intent(out) :: ele(:,:), pml_ele(:)
    !     integer :: i, j, temp, num, k
        
    !     dx = (xmax - xmin) / (nx-1)
    !     dy = (ymax - ymin) / (ny-1)
        
    !     allocate(coor(nx*ny, dim))
    !     allocate(ele((nx-1)*(ny-1),dim * dim))
    !     allocate(pml_ele(num_of_ele_per_pml_layer * num_pml_layers * (nx - num_of_ele_per_pml_layer * num_pml_layers) * 4
        
    !     do j = 1, ny
    !         temp = nx*(j-1)
    !         do i = 1, nx
    !             coor(temp+i, :) = [(i-1)*dx, (j-1)*dy ]
    !         end do
    !     end do
    !     num = 0
    !     k = 1
    !     ! temp ：从左下角开始数，第 i + 1行，第 j 列  单元编号
    !     do i = 0, ny-2
    !         do j = 1, nx-1
    !             num = num + 1
    !             temp = i*nx + j
    !             ele(num, :) = [ temp, temp+1, nx+temp+1, nx+temp ]
    !             ! 标记单元是否PML
    !             if ((i < num_pml_layers) .or. ((i+1) > (ny - 1 - num_pml_layers)))) then
    !                 pml_ele(k) = num 
    !                 k = k + 1
    !             else if ((j < num_pml_layers + 1) .or. (j > (nx - 1 - num_pml_layers)))) then
    !                 pml_ele(k) = num 
    !                 k = k + 1
    !             end if 
    !             ! 是否需要标记PML和INNER 的边界点？
    !         end do
    !     end do
    !     write(*,*) 'Mesh generated:'
    !     write(*,*) 'dx =', dx, ', dy =', dy
    !     write(*,*) 'Number of nodes: ', nx*ny
    !     write(*,*) 'Number of elements: ', (nx-1)*(ny-1)
    ! end subroutine generate_mesh
