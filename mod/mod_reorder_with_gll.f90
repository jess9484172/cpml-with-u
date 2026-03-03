module mod_reorder_with_gll
    use mod_Jacobi

    implicit none

    contains

    ! nx_ele, ny_ele 是单元数
    subroutine reorder_with_gll(nx_ele, ny_ele, coor_org, ele_org, ngll, gll, COOR, ELE)
        integer, intent(in) :: nx_ele, ny_ele, ngll, ele_org(:,:)
        real(8), intent(in) :: coor_org(:,:), gll(:)
        real(8), intent(out) :: COOR(:,:,:)
        integer, intent(out) :: ELE(:,:)

        ! 局部变量
        integer :: element, i, j, temp
        real(8) :: coor_ele_org(4,2), xi, eta, x, y
        real(8) :: COOR_ele(ngll*ngll,2)


        ! 用规则网格生成 element数组: 单元包含节点编号
        call generate_element_with_gll(nx_ele, ny_ele, ELE, ngll)
        ! 算出单元包含节点坐标
        do element = 1, nx_ele * ny_ele
            ! 挑出一个单元的coor，
            do i = 1, 4
                temp = ele_org(element, i)
                coor_ele_org(i,:) = coor_org(temp, :)
            end do
            ! 得到等参变换后的gll节点坐标
            do i = 1, ngll
                do j = 1, ngll
                    xi = gll(j)
                    eta = gll(i)
                    call isoparametric_mapping(coor_ele_org, xi, eta, x, y)
                    COOR((i-1)*ngll+j,:, element) = [x,y]
                end do
            end do
        end do ! do element = 1, nx_ele * ny_ele


!       遍历element数组，得到节点属于哪个单元，dual-ELE
!       根据dual—ELE检查重复的节点坐标，但是怎么知道是第几个节点
!
!       还有一件事需要检查重复的节点，边界上的节点在两个单元被计算出来的坐标需要一致，这个最好能有一个对偶图，
!       就是知道这个节点属于哪几个单元，对应单元计算出来的节点坐标是多少
    end subroutine reorder_with_gll


    subroutine generate_element_with_gll(nx_ele, ny_ele, ele, ngll)
        implicit none
        integer, parameter :: dim = 2

        integer, intent(in) :: nx_ele, ny_ele, ngll
        integer, intent(out) :: ele(:,:)
        integer :: i, j, node_idx
        integer :: nodes_in_row, row, col, ele_idx, start_node, glob_num_idx


        nodes_in_row = ( nx_ele * (ngll-1) + 1)
        write(*,*) nodes_in_row
        do row = 0, ny_ele-1
        do col = 1, nx_ele
            ele_idx = row * nx_ele + col
            start_node = 1 + row * (ngll-1) * nodes_in_row + (col-1) * (ngll-1)
            do i = 0, ngll-1
                glob_num_idx = start_node
                do node_idx = i * ngll+1, (i + 1)*ngll
                    ele(ele_idx,  node_idx) = glob_num_idx
                    glob_num_idx = glob_num_idx + 1
                end do
                start_node = start_node +   nodes_in_row
            end do
        end do
        end do

    end subroutine generate_element_with_gll!   可以直接乱给编号，COOR定完坐标之后所有按单元组织在一起的节点坐标都有了，
!   但是还不能解决边界上的重复节点的问题，总不能没个节点编号前都查一遍之前编好的节点坐标有没有重复的吧
!   最好还是能有一个一个节点属于哪些单元，可以给边编号，这个节点属于哪个边
!   单元中心点编号代表单元编号，搞清楚单元的邻接关系，就知道哪些单元共边，大大减小了搜索范围

end module mod_reorder_with_gll