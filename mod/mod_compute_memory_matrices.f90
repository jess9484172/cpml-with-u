module mod_compute_memory_matrices
    use mod_memory_matrices_basic
    implicit none
    contains

    subroutine assemble_memory_matrices(x01, x02, y01, y02, dt, L_pml, n, dmax, alpha, &
                                        ngll, gll, weight_matrix, nx_ele, ny_ele, &
                                        coor_org, COOR, ele_org, ELE, &
                                        global_da_left_stiffness_matrix_x, &
                                        global_da_left_stiffness_matrix_y, &
                                        global_a_stiffness_matrix_x, &
                                        global_a_stiffness_matrix_y, &
                                        b)
        ! 输入参数
        integer, intent(in) ::  n, nx_ele, ny_ele
        integer, intent(in) :: ngll, ele_org(:,:), ELE(:,:)
    
        real(8), intent(in) :: x01, x02, y01, y02, dt, L_pml, dmax, alpha
        real(8), intent(in) :: weight_matrix(:,:), coor_org(:,:), COOR(:,:,:)
        real(8), intent(in) :: gll(:)
        ! 输出参数
        real(8), intent(out) :: global_da_left_stiffness_matrix_x(:,:), &
                                global_da_left_stiffness_matrix_y(:,:)
        real(8), intent(out) :: global_a_stiffness_matrix_x(:,:), &
                                 global_a_stiffness_matrix_y(:,:)
        real(8), intent(out) :: b(:,:)

        ! 局部变量
        integer :: i
        integer :: elem, temp
        real(8) :: coor_ele_org(4,2), COOR_ele(ngll*ngll,2), J_det(ngll*ngll)
        integer :: ibool_ele(ngll*ngll)
        real(8) :: left_stiffness_x(ngll*ngll, ngll*ngll)
        real(8) :: left_stiffness_y(ngll*ngll, ngll*ngll)
        real(8) :: stiffness_matrix_x(ngll*ngll, ngll*ngll)
        real(8) :: stiffness_matrix_y(ngll*ngll, ngll*ngll)

        ! 初始化全局矩阵
        global_da_left_stiffness_matrix_x = 0.0d0
        global_da_left_stiffness_matrix_y = 0.0d0
        global_a_stiffness_matrix_x = 0.0d0
        global_a_stiffness_matrix_y = 0.0d0
        b = 0.0d0

        do elem = 1, nx_ele * ny_ele
        ! get 单元内 角点坐标coor_ele_org & 全部gll节点全局编号
        do i = 1, 2 * 2
            temp = ele_org(elem, i)
            coor_ele_org(i,:) = coor_org(temp, :)
        end do

        ! get 单元内gll节点的全局坐标, ibool_ele存储单元内gll节点的全局坐标
        do i = 1, ngll * ngll
            temp = ELE(elem, i)
            ibool_ele(i) = temp
        end do

        ! get 单元内gll节点的物理坐标
        COOR_ele = COOR(:,:,elem)
        call compute_Jacobi_det(coor_ele_org, ngll, gll, J_det)
        ! 计算带da的左刚度矩阵
        call compute_element_da_left_stiffness_matrix_for_memory(x01, x02, y01, y02, dt, L_pml, n, dmax, alpha, &
                                                                ngll, gll, weight_matrix, coor_ele_org, COOR_ele, &
                                                                J_det, left_stiffness_x, left_stiffness_y)

        ! 计算带a的刚度矩阵
        call compute_element_a_stiffness_matrix(x01, x02, y01, y02, dt, L_pml, n, dmax, alpha, &
                                        ngll, gll, weight_matrix, coor_ele_org, COOR_ele, J_det, &
                                        stiffness_matrix_x, stiffness_matrix_y)

        ! 计算b在全部节点上的值
        call compute_b_for_memory(x01, x02, y01, y02, dt, L_pml, n, dmax, alpha, &
                                        ibool_ele, ngll, COOR_ele, b)                                

        ! 装配到全局矩阵中       
        call assemble_element_to_global_stiffness(ngll, ibool_ele, &
                left_stiffness_x, global_da_left_stiffness_matrix_x)
        call assemble_element_to_global_stiffness(ngll, ibool_ele, &
                left_stiffness_y, global_da_left_stiffness_matrix_y)
        call assemble_element_to_global_stiffness(ngll, ibool_ele, &
                stiffness_matrix_x, global_a_stiffness_matrix_x)
        call assemble_element_to_global_stiffness(ngll, ibool_ele, &
                stiffness_matrix_y, global_a_stiffness_matrix_y)

        end do     
    end subroutine assemble_memory_matrices

end module mod_compute_memory_matrices