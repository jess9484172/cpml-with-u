module mod_memory_matrices_basic
    use mod_Jacobi
    use mod_shape_func
    use mod_derivatives_of_shape_function

    implicit none
    real(8), parameter :: EPSILON_COMPARE = 1.0d-12
    
    contains

    !  
    !  计算da左刚度矩阵和a刚度矩阵

    subroutine compute_b_for_memory(x01, x02, y01, y02, dt, L_pml, n, dmax, alpha, &
                                            ibool_ele, ngll, COOR_ele, b)
        integer, intent(in) :: ngll
        real(8), intent(in) :: x01, x02, y01, y02, dt, L_pml, dmax, alpha
        integer, intent(in) :: n
        real(8), intent(in) :: COOR_ele(:,:)
        integer, intent(in) :: ibool_ele(:)
        real(8), intent(inout) :: b(:,:)

        ! 局部变量
        integer :: i, temp
        real(8) :: x, y, b_value_x, b_value_y

        ! 计算b在gll积分节点上取值
        do i = 1, ngll * ngll
            ! 提取当前点点物理坐标
            x = COOR_ele(i,1)
            y = COOR_ele(i,2)
            ! 当前点在PML区域内的节点内部编号
            temp = ibool_ele(i)
            call memory_coe_b(x, x01, x02, dt, L_pml, n, dmax, alpha, b_value_x)
            b(temp,1) = b_value_x
            call memory_coe_b(y, y01, y02, dt, L_pml, n, dmax, alpha, b_value_y)
            b(temp,2) = b_value_y
        end do
    end subroutine compute_b_for_memory

    subroutine compute_element_da_left_stiffness_matrix_for_memory(x01, x02, y01, y02, dt, L_pml, n, dmax, alpha, &
                                                                ngll, gll, weight_matrix, coor_ele_org, COOR_ele, &
                                                                J_det, left_stiffness_x, left_stiffness_y)

        real(8), intent(in) :: x01, x02, y01, y02, dt, L_pml, dmax, alpha
        integer, intent(in) :: n
        integer, intent(in) :: ngll
        real(8), intent(in) :: gll(:)
        real(8), intent(in) :: weight_matrix(:,:)
        real(8), intent(in) :: coor_ele_org(:,:), COOR_ele(:,:)
        real(8), intent(in) :: J_det(:)
        real(8), intent(out) :: left_stiffness_x(ngll*ngll, ngll*ngll)
        real(8), intent(out) :: left_stiffness_y(ngll*ngll, ngll*ngll)

        integer :: i, j
        real(8) :: xi, eta, x, y, da(2)
        real(8) :: J_inverse(2,2)
        real(8) :: dN_xieta(ngll*ngll, 2), dN_xy(ngll*ngll, 2)

        dN_xieta = 0.0d0
        dN_xy = 0.0d0
        left_stiffness_x = 0.0d0
        left_stiffness_y = 0.0d0

        ! 计算"刚度矩阵" ∫da(x) ∇N^T·N dΩ 在每个积分点计算 ∇N^T·N 并加权求和，
        do i = 1, ngll
            do j = 1, ngll
                ! 获取当前积分点的参考坐标
                xi = gll(j)      ! ξ方向坐标
                eta = gll(i)     ! η方向坐标

                ! 计算形函数在当前积分点对参考坐标(ξ,η)的梯度, 输出: dN_xieta (ngll*ngll×2矩阵，第1列∂N/∂ξ，第2列∂N/∂η)
                call derivatives_of_shape_2d(j, i, ngll, gll, dN_xieta)

                ! 计算雅可比矩阵的逆 J = [∂x/∂ξ ∂x/∂η; ∂y/∂ξ ∂y/∂η], 需要计算J^{-1}
                call compute_Jacobi_inverse(coor_ele_org, xi, eta, J_inverse)

                ! 提取当前点点物理坐标
                x = COOR_ele(j + (i-1)*ngll,1)
                y = COOR_ele(j + (i-1)*ngll,2)
                call memory_coe_a_prime(x, x01, x02, dt, L_pml, n, dmax, alpha, da(1))
                call memory_coe_a_prime(y, y01, y02, dt, L_pml, n, dmax, alpha, da(2))

                ! 将形函数梯度从参考坐标系转换到物理坐标系 [∂N/∂x; ∂N/∂y] = J^{-T} × [∂N/∂ξ; ∂N/∂η]
                dN_xy = matmul(dN_xieta,transpose(J_inverse))
                ! da(x)∇N^T·N
                left_stiffness_x(j + (i-1)*ngll, :) = dN_xy(:,1) * weight_matrix(i,j) * J_det(j + (i-1) * ngll) * da(1)
                left_stiffness_y(j + (i-1)*ngll, :) = dN_xy(:,2) * weight_matrix(i,j) * J_det(j + (i-1) * ngll) * da(2)
            end do
        end do

    end subroutine compute_element_da_left_stiffness_matrix_for_memory

    subroutine compute_element_a_stiffness_matrix(x01, x02, y01, y02, dt, L_pml, n, dmax, alpha, &
                                        ngll, gll, weight_matrix, coor_ele_org, COOR_ele, J_det, &
                                        stiffness_matrix_x, stiffness_matrix_y)
        integer, intent(in) :: ngll
        real(8), intent(in) :: x01, x02, y01, y02, dt, L_pml, dmax, alpha
        integer, intent(in) :: n
        real(8), intent(in) :: gll(:)
        real(8), intent(in) :: weight_matrix(:,:)
        real(8), intent(in) :: coor_ele_org(:,:), COOR_ele(:,:)
        real(8), intent(in) :: J_det(:)
        real(8), intent(out) :: stiffness_matrix_x(:,:), stiffness_matrix_y(:,:)

        integer :: i, j
        real(8) :: xi, eta, x, y
        real(8) :: J_inverse(2,2)
        real(8) :: a(2)
        real(8) :: dN_xieta(ngll*ngll, 2), dN_xy(ngll*ngll, 2)

        ! Initialize stiffness matrix
        stiffness_matrix_x = 0.0d0
        stiffness_matrix_y = 0.0d0

    
        ! ∫∇N^T·∇N dΩ 在每个积分点计算 ∇N^T·∇N 并加权求和
        do i = 1, ngll
        do j = 1, ngll
            ! 获取当前积分点的参考坐标
            xi = gll(j)      ! ξ方向坐标
            eta = gll(i)     ! η方向坐标

            ! 提取当前点点物理坐标
            x = COOR_ele(j + (i-1)*ngll,1)
            y = COOR_ele(j + (i-1)*ngll,2)
            call memory_coe_a(x, x01, x02, dt, L_pml, n, dmax, alpha, a(1))
            call memory_coe_a(y, y01, y02, dt, L_pml, n, dmax, alpha, a(2))
            
            ! 计算形函数在当前积分点对参考坐标(ξ,η)的梯度, 输出: dN_xieta (ngll*ngll×2矩阵，第1列∂N/∂ξ，第2列∂N/∂η)
            call derivatives_of_shape_2d(j, i, ngll, gll, dN_xieta)
            
            ! 计算雅可比矩阵的逆 J = [∂x/∂ξ ∂x/∂η; ∂y/∂ξ ∂y/∂η], 需要计算J^{-1}
            call compute_Jacobi_inverse(coor_ele_org, xi, eta, J_inverse)
            
            ! 将形函数梯度从参考坐标系转换到物理坐标系
            ! [∂N/∂x; ∂N/∂y] = J^{-T} × [∂N/∂ξ; ∂N/∂η]
            dN_xy = matmul(dN_xieta,transpose(J_inverse))
            stiffness_matrix_x = stiffness_matrix_x + matmul(dN_xy, transpose(dN_xy)) * &
                                         weight_matrix(i,j) * J_det(j + (i-1) * ngll) * a(1)
            stiffness_matrix_y = stiffness_matrix_y + matmul(dN_xy, transpose(dN_xy)) * &
                                         weight_matrix(i,j) * J_det(j + (i-1) * ngll) * a(2)                                         
        end do 
        end do

    end subroutine compute_element_a_stiffness_matrix   

    subroutine assemble_element_to_global_stiffness(ngll, ele, element_stiffness, global_stiffness)
        ! mesh input, ele(:) 单元包含gll点的全局编号
        integer, intent(in) :: ngll
        integer, intent(in) :: ele(:)
        ! element input
        real(8), intent(in) :: element_stiffness(:,:)
        ! global output
        real(8), intent(inout) :: global_stiffness(:,:)

        ! loop variables
        integer :: i, j, global_i, global_j

        ! 遍历矩阵 element_stiffness
        do i = 1, ngll * ngll
            global_i = ele(i)
            do j = 1, ngll * ngll
                ! ele中记录的每个单元内节点的编号得按照逆时针方向记录
                global_j = ele(j)
                ! assemble the value into the global_stiffness matrix
                global_stiffness(global_i,global_j) = global_stiffness(global_i,global_j) + element_stiffness(i,j)
            end do
        end do
    end subroutine assemble_element_to_global_stiffness

!==============================================================================
!                           以下为计算记忆变量系数的子程序 
!==============================================================================
    subroutine memory_coe_a(x, x01, x02, dt, L_pml, n, dmax, alpha, a)
        real(8), intent(in) :: x, x01, x02, dt
        integer, intent(in) :: n
        real(8), intent(in) :: dmax, L_pml, alpha
        real(8), intent(out) :: a
        real(8) :: d_x, bx

        call damping(x, x01, x02, L_pml, n, dmax, d_x)
        call memory_coe_b(x, x01, x02, dt, L_pml, n, dmax, alpha, bx)
        if (abs(d_x) < EPSILON_COMPARE) then
            a = 0.0d0
        else
            a = (d_x / (alpha + d_x)) * (bx - 1)
        end if
    end subroutine memory_coe_a

    subroutine memory_coe_a_prime(x, x01, x02, dt, L_pml, n, dmax, alpha, da)
        real(8), intent(in) :: x, x01, x02, dt
        integer, intent(in) :: n
        real(8), intent(in) :: dmax, L_pml, alpha
        real(8), intent(out) :: da
        real(8) :: d, dd, b, db

        call damping(x, x01, x02, L_pml, n, dmax, d)
        call damping_prime(x, x01, x02, L_pml, n, dmax, dd)
        call memory_coe_b(x, x01, x02, dt, L_pml, n, dmax, alpha, b)

        ! b' = b * (-dt) * d'
        db = b * (-dt) * dd

        if (abs(d) < EPSILON_COMPARE) then
            da = 0.0d0
        else
            ! a = (d/(alpha+d)) * (b-1)
            ! Term 1: [d/(alpha+d)]' = (d'(alpha+d) - d(d'))/(alpha+d)^2 = alpha*d'/ (alpha+d)^2
            ! a' = Term1 * (b-1) + (d/(alpha+d)) * b'
            da = (alpha * dd / ((alpha + d)**2)) * (b - 1.0d0) + &
                 (d / (alpha + d)) * db
        end if
    end subroutine memory_coe_a_prime

    subroutine memory_coe_b(x, x01, x02, dt, L_pml, n, dmax, alpha, b)
        real(8), intent(in) :: x, x01, x02, dt
        integer, intent(in) :: n
        real(8), intent(in) :: dmax, L_pml, alpha
        real(8), intent(out) :: b
        real(8) :: d_x

        call damping(x, x01, x02, L_pml, n, dmax, d_x)
        b = exp(-(alpha+d_x)*dt)

    end subroutine memory_coe_b

    subroutine damping(x, x01, x02, L_pml, n, dmax, d_x)
        real(8), intent(in) :: x, x01, x02, L_pml, dmax
        integer, intent(in) :: n
        real(8), intent(out) :: d_x

        if (x .gt. x02) then
            if (abs(x - x02) < EPSILON_COMPARE .and. n >= 1) then
                d_x = 0.0d0
            else
                d_x = dmax * ((x-x02)/L_pml)**n

            end if
        else if (x .lt. x01) then
            if (abs(x - x01) < EPSILON_COMPARE .and. n >= 1) then
                 d_x = 0.0d0
            else
                 d_x = dmax * ((x01-x)/L_pml)**n
            end if
            d_x = dmax * ((x01-x)/L_pml)**n
        else
            d_x = 0.0d0
        end if
    end subroutine damping

    subroutine damping_prime(x, x01, x02, L_pml, n, dmax, dd)
        real(8), intent(in) :: x, x01, x02, L_pml, dmax
        integer, intent(in) :: n
        real(8), intent(out) :: dd

        if (x .ge. x02) then
            if (abs(x - x02) < EPSILON_COMPARE .and. n > 1) then
                dd = 0.0d0
            else
                dd = dmax * n * ((x-x02)/L_pml)**(n-1) * (1.0d0/L_pml)
            end if
        else if (x .le. x01) then
            if (abs(x - x01) < EPSILON_COMPARE .and. n > 1) then
                 dd = 0.0d0
            else
                 dd = dmax * n * ((x01-x)/L_pml)**(n-1) * (-1.0d0/L_pml)
            end if
        else
            dd = 0.0d0
        end if
    end subroutine damping_prime


end module mod_memory_matrices_basic