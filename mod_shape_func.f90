module mod_shape_func
    implicit none

    contains
    ! 计算在ngll * ngll个节点上N的取值
    subroutine shape_func_2d(ngll, gll,  xi, eta, N)
        integer, intent(in) :: ngll
        real(8), intent(in) :: gll(ngll)
        real(8), intent(in) :: xi, eta
        real(8), intent(out) :: N(:)
        real(8) :: Lagrange1, Lagrange2
        integer :: i, alpha, beta
        do i = 1, ngll*ngll
            ! 计算 N_i 对应的 gll 节点 的 xi_alpha, eta_beta 
            call order_of_gll_nodes_2D(i, ngll, alpha, beta)
            call shape_func_1d(alpha, ngll, gll, xi, Lagrange1)
            call shape_func_1d(beta, ngll, gll, eta, Lagrange2)
           
            N(i) = Lagrange1 * Lagrange2 
        end do       
    end subroutine shape_func_2d

    subroutine shape_func_2d_with_diff_gllx_glly(ngll, gllx, glly, xi, eta, N)
        integer, intent(in) :: ngll
        real(8), intent(in) :: gllx(ngll), glly(ngll)
        real(8), intent(in) :: xi, eta
        real(8), intent(out) :: N(:)
        real(8) :: Lagrange1, Lagrange2
        integer :: i, alpha, beta
        do i = 1, ngll*ngll
            ! 计算 N_i 对应的 gll 节点 的 xi_alpha, eta_beta 
            call order_of_gll_nodes_2D(i, ngll, alpha, beta)
            call shape_func_1d(alpha, ngll, gllx, xi, Lagrange1)
            call shape_func_1d(beta, ngll, glly, eta, Lagrange2)
           
            N(i) = Lagrange1 * Lagrange2 
        end do       
    end subroutine shape_func_2d_with_diff_gllx_glly


    subroutine shape_func_1d(alpha, ngll, gll, xi, Lagrange)
        integer, intent(in) :: alpha, ngll
        real(8), intent(in) :: gll(ngll)
        real(8), intent(in) :: xi
        real(8), intent(out) :: Lagrange

        integer :: j
        real(8) :: x_i, x_j, numerator, denominator

        x_i = gll(alpha)
        numerator = 1.0d0
        denominator = 1.0d0

        do j = 1, ngll
            if (j /= alpha) then
                x_j = gll(j)
                denominator = denominator * (x_i - x_j)
                numerator = numerator * (xi - x_j)
            end if
        end do

        Lagrange = numerator / denominator
    end subroutine shape_func_1d
    

    subroutine order_of_gll_nodes_2D(i, ngll, alpha, beta)
        integer, intent(in) :: i , ngll
        integer, intent(out) :: alpha, beta
        alpha = (i - 1) / ngll + 1
        beta = i - (alpha-1) * ngll
    end subroutine order_of_gll_nodes_2D

end module mod_shape_func