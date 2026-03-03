module mod_Jacobi
    implicit none
    real(8), parameter :: dl1 = -1.0d0/2.0d0, dl2 = 1.0d0/2.0d0

    contains


    !这里用的coor是只包含角点的coor_ele, xi的取值是gll积分节点
    subroutine compute_Jacobi_inverse(coor_ele, xi, eta, J_inverse)
        real(8), intent(in) :: coor_ele(:,:)
        real(8), intent(in) :: xi, eta
        real(8), intent(out) :: J_inverse(2, 2)
        real(8) :: dN(2,4), J(2,2)
        real(8) :: J_det
        
        ! 4角点形函数的导数
        dN = derivative_of_Lagrange_2D_fourpoints_trans(xi, eta)
        ! 组装成 x, y 对 xi, eta偏导
        J = matmul(dN , coor_ele)
        
        ! J_det = x_xi * y_eta - x_eta * y_xi
        J_det = J(1,1) * J(2,2) - J(1,2) * J(2,1)
        J_inverse = reshape([J(2,2), -J(2,1), -J(1,2), J(1,1)], [2, 2]) / J_det         
    end subroutine compute_Jacobi_inverse

    !这里用的coor是只包含角点的coor_ele, xi的取值是gll积分节点,J_det(ngll * ngll)
    subroutine compute_Jacobi_det(coor_ele, ngll, gll, J_det)
        real(8), intent(in) :: coor_ele(:,:)
        integer, intent(in) :: ngll
        real(8), intent(in) :: gll(:)
        real(8), intent(out) :: J_det(:)
        real(8) :: dN(2,4), J(2 ,2)
        integer :: num, m, n
        real(8) :: xi, eta
        real(8) :: x_xi(ngll*ngll), x_eta(ngll*ngll), y_xi(ngll*ngll), y_eta(ngll*ngll)

        num = 0

        do m = 1, ngll
        do n = 1, ngll
        xi = gll(n)
        eta = gll(m)
        num = num + 1
        ! 4角点形函数的导数
        dN = derivative_of_Lagrange_2D_fourpoints_trans(xi, eta)
        ! 组装成 x, y 对 xi, eta偏导
        J = matmul(dN , coor_ele)
        x_xi(num) = J(1,1)
        x_eta(num) = J(1,2)
        y_xi(num) = J(2,1)
        y_eta(num) = J(2,2)
        end do 
        end do 

        ! J_det = x_xi * y_eta - x_eta * y_xi, J_det(ngll * ngll)
        J_det = x_xi * y_eta - x_eta * y_xi
        if (any(J_det < 0)) print *, "warning： 雅各比矩阵行列式 < 0"
        J_det = abs(x_xi * y_eta - x_eta * y_xi)
        if (any(J_det < 1e-5)) print *, "错误：雅各比矩阵行列式为零"
        
    end subroutine compute_Jacobi_det

    ! 参数变换
    subroutine isoparametric_mapping(coor_ele, xi, eta, x, y)
        real(8), intent(in) :: coor_ele(:,:)
        real(8), intent(in) :: xi, eta
        real(8), intent(out) :: x, y
        real(8) :: N(4)

        N = Lagrange_2D_fourpoints_trans(xi, eta)

        x = dot_product(coor_ele(:,1), N)
        y = dot_product(coor_ele(:,2), N)
    end subroutine isoparametric_mapping

    ! 逆时针编号, 4角点形函数
    function Lagrange_2D_fourpoints_trans(xi, eta) result(N)

        real(8), intent(in) :: xi, eta
        real(8) :: N(4)
        
        N = [L1(xi), L2(xi), L2(xi), L1(xi)] * [L1(eta), L1(eta), L2(eta), L2(eta)]
        
    end function Lagrange_2D_fourpoints_trans

    ! 4角点形函数的导数，用于雅各比矩阵行列式计算
    function derivative_of_Lagrange_2D_fourpoints_trans(xi, eta) result(dN)
        real(8), intent(in) :: xi, eta
        real(8) :: dN(2,4)
        
        ! ∂N/∂xi = [∂L1/∂xi, ∂L2/∂xi, ∂L2/∂xi, ∂L1/∂xi] * [L1(eta), L1(eta), L2(eta), L2(eta)]
        dN(1,:) = [dl1, dl2, dl2, dl1] * [L1(eta), L1(eta), L2(eta), L2(eta)]
        
        ! ∂N/∂eta = [L1(xi), L2(xi), L2(xi), L1(xi)] * [∂L1/∂eta, ∂L1/∂eta, ∂L2/∂eta, ∂L2/∂eta]
        dN(2,:) = [L1(xi), L2(xi), L2(xi), L1(xi)] * [dl1, dl1, dl2, dl2]
        
    end function derivative_of_Lagrange_2D_fourpoints_trans

    
    function L1(xi) result(L)
        real(8), intent(in) :: xi
        real(8) :: L
        L = (1.0d0 - xi) / 2.0d0
    end function L1

    function L2(xi) result(L)
        real(8), intent(in) :: xi
        real(8) :: L
        L = (1.0d0 + xi) / 2.0d0
    end function L2
    
end module mod_Jacobi















