module mod_gll
    implicit none
    real(8), parameter :: pi = 3.14159265358979323846d0

    contains

    subroutine compute_gll(ngll, points, weights)
        integer, intent(in) :: ngll
        real(8), intent(out) :: points(ngll), weights(ngll)

        integer :: i, iter, k
        real(8) :: tolerance, max_dx
        real(8), allocatable :: L(:, :), dx(:)

        tolerance = 1.0d-14

        if (ngll == 1) then
            points(1) = 0.0d0
            weights(1) = 2.0d0
            return
        end if

        if (ngll == 2) then
            points(1) = -1.0d0
            points(2) = 1.0d0
            weights(1) = 1.0d0
            weights(2) = 1.0d0
            return
        end if

        ! Allocate arrays for Legendre polynomials
        allocate(L(ngll, ngll))
        allocate(dx(ngll))

        ! Initial guess - ensure points from -1 to 1
        do i = 1, ngll
            points(i) = cos(pi * (ngll - i) / (ngll - 1))
        end do

        ! Newton's iteration - same as MATLAB
        do
            ! Initialize Legendre polynomials: p_0(x) = 1, p_1(x) = x
            L(:, 1) = 1.0d0
            L(:, 2) = points

            ! Compute Legendre polynomials using recurrence relation
            do k = 2, ngll-1
                ! p_k(x) = (2k-1)/k * x * p_{k-1}(x) - (k-1)/k * p_{k-2}(x)
                L(:, k+1) = (2.0d0 * k - 1.0d0) / k * points * L(:, k) - &
                           (k - 1.0d0) / k * L(:, k-1)
            end do

            ! q_n(x) = (1-x^2) p_{n-1}'(x) = -(n-1) * [x * p_{n-1}(x) - p_{n-2}(x)]
            ! q_n'(x) = -(n-1)n * p_{n-1}(x)
            ! Add check to avoid division by zero
            where (abs(L(:, ngll)) > 1.0d-15)
                dx = (points * L(:, ngll) - L(:, ngll-1)) / (ngll * L(:, ngll))
            elsewhere
                dx = 0.0d0
            end where

            ! Update points
            points = points - dx

            ! Check convergence
            max_dx = maxval(abs(dx))
            if (max_dx < tolerance) exit
        end do

        ! Compute the weights using the same formula as MATLAB
        weights = 2.0d0 / ((ngll - 1) * ngll * L(:, ngll)**2)

        ! Clean up
        deallocate(L)
        deallocate(dx)

    end subroutine compute_gll

end module mod_gll