module mod_derivatives_of_shape_function

    implicit none

    contains

    !计算所有Ni对xi, eta的偏导在第(ALPHA, BETA)个gll点上的取值
    subroutine derivatives_of_shape_2d(alpha, beta, ngll, gll, dN)
        integer, intent(in) :: alpha, beta, ngll
        real(8), intent(in) :: gll(ngll)
        real(8), intent(out) :: dN(ngll*ngll,2) !dN：[dNx; dNy]
        integer :: j
        real(8) :: dl(ngll)
        
        ! 初始化dN数组
        dN = 0.0       

        !计算l(x)对x的偏导在x=第alpha个一维gll节点上的取值
        call derivatives_of_shape_1d(alpha, ngll, gll, dl)
        !dl是每一行gll点的x部分，只有第beta行l(Y)=1,其他行=0
        dN((beta-1)*ngll+1:beta*ngll, 1) = dl

        do j = 0, ngll-1
            !计算l(y)对y的偏导在y=第beta个一维gll节点上的取值
            call derivatives_of_shape_1d(beta, ngll, gll, dl)
            !dl是每一列gll点的x部分，只有第alpha列l(X)=1,其他列=0
            dN(alpha + j*ngll, 2) = dl(j+1)
        end do 

    end subroutine derivatives_of_shape_2d


    ! ngll个插值节点对应的Lagrange导函数对x的偏导在第m个gll节点上的取值
    subroutine derivatives_of_shape_1d(m, ngll, gll, dl)
        integer, intent(in) :: ngll, m
        real(8), intent(in) :: gll(ngll)
        real(8), intent(out) :: dl(ngll)
        integer :: i, j, k
        real(8) :: denominator, numerator, temp
        real(8) :: x_i, x_j, x_m
        
        
        x_m = gll(m)
        ! 所有节点对应的Lagrange函数的导数值
        do i = 1,ngll
        x_i = gll(i)
        denominator = 1.0
        numerator = 1.0
        if (i /= m) then 
            do j = 1, ngll
                if (j /= i) then
                    x_j = gll(j)                    
                    denominator = denominator * (x_i - x_j)
                end if                                                         
                if (j /= i .and. j /= m) numerator = numerator * (x_m - x_j)                    
            end do                         
        else
            do j = 1, ngll
                if (j /= i) then
                    x_j = gll(j)                    
                    denominator = denominator * (x_i - x_j)
                end if
            end do
            numerator = 0.d0
            do k = 1, ngll
            temp = 1.d0            
                if (k /= i) then
                    do j = 1, ngll  
                        x_j = gll(j)                                                      
                        if (j /= i .and. j /= k) temp = temp * (x_m - x_j)                    
                    end do
                    numerator = numerator + temp
                end if     
            end do

        end if        
    
        dl(i) = numerator / denominator
        end do   
    end subroutine derivatives_of_shape_1d
    
    end module mod_derivatives_of_shape_function



