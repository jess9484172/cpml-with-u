module mod_matrices   
    use mod_mesh
    use mod_Jacobi
    use mod_derivatives_of_shape_function
    implicit none


contains

! nx_ele 是单元数
subroutine assemble_stiffness_matrix(nx_ele, ny_ele, coor_org, ele_org, ELE, ngll, gll, wgll, &
                                stiffness_matrix, mass_matrix)
    integer, intent(in) :: nx_ele, ny_ele, ngll
    real(8), intent(out) :: stiffness_matrix(:,:), mass_matrix(:)
    ! _org 存储只包含角点的初始网格， COOR，ELE存储reorder后的包含gll节点的坐标和单元
    real(8), intent(in) :: coor_org(:,:)
    integer, intent(in) :: ele_org(:,:), ELE(:,:)
    real(8), intent(in) :: gll(:), wgll(:)

    ! 内部变量
    integer :: elem, i, temp
    ! 存储单元内gll节点的全局坐标
    integer, allocatable :: ibool_ele(:)
    real(8), allocatable :: coor_ele(:,:), local_stiff(:,:), local_mass(:)


    ! Initialize matrices
    stiffness_matrix = 0.0d0
    mass_matrix = 0.0d0

    ! Allocate local matrices
    allocate(local_stiff(ngll*ngll, ngll*ngll))
    allocate(local_mass(ngll*ngll))
    allocate(coor_ele(4,2))
    allocate(ibool_ele(ngll*ngll))

    ! Loop over elements
    do elem = 1, nx_ele * ny_ele
        ! get 单元内 角点坐标coor_ele & 全部gll节点全局编号
        do i = 1, dim * dim   
            temp = ele_org(elem, i)
            coor_ele(i,:) = coor_org(temp, :)
        end do
        
        ! get 单元内gll节点的全局坐标, ibool_ele存储单元内gll节点的全局坐标
        do i = 1, ngll * ngll
            temp = ELE(elem, i)
            ibool_ele(i) = temp
        end do

        ! 计算单元刚度和质量矩阵
        call compute_element_matrices(coor_ele, ngll, wgll, gll, local_mass, local_stiff)
        
        ! 组装 global matrices，stiffness matrix 只组装上半部分
        call assemble_element_to_global(ibool_ele, local_stiff, ngll,&                            
                                local_mass, mass_matrix, stiffness_matrix)
    end do
    stiffness_matrix = TRANSPOSE(stiffness_matrix) + stiffness_matrix

    write(*,*) "Stiffness and mass matrices assembled:"

    ! Clean up local arrays
    deallocate(local_stiff, local_mass, coor_ele, ibool_ele)
end subroutine assemble_stiffness_matrix

subroutine assemble_element_to_global(ele, element_stiffness, &
                                ngll,&
                                element_mass, global_mass, global_stiffness)
    ! mesh input, ele(:) 单元包含gll点的全局编号
    integer, intent(in) :: ngll
    integer, intent(in) :: ele(:)
    ! element input
    real(8), intent(out) :: element_mass(:), element_stiffness(:,:)
    ! global output
    real(8), intent(out) :: global_mass(:), global_stiffness(:,:)

    ! loop variables
    integer :: i, j, global_i, global_j

    ! 遍历矩阵 element_stiffness
    do i = 1, ngll * ngll
        global_i = ele(i) 
        global_mass(global_i) = global_mass(global_i) + element_mass(i)
        global_stiffness(global_i,global_i) = global_stiffness(global_i,global_i) + element_stiffness(i,i) / 2
        do j = i+1, ngll * ngll
            ! ele中记录的每个单元内节点的编号得按照逆时针方向记录 
            global_j = ele(j)          
            ! assemble the value into the global_stiffness matrix
            global_stiffness(global_i,global_j) = global_stiffness(global_i,global_j) + element_stiffness(i,j)
        end do 
    end do 
    
end subroutine assemble_element_to_global

subroutine compute_element_matrices(coor_ele, ngll, wgll, gll, mass_matrix, stiffness_matrix)
    ! input: points in elements, respective coor：只包含角点的用于等参变换
    real(8), intent(in) :: coor_ele(:,:)
    real(8), intent(in) :: wgll(:), gll(:)
    integer, intent(in) :: ngll
    real(8), intent(out) :: mass_matrix(:), stiffness_matrix(:,:)

    real(8) :: weight_matrix(ngll, ngll)
    real(8) :: wgll_2D(ngll * ngll)
    real(8) :: J_det(ngll * ngll)
    
    weight_matrix = matmul(reshape(wgll, [ngll, 1]), reshape(wgll, [1, ngll]))
    wgll_2D = reshape(weight_matrix, [ngll * ngll])
    J_det = 0.d0
    ! compute mass matrix
    call compute_mass_matrix(ngll, gll, wgll_2D, coor_ele,  J_det, mass_matrix)
    ! compute stiffness matrix
    call compute_stiffness_matrix(ngll, gll, weight_matrix, coor_ele, J_det, stiffness_matrix)
    
end subroutine compute_element_matrices

subroutine compute_mass_matrix(ngll, gll, wgll_2D, coor_ele,  J_det, mass_matrix)
    integer, intent(in) :: ngll
    real(8), intent(in) :: gll(ngll)
    real(8), intent(in) :: wgll_2D(:)
    real(8), intent(in) :: coor_ele(:,:)
    real(8), intent(out) :: mass_matrix(:)
    real(8), intent(out) :: J_det(:)

    ! 计算雅各比矩阵在gll积分节点上的取值
    call compute_Jacobi_det(coor_ele, ngll, gll, J_det)
    
    mass_matrix = J_det * wgll_2D

end subroutine 

subroutine compute_stiffness_matrix(ngll, gll, weight_matrix, coor_ele, J_det, stiffness_matrix)
    integer, intent(in) :: ngll
    real(8), intent(in) :: gll(:)
    real(8), intent(in) :: weight_matrix(:,:)
    real(8), intent(in) :: coor_ele(:,:)
    real(8), intent(in) :: J_det(:)
    real(8), intent(out) :: stiffness_matrix(:,:)

    integer :: i, j
    real(8) :: xi, eta
    real(8) :: J_inverse(2,2)
    real(8) :: dN_xieta(ngll*ngll, 2), dN_xy(ngll*ngll, 2)

    ! Initialize stiffness matrix
    stiffness_matrix = 0.0d0
  
    ! ∫∇N^T·∇N dΩ 在每个积分点计算 ∇N^T·∇N 并加权求和
    do i = 1, ngll
    do j = 1, ngll
        ! 获取当前积分点的参考坐标
        xi = gll(j)      ! ξ方向坐标
        eta = gll(i)     ! η方向坐标
        
        ! 计算形函数在当前积分点对参考坐标(ξ,η)的梯度, 输出: dN_xieta (ngll*ngll×2矩阵，第1列∂N/∂ξ，第2列∂N/∂η)
        call derivatives_of_shape_2d(j, i, ngll, gll, dN_xieta)
        
        ! 计算雅可比矩阵的逆 J = [∂x/∂ξ ∂x/∂η; ∂y/∂ξ ∂y/∂η], 需要计算J^{-1}
        call compute_Jacobi_inverse(coor_ele, xi, eta, J_inverse)
        
        ! 将形函数梯度从参考坐标系转换到物理坐标系
        ! [∂N/∂x; ∂N/∂y] = J^{-T} × [∂N/∂ξ; ∂N/∂η]
        dN_xy = matmul(dN_xieta,transpose(J_inverse))
        stiffness_matrix = stiffness_matrix + matmul(dN_xy, transpose(dN_xy)) * weight_matrix(i,j) * J_det(j + (i-1) * ngll)
    end do 
    end do

end subroutine compute_stiffness_matrix

end module mod_matrices

