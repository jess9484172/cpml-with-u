module mod_time_stepping
    use mod_shape_func
    use mod_source
    use mod_mesh
    implicit none
    
    contains
    

    subroutine time_iter(f0, v, dt, nt, nx_ele, ny_ele, ngll, mass_matrix, stiffness_matrix, &
                        b, &
                        global_da_left_stiffness_matrix_x, global_da_left_stiffness_matrix_y, &
                        global_a_stiffness_matrix_x, global_a_stiffness_matrix_y, &
                        p, p_old, p_new, source_x, source_y, dx, dy, coor_org, ele_org, COOR, ELE, save_interval)
        
        real(8), intent(in) :: dt, v, source_x, source_y, dx, dy, f0
        integer, intent(in) :: nt, nx_ele, ny_ele, ngll, save_interval
        integer, intent(in) :: ELE(:,:), ele_org(:,:)
        real(8), intent(in) :: COOR(:,:,:), coor_org(:,:)
        real(8), intent(in) :: mass_matrix(:), stiffness_matrix(:,:)
        real(8), intent(in) :: b(:,:)
        real(8), intent(in) :: global_da_left_stiffness_matrix_x(:,:), global_da_left_stiffness_matrix_y(:,:)
        real(8), intent(in) :: global_a_stiffness_matrix_x(:,:), global_a_stiffness_matrix_y(:,:)
        real(8), intent(inout) :: p(:), p_old(:), p_new(:)

 
        integer :: itimestep, temp, i
        real(8) :: t_current, v2, inverse_mass_matrix(size(p)), dt2
        real(8) :: S(size(p)), F(size(p)), coor_of_gll_xy(ngll*ngll,2), gll_y(ngll)
        real(8) :: phi_x(size(p)), phi_y(size(p))
        real(8) :: N(ngll*ngll)
        integer :: node_order((nx_ele + 1)* (ny_ele + 1))
        integer :: ele_num
        integer :: total_nodes, nodes_x, nodes_y

        
        write(*,*) 'Starting time integration...'
        write(*,*) 'Time step: ', dt, ', Number of steps: ', nt
        write(*,*) 'Save interval: every ', save_interval, ' steps'
        
        S = 0.d0
        F = 0.d0
        phi_x = 0.d0
        phi_y = 0.d0

        ! 计算震源位置
        node_order = ordering_for_searching_source_location(coor_org)
        call search_for_source_element(source_x, source_y, dx, dy, coor_org, ele_org, node_order, ele_num)
        ! 计算S（x，y），在这几个节点上S(x,y)积分值为一，取值分布为拉格朗日基函数在震源点的取值
        coor_of_gll_xy = COOR(:,:,ele_num)
        ! print*, "ele_num", ele_num
        ! print*, "coor_of_gll_xy :", coor_of_gll_xy
        do i = 1, ngll
            gll_y(i) = coor_of_gll_xy((i-1)*ngll+1, 2)
            ! print*, "gllx, glly: ", coor_of_gll_xy(i,1), gll_y(i)
        end do 

        ! 求解物理空间节点坐标上的基函数在震源位置的取值
        call shape_func_2d_with_diff_gllx_glly(ngll, coor_of_gll_xy(1:ngll,1), gll_y, source_x, source_y, N)
        ! print*, "N: ", N
        do i = 1, ngll*ngll
        ! 在对应点，将N值赋值给S的对应点
            temp = ELE(ele_num, i)
            S(temp) = N(i)
        end do

        ! 计算网格信息用于输出
        total_nodes = size(p)
        nodes_x = nx_ele * (ngll - 1) + 1
        nodes_y = ny_ele * (ngll - 1) + 1
        inverse_mass_matrix = 1.0d0/mass_matrix
        dt2 = dt * dt
        v2 = v*v

        ! Time integration loop
        do itimestep = 1, nt
            t_current = itimestep * dt

            ! S(x,y)是在计算区域上各个点上的取值
            F = S * ricker_wavelet(t_current, f0)
                    
            ! 计算下一时间步
            call time_step_explicit(v2, dt2, inverse_mass_matrix, F, &
                        phi_x , phi_y, &
                        stiffness_matrix, p, p_old, p_new)
            ! 更新时间步
            p_old = p
            p = p_new

            ! p_new = (p + p_old)/2.0d0
            ! 更新记忆项
            call update_memory_terms(phi_x, phi_y, b, &
                                   global_da_left_stiffness_matrix_x, global_da_left_stiffness_matrix_y, &
                                   global_a_stiffness_matrix_x, global_a_stiffness_matrix_y, &
                                   inverse_mass_matrix, p_new)            

            ! 每隔 save_interval 步保存一次波场数据
            if (mod(itimestep, save_interval) == 0) then
                call save_pressure_field(total_nodes, p, nx_ele, ny_ele, ngll, itimestep)
            end if

        end do
        
        write(*,*) 'Time integration completed!'        
    end subroutine time_iter
    
    subroutine save_pressure_field(total_nodes, p, nx_ele, ny_ele, ngll, time_step)
        integer, intent(in) :: total_nodes, nx_ele, ny_ele, ngll, time_step
        real(8), intent(in) :: p(total_nodes)

        integer :: unit_num
        character(len=100) :: filename
        character(len=10) :: step_str

        write(step_str, '(I0.4)') time_step
        filename = 'pressure_field_' // trim(step_str) // '.bin'

        ! Open file in binary (unformatted) mode for faster I/O
        open(newunit=unit_num, file=trim(filename), status='replace', &
             form='unformatted', access='stream', action='write')

        ! Write metadata followed by the pressure array
        write(unit_num) nx_ele, ny_ele, ngll, total_nodes
        write(unit_num) p

        close(unit_num)
        write(*,*) '  Saved binary wave field at step ', time_step, ' to ', trim(filename)

    end subroutine save_pressure_field
    
    subroutine time_step_explicit(v2, dt2, inverse_mass_matrix, F, &
                        phi_x , phi_y, &
                        stiffness_matrix, p, p_old, p_new)
        real(8), intent(in) :: dt2, v2
        real(8), intent(in) :: inverse_mass_matrix(:), F(:), stiffness_matrix(:,:)
        real(8), intent(in) :: phi_x(:), phi_y(:)
        real(8), intent(inout) :: p(:), p_old(:), p_new(:)

        integer :: n, err
        real(8), allocatable :: a(:)
        
        n = size(p) 
        allocate(a(n), stat=err)
        if (err /= 0) print *, "a(n): Allocation request denied"
        ! Compute a = M^(-1) * (F - v^2 * K * p)
        a = F - inverse_mass_matrix * v2 * matmul(stiffness_matrix, p) &
            + v2 * (phi_x + phi_y )  

        ! Update using explicit central difference: p_new = 2*p - p_old + dt^2 * a
        p_new = 2*p - p_old + dt2 * a

        if (allocated(a)) deallocate(a, stat=err)
        if (err /= 0) print *, "a(n): Deallocation request denied"

    end subroutine time_step_explicit

    subroutine update_memory_terms(phi_x, phi_y, b, &
                                   global_da_left_stiffness_matrix_x, global_da_left_stiffness_matrix_y, &
                                   global_a_stiffness_matrix_x, global_a_stiffness_matrix_y, &
                                   inverse_mass_matrix, p)
        
        real(8), intent(inout) :: phi_x(:), phi_y(:)
        real(8), intent(in) :: b(:,:)
        real(8), intent(in) :: global_da_left_stiffness_matrix_x(:,:), global_da_left_stiffness_matrix_y(:,:)
        real(8), intent(in) :: global_a_stiffness_matrix_x(:,:), global_a_stiffness_matrix_y(:,:)
        real(8), intent(in) :: inverse_mass_matrix(:), p(:)

        ! phi 更新公式
        phi_x = b(:,1) * phi_x - inverse_mass_matrix * (matmul(global_da_left_stiffness_matrix_x, p) &
        + matmul(global_a_stiffness_matrix_x, p))
        
        phi_y = b(:,2) * phi_y - inverse_mass_matrix * (matmul(global_da_left_stiffness_matrix_y , p) &
        + matmul(global_a_stiffness_matrix_y, p))
    
    end subroutine update_memory_terms

end module mod_time_stepping