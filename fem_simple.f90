program fem_for_acoustic_equation
    use mod_mesh
    use mod_gll
    use mod_reorder_with_gll
    use mod_matrices
    use mod_time_stepping
    use mod_compute_memory_matrices
    implicit none

    ! Domain parameters
    real(8) :: xmin, xmax, ymin, ymax

    ! Mesh parameters
    integer :: nx, ny, nx_ele, ny_ele
    real(8) :: dx, dy
    ! PML parameters
    integer :: num_pml_layers
    integer :: num_of_ele_per_pml_layer
    real(8) :: x01, x02, y01, y02, L_pml, dmax, alpha
    integer :: n


    ! Coordinates (original mesh with corner nodes only)
    real(8), allocatable :: coor_org(:,:)
    integer, allocatable :: ele_org(:,:)

    ! GLL integration parameters
    integer :: ngll
    real(8), allocatable :: gll(:), wgll(:)
    real(8), allocatable :: weight_matrix(:,:)

    ! Reordered mesh with GLL nodes
    real(8), allocatable :: COOR(:,:,:)
    integer, allocatable :: ELE(:,:)

    ! Material properties
    real(8) :: vp

    ! Time parameters
    real(8) :: dt, T, t_current
    integer :: nt
    real(8) :: cfl_number

    ! Source parameters
    real(8) :: source_x, source_y, f0

    ! Unknowns
    real(8), allocatable :: p(:)
    real(8), allocatable :: p_old(:)
    real(8), allocatable :: p_new(:)

    ! Mass and stiffness matrices
    real(8), allocatable :: mass_matrix(:)
    real(8), allocatable :: stiffness_matrix(:,:)

    ! Memory matrices for time-stepping
    real(8), allocatable :: global_da_left_stiffness_matrix_x(:,:)
    real(8), allocatable :: global_da_left_stiffness_matrix_y(:,:)
    real(8), allocatable :: global_a_stiffness_matrix_x(:,:)
    real(8), allocatable :: global_a_stiffness_matrix_y(:,:)
    real(8), allocatable :: b(:,:)

    ! Sparse triplets extracted from memory matrices
    integer, allocatable :: da_x_row_idx(:), da_x_col_idx(:)
    integer, allocatable :: da_y_row_idx(:), da_y_col_idx(:)
    integer, allocatable :: a_x_row_idx(:), a_x_col_idx(:)
    integer, allocatable :: a_y_row_idx(:), a_y_col_idx(:)
    real(8), allocatable :: da_x_values(:), da_y_values(:)
    real(8), allocatable :: a_x_values(:), a_y_values(:)
    integer :: da_x_nnz, da_y_nnz, a_x_nnz, a_y_nnz

    ! Control parameters
    ! integer :: i
    integer :: total_nodes
    ! integer :: current_step

    ! Output file
    ! integer :: output_unit
    integer :: save_interval
    ! character(len=100) :: output_filename

    call initialize_parameters()

    ! Generate original mesh (corner nodes only)
    call generate_mesh(xmin, xmax, ymin, ymax, nx, ny, dx, dy, coor_org, ele_org)

    ! Compute GLL points and weights
    allocate(gll(ngll))
    allocate(wgll(ngll))
    allocate(weight_matrix(ngll, ngll))
    call compute_gll(ngll, gll, wgll)
    weight_matrix = matmul(reshape(wgll, [ngll, 1]), reshape(wgll, [1, ngll]))
    ! Reorder mesh to include GLL nodes
    ! Note: reorder_with_gll expects unit counts, not node counts
    allocate(COOR(ngll*ngll, 2, nx_ele * ny_ele))
    allocate(ELE(nx_ele * ny_ele, ngll*ngll))
    
    call reorder_with_gll(nx_ele, ny_ele, coor_org, ele_org, ngll, gll, COOR, ELE)
    
    ! Assemble stiffness and mass matrices
    ! Note: assemble_stiffness_matrix expects unit counts, not node counts
    total_nodes = (nx_ele * (ngll-1) + 1) * (ny_ele * (ngll-1) + 1)
    allocate(stiffness_matrix(total_nodes, total_nodes))
    allocate(mass_matrix(total_nodes))

    call assemble_stiffness_matrix(nx_ele, nx_ele, coor_org, ele_org, ELE, ngll, gll, wgll, &
                                  stiffness_matrix, mass_matrix)

    allocate(global_da_left_stiffness_matrix_x(total_nodes, total_nodes))
    allocate(global_da_left_stiffness_matrix_y(total_nodes, total_nodes))
    allocate(global_a_stiffness_matrix_x(total_nodes, total_nodes))
    allocate(global_a_stiffness_matrix_y(total_nodes, total_nodes))
    allocate(b(total_nodes, 2))                              
    
    call assemble_memory_matrices(x01, x02, y01, y02, dt, L_pml, n, dmax, alpha, &
                                ngll, gll, weight_matrix, nx_ele, ny_ele, &
                                coor_org, COOR, ele_org, ELE, &
                                global_da_left_stiffness_matrix_x, &
                                global_da_left_stiffness_matrix_y, &
                                global_a_stiffness_matrix_x, &
                                global_a_stiffness_matrix_y, &
                                b)                                    
    print*, "Memory matrices assembled."

    ! Extract nonzeros (triplet format) for later sparse operations
    call extract_nonzeros(global_da_left_stiffness_matrix_x, da_x_row_idx, da_x_col_idx, da_x_values, da_x_nnz)
    call extract_nonzeros(global_da_left_stiffness_matrix_y, da_y_row_idx, da_y_col_idx, da_y_values, da_y_nnz)
    call extract_nonzeros(global_a_stiffness_matrix_x, a_x_row_idx, a_x_col_idx, a_x_values, a_x_nnz)
    call extract_nonzeros(global_a_stiffness_matrix_y, a_y_row_idx, a_y_col_idx, a_y_values, a_y_nnz)

    print*, "nnz(global_da_left_stiffness_matrix_x) = ", da_x_nnz
    print*, "nnz(global_da_left_stiffness_matrix_y) = ", da_y_nnz
    print*, "nnz(global_a_stiffness_matrix_x) = ", a_x_nnz
    print*, "nnz(global_a_stiffness_matrix_y) = ", a_y_nnz
    ! Initialize fields
    allocate(p(total_nodes))
    allocate(p_old(total_nodes))
    allocate(p_new(total_nodes))
    p = 0.0d0
    p_old = 0.0d0
    p_new = 0.0d0

    ! Time integration
    call time_iter(f0, vp, dt, nt, nx_ele, ny_ele, ngll, mass_matrix, stiffness_matrix, &
                        b, &
                        da_x_row_idx, da_x_col_idx, da_x_values, &
                        da_y_row_idx, da_y_col_idx, da_y_values, &
                        a_x_row_idx, a_x_col_idx, a_x_values, &
                        a_y_row_idx, a_y_col_idx, a_y_values, &
                        p, p_old, p_new, source_x, source_y, dx, dy, coor_org, ele_org, COOR, ELE, save_interval)
    
    ! Output final pressure field
    ! call output_results(total_nodes, p, nx_ele, ny_ele, ngll)

    call clean_up()

    write(*,*) 'Simulation completed successfully!'

contains

    subroutine initialize_parameters()
        ! Domain parameters
        xmin = 0.0d0
        xmax = 800.0d0
        ymin = 0.0d0
        ymax = 800.0d0

        vp = 3430.0d0

        ! Source parameters
        source_x = xmax / 2.d0  ! source x position
        source_y = ymax / 2.d0  ! source y position
        f0 = 25.0d0       ! source frequency (Hz)

        print*, "lamda = ", (vp / f0)

        ! Mesh parameters
        nx = 27
        ny = 27
        nx_ele = nx - 1
        ny_ele = ny - 1


        ! GLL integration parameters
        ngll = 5

        ! Calculate dx and dy for CFL condition
        dx = (xmax - xmin) / nx_ele / (ngll - 1)
        dy = (ymax - ymin) / ny_ele / (ngll - 1)
        print*, "lamda / dx = ", (vp / f0) / dx

            
        ! pml 相关参数 : dx = dmax * ((x-x02)/L_pml)**n
        num_pml_layers = 1
        num_of_ele_per_pml_layer = 1
        L_pml = num_pml_layers * num_of_ele_per_pml_layer * ((xmax - xmin) / nx_ele)
        x01 = xmin + L_pml
        x02 = xmax - L_pml
        y01 = ymin + L_pml
        y02 = ymax - L_pml
        n = 2
        ! dmax = 90.0d0
        dmax =  6.8 * 3 * vp  / (2.0d0 * L_pml) 
        print*, "dmax = ", dmax
        ! alpha = 4 * f0
        alpha = dmax
        print*, "alpha = ", alpha
        print*, "dmax/(dmax+alpha) :", dmax/(dmax+alpha)

        print*, "L_pml = ", L_pml

        ! Material properties (air at room temperature)
        ! rho = 1.225d0    ! density (kg/m^3)
        ! vp = 343.0d0     ! acoustic wave speed (m/s)
        ! kappa = rho * vp * vp  ! bulk modulus

        
        ! Time parameters
        T = 1.20d0        ! total simulation time (s)
        cfl_number = 0.38d0 

        dt = cfl_number * min(dx, dy) / vp 
        print*, "dt, dx: ", dt, dx
        nt = T / dt 
        t_current = 0.0d0

        ! Save interval for wave field output (save every N time steps)
        save_interval = 60

        write(*,*) '========================================'
        write(*,*) 'Parameters initialized:'
        write(*,*) '========================================'
        write(*,*) 'Domain: [', xmin, ',', xmax, '] x [', ymin, ',', ymax, ']'
        write(*,*) 'Mesh: ', nx, 'x', ny, ' elements'
        write(*,*) 'GLL points: ', ngll, 'x', ngll
        ! write(*,*) 'Material: rho=', rho, ', vp=', vp, ', kappa=', kappa
        write(*,*) 'Source: x=', source_x, ', y=', source_y, ', f0=', f0
        write(*,*) 'Time: dt=', dt, ', nt=', nt, ', T=', T
        write(*,*) 'Save interval: every ', save_interval, ' steps'
        write(*,*) '========================================'

    end subroutine initialize_parameters

    subroutine clean_up()
        ! Deallocate arrays
        if (allocated(coor_org)) deallocate(coor_org)
        if (allocated(ele_org)) deallocate(ele_org)
        if (allocated(gll)) deallocate(gll)
        if (allocated(wgll)) deallocate(wgll)
        if (allocated(COOR)) deallocate(COOR)
        if (allocated(ELE)) deallocate(ELE)
        if (allocated(p)) deallocate(p)
        if (allocated(p_old)) deallocate(p_old)
        if (allocated(p_new)) deallocate(p_new)
        if (allocated(mass_matrix)) deallocate(mass_matrix)
        if (allocated(stiffness_matrix)) deallocate(stiffness_matrix)
        if (allocated(global_da_left_stiffness_matrix_x)) deallocate(global_da_left_stiffness_matrix_x)
        if (allocated(global_da_left_stiffness_matrix_y)) deallocate(global_da_left_stiffness_matrix_y)
        if (allocated(global_a_stiffness_matrix_x)) deallocate(global_a_stiffness_matrix_x)
        if (allocated(global_a_stiffness_matrix_y)) deallocate(global_a_stiffness_matrix_y)
        if (allocated(b)) deallocate(b)
        if (allocated(da_x_row_idx)) deallocate(da_x_row_idx)
        if (allocated(da_x_col_idx)) deallocate(da_x_col_idx)
        if (allocated(da_x_values)) deallocate(da_x_values)
        if (allocated(da_y_row_idx)) deallocate(da_y_row_idx)
        if (allocated(da_y_col_idx)) deallocate(da_y_col_idx)
        if (allocated(da_y_values)) deallocate(da_y_values)
        if (allocated(a_x_row_idx)) deallocate(a_x_row_idx)
        if (allocated(a_x_col_idx)) deallocate(a_x_col_idx)
        if (allocated(a_x_values)) deallocate(a_x_values)
        if (allocated(a_y_row_idx)) deallocate(a_y_row_idx)
        if (allocated(a_y_col_idx)) deallocate(a_y_col_idx)
        if (allocated(a_y_values)) deallocate(a_y_values)

        write(*,*) 'Memory cleaned up'
    end subroutine clean_up

    subroutine extract_nonzeros(matrix, row_idx, col_idx, values, nnz, tol)
        real(8), intent(in) :: matrix(:,:)
        integer, allocatable, intent(out) :: row_idx(:), col_idx(:)
        real(8), allocatable, intent(out) :: values(:)
        integer, intent(out) :: nnz
        real(8), intent(in), optional :: tol

        integer :: i, j, nrow, ncol, k
        real(8) :: threshold

        nrow = size(matrix, 1)
        ncol = size(matrix, 2)
        threshold = 1.0d-14
        if (present(tol)) threshold = tol

        nnz = 0
        do i = 1, nrow
            do j = 1, ncol
                if (abs(matrix(i, j)) > threshold) nnz = nnz + 1
            end do
        end do

        allocate(row_idx(nnz), col_idx(nnz), values(nnz))
        k = 0
        do i = 1, nrow
            do j = 1, ncol
                if (abs(matrix(i, j)) > threshold) then
                    k = k + 1
                    row_idx(k) = i
                    col_idx(k) = j
                    values(k) = matrix(i, j)
                end if
            end do
        end do

    end subroutine extract_nonzeros

end program fem_for_acoustic_equation