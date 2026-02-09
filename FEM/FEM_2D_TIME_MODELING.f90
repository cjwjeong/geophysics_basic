program FEM_2D_TIME_MODELING
    implicit none


    integer :: nx, nz, nt
    real :: xmax, dx, zmax, dz, tmax, dt, fmax, vmax
    integer :: ix, iz, it, i, j, node1, node2, node3, node4

    real, allocatable :: M(:, :), K(:, :), Ke(:, :), u1(:, :), u2(:, :), u3(:, :), f(:, :), w(:)
    integer, allocatable :: nodes(:)


    nx = 64
    nz = 64
    nt = 250
    xmax = 1.024
    dx = 0.016
    zmax = 1.024
    dz = 0.016
    tmax = 1.0
    dt = 0.004
    fmax = 10
    vmax = 2.0

    ix = 0
    iz = 0
    it = 0
    i = 0
    j = 0


    allocate(M(nx, nz), K(nx, nz), Ke(4, 4), u1(nx, nz), u2(nx, nz), u3(nx, nz), f(nx, nz), w(nt))
    allocate(nodes(4))


    ! mass matrix 만들기
    M = 0.0
    M(1, 1) = 1.0
    M(nx, nz) = 1.0
    do i=2, nx-1
        M(i, i) = 2.0
    end do 

    M = (dx ** 2)/(4 * vmax ** 2) * M

    ! stiffness matrix 만들기
    K = 0.0
    Ke = 0.0
    Ke = 1.0/6.0 * reshape([4.0, -1.0, -2.0, -1.0, -1.0, 4.0, -1.0, -2.0, -2.0, -1.0, 4.0, -1.0, -1.0, -2.0, -1.0, 4.0], [4, 4])

    do iz= 1, nz-1
        do ix=1, nx-1
            node1 = iz * nx + ix
            node2 = iz * nx + (ix + 1)
            node3 = (iz + 1) * nx + ix
            node4 = (iz + 1) * nx + (ix + 1)

            nodes = [node1, node2, node3, node4]

            do i=1, 4
                do j=1, 4
                    K(nodes(i), nodes(j)) = K(nodes(i), nodes(j)) + Ke(i, j)
                end do
            end do
        end do
    end do

    call invert_lumped_matrix(nx, M)

    call fdgaus(w, fmax, dt, nt)
    f = 0.0
    f(nx/2, 2) = 1.0


    open(10, file='FDM_2D_TIME_MODELING.dat', access='direct', form='unformatted', recl=4*nx)

    u1 = 0.0
    u2 = 0.0

    do it=1, nt
        u3 = 2 * u2 - u1 - matmul(M, ((dt ** 2)*(matmul(K, u2) - f))) + (vmax ** 2) * (dt ** 2) * f
        u1 = u2
        u2 = u3

        write(10, rec=it) (u3(ix, 2), ix=1, nx)
    end do

    close(10)
    stop
end program

! fdgaus 서브루틴 정의
subroutine fdgaus(w, fmax, dt, nt)
    implicit none
    real :: w(*)
    real, intent(in) :: fmax, dt
    integer, intent(in) :: nt

    integer :: it
    real :: t0, t, pi

    pi = 3.14159265
    t0 = 1.0 / fmax

    do it = 1, nt
        t = (it - 1) * dt - 4.0 * t0
        w(it) = (1.0 - 2.0 * (pi * fmax * t)**2) * exp(- (pi * fmax * t)**2)
    end do
end subroutine fdgaus

subroutine invert_lumped_matrix(n, A)
    implicit none
    integer, intent(in) :: n
    real, intent(inout) :: A(n,n)

    integer :: i, j
    real(8), parameter :: eps = 1.0d-14

    do i = 1, n
        if (abs(A(i,i)) < eps) then
            print *, "Error: singular lumped matrix at i =", i
            stop
        end if

        A(i,i) = 1.0d0 / A(i,i)

        do j = 1, n
            if (j /= i) then
                A(i,j) = 0.0d0
            end if
        end do
    end do
end subroutine invert_lumped_matrix
