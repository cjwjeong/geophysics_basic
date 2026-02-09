program FEM_1D_TIME
    implicit none

    integer, parameter :: nx = 200, nt = 1000
    real :: dx, dt, xmax, tmax, vmax, fmax, v
    integer :: ix, it

    real, target :: u1(nx), u2(nx), u3(nx), f(nx)
    real :: M(3, 3), K(3, 3), w(nt), cal(3)
    real, pointer :: sub_u1(:), sub_u2(:), sub_f(:)

    dx = 0.005
    dt = 0.001
    xmax = 1.0
    tmax = 1.0
    vmax = 1.2
    v = vmax
    fmax = 25.0
    
    M = 0.0
    M(1, 1) = 1.0; M(2, 2) = 0.5; M(3, 3) = 1.0
    K = -1.0
    K(1, 1) = 1.0; K(3, 3) = 1.0; K(3, 1) = 0.0; K(1, 3) = 0.0; K(2, 2) = 2.0

    call fdgaus(w, fmax, dt, nt)
    f = 0.0
    f(nx/2) = 1.0

    open(10, file='FEM_1D_TIME_MODELING.dat', access='direct', form='unformatted', recl=4*nx)

    u1 = 0.0
    u2 = 0.0

    do it = 1, nt

        do ix = 2, nx-1
            sub_u1 => u1(ix-1:ix+1)
            sub_u2 => u2(ix-1:ix+1)
            !sub_u3 => u3(ix-1:ix+1)
            sub_f  => f(ix-1:ix+1)

            cal = 2.0 * sub_u2 - sub_u1 - ((dt**2) * 2.0 * (v**2) / dx) * &
                     matmul(M, (1.0/dx * matmul(K, sub_u2) - sub_f)) 
            
            u3(ix) = cal(2) + f(ix) * w(it)
        end do

        u1 = u2
        u2 = u3

        write(10, rec=it) (u3(ix), ix=1, nx)
    end do

    close(10)
    stop
end program FEM_1D_TIME

subroutine fdgaus(w, fmax, dt, nt)
    implicit none
    real :: w(*)
    real, intent(in) :: fmax, dt
    integer, intent(in) :: nt
    integer :: it
    real :: t0, t, pi
    pi = 4.0 * atan(1.0)
    t0 = 1.0 / fmax
    do it = 1, nt
        t = (it - 1) * dt - 4.0 * t0
        w(it) = (1.0 - 2.0 * (pi * fmax * t)**2) * exp(- (pi * fmax * t)**2)
    end do
end subroutine fdgaus