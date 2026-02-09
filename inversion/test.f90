subroutine calculate_seismogram_at_z(nx, nz, ni, dx, dz, tmax, v, fmax, z_target, seismogram)
  use umc2_iface, only: umc21i, umc2fa, umc2so
  implicit none

  integer, intent(in) :: nx, nz, ni
  real,    intent(in) :: dx, dz, tmax, fmax
  real,    intent(in) :: v(nx, nz)    
  real,    intent(in) :: z_target   
  
  real,    intent(out), allocatable :: seismogram(:,:)

  integer :: nt, nf, it, ix, iz, ifr, node, iz_target
  integer :: Y, lindex, lvalue
  real    :: dt, df, pi, w_real, alpha
  complex :: w
  
  real,    allocatable :: source(:), wk(:), nwk(:)
  complex, allocatable :: csource(:), x(:), val(:), f2(:), u_tmp(:)
  complex, allocatable :: green_at_z(:,:) 
  integer, allocatable :: iwk(:), niwk(:), row(:), col(:), ind(:), keep(:), icntl(:)

  complex, allocatable :: p_(:, :)
  
  real(8) :: cntl(10), rinfo(20)
  integer :: info(40)

  pi = acos(-1.0)
  alpha = log(100.0) / tmax
  
  dt = 1.0 / (2.0 * fmax) / 5.0 
  nt = nint(tmax / dt) + 1
  df = 1.0 / tmax
  nf = nint(fmax / df) + 1
  
  iz_target = nint(z_target / dz) + 1
  if (iz_target < 1 .or. iz_target > nz) then
      print *, "Error: Target Z is out of bounds!"
      return
  end if

  Y = nx * nz
  lindex = 200 * Y
  lvalue = 200 * Y

  allocate(seismogram(nx, nt))
  allocate(green_at_z(nx, nf))
  allocate(source(nt), csource(nt), x(Y), val(lvalue), f2(Y), u_tmp(nt))
  allocate(row(10 * Y), col(10 * Y), ind(lindex))
  allocate(wk(6 * nt + 150), iwk(6 * nt + 150), nwk(6 * nt + 150), niwk(6 * nt + 150))
  allocate(keep(20), icntl(20))

  source = 0.0
  call fdgaus(source, fmax, dt, nt)
  csource = cmplx(source, 0.0)
  call fftcc(csource, nt, iwk, wk)

  do ifr = 2, nf
    w_real = 2.0 * pi * real(ifr - 1) * df
    w = cmplx(w_real, alpha)

    call assemble_helemholtz_matrix(val, row, col, node, w, nx, nz, ni, dx, dz, v)
   
    ind(1:node) = row(1:node)
    ind(node + 1:2 * node) = col(1:node)

    call umc21i(keep, cntl, icntl)
    icntl(3) = 2
    icntl(6) = 1

    call umc2fa(Y, node, 0, .false., lvalue, lindex, val, ind, keep, cntl, icntl, info, rinfo)

    f2 = (0.0, 0.0)
    f2((nx / 2 - 1) * nz + 1) = (1.0, 0.0) 

    call umc2so(Y, 0, .false., lvalue, lindex, val, ind, keep, f2, x, val, cntl, icntl, info, rinfo)

    do ix = 1, nx
      green_at_z(ix, ifr) = x((ix - 1) * nz + iz_target)
    end do
  end do

  do ix = 1, nx
    u_tmp = (0.0, 0.0)
    do ifr = 1, nf
      u_tmp(ifr) = green_at_z(ix, ifr) * csource(ifr)
    end do
    do it = 2, nf
      u_tmp(nt - it + 2) = conjg(u_tmp(it))
    end do
    u_tmp = conjg(u_tmp)
    
    call fftcc(u_tmp, nt, niwk, nwk)

    do it = 1, nt
      p_(ix, it) = u_tmp(it) * exp(alpha * (it - 1) * dt) / nt
      
    end do
  end do

  deallocate(source, csource, x, val, f2, u_tmp, green_at_z, row, col, ind, wk, iwk, nwk, niwk, keep, icntl)

end subroutine calculate_seismogram_at_z