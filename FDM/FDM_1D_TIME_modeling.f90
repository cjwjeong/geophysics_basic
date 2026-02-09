program FDM_1D_TIME_modeling
  implicit none

  ! 파라미터 설정
  integer, parameter :: nx = 200, nt = 1000
  real, parameter :: dx = 0.005, dt = 0.001, Xmax = 1.0, tmax = 1.0, vmax = 1.2, fmax = 25.0

  ! 변수 선언
  real :: u1(nx), u2(nx), u3(nx)
  real :: f(nx), w(nt)        
  integer :: ix, it           

  ! 소스 파형 호출
  call fdgaus(w, fmax, dt, nt)

  ! 소스 위치 선정
  do ix = 1, nx
      f(ix) = 0.0
  end do
  f(nx/2) = 1.0

  ! 출력 파일 열기 
  open(10, file='FDM_1D_modeling.dat', access='direct', form='unformatted', recl=4*nx)

  ! 초기화
  u1 = 0.0
  u2 = 0.0

  ! 메인 루프
  do it = 1, nt
    do ix = 2, nx - 1     
      u3(ix) = 2.0*u2(ix) - u1(ix) + (vmax*dt/dx)**2 * (u2(ix+1) - 2.0*u2(ix) + u2(ix-1))
      u3(ix) = u3(ix) + f(ix) * w(it)   
    end do

    ! 시간 업데이트
    u1 = u2
    u2 = u3

    ! 출력
    write(10, rec=it) (u3(ix), ix=1, nx)
  end do

  close(10)
  stop
end program FDM_1D_TIME_modeling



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
