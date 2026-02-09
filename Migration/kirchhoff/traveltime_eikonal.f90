program eikonal_ring_solver
    implicit none
    
    integer, parameter :: nx = 2301, nz = 751
    integer, parameter :: s_x = 1150, s_z = 2      
    real, parameter    :: h = 4.0             
    character(len=*), parameter :: fn_in = '/home/jwjeong2187/modeling/geophysics_basic/Migration/kirchhoff/dataset/marmousi_vp.bin'
    character(len=*), parameter :: fn_out = 'tt_result.dat'
    
    integer :: ix, iz, iring, k, cal_k
    integer :: target_z, target_x
    integer :: r, l, cal_z, cal_x, i, j
    integer :: n_max, n_min
    real :: change_before, change_after

    integer, allocatable :: up_max_z(:), up_max_x(:), up_min_z(:), up_min_x(:)
    integer, allocatable :: down_max_z(:), down_max_x(:), down_min_z(:), down_min_x(:)
    integer, allocatable :: left_max_z(:), left_max_x(:), left_min_z(:), left_min_x(:)
    integer, allocatable :: right_max_z(:), right_max_x(:), right_min_z(:), right_min_x(:)
    
    real, allocatable :: v(:,:), s(:,:), tt(:,:)

    allocate(v(nz, nx), s(nz, nx), tt(nz, nx))

    call init_alloc_arrays()

    open(12, file=fn_in, status='old', access='stream', form='unformatted')
    read(12) v  
    close(12)
   
    ! 느리기 격자
    s = 1.0 / v

    tt = huge(1.0) 

    if (s_z >= 1 .and. s_z <= nz .and. s_x >= 1 .and. s_x <= nx) then
        tt(s_z, s_x) = 0.0
    else
        print *, "소스가 배열 초과 범위에 있음"
        stop
    end if

    if (s_z-1 >= 1)  tt(s_z-1, s_x) = h * s(s_z, s_x)
    if (s_z+1 <= nz) tt(s_z+1, s_x) = h * s(s_z, s_x)
    if (s_x-1 >= 1)  tt(s_z, s_x-1) = h * s(s_z, s_x)
    if (s_x+1 <= nx) tt(s_z, s_x+1) = h * s(s_z, s_x)

    print *, "계산 시작"
    
    do iring = 1, max(nx, nz)
        if (mod(iring, 200) == 0) print *, iring

        cal_k = iring
        call reset_alloc_arrays() 

        
        if (s_z + cal_k > nz .and. s_z - cal_k < 1 .and. &
            s_x + cal_k > nx .and. s_x - cal_k < 1) exit

        target_z = s_z - cal_k
        if (target_z >= 1) then
            do ix = s_x - cal_k + 1, s_x + cal_k - 1
                if (ix < 2 .or. ix > nx-1) cycle
                change_after  = tt(target_z, ix+1) - tt(target_z, ix)
                change_before = tt(target_z, ix) - tt(target_z, ix-1)
                if (change_after * change_before < 0) then
                    if (change_after > 0) then
                        call append_idx(up_min_z, target_z); call append_idx(up_min_x, ix)
                    else 
                        call append_idx(up_max_z, target_z); call append_idx(up_max_x, ix)
                    end if
                end if 
            end do
        end if

        target_z = s_z + cal_k
        if (target_z <= nz) then
            do ix = s_x - cal_k + 1, s_x + cal_k - 1
                if (ix < 2 .or. ix > nx-1) cycle
                change_after  = tt(target_z, ix+1) - tt(target_z, ix)
                change_before = tt(target_z, ix) - tt(target_z, ix-1)
                if (change_after * change_before < 0) then
                    if (change_after > 0) then
                        call append_idx(down_min_z, target_z); call append_idx(down_min_x, ix)
                    else
                        call append_idx(down_max_z, target_z); call append_idx(down_max_x, ix)
                    end if
                end if
            end do
        end if

        target_x = s_x + cal_k
        if (target_x <= nx) then
            do iz = s_z - cal_k + 1, s_z + cal_k - 1
                if (iz < 2 .or. iz > nz-1) cycle
                change_after  = tt(iz+1, target_x) - tt(iz, target_x)
                change_before = tt(iz, target_x) - tt(iz-1, target_x)
                if (change_after * change_before < 0) then
                    if (change_after > 0) then
                        call append_idx(right_min_z, iz); call append_idx(right_min_x, target_x)
                    else
                        call append_idx(right_max_z, iz); call append_idx(right_max_x, target_x)
                    end if
                end if
            end do
        end if

        target_x = s_x - cal_k
        if (target_x >= 1) then
            do iz = s_z - cal_k + 1, s_z + cal_k - 1
                if (iz < 2 .or. iz > nz-1) cycle
                change_after  = tt(iz+1, target_x) - tt(iz, target_x)
                change_before = tt(iz, target_x) - tt(iz-1, target_x)
                if (change_after * change_before < 0) then
                    if (change_after > 0) then
                        call append_idx(left_min_z, iz); call append_idx(left_min_x, target_x)
                    else
                        call append_idx(left_max_z, iz); call append_idx(left_max_x, target_x)
                    end if
                end if
            end do
        end if

        call calc_min_front(up_min_z,    up_min_x,    -1,  0, nx, nz, h, s, tt)
        call calc_min_front(down_min_z,  down_min_x,   1,  0, nx, nz, h, s, tt)
        call calc_min_front(right_min_z, right_min_x,  0,  1, nx, nz, h, s, tt)
        call calc_min_front(left_min_z,  left_min_x,   0, -1, nx, nz, h, s, tt)

        target_z = s_z - cal_k
        if (target_z > 1) then
            n_max = size(up_max_z); n_min = size(up_min_z)
            do i = 1, n_min
                cal_z = up_min_z(i); cal_x = up_min_x(i)
                
                r = s_x + cal_k
                do j = 1, n_max
                    if (cal_x < up_max_x(j)) then; r = up_max_x(j); exit; end if
                end do
                do j = cal_x, r - 1
                    if (j+1 <= nx) call update_point(cal_z-1, j+1, cal_z, j, h, s, tt)
                end do
                
                l = s_x - cal_k
                do j = n_max, 1, -1
                    if (cal_x > up_max_x(j)) then; l = up_max_x(j); exit; end if
                end do
                do j = cal_x, l + 1, -1
                    if (j-1 >= 1) call update_point(cal_z-1, j-1, cal_z, j, h, s, tt)
                end do
            end do
        end if

        target_z = s_z + cal_k
        if (target_z < nz) then
            n_max = size(down_max_z); n_min = size(down_min_z)
            do i = 1, n_min
                cal_z = down_min_z(i); cal_x = down_min_x(i)
                
                r = s_x + cal_k
                do j = 1, n_max
                    if (cal_x < down_max_x(j)) then; r = down_max_x(j); exit; end if
                end do
                do j = cal_x, r - 1
                    if (j+1 <= nx) call update_point(cal_z+1, j+1, cal_z, j, h, s, tt)
                end do
                
                l = s_x - cal_k
                do j = n_max, 1, -1
                    if (cal_x > down_max_x(j)) then; l = down_max_x(j); exit; end if
                end do
                do j = cal_x, l + 1, -1
                    if (j-1 >= 1) call update_point(cal_z+1, j-1, cal_z, j, h, s, tt)
                end do
            end do
        end if

        target_x = s_x - cal_k
        if (target_x > 1) then
            n_max = size(left_max_z); n_min = size(left_min_z)
            do i = 1, n_min
                cal_z = left_min_z(i); cal_x = left_min_x(i)
                
                r = s_z + cal_k
                do j = 1, n_max
                    if (cal_z < left_max_z(j)) then; r = left_max_z(j); exit; end if
                end do
                do j = cal_z, r - 1
                    if (j+1 <= nz) call update_point(j+1, cal_x-1, j, cal_x, h, s, tt)
                end do
                
                l = s_z - cal_k
                do j = n_max, 1, -1
                    if (cal_z > left_max_z(j)) then; l = left_max_z(j); exit; end if
                end do
                do j = cal_z, l + 1, -1
                    if (j-1 >= 1) call update_point(j-1, cal_x-1, j, cal_x, h, s, tt)
                end do
            end do
        end if

        target_x = s_x + cal_k
        if (target_x < nx) then
            n_max = size(right_max_z); n_min = size(right_min_z)
            do i = 1, n_min
                cal_z = right_min_z(i); cal_x = right_min_x(i)
                
                r = s_z + cal_k
                do j = 1, n_max
                    if (cal_z < right_max_z(j)) then; r = right_max_z(j); exit; end if
                end do
                do j = cal_z, r - 1
                    if (j+1 <= nz) call update_point(j+1, cal_x+1, j, cal_x, h, s, tt)
                end do
                
                l = s_z - cal_k
                do j = n_max, 1, -1
                    if (cal_z > right_max_z(j)) then; l = right_max_z(j); exit; end if
                end do
                do j = cal_z, l + 1, -1
                    if (j-1 >= 1) call update_point(j-1, cal_x+1, j, cal_x, h, s, tt)
                end do
            end do
        end if


        call update_edges(s_z, s_x, cal_k, nx, nz, h, s, tt)
        call fill_gaps_on_ring(s_z, s_x, cal_k, nx, nz, h, s, tt)

    end do

    open(10, file=fn_out, access='direct', form='unformatted', recl=4 * nz)
    do ix = 1, nx
        write(10, rec=ix) (tt(iz, ix), iz = 1, nz)
    end do
    close(10)
    print *, "계산 완료", fn_out

    deallocate(v, s, tt)
    deallocate(up_max_z, up_max_x, up_min_z, up_min_x)
    deallocate(down_max_z, down_max_x, down_min_z, down_min_x)
    deallocate(left_max_z, left_max_x, left_min_z, left_min_x)
    deallocate(right_max_z, right_max_x, right_min_z, right_min_x)

contains
    subroutine update_point(nz_new, nx_new, nz_src, nx_src, h, s, tt)
        integer, intent(in) :: nz_new, nx_new, nz_src, nx_src
        real, intent(in) :: h
        real, intent(in) :: s(nz, nx)
        real, intent(inout) :: tt(nz, nx)
        
        real :: diff, hstt, val_new
        diff = tt(nz_src, nx_new) - tt(nz_new, nx_src)
        

        hstt = 2.0 * (h * s(nz_new, nx_new))**2 - diff**2
        
        if (hstt >= 0.0) then
            val_new = tt(nz_src, nx_src) + sqrt(hstt) ! 2 * sqrt로 하면 파란책 방식
            
             val_new = 0.5 * (tt(nz_src, nx_new) + tt(nz_new, nx_src) + &
                       sqrt(2.0*(h*s(nz_new, nx_new))**2 - (tt(nz_src, nx_new)-tt(nz_new, nx_src))**2))
        else
            val_new = min(tt(nz_src, nx_new), tt(nz_new, nx_src)) + h * s(nz_new, nx_new)
        end if

        if (val_new < tt(nz_new, nx_new)) then
            tt(nz_new, nx_new) = val_new
        end if
    end subroutine update_point

    subroutine fill_gaps_on_ring(sz, sx, k, nx, nz, h, s, tt)
        integer, intent(in) :: sz, sx, k, nx, nz
        real, intent(in) :: h
        real, intent(in) :: s(nz, nx)
        real, intent(inout) :: tt(nz, nx)
        integer :: ix, iz, tz, tx
        real, parameter :: big_val = 1.0e10
        
        tz = sz - k
        if (tz >= 1) then
            do ix = sx - k, sx + k
                if (ix < 1 .or. ix > nx) cycle
                if (tt(tz, ix) > big_val .and. tz+1 <= nz) tt(tz, ix) = tt(tz+1, ix) + h*s(tz, ix)
            end do
        end if

        tz = sz + k
        if (tz <= nz) then
            do ix = sx - k, sx + k
                if (ix < 1 .or. ix > nx) cycle
                if (tt(tz, ix) > big_val .and. tz-1 >= 1) tt(tz, ix) = tt(tz-1, ix) + h*s(tz, ix)
            end do
        end if

        tx = sx - k
        if (tx >= 1) then
            do iz = sz - k, sz + k
                if (iz < 1 .or. iz > nz) cycle
                if (tt(iz, tx) > big_val .and. tx+1 <= nx) tt(iz, tx) = tt(iz, tx+1) + h*s(iz, tx)
            end do
        end if

        tx = sx + k
        if (tx <= nx) then
            do iz = sz - k, sz + k
                if (iz < 1 .or. iz > nz) cycle
                if (tt(iz, tx) > big_val .and. tx-1 >= 1) tt(iz, tx) = tt(iz, tx-1) + h*s(iz, tx)
            end do
        end if
    end subroutine fill_gaps_on_ring

    subroutine calc_min_front(min_z, min_x, dz, dx, nx, nz, h, s, tt)
        integer, allocatable, intent(in) :: min_z(:), min_x(:)
        integer, intent(in) :: dz, dx, nx, nz
        real, intent(in) :: h
        real, intent(in) :: s(nz, nx)
        real, intent(inout) :: tt(nz, nx)
        integer :: i, cz, cx, nz_t, nx_t
        real :: term, val_new

        if (.not. allocated(min_z)) return

        do i = 1, size(min_z)
            cz = min_z(i); cx = min_x(i)
            nz_t = cz + dz; nx_t = cx + dx
            
            if (nz_t < 1 .or. nz_t > nz .or. nx_t < 1 .or. nx_t > nx) cycle
            
            if (dx == 0) then 
                if (cx-1 >= 1 .and. cx+1 <= nx) then
                    term = (h*s(nz_t, cx))**2 - 0.25*(tt(cz, cx-1)-tt(cz, cx+1))**2
                    if (term >= 0) then
                        val_new = tt(cz, cx) + sqrt(term)
                        if (val_new < tt(nz_t, nx_t)) tt(nz_t, nx_t) = val_new
                    end if
                end if
            else 
                if (cz-1 >= 1 .and. cz+1 <= nz) then
                    term = (h*s(cz, nx_t))**2 - 0.25*(tt(cz-1, cx)-tt(cz+1, cx))**2
                    if (term >= 0) then
                        val_new = tt(cz, cx) + sqrt(term)
                        if (val_new < tt(nz_t, nx_t)) tt(nz_t, nx_t) = val_new
                    end if
                end if
            end if
        end do
    end subroutine calc_min_front

    subroutine update_edges(sz, sx, k, nx, nz, h, s, tt)
        integer, intent(in) :: sz, sx, k, nx, nz
        real, intent(in) :: h
        real, intent(in) :: s(nz, nx)
        real, intent(inout) :: tt(nz, nx)

        if (sz-k-1>=1 .and. sx+k+1<=nx) call update_point(sz-k-1, sx+k+1, sz-k, sx+k, h, s, tt)
        if (sz+k+1<=nz .and. sx+k+1<=nx) call update_point(sz+k+1, sx+k+1, sz+k, sx+k, h, s, tt)
        if (sz+k+1<=nz .and. sx-k-1>=1) call update_point(sz+k+1, sx-k-1, sz+k, sx-k, h, s, tt)
        if (sz-k-1>=1 .and. sx-k-1>=1) call update_point(sz-k-1, sx-k-1, sz-k, sx-k, h, s, tt)
    end subroutine update_edges

    subroutine append_idx(arr, idx)
        integer, allocatable, intent(inout) :: arr(:)
        integer, intent(in) :: idx
        integer, allocatable :: tmp(:)
        integer :: n
        if (.not. allocated(arr)) then
            allocate(arr(1)); arr(1) = idx; return
        end if
        n = size(arr)
        allocate(tmp(n+1))
        tmp(1:n) = arr
        tmp(n+1) = idx
        call move_alloc(tmp, arr)
    end subroutine append_idx

    subroutine init_alloc_arrays()
        allocate(up_max_z(0), up_max_x(0), up_min_z(0), up_min_x(0))
        allocate(down_max_z(0), down_max_x(0), down_min_z(0), down_min_x(0))
        allocate(left_max_z(0), left_max_x(0), left_min_z(0), left_min_x(0))
        allocate(right_max_z(0), right_max_x(0), right_min_z(0), right_min_x(0))
    end subroutine

    subroutine reset_alloc_arrays()
        deallocate(up_max_z, up_max_x, up_min_z, up_min_x)
        deallocate(down_max_z, down_max_x, down_min_z, down_min_x)
        deallocate(left_max_z, left_max_x, left_min_z, left_min_x)
        deallocate(right_max_z, right_max_x, right_min_z, right_min_x)
        call init_alloc_arrays()
    end subroutine

end program eikonal_ring_solver