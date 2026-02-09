program main
    implicit none

    integer, parameter :: nx=200, nz=100, ni=20
    integer, parameter :: nt=800
    integer, parameter :: shot_interval=10
    integer, parameter :: n_shots = (nx - 2 * ni) / shot_interval
    integer, parameter :: n_rec = nx - 2 * ni

    integer :: travel_time
    real    :: Ts, Tg, Amplitude
    real, parameter :: dt = 0.004

    integer :: ix, iz, ishot, irec
    integer, dimension(n_shots) :: shot_x
    integer :: nz_in
    real, dimension(nz - ni, n_rec) :: image
    real, dimension(nz - ni, n_rec) :: tt_shot_map, tt_rec_map
    real, dimension(nt, n_rec) :: shotgather
    character(len=255) :: fname, result
    integer :: ix_min, ix_max, ix_rec

    character(len=100), parameter :: s_dir = "seismogram/"
    character(len=100), parameter :: t_dir = "traveltime/"

    ix_min = ni + 1
    ix_max = nx - ni
    nz_in = nz - ni

    image = 0.0
    result = "migration_result.bin"

    do ishot = ix_min, ix_max, shot_interval

        
        write(fname, '(A, "shot_", I3.3, ".bin")') trim(s_dir), ishot
        open(12, file=trim(fname), status='old', access='stream', form='unformatted')
        read(12) shotgather   
        close(12)

        write(fname, '(A, "tt_shot_", I3.3, ".bin")') trim(t_dir), ishot
        open(13, file=trim(fname), status='old', access='stream', form='unformatted')
        read(13) tt_shot_map
        close(13)

        do irec = 1, n_rec
            ix_rec = ix_min - 1 + irec

            write(fname, '(A, "tt_shot_", I3.3, ".bin")') trim(t_dir), ix_rec
            open(14, file=trim(fname), status='old', access='stream', form='unformatted')
            read(14) tt_rec_map
            close(14)

            do ix = 1, n_rec
                do iz = 1, nz_in
                    Ts = tt_shot_map(iz, ix)
                    Tg = tt_rec_map(iz, ix)
                    
                    travel_time = nint((Ts + Tg) / dt) + 1

                    if (travel_time >= 1 .and. travel_time <= nt) then
                        ! Amplitude = shotgather(irec, travel_time) 
                        Amplitude = shotgather(travel_time, irec)
                        image(iz, ix) = image(iz, ix) + Amplitude
                    end if
                end do
            end do
        end do
        write(*, '(A, I3)') "Processed Shot: ", ishot
    end do

    open(10, file=result, access='stream', form='unformatted', status='replace')
    write(10) image
    close(10)

contains
end program main
