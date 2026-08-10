module prec_parcel_source

    use precipitation_parcels, only : prec_parcels, n_prec_parcels
    use parameters, only: max_num_prec_parcels
    implicit none

contains

    subroutine add_prec_parcel(qrin,Nrin,seed_pos,dt)
        integer :: i
        double precision, intent(in)    :: qrin, Nrin
        double precision, intent(in)    :: seed_pos(:)
        double precision, intent(in)    :: dt

        if (n_prec_parcels >= max_num_prec_parcels) then
            print *, "Too many precipitation parcels"
            stop
        endif 

        i = n_prec_parcels + 1

        prec_parcels%qr(i) = qrin*dt
        prec_parcels%Nr(i) = Nrin*dt
        prec_parcels%volume(i) = 10

        prec_parcels%position(1, i) = seed_pos(1)
        prec_parcels%position(2, i) = seed_pos(2)

        n_prec_parcels = i

    end subroutine add_prec_parcel

    subroutine seed_line(qrin,Nrin,start_line,end_line,n_points,dt)

        integer, intent(in) :: n_points
        integer :: i, n_dim

        double precision, intent(in) :: qrin
        double precision, intent(in) :: Nrin
        double precision, intent(in) :: start_line(:)
        double precision, intent(in) :: end_line(:)
        double precision, intent(in) :: dt
        double precision :: pos(2)
        double precision :: t
    

        if (n_points < 2) then
            print *, "seed line: n_points must be > 2"
        stop
        end if 

        if (size(start_line) /= size(end_line)) then
        print *, "seed_line: start and end points have different dimensions"
        stop
        end if

        do i = 1, n_points
                
            t = dble(i-1)/dble(n_points-1)
                
            do n_dim = 1, size(pos)
                pos(n_dim)= start_line(n_dim) + t*(end_line(n_dim)-start_line(n_dim))
            end do

            call add_prec_parcel(qrin,Nrin,pos,dt)
        
        end do


    end subroutine seed_line

end module prec_parcel_source