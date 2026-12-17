module prec_parcel_source

    use precipitation_parcels, only : prec_parcels, n_prec_parcels
    use parameters, only: max_num_prec_parcels
    implicit none

contains

    subroutine add_prec_parcel(qrin,Nrin,seed_pos,ds,dt)
        integer :: i
        double precision, intent(in)    :: qrin, Nrin
        double precision, intent(in)    :: seed_pos(:)
        double precision, intent(in)    :: ds,dt

        if (n_prec_parcels >= max_num_prec_parcels) then
            print *, "Too many precipitation parcels"
            stop
        endif 

        i = n_prec_parcels + 1

        prec_parcels%qr(i) = qrin*dt
        prec_parcels%Nr(i) = Nrin*dt
        prec_parcels%volume(i) = ds*ds

        prec_parcels%position(1, i) = seed_pos(1)
        prec_parcels%position(2, i) = seed_pos(2)

        n_prec_parcels = i

    end subroutine add_prec_parcel

    subroutine seed_line(qrin,Nrin,start_line,end_line,prec_spacing,dt)

        integer :: i, n_dim

        double precision, intent(in) :: qrin
        double precision, intent(in) :: Nrin
        double precision, intent(in) :: start_line(:)
        double precision, intent(in) :: end_line(:)
        double precision, intent(in) :: prec_spacing
        double precision, intent(in) :: dt
        double precision :: pos(2)
        double precision :: dx, dy, L,t,ds
        integer :: n_points
    


        if (size(start_line) /= size(end_line)) then
        print *, "seed_line: start and end points have different dimensions"
        stop
        end if
        ! ==============================
        ! Line length
        ! ==============================
        dx = end_line(1) - start_line(1)
        dy = end_line(2) - start_line(2)
        L = sqrt(dx**2 + dy**2)
        ! ==============================
        !Number of parcels to seed along the line
        ! ==============================
        n_points = max(2, nint(L/prec_spacing) + 1)

        ! ==============================
        ! Spacing after rounding
        ! ==============================
        ds = 40!L/dble(n_points-1)

        do i = 1, n_points
                
            t = dble(i-1)/dble(n_points-1)
                
            do n_dim = 1, size(pos)
                pos(n_dim)= start_line(n_dim) + t*(end_line(n_dim)-start_line(n_dim))
            end do

            call add_prec_parcel(qrin,Nrin,pos,ds,dt)
        
        end do


    end subroutine seed_line

end module prec_parcel_source