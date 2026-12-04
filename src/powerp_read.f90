subroutine powerp_read

    use hydrograph_module, only : w_temp, sp_ob
    use powerplant_module
    use basin_module, only : bsn_cc

    implicit none

    character (len=80) :: titldum = ""  !          |title of file
    character (len=80) :: header = ""   !          |header of file
    integer :: eof = 0                  !          |end of file
    logical :: i_exist                  !          |check to determine if file exists
    character (len=500) :: line = ""    !          |data line of powerplant.dat
    integer :: ios = 0                  !          |status of the internal read
    integer :: i   = 0                  !          |counter
    integer :: isd = 0, ires = 0        !          |channel/reservoir number of the plant
    integer :: n_ch_pp = 0              !          |Counter of channels
    integer :: n_res_pp = 0             !          |counter of res

    allocate (ch_pp(0:sp_ob%chandeg))
    allocate (res_pp(0:sp_ob%res))

    inquire (file="powerplant.dat", exist=i_exist)
    if (.not. i_exist) then
        write (9003,*) "powerplant.dat not found: no power plants"
    else if (w_temp%method < 1) then
        write (9003,*) "powerplant.dat ignored: stream temperature method does not support powerplants"
    else
        open (105,file="powerplant.dat")
        read (105,*,iostat=eof) titldum
        read (105,*,iostat=eof) header

        do  !count powps
            read (105,'(a)',iostat=eof) line
            if (eof < 0) exit
            if (len_trim(line) > 0) pp_num = pp_num+1
        enddo

        allocate(pp(pp_num))
        rewind(105)
        read (105,*) titldum
        read (105,*) header

        do i = 1, pp_num !populate pp
            read (105,'(a)') line
            read (line,*,iostat=ios) pp(i)%id, pp(i)%name, pp(i)%obj_typ, pp(i)%obj_id, pp(i)%fuel,        &
                    pp(i)%cool, pp(i)%cap_mw, pp(i)%eta, pp(i)%cf, pp(i)%f_w, pp(i)%dt_cw, pp(i)%t_out_max,       &
                    pp(i)%t_riv_max, pp(i)%dt_riv_max, pp(i)%q_frac_max, pp(i)%yr_start, pp(i)%yr_end
            if(ios /= 0) then
                write (*,*) "powerplant.dat has a bad line (see log)"
                write (9003,*) "powerplant.dat has a bad line on powerplant", i
                write (9003,*) "Line:", trim(line)
                stop
            end if

            if (pp(i)%eta<=0 .or. pp(i)%eta>=1) then !It must be between 0 and 1
                write(9003,*) "Wrong eta value for plant",i
                write(*,*) "Wrong eta value for plant",i
                stop
            end if

            if (pp(i)%cool<=0 .or. pp(i)%cool>=5) then !It must be between 1 and 4
                write(9003,*) "Cooling type must be between 1 and 4. Correct value for plant",i
                write(*,*) "Cooling type must be between 1 and 4. Correct value for plant",i
                stop
            end if
            
            ! count plants per object
            select case(pp(i)%obj_typ)
                case("sdc")
                    isd = pp(i)%obj_id
                    if (isd>=1 .and. isd<=sp_ob%chandeg) then
                        ch_pp(isd)%num = ch_pp(isd)%num + 1
                    else
                        write (*,*) "Channel with id",isd,"connected to plant", pp(i)%id,"is outside of 1-number of channels"
                        write (9003,*) "Channel with id",isd,"connected to plant", pp(i)%id,"is outside of 1-number of channels"
                        stop
                    end if
                case("res")
                    ires = pp(i)%obj_id
                    if (ires>=1 .and. ires<=sp_ob%res) then
                        res_pp(ires)%num = res_pp(ires)%num + 1
                    else
                        write (*,*) "Reservoir with id",ires,"connected to plant", pp(i)%id,"is outside of 1-number of reservoirs"
                        write (9003,*) "Reservoir with id",ires,"connected to plant", pp(i)%id,"is outside of 1-number of reservoirs"
                        stop
                    end if
                
                case default
                        write (*,*) "Object type", pp(i)%obj_typ, "is not accepted. It should be 'res' or 'sdc."
                        write (9003,*) "Object type", pp(i)%obj_typ, "is not accepted. It should be 'res' or 'sdc."
                    stop
            end select
        enddo

        !allocate ipp array
        do i=1, sp_ob%chandeg
            if (ch_pp(i)%num>0) then
                allocate(ch_pp(i)%ipp(ch_pp(i)%num))
                ch_pp(i)%num = 0
                n_ch_pp = n_ch_pp + 1
            endif
        enddo
        
        do i=1, sp_ob%res
            if (res_pp(i)%num>0) then
                allocate(res_pp(i)%ipp(res_pp(i)%num))
                res_pp(i)%num = 0
                n_res_pp = n_res_pp + 1
            endif
        enddo
        
        ! fill ipp array
        do i=1, pp_num
            select case(pp(i)%obj_typ)
                case("sdc")
                    isd = pp(i)%obj_id
                    ch_pp(isd)%num = ch_pp(isd)%num + 1
                    ch_pp(isd)%ipp(ch_pp(isd)%num) = i

                case("res")
                    ires = pp(i)%obj_id
                    res_pp(ires)%num = res_pp(ires)%num + 1
                    res_pp(ires)%ipp(res_pp(ires)%num) = i  
            end select
        enddo
        write(9003,'(a,i0,a,i0,a,i0,a)') "Power plants read: ",pp_num," on ",n_ch_pp," channels and ",n_res_pp," reservoirs."
        write(*,'(a,i0,a,i0,a,i0,a)') "Power plants read: ",pp_num," on ",n_ch_pp," channels and ",n_res_pp," reservoirs."
        
        if (n_res_pp > 0 .and. bsn_cc%lake_evap /= 1) then
            write (*,*) "Warning: reservoir power plants are ignored (lake_evap /= 1, no air2water lake temperature)"
            write (9003,*) "Warning: reservoir power plants are ignored (lake_evap /= 1, no air2water lake temperature)"
        end if

        ! powerplant_day.txt: one line per active plant and day, written in time_control after call command   |Jose T 2026
        if (pp_num>0) then
            open (9151, file="powerplant_day.txt", recl=800)
            write (9151,'(a)') "power plant daily heat (stream temperature methods 1-2)"
            write (9151,'(a)') "t_in deg C;dt deg C;h_full MW;h_eff MW;curtail (0-1);usable (0-1)"
            write (9151,'(5a8,2x,a40,2a8,6a12)') "jday", "mon", "day", "yr", "id", "name", "obj_typ", "obj_id",     &
                "t_in", "h_full", "h_eff", "curtail", "usable", "dt"
        end if
        
        close (105)
    end if

    return  
end subroutine powerp_read