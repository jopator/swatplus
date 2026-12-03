      subroutine ch_read_temp
      
      use basin_module
      use input_file_module
      use maximum_data_module
      use channel_data_module
      use hydrograph_module

      implicit none
      
      character (len=80) :: titldum = "" !          |title of file
      character (len=80) :: header = ""  !          |header of file
      integer :: eof = 0               !          |end of file
      integer :: imax = 0              !units     |description
      logical :: i_exist               !          |check to determine if file exists
      character (len=500) :: line = ""   !          |data line of temperature.cha
      integer :: ios = 0               !          |status of the internal read
      type (water_temperature_data) :: wt_def   !  |default parameters

      eof = 0
      imax = 0
      
      inquire (file=in_cha%temp, exist=i_exist)
      if (.not. i_exist .or. in_cha%temp == "null") then
        imax = 0    !allocate (w_temp(0:0))
      else   
        do
          open (105,file=in_cha%temp)
          read (105,*,iostat=eof) titldum
          if (eof < 0) exit
          read (105,*,iostat=eof) header
          if (eof < 0) exit
          !! read the data line as text: 13 fields (stream temperature model, Jose T 2026), else the original
          !! 7 fields (method 0)
          read (105,'(a)',iostat=eof) line
          if (eof < 0) exit
          read (line,*,iostat=ios) w_temp%name, w_temp%sno_mlt, w_temp%gw, w_temp%sur_lat, w_temp%airlag_d,       &
            w_temp%hex_coef1, w_temp%hex_coef2, w_temp%method, w_temp%k_fick, w_temp%eps_fick, w_temp%tw_min,      &
            w_temp%lapse, w_temp%diag, w_temp%lk_mix

          if (ios /= 0) then !try just 13 fields
            w_temp = wt_def
            read (line,*,iostat=ios) w_temp%name, w_temp%sno_mlt, w_temp%gw, w_temp%sur_lat, w_temp%airlag_d,       &
              w_temp%hex_coef1, w_temp%hex_coef2, w_temp%method, w_temp%k_fick, w_temp%eps_fick, w_temp%tw_min,      &
              w_temp%lapse, w_temp%diag
          end if

          if (ios /= 0) then !Fallback to just 7 fields
            w_temp = wt_def
            read (line,*,iostat=eof) w_temp%name, w_temp%sno_mlt, w_temp%gw, w_temp%sur_lat, w_temp%airlag_d,       &
              w_temp%hex_coef1, w_temp%hex_coef2
          end if


          if (w_temp%airlag_d < 1) w_temp%airlag_d = 6
          if (w_temp%method < 0 .or. w_temp%method > 2) then
            write (9003,*) "temperature.cha: unknown method", w_temp%method, ", linear method 0 used"
            w_temp%method = 0
          end if

          if(w_temp%lk_mix<0 .or. w_temp%lk_mix>1) then
            write (9003,*) "temperature.cha: unknown lk_mix", w_temp%lk_mix, ", it is set to 0"
            w_temp%lk_mix = 0
          end if           
          
          if (w_temp%method == 2 .and. w_temp%hex_coef1 <=0) then
            write (9003,*) "WARNING: temperature.cha: hex_coef is <= 0, it will be set to 1"
            w_temp%hex_coef1 = 1
          endif
          
          write (9003,*) "stream temperature method", w_temp%method, " (0 linear, 1 Ficklin et al. 2012, 2 exponential with Edinger K_T)"
          
          if (w_temp%method == 0) then
            w_temp%lapse = 0
            w_temp%diag = 0
            w_temp%lk_mix = 0
          end if

          if (w_temp%lk_mix == 1 .and. bsn_cc%lake_evap /= 1) then
            write(9003,*) "lk_mix will be ignored because the lake evaporation method is not 1"
            w_temp%lk_mix = 0
          end if
          
          write (9003,*) "stream temperature lapse correction", w_temp%lapse, ", diagnostics", w_temp%diag, ", lake inflow mixing", w_temp%lk_mix
          !! daily heat exchange diagnostics, one line per channel and day (written in ch_temp_exchange)
          if (w_temp%diag == 1) then
            open (9150, file="channel_temp_diag.txt", recl=800)
            write (9150,'(a)') "channel heat exchange diagnostics (stream temperature methods 1-2)"
            write (9150,'(a)') "src 1 = flowing (rating curve of the day), 2 = stored water only (24 h); " //     &
              "flo m3/s; t deg C; ttime h; dep m; relax = fraction of the way to the target"
            write (9150,'(6a8,12a12)') "jday", "mon", "day", "yr", "gis_id", "src", "flo_in", "t_in", "flo_out",  &
              "t_mix", "t_air_st", "tlaps", "t_air", "ttime_h", "dep_m", "target", "relax", "tw"
          end if
          !if (w_temp%hex_coef1 < 1) w_temp%hex_coef1 = 6
          if (eof < 0) exit
            
            !do while (eof == 0)
            !  read (105,*,iostat=eof) titldum
            !  if (eof < 0) exit
            !  imax = imax + 1
            !end do
            
          db_mx%ch_temp = imax
          
          !allocate (ch_temp(0:imax))
          !rewind (105)
          !read (105,*,iostat=eof) titldum
          !if (eof < 0) exit
          !read (105,*,iostat=eof) header
          !if (eof < 0) exit
          
          !do ich = 1, db_mx%ch_temp
            !read (105,*,iostat=eof) titldum
            !if (eof < 0) exit
            !backspace (105)
            !read (105,*,iostat=eof) w_temp
            !if (eof < 0) exit
          !end do
          close (105)
          exit
        enddo
      endif

      return  
      end subroutine ch_read_temp