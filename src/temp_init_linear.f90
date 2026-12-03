      subroutine temp_init_linear (iwst_ob, t0)

!!    ~ ~ ~ PURPOSE ~ ~ ~
!!    initial temperature of stored water (stream temperature method 1)   |Jose T 2026
!!    linear air-water relation (Stefan and Preud'homme 1993), t0 = 5 + 0.75 ta, with ta the mean air
!!    temperature of the start month from the weather generator of the station: (tmpmx + tmpmn) / 2
!!    t0 >= w_temp%tw_min

!!    ~ ~ ~ INCOMING VARIABLES ~ ~ ~
!!    name        |units         |definition
!!    iwst_ob     |none          |weather station of the object

!!    ~ ~ ~ OUTGOING VARIABLES ~ ~ ~
!!    t0          |deg C         |initial water temperature

      use hydrograph_module, only : w_temp
      use climate_module, only : wst, wgn
      use time_module

      implicit none

      integer, intent (in) :: iwst_ob          !none          |weather station
      real, intent (out) :: t0                 !deg C         |initial water temperature
      integer :: iwgn = 0                      !none          |weather generator
      integer :: mo = 0                        !none          |start month

      t0 = 5.
      if (iwst_ob >= lbound(wst, 1) .and. iwst_ob <= ubound(wst, 1)) then
        iwgn = wst(iwst_ob)%wco%wgn
        if (iwgn >= lbound(wgn, 1) .and. iwgn <= ubound(wgn, 1)) then
          mo = time%mo_start
          if (mo < 1 .or. mo > 12) mo = 1
          t0 = 5. + 0.75 * (wgn(iwgn)%tmpmx(mo) + wgn(iwgn)%tmpmn(mo)) / 2.
        end if
      end if
      t0 = max(w_temp%tw_min, t0)

      return
      end subroutine temp_init_linear
