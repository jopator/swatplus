      subroutine ch_temp_exchange (twi, ttime_h, depth_m, iob, isrc, tw)

!!    ~ ~ ~ PURPOSE ~ ~ ~
!!    heat exchange between stream water and the atmosphere during the travel time through the reach   |Jose T 2026
!!    method 1: Ficklin et al. (2012), WRR 48, W01511, Eqs. 4-5
!!      tw = twi + (ta - twi) K TT               if ta > 0
!!      tw = twi + ((ta + eps) - twi) K TT       if ta <= 0          (K TT capped at 1)
!!      tw >= w_temp%tw_min
!!    ta = air temperature of the weather station, + ob(iob)%tlaps (station to channel elevation, cli_lapse)
!!    when w_temp%lapse = 1. With w_temp%diag = 1 one line per call is written to channel_temp_diag.txt.
!!    method 2: exponential with Edinger K_T
!!      tw = twi + (target-twi)(1 - exp(-K_T TT / (rho c H)))
!!      K_T from Edinger et al (1974) x hex_coef1
        
!!    ~ ~ ~ INCOMING VARIABLES ~ ~ ~
!!    name        |units         |definition
!!    twi         |deg C         |water temperature after mixing (T_w,initial)
!!    ttime_h     |hr            |travel time through the reach (limited to 0-24 h)
!!    depth_m     |m             |flow depth
!!    iob         |none          |object number of the channel
!!    isrc        |none          |1 = flowing water (rating curve), 2 = stored water only (diagnostics)

!!    ~ ~ ~ OUTGOING VARIABLES ~ ~ ~
!!    tw          |deg C         |water temperature after heat exchange

      use hydrograph_module, only : w_temp, ob, ht1, ht2
      use climate_module, only : wst
      use time_module

      implicit none

      real, intent (in) :: twi                 !deg C         |water temperature after mixing
      real, intent (in) :: ttime_h             !hr            |travel time
      real, intent (in) :: depth_m             !m             |flow depth
      integer, intent (in) :: iob              !none          |object number of the channel
      integer, intent (in) :: isrc             !none          |1 flowing, 2 stored water only
      real, intent (out) :: tw                 !deg C         |water temperature after heat exchange
      integer :: iwst_ch = 0                   !none          |weather station of the channel
      real :: tlaps = 0.                       !deg C         |elevation correction of the air temperature
      real :: ta = 0.                          !deg C         |mean daily air temperature of the channel
      real :: tt = 0.                          !hr            |travel time used
      real :: relax = 0.                       !none          |fraction of the way from twi to the target
      real :: target = 0.                      !deg C         |temperature the water relaxes to
      real :: kt = 0.                          !W m-2 K-1     |heat exchange coefficient
      real :: fwnd = 0.                        !W m-2 K-1     |wind function
      real :: beta = 0.                        !none
      real :: tm = 0.                          !deg C         |mean of air T and water T
      real :: xr = 0.                          !none       
      real,parameter :: rho_cw =  4.18e6       !J m-3 K-1           

      iwst_ch = ob(iob)%wst
      tlaps = 0.
      if (w_temp%lapse == 1) tlaps = ob(iob)%tlaps
      ta = wst(iwst_ch)%weat%tave + tlaps
      tt = max(0., min(24., ttime_h))

      if (ta > 0.) then
        target = ta
      else
        target = ta + w_temp%eps_fick
      end if

      select case(w_temp%method)
        case(1)
          relax = min(1., w_temp%k_fick * tt) 
        case(2)
          tm = (ta+twi)/2
          fwnd = 9.2 + 0.46 * wst(iwst_ch)%weat%windsp**2                        !! Edinger et al. (1974), Du et al. (2018) Eq. 9b
          beta = 0.35 + 0.015*tm + 0.0012*tm**2                                  !! same as above  Eq. 9c
          kt = w_temp%hex_coef1 * (4.5 + 0.05 * twi + beta * fwnd + 0.47 * fwnd) !! same as above Eq. 9a

          if (depth_m>0.01) then
            xr = min(50.,kt*tt*3600./(rho_cw*depth_m))
            relax = 1.-exp(-xr)
          else
            relax = 1 ! if the stream is basically empty, tw is tair
          endif
      end select
      
      tw = twi + (target - twi) * relax
      tw = max(w_temp%tw_min, tw)

      if (w_temp%diag == 1) then
        write (9150,'(6i8,12f12.4)') time%day, time%mo, time%day_mo, time%yrc, ob(iob)%gis_id, isrc,           &
          ht1%flo / 86400., ht1%temp, ht2%flo / 86400., twi, wst(iwst_ch)%weat%tave, tlaps, ta, tt, depth_m,   &
          target, relax, tw
      end if

      return
      end subroutine ch_temp_exchange
