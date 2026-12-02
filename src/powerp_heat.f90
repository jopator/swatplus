subroutine powerp_heat(ipp,t_in,q_m3s,v_m3,dt_out) 
    !~~~~
    ! Routine to calculate heat input into water bodies from power plants
    !~~~~
    use powerplant_module
    use time_module

    implicit none

    integer, intent(in) :: ipp      !powerplant index
    real, intent(in) :: t_in        !water temperature before powerplant
    real, intent(in) :: q_m3s       !flow at plant
    real, intent(in) :: v_m3        !water volume the heat mixes into
    real, intent(out) :: dt_out      !warming by the powerplant

    real :: h_cap = 0       !heat at full capacity (MW)
    real :: h_lim = 0       !maximum heat the limits allow (MW)
    real :: dtcw = 0        !actually possible cooling-water temp rise (degC)
    real :: h_lim_q = 0     !Individual limits (q, delta t, t)
    real :: h_lim_dt = 0 
    real :: h_lim_t = 0 


    ! Reset
    pp(ipp)%h_full = 0.
    pp(ipp)%h_eff = 0.
    pp(ipp)%curtail = 0.
    pp(ipp)%usable = 0.
    pp(ipp)%dt = 0.
    dt_out = 0.
    pp(ipp)%t_in = t_in
    
    ! if plant not operational, nothing happens
    if (time%yrc<pp(ipp)%yr_start .or. time%yrc>pp(ipp)%yr_end) then
        return
    end if

    ! if no water, nothing happens
    if (v_m3<=1e-6) then
        return
    end if

    ! Heat at full capacity & target heat
    h_cap = pp(ipp)%cap_mw*((1./pp(ipp)%eta)-1.)*pp(ipp)%f_w
    pp(ipp)%h_full = h_cap*pp(ipp)%cf

    if(pp(ipp)%h_full<=0.) then
        return
    endif

    ! limits per cooling tech
    h_lim = 0
    select case(pp(ipp)%cool)
        case(1,4) !once-thru and pond
            dtcw = min(pp(ipp)%dt_cw,pp(ipp)%t_out_max-t_in)
            if (dtcw<=0.) then
                h_lim = 0.
            else
                !calculate limits
                h_lim_q  = pp(ipp)%q_frac_max*q_m3s*rho_c*dtcw                !water withdrawal
                h_lim_dt = pp(ipp)%dt_riv_max*rho_c*v_m3/86400.               !river warming
                h_lim_t  = max(0.,pp(ipp)%t_riv_max-t_in)*rho_c*v_m3/86400.   !river temp

                h_lim = min(h_lim_q,h_lim_dt,h_lim_t)
            end if
        
        case(2,3) !tower,dry no limits
            h_lim = h_cap
            
    end select

    ! effective heat and results
    pp(ipp)%h_eff = min(pp(ipp)%h_full,h_lim)
    pp(ipp)%curtail = 1. - pp(ipp)%h_eff/pp(ipp)%h_full
    pp(ipp)%usable = min(1.,h_lim/h_cap)
    pp(ipp)%dt = pp(ipp)%h_eff*86400./(rho_c*v_m3) !actual warming

    dt_out = pp(ipp)%dt
    return
end subroutine powerp_heat