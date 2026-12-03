!! Power plant module intended for coswat model | JoseT 2026

module powerplant_module

    implicit none

    integer         :: pp_num = 0      !Number of plants (read in powerplant.dat)
    real, parameter :: rho_c = 4.18    !MJ m-3 K-1 | volumetric heat capacity of watuh

    type power_plant   ! power plant data type
        integer           :: id = 0                !       |plant id
        character(len=40) :: name = "power_plant"  !       |plant name 
        character(len=3)  :: obj_typ = "sdc"       !       |object the plant sits on (sdc, res)
        integer           :: obj_id  = 0           !       |seq id of the object it sits on
        character(len=16) :: fuel  = ""            !       |fuel (coal, gas, oil, nuclear, bio)
        integer           :: cool = 0              !       |cooling - 1: once-thru, 2: tower, 3: dry, 4: pond
        real              :: cap_mw = 0.           !MW     |net electrical capacity
        real              :: eta = 0.35            !       |net electrical efficiency
        real              :: cf = 0.               !       |capacity factor
        real              :: f_w = 0.              !       |share of the waste heat going to the water
        real              :: dt_cw = 10.           !degC   |max cooling-water temperature rise
        real              :: t_out_max = 99.       !degC   |max temperature of discharge
        real              :: t_riv_max = 99.       !degC   |max temperature of river downstream
        real              :: dt_riv_max = 99.      !degC   |max warming of river downstream
        real              :: q_frac_max = 1.      !       |max withdrawal as fraction of the chan flow
        integer           :: yr_start = 0          !year   |first year the plant runs
        integer           :: yr_end = 0            !year   |last year the plant runs
        !outputs
        real              :: t_in = 0.            !degC    |water temperature before heating
        real              :: h_full = 0.          !MW      |target heat to the water
        real              :: h_eff = 0.           !MW      |heat to the water after limits
        real              :: curtail = 0.         !        |curtailment (1-heff/hfull)
        real              :: usable = 0.          !        |usable capacity
        real              :: dt = 0.              !degC    |warming of the water

    end type power_plant

    type object_plants
        integer              :: num = 0           !        |number of plants in the object (chan or res)
        integer, allocatable :: ipp(:)            !        |plant indices in pp
    end type object_plants

        type(power_plant), allocatable  :: pp(:)     ! |plants
        type(object_plants),allocatable :: ch_pp(:)  ! |plants per channel
        type(object_plants),allocatable :: res_pp(:) ! |plants per reservoir
    
end module powerplant_module 