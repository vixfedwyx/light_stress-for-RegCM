module mod_clm_cnallocation
#ifdef CN
  !
  ! Module holding routines used in allocation model for coupled carbon
  ! nitrogen code.
  !
  use mod_intkinds
  use mod_realkinds
  use mod_runparams , only : dtsrf
  use mod_clm_varcon , only : dzsoi_decomp
  use mod_stdio
  use mod_mpmessage
  use mod_clm_varctl , only : use_c13, use_c14, nextdate
  use mod_clm_staticecosysdyn , only : updateLightStressData, getLightStressForBin
  use mod_clm_decomp , only : get_proc_bounds, gcomm_gridcell
  use mod_clm_nchelper
  use mod_clm_time_manager , only : is_end_curr_day
  use mod_clm_atmlnd , only : clm_a2l
  use mod_clm_staticecosysdyn, only : valid_light_stress
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use mod_date

  implicit none

  private

  save

  public :: CNAllocationInit         ! Initialization
  public :: CNAllocation             ! run method
  public :: CNLightStressRest        ! persistent daily PAR state
  public :: CNAllocation_Carbon_only ! Return Carbon_only status

  ! Supplemental Nitrogen for all PFT's
  character(len=*) , parameter , public :: suplnAll = 'ALL'
  ! No supplemental Nitrogen
  character(len=*) , parameter , public :: suplnNon = 'NONE'
  ! Supplemental Nitrogen mode
  character(len=15) , public :: suplnitro = suplnNon
  ! Carbon only mode
  ! (Nitrogen is prescribed NOT prognostic)
  logical , public :: carbon_only = .false.

  real(rk8) :: dt           !decomp timestep (seconds)
  real(rk8) :: bdnr         !bulk denitrification rate (1/s)
  real(rk8) :: dayscrecover !number of days to recover negative cpool
  ! Calibrated for current area-aggregated LUE background: May-Sep, five 60-160 W/m2 bins.
  real(rk8), parameter :: light_bias_min = 0.2768177390098572_rk8
  real(rk8), parameter :: light_bias_max = 2.744470810890198_rk8
  real(rk8), parameter :: light_bias_exponent = log(2.0_rk8) / log(light_bias_max)
  ! Sensitivity anchors from the range of fenced-grassland MODIS C6 FPAR overestimation
  ! reported by Fu and Wu (2017). They are uncertainty scales, not universal thresholds.
  real(rk8), parameter :: fpar_ratio_low = 1.0_rk8 / 1.44_rk8
  real(rk8), parameter :: fpar_ratio_high = 1.0_rk8 / 1.24_rk8
  ! Time step counter for skipping first timestep (variables may not be initialized)
  integer(ik4), save :: timestep_counter = 0
  ! Daily mean PAR accumulation arrays (for gridcell-level PAR)
  ! These arrays are allocated dynamically based on processor-local gridcell bounds
  real(rk8), allocatable, save :: par_daily_sum(:)    ! Daily sum of PAR (W/m^2 * timesteps)
  real(rk8), allocatable, save :: par_daily_count(:)  ! Number of timesteps accumulated
  real(rk8), allocatable, save :: par_daily_mean(:)    ! Daily mean PAR (W/m^2)
  integer(ik4), save :: begg_saved = -1, endg_saved = -1  ! Saved gridcell bounds
  logical, save :: daily_par_initialized = .false.
  logical, save :: par_state_restored = .false.
  ! f1 from Loop 1 passed to Loop 2 so both use the same value each timestep
  real(rk8), allocatable, save :: f1_smoothed(:)  ! f1 for allocation (Loop 1 -> Loop 2)
  integer(ik4), save :: lbp_saved = -1, ubp_saved = -1  ! Saved PFT bounds for f1_smoothed
  logical, save :: f1_smoothing_initialized = .false.
  ! Counters for PFT 12 statistics (accumulated over entire run)
  integer(ik4), save :: total_pft12 = 0  ! Total number of PFT 12 encountered
  integer(ik4), save :: skipped_pft12 = 0  ! Number of PFT 12 skipped due to dominant_pft != 12
  !reproduction allocation coefficient
  real(rk8) , pointer , dimension(:) :: arepr
  !root allocation coefficient
  real(rk8) , pointer , dimension(:) :: aroot
  !column-level plant N demand
  real(rk8) , pointer , dimension(:) :: col_plant_ndemand
  ! Prognostic crop receives supplemental Nitrogen
  ! logical :: crop_supln  = .false.

  contains

  subroutine initialize_daily_par()
    integer(ik4) :: begg, endg
    call get_proc_bounds(begg=begg, endg=endg)
    if (daily_par_initialized) then
      if (begg == begg_saved .and. endg == endg_saved) return
    end if
    if (allocated(par_daily_sum)) deallocate(par_daily_sum)
    if (allocated(par_daily_count)) deallocate(par_daily_count)
    if (allocated(par_daily_mean)) deallocate(par_daily_mean)
    allocate(par_daily_sum(begg:endg), par_daily_count(begg:endg), par_daily_mean(begg:endg))
    par_daily_sum = 0.0_rk8
    par_daily_count = 0.0_rk8
    par_daily_mean = 0.0_rk8
    begg_saved = begg
    endg_saved = endg
    daily_par_initialized = .true.
    par_state_restored = .false.
  end subroutine initialize_daily_par

  subroutine CNLightStressRest(ncid, flag)
    use mod_dynparam, only : myid
    use mod_mppparam, only : italk
    type(clm_filetype), intent(inout) :: ncid
    character(len=*), intent(in) :: flag
    logical :: have_sum, have_count, have_mean
    call initialize_daily_par()
    if (flag == 'define') then
      call clm_addvar(clmvar_double,ncid,'ls_par_daily_sum',['gridcell'], &
           long_name='Accumulated PAR for the current day',units='W/m2 steps')
      call clm_addvar(clmvar_double,ncid,'ls_par_daily_count',['gridcell'], &
           long_name='Number of PAR samples in the current day',units='1')
      call clm_addvar(clmvar_double,ncid,'ls_par_daily_mean',['gridcell'], &
           long_name='Previous completed daily mean PAR for LUE bin selection',units='W/m2')
    else if (flag == 'write') then
      call clm_writevar(ncid,'ls_par_daily_sum',par_daily_sum,gcomm_gridcell)
      call clm_writevar(ncid,'ls_par_daily_count',par_daily_count,gcomm_gridcell)
      call clm_writevar(ncid,'ls_par_daily_mean',par_daily_mean,gcomm_gridcell)
    else if (flag == 'read') then
      ! Old restart files and the supplied 1850 initial file lack these fields.
      ! Keep their original startup behavior rather than aborting the run.
      have_sum = clm_check_var(ncid,'ls_par_daily_sum')
      have_count = clm_check_var(ncid,'ls_par_daily_count')
      have_mean = clm_check_var(ncid,'ls_par_daily_mean')
      par_state_restored = have_sum .and. have_count .and. have_mean
      if (par_state_restored) then
        call clm_readvar(ncid,'ls_par_daily_sum',par_daily_sum,gcomm_gridcell)
        call clm_readvar(ncid,'ls_par_daily_count',par_daily_count,gcomm_gridcell)
        call clm_readvar(ncid,'ls_par_daily_mean',par_daily_mean,gcomm_gridcell)
      else
        par_daily_sum = 0.0_rk8
        par_daily_count = 0.0_rk8
        par_daily_mean = 0.0_rk8
        if (myid == italk) write(stdout,*) &
             'Light stress: old restart lacks daily PAR state; first day uses startup fallback.'
      end if
    end if
  end subroutine CNLightStressRest

  logical function CNAllocation_Carbon_only()
    CNAllocation_Carbon_only = carbon_only
  end function CNAllocation_Carbon_only

  subroutine CNAllocationInit ( lbc, ubc, lbp, ubp )
    use mod_clm_varcon , only : secspday
    use mod_clm_surfrd , only : crop_prog
    implicit none
    integer(ik4), intent(in) :: lbc, ubc        ! column-index bounds
    integer(ik4), intent(in) :: lbp, ubp        ! pft-index bounds
    character(len=32) :: subname = 'CNAllocationInit'
    if ( crop_prog )then
      allocate(arepr(lbp:ubp))
      allocate(aroot(lbp:ubp))
      arepr(:) = nan
      aroot(:) = nan
    end if
    allocate(col_plant_ndemand(lbc:ubc))
    col_plant_ndemand(:) = nan

    ! Initialize f1 array for passing from Loop 1 to Loop 2
    if (.not. f1_smoothing_initialized .or. lbp /= lbp_saved .or. ubp /= ubp_saved) then
      if (allocated(f1_smoothed)) deallocate(f1_smoothed)
      if (lbp <= ubp) then
        allocate(f1_smoothed(lbp:ubp))
        f1_smoothed(:) = nan  ! Set per PFT in Loop 1 each timestep
      end if
      lbp_saved = lbp
      ubp_saved = ubp
      f1_smoothing_initialized = .true.
    end if

    ! set time steps
    dt = dtsrf

    ! Allocate PAR state before CNRest can restore it.
    call initialize_daily_par()

    ! set some space-and-time constant parameters
    bdnr         = 0.5_rk8 * (dt/secspday)
    dayscrecover = 30.0_rk8

    ! Change namelist settings into private logical variables
    select case(suplnitro)
      case(suplnNon)
        carbon_only = .false.
      case(suplnAll)
        carbon_only = .true.
      case default
        write(stderr,*) &
                'Supplemental Nitrogen flag (suplnitro) can only be: ', &
               suplnNon, ' or ', suplnAll
        call fatal(__FILE__,__LINE__, &
          trim(subname)//'ERROR: supplemental Nitrogen flag is not correct' )
    end select
  end subroutine CNAllocationInit
  
  !-----------------------------------------------------------------------
  ! Calculate time interpolation weights for monthly data
  ! This is a local implementation to avoid dependency on interpMonthlyVeg
  !-----------------------------------------------------------------------
  subroutine compute_monthly_interp_weights(timwt_local)
    implicit none
    real(rk8), intent(out) :: timwt_local(2)  ! time weights for month 1 and month 2
    integer(ik4) :: kyr   ! year (0, ...) for nstep+1
    integer(ik4) :: kmo   ! month (1, ..., 12)
    integer(ik4) :: kda   ! day of month (1, ..., 31)
    integer(ik4) :: ksec  ! seconds into current date for nstep+1
    integer(ik4) :: yr1, yr2
    real(rk8) :: t, rs, f1, f2
    integer(ik4), dimension(2) :: months
    
    ! Get current date
    call curr_date(nextdate, kyr, kmo, kda, ksec)
    
    ! Calculate fractional position within month
    t = real((kda-1)*86400+ksec, rk8) / &
        real(86400*ndaypm(kyr, kmo, nextdate%calendar), rk8)
    
    ! Determine which two months to interpolate between
    if (t > 0.5_rk8) then
      months(1) = kmo
      months(2) = kmo + 1
    else
      months(1) = kmo - 1
      months(2) = kmo
    end if
    
    yr1 = kyr
    yr2 = kyr
    if (months(1) < 1) then
      months(1) = 12
      yr1 = yr1 - 1
    end if
    if (months(2) > 12) then
      months(2) = 1
      yr2 = yr2 + 1
    end if
    
    ! Calculate time weights
    f1 = (ndaypm(yr1, months(1), nextdate%calendar) * 0.5_rk8) * 86400.0_rk8
    f2 = (ndaypm(yr2, months(2), nextdate%calendar) * 0.5_rk8) * 86400.0_rk8
    rs = (f1 + f2)
    
    if (t > 0.5_rk8) then
      timwt_local(2) = (real((kda-1)*86400+ksec, rk8) - f1) / rs
    else
      timwt_local(2) = (real((kda-1)*86400+ksec, rk8) + f1) / rs
    end if
    timwt_local(1) = 1.0_rk8 - timwt_local(2)
    
    ! Sanity check
    if (any(timwt_local < 0.0_rk8) .or. any(timwt_local > 1.0_rk8)) then
      ! If calculation fails, use equal weights
      timwt_local(1) = 0.5_rk8
      timwt_local(2) = 0.5_rk8
    end if
  end subroutine compute_monthly_interp_weights

  subroutine CNAllocation (lbp, ubp, lbc, ubc, &
       num_soilc, filter_soilc, num_soilp, filter_soilp )
    use mod_clm_type
    use mod_clm_subgridave , only : p2c
    use mod_clm_varpar , only : nlevsoi, nlevdecomp
#ifdef NITRIF_DENITRIF
    use mod_clm_varcon , only : nitrif_n2o_loss_frac
#endif
    use mod_clm_pftvarcon , only : npcropmin, declfact, bfact, aleaff,  &
            arootf, astemf, arooti, fleafi, allconsl, allconss, grperc, &
            grpnow, nsoybean
    use mod_clm_varcon , only : secspday, istsoil, istcrop
    use mod_clm_varpar , only : max_pft_per_col
    !use mod_clm_pftvarcon , only : nbrdlf_evr_trp_tree

    implicit none
    integer(ik4), intent(in) :: lbp, ubp  ! pft-index bounds
    integer(ik4), intent(in) :: lbc, ubc  ! column-index bounds
    ! number of soil columns in filter
    integer(ik4), intent(in) :: num_soilc
    ! filter for soil columns
    integer(ik4), intent(in) :: filter_soilc(ubc-lbc+1)
    integer(ik4), intent(in) :: num_soilp       ! number of soil pfts in filter
    integer(ik4), intent(in) :: filter_soilp(ubp-lbp+1) ! filter for soil pfts

    ! pft level
    integer(ik4) , pointer :: ivt(:)        ! pft vegetation type
    integer(ik4) , pointer :: pcolumn(:)    ! pft's column index
    integer(ik4) , pointer :: pgridcell(:)  ! pft's gridcell index
    integer(ik4) , pointer :: pfti(:)       ! initial pft index in landunit
    real(rk8), pointer :: wtgcell(:)     ! pft weight relative to gridcell
    real(rk8), pointer :: lgsf(:)       ! long growing season factor [0-1]
    real(rk8), pointer :: xsmrpool(:)   ! (gC/m2) temporary photosynthate C pool
    real(rk8), pointer :: retransn(:)   ! (gN/m2) plant pool of retranslocated N
    ! sunlit leaf-level photosynthesis (umol CO2 /m**2/ s)
    real(rk8), pointer :: psnsun(:)
    ! shaded leaf-level photosynthesis (umol CO2 /m**2/ s)
    real(rk8), pointer :: psnsha(:)

    ! C13 sunlit leaf-level photosynthesis (umol CO2 /m**2/ s)
    real(rk8), pointer :: c13_psnsun(:)
    ! C13 shaded leaf-level photosynthesis (umol CO2 /m**2/ s)
    real(rk8), pointer :: c13_psnsha(:)

    ! C14 sunlit leaf-level photosynthesis (umol CO2 /m**2/ s)
    real(rk8), pointer :: c14_psnsun(:)
    ! C14 shaded leaf-level photosynthesis (umol CO2 /m**2/ s)
    real(rk8), pointer :: c14_psnsha(:)

    real(rk8), pointer :: laisun(:)     ! sunlit projected leaf area index
    real(rk8), pointer :: laisha(:)     ! shaded projected leaf area index
    real(rk8), pointer :: parsun_z(:,:) ! photosynthetically active radiation, sunlit (W/m^2)
    real(rk8), pointer :: parsha_z(:,:) ! photosynthetically active radiation, shaded (W/m^2)
    real(rk8), pointer :: fsds_vis_d(:) ! direct vis incident solar radiation (W/m^2)
    real(rk8), pointer :: fsds_vis_i(:) ! diffuse vis incident solar radiation (W/m^2)
    ! Gridcell-level atmospheric forcing for PAR calculation
    real(rk8), pointer, dimension(:,:) :: forc_solad  ! direct beam radiation (gridcell, band)
    real(rk8), pointer, dimension(:,:) :: forc_solai  ! diffuse radiation (gridcell, band)
    real(rk8), pointer :: fabd(:,:)     ! flux absorbed by canopy per unit direct flux
    real(rk8), pointer :: fabi(:,:)     ! flux absorbed by canopy per unit diffuse flux
    real(rk8), pointer :: leafc(:)
    real(rk8), pointer :: frootc(:)
    real(rk8), pointer :: livestemc(:)
    real(rk8), pointer :: leaf_mr(:)
    real(rk8), pointer :: froot_mr(:)
    real(rk8), pointer :: livestem_mr(:)
    real(rk8), pointer :: livecroot_mr(:)
    real(rk8), pointer :: grain_mr(:)
    real(rk8), pointer :: leaf_curmr(:)
    real(rk8), pointer :: froot_curmr(:)
    real(rk8), pointer :: livestem_curmr(:)
    real(rk8), pointer :: livecroot_curmr(:)
    real(rk8), pointer :: grain_curmr(:)
    real(rk8), pointer :: leaf_xsmr(:)
    real(rk8), pointer :: froot_xsmr(:)
    real(rk8), pointer :: livestem_xsmr(:)
    real(rk8), pointer :: livecroot_xsmr(:)
    real(rk8), pointer :: grain_xsmr(:)
    ! column level
    real(rk8), pointer :: sminn_vr(:,:)   ! (gN/m3) soil mineral N
    ! ecophysiological constants
    ! binary flag for woody lifeform (1=woody, 0=not woody)
    real(rk8), pointer :: woody(:)
    ! allocation parameter: new fine root C per new leaf C (gC/gC)
    real(rk8), pointer :: froot_leaf(:)
    ! allocation parameter: new coarse root C per new stem C (gC/gC)
    real(rk8), pointer :: croot_stem(:)
    ! allocation parameter: new stem c per new leaf C (gC/gC)
    real(rk8), pointer :: stem_leaf(:)
    ! allocation parameter: fraction of new wood that is live
    ! (phloem and ray parenchyma) (no units)
    real(rk8), pointer :: flivewd(:)
    real(rk8), pointer :: leafcn(:)   ! leaf C:N (gC/gN)
    real(rk8), pointer :: frootcn(:)  ! fine root C:N (gC/gN)
    ! live wood (phloem and ray parenchyma) C:N (gC/gN)
    real(rk8), pointer :: livewdcn(:)
    ! dead wood (xylem and heartwood) C:N (gC/gN)
    real(rk8), pointer :: deadwdcn(:)
    ! allocation parameter: fraction of allocation that goes to currently
    ! displayed growth, remainder to storage
    real(rk8), pointer :: fcur2(:)
    integer(ik4), pointer :: plandunit(:) ! index into landunit level quantities
    integer(ik4), pointer :: clandunit(:) ! index into landunit level quantities
    integer(ik4) , pointer :: itypelun(:) ! landunit type
    logical , pointer :: croplive(:)     ! flag, true if planted, not harvested
    integer(ik4) , pointer :: peaklai(:) ! 1: max allowed lai; 0: not at max
    real(rk8), pointer :: gddmaturity(:) ! gdd needed to harvest
    ! heat unit index needed from planting to leaf emergence
    real(rk8), pointer :: huileaf(:)
    real(rk8), pointer :: huigrain(:) ! same to reach vegetative maturity
    real(rk8), pointer :: hui(:)      ! =gdd since planting (gddplant)
    real(rk8), pointer :: leafout(:)  ! =gdd from top soil layer temperature
    real(rk8), pointer :: aleafi(:) ! saved allocation coefficient from phase 2
    real(rk8), pointer :: astemi(:) ! saved allocation coefficient from phase 2
    real(rk8), pointer :: aleaf(:)      ! leaf allocation coefficient
    real(rk8), pointer :: astem(:)      ! stem allocation coefficient
    real(rk8), pointer :: graincn(:)    ! grain C:N (gC/gN)
    real(rk8), pointer :: fleafcn(:)    ! leaf c:n during organ fill
    real(rk8), pointer :: fstemcn(:)    ! stem c:n during organ fill
    real(rk8), pointer :: ffrootcn(:)   ! froot c:n during organ fill

    ! pft level
    real(rk8), pointer :: grain_flag(:) ! 1: grain fill stage; 0: not
    real(rk8), pointer :: gpp(:)     ! GPP flux before downregulation (gC/m2/s)
    real(rk8), pointer :: availc(:)  ! C flux available for allocation (gC/m2/s)
    ! C flux assigned to recovery of negative cpool (gC/m2/s)
    real(rk8), pointer :: xsmrpool_recover(:)
    real(rk8), pointer :: c_allometry(:)        ! C allocation index (DIM)
    real(rk8), pointer :: n_allometry(:)        ! N allocation index (DIM)
    ! N flux required to support initial GPP (gN/m2/s)
    real(rk8), pointer :: plant_ndemand(:)
    ! temporary annual sum of potential GPP
    real(rk8), pointer :: tempsum_potential_gpp(:)
    ! temporary annual max of retranslocated N pool (gN/m2)
    real(rk8), pointer :: tempmax_retransn(:)
    ! annual sum of potential GPP
    real(rk8), pointer :: annsum_potential_gpp(:)
    ! N flux available from retranslocation pool (gN/m2/s)
    real(rk8), pointer :: avail_retransn(:)
    ! annual max of retranslocated N pool
    real(rk8), pointer :: annmax_retransn(:)
    ! total allocated N flux (gN/m2/s)
    real(rk8), pointer :: plant_nalloc(:)
    ! total allocated C flux (gC/m2/s)
    real(rk8), pointer :: plant_calloc(:)
    ! C flux not allocated due to downregulation (gC/m2/s)
    real(rk8), pointer :: excess_cflux(:)
    ! fractional reduction in GPP due to N limitation (DIM)
    real(rk8), pointer :: downreg(:)
    ! annual sum of NPP, for wood allocation
    real(rk8), pointer :: annsum_npp(:)
    real(rk8), pointer :: cpool_to_xsmrpool(:)
    real(rk8), pointer :: psnsun_to_cpool(:)
    real(rk8), pointer :: psnshade_to_cpool(:)

    real(rk8), pointer :: c13_psnsun_to_cpool(:)
    real(rk8), pointer :: c13_psnshade_to_cpool(:)

    real(rk8), pointer :: c14_psnsun_to_cpool(:)
    real(rk8), pointer :: c14_psnshade_to_cpool(:)

    real(rk8), pointer :: cpool_to_leafc(:)
    real(rk8), pointer :: cpool_to_leafc_storage(:)
    real(rk8), pointer :: cpool_to_frootc(:)
    real(rk8), pointer :: cpool_to_frootc_storage(:)
    real(rk8), pointer :: cpool_to_livestemc(:)
    real(rk8), pointer :: cpool_to_livestemc_storage(:)
    real(rk8), pointer :: cpool_to_deadstemc(:)
    real(rk8), pointer :: cpool_to_deadstemc_storage(:)
    real(rk8), pointer :: cpool_to_livecrootc(:)
    real(rk8), pointer :: cpool_to_livecrootc_storage(:)
    real(rk8), pointer :: cpool_to_deadcrootc(:)
    real(rk8), pointer :: cpool_to_deadcrootc_storage(:)
    ! allocation to growth respiration storage (gC/m2/s)
    real(rk8), pointer :: cpool_to_gresp_storage(:)
    ! deployment of retranslocated N (gN/m2/s)
    real(rk8), pointer :: retransn_to_npool(:)
    ! deployment of soil mineral N uptake (gN/m2/s)
    real(rk8), pointer :: sminn_to_npool(:)
    ! allocation to grain C (gC/m2/s)
    real(rk8), pointer :: cpool_to_grainc(:)
    ! allocation to grain C storage (gC/m2/s)
    real(rk8), pointer :: cpool_to_grainc_storage(:)
    ! allocation to grain N (gN/m2/s)
    real(rk8), pointer :: npool_to_grainn(:)
    ! allocation to grain N storage (gN/m2/s)
    real(rk8), pointer :: npool_to_grainn_storage(:)
    ! allocation to leaf N (gN/m2/s)
    real(rk8), pointer :: npool_to_leafn(:)
    ! allocation to leaf N storage (gN/m2/s)
    real(rk8), pointer :: npool_to_leafn_storage(:)
    ! allocation to fine root N (gN/m2/s)
    real(rk8), pointer :: npool_to_frootn(:)
    ! allocation to fine root N storage (gN/m2/s)
    real(rk8), pointer :: npool_to_frootn_storage(:)
    real(rk8), pointer :: npool_to_livestemn(:)
    real(rk8), pointer :: npool_to_livestemn_storage(:)
    real(rk8), pointer :: npool_to_deadstemn(:)
    real(rk8), pointer :: npool_to_deadstemn_storage(:)
    real(rk8), pointer :: npool_to_livecrootn(:)
    real(rk8), pointer :: npool_to_livecrootn_storage(:)
    real(rk8), pointer :: npool_to_deadcrootn(:)
    real(rk8), pointer :: npool_to_deadcrootn_storage(:)
    ! column level
    ! fraction of potential immobilization (no units)
    real(rk8), pointer :: fpi(:)
    ! fraction of potential gpp (no units)
    real(rk8), pointer :: fpg(:)
    real(rk8), pointer :: potential_immob(:)
    real(rk8), pointer :: actual_immob(:)
    real(rk8), pointer :: sminn_to_plant(:)
    ! fraction of potential immobilization (no units)
    real(rk8), pointer :: fpi_vr(:,:)
    real(rk8), pointer , dimension(:,:) :: h2osoi_vol
#ifndef NITRIF_DENITRIF
    real(rk8), pointer :: sminn_to_denit_excess_vr(:,:)
#else
    ! (unitless) relative compettiveness of plants for NO3
    real(rk8), parameter :: compet_plant_no3   = 1.0
    ! (unitless) relative compettiveness of plants for NH4
    real(rk8), parameter :: compet_plant_nh4   = 1.0
    ! (unitless) relative competitiveness of immobilizers for NO3
    real(rk8), parameter :: compet_decomp_no3  = 1.0
    ! (unitless) relative competitiveness of immobilizers for NH4
    real(rk8), parameter :: compet_decomp_nh4  = 1.0
    ! (unitless) relative competitiveness of denitrifiers for NO3
    real(rk8), parameter :: compet_denit       = 1.0
    ! (unitless) relative competitiveness of nitrifiers for NH4
    real(rk8), parameter :: compet_nit         = 1.0
    ! fraction of potential immobilization supplied by no3(no units)
    real(rk8) :: fpi_no3_vr(lbc:ubc,1:nlevdecomp)
    ! fraction of potential immobilization supplied by nh4 (no units)
    real(rk8) :: fpi_nh4_vr(lbc:ubc,1:nlevdecomp)
    real(rk8) :: sum_nh4_demand(lbc:ubc,1:nlevdecomp), &
                 sum_nh4_demand_scaled(lbc:ubc,1:nlevdecomp)
    real(rk8) :: sum_no3_demand(lbc:ubc,1:nlevdecomp), &
                 sum_no3_demand_scaled(lbc:ubc,1:nlevdecomp)
    real(rk8), pointer :: smin_no3_vr(:,:) ! (gN/m3) soil mineral NO3
    real(rk8), pointer :: smin_nh4_vr(:,:) ! (gN/m3) soil mineral NH4
    real(rk8), pointer :: f_nit_vr(:,:)    ! (gN/m3/s) soil nitrification flux
    real(rk8), pointer :: f_denit_vr(:,:)  ! (gN/m3/s) soil denitrification flux
    ! (gN/m3/s) potential soil nitrification flux
    real(rk8), pointer :: pot_f_nit_vr(:,:)
    ! (gN/m3/s) potential soil denitrification flux
    real(rk8), pointer :: pot_f_denit_vr(:,:)
    real(rk8), pointer :: actual_immob_no3_vr(:,:)
    real(rk8), pointer :: actual_immob_nh4_vr(:,:)
    real(rk8), pointer :: smin_no3_to_plant_vr(:,:)
    real(rk8), pointer :: smin_nh4_to_plant_vr(:,:)
    ! ratio of N2 to N2O production by denitrification [gN/gN]
    real(rk8), pointer :: n2_n2o_ratio_denit_vr(:,:)
    ! flux of N2O from denitrification [gN/m3/s]
    real(rk8), pointer :: f_n2o_denit_vr(:,:)
    ! flux of N2O from nitrification [gN/m3/s]
    real(rk8), pointer :: f_n2o_nit_vr(:,:)
    real(rk8), pointer :: f_n2o_tot_vr(:,:)
    real(rk8), pointer :: fr_WFPS(:,:)
#endif
    real(rk8), pointer :: sminn_to_plant_vr(:,:)
    real(rk8), pointer :: supplement_to_sminn_vr(:,:)
    real(rk8), pointer :: nfixation_prof(:,:)
    real(rk8), pointer :: potential_immob_vr(:,:)
    real(rk8), pointer :: actual_immob_vr(:,:)

    real(rk8), pointer :: leafn_to_retransn(:)
    real(rk8), pointer :: frootn_to_retransn(:)
    real(rk8), pointer :: livestemn_to_retransn(:)

    integer(ik4) :: c,p,l  !indices
    integer(ik4) :: fp     !lake filter pft index
    integer(ik4) :: fc     !lake filter column index
    real(rk8):: mr         !maintenance respiration (gC/m2/s)
    real(rk8):: f1,f2,f3,f4,g1,g2  !allocation parameters
    real(rk8):: f1_new     !new f1 value before smoothing
    real(rk8):: cnl,cnfr,cnlw,cndw !C:N ratios for leaf, fine root, and wood
    real(rk8):: fcur           !fraction of current psn displayed as growth
    real(rk8):: gresp_storage  !temporary variable for growth resp to storage
    !temporary variable for total new leaf carbon allocation
    real(rk8):: nlc
    real(rk8):: curmr, curmr_ratio   !xsmrpool temporary variables
    !total column N demand (gN/m3/s) at a given level
    real(rk8):: sum_ndemand_vr(lbc:ubc, 1:nlevdecomp)
    integer(ik4) :: j     ! level index
    real(rk8):: nuptake_prof(lbc:ubc, 1:nlevdecomp)
    real(rk8):: sminn_tot(lbc:ubc)
    real(rk8) f5          !grain allocation parameter
    real(rk8) cng         !C:N ratio for grain (= cnlw for now; slevis)
    real(rk8) fleaf       !fraction allocated to leaf
    real(rk8) t1          !temporary variable
    real(rk8) light_stress, fpar_ratio ! Paired LUE and canopy absorption ratios
    real(rk8) par_total ! Total PAR for bin selection (W/m^2) - PFT level
    real(rk8) :: timwt_local(2) !local time interpolation weights
    integer(ik4) :: kmo   ! month (1, ..., 12) for f1 range determination
    integer(ik4) :: kyr, kda, ksec  ! Other date components (not used)
    real(rk8) :: f1_min, f1_max  ! Month-dependent f1 limits
    ! Removed timwt_computed - update light stress every time to allow monthly changes
    ! Gridcell-level PAR (aggregated from all PFTs)
    integer(ik4) :: begg, endg  ! Gridcell bounds
    integer(ik4) :: g  ! Gridcell index (p is already declared above)
    real(rk8) :: par_pft(lbp:ubp)  ! PFT-level PAR (temporary)
    ! Gridcell-level arrays (must be allocatable because bounds are determined at runtime)
    real(rk8), allocatable :: par_gridcell(:)  ! Gridcell-level PAR (indexed by gridcell)
    real(rk8), allocatable :: sumwt_gridcell(:) ! Sum of weights for gridcell aggregation
    ! Dominant PFT for each gridcell (PFT with maximum wtgcell)
    integer(ik4), allocatable :: dominant_pft(:)  ! Dominant PFT index for each gridcell
    real(rk8), allocatable :: max_wtgcell(:)  ! Maximum wtgcell for each gridcell
    ! Variables for daily mean PAR calculation
    integer(ik4) :: g_count  ! Counter for gridcells with valid daily mean
    real(rk8) :: max_daily_par, min_daily_par  ! Min/max daily mean PAR for debug output
    
    ! Debug flags (must be declared in declaration section, not in executable section)
    logical, save :: first_pft_check = .true.
    integer(ik4), save :: pft_count(0:25) = 0  ! Track PFT occurrences (0-25 covers all possible PFTs)
    logical, save :: first_pft12_debug = .true.
    logical, save :: first_par_outrange_debug = .true.
    logical, save :: first_pft12_debug_loc2 = .true.
    logical, save :: first_light_stress_debug_loc2 = .true.
    logical, save :: first_apply_debug_loc2 = .true.
    logical, save :: first_invalid_debug_loc2 = .true.
    logical, save :: first_par_outrange_debug_loc2 = .true.
    logical, save :: first_timestep_debug = .true.  ! Debug output for pre-reading bins
    logical, save :: first_daily_mean_debug = .true.  ! Debug output for daily mean APAR calculation
    logical, save :: first_pft12_stat_output = .true.  ! Flag for PFT 12 statistics output

#ifndef NITRIF_DENITRIF
    !flag for N limitation
    integer(ik4) :: nlimit(lbc:ubc,0:nlevdecomp)
    real(rk8):: residual_sminn_vr(lbc:ubc, 1:nlevdecomp)
    real(rk8):: residual_sminn(lbc:ubc)
#else
    !flag for NO3 limitation
    integer(ik4) :: nlimit_no3(lbc:ubc,0:nlevdecomp)
    !flag for NH4 limitation
    integer(ik4) :: nlimit_nh4(lbc:ubc,0:nlevdecomp)
    real(rk8):: residual_smin_nh4_vr(lbc:ubc, 1:nlevdecomp)
    real(rk8):: residual_smin_no3_vr(lbc:ubc, 1:nlevdecomp)
    real(rk8):: residual_smin_nh4(lbc:ubc)
    real(rk8):: residual_smin_no3(lbc:ubc)
#endif
    real(rk8):: residual_plant_ndemand(lbc:ubc)
    logical :: iswood(lbp:ubp)
    logical :: light_step_ready
    
    ! Increment time step counter at the beginning of each call (after all declarations)
    timestep_counter = timestep_counter + 1
    light_step_ready = timestep_counter > 1 .or. par_state_restored

    ! Assign local pointers to derived type arrays (in)
    ivt                         => clm3%g%l%c%p%itype
    pcolumn                     => clm3%g%l%c%p%column
    pgridcell                   => clm3%g%l%c%p%gridcell
    plandunit                   => clm3%g%l%c%p%landunit
    clandunit                   => clm3%g%l%c%landunit
    pfti                        => clm3%g%l%c%pfti
    wtgcell                     => clm3%g%l%c%p%wtgcell
    itypelun                    => clm3%g%l%itype
    lgsf                        => clm3%g%l%c%p%pepv%lgsf
    xsmrpool                    => clm3%g%l%c%p%pcs%xsmrpool
    retransn                    => clm3%g%l%c%p%pns%retransn
    psnsun                      => clm3%g%l%c%p%pcf%psnsun
    psnsha                      => clm3%g%l%c%p%pcf%psnsha
    h2osoi_vol                  => clm3%g%l%c%cws%h2osoi_vol
    if ( use_c13 ) then
      c13_psnsun                  => clm3%g%l%c%p%pc13f%psnsun
      c13_psnsha                  => clm3%g%l%c%p%pc13f%psnsha
      c13_psnsun_to_cpool         => clm3%g%l%c%p%pc13f%psnsun_to_cpool
      c13_psnshade_to_cpool       => clm3%g%l%c%p%pc13f%psnshade_to_cpool
    end if
    if ( use_c14 ) then
      c14_psnsun                  => clm3%g%l%c%p%pc14f%psnsun
      c14_psnsha                  => clm3%g%l%c%p%pc14f%psnsha
      c14_psnsun_to_cpool         => clm3%g%l%c%p%pc14f%psnsun_to_cpool
      c14_psnshade_to_cpool       => clm3%g%l%c%p%pc14f%psnshade_to_cpool
    end if
    laisun                      => clm3%g%l%c%p%pps%laisun
    laisha                      => clm3%g%l%c%p%pps%laisha
    parsun_z                    => clm3%g%l%c%p%pef%parsun_z
    parsha_z                    => clm3%g%l%c%p%pef%parsha_z
    fsds_vis_d                  => clm3%g%l%c%p%pef%fsds_vis_d
    fsds_vis_i                  => clm3%g%l%c%p%pef%fsds_vis_i
    ! Gridcell-level atmospheric forcing (for direct PAR calculation)
    forc_solad                  => clm_a2l%forc_solad
    forc_solai                  => clm_a2l%forc_solai
    fabd                        => clm3%g%l%c%p%pps%fabd
    fabi                        => clm3%g%l%c%p%pps%fabi
    leafc                       => clm3%g%l%c%p%pcs%leafc
    frootc                      => clm3%g%l%c%p%pcs%frootc
    livestemc                   => clm3%g%l%c%p%pcs%livestemc
    leaf_mr                     => clm3%g%l%c%p%pcf%leaf_mr
    froot_mr                    => clm3%g%l%c%p%pcf%froot_mr
    livestem_mr                 => clm3%g%l%c%p%pcf%livestem_mr
    livecroot_mr                => clm3%g%l%c%p%pcf%livecroot_mr
    grain_mr                    => clm3%g%l%c%p%pcf%grain_mr
    leaf_curmr                  => clm3%g%l%c%p%pcf%leaf_curmr
    froot_curmr                 => clm3%g%l%c%p%pcf%froot_curmr
    livestem_curmr              => clm3%g%l%c%p%pcf%livestem_curmr
    livecroot_curmr             => clm3%g%l%c%p%pcf%livecroot_curmr
    grain_curmr                 => clm3%g%l%c%p%pcf%grain_curmr
    leaf_xsmr                   => clm3%g%l%c%p%pcf%leaf_xsmr
    froot_xsmr                  => clm3%g%l%c%p%pcf%froot_xsmr
    livestem_xsmr               => clm3%g%l%c%p%pcf%livestem_xsmr
    livecroot_xsmr              => clm3%g%l%c%p%pcf%livecroot_xsmr
    grain_xsmr                  => clm3%g%l%c%p%pcf%grain_xsmr
    sminn_vr                       => clm3%g%l%c%cns%sminn_vr
    woody                       => pftcon%woody
    froot_leaf                  => pftcon%froot_leaf
    croot_stem                  => pftcon%croot_stem
    stem_leaf                   => pftcon%stem_leaf
    flivewd                     => pftcon%flivewd
    leafcn                      => pftcon%leafcn
    frootcn                     => pftcon%frootcn
    livewdcn                    => pftcon%livewdcn
    deadwdcn                    => pftcon%deadwdcn
    fcur2                       => pftcon%fcur
    gddmaturity                 => clm3%g%l%c%p%pps%gddmaturity
    huileaf                     => clm3%g%l%c%p%pps%huileaf
    huigrain                    => clm3%g%l%c%p%pps%huigrain
    hui                         => clm3%g%l%c%p%pps%gddplant
    leafout                     => clm3%g%l%c%p%pps%gddtsoi
    croplive                    => clm3%g%l%c%p%pps%croplive
    peaklai                     => clm3%g%l%c%p%pps%peaklai
    graincn                     => pftcon%graincn
    fleafcn                     => pftcon%fleafcn
    ffrootcn                    => pftcon%ffrootcn
    fstemcn                     => pftcon%fstemcn
    ! Assign local pointers to derived type arrays (out)
    grain_flag                  => clm3%g%l%c%p%pepv%grain_flag
    gpp                         => clm3%g%l%c%p%pepv%gpp
    availc                      => clm3%g%l%c%p%pepv%availc
    xsmrpool_recover            => clm3%g%l%c%p%pepv%xsmrpool_recover
    c_allometry                 => clm3%g%l%c%p%pepv%c_allometry
    n_allometry                 => clm3%g%l%c%p%pepv%n_allometry
    plant_ndemand               => clm3%g%l%c%p%pepv%plant_ndemand
    tempsum_potential_gpp       => clm3%g%l%c%p%pepv%tempsum_potential_gpp
    tempmax_retransn            => clm3%g%l%c%p%pepv%tempmax_retransn
    annsum_potential_gpp        => clm3%g%l%c%p%pepv%annsum_potential_gpp
    avail_retransn              => clm3%g%l%c%p%pepv%avail_retransn
    annmax_retransn             => clm3%g%l%c%p%pepv%annmax_retransn
    plant_nalloc                => clm3%g%l%c%p%pepv%plant_nalloc
    plant_calloc                => clm3%g%l%c%p%pepv%plant_calloc
    excess_cflux                => clm3%g%l%c%p%pepv%excess_cflux
    downreg                     => clm3%g%l%c%p%pepv%downreg
    annsum_npp                  => clm3%g%l%c%p%pepv%annsum_npp
    cpool_to_xsmrpool           => clm3%g%l%c%p%pcf%cpool_to_xsmrpool
    psnsun_to_cpool             => clm3%g%l%c%p%pcf%psnsun_to_cpool
    psnshade_to_cpool           => clm3%g%l%c%p%pcf%psnshade_to_cpool
    cpool_to_leafc              => clm3%g%l%c%p%pcf%cpool_to_leafc
    cpool_to_leafc_storage      => clm3%g%l%c%p%pcf%cpool_to_leafc_storage
    cpool_to_frootc             => clm3%g%l%c%p%pcf%cpool_to_frootc
    cpool_to_frootc_storage     => clm3%g%l%c%p%pcf%cpool_to_frootc_storage
    cpool_to_livestemc          => clm3%g%l%c%p%pcf%cpool_to_livestemc
    cpool_to_livestemc_storage  => clm3%g%l%c%p%pcf%cpool_to_livestemc_storage
    cpool_to_deadstemc          => clm3%g%l%c%p%pcf%cpool_to_deadstemc
    cpool_to_deadstemc_storage  => clm3%g%l%c%p%pcf%cpool_to_deadstemc_storage
    cpool_to_livecrootc         => clm3%g%l%c%p%pcf%cpool_to_livecrootc
    cpool_to_livecrootc_storage => clm3%g%l%c%p%pcf%cpool_to_livecrootc_storage
    cpool_to_deadcrootc         => clm3%g%l%c%p%pcf%cpool_to_deadcrootc
    cpool_to_deadcrootc_storage => clm3%g%l%c%p%pcf%cpool_to_deadcrootc_storage
    cpool_to_gresp_storage      => clm3%g%l%c%p%pcf%cpool_to_gresp_storage
    cpool_to_grainc             => clm3%g%l%c%p%pcf%cpool_to_grainc
    cpool_to_grainc_storage     => clm3%g%l%c%p%pcf%cpool_to_grainc_storage
    npool_to_grainn             => clm3%g%l%c%p%pnf%npool_to_grainn
    npool_to_grainn_storage     => clm3%g%l%c%p%pnf%npool_to_grainn_storage
    retransn_to_npool           => clm3%g%l%c%p%pnf%retransn_to_npool
    sminn_to_npool              => clm3%g%l%c%p%pnf%sminn_to_npool
    npool_to_leafn              => clm3%g%l%c%p%pnf%npool_to_leafn
    npool_to_leafn_storage      => clm3%g%l%c%p%pnf%npool_to_leafn_storage
    npool_to_frootn             => clm3%g%l%c%p%pnf%npool_to_frootn
    npool_to_frootn_storage     => clm3%g%l%c%p%pnf%npool_to_frootn_storage
    npool_to_livestemn          => clm3%g%l%c%p%pnf%npool_to_livestemn
    npool_to_livestemn_storage  => clm3%g%l%c%p%pnf%npool_to_livestemn_storage
    npool_to_deadstemn          => clm3%g%l%c%p%pnf%npool_to_deadstemn
    npool_to_deadstemn_storage  => clm3%g%l%c%p%pnf%npool_to_deadstemn_storage
    npool_to_livecrootn         => clm3%g%l%c%p%pnf%npool_to_livecrootn
    npool_to_livecrootn_storage => clm3%g%l%c%p%pnf%npool_to_livecrootn_storage
    npool_to_deadcrootn         => clm3%g%l%c%p%pnf%npool_to_deadcrootn
    npool_to_deadcrootn_storage => clm3%g%l%c%p%pnf%npool_to_deadcrootn_storage
    leafn_to_retransn           => clm3%g%l%c%p%pnf%leafn_to_retransn
    frootn_to_retransn          => clm3%g%l%c%p%pnf%frootn_to_retransn
    livestemn_to_retransn       => clm3%g%l%c%p%pnf%livestemn_to_retransn
    fpg                         => clm3%g%l%c%cps%fpg
    potential_immob             => clm3%g%l%c%cnf%potential_immob
    actual_immob                => clm3%g%l%c%cnf%actual_immob
    sminn_to_plant              => clm3%g%l%c%cnf%sminn_to_plant
    fpi                     => clm3%g%l%c%cps%fpi
    fpi_vr                  => clm3%g%l%c%cps%fpi_vr
#ifndef NITRIF_DENITRIF
    sminn_to_denit_excess_vr => clm3%g%l%c%cnf%sminn_to_denit_excess_vr
#else
    pot_f_nit_vr           => clm3%g%l%c%cnf%pot_f_nit_vr
    pot_f_denit_vr         => clm3%g%l%c%cnf%pot_f_denit_vr
    f_nit_vr               => clm3%g%l%c%cnf%f_nit_vr
    f_denit_vr             => clm3%g%l%c%cnf%f_denit_vr
    actual_immob_no3_vr    => clm3%g%l%c%cnf%actual_immob_no3_vr
    actual_immob_nh4_vr    => clm3%g%l%c%cnf%actual_immob_nh4_vr
    smin_no3_to_plant_vr   => clm3%g%l%c%cnf%smin_no3_to_plant_vr
    smin_nh4_to_plant_vr   => clm3%g%l%c%cnf%smin_nh4_to_plant_vr
    n2_n2o_ratio_denit_vr  => clm3%g%l%c%cnf%n2_n2o_ratio_denit_vr
    f_n2o_denit_vr         => clm3%g%l%c%cnf%f_n2o_denit_vr
    f_n2o_nit_vr           => clm3%g%l%c%cnf%f_n2o_nit_vr
    f_n2o_tot_vr           => clm3%g%l%c%cnf%f_n2o_tot_vr
    fr_WFPS                => clm3%g%l%c%cnf%fr_WFPS
    smin_no3_vr            => clm3%g%l%c%cns%smin_no3_vr
    smin_nh4_vr            => clm3%g%l%c%cns%smin_nh4_vr
#endif
    supplement_to_sminn_vr => clm3%g%l%c%cnf%supplement_to_sminn_vr
    sminn_to_plant_vr      => clm3%g%l%c%cnf%sminn_to_plant_vr
    nfixation_prof         => clm3%g%l%c%cps%nfixation_prof
    potential_immob_vr     => clm3%g%l%c%cnf%potential_immob_vr
    actual_immob_vr        => clm3%g%l%c%cnf%actual_immob_vr
    aleafi                 => clm3%g%l%c%p%pps%aleafi
    astemi                 => clm3%g%l%c%p%pps%astemi
    aleaf                  => clm3%g%l%c%p%pps%aleaf
    astem                  => clm3%g%l%c%p%pps%astem

    ! set time steps
    dt = dtsrf

    do p = lbp , ubp
      iswood(p) = abs(woody(ivt(p))-1._rk8) < epsilon(1.0)
    end do

    ! Debug: Check PFT types encountered (only once per run)
    if (first_pft_check) then
      do fp = 1, num_soilp
        p = filter_soilp(fp)
        if (ivt(p) >= 0 .and. ivt(p) <= 25) then
          pft_count(ivt(p)) = pft_count(ivt(p)) + 1
        end if
      end do
      write(stdout,*) 'CNAllocation: PFT distribution in current timestep:'
      do fp = 0, 25
        if (pft_count(fp) > 0) then
          write(stdout,*) '  PFT ', fp, ': ', pft_count(fp), ' occurrences'
        end if
      end do
      if (pft_count(12) == 0) then
        write(stdout,*) '  WARNING: No PFT=12 (C3 Arctic Grass) found in this timestep!'
      else
        write(stdout,*) '  Found ', pft_count(12), ' PFT=12 (C3 Arctic Grass) occurrences'
      end if
      first_pft_check = .false.
    end if

    ! Get gridcell bounds and initialize arrays for gridcell-level PAR aggregation
    call get_proc_bounds(begg=begg, endg=endg)

    ! Preserve daily PAR restored by CNRest; initialize only if bounds changed.
    call initialize_daily_par()

    ! Allocate gridcell-level arrays if not already allocated (or if bounds changed)
    ! MOVED HERE: Must allocate BEFORE PAR accumulation code that uses par_gridcell
    if (.not. allocated(par_gridcell)) then
      if (begg <= endg) then
        allocate(par_gridcell(begg:endg))
        allocate(sumwt_gridcell(begg:endg))
        allocate(dominant_pft(begg:endg))
        allocate(max_wtgcell(begg:endg))
        ! Initialize arrays immediately after allocation to avoid uninitialized access
        do g = begg, endg
          par_gridcell(g) = 0.0_rk8
          sumwt_gridcell(g) = 0.0_rk8
          dominant_pft(g) = -1  ! Initialize to invalid value
          max_wtgcell(g) = 0.0_rk8
        end do
      end if
    end if

    ! After processing all PFTs, accumulate instantaneous gridcell-level PAR for daily mean
    ! This happens every timestep (accumulates throughout the day)
    ! Use gridcell-level atmospheric forcing directly (more reliable than PFT aggregation)
    ! MOVED HERE: Accumulation happens BEFORE daily mean calculation
    if (light_step_ready .and. allocated(par_daily_sum) .and. allocated(par_daily_count) .and. begg <= endg) then
      do g = begg, endg
        ! Calculate PAR directly from gridcell-level atmospheric forcing
        ! PAR = direct visible + diffuse visible (band 1)
        ! Check bounds before accessing forc_solad and forc_solai
        if (g >= lbound(forc_solad,1) .and. g <= ubound(forc_solad,1) .and. &
            g >= lbound(forc_solai,1) .and. g <= ubound(forc_solai,1)) then
          par_gridcell(g) = forc_solad(g,1) + forc_solai(g,1)
          ! Accumulate for daily mean (one value per timestep per gridcell)
          ! Only accumulate if PAR is valid (not NaN, can be zero at night)
          if (ieee_is_finite(par_gridcell(g)) .and. par_gridcell(g) >= 0.0_rk8) then
            par_daily_sum(g) = par_daily_sum(g) + par_gridcell(g)
            par_daily_count(g) = par_daily_count(g) + 1.0_rk8
          end if
        end if
      end do
      
      ! Debug: Print accumulation status for first gridcell (only first 50 timesteps to avoid flooding)
      if (timestep_counter < 50 .and. allocated(par_daily_sum) .and. begg <= endg .and. &
          begg >= lbound(forc_solad,1) .and. begg <= ubound(forc_solad,1) .and. &
          begg >= lbound(forc_solai,1) .and. begg <= ubound(forc_solai,1)) then
        write(stdout,*) 'DEBUG_PAR_ACCUM: Step=', timestep_counter, &
                        ' G=', begg, &
                        ' FORC_SOLAD=', forc_solad(begg,1), &
                        ' FORC_SOLAI=', forc_solai(begg,1), &
                        ' Current_Sum=', par_daily_sum(begg), &
                        ' Current_Count=', par_daily_count(begg)
      end if
    end if

    ! Check if this is the end of the current day
    ! If so, calculate daily mean PAR and reset accumulation arrays
    if (light_step_ready .and. is_end_curr_day()) then
      ! Debug: Print status at end of day
      write(stdout,*) 'DEBUG_PAR_CALC: End of day reached. Step=', timestep_counter
      
      if (allocated(par_daily_sum) .and. allocated(par_daily_count) .and. allocated(par_daily_mean)) then
        ! Debug: Check first gridcell status before calculation
        if (begg <= endg) then
          write(stdout,*) 'DEBUG_PAR_CALC_Check: G=', begg, &
                          ' Sum=', par_daily_sum(begg), &
                          ' Count=', par_daily_count(begg)
        end if
        
        g_count = 0
        max_daily_par = 0.0_rk8
        min_daily_par = 1.e10_rk8
        do g = begg, endg
          if (par_daily_count(g) > 0.0_rk8) then
            par_daily_mean(g) = par_daily_sum(g) / par_daily_count(g)
            if (par_daily_mean(g) > max_daily_par) max_daily_par = par_daily_mean(g)
            if (par_daily_mean(g) > 0.0_rk8 .and. par_daily_mean(g) < min_daily_par) &
                min_daily_par = par_daily_mean(g)
            g_count = g_count + 1
          else
            par_daily_mean(g) = 0.0_rk8
          end if
          ! Reset accumulation arrays for next day
          par_daily_sum(g) = 0.0_rk8
          par_daily_count(g) = 0.0_rk8
        end do
        ! Debug output (only first few times to verify calculation)
        if (first_daily_mean_debug) then
          write(stdout,*) 'CNAllocation: Calculated daily mean PAR for all gridcells'
          write(stdout,*) '  This happens at the end of each day (00:00 UTC)'
          write(stdout,*) '  Gridcells with valid daily mean: ', g_count
          if (g_count > 0) then
            write(stdout,*) '  Daily mean PAR range: ', min_daily_par, ' to ', max_daily_par, ' W/m^2'
          end if
          first_daily_mean_debug = .false.
        end if
      end if
    end if

    ! Pre-read all light stress bin files when month changes (avoids I/O bottleneck)
    ! This is called once per timestep, before the PFT loop
    if (light_step_ready) then
      ! Debug output (only once per timestep)
      if (first_timestep_debug .and. timestep_counter == 2) then
        write(stdout,*) 'CNAllocation: Calling updateLightStressData() to pre-read all bins'
        write(stdout,*) '  This happens ONCE per timestep, BEFORE the PFT loop'
        write(stdout,*) '  All file I/O is done here - no I/O in PFT loop!'
        first_timestep_debug = .false.
      end if
      call updateLightStressData()  ! Pre-reads all bins if month changed
    end if

    ! Initialize gridcell-level PAR arrays and find dominant PFT for each gridcell
    if (light_step_ready .and. allocated(par_gridcell) .and. begg <= endg) then
      do g = begg, endg
        sumwt_gridcell(g) = 0.0_rk8
        dominant_pft(g) = -1  ! Initialize to invalid value
        max_wtgcell(g) = 0.0_rk8
        ! Calculate gridcell-level PAR directly from atmospheric forcing
        ! PAR = direct visible + diffuse visible (band 1)
        ! This is more reliable than aggregating from PFT-level values
        ! Check bounds before accessing forc_solad and forc_solai
        if (g >= lbound(forc_solad,1) .and. g <= ubound(forc_solad,1) .and. &
            g >= lbound(forc_solai,1) .and. g <= ubound(forc_solai,1)) then
          par_gridcell(g) = forc_solad(g,1) + forc_solai(g,1)
        else
          par_gridcell(g) = 0.0_rk8  ! Default to zero if bounds check fails
        end if
      end do
      
      ! Find dominant PFT for each gridcell (PFT with maximum wtgcell)
      do fp = 1, num_soilp
        p = filter_soilp(fp)
        g = pgridcell(p)
        if (g >= begg .and. g <= endg .and. wtgcell(p) > max_wtgcell(g)) then
          max_wtgcell(g) = wtgcell(p)
          dominant_pft(g) = ivt(p)
        end if
      end do
    end if

    ! loop over pfts to assess the total plant N demand
    do fp = 1 , num_soilp
      p = filter_soilp(fp)

      ! get the time step total gross photosynthesis
      ! this is coming from the canopy fluxes code, and is the
      ! gpp that is used to control stomatal conductance.
      ! For the nitrogen downregulation code, this is assumed
      ! to be the potential gpp, and the actual gpp will be
      ! reduced due to N limitation.

      ! Convert psn from umol/m2/s -> gC/m2/s

      ! The input psn (psnsun and psnsha) are expressed per unit LAI
      ! in the sunlit and shaded canopy, respectively. These need to be
      ! scaled by laisun and laisha to get the total gpp for allocation

      psnsun_to_cpool(p) = psnsun(p) * laisun(p) * 12.011e-6_rk8
      psnshade_to_cpool(p) = psnsha(p) * laisha(p) * 12.011e-6_rk8

      if ( use_c13 ) then
        c13_psnsun_to_cpool(p) = c13_psnsun(p) * laisun(p) * 12.011e-6_rk8
        c13_psnshade_to_cpool(p) = c13_psnsha(p) * laisha(p) * 12.011e-6_rk8
      end if

      if ( use_c14 ) then
        c14_psnsun_to_cpool(p) = c14_psnsun(p) * laisun(p) * 12.011e-6_rk8
        c14_psnshade_to_cpool(p) = c14_psnsha(p) * laisha(p) * 12.011e-6_rk8
      end if

      gpp(p) = psnsun_to_cpool(p) + psnshade_to_cpool(p)

      ! Calculate PFT-level PAR for gridcell aggregation
      ! PAR = FSDSVD + FSDSVI (direct visible + diffuse visible solar radiation)
      ! Use PFT-level values if available, otherwise use gridcell-level forcing
      g = pgridcell(p)
      if (fsds_vis_d(p) == fsds_vis_d(p) .and. fsds_vis_i(p) == fsds_vis_i(p) .and. &
          (fsds_vis_d(p) > 0.0_rk8 .or. fsds_vis_i(p) > 0.0_rk8)) then
        ! Use PFT-level values if they are valid and non-zero
        par_pft(p) = fsds_vis_d(p) + fsds_vis_i(p)
      else if (g >= begg .and. g <= endg) then
        ! Fallback to gridcell-level atmospheric forcing (more reliable)
        ! forc_solad(g,1) is direct visible, forc_solai(g,1) is diffuse visible
        par_pft(p) = forc_solad(g,1) + forc_solai(g,1)
      else
        par_pft(p) = 0.0_rk8
      end if

      ! get the time step total maintenance respiration
      ! These fluxes should already be in gC/m2/s

      mr = leaf_mr(p) + froot_mr(p)
      if ( iswood(p) ) then
        mr = mr + livestem_mr(p) + livecroot_mr(p)
      else if ( ivt(p) >= npcropmin ) then
        if ( croplive(p) ) mr = mr + livestem_mr(p) + grain_mr(p)
      end if

      ! carbon flux available for allocation
      availc(p) = gpp(p) - mr

      ! new code added for isotope calculations, 7/1/05, PET
      ! If mr > gpp, then some mr comes from gpp, the rest comes from
      ! cpool (xsmr)
      if ( mr > 0._rk8 .and. availc(p) < 0._rk8 ) then
        curmr = gpp(p)
        curmr_ratio = curmr / mr
      else
        curmr_ratio = 1._rk8
      end if
      leaf_curmr(p) = leaf_mr(p) * curmr_ratio
      leaf_xsmr(p) = leaf_mr(p) - leaf_curmr(p)
      froot_curmr(p) = froot_mr(p) * curmr_ratio
      froot_xsmr(p) = froot_mr(p) - froot_curmr(p)
      livestem_curmr(p) = livestem_mr(p) * curmr_ratio
      livestem_xsmr(p) = livestem_mr(p) - livestem_curmr(p)
      livecroot_curmr(p) = livecroot_mr(p) * curmr_ratio
      livecroot_xsmr(p) = livecroot_mr(p) - livecroot_curmr(p)
      grain_curmr(p) = grain_mr(p) * curmr_ratio
      grain_xsmr(p) = grain_mr(p) - grain_curmr(p)

      ! no allocation when available c is negative
      availc(p) = max(availc(p),0.0_rk8)

      ! test for an xsmrpool deficit
      if ( xsmrpool(p) < 0.0_rk8 ) then
        ! Running a deficit in the xsmrpool, so the first priority is to let
        ! some availc from this timestep accumulate in xsmrpool.
        ! Determine rate of recovery for xsmrpool deficit

        xsmrpool_recover(p) = -xsmrpool(p)/(dayscrecover*secspday)
        if ( xsmrpool_recover(p) < availc(p) ) then
          ! available carbon reduced by amount for xsmrpool recovery
          availc(p) = availc(p) - xsmrpool_recover(p)
        else
          ! all of the available carbon goes to xsmrpool recovery
          xsmrpool_recover(p) = availc(p)
          availc(p) = 0.0_rk8
        end if
        cpool_to_xsmrpool(p) = xsmrpool_recover(p)
      end if

      ! Note: Gridcell-level PAR is now initialized directly from forc_solad/forc_solai
      ! No need to aggregate from PFT-level values, as gridcell-level forcing is more reliable
      ! We still calculate par_pft for potential future use, but gridcell PAR comes from forcing


      f1 = froot_leaf(ivt(p))
      f2 = croot_stem(ivt(p))
      ! Default: pass froot_leaf to Loop 2; override below when light_stress is applied
      if (allocated(f1_smoothed)) f1_smoothed(p) = froot_leaf(ivt(p))
      
      ! PFT12 uses the most recent completed day of gridcell visible radiation.
      ! Lookup returns missing outside the five bins or without usable background.
      if (ivt(p) == 12) then
        total_pft12 = total_pft12 + 1
        if (light_step_ready .and. allocated(par_daily_mean)) then
          g = pgridcell(p)
          if (g >= lbound(par_daily_mean,1) .and. g <= ubound(par_daily_mean,1)) then
            par_total = par_daily_mean(g)
            call compute_monthly_interp_weights(timwt_local)
            light_stress = getLightStressForBin(p, par_total, timwt_local, fpar_ratio)
            if (valid_light_stress(light_stress)) then
              f1_new = f1 * light_allocation_multiplier(light_stress, fpar_ratio)
              call curr_date(nextdate, kyr, kmo, kda, ksec)
              if (kmo >= 5 .and. kmo <= 9) then
                f1_min = 0.5_rk8
                f1_max = 2.0_rk8
              else
                f1_min = 0.85_rk8
                f1_max = 1.15_rk8
              end if
              f1 = max(f1_min, min(f1_max, f1_new))
              if (allocated(f1_smoothed)) f1_smoothed(p) = f1
            end if
          end if
        end if
      end if

      ! Store f1 for history output (modified by light stress or froot_leaf)
      clm3%g%l%c%p%pepv%f1_light_stress(p) = f1

      ! modified wood allocation to be 2.2 at npp=800 gC/m2/yr, 0.2 at npp=0,
      ! constrained so that it does not go lower than 0.2 (under negative
      ! annsum_npp)
      ! This variable allocation is only for trees. Shrubs have a constant
      ! allocation as specified in the pft-physiology file.
      !  The value is also used as a trigger here:
      !        -1.0 means to use the dynamic allocation (trees).
      if (stem_leaf(ivt(p)) == -1._rk8) then
        f3 = (2.7_rk8/(1.0_rk8+exp(-0.004_rk8 * &
               (annsum_npp(p) - 300.0_rk8)))) - 0.4_rk8
      else
        f3 = stem_leaf(ivt(p))
      end if

      f4 = flivewd(ivt(p))
      g1 = grperc(ivt(p))
      g2 = grpnow(ivt(p))
      cnl = leafcn(ivt(p))
      cnfr = frootcn(ivt(p))
      cnlw = livewdcn(ivt(p))
      cndw = deadwdcn(ivt(p))

      ! calculate f1 to f5 for prog crops following AgroIBIS subr phenocrop

      f5 = 0._rk8 ! continued intializations from above

      if ( ivt(p) >= npcropmin ) then ! skip 2 generic crops

        if ( croplive(p) ) then
          ! same phases appear in subroutine CropPhenology

          ! Phase 1 completed:
          ! ==================
          ! if hui is less than the number of gdd needed for filling of grain
          ! leaf emergence also has to have taken place for lai changes to occur
          ! and carbon assimilation
          ! Next phase: leaf emergence to start of leaf decline

          if (leafout(p) >= huileaf(p) .and. hui(p) < huigrain(p)) then

            ! allocation rules for crops based on maturity and linear decrease
            ! of amount allocated to roots over course of the growing season

            if ( peaklai(p) == 1 ) then ! lai at maximum allowed
              arepr(p) = 0._rk8
              aleaf(p) = 1.e-5_rk8
              astem(p) = 0._rk8
              aroot(p) = 1._rk8 - arepr(p) - aleaf(p) - astem(p)
            else
              arepr(p) = 0._rk8
              aroot(p) = max(0._rk8, min(1._rk8, arooti(ivt(p)) -   &
                          (arooti(ivt(p)) - arootf(ivt(p))) *  &
                           min(1._rk8, hui(p)/gddmaturity(p))))
              ! fraction alloc to leaf (from J Norman alloc curve)
              fleaf = fleafi(ivt(p)) * (exp(-bfact(ivt(p))) -         &
                      exp(-bfact(ivt(p))*hui(p)/huigrain(p))) / &
                      (exp(-bfact(ivt(p)))-1.0_rk8)
              aleaf(p) = max(1.e-5_rk8, (1._rk8 - aroot(p)) * fleaf)
              astem(p) = 1._rk8 - arepr(p) - aleaf(p) - aroot(p)
            end if

            ! AgroIBIS included here an immediate adjustment to aleaf & astem
            ! if the predicted lai from the above allocation coefficients
            ! exceeded laimx.
            ! We have decided to live with lais slightly higher than laimx by
            ! enforcing the cap in the following tstep through the peaklai
            ! logic above.

            astemi(p) = astem(p) ! save for use by equations after shift
            aleafi(p) = aleaf(p) ! to reproductive phenology stage begins
            grain_flag(p) = 0._rk8 ! setting to 0 while in phase 2

            ! Phase 2 completed:
            ! ==================
            ! shift allocation either when enough gdd are accumulated or
            ! maximum number of days has elapsed since planting

          else if ( hui(p) >= huigrain(p) ) then

            aroot(p) = max(0._rk8, min(1._rk8, arooti(ivt(p)) - &
                      (arooti(ivt(p)) - arootf(ivt(p))) * &
                      min(1._rk8, hui(p)/gddmaturity(p))))
            if (astemi(p) > astemf(ivt(p))) then
              astem(p) = max(0._rk8, max(astemf(ivt(p)), astem(p) * &
                         (1._rk8 - min((hui(p)-                 &
                         huigrain(p))/((gddmaturity(p)*declfact(ivt(p)))- &
                         huigrain(p)),1._rk8)**allconss(ivt(p)) )))
            end if
            if ( aleafi(p) > aleaff(ivt(p)) ) then
              aleaf(p) = max(1.e-5_rk8, max(aleaff(ivt(p)), aleaf(p) * &
                            (1._rk8 - min((hui(p)-                    &
                            huigrain(p))/((gddmaturity(p)*declfact(ivt(p)))- &
                            huigrain(p)),1._rk8)**allconsl(ivt(p)) )))
            end if

            ! Beth's retranslocation of leafn, stemn, rootn to organ
            ! Filter excess plant N to retransn pool for organ N
            ! Only do one time then hold grain_flag till onset next season

            ! slevis: Will astem ever = astemf exactly?
            ! Beth's response: ...looks like astem can equal astemf under the
            ! right circumstances.
            ! It might be worth a rewrite to capture what I was trying to do,
            ! but the retranslocation for corn and wheat begins at the beginning
            ! of the grain fill stage, but for soybean I was holding it until
            ! after the leaf and stem decline were complete. Looking at
            ! how astem is calculated, once the stem decline is near complete,
            ! astem should (usually) be set to astemf.
            ! The reason for holding off on soybean is that the retranslocation
            ! scheme begins at the beginning of the grain phase, when the leaf
            ! and stem are still growing, but declining.
            ! Since carbon is still getting allocated and now
            ! there is more nitrogen available, the nitrogen can be divertedi
            ! from grain. For corn and wheat the impact was probably enough to
            ! boost productivity, but for soybean the nitrogen was better off
            ! fulfilling the grain fill. It seems that if the peak lai is
            ! reached for soybean though that this would be bypassed
            ! altogether, not the intended outcome. I checked several of my
            ! output files and they all seemed to be going through the
            ! retranslocation loop for soybean - good news.

            if ( ivt(p) /= nsoybean .or. astem(p) == astemf(ivt(p)) ) then
              if ( grain_flag(p) == 0._rk8 ) then
                t1 = 1 / dt
                leafn_to_retransn(p) = t1 * ((leafc(p) / leafcn(ivt(p))) - &
                                             (leafc(p) / fleafcn(ivt(p))))
                livestemn_to_retransn(p) = t1 * ((livestemc(p) / &
                        livewdcn(ivt(p))) - (livestemc(p) / fstemcn(ivt(p))))
                frootn_to_retransn(p) = 0._rk8
                if ( ffrootcn(ivt(p)) > 0._rk8 ) then
                  frootn_to_retransn(p) = t1 * &
                          ((frootc(p) / frootcn(ivt(p))) - &
                          (frootc(p) / ffrootcn(ivt(p))))
                end if
                grain_flag(p) = 1._rk8
              end if
            end if
            arepr(p) = 1._rk8 - aroot(p) - astem(p) - aleaf(p)
          else                   ! pre emergence
            aleaf(p) = 1.e-5_rk8 ! allocation coefficients should be irrelevant
            astem(p) = 0._rk8    ! because crops have no live carbon pools;
            aroot(p) = 0._rk8    ! this applies to this "else" and to the "else"
            arepr(p) = 0._rk8    ! a few lines down
          end if
          f1 = aroot(p) / aleaf(p)
          ! Light stress factor for crops - applied to all PFTs with non-zero light_stress values
          f3 = astem(p) / aleaf(p)
          f5 = arepr(p) / aleaf(p)
          g1 = 0.25_rk8
        else   ! .not croplive
          f1 = 0._rk8
          f3 = 0._rk8
          f5 = 0._rk8
          g1 = 0.25_rk8
        end if
      end if

      ! based on available C, use constant allometric relationships to
      ! determine N requirements
      if ( iswood(p) ) then
        c_allometry(p) = (1._rk8+g1)*(1._rk8+f1+f3*(1._rk8+f2))
        n_allometry(p) = 1._rk8/cnl + f1/cnfr + (f3*f4*(1._rk8+f2))/cnlw + &
                       (f3*(1._rk8-f4)*(1._rk8+f2))/cndw
      else if (ivt(p) >= npcropmin) then ! skip generic crops
        cng = graincn(ivt(p))
        c_allometry(p) = (1._rk8+g1)*(1._rk8+f1+f5+f3*(1._rk8+f2))
        n_allometry(p) = 1._rk8/cnl + f1/cnfr + f5/cng + &
                (f3*f4*(1._rk8+f2))/cnlw + &
                (f3*(1._rk8-f4)*(1._rk8+f2))/cndw
      else
        c_allometry(p) = 1._rk8+g1+f1+f1*g1
        n_allometry(p) = 1._rk8/cnl + f1/cnfr
      end if
      plant_ndemand(p) = availc(p)*(n_allometry(p)/c_allometry(p))

      ! retranslocated N deployment depends on seasonal cycle of potential GPP
      ! (requires one year run to accumulate demand)

      tempsum_potential_gpp(p) = tempsum_potential_gpp(p) + gpp(p)

      ! Adding the following line to carry max retransn info to CN Annual Update
      tempmax_retransn(p) = max(tempmax_retransn(p),retransn(p))

      ! Beth's code: crops pull from retransn pool only during grain fill;
      !              retransn pool has N from leaves, stems, and roots for
      !              retranslocation

      if ( ivt(p) >= npcropmin .and. grain_flag(p) == 1._rk8 ) then
        avail_retransn(p) = plant_ndemand(p)
      else if ( ivt(p) < npcropmin .and. annsum_potential_gpp(p) > 0._rk8 ) then
        avail_retransn(p) = (annmax_retransn(p)/2._rk8) * &
                (gpp(p)/annsum_potential_gpp(p))/dt
      else
        avail_retransn(p) = 0.0_rk8
      end if

      ! make sure available retrans N doesn't exceed storage
      avail_retransn(p) = min(avail_retransn(p), retransn(p)/dt)

      ! modify plant N demand according to the availability of
      ! retranslocated N
      ! take from retransn pool at most the flux required to meet
      ! plant ndemand

      if (plant_ndemand(p) > avail_retransn(p)) then
        retransn_to_npool(p) = avail_retransn(p)
      else
        retransn_to_npool(p) = plant_ndemand(p)
      end if
      plant_ndemand(p) = plant_ndemand(p) - retransn_to_npool(p)

    end do ! end pft loop

    ! NOTE: PAR accumulation has been moved to BEFORE daily mean calculation
    ! (see lines 754-788) to ensure correct order: accumulate -> calculate mean -> reset

    ! now use the p2c routine to get the column-averaged plant_ndemand
    call p2c(num_soilc,filter_soilc,plant_ndemand,col_plant_ndemand)

#ifndef NITRIF_DENITRIF
    ! column loops to resolve plant/heterotroph competition for mineral N

    ! init sminn_tot
    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      sminn_tot(c) = 0.
    end do

    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
         c = filter_soilc(fc)
         sminn_tot(c) = sminn_tot(c) + sminn_vr(c,j) * dzsoi_decomp(j)
      end do
    end do

    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        if (sminn_tot(c) > 0.) then
          nuptake_prof(c,j) = sminn_vr(c,j) / sminn_tot(c)
        else
          nuptake_prof(c,j) = nfixation_prof(c,j)
        end if
        sum_ndemand_vr(c,j) = col_plant_ndemand(c) * nuptake_prof(c,j) + &
                potential_immob_vr(c,j)
      end do
    end do

    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        l = clandunit(c)
        if ( sum_ndemand_vr(c,j)*dt < sminn_vr(c,j) ) then
           ! N availability is not limiting immobilization or plant
           ! uptake, and both can proceed at their potential rates
           nlimit(c,j) = 0
           fpi_vr(c,j) = 1.0_rk8
           actual_immob_vr(c,j) = potential_immob_vr(c,j)
           sminn_to_plant_vr(c,j) = col_plant_ndemand(c) * nuptake_prof(c,j)
        else if ( carbon_only ) then !.or. &
          !       (crop_supln .and. (itypelun(l) == istcrop) .and. &
          !       (ivt(pfti(c)) >= npcropmin)) )then
          ! this code block controls the addition of N to sminn pool
          ! to eliminate any N limitation, when Carbon_Only is set.
          !  This lets the model behave essentially as a carbon-only model,
          ! but with the benefit of keeping track of the N additions needed to
          ! eliminate N limitations, so there is still a diagnostic quantity
          ! that describes the degree of N limitation at steady-state.
          nlimit(c,j) = 1
          fpi_vr(c,j) = 1.0_rk8
          actual_immob_vr(c,j) = potential_immob_vr(c,j)
          sminn_to_plant_vr(c,j) =  col_plant_ndemand(c) * nuptake_prof(c,j)
          supplement_to_sminn_vr(c,j) = sum_ndemand_vr(c,j) - (sminn_vr(c,j)/dt)
        else
          ! N availability can not satisfy the sum of immobilization and
          ! plant growth demands, so these two demands compete for available
          ! soil mineral N resource.

          nlimit(c,j) = 1
          if ( sum_ndemand_vr(c,j) > 0.0_rk8 ) then
            actual_immob_vr(c,j) = (sminn_vr(c,j)/dt) * &
                    (potential_immob_vr(c,j) / sum_ndemand_vr(c,j))
          else
            actual_immob_vr(c,j) = 0.0_rk8
          end if

          if ( potential_immob_vr(c,j) > 0.0_rk8 ) then
            fpi_vr(c,j) = actual_immob_vr(c,j) / potential_immob_vr(c,j)
          else
            fpi_vr(c,j) = 0.0_rk8
          end if
          sminn_to_plant_vr(c,j) = (sminn_vr(c,j)/dt) - actual_immob_vr(c,j)
        end if
      end do
    end do

    ! sum up N fluxes to plant
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        sminn_to_plant(c) = sminn_to_plant(c) + &
                sminn_to_plant_vr(c,j) * dzsoi_decomp(j)
      end do
    end do

    ! give plants a second pass to see if there is any mineral N left over
    ! with which to satisfy residual N demand.
    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      residual_sminn(c) = 0._rk8
    end do

    ! sum up total N left over after initial plant and immobilization fluxes
    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      residual_plant_ndemand(c) = col_plant_ndemand(c) - sminn_to_plant(c)
    end do
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        if ( residual_plant_ndemand(c) > 0._rk8 ) then
          if ( nlimit(c,j) == 0 ) then
            residual_sminn_vr(c,j) = max(sminn_vr(c,j) - &
                    (actual_immob_vr(c,j) + sminn_to_plant_vr(c,j) ) * dt, 0._rk8)
            residual_sminn(c) = residual_sminn(c) + &
                    residual_sminn_vr(c,j) * dzsoi_decomp(j)
          else
            residual_sminn_vr(c,j)  = 0._rk8
          end if
        end if
      end do
    end do

    ! distribute residual N to plants
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        if ( residual_plant_ndemand(c) > 0._rk8 .and. &
             residual_sminn(c) > 0._rk8 .and. nlimit(c,j) == 0 ) then
          sminn_to_plant_vr(c,j) = sminn_to_plant_vr(c,j) + &
                  residual_sminn_vr(c,j) * &
                  min(( residual_plant_ndemand(c) *  dt ) / &
                  residual_sminn(c), 1._rk8) / dt
        end if
      end do
    end do

    ! re-sum up N fluxes to plant
    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      sminn_to_plant(c) = 0._rk8
    end do
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        sminn_to_plant(c) = sminn_to_plant(c) + &
                sminn_to_plant_vr(c,j) * dzsoi_decomp(j)
        sum_ndemand_vr(c,j) = potential_immob_vr(c,j) + sminn_to_plant_vr(c,j)
      end do
    end do

    ! under conditions of excess N, some proportion is assumed to
    ! be lost to denitrification, in addition to the constant
    ! proportion lost in the decomposition pathways
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        if ( (sminn_to_plant_vr(c,j) + actual_immob_vr(c,j))*dt < &
                sminn_vr(c,j) ) then
          sminn_to_denit_excess_vr(c,j) = max(bdnr*((sminn_vr(c,j)/dt) - &
                  sum_ndemand_vr(c,j)),0._rk8)
        else
          sminn_to_denit_excess_vr(c,j) = 0._rk8
        end if
      end do
    end do

    ! sum up N fluxes to immobilization
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        actual_immob(c) = actual_immob(c) + &
                actual_immob_vr(c,j) * dzsoi_decomp(j)
        potential_immob(c) = potential_immob(c) + &
                potential_immob_vr(c,j) * dzsoi_decomp(j)
      end do
    end do

    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      ! calculate the fraction of potential growth that can be
      ! acheived with the N available to plants
      if (col_plant_ndemand(c) > 0.0_rk8) then
        fpg(c) = sminn_to_plant(c) / col_plant_ndemand(c)
      else
        fpg(c) = 1.0_rk8
      end if

      ! calculate the fraction of immobilization realized
      ! (for diagnostic purposes)
      if ( potential_immob(c) > 0.0_rk8 ) then
        fpi(c) = actual_immob(c) / potential_immob(c)
      else
        fpi(c) = 1.0_rk8
      end if
    end do

#else
    !----------NITRIF_DENITRIF-------------!
    ! column loops to resolve plant/heterotroph/nitrifier/denitrifier
    ! competition for mineral N

    ! init total mineral N pools
    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      sminn_tot(c) = 0.
    end do

    ! sum up total mineral N pools
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        sminn_tot(c) = sminn_tot(c) + &
                (smin_no3_vr(c,j) + smin_nh4_vr(c,j)) * dzsoi_decomp(j)
      end do
    end do

    ! define N uptake profile for initial vertical distribution of plant N
    ! uptake, assuming plant seeks N from where it is most abundant
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        if (sminn_tot(c) > 0.) then
          nuptake_prof(c,j) = sminn_vr(c,j) / sminn_tot(c)
        else
          nuptake_prof(c,j) = nfixation_prof(c,j)
        end if
      end do
    end do

    ! main column/vertical loop
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        l = clandunit(c)

        !  first compete for nh4
        sum_nh4_demand(c,j) = col_plant_ndemand(c) * nuptake_prof(c,j) + &
                potential_immob_vr(c,j) + pot_f_nit_vr(c,j)
        sum_nh4_demand_scaled(c,j) = col_plant_ndemand(c)*nuptake_prof(c,j) * &
                compet_plant_nh4 + potential_immob_vr(c,j)*compet_decomp_nh4 + &
                pot_f_nit_vr(c,j)*compet_nit
        if ( sum_nh4_demand(c,j)*dt < smin_nh4_vr(c,j) ) then
          ! NH4 availability is not limiting immobilization or plant
          ! uptake, and all can proceed at their potential rates
          nlimit_nh4(c,j) = 0
          fpi_nh4_vr(c,j) = 1.0_rk8
          actual_immob_nh4_vr(c,j) = potential_immob_vr(c,j)
          smin_nh4_to_plant_vr(c,j) = col_plant_ndemand(c) * nuptake_prof(c,j)

          f_nit_vr(c,j) = pot_f_nit_vr(c,j)

        else
          ! NH4 availability can not satisfy the sum of immobilization,
          ! nitrification, and plant growth demands, so these three demands
          ! compete for available soil mineral NH4 resource.
          nlimit_nh4(c,j) = 1
          if ( sum_nh4_demand(c,j) > 0.0_rk8 ) then
            actual_immob_nh4_vr(c,j) = min((smin_nh4_vr(c,j)/dt)*&
                 (potential_immob_vr(c,j)*compet_decomp_nh4 / &
                 sum_nh4_demand_scaled(c,j)), potential_immob_vr(c,j))
            smin_nh4_to_plant_vr(c,j) = min((smin_nh4_vr(c,j)/dt)*&
                 (col_plant_ndemand(c)*nuptake_prof(c,j)*compet_plant_nh4 / &
                 sum_nh4_demand_scaled(c,j)), &
                 col_plant_ndemand(c)*nuptake_prof(c,j))
            f_nit_vr(c,j) =  min((smin_nh4_vr(c,j)/dt)*(pot_f_nit_vr(c,j)*&
               compet_nit / sum_nh4_demand_scaled(c,j)), pot_f_nit_vr(c,j))
          else
            actual_immob_nh4_vr(c,j) = 0.0_rk8
            smin_nh4_to_plant_vr(c,j) = 0.0_rk8
            f_nit_vr(c,j) = 0.0_rk8
          end if

          if ( potential_immob_vr(c,j) > 0.0_rk8 ) then
            fpi_nh4_vr(c,j) = actual_immob_nh4_vr(c,j) / potential_immob_vr(c,j)
          else
            fpi_nh4_vr(c,j) = 0.0_rk8
          end if
        end if

        ! next compete for no3
        sum_no3_demand(c,j) = (col_plant_ndemand(c)*nuptake_prof(c,j)-&
           smin_nh4_to_plant_vr(c,j)) + (potential_immob_vr(c,j)-&
           actual_immob_nh4_vr(c,j)) + pot_f_denit_vr(c,j)
        sum_no3_demand_scaled(c,j) = (col_plant_ndemand(c)*&
           nuptake_prof(c,j)-smin_nh4_to_plant_vr(c,j))*compet_plant_no3 + &
              (potential_immob_vr(c,j)-actual_immob_nh4_vr(c,j))*&
              compet_decomp_no3 + pot_f_denit_vr(c,j)*compet_denit

        if ( sum_no3_demand(c,j)*dt < smin_no3_vr(c,j) ) then
          ! NO3 availability is not limiting immobilization or plant
          ! uptake, and all can proceed at their potential rates
          nlimit_no3(c,j) = 1
          fpi_no3_vr(c,j) = 1.0_rk8 -  fpi_nh4_vr(c,j)
            actual_immob_no3_vr(c,j) = (potential_immob_vr(c,j) - &
                    actual_immob_nh4_vr(c,j))
          smin_no3_to_plant_vr(c,j) = (col_plant_ndemand(c) * &
                  nuptake_prof(c,j) - smin_nh4_to_plant_vr(c,j))
          f_denit_vr(c,j) = pot_f_denit_vr(c,j)
        else
          ! NO3 availability can not satisfy the sum of immobilization,
          ! denitrification, and plant growth demands, so these three
          ! demands compete for available soil mineral NO3 resource.
          nlimit_no3(c,j) = 1
          if ( sum_no3_demand(c,j) > 0.0_rk8 ) then
            actual_immob_no3_vr(c,j) = min((smin_no3_vr(c,j)/dt)*&
                 ((potential_immob_vr(c,j)-actual_immob_nh4_vr(c,j))*&
                 compet_decomp_no3 / sum_no3_demand_scaled(c,j)), &
                    potential_immob_vr(c,j)-actual_immob_nh4_vr(c,j))
            smin_no3_to_plant_vr(c,j) = min((smin_no3_vr(c,j)/dt)*&
                 ((col_plant_ndemand(c)*nuptake_prof(c,j)-&
                 smin_nh4_to_plant_vr(c,j))*compet_plant_no3 / &
                 sum_no3_demand_scaled(c,j)), &
                 col_plant_ndemand(c)*nuptake_prof(c,j) - &
                 smin_nh4_to_plant_vr(c,j))
            f_denit_vr(c,j) =  min((smin_no3_vr(c,j)/dt)*&
                 (pot_f_denit_vr(c,j)*compet_denit / &
                 sum_no3_demand_scaled(c,j)), pot_f_denit_vr(c,j))
          else
            actual_immob_no3_vr(c,j) = 0.0_rk8
            smin_no3_to_plant_vr(c,j) = 0.0_rk8
            f_denit_vr(c,j) = 0.0_rk8
          end if

          if ( potential_immob_vr(c,j) > 0.0_rk8 ) then
            fpi_no3_vr(c,j) = actual_immob_no3_vr(c,j) / potential_immob_vr(c,j)
          else
            fpi_no3_vr(c,j) = 0.0_rk8
          end if

        end if

        ! n2o emissions: n2o from nitr is const fraction, n2o from denitr
        ! is calculated in nitrif_denitrif
        f_n2o_nit_vr(c,j) = f_nit_vr(c,j) * nitrif_n2o_loss_frac
        f_n2o_denit_vr(c,j) = f_denit_vr(c,j) / &
                (1._rk8 + n2_n2o_ratio_denit_vr(c,j))


        ! samy : Calculation of total N2O emission from soil to atmosphere (
        ! retrieved from Dynamical Land Ecosystem Model (DLEM))
        f_n2o_tot_vr(c,j) = 0.021_rk8 * &
          ((0.001_rk8 * f_nit_vr(c,j)) + f_denit_vr(c,j)) * &
          ((10_rk8**(h2osoi_vol(c,j)/fr_WFPS(c,j))*0.026_rk8 - 1.66_rk8) / &
          (1_rk8 + 10_rk8**(h2osoi_vol(c,j)/fr_WFPS(c,j)))*0.026_rk8 - 1.66_rk8)

        ! this code block controls the addition of N to sminn pool
        ! to eliminate any N limitation, when Carbon_Only is set.  This lets the
        ! model behave essentially as a carbon-only model, but with the
        ! benefit of keeping track of the N additions needed to
        ! eliminate N limitations, so there is still a diagnostic quantity
        ! that describes the degree of N limitation at steady-state.

        if ( carbon_only ) then !.or. &
!            (crop_supln .and. (itypelun(l) == istcrop) .and. &
!            (ivt(pfti(c)) >= npcropmin)) ) then

          if ( fpi_no3_vr(c,j) + fpi_nh4_vr(c,j) < 1._rk8 ) then
            fpi_nh4_vr(c,j) = 1.0_rk8 - fpi_no3_vr(c,j)
            supplement_to_sminn_vr(c,j) = (potential_immob_vr(c,j) - &
                    actual_immob_no3_vr(c,j)) - actual_immob_nh4_vr(c,j)
            ! update to new values that satisfy demand
            actual_immob_nh4_vr(c,j) = potential_immob_vr(c,j) - &
                    actual_immob_no3_vr(c,j)
          end if
          if ( smin_no3_to_plant_vr(c,j) + smin_nh4_to_plant_vr(c,j) < &
                  col_plant_ndemand(c)*nuptake_prof(c,j) ) then
            ! use old values
            supplement_to_sminn_vr(c,j) = supplement_to_sminn_vr(c,j) + &
                 (col_plant_ndemand(c)*nuptake_prof(c,j) - &
                 smin_no3_to_plant_vr(c,j)) - smin_nh4_to_plant_vr(c,j)
            smin_nh4_to_plant_vr(c,j) = col_plant_ndemand(c) * &
                    nuptake_prof(c,j) - smin_no3_to_plant_vr(c,j)
          end if
          sminn_to_plant_vr(c,j) = smin_no3_to_plant_vr(c,j) + &
                  smin_nh4_to_plant_vr(c,j)
        end if

        ! sum up no3 and nh4 fluxes
        fpi_vr(c,j) = fpi_no3_vr(c,j) + fpi_nh4_vr(c,j)
        sminn_to_plant_vr(c,j) = smin_no3_to_plant_vr(c,j) + &
                smin_nh4_to_plant_vr(c,j)
        actual_immob_vr(c,j) = actual_immob_no3_vr(c,j) + &
                actual_immob_nh4_vr(c,j)
      end do
    end do

    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      ! sum up N fluxes to plant after initial competition
      sminn_to_plant(c) = 0._rk8
    end do
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        sminn_to_plant(c) = sminn_to_plant(c) + &
                sminn_to_plant_vr(c,j) * dzsoi_decomp(j)
      end do
    end do

    ! give plants a second pass to see if there is any mineral N left over
    ! with which to satisfy residual N demand.
    ! first take frm nh4 pool; then take from no3 pool
    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      residual_plant_ndemand(c) = col_plant_ndemand(c) - sminn_to_plant(c)
      residual_smin_nh4(c) = 0._rk8
    end do
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        if (residual_plant_ndemand(c) > 0._rk8 ) then
          if (nlimit_nh4(c,j) == 0) then
            residual_smin_nh4_vr(c,j) = max(smin_nh4_vr(c,j) - &
                    (actual_immob_vr(c,j) + smin_nh4_to_plant_vr(c,j) ) * &
                    dt, 0._rk8)
            residual_smin_nh4(c) = residual_smin_nh4(c) + &
                    residual_smin_nh4_vr(c,j) * dzsoi_decomp(j)
          else
            residual_smin_nh4_vr(c,j)  = 0._rk8
          end if
          if ( residual_smin_nh4(c) > 0._rk8 .and. nlimit_nh4(c,j) == 0 ) then
            smin_nh4_to_plant_vr(c,j) = smin_nh4_to_plant_vr(c,j) + &
                    residual_smin_nh4_vr(c,j) * &
                    min(( residual_plant_ndemand(c) * dt ) / &
                    residual_smin_nh4(c), 1._rk8) / dt
          end if
        end if
      end do
    end do

    ! re-sum up N fluxes to plant after second pass for nh4
    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      sminn_to_plant(c) = 0._rk8
    end do
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        sminn_to_plant_vr(c,j) = smin_nh4_to_plant_vr(c,j) + &
                smin_no3_to_plant_vr(c,j)
        sminn_to_plant(c) = sminn_to_plant(c) + &
                (sminn_to_plant_vr(c,j)) * dzsoi_decomp(j)
      end do
    end do

    !
    ! and now do second pass for no3
    do fc=1,num_soilc
      c = filter_soilc(fc)
      residual_plant_ndemand(c) = col_plant_ndemand(c) - sminn_to_plant(c)
      residual_smin_no3(c) = 0._rk8
    end do

    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        if (residual_plant_ndemand(c) > 0._rk8 ) then
          if ( nlimit_no3(c,j) == 0 ) then
            residual_smin_no3_vr(c,j) = max(smin_no3_vr(c,j) - &
                    (actual_immob_vr(c,j) + smin_no3_to_plant_vr(c,j) ) * &
                    dt, 0._rk8)
            residual_smin_no3(c) = residual_smin_no3(c) + &
                    residual_smin_no3_vr(c,j) * dzsoi_decomp(j)
          else
            residual_smin_no3_vr(c,j)  = 0._rk8
          end if

          if ( residual_smin_no3(c) > 0._rk8 .and. nlimit_no3(c,j) == 0 ) then
            smin_no3_to_plant_vr(c,j) = smin_no3_to_plant_vr(c,j) + &
                    residual_smin_no3_vr(c,j) * &
                    min(( residual_plant_ndemand(c) *  dt ) / &
                    residual_smin_no3(c), 1._rk8) / dt
          end if
        end if
      end do
    end do

    ! re-sum up N fluxes to plant after second passes of both no3 and nh4
    do fc=1,num_soilc
      c = filter_soilc(fc)
      sminn_to_plant(c) = 0._rk8
    end do
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        sminn_to_plant_vr(c,j) = smin_nh4_to_plant_vr(c,j) + &
                smin_no3_to_plant_vr(c,j)
        sminn_to_plant(c) = sminn_to_plant(c) + &
                (sminn_to_plant_vr(c,j)) * dzsoi_decomp(j)
      end do
    end do

    ! sum up N fluxes to immobilization
    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      actual_immob(c) = 0._rk8
      potential_immob(c) = 0._rk8
    end do
    do j = 1 , nlevdecomp
      do fc = 1 , num_soilc
        c = filter_soilc(fc)
        actual_immob(c) = actual_immob(c) + &
                actual_immob_vr(c,j) * dzsoi_decomp(j)
        potential_immob(c) = potential_immob(c) + &
                potential_immob_vr(c,j) * dzsoi_decomp(j)
      end do
    end do


    do fc = 1 , num_soilc
      c = filter_soilc(fc)
      ! calculate the fraction of potential growth that can be
      ! acheived with the N available to plants
      if ( col_plant_ndemand(c) > 0.0_rk8 ) then
        fpg(c) = sminn_to_plant(c) / col_plant_ndemand(c)
      else
        fpg(c) = 1._rk8
      end if

      ! calculate the fraction of immobilization realized
      ! (for diagnostic purposes)
      if ( potential_immob(c) > 0.0_rk8 ) then
        fpi(c) = actual_immob(c) / potential_immob(c)
      else
        fpi(c) = 1._rk8
      end if
    end do ! end of column loops
#endif

    ! start new pft loop to distribute the available N between the
    ! competing pfts on the basis of relative demand, and allocate C and N to
    ! new growth and storage

    do fp = 1 , num_soilp
      p = filter_soilp(fp)
      c = pcolumn(p)

      ! set some local allocation variables
      f1 = froot_leaf(ivt(p))
      f2 = croot_stem(ivt(p))
      
      ! Use same f1 as Loop 1 (set in Loop 1 each timestep)
      if (allocated(f1_smoothed)) then
        if (f1_smoothed(p) == f1_smoothed(p)) then  ! Check if not NaN (set in Loop 1)
          f1 = f1_smoothed(p)
        end if
      end if

      ! modified wood allocation to be 2.2 at npp=800 gC/m2/yr, 0.2 at npp=0,
      ! constrained so that it does not go lower than 0.2 (under negative
      ! annsum_npp)
      ! There was an error in this formula in previous version, where the
      ! coefficient was 0.004 instead of 0.0025.
      ! This variable allocation is only for trees. Shrubs have a constant
      ! allocation as specified in the pft-physiology file.
      !  The value is also used as a trigger here:
      !         -1.0 means to use the dynamic allocation (trees).
      if ( stem_leaf(ivt(p)) == -1._rk8 ) then
        f3 = (2.7_rk8/(1.0_rk8 + &
          exp(-0.004_rk8*(annsum_npp(p) - 300.0_rk8)))) - 0.4_rk8
      else
        f3 = stem_leaf(ivt(p))
      end if

      f4 = flivewd(ivt(p))
      g1 = grperc(ivt(p))
      g2 = grpnow(ivt(p))
      cnl = leafcn(ivt(p))
      cnfr = frootcn(ivt(p))
      cnlw = livewdcn(ivt(p))
      cndw = deadwdcn(ivt(p))
      fcur = fcur2(ivt(p))

      if ( ivt(p) >= npcropmin ) then ! skip 2 generic crops
        if ( croplive(p) ) then
          f1 = aroot(p) / aleaf(p)
          ! Light stress factor for crops - applied to all PFTs with non-zero light_stress values
          f3 = astem(p) / aleaf(p)
          f5 = arepr(p) / aleaf(p)
          g1 = 0.25_rk8
        else
          f1 = 0._rk8
          f3 = 0._rk8
          f5 = 0._rk8
          g1 = 0.25_rk8
        end if
      end if

      ! increase fcur linearly with ndays_active, until fcur reaches 1.0 at
      ! ndays_active = days/year.
      ! This prevents the continued storage of C and N.
      ! turning off this correction (PET, 12/11/03), instead using bgtr in
      ! phenology algorithm.
      !fcur = fcur + (1._rk8 - fcur)*lgsf(p)
      sminn_to_npool(p) = plant_ndemand(p) * fpg(c)
      plant_nalloc(p) = sminn_to_npool(p) + retransn_to_npool(p)

      ! calculate the associated carbon allocation, and the excess
      ! carbon flux that must be accounted for through downregulation
      plant_calloc(p) = plant_nalloc(p) * (c_allometry(p)/n_allometry(p))

      ! samy : the following condition applied to obtain reasonable values
      ! of downregulation

      !if (ivt(p) == nbrdlf_evr_trp_tree) then
      !  plant_calloc(p) = 0.9_rk8 * plant_nalloc(p) * &
      !                (c_allometry(p)/n_allometry(p))
      !else
      !  plant_calloc(p) = 0.8_rk8 * plant_nalloc(p) * &
      !                (c_allometry(p)/n_allometry(p))
      !end if

      excess_cflux(p) = availc(p) - plant_calloc(p)

      ! reduce gpp fluxes due to N limitation
      if ( gpp(p) > 0.0_rk8 ) then
        downreg(p) = excess_cflux(p)/gpp(p)
        psnsun_to_cpool(p) = psnsun_to_cpool(p)*(1._rk8 - downreg(p))
        psnshade_to_cpool(p) = psnshade_to_cpool(p)*(1._rk8 - downreg(p))
        if ( use_c13 ) then
          c13_psnsun_to_cpool(p) = c13_psnsun_to_cpool(p)*(1._rk8 - downreg(p))
          c13_psnshade_to_cpool(p) = &
                  c13_psnshade_to_cpool(p)*(1._rk8 - downreg(p))
        end if
        if ( use_c14 ) then
          c14_psnsun_to_cpool(p) = c14_psnsun_to_cpool(p)*(1._rk8 - downreg(p))
          c14_psnshade_to_cpool(p) = &
                  c14_psnshade_to_cpool(p)*(1._rk8 - downreg(p))
        end if
      end if

      ! calculate the amount of new leaf C dictated by these allocation
      ! decisions, and calculate the daily fluxes of C and N to current
      ! growth and storage pools

      ! fcur is the proportion of this day's growth that is displayed now,
      ! the remainder going into storage for display next year through the
      ! transfer pools

      nlc = plant_calloc(p) / c_allometry(p)
      cpool_to_leafc(p) = nlc * fcur
      cpool_to_leafc_storage(p) = nlc * (1._rk8 - fcur)
      cpool_to_frootc(p) = nlc * f1 * fcur
      cpool_to_frootc_storage(p) = nlc * f1 * (1._rk8 - fcur)
      if ( iswood(p) ) then
        cpool_to_livestemc(p) = nlc * f3 * f4 * fcur
        cpool_to_livestemc_storage(p) = nlc * f3 * f4 * (1._rk8 - fcur)
        cpool_to_deadstemc(p) = nlc * f3 * (1._rk8 - f4) * fcur
        cpool_to_deadstemc_storage(p)  = nlc * f3 * (1._rk8 - f4) * (1._rk8 - fcur)
        cpool_to_livecrootc(p) = nlc * f2 * f3 * f4 * fcur
        cpool_to_livecrootc_storage(p) = nlc * f2 * f3 * f4 * (1._rk8 - fcur)
        cpool_to_deadcrootc(p) = nlc * f2 * f3 * (1._rk8 - f4) * fcur
        cpool_to_deadcrootc_storage(p) = nlc * f2 * f3 * (1._rk8 - f4) * &
                                         (1._rk8 - fcur)
      end if
      if ( ivt(p) >= npcropmin ) then ! skip 2 generic crops
        cpool_to_livestemc(p) = nlc * f3 * f4 * fcur
        cpool_to_livestemc_storage(p) = nlc * f3 * f4 * (1._rk8 - fcur)
        cpool_to_deadstemc(p) = nlc * f3 * (1._rk8 - f4) * fcur
        cpool_to_deadstemc_storage(p) = nlc * f3 * (1._rk8 - f4) * (1._rk8 - fcur)
        cpool_to_livecrootc(p) = nlc * f2 * f3 * f4 * fcur
        cpool_to_livecrootc_storage(p) = nlc * f2 * f3 * f4 * (1._rk8 - fcur)
        cpool_to_deadcrootc(p) = nlc * f2 * f3 * (1._rk8 - f4) * fcur
        cpool_to_deadcrootc_storage(p) = nlc * f2 * f3 * (1._rk8 - f4) * &
                                         (1._rk8 - fcur)
        cpool_to_grainc(p) = nlc * f5 * fcur
        cpool_to_grainc_storage(p) = nlc * f5 * (1._rk8 -fcur)
      end if

      ! corresponding N fluxes
      npool_to_leafn(p) = (nlc / cnl) * fcur
      npool_to_leafn_storage(p) = (nlc / cnl) * (1._rk8 - fcur)
      npool_to_frootn(p) = (nlc * f1 / cnfr) * fcur
      npool_to_frootn_storage(p) = (nlc * f1 / cnfr) * (1._rk8 - fcur)
      if ( iswood(p) ) then
        npool_to_livestemn(p) = (nlc * f3 * f4 / cnlw) * fcur
        npool_to_livestemn_storage(p)  = (nlc * f3 * f4 / cnlw) * (1._rk8 - fcur)
        npool_to_deadstemn(p) = (nlc * f3 * (1._rk8 - f4) / cndw) * fcur
        npool_to_deadstemn_storage(p)  = (nlc * f3 * (1._rk8 - f4) / cndw) * &
                                         (1._rk8 - fcur)
        npool_to_livecrootn(p) = (nlc * f2 * f3 * f4 / cnlw) * fcur
        npool_to_livecrootn_storage(p) = (nlc * f2 * f3 * f4 / cnlw) * &
                                         (1._rk8 - fcur)
        npool_to_deadcrootn(p) = (nlc * f2 * f3 * (1._rk8 - f4) / cndw) * fcur
        npool_to_deadcrootn_storage(p) = (nlc * f2 * f3 * &
                (1._rk8 - f4) / cndw) * (1._rk8 - fcur)
      end if
      if ( ivt(p) >= npcropmin ) then ! skip 2 generic crops
        cng = graincn(ivt(p))
        npool_to_livestemn(p) = (nlc * f3 * f4 / cnlw) * fcur
        npool_to_livestemn_storage(p) = (nlc * f3 * f4 / cnlw) * (1._rk8 - fcur)
        npool_to_deadstemn(p) = (nlc * f3 * (1._rk8 - f4) / cndw) * fcur
        npool_to_deadstemn_storage(p) = (nlc * f3 * (1._rk8 - f4) / cndw) * &
                                        (1._rk8 - fcur)
        npool_to_livecrootn(p) = (nlc * f2 * f3 * f4 / cnlw) * fcur
        npool_to_livecrootn_storage(p) = (nlc * f2 * f3 * f4 / cnlw) * &
                                         (1._rk8 - fcur)
        npool_to_deadcrootn(p) = (nlc * f2 * f3 * (1._rk8 - f4) / cndw) * fcur
        npool_to_deadcrootn_storage(p) = (nlc * f2 * f3 * &
                (1._rk8 - f4) / cndw) * (1._rk8 - fcur)
        npool_to_grainn(p) = (nlc * f5 / cng) * fcur
        npool_to_grainn_storage(p) = (nlc * f5 / cng) * (1._rk8 -fcur)
      end if

      ! Calculate the amount of carbon that needs to go into growth
      ! respiration storage to satisfy all of the storage growth demands.
      ! Allows for the fraction of growth respiration that is released at the
      ! time of fixation, versus the remaining fraction that is stored for
      ! release at the time of display. Note that all the growth respiration
      ! fluxes that get released on a given timestep are calculated in
      ! growth_resp(), but that the storage of C for growth resp during
      ! display of transferred growth is assigned here.

      gresp_storage = cpool_to_leafc_storage(p) + cpool_to_frootc_storage(p)
      if ( iswood(p) ) then
        gresp_storage = gresp_storage + cpool_to_livestemc_storage(p)
        gresp_storage = gresp_storage + cpool_to_deadstemc_storage(p)
        gresp_storage = gresp_storage + cpool_to_livecrootc_storage(p)
        gresp_storage = gresp_storage + cpool_to_deadcrootc_storage(p)
      end if
      if (ivt(p) >= npcropmin) then ! skip 2 generic crops
        gresp_storage = gresp_storage + cpool_to_livestemc_storage(p)
        gresp_storage = gresp_storage + cpool_to_grainc_storage(p)
      end if
      cpool_to_gresp_storage(p) = gresp_storage * g1 * (1._rk8 - g2)

    end do ! end pft loop

    ! Output PFT 12 statistics at end of subroutine (only once per run)
    if (first_pft12_stat_output .and. timestep_counter > 1) then
      write(stdout,*) '========================================'
      write(stdout,*) 'PFT 12 Statistics:'
      write(stdout,*) '  Total PFT 12 encountered: ', total_pft12
      write(stdout,*) '  Skipped (dominant_pft != 12): ', skipped_pft12
      if (total_pft12 > 0) then
        write(stdout,*) '  Processed (dominant_pft == 12): ', total_pft12 - skipped_pft12
        write(stdout,*) '  Skip ratio: ', real(skipped_pft12) / real(total_pft12) * 100.0, '%'
      end if
      write(stdout,*) '========================================'
      first_pft12_stat_output = .false.
    end if

  end subroutine CNAllocation

#endif

  pure real(rk8) function light_allocation_multiplier(lue_ratio, canopy_ratio) result(multiplier)
    real(rk8), intent(in) :: lue_ratio, canopy_ratio
    real(rk8) :: log_lue, log_canopy, weight

    log_lue = log(max(light_bias_min, min(light_bias_max, lue_ratio)))
    if (.not. valid_light_stress(canopy_ratio) .or. canopy_ratio >= fpar_ratio_high) then
      multiplier = exp(light_bias_exponent * log_lue)
      return
    end if

    ! Where light interception is low, favor the stronger leaf-directed signal.
    ! Blend in log-ratio space so the response stays continuous at R=1 and both anchors.
    weight = max(0.0_rk8, (canopy_ratio - fpar_ratio_low) / (fpar_ratio_high - fpar_ratio_low))
    log_canopy = log(max(light_bias_min, canopy_ratio))
    multiplier = exp(light_bias_exponent * (weight * log_lue + (1.0_rk8 - weight) * min(log_lue, log_canopy)))
  end function light_allocation_multiplier

end module mod_clm_cnallocation
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
