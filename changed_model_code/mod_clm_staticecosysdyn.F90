module mod_clm_staticecosysdyn

  ! Static Ecosystem dynamics: phenology, vegetation.
  ! This is for the CLM Satelitte Phenology model (CLMSP). Allow some
  ! subroutines to be used by the CLM Carbon Nitrogen model (CLMCN)
  ! so that DryDeposition code can get estimates of LAI differences
  ! between months.

  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use mod_realkinds
  use mod_intkinds
  use mod_mpmessage
  use mod_stdio
  use mod_date
  use mod_dynparam
  use mod_mppparam
  use mod_runparams
  use mod_mpmessage
  use mod_clm_nchelper
  use mod_clm_decomp , only : get_proc_bounds , gcomm_gridcell
  use mod_clm_type
  use mod_clm_pftvarcon , only : noveg , nc3crop , nbrdlf_dcd_brl_shrub
  use mod_clm_varctl , only : fsurdat , flight_stress , nextdate
  use mod_clm_varpar , only : numpft
  use mod_clm_domain , only : ldomain

  implicit none

  private

  save

#if (!defined CN) && (!defined CNDV)
  ! CLMSP Ecosystem dynamics: phenology, vegetation
  public :: EcosystemDyn
#endif
  ! Dynamically allocate memory
  public :: EcosystemDynini
  ! interpolate monthly vegetation data
  public :: interpMonthlyVeg
  ! Read in annual vegetation (needed for Dry-deposition)
  public :: readAnnualVegetation
  ! Update light stress data for CN mode
  public :: updateLightStressData
  ! Get PAR bin index for given PAR value
  public :: get_par_bin_index
  public :: valid_light_stress, interpolate_light_stress

  ! read monthly vegetation data for two months
  private :: readMonthlyVegetation
  ! read only light stress data for two months
  private :: readMonthlyLightStress

  ! public variables for light stress
  public :: mlight_stress2t_all_bins, timwt, getLightStressForBin

  integer(ik4) :: InterpMonths1 = -9999 ! saved month index
  integer(ik4) :: InterpMonths1_LS = -9999 ! saved month index for light stress
  integer(ik4) :: cached_bin_idx = -1 ! cached PAR bin index to avoid unnecessary file reads
  real(rk8) , dimension(2) :: timwt  ! time weights for month 1 and month 2
  ! Five supported PAR bins from 60 through less than 160 W/m^2.
  integer(ik4), parameter :: n_par_bins = 5
  real(rk8), parameter, dimension(n_par_bins+1) :: par_bin_edges = &
    (/60.0_rk8, 80.0_rk8, 100.0_rk8, 120.0_rk8, 140.0_rk8, 160.0_rk8/)
  ! Valid PAR range for light stress data
  real(rk8), parameter :: par_min = 60.0_rk8  ! Minimum valid PAR (W/m^2)
  real(rk8), parameter :: par_max = 160.0_rk8  ! Maximum valid PAR (W/m^2)
  ! lai for interpolation (2 months)
  real(rk8) , allocatable , dimension(:,:) :: mlai2t
  ! sai for interpolation (2 months)
  real(rk8) , allocatable , dimension(:,:) :: msai2t
  ! top vegetation height for interpolation (2 months)
  real(rk8) , allocatable , dimension(:,:) :: mhvt2t
  ! bottom vegetation height for interpolation(2 months)
  real(rk8) , allocatable , dimension(:,:) :: mhvb2t
  ! light stress for interpolation (2 months) - now stores all bins
  ! Dimension: (pft_index, bin_index, month_index)
  ! bin_index: 1 to n_apar_bins (6 bins)
  ! month_index: 1 to 2 (two months for interpolation)
  real(rk8) , allocatable , dimension(:,:,:) :: mlight_stress2t_all_bins

  real(rk8), allocatable :: mfp_ratio(:,:,:)  ! PFT, PAR bin, adjacent month

  contains
  !
  ! Dynamically allocate memory and set to signaling NaN.
  !
  subroutine EcosystemDynIni()
    implicit none
    integer(ik4) :: ier          ! error code
    integer(ik4) :: begp , endp  ! local beg and end p index

    call get_proc_bounds(begp=begp,endp=endp)
    ier = 0
    if(.not.allocated(mlai2t))allocate (mlai2t(begp:endp,2), &
              msai2t(begp:endp,2), &
              mhvt2t(begp:endp,2), &
              mhvb2t(begp:endp,2), &
              mlight_stress2t_all_bins(begp:endp, n_par_bins, 2), &
              mfp_ratio(begp:endp, n_par_bins, 2), stat=ier)
    if (ier /= 0) then
       write(stderr,*) 'EcosystemDynini allocation error'
       call fatal(__FILE__,__LINE__,'clm now stopping')
    end if
    mlai2t(:,:) = nan
    msai2t(:,:) = nan
    mhvt2t(:,:) = nan
    mhvb2t(:,:) = nan
    mlight_stress2t_all_bins(:,:,:) = 0.0_rk8  ! Default: no adjustment
    mfp_ratio = 0.0_rk8
  end subroutine EcosystemDynini

#if (!defined CN) && (!defined CNDV)
  !
  ! Ecosystem dynamics: phenology, vegetation
  ! Calculates leaf areas (tlai, elai),  stem areas (tsai, esai) and
  ! height (htop).
  !
  subroutine EcosystemDyn(lbp, ubp, num_nolakep, filter_nolakep, doalb)
    implicit none
    ! pft bounds
    integer(ik4) , intent(in) :: lbp , ubp
    ! number of column non-lake points in pft filter
    integer(ik4) , intent(in) :: num_nolakep
    ! pft filter for non-lake points
    integer(ik4) , intent(in) , dimension(ubp-lbp+1) :: filter_nolakep
    ! true = surface albedo calculation time step
    logical , intent(in) :: doalb
    ! fraction of ground covered by snow (0 to 1)
    real(rk8) , pointer , dimension(:) :: frac_sno
    ! column index associated with each pft
    integer(ik4) , pointer , dimension(:) :: pcolumn
    ! snow height (m)
    real(rk8) , pointer , dimension(:) :: snow_depth
    ! pft vegetation type
    integer(ik4) , pointer , dimension(:) :: ivt
    ! one-sided leaf area index, no burying by snow
    real(rk8) , pointer , dimension(:) :: tlai
    ! one-sided stem area index, no burying by snow
    real(rk8) , pointer , dimension(:) :: tsai
    ! canopy top (m)
    real(rk8) , pointer , dimension(:) :: htop
    ! canopy bottom (m)
    real(rk8) , pointer , dimension(:) :: hbot
    ! one-sided leaf area index with burying by snow
    real(rk8) , pointer , dimension(:) :: elai
    ! one-sided stem area index with burying by snow
    real(rk8) , pointer , dimension(:) :: esai
    ! frac of vegetation not covered by snow [-]
    integer(ik4) , pointer , dimension(:) :: frac_veg_nosno_alb
    integer(ik4) :: fp , p , c   ! indices
    real(rk8) :: ol   ! thickness of canopy layer covered by snow (m)
    real(rk8) :: fb   ! fraction of canopy layer covered by snow

    if ( doalb ) then

      ! Assign local pointers to derived type scalar members (column-level)

      frac_sno => clm3%g%l%c%cps%frac_sno
      snow_depth  => clm3%g%l%c%cps%snow_depth

      ! Assign local pointers to derived type scalar members (pftlevel)

      pcolumn => clm3%g%l%c%p%column
      tlai    => clm3%g%l%c%p%pps%tlai
      tsai    => clm3%g%l%c%p%pps%tsai
      elai    => clm3%g%l%c%p%pps%elai
      esai    => clm3%g%l%c%p%pps%esai
      htop    => clm3%g%l%c%p%pps%htop
      hbot    => clm3%g%l%c%p%pps%hbot
      frac_veg_nosno_alb => clm3%g%l%c%p%pps%frac_veg_nosno_alb
      ivt     => clm3%g%l%c%p%itype

      do fp = 1 , num_nolakep
        p = filter_nolakep(fp)
        c = pcolumn(p)

        ! need to update elai and esai only every albedo time step so do not
        ! have any inconsistency in lai and sai between SurfaceAlbedo calls
        ! (i.e., if albedos are not done every time step).
        ! leaf phenology
        ! Set leaf and stem areas based on day of year
        ! Interpolate leaf area index, stem area index, and vegetation heights
        ! between two monthly
        ! The weights below (timwt(1) and timwt(2)) were obtained by a call to
        ! routine InterpMonthlyVeg in subroutine NCARlsm.
        !                 Field   Monthly Values
        !                -------------------------
        ! leaf area index LAI  <- mlai1 and mlai2
        ! leaf area index SAI  <- msai1 and msai2
        ! top height      HTOP <- mhvt1 and mhvt2
        ! bottom height   HBOT <- mhvb1 and mhvb2

        tlai(p) = timwt(1)*mlai2t(p,1) + timwt(2)*mlai2t(p,2)
        tsai(p) = timwt(1)*msai2t(p,1) + timwt(2)*msai2t(p,2)
        htop(p) = timwt(1)*mhvt2t(p,1) + timwt(2)*mhvt2t(p,2)
        hbot(p) = timwt(1)*mhvb2t(p,1) + timwt(2)*mhvb2t(p,2)

        ! adjust lai and sai for burying by snow. if exposed lai and sai
        ! are less than 0.05, set equal to zero to prevent numerical
        ! problems associated with very small lai and sai.

        ! snow burial fraction for short vegetation (e.g. grasses) as in
        ! Wang and Zeng, 2007.

        if ( ivt(p) > noveg .and. ivt(p) <= nbrdlf_dcd_brl_shrub ) then
          ol = min( max(snow_depth(c)-hbot(p), 0._rk8), htop(p)-hbot(p))
          fb = 1._rk8 - ol / max(1.e-6_rk8, htop(p)-hbot(p))
        else
          !depth of snow required for complete burial of grasses
          fb = 1._rk8 - max(min(snow_depth(c),0.2_rk8),0._rk8)/0.2_rk8 ! 0.2m is assumed
        end if

        fb = min(max(fb,0.0_rk8),1.0_rk8)

        ! area weight by snow covered fraction
        elai(p) = max(tlai(p)*(1.0_rk8 - frac_sno(c)) &
               +tlai(p)*fb*frac_sno(c), 0.0_rk8)
        esai(p) = max(tsai(p)*(1.0_rk8 - frac_sno(c)) &
               +tsai(p)*fb*frac_sno(c), 0.0_rk8)
        if ( elai(p) < 0.05_rk8 ) elai(p) = 0.0_rk8
        if ( esai(p) < 0.05_rk8 ) esai(p) = 0.0_rk8
        if ( elai(p) > 10.0_rk8 ) elai(p) = 10._rk8
        if ( esai(p) > 10.0_rk8 ) esai(p) = 10._rk8

        ! Fraction of vegetation free of snow

        if ( (elai(p) + esai(p)) >= 0.05_rk8 ) then
          frac_veg_nosno_alb(p) = 1
        else
          frac_veg_nosno_alb(p) = 0
        end if
      end do ! end of pft loop
    end if  !end of if-doalb block
  end subroutine EcosystemDyn

#endif
  !
  ! Determine if 2 new months of data are to be read.
  !
  subroutine interpMonthlyVeg()
    implicit none
    integer(ik4) :: kyr   ! year (0, ...) for nstep+1
    integer(ik4) :: kmo   ! month (1, ..., 12)
    integer(ik4) :: kda   ! day of month (1, ..., 31)
    integer(ik4) :: ksec  ! seconds into current date for nstep+1
    integer(ik4) :: yr1 , yr2
    real(rk8) :: t , rs , f1 , f2
    integer(ik4) , dimension(2) :: months ! months to be interpolated (1 to 12)

    call curr_date(nextdate,kyr,kmo,kda,ksec)
    t = real((kda-1)*86400+ksec,rk8) / &
                real(86400*ndaypm(kyr,kmo,nextdate%calendar),rk8)
    if ( t > 0.5_rk8 ) then
      months(1) = kmo
      months(2) = kmo + 1
    else
      months(1) = kmo - 1
      months(2) = kmo
    end if
    yr1 = kyr
    yr2 = kyr
    if ( months(1) < 1 ) then
      months(1) = 12
      yr1 = yr1 - 1
    end if
    if ( months(2) > 12 ) then
      months(2) = 1
      yr2 = yr2 + 1
    end if
    if ( InterpMonths1 /= months(1) ) then
      if (myid == italk) then
        write(stdout,*) 'Attempting to read monthly vegetation data .....'
        write(stdout,*) 'At ',trim(tochar(nextdate))
        write(stdout,*) 'Month = ',kmo,' Day = ',kda
        write(stdout,*) 'Reading months : ',months(1),months(2)
      end if
      call readMonthlyVegetation (fsurdat, months)
      InterpMonths1 = months(1)
    end if
    f1 = (ndaypm(yr1,months(1),nextdate%calendar)*0.5_rk8)*86400.0_rk8
    f2 = (ndaypm(yr2,months(2),nextdate%calendar)*0.5_rk8)*86400.0_rk8
    rs = (f1+f2)
    if ( t > 0.5_rk8 ) then
      timwt(2) = (real((kda-1)*86400+ksec,rk8) - f1)/rs
    else
      timwt(2) = (real((kda-1)*86400+ksec,rk8) + f1)/rs
    end if
    timwt(1) = 1.0_rk8-timwt(2)
    if ( any(timwt < 0.0_rk8) .or. any(timwt > 1.0_rk8) ) then
      call fatal(__FILE__,__LINE__, &
        'Incorrect interpolation weights!')
    end if
  end subroutine interpMonthlyVeg
  !
  !-----------------------------------------------------------------------
  ! read 12 months of veg data for dry deposition
  !-----------------------------------------------------------------------
  !
  subroutine readAnnualVegetation ( )
    implicit none
    type(clm_filetype) :: ncid  ! netcdf id
    ! 12 months of monthly lai from input data set
    real(rk8) , pointer , dimension(:,:) :: annlai
    ! lai read from input files
    real(rk8) , pointer , dimension(:,:) :: mlai
    integer(ik4) :: ier ! error code
    integer(ik4) :: g , k , l , p , ivt ! indices
    integer(ik4) :: ni , nj , ns   ! indices
    integer(ik4) :: begp , endp    ! beg and end local p index
    integer(ik4) :: begg , endg    ! beg and end local g index
    character(len=32) :: subname = 'readAnnualVegetation'

    annlai    => clm3%g%l%c%p%pps%annlai

    ! Determine necessary indices

    call get_proc_bounds(begg=begg,endg=endg,begp=begp,endp=endp)

    allocate(mlai(begg:endg,0:numpft), stat=ier)
    if (ier /= 0) then
      write(stderr,*)subname, 'allocation error '
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if

    if (myid == italk) then
      write (stdout,*) 'Attempting to read annual vegetation data .....'
    end if

    call clm_openfile(trim(fsurdat),ncid)
    call clm_check_dims(ncid,ni,nj)
    ns = ni*nj

!FAB obsolete check ??
!    if ( ldomain%ns /= ns .or. ldomain%ni /= ni .or. ldomain%nj /= nj ) then
!      write(stderr,*)trim(subname), 'ldomain and input file do not match dims '
!      write(stderr,*)trim(subname), 'ldomain%ni,ni,= ',ldomain%ni,ni
!      write(stderr,*)trim(subname), 'ldomain%nj,nj,= ',ldomain%nj,nj
!      write(stderr,*)trim(subname), 'ldomain%ns,ns,= ',ldomain%ns,ns
!      call fatal(__FILE__,__LINE__,'clm now stopping')
!    end if
    if ( .not. clm_check_dimlen(ncid,'lsmpft',numpft+1) ) then
      call fatal(__FILE__,__LINE__, &
              trim(subname)//' ERROR: lsmpft not equal to numpft+1')
    end if

    do k = 1 , 12   !! loop over months and read vegetated data
      call clm_readvar(ncid,'MONTHLY_LAI',mlai,gcomm_gridcell,k)
      !! store data directly in clmtype structure
      !! only vegetated pfts have nonzero values
      !! Assign lai/sai/hgtt/hgtb to the top [maxpatch_pft] pfts
      !! as determined in subroutine surfrd
      do p = begp , endp
        g = clm3%g%l%c%p%gridcell(p)
        ivt = clm3%g%l%c%p%itype(p)
        if ( ivt /= noveg ) then     !! vegetated pft
          do l = 0 , numpft
            if ( l == ivt ) then
              annlai(k,p) = mlai(g,l)
            end if
          end do
        else                       !! non-vegetated pft
          annlai(k,p) = 0._rk8
        end if
      end do   ! end of loop over pfts
    end do ! months loop
    call clm_closefile(ncid)
    deallocate(mlai)
  end subroutine readAnnualVegetation
  !
  ! Read monthly vegetation data for two consec. months.
  !
  subroutine readMonthlyVegetation (fveg, months)
    implicit none
    ! file with monthly vegetation data
    character(len=*) , intent(in) :: fveg
    ! months to be interpolated (1 to 12)
    integer(ik4) , dimension(2) , intent(in) :: months
    type(clm_filetype) :: ncid            ! netcdf id
    integer(ik4) :: g , k , l , p , ivt ! indices
    integer(ik4) :: begp , endp    ! beg and end local p index
    integer(ik4) :: begg , endg    ! beg and end local g index
    integer(ik4) :: ier                        ! error code
    ! lai read from input files
    real(rk8) , pointer , dimension(:,:) :: mlai
    ! sai read from input files
    real(rk8) , pointer , dimension(:,:) :: msai
    ! top vegetation height
    real(rk8) , pointer , dimension(:,:) :: mhgtt
    ! bottom vegetation height
    real(rk8) , pointer , dimension(:,:) :: mhgtb
    ! difference between lai month one and month two
    real(rk8) , pointer , dimension(:) :: mlaidiff
    character(len=32) :: subname = 'readMonthlyVegetation'

    ! Determine necessary indices

    call get_proc_bounds(begg=begg,endg=endg,begp=begp,endp=endp)

    allocate(mlai(begg:endg,0:numpft), &
             msai(begg:endg,0:numpft), &
             mhgtt(begg:endg,0:numpft), &
             mhgtb(begg:endg,0:numpft), &
             stat=ier)
    if (ier /= 0) then
      write(stderr,*)subname, 'allocation big error '
      call fatal(__FILE__,__LINE__,'clm now stopping')
    end if

    ! ----------------------------------------------------------------------
    ! Open monthly vegetation file
    ! Read data and convert from gridcell to pft data
    ! ----------------------------------------------------------------------

    call clm_openfile(fveg,ncid)

    do k = 1 , 2   !loop over months and read vegetated data
      call clm_readvar(ncid,'MONTHLY_LAI',mlai,gcomm_gridcell,months(k))
      call clm_readvar(ncid,'MONTHLY_SAI',msai,gcomm_gridcell,months(k))
      call clm_readvar(ncid,'MONTHLY_HEIGHT_TOP',mhgtt,gcomm_gridcell,months(k))
      call clm_readvar(ncid,'MONTHLY_HEIGHT_BOT',mhgtb,gcomm_gridcell,months(k))
      ! Store data directly in clmtype structure
      ! only vegetated pfts have nonzero values
      ! Assign lai/sai/hgtt/hgtb to the top [maxpatch_pft] pfts
      ! as determined in subroutine surfrd
      do p = begp , endp
        g = clm3%g%l%c%p%gridcell(p)
        ivt = clm3%g%l%c%p%itype(p)
        if ( ivt /= noveg ) then     ! vegetated pft
          do l = 0 , numpft
            if ( l == ivt ) then
              mlai2t(p,k) = mlai(g,l)
              msai2t(p,k) = msai(g,l)
              mhvt2t(p,k) = mhgtt(g,l)
              mhvb2t(p,k) = mhgtb(g,l)
            end if
          end do
        else                        ! non-vegetated pft
          mlai2t(p,k) = 0._rk8
          msai2t(p,k) = 0._rk8
          mhvt2t(p,k) = 0._rk8
          mhvb2t(p,k) = 0._rk8
        end if
      end do   ! end of loop over pfts
    end do   ! end of loop over months
    call clm_closefile(ncid)
    if (myid == italk) then
      k = 2
      write(stdout,*) 'Successfully read monthly vegetation data for'
      write(stdout,*) 'month ', months(k)
    end if
    deallocate(mlai, msai, mhgtt, mhgtb)
    mlaidiff => clm3%g%l%c%p%pps%mlaidiff
    do p = begp , endp
      mlaidiff(p) = mlai2t(p,1)-mlai2t(p,2)
    enddo
  end subroutine readMonthlyVegetation

  !-----------------------------------------------------------------------
  ! Update light stress data - to be called from CN mode
  ! This function checks if new months need to be read and updates mlight_stress2t_all_bins
  ! Now pre-reads ALL bins when month changes to avoid I/O bottleneck
  !-----------------------------------------------------------------------
  subroutine updateLightStressData()
    implicit none
    integer(ik4) :: kyr   ! year (0, ...) for nstep+1
    integer(ik4) :: kmo   ! month (1, ..., 12)
    integer(ik4) :: kda   ! day of month (1, ..., 31)
    integer(ik4) :: ksec  ! seconds into current date for nstep+1
    integer(ik4) :: yr1, yr2
    real(rk8) :: t
    integer(ik4), dimension(2) :: months ! months to be interpolated (1 to 12)
    integer(ik4) :: begp, endp, ier
    integer(ik4) :: bin_idx  ! APAR bin index
    character(len=512) :: filename  ! filename with bin index
    logical, save :: first_call = .true.  ! Track first call for debugging

    ! Only proceed if light stress file is configured
    if (flight_stress == ' ') then
      if (first_call) then
        write(stdout,*) 'updateLightStressData: flight_stress is empty, skipping'
        first_call = .false.
      end if
      return
    end if
    
    ! Ensure mlight_stress2t_all_bins is allocated (self-contained for CN mode)
    if (.not. allocated(mlight_stress2t_all_bins)) then
      call get_proc_bounds(begp=begp, endp=endp)
      allocate(mlight_stress2t_all_bins(begp:endp, n_par_bins, 2), &
               mfp_ratio(begp:endp, n_par_bins, 2), stat=ier)
      if (ier /= 0) then
        write(stderr,*) 'updateLightStressData: allocation error for mlight_stress2t_all_bins'
        call fatal(__FILE__,__LINE__,'clm now stopping')
      end if
      mlight_stress2t_all_bins(:,:,:) = 0.0_rk8
      mfp_ratio = 0.0_rk8
      write(stdout,*) 'updateLightStressData: Allocated mlight_stress2t_all_bins for CN mode'
    else if (first_call) then
      ! mlight_stress2t_all_bins was already allocated (probably by EcosystemDynini)
      write(stdout,*) 'updateLightStressData: mlight_stress2t_all_bins already allocated (by EcosystemDynini)'
      first_call = .false.
    end if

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
    
    ! Check if we need to read new data (only when month changes)
    ! Pre-read ALL bins when month changes to avoid I/O bottleneck
    if (InterpMonths1_LS /= months(1)) then
      write(stdout,*) '========================================'
      write(stdout,*) 'updateLightStressData: Month changed!'
      write(stdout,*) '  Previous month: ', InterpMonths1_LS
      write(stdout,*) '  New months: ', months(1), months(2)
      write(stdout,*) '  Pre-reading all ', n_par_bins, ' PAR bins...'
      write(stdout,*) '========================================'
      
      ! Read all bins for the current months
      do bin_idx = 1, n_par_bins
        ! Construct filename with bin index
        write(filename, '(A,A,I0,A)') trim(flight_stress), '_bin', bin_idx, '.nc'
        
        write(stdout,*) '  [', bin_idx, '/', n_par_bins, '] Reading bin ', bin_idx, &
                        ' (PAR range: ', par_bin_edges(bin_idx), '-', par_bin_edges(bin_idx+1), ' W/m^2)'
        write(stdout,*) '      File: ', trim(filename)
        
        ! Read data for this bin and store in the appropriate slice
        call readMonthlyLightStressForBin(filename, months, bin_idx)
      end do
      
      InterpMonths1_LS = months(1)
      write(stdout,*) '========================================'
      write(stdout,*) 'Successfully pre-read all ', n_par_bins, ' PAR bins for months ', months(1), months(2)
      write(stdout,*) '  All data now in memory - no file I/O needed in PFT loop'
      write(stdout,*) '========================================'
    else
      ! Month has not changed - data already in memory
      if (first_call) then
        write(stdout,*) 'updateLightStressData: Month unchanged (', months(1), '), using cached data'
        write(stdout,*) '  All ', n_par_bins, ' bins already loaded in memory'
        first_call = .false.
      end if
    end if
  end subroutine updateLightStressData

  !-----------------------------------------------------------------------
  ! Read only light stress data for two months for a specific bin
  ! Stores data in mlight_stress2t_all_bins(p, bin_idx, month)
  !-----------------------------------------------------------------------
  subroutine readMonthlyLightStressForBin(filename, months, bin_idx)
    implicit none
    character(len=*), intent(in) :: filename
    integer(ik4), dimension(2), intent(in) :: months
    integer(ik4), intent(in) :: bin_idx  ! Bin index (1 to n_par_bins)
    
    type(clm_filetype) :: ncid
    integer(ik4) :: g, l, p, k, ivt, ier
    integer(ik4) :: begg, endg, begp, endp
    real(rk8), pointer, dimension(:,:) :: mlight_stress, canopy_ratio
    logical :: has_fpar_ratio
    character(len=32) :: subname = 'readMonthlyLightStressForBin'
    integer(ik4) :: valid_count(2)  ! Count valid (non-zero) data points
    integer(ik4) :: pft12_count     ! Count PFT=12 points
    real(rk8) :: min_val(2), max_val(2)  ! Min/max values for each month

    ! Determine necessary indices
    call get_proc_bounds(begg=begg, endg=endg, begp=begp, endp=endp)
    
    ! Allocate temporary array
    allocate(mlight_stress(begg:endg, 0:numpft), canopy_ratio(begg:endg, 0:numpft), stat=ier)
    if (ier /= 0) then
      write(stderr,*) subname, 'allocation error'
      call fatal(__FILE__, __LINE__, 'clm now stopping')
    end if
    
    ! Open file
    call clm_openfile(filename, ncid)
    has_fpar_ratio = clm_check_var(ncid, 'FPAR_RATIO')
    mfp_ratio(:,bin_idx,:) = 0.0_rk8
    
    ! Read data for both months
    valid_count(:) = 0
    pft12_count = 0
    min_val(:) = huge(1.0_rk8)
    max_val(:) = -huge(1.0_rk8)
    
    do k = 1, 2
      mlight_stress(:,:) = 0.0_rk8  ! Default value
      call clm_readvar(ncid, 'LIGHT_STRESS', mlight_stress, gcomm_gridcell, months(k))
      canopy_ratio = 0.0_rk8
      if (has_fpar_ratio) then
        call clm_readvar(ncid, 'FPAR_RATIO', canopy_ratio, gcomm_gridcell, months(k))
      end if
      
      ! Copy to pft-level array, storing in the appropriate bin slice
      ! Only store data for PFT=12 (C3 Arctic Grass), others set to 0
      ! Check for valid data (not NaN, not missing)
      do p = begp, endp
        g = clm3%g%l%c%p%gridcell(p)
        ivt = clm3%g%l%c%p%itype(p)
        if (ivt == 12) then  ! Only PFT=12 (C3 Arctic Grass)
          pft12_count = pft12_count + 1
          ! Check if data is valid (not NaN, not zero)
          if (.not. valid_light_stress(mlight_stress(g, 12))) then
            ! Invalid or missing data (NaN or zero): set to 0 (no adjustment)
            mlight_stress2t_all_bins(p, bin_idx, k) = 0.0_rk8
          else
            mlight_stress2t_all_bins(p, bin_idx, k) = mlight_stress(g, 12)
            ! With a valid R and unavailable FPAR, retain the original LUE response.
            mfp_ratio(p, bin_idx, k) = 1.0_rk8
            if (valid_light_stress(canopy_ratio(g,12))) mfp_ratio(p, bin_idx, k) = canopy_ratio(g,12)
            valid_count(k) = valid_count(k) + 1
            min_val(k) = min(min_val(k), mlight_stress(g, 12))
            max_val(k) = max(max_val(k), mlight_stress(g, 12))
          end if
        else  ! Other PFTs: no light stress adjustment
          mlight_stress2t_all_bins(p, bin_idx, k) = 0.0_rk8
        end if
      end do
    end do
    
    ! Close file
    call clm_closefile(ncid)
    
    ! Clean up
    deallocate(mlight_stress, canopy_ratio)
  end subroutine readMonthlyLightStressForBin

  !-----------------------------------------------------------------------
  ! Read only light stress data for two months
  ! Simplified version that only reads LIGHT_STRESS variable
  ! DEPRECATED: Use readMonthlyLightStressForBin instead
  !-----------------------------------------------------------------------
  subroutine readMonthlyLightStress(filename, months)
    implicit none
    character(len=*), intent(in) :: filename
    integer(ik4), dimension(2), intent(in) :: months
    
    type(clm_filetype) :: ncid
    integer(ik4) :: g, l, p, k, ivt, ier
    integer(ik4) :: begg, endg, begp, endp
    real(rk8), pointer, dimension(:,:) :: mlight_stress
    character(len=32) :: subname = 'readMonthlyLightStress'
    integer(ik4) :: valid_count(2)  ! Count valid (non-zero) data points
    integer(ik4) :: pft12_count     ! Count PFT=12 points
    real(rk8) :: min_val(2), max_val(2)  ! Min/max values for each month

    ! Determine necessary indices
    call get_proc_bounds(begg=begg, endg=endg, begp=begp, endp=endp)
    
    ! Allocate temporary array
    allocate(mlight_stress(begg:endg, 0:numpft), stat=ier)
    if (ier /= 0) then
      write(stderr,*) subname, 'allocation error'
      call fatal(__FILE__, __LINE__, 'clm now stopping')
    end if
    
    ! Open file
    write(stdout,*) '  Opening file: ', trim(filename)
    call clm_openfile(filename, ncid)
    write(stdout,*) '  File opened successfully'
    
    ! Read data for both months
    valid_count(:) = 0
    pft12_count = 0
    min_val(:) = huge(1.0_rk8)
    max_val(:) = -huge(1.0_rk8)
    
    do k = 1, 2
      mlight_stress(:,:) = 0.0_rk8  ! Default value
      write(stdout,*) '  Reading month ', months(k), ' from file'
      call clm_readvar(ncid, 'LIGHT_STRESS', mlight_stress, gcomm_gridcell, months(k))
      
      ! Copy to pft-level array (similar to readMonthlyVegetation)
      ! Only store data for PFT=12 (C3 Arctic Grass), others set to 0
      ! Check for valid data (not NaN, not missing)
      valid_count(k) = 0
      pft12_count = 0
      min_val(k) = huge(1.0_rk8)
      max_val(k) = -huge(1.0_rk8)
      
      do p = begp, endp
        g = clm3%g%l%c%p%gridcell(p)
        ivt = clm3%g%l%c%p%itype(p)
        if (ivt == 12) then  ! Only PFT=12 (C3 Arctic Grass)
          pft12_count = pft12_count + 1
          ! Check if data is valid (not NaN, not zero)
          ! In Fortran, NaN check: x /= x returns true if x is NaN
          ! Zero values are considered invalid/missing
          if (.not. valid_light_stress(mlight_stress(g, 12))) then
            ! Invalid or missing data (NaN or zero): set to 0 (no adjustment)
            ! Note: This is deprecated, kept for backward compatibility
            ! Default to bin 1 for non-CN mode
            if (allocated(mlight_stress2t_all_bins)) then
              mlight_stress2t_all_bins(p, 1, k) = 0.0_rk8
            end if
          else
            ! Note: This is deprecated, kept for backward compatibility
            ! Default to bin 1 for non-CN mode
            if (allocated(mlight_stress2t_all_bins)) then
              mlight_stress2t_all_bins(p, 1, k) = mlight_stress(g, 12)
            end if
            valid_count(k) = valid_count(k) + 1
            min_val(k) = min(min_val(k), mlight_stress(g, 12))
            max_val(k) = max(max_val(k), mlight_stress(g, 12))
          end if
        else  ! Other PFTs: no light stress adjustment
          ! Note: This is deprecated, kept for backward compatibility
          if (allocated(mlight_stress2t_all_bins)) then
            mlight_stress2t_all_bins(p, 1, k) = 0.0_rk8
          end if
        end if
      end do
    end do
    
    ! Close file
    call clm_closefile(ncid)
    
    ! Clean up
    deallocate(mlight_stress)
    
    write(stdout,*) 'Successfully read light stress data for months ', months(1), months(2)
    write(stdout,*) '  Total PFT=12 points: ', pft12_count
    write(stdout,*) '  Month ', months(1), ': valid data points = ', valid_count(1), &
                    ', min = ', min_val(1), ', max = ', max_val(1)
    write(stdout,*) '  Month ', months(2), ': valid data points = ', valid_count(2), &
                    ', min = ', min_val(2), ', max = ', max_val(2)
    if (valid_count(1) == 0 .and. valid_count(2) == 0) then
      write(stdout,*) '  WARNING: No valid light stress data found for PFT=12!'
    end if
  end subroutine readMonthlyLightStress

  !-----------------------------------------------------------------------
  ! Get PAR bin index for given PAR value
  ! Returns bin index (1 to n_par_bins) if PAR is in valid range
  ! Returns -1 when PAR is unavailable or outside [60,160).
  !-----------------------------------------------------------------------
  function get_par_bin_index(par_value) result(bin_idx)
    implicit none
    real(rk8), intent(in) :: par_value  ! PAR value (W/m^2)
    integer(ik4) :: bin_idx
    integer(ik4) :: i
    
    bin_idx = -1
    if (.not. ieee_is_finite(par_value)) return
    if (par_value < par_min .or. par_value >= par_max) return
    do i = 1, n_par_bins
      if (par_value >= par_bin_edges(i) .and. par_value < par_bin_edges(i+1)) then
        bin_idx = i
        exit
      end if
    end do
    
    ! Ensure bin_idx is within valid range (should not happen if above logic is correct)
    if (bin_idx < 1 .or. bin_idx > n_par_bins) then
      bin_idx = -1  ! Invalid
    end if
  end function get_par_bin_index

  !-----------------------------------------------------------------------
  ! Get light stress value for a specific PFT and PAR bin
  ! Returns interpolated light stress value from pre-read data
  !-----------------------------------------------------------------------
  ! Zero denotes missing data, never a numerical LUE ratio for interpolation.
  pure logical function valid_light_stress(value)
    real(rk8), intent(in) :: value
    valid_light_stress = .false.
    if (.not. ieee_is_finite(value)) return
    ! Excludes negative/zero sentinels and standard large positive fill values.
    valid_light_stress = value > 1.e-10_rk8 .and. value < 1.e20_rk8
  end function valid_light_stress

  pure function interpolate_light_stress(value1, value2, weights) result(value)
    real(rk8), intent(in) :: value1, value2, weights(2)
    real(rk8) :: value, weight_sum
    logical :: valid1, valid2
    valid1 = valid_light_stress(value1)
    valid2 = valid_light_stress(value2)
    value = 0.0_rk8
    if (valid1 .and. valid2) then
      weight_sum = sum(weights)
      if (weight_sum > 0.0_rk8) value = (weights(1)*value1 + weights(2)*value2) / weight_sum
    else if (valid1) then
      value = value1
    else if (valid2) then
      value = value2
    end if
  end function interpolate_light_stress

  function getLightStressForBin(p, par_value, timwt_local, fpar_ratio) result(light_stress)
    implicit none
    integer(ik4), intent(in) :: p  ! PFT index
    real(rk8), intent(in) :: par_value  ! PAR value for bin selection
    real(rk8), dimension(2), intent(in) :: timwt_local  ! Time interpolation weights
    real(rk8), intent(out), optional :: fpar_ratio
    real(rk8) :: light_stress
    integer(ik4) :: bin_idx
    logical, save :: first_call = .true.  ! Debug output only once
    
    ! Initialize to default (no adjustment)
    light_stress = 0.0_rk8
    if (present(fpar_ratio)) fpar_ratio = 1.0_rk8
    
    ! Check if data is allocated
    if (.not. allocated(mlight_stress2t_all_bins)) then
      if (first_call) then
        write(stdout,*) 'getLightStressForBin: WARNING - mlight_stress2t_all_bins not allocated!'
        first_call = .false.
      end if
      return
    end if
    
    ! Get bin index for this PAR value
    bin_idx = get_par_bin_index(par_value)
    
    ! An out-of-range or invalid PAR value leaves allocation at its base value.
    if (bin_idx < 1) then
      if (first_call) then
        write(stdout,*) 'getLightStressForBin: PAR value ', par_value, &
                        ' outside supported range [60,160) or invalid, returning 0'
        first_call = .false.
      end if
      return
    end if
    
    ! Interpolate between two months using pre-read data for this bin
    ! This reads from memory - no file I/O!
    light_stress = interpolate_light_stress(mlight_stress2t_all_bins(p, bin_idx, 1), &
                   mlight_stress2t_all_bins(p, bin_idx, 2), timwt_local)
    if (present(fpar_ratio) .and. valid_light_stress(light_stress)) then
      fpar_ratio = interpolate_light_stress(mfp_ratio(p, bin_idx, 1), mfp_ratio(p, bin_idx, 2), timwt_local)
    end if
    
    ! Debug output (only once)
    if (first_call) then
      write(stdout,*) '========================================'
      write(stdout,*) 'getLightStressForBin: Successfully retrieved data from memory'
      write(stdout,*) '  ✓ No file I/O - data from pre-read memory!'
      write(stdout,*) '  PFT index: ', p
      write(stdout,*) '  PAR value: ', par_value, ' W/m^2'
      write(stdout,*) '  Selected bin: ', bin_idx, ' (range: ', par_bin_edges(bin_idx), &
                      '-', par_bin_edges(bin_idx+1), ' W/m^2)'
      write(stdout,*) '  Light stress (month 1): ', mlight_stress2t_all_bins(p, bin_idx, 1)
      write(stdout,*) '  Light stress (month 2): ', mlight_stress2t_all_bins(p, bin_idx, 2)
      write(stdout,*) '  Interpolated light stress: ', light_stress
      write(stdout,*) '========================================'
      first_call = .false.
    end if
  end function getLightStressForBin

end module mod_clm_staticecosysdyn
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
