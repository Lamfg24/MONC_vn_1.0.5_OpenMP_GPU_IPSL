










module casim_monc_dgs_space

  use generic_diagnostic_variables, only: diaglist
  use state_mod, only :  model_state_type
  use grids_mod, only : Z_INDEX, Y_INDEX, X_INDEX
  use datadefn_mod, only : DEFAULT_PRECISION
  use mphys_switches, only: l_warm 

  implicit none

  ! Method:
  ! Allocates and de-allocates the diagnostics space for
  ! casim monc diags. This is different to the allocation in
  ! in casdiags struct (generic_diagnostics) since the
  ! this declares the size of the local decomposition
  ! which needs to be populated for the IO server

  TYPE casim_monc_dglist

     !--------------------------------
     ! 2D variable arrays
     !--------------------------------
     ! Surface Precipitation rates
     REAL, ALLOCATABLE :: precip(:,:)
     REAL, ALLOCATABLE :: SurfaceCloudR(:,:)
     REAL, ALLOCATABLE :: SurfaceRainR(:,:)
     REAL, ALLOCATABLE :: SurfaceSnowR(:,:)
     REAL, ALLOCATABLE :: SurfaceGraupR(:,:)

     ! Process rate diagnostics
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: phomc(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pinuc(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pidep(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psdep(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: piacw(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psacw(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psacr(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pisub(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pssub(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pimlt(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psmlt(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psaut(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psaci(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: praut(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pracw(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: prevp(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pgacw(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pgacs(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pgmlt(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pgsub(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psedi(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pseds(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psedr(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psedg(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: psedl(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: pcond(:,:,:)

     !---------------------------------
     ! 3D variables logical for
     ! theta tendencies (based on LEM and
     ! MONC, should work with UM)
     !--------------------------------
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: dth_total(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: dth_cond_evap(:,:,:)
     
     !---------------------------------
     ! 3D variables for
     ! mass tendencies (based on LEM and
     ! MONC, should work with UM)
     !--------------------------------
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: dqv_total(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: dqv_cond_evap(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: dqc(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: dqr(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: dqi(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: dqs(:,:,:)
     REAL(kind=DEFAULT_PRECISION), ALLOCATABLE :: dqg(:,:,:)
     
  end type casim_monc_dglist

  type (casim_monc_dglist) :: casim_monc_dgs

contains

  subroutine allocate_casim_monc_dgs_space(current_state, casdiags)
    
    type(model_state_type), target, intent(inout) :: current_state
    type(diaglist), target, intent(in) :: casdiags
    
    integer :: z_size, y_size_local, x_size_local
    integer :: alloc_z, alloc_y, alloc_x

    z_size = current_state%local_grid%size(Z_INDEX)
    y_size_local = current_state%local_grid%size(Y_INDEX)
    x_size_local = current_state%local_grid%size(X_INDEX)

    alloc_z=current_state%local_grid%size(Z_INDEX) + current_state%local_grid%halo_size(Z_INDEX) * 2
    alloc_y=current_state%local_grid%size(Y_INDEX) + current_state%local_grid%halo_size(Y_INDEX) * 2
    alloc_x=current_state%local_grid%size(X_INDEX) + current_state%local_grid%halo_size(X_INDEX) * 2

    ! precipitation arrays
    !if ( casdiags % l_precip ) then
       allocate ( casim_monc_dgs % precip(y_size_local, x_size_local) )
       casim_monc_dgs % precip(:,:) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_surface_cloud ) then
       allocate ( casim_monc_dgs % SurfaceCloudR(y_size_local, x_size_local) )
       casim_monc_dgs % SurfaceCloudR(:, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_surface_rain ) then
       allocate ( casim_monc_dgs % SurfaceRainR(y_size_local, x_size_local) )
       casim_monc_dgs % SurfaceRainR(:, :) = 0.0_DEFAULT_PRECISION
    !endif
    
    ! Process rate diagnostics
    !if ( casdiags % l_psedl ) then
       allocate ( casim_monc_dgs % psedl(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % psedl(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_pcond ) then
       allocate ( casim_monc_dgs % pcond(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % pcond(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_praut ) then
       allocate ( casim_monc_dgs % praut(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % praut(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_pracw ) then
       allocate ( casim_monc_dgs % pracw(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % pracw(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_prevp ) then
       allocate ( casim_monc_dgs % prevp(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % prevp(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_psedr ) then
       allocate ( casim_monc_dgs % psedr(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % psedr(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_dth ) then
       ! potential temperature and mass tendencies
       allocate ( casim_monc_dgs % dth_total(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % dth_total(:, :, :) = 0.0_DEFAULT_PRECISION

       allocate ( casim_monc_dgs % dth_cond_evap(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % dth_cond_evap(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_dqv ) then
       allocate ( casim_monc_dgs % dqv_total(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % dqv_total(:, :, :) = 0.0_DEFAULT_PRECISION

       allocate ( casim_monc_dgs % dqv_cond_evap(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % dqv_cond_evap(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_dqc ) then
       allocate ( casim_monc_dgs % dqc(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % dqc(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif

    !if ( casdiags % l_dqr ) then
       allocate ( casim_monc_dgs % dqr(alloc_z, alloc_y, alloc_x) )
       casim_monc_dgs % dqr(:, :, :) = 0.0_DEFAULT_PRECISION
    !endif
    
    if (.not. l_warm) then

       ! ice/cold process rates
       !if ( casdiags % l_surface_snow ) then
          allocate ( casim_monc_dgs % SurfaceSnowR(y_size_local, x_size_local) )
          casim_monc_dgs % SurfaceSnowR(:,:) =  0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_surface_graup ) then
          allocate ( casim_monc_dgs % SurfaceGraupR(y_size_local, x_size_local) )
          casim_monc_dgs % SurfaceGraupR(:,:) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_phomc ) then
          allocate ( casim_monc_dgs % phomc(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % phomc(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pinuc ) then
          allocate ( casim_monc_dgs % pinuc(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pinuc(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pidep ) then
          allocate ( casim_monc_dgs % pidep(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pidep(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_piacw ) then
          allocate ( casim_monc_dgs % piacw(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % piacw(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pisub ) then
          allocate ( casim_monc_dgs % pisub(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pisub(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pimlt ) then
          allocate ( casim_monc_dgs % pimlt(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pimlt(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_psedi ) then
          allocate ( casim_monc_dgs % psedi(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % psedi(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_psdep ) then
          allocate ( casim_monc_dgs % psdep(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % psdep(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_psacw ) then
          allocate ( casim_monc_dgs % psacw(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % psacw(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_psacr ) then
          allocate ( casim_monc_dgs % psacr(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % psacr(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pssub ) then
          allocate ( casim_monc_dgs % pssub(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pssub(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_psmlt ) then
          allocate ( casim_monc_dgs % psmlt(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % psmlt(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_psaut ) then
          allocate ( casim_monc_dgs % psaut(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % psaut(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_psaci ) then
          allocate ( casim_monc_dgs % psaci(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % psaci(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pgacw ) then
          allocate ( casim_monc_dgs % pgacw(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pgacw(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pgacs ) then
          allocate ( casim_monc_dgs % pgacs(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pgacs(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pgmlt ) then
          allocate ( casim_monc_dgs % pgmlt(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pgmlt(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pgsub ) then
          allocate ( casim_monc_dgs % pgsub(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pgsub(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_pseds ) then
          allocate ( casim_monc_dgs % pseds(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % pseds(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_psedg ) then
          allocate ( casim_monc_dgs % psedg(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % psedg(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif
          
       ! ice, snow, graupel tendencies
       !if ( casdiags % l_dqi ) then
          allocate ( casim_monc_dgs % dqi(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % dqi(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_dqs ) then
          allocate ( casim_monc_dgs % dqs(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % dqs(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif

       !if ( casdiags % l_dqg ) then
          allocate ( casim_monc_dgs % dqg(alloc_z, alloc_y, alloc_x) )
          casim_monc_dgs % dqg(:, :, :) = 0.0_DEFAULT_PRECISION
       !endif
       
    endif
    
  end subroutine allocate_casim_monc_dgs_space

  subroutine populate_casim_monc_dg(current_state, casdiags )
    
    type(model_state_type), target, intent(in) :: current_state
    type(diaglist), target, intent(in) :: casdiags

    INTEGER :: icol, jcol, target_x_index, target_y_index, k

    icol=current_state%column_local_x
    jcol=current_state%column_local_y
    target_y_index=jcol-current_state%local_grid%halo_size(Y_INDEX)
    target_x_index=icol-current_state%local_grid%halo_size(X_INDEX)

    if ( casdiags % l_surface_rain .and. casdiags % l_precip) & 
         casim_monc_dgs % precip(target_y_index,target_x_index) = &
         casdiags % SurfaceRainR(1,1)

    if ( casdiags % l_surface_rain ) & 
         casim_monc_dgs % SurfaceRainR(target_y_index,target_x_index) = &
         casdiags % SurfaceRainR(1,1)

    if ( casdiags % l_surface_cloud ) & 
         casim_monc_dgs % SurfaceCloudR(target_y_index,target_x_index) = &
         casdiags % SurfaceCloudR(1,1)

    if ( casdiags % l_pcond ) & 
         casim_monc_dgs % pcond(:,jcol,icol) = &
         casdiags % pcond(1,1,:)
    if ( casdiags % l_psedl ) & 
         casim_monc_dgs % psedl(:,jcol,icol) = &
         casdiags % psedl(1,1,:)
    if ( casdiags % l_praut ) & 
         casim_monc_dgs % praut(:,jcol,icol) = &
         casdiags % praut(1,1,:)
    if ( casdiags % l_pracw ) & 
         casim_monc_dgs % pracw(:,jcol,icol) = &
         casdiags % pracw(1,1,:)
    if ( casdiags % l_prevp ) & 
         casim_monc_dgs % prevp(:,jcol,icol) = &
         casdiags % prevp(1,1,:)
    if ( casdiags % l_psedr ) & 
         casim_monc_dgs % psedr(:,jcol,icol) = &
         casdiags % psedr(1,1,:)

    ! potential temperature and mass tendencies
    if ( casdiags % l_dth ) then
       casim_monc_dgs % dth_total(:,jcol,icol) = &
            casdiags % dth_total(1,1,:)
       casim_monc_dgs % dth_cond_evap(:,jcol,icol) = &
            casdiags % dth_cond_evap(1,1,:)
    endif
    if ( casdiags % l_dqv ) then 
       casim_monc_dgs % dqv_total(:,jcol,icol) = &
            casdiags % dqv_total(1,1,:)
       casim_monc_dgs % dqv_cond_evap(:,jcol,icol) = &
            casdiags % dqv_cond_evap(1,1,:)
    endif
    if ( casdiags % l_dqc ) & 
         casim_monc_dgs % dqc(:,jcol,icol) = &
         casdiags % dqc(1,1,:)
    if ( casdiags % l_dqr ) &
         casim_monc_dgs % dqr(:,jcol,icol) = &
         casdiags % dqr(1,1,:)
    
    if (.not. l_warm) then
       if ( casdiags % l_precip .and. casdiags % l_surface_snow ) & 
         casim_monc_dgs % precip(target_y_index,target_x_index) = &
            casdiags % SurfaceRainR(1,1) + casdiags % SurfaceSnowR(1,1)
      if ( casdiags % l_precip .and. .not. casdiags % l_surface_snow ) & 
         casim_monc_dgs % precip(target_y_index,target_x_index) = &
            casdiags % SurfaceRainR(1,1)
       if ( casdiags % l_surface_snow ) & 
            casim_monc_dgs % SurfaceSnowR(target_y_index,target_x_index) = &
            casdiags % SurfaceSnowR(1,1)
       if ( casdiags % l_surface_graup ) & 
            casim_monc_dgs % SurfaceGraupR(target_y_index,target_x_index) = &
            casdiags % SurfaceGraupR(1,1)
       if ( casdiags % l_phomc ) & 
            casim_monc_dgs % phomc(:,jcol,icol) = &
            casdiags % phomc(1,1,:)
       if ( casdiags % l_pinuc ) & 
            casim_monc_dgs % pinuc(:,jcol,icol) = &
            casdiags % pinuc(1,1,:)
       if ( casdiags % l_pidep ) & 
            casim_monc_dgs % pidep(:,jcol,icol) = &
            casdiags % pidep(1,1,:)
       if ( casdiags % l_piacw ) & 
            casim_monc_dgs % piacw(:,jcol,icol) = &
            casdiags % piacw(1,1,:)
       if ( casdiags % l_pisub ) & 
            casim_monc_dgs % pisub(:,jcol,icol) = &
            casdiags % pisub(1,1,:)
       if ( casdiags % l_pimlt ) & 
            casim_monc_dgs % pimlt(:,jcol,icol) = &
            casdiags % pimlt(1,1,:)
       if ( casdiags % l_psedi ) & 
            casim_monc_dgs % psedi(:,jcol,icol) = &
            casdiags % psedi(1,1,:)
       if ( casdiags % l_psmlt ) & 
            casim_monc_dgs % psmlt(:,jcol,icol) = &
            casdiags % psmlt(1,1,:)
       if ( casdiags % l_psaut ) & 
            casim_monc_dgs % psaut(:,jcol,icol) = &
            casdiags % psaut(1,1,:)
       if ( casdiags % l_psaci ) & 
            casim_monc_dgs % psaci(:,jcol,icol) = &
            casdiags % psaci(1,1,:)
       if ( casdiags % l_psacw ) & 
            casim_monc_dgs % psacw(:,jcol,icol) = &
            casdiags % psacw(1,1,:)
       if ( casdiags % l_psacr ) & 
            casim_monc_dgs % psacr(:,jcol,icol) = &
            casdiags % psacr(1,1,:)
       if ( casdiags % l_pssub ) & 
            casim_monc_dgs % pssub(:,jcol,icol) = &
            casdiags % pssub(1,1,:)
       if ( casdiags % l_psdep ) & 
            casim_monc_dgs % psdep(:,jcol,icol) = &
            casdiags % psdep(1,1,:)
       if ( casdiags % l_pseds ) & 
            casim_monc_dgs % pseds(:,jcol,icol) = &
            casdiags % pseds(1,1,:)
       if ( casdiags % l_pgacw ) & 
            casim_monc_dgs % pgacw(:,jcol,icol) = &
            casdiags % pgacw(1,1,:)
       if ( casdiags % l_pgacs ) & 
            casim_monc_dgs % pgacs(:,jcol,icol) = &
            casdiags % pgacs(1,1,:)
       if ( casdiags % l_pgmlt ) & 
            casim_monc_dgs % pgmlt(:,jcol,icol) = &
            casdiags % pgmlt(1,1,:)
       if ( casdiags % l_pgsub ) & 
            casim_monc_dgs % pgsub(:,jcol,icol) = &
            casdiags % pgsub(1,1,:)
       if ( casdiags % l_psedg ) & 
            casim_monc_dgs % psedg(:,jcol,icol) = &
            casdiags % psedg(1,1,:)
       if ( casdiags % l_dqi ) & 
            casim_monc_dgs % dqi(:,jcol,icol) = &
            casdiags % dqi(1,1,:)
       if (  casdiags % l_dqs ) & 
            casim_monc_dgs % dqs(:,jcol,icol) = &
            casdiags % dqs(1,1,:)
       if ( casdiags % l_dqg ) & 
            casim_monc_dgs % dqg(:,jcol,icol) = &
            casdiags % dqg(1,1,:)
       
    endif
    
  end subroutine populate_casim_monc_dg
  
end module casim_monc_dgs_space

