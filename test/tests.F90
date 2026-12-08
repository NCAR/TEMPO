module tests
  !! TEMPO tests
  use module_mp_tempo_cfgs, only : ty_tempo_cfgs
  use module_mp_tempo_driver, only : tempo_init, tempo_run, ty_tempo_driver_diags
  implicit none
  private

  public :: test_tempo_init, test_graupel_sedimentation, test_snow_sedimentation, &
    test_cloud_number_aerosolaware, test_cloud_number_non_aerosolaware, &
    test_cloud_number_ml, test_ml_cloud_effective_radius, test_water_conservation, &
    check_range

  ! PROPOSED TOLERANCES (for review): see run_tempo_tests.F90 and each test below
  real, parameter, public :: cloud_qc_min = 1.e-8 !! qc above which a level counts as cloudy \([kg\; kg^{-1}]\)

  type(ty_tempo_cfgs) :: tempo_cfgs
  contains

  subroutine check_range(test_name, label, value, lower, upper)
    !! stop with an error if value is outside [lower, upper]
    use module_mp_tempo_params, only : wp
    character(len=*), intent(in) :: test_name, label
    real(wp), intent(in) :: value, lower, upper

    if (value >= lower .and. value <= upper) then
      write(*,'(A,A,A,ES12.5,A,ES11.3E3,A,ES11.3E3,A)') trim(test_name)//'() --- ', label, ' = ', value, &
        ' in [', lower, ', ', upper, ']  passed'
    else
      write(*,'(A,A,A,ES12.5,A,ES11.3E3,A,ES11.3E3,A)') trim(test_name)//'() --- *** FAILED *** ', label, &
        ' = ', value, ' outside [', lower, ', ', upper, ']'
      error stop 'test failed'
    endif
  end subroutine check_range

  subroutine test_tempo_init(hailaware_flag)
    !! test tempo initialization procedure
    !! use ml_for_bl_nc_flag = .true. to initialize ml data
    !! which is used for a few tests
    !! test specific flags are then set in each test
    !!
    !! hailaware_flag re-initializes TEMPO (force_init_flag) with hail-aware on or off.
    !! Graupel fall speeds, parameters, and lookup tables depend on it, so tests of the
    !! non-hail-aware configuration call test_tempo_init(hailaware_flag=.false.) first
    !! and test_tempo_init(hailaware_flag=.true.) afterwards
    logical, intent(in), optional :: hailaware_flag

    if (present(hailaware_flag)) then
      call tempo_init(ml_for_bl_nc_flag = .true., hailaware_flag=hailaware_flag, &
        force_init_flag=.true., tempo_cfgs=tempo_cfgs)
    else
      call tempo_init(ml_for_bl_nc_flag = .true., tempo_cfgs=tempo_cfgs)
    endif
  end subroutine test_tempo_init


 subroutine test_graupel_sedimentation(dt, semi_sedi, precip)
    !! test graupel sedimentation
    !! precip returns the graupel precipitation over the run; run_tempo_tests compares
    !! it across time steps and against Eulerian sedimentation
    use module_mp_tempo_params, only : wp, sp, dp

    integer :: itimestep
    real(wp), intent(in) :: dt
    logical, intent(in) :: semi_sedi
    real(wp), intent(out), optional :: precip
    integer, parameter :: nz = 59
    integer, parameter :: ids = 1, ide = 1, ims = 1, ime = 1, its = 1, ite = 1
    integer, parameter :: jds = 1, jde = 1, jms = 1, jme = 1, jts = 1, jte = 1
    integer, parameter :: kds = 1, kde = nz, kms = 1, kme = nz, kts = 1, kte = nz
    real(wp), dimension(its:ite, kts:kte, jts:jte) :: qv, t, th, pii, p, w, dz, &
      qc, qr, qi, qs, qg, ni, nr, ng, qb
    real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, &
      qg_in, ni_in, nr_in, nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, &
      pressure_in, w_in, dz_in
    real(wp) :: precip_sum
    character(len=20) :: dt_string, tt_string
    character(len=20) :: semi_sedi_string
    type(ty_tempo_driver_diags) :: tempo_driver_diags
    type(ty_tempo_cfgs) :: tempo_cfgs
    integer :: io1, io2, io3, io4, k, total_timesteps
    integer, parameter :: integration_time = 1200

    write(dt_string, '(I7)') int(dt)
    
    if (semi_sedi) then
      write(semi_sedi_string, '(A)') '_semi_sedi'
    else
      write(semi_sedi_string, '(A)') ''
    endif

    ! read input file
    io1 = 11
    open (io1, file='../test/data/mpas_59lev_test.txt', status='old')
    read(io1,*) ! header
    do k = 1, nz
      read(io1,*) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), &
          qg_in(k), ni_in(k), nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), &
          theta_in(k), ng_in(k), volg_in(k), pressure_in(k), w_in(k), dz_in(k)
    end do
    close(io1)

    qv(1,:,1) = qv_in
    t(1,:,1) = theta_in * (pressure_in/100000.)**0.286
    p(1,:,1) = pressure_in
    dz(1,:,1) = dz_in
    w = 0._wp
    qc = 0._wp
    qr = 0._wp
    nr = 0._wp
    qi = 0._wp
    qs = 0._wp
    ni = 0._wp
    qg(1,:,1) = qg_in
    ng(1,:,1) = ng_in
    qb(1,:,1) = volg_in * 1000. ! convert meters^3 -> liters

    ! set configs
    tempo_cfgs%turn_off_micro_flag = .true.
    tempo_cfgs%graupel_med_vol_diam_flag = .true.
    tempo_cfgs%semi_sedi_flag = semi_sedi

    total_timesteps = int(integration_time/dt)
    precip_sum = 0._wp
    open(newunit=io2, file="graupel_precip_dt_"//trim(adjustl(dt_string))//""//trim(semi_sedi_string)//".txt", &
      status="new", action="write")

    do itimestep = 1, total_timesteps
      call  tempo_run(tempo_cfgs=tempo_cfgs, itimestep=itimestep, dt=dt, &
                      ids=ids, ide=ide, ims=ims, ime=ime, its=its, ite=ite, &
                      jds=jds, jde=jde, jms=jms, jme=jme, jts=jts, jte=jte, &
                      kds=kds, kde=kde, kms=kms, kme=kme, kts=kts, kte=kte, &
                      t=t, p=p, w=w, dz=dz, qv=qv, th=th, pii=pii, &
                      qc=qc, qr=qr, qi=qi, qs=qs, qg=qg,  ni=ni, nr=nr, ng=ng, qb=qb, &
                      tempo_diags=tempo_driver_diags)
      precip_sum = precip_sum + tempo_driver_diags%graupel_liquid_equiv_precip(1,1)
      write(io2,'(I7, 1E12.4)') int(itimestep*dt), precip_sum

      if (dt == 1. .and. .not. semi_sedi .and. itimestep == 1) then
        open(newunit=io3, file="graupel_sedi_init.txt", status="new", action="write")
        write(io3, '(5A)') 'k ', 'mass ', 'number ', 'density ' , 'mvd'
        do k = 1, nz
          if (qb(1,k,1) > 0._wp) then
            write(io3,'(I5, 4E12.4)') k, qg(1,k,1), ng(1,k,1), 1000.*qg(1,k,1)/qb(1,k,1), tempo_driver_diags%graupel_med_vol_diam(1,k,1)
          else
            write(io3,'(I5, 4E12.4)') k, qg(1,k,1), ng(1,k,1), 0._wp, tempo_driver_diags%graupel_med_vol_diam(1,k,1)
          endif 
        enddo 
      endif 
    enddo

    write(tt_string, '(I7)') integration_time
    open(newunit=io4, file="graupel_sedi_dt_"//trim(adjustl(dt_string))//""//trim(semi_sedi_string)//&
      "_runtime"//trim(adjustl(tt_string))//".txt", status="new", action="write")
      write(io4, '(5A)') 'k ', 'mass ', 'number ', 'density ' , 'mvd'
    do k = 1, nz
      if (qb(1,k,1) > 0._wp) then
        write(io4,'(I5, 4E12.4)') k, qg(1,k,1), ng(1,k,1), 1000.*qg(1,k,1)/qb(1,k,1), &
          tempo_driver_diags%graupel_med_vol_diam(1,k,1)
      else
        write(io4,'(I5, 4E12.4)') k, qg(1,k,1), ng(1,k,1), 0._wp, &
          tempo_driver_diags%graupel_med_vol_diam(1,k,1)
      endif 
    enddo 
    close(io2)
    close(io4)
    if (present(precip)) precip = precip_sum
  end subroutine test_graupel_sedimentation


  subroutine test_snow_sedimentation(dt, precip, snow_fraction)
    !! test snow sedimentation
    !! The input snow starts about 2 km above the ground and would not reach it in
    !! the run, so the profile is moved down snow_level_shift levels
    !! (microphysics is off, so the warmer temperatures do not melt it).
    !! Checks that the column snow lost equals the snow precipitation (with micro off
    !! the density is constant). Returns the precipitation and the fraction of the
    !! column snow that reached the ground for checks across time steps in run_tempo_tests
    !!
    !! The run is 30 minutes rather than 20: Eulerian sedimentation holds each level's
    !! fall speed for the whole step, so at dt = 600 s snow arriving at the nearly empty
    !! lowest levels keeps their slow leading-edge speed and reaches the ground about
    !! one step late (0.02% of the dt = 1 s precipitation after 1200 s, 104% after 1800 s)
    use module_mp_tempo_params, only : wp, sp, dp, roverrv, rdry, min_qv

    integer :: itimestep
    real(wp), intent(in) :: dt
    real(wp), intent(out), optional :: precip, snow_fraction
    integer, parameter :: nz = 59
    integer, parameter :: ids = 1, ide = 1, ims = 1, ime = 1, its = 1, ite = 1
    integer, parameter :: jds = 1, jde = 1, jms = 1, jme = 1, jts = 1, jte = 1
    integer, parameter :: kds = 1, kde = nz, kms = 1, kme = nz, kts = 1, kte = nz
    real(wp), dimension(its:ite, kts:kte, jts:jte) :: qv, t, th, pii, p, w, dz, &
      qc, qr, qi, qs, qg, ni, nr, ng, qb
    real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, &
      qg_in, ni_in, nr_in, nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, &
      pressure_in, w_in, dz_in, layer_mass
    real(wp) :: precip_sum, snow_start, snow_end
    character(len=20) :: dt_string, tt_string
    type(ty_tempo_driver_diags) :: tempo_driver_diags
    type(ty_tempo_cfgs) :: tempo_cfgs
    integer :: io1, io2, io3, io4, k, total_timesteps
    ! 30 minutes so that dt = 600 s also brings the snow to the ground (see below)
    integer, parameter :: integration_time = 1800
    ! PROPOSED (for review): move the snow down 20 levels (lowest snow from ~2.1 km to ~70 m)
    integer, parameter :: snow_level_shift = 20
    ! PROPOSED (for review): |column snow lost - precipitation| / precipitation
    real(wp), parameter :: snow_budget_tolerance = 1.e-5_wp

    write(dt_string, '(I7)') int(dt)

    ! read input file
    io1 = 11
    open (io1, file='../test/data/mpas_59lev_test.txt', status='old')
    read(io1,*) ! header
    do k = 1, nz
      read(io1,*) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), &
          qg_in(k), ni_in(k), nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), &
          theta_in(k), ng_in(k), volg_in(k), pressure_in(k), w_in(k), dz_in(k)
    end do
    close(io1)

    qv(1,:,1) = qv_in
    t(1,:,1) = theta_in * (pressure_in/100000.)**0.286
    p(1,:,1) = pressure_in
    dz(1,:,1) = dz_in
    w = 0._wp
    qc = 0._wp
    qr = 0._wp
    nr = 0._wp
    qi = 0._wp
    qs = 0._wp
    qs(1,1:nz-snow_level_shift,1) = qs_in(1+snow_level_shift:nz)
    ni = 0._wp
    qg = 0._wp
    ng = 0._wp
    qb = 0._wp

    ! layer mass; with microphysics off t, p, and qv do not change
    do k = 1, nz
      layer_mass(k) = roverrv*p(1,k,1) / (rdry*t(1,k,1)*(max(min_qv, qv(1,k,1))+roverrv)) * dz(1,k,1)
    enddo
    snow_start = dot_product(layer_mass, qs(1,:,1))

    ! set configs
    tempo_cfgs%turn_off_micro_flag= .true.

    total_timesteps = int(integration_time/dt)
    precip_sum = 0._wp
    open(newunit=io2, file="snow_precip_dt_"//trim(adjustl(dt_string))//".txt", &
      status="new", action="write")

    do itimestep = 1, total_timesteps
      call  tempo_run(tempo_cfgs=tempo_cfgs, itimestep=itimestep, dt=dt, &
                      ids=ids, ide=ide, ims=ims, ime=ime, its=its, ite=ite, &
                      jds=jds, jde=jde, jms=jms, jme=jme, jts=jts, jte=jte, &
                      kds=kds, kde=kde, kms=kms, kme=kme, kts=kts, kte=kte, &
                      t=t, p=p, w=w, dz=dz, qv=qv, th=th, pii=pii, &
                      qc=qc, qr=qr, qi=qi, qs=qs, qg=qg,  ni=ni, nr=nr, ng=ng, qb=qb, &
                      tempo_diags=tempo_driver_diags)
      precip_sum = precip_sum + tempo_driver_diags%snow_liquid_equiv_precip(1,1)
      write(io2,'(I7, 1E12.4)') int(itimestep*dt), precip_sum

      if (dt == 1. .and. itimestep == 1) then
        open(newunit=io3, file="snow_sedi_init.txt", status="new", action="write")
        do k = 1, nz
          write(io3,'(I5, 4E12.4)') k, qs(1,k,1)
        enddo 
      endif 
    enddo

    write(tt_string, '(I7)') integration_time
    open(newunit=io4, file="snow_sedi_dt_"//trim(adjustl(dt_string))// &
      "_runtime"//trim(adjustl(tt_string))//".txt", status="new", action="write")
    do k = 1, nz
      write(io4,'(I5, 4E12.4)') k, qs(1,k,1)
    enddo 
    close(io2)
    close(io4)

    snow_end = dot_product(layer_mass, qs(1,:,1))
    write(*,'(A,I5,A,ES11.4,A,ES11.4,A,ES11.4,A)') 'test_snow_sedimentation() --- dt = ', int(dt), &
      ' column snow start = ', snow_start, ' end = ', snow_end, ' precipitation = ', precip_sum, ' kg m-2'
    call check_range('test_snow_sedimentation', '(snow lost - precipitation) / precipitation', &
      (snow_start - snow_end - precip_sum)/precip_sum, &
      -max(snow_budget_tolerance, 100._wp*epsilon(1._wp)*snow_start/precip_sum), &
      max(snow_budget_tolerance, 100._wp*epsilon(1._wp)*snow_start/precip_sum))
    if (present(precip)) precip = precip_sum
    if (present(snow_fraction)) snow_fraction = precip_sum/snow_start
  end subroutine test_snow_sedimentation


  subroutine test_cloud_number_aerosolaware(dt)
    !! aerosol-aware cloud number concentration with microphysics on
    !! The column is run twice, with the input water-friendly aerosol and with it
    !! multiplied by nwfa_factor. Checks that
    !!   - the cloud number changes during the run (activation and sinks are active)
    !!   - nc stays between 0 and nt_c_max in every level and is 0 where there is no cloud
    !!   - more aerosol gives more droplets: the mean cloud number in levels that
    !!     are cloudy in both runs increases by at least nc_ratio_min
    use module_mp_tempo_params, only : wp, sp, dp, roverrv, rdry, min_qv, nt_c_max

    real(wp), intent(in) :: dt
    ! PROPOSED (for review)
    real(wp), parameter :: nwfa_factor = 10._wp !! aerosol multiplier for the second run
    real(wp), parameter :: nc_ratio_min = 1.5_wp !! minimum increase in mean cloud number
    real(wp), parameter :: nc_change_min = 0.01_wp !! minimum relative change of the column cloud number
    integer, parameter :: nz = 59
    real(wp), dimension(nz) :: qc_base, nc_base, rho_base, qc_more, nc_more, rho_more
    real(wp) :: nc_sum_base, nc_sum_more, change_base
    integer :: k, nboth

    call run_case(1._wp, .true., qc_base, nc_base, rho_base, change_base)
    call run_case(nwfa_factor, .false., qc_more, nc_more, rho_more)

    nc_sum_base = 0._wp
    nc_sum_more = 0._wp
    nboth = 0
    do k = 1, nz
      if (qc_base(k) > cloud_qc_min .and. qc_more(k) > cloud_qc_min) then
        nboth = nboth + 1
        nc_sum_base = nc_sum_base + nc_base(k)*rho_base(k)
        nc_sum_more = nc_sum_more + nc_more(k)*rho_more(k)
      endif
    enddo
    write(*,'(A,I0,A,ES11.4,A,ES11.4,A)') 'test_cloud_number_aerosolaware() --- ', nboth, &
      ' levels cloudy in both runs, mean nc = ', nc_sum_base/max(nboth,1), ' and ', &
      nc_sum_more/max(nboth,1), ' m-3'

    call check_range('test_cloud_number_aerosolaware', 'relative change in column cloud number', &
      change_base, nc_change_min, huge(1._wp))
    call check_range('test_cloud_number_aerosolaware', 'levels cloudy in both runs', &
      real(nboth, wp), 1._wp, real(nz, wp))
    call check_range('test_cloud_number_aerosolaware', 'mean nc ratio, more aerosol / input aerosol', &
      nc_sum_more/max(nc_sum_base, tiny(1._wp)), nc_ratio_min, huge(1._wp))

    contains

    subroutine run_case(factor, write_files, qc_end, nc_end, rho_end, change)
      real(wp), intent(in) :: factor
      logical, intent(in) :: write_files
      real(wp), dimension(nz), intent(out) :: qc_end, nc_end, rho_end
      real(wp), intent(out), optional :: change

      integer :: itimestep
      integer, parameter :: ids = 1, ide = 1, ims = 1, ime = 1, its = 1, ite = 1
      integer, parameter :: jds = 1, jde = 1, jms = 1, jme = 1, jts = 1, jte = 1
      integer, parameter :: kds = 1, kde = nz, kms = 1, kme = nz, kts = 1, kte = nz
      real(wp), dimension(its:ite, kts:kte, jts:jte) :: qv, t, th, pii, p, w, dz, &
        qc, qr, qi, qs, qg, ni, nr, ng, qb, nc, nwfa, nifa
      real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, &
        qg_in, ni_in, nr_in, nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, &
        pressure_in, w_in, dz_in, layer_mass
      real(wp) :: nc_column_start, nc_lo, nc_hi, nc_clear
      character(len=20) :: dt_string, tt_string
      type(ty_tempo_driver_diags) :: tempo_driver_diags
      type(ty_tempo_cfgs) :: tempo_cfgs
      integer :: io1, io3, io4, k, total_timesteps
      integer, parameter :: integration_time = 1200

      write(dt_string, '(I7)') int(dt)

      ! read input file
      open(newunit=io1, file='../test/data/mpas_59lev_test.txt', status='old')
      read(io1,*) ! header
      do k = 1, nz
        read(io1,*) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), &
            qg_in(k), ni_in(k), nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), &
            theta_in(k), ng_in(k), volg_in(k), pressure_in(k), w_in(k), dz_in(k)
      end do
      close(io1)

      qv(1,:,1) = qv_in
      t(1,:,1) = theta_in * (pressure_in/100000.)**0.286
      p(1,:,1) = pressure_in
      dz(1,:,1) = dz_in
      w(1,:,1) = w_in
      qc(1,:,1) = qc_in
      nc(1,:,1) = nc_in
      qr(1,:,1) = qr_in
      nr(1,:,1) = nr_in
      qi(1,:,1) = qi_in
      qs(1,:,1) = qs_in
      ni(1,:,1) = ni_in
      qg(1,:,1) = qg_in
      ng(1,:,1) = ng_in
      qb(1,:,1) = volg_in * 1000. ! convert meters^3 -> liters
      nwfa(1,:,1) = nwfa_in * factor
      nifa(1,:,1) = nifa_in

      do k = 1, nz
        layer_mass(k) = roverrv*p(1,k,1) / (rdry*t(1,k,1)*(max(min_qv, qv(1,k,1))+roverrv)) * dz(1,k,1)
      enddo
      nc_column_start = dot_product(layer_mass, nc(1,:,1))

      ! microphysics on (default configuration)
      total_timesteps = int(integration_time/dt)

      do itimestep = 1, total_timesteps
        call  tempo_run(tempo_cfgs=tempo_cfgs, itimestep=itimestep, dt=dt, &
                        ids=ids, ide=ide, ims=ims, ime=ime, its=its, ite=ite, &
                        jds=jds, jde=jde, jms=jms, jme=jme, jts=jts, jte=jte, &
                        kds=kds, kde=kde, kms=kms, kme=kme, kts=kts, kte=kte, &
                        t=t, p=p, w=w, dz=dz, qv=qv, th=th, pii=pii, &
                        qc=qc, nc=nc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, &
                        ng=ng, qb=qb, nwfa=nwfa, nifa=nifa, &
                        tempo_diags=tempo_driver_diags)

        if (write_files .and. itimestep == 1) then
          open(newunit=io3, file="cloud_number_init.txt", status="new", action="write")
          do k = 1, nz
            write(io3,'(I5, 4E12.4)') k, qc(1,k,1), nc(1,k,1), nwfa(1,k,1)
          enddo
          close(io3)
        endif
      enddo

      if (write_files) then
        write(tt_string, '(I7)') integration_time
        open(newunit=io4, file="cloud_number_dt_"//trim(adjustl(dt_string))// &
          "_runtime"//trim(adjustl(tt_string))//".txt", status="new", action="write")
        do k = 1, nz
          write(io4,'(I5, 4E12.4)') k, qc(1,k,1), nc(1,k,1), nwfa(1,k,1)
        enddo
        close(io4)
      endif

      ! nc between 0 and nt_c_max, and 0 without cloud water
      nc_lo = huge(1._wp)
      nc_hi = 0._wp
      nc_clear = 0._wp
      do k = 1, nz
        rho_end(k) = roverrv*p(1,k,1) / (rdry*t(1,k,1)*(max(min_qv, qv(1,k,1))+roverrv))
        nc_lo = min(nc_lo, nc(1,k,1)*rho_end(k))
        nc_hi = max(nc_hi, nc(1,k,1)*rho_end(k))
        if (qc(1,k,1) <= 0._wp) nc_clear = max(nc_clear, abs(nc(1,k,1)))
      enddo
      call check_range('test_cloud_number_aerosolaware', 'min nc (m-3)', nc_lo, 0._wp, nt_c_max)
      call check_range('test_cloud_number_aerosolaware', 'max nc (m-3)', nc_hi, 0._wp, &
        nt_c_max*(1._wp + 10._wp*epsilon(1._wp)))
      call check_range('test_cloud_number_aerosolaware', 'max |nc| without cloud water (kg-1)', &
        nc_clear, 0._wp, 0._wp)

      qc_end = qc(1,:,1)
      nc_end = nc(1,:,1)
      if (present(change)) change = abs(dot_product(layer_mass, nc(1,:,1)) - nc_column_start) / nc_column_start
    end subroutine run_case
  end subroutine test_cloud_number_aerosolaware


  subroutine test_cloud_number_non_aerosolaware(dt)
    !! one-moment cloud water with a constant cloud number concentration
    !! checks that the diagnosed cloud number mixing ratio times the density equals
    !! nt_c_l (single_moment_nc_opt = 'land') in every cloudy level
    use module_mp_tempo_params, only : wp, sp, dp, roverrv, rdry, min_qv, nt_c_l

    integer :: itimestep
    real(wp), intent(in) :: dt
    integer, parameter :: nz = 59
    integer, parameter :: ids = 1, ide = 1, ims = 1, ime = 1, its = 1, ite = 1
    integer, parameter :: jds = 1, jde = 1, jms = 1, jme = 1, jts = 1, jte = 1
    integer, parameter :: kds = 1, kde = nz, kms = 1, kme = nz, kts = 1, kte = nz
    real(wp), dimension(its:ite, kts:kte, jts:jte) :: qv, t, th, pii, p, w, dz, &
      qc, qr, qi, qs, qg, ni, nr, ng, qb, nc
    real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, &
      qg_in, ni_in, nr_in, nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, &
      pressure_in, w_in, dz_in
    real(wp) :: precip_sum
    character(len=20) :: dt_string, tt_string
    type(ty_tempo_driver_diags) :: tempo_driver_diags
    type(ty_tempo_cfgs) :: tempo_cfgs
    integer :: io1, io2, io3, io4, k, total_timesteps
    integer, parameter :: integration_time = 1200
    real(wp) :: rho, max_rel
    integer :: ncloudy

    write(dt_string, '(I7)') int(dt)

    ! read input file
    io1 = 11
    open (io1, file='../test/data/mpas_59lev_test.txt', status='old')
    read(io1,*) ! header
    do k = 1, nz
      read(io1,*) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), &
          qg_in(k), ni_in(k), nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), &
          theta_in(k), ng_in(k), volg_in(k), pressure_in(k), w_in(k), dz_in(k)
    end do
    close(io1)

    qv(1,:,1) = qv_in
    t(1,:,1) = theta_in * (pressure_in/100000.)**0.286
    p(1,:,1) = pressure_in
    dz(1,:,1) = dz_in
    w(1,:,1) = w_in
    qc(1,:,1) = qc_in
    nc(1,:,1) = 0._wp
    qr(1,:,1) = qr_in
    nr(1,:,1) = nr_in
    qi(1,:,1) =  qi_in
    qs(1,:,1) = qs_in
    ni(1,:,1) = ni_in
    qg = 0._wp
    ng = 0._wp
    qb = 0._wp

    ! set configs
    tempo_cfgs%turn_off_micro_flag= .true.
    tempo_cfgs%cloud_number_mixing_ratio_flag= .true.
    tempo_cfgs%ml_for_nc_flag = .false.

    total_timesteps = int(integration_time/dt)

    do itimestep = 1, total_timesteps
      call  tempo_run(tempo_cfgs=tempo_cfgs, itimestep=itimestep, dt=dt, &
                      ids=ids, ide=ide, ims=ims, ime=ime, its=its, ite=ite, &
                      jds=jds, jde=jde, jms=jms, jme=jme, jts=jts, jte=jte, &
                      kds=kds, kde=kde, kms=kms, kme=kme, kts=kts, kte=kte, &
                      t=t, p=p, w=w, dz=dz, qv=qv, th=th, pii=pii, &
                      qc=qc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, &
                      tempo_diags=tempo_driver_diags)

      if (itimestep == 1) then
        open(newunit=io3, file="cloud_number_constant_init.txt", status="new", action="write")
        do k = 1, nz
          write(io3,'(I5, 4E12.4)') k, qc(1,k,1), tempo_driver_diags%cloud_number_mixing_ratio(1,k,1)
        enddo 
      endif 
    enddo

    write(tt_string, '(I7)') integration_time
    open(newunit=io4, file="cloud_number_constant_dt_"//trim(adjustl(dt_string))// &
      "_runtime"//trim(adjustl(tt_string))//".txt", status="new", action="write")
    do k = 1, nz
      write(io4,'(I5, 4E12.4)') k, qc(1,k,1), tempo_driver_diags%cloud_number_mixing_ratio(1,k,1)
    enddo 
    close(io4)

    ! PROPOSED (for review): relative tolerance 1e-5 (round-off in rho in single precision)
    max_rel = 0._wp
    ncloudy = 0
    do k = 1, nz
      if (qc(1,k,1) > cloud_qc_min) then
        ncloudy = ncloudy + 1
        rho = roverrv*p(1,k,1) / (rdry*t(1,k,1)*(max(min_qv, qv(1,k,1))+roverrv))
        max_rel = max(max_rel, abs(tempo_driver_diags%cloud_number_mixing_ratio(1,k,1)*rho/nt_c_l - 1._wp))
      endif
    enddo
    call check_range('test_cloud_number_non_aerosolaware', 'number of cloudy levels', &
      real(ncloudy, wp), 1._wp, real(nz, wp))
    call check_range('test_cloud_number_non_aerosolaware', 'max |nc*rho/nt_c_l - 1|', &
      max_rel, 0._wp, 1.e-5_wp)
  end subroutine test_cloud_number_non_aerosolaware


  subroutine test_cloud_number_ml(dt)
    !! one-moment cloud water with the machine-learning cloud number concentration
    !! checks that the predicted number concentration in cloudy levels is in a plausible
    !! range and varies with height (i.e. it is not the constant value)
    use module_mp_tempo_params, only : wp, sp, dp, roverrv, rdry, min_qv, nt_c_max

    integer :: itimestep
    real(wp), intent(in) :: dt
    integer, parameter :: nz = 59
    integer, parameter :: ids = 1, ide = 1, ims = 1, ime = 1, its = 1, ite = 1
    integer, parameter :: jds = 1, jde = 1, jms = 1, jme = 1, jts = 1, jte = 1
    integer, parameter :: kds = 1, kde = nz, kms = 1, kme = nz, kts = 1, kte = nz
    real(wp), dimension(its:ite, kts:kte, jts:jte) :: qv, t, th, pii, p, w, dz, &
      qc, qr, qi, qs, qg, ni, nr, ng, qb, nc
    real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, &
      qg_in, ni_in, nr_in, nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, &
      pressure_in, w_in, dz_in
    real(wp) :: precip_sum
    character(len=20) :: dt_string, tt_string
    type(ty_tempo_driver_diags) :: tempo_driver_diags
    type(ty_tempo_cfgs) :: tempo_cfgs
    integer :: io1, io2, io3, io4, k, total_timesteps
    integer, parameter :: integration_time = 1200
    real(wp) :: rho, nc_min, nc_max

    write(dt_string, '(I7)') int(dt)

    ! read input file
    io1 = 11
    open (io1, file='../test/data/mpas_59lev_test.txt', status='old')
    read(io1,*) ! header
    do k = 1, nz
      read(io1,*) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), &
          qg_in(k), ni_in(k), nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), &
          theta_in(k), ng_in(k), volg_in(k), pressure_in(k), w_in(k), dz_in(k)
    end do
    close(io1)

    qv(1,:,1) = qv_in
    t(1,:,1) = theta_in * (pressure_in/100000.)**0.286
    p(1,:,1) = pressure_in
    dz(1,:,1) = dz_in
    w(1,:,1) = w_in
    qc(1,:,1) = qc_in
    nc(1,:,1) = 0._wp
    qr(1,:,1) = qr_in
    nr(1,:,1) = nr_in
    qi(1,:,1) =  qi_in
    qs(1,:,1) = qs_in
    ni(1,:,1) = ni_in
    qg = 0._wp
    ng = 0._wp
    qb = 0._wp

    ! set configs
    tempo_cfgs%turn_off_micro_flag = .true.
    tempo_cfgs%cloud_number_mixing_ratio_flag = .true.
    tempo_cfgs%ml_for_nc_flag = .true.

    total_timesteps = int(integration_time/dt)

    do itimestep = 1, total_timesteps
      call  tempo_run(tempo_cfgs=tempo_cfgs, itimestep=itimestep, dt=dt, &
                      ids=ids, ide=ide, ims=ims, ime=ime, its=its, ite=ite, &
                      jds=jds, jde=jde, jms=jms, jme=jme, jts=jts, jte=jte, &
                      kds=kds, kde=kde, kms=kms, kme=kme, kts=kts, kte=kte, &
                      t=t, p=p, w=w, dz=dz, qv=qv, th=th, pii=pii, &
                      qc=qc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, &
                      tempo_diags=tempo_driver_diags)

      if (itimestep == 1) then
        open(newunit=io3, file="cloud_number_ml_init.txt", status="new", action="write")
        do k = 1, nz
          write(io3,'(I5, 4E12.4)') k, qc(1,k,1), tempo_driver_diags%cloud_number_mixing_ratio(1,k,1)
        enddo 
      endif 
    enddo

    write(tt_string, '(I7)') integration_time
    open(newunit=io4, file="cloud_number_ml_dt_"//trim(adjustl(dt_string))// &
      "_runtime"//trim(adjustl(tt_string))//".txt", status="new", action="write")
    do k = 1, nz
      write(io4,'(I5, 4E12.4)') k, qc(1,k,1), tempo_driver_diags%cloud_number_mixing_ratio(1,k,1)
    enddo 
    close(io4)

    ! PROPOSED (for review): 10 to nt_c_max (1999) cm-3 in each cloudy level and a
    ! max/min ratio of at least 2 over the cloudy levels
    nc_min = huge(1._wp)
    nc_max = 0._wp
    do k = 1, nz
      if (qc(1,k,1) > cloud_qc_min) then
        rho = roverrv*p(1,k,1) / (rdry*t(1,k,1)*(max(min_qv, qv(1,k,1))+roverrv))
        nc_min = min(nc_min, tempo_driver_diags%cloud_number_mixing_ratio(1,k,1)*rho)
        nc_max = max(nc_max, tempo_driver_diags%cloud_number_mixing_ratio(1,k,1)*rho)
      endif
    enddo
    call check_range('test_cloud_number_ml', 'min nc in cloud (m-3)', nc_min, 10.e6_wp, nt_c_max)
    call check_range('test_cloud_number_ml', 'max nc in cloud (m-3)', nc_max, 10.e6_wp, nt_c_max)
    call check_range('test_cloud_number_ml', 'max/min nc in cloud', nc_max/nc_min, 2._wp, huge(1._wp))
  end subroutine test_cloud_number_ml


  subroutine test_ml_cloud_effective_radius(dt)
    !! cloud effective radius with boundary-layer (subgrid) cloud added through the
    !! machine-learning cloud number
    !! checks that the radius is in a plausible range in resolved cloud and that
    !! levels with only boundary-layer cloud get a radius (the ML path is used)
    use module_mp_tempo_params, only : wp, sp, dp

    integer :: itimestep
    real(wp), intent(in) :: dt
    integer, parameter :: nz = 59
    integer, parameter :: ids = 1, ide = 1, ims = 1, ime = 1, its = 1, ite = 1
    integer, parameter :: jds = 1, jde = 1, jms = 1, jme = 1, jts = 1, jte = 1
    integer, parameter :: kds = 1, kde = nz, kms = 1, kme = nz, kts = 1, kte = nz
    real(wp), dimension(its:ite, kts:kte, jts:jte) :: qv, t, th, pii, p, w, dz, &
      qc, qr, qi, qs, qg, ni, nr, ng, qb, nc, qc_bl, qcfrac_bl
    real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, &
      qg_in, ni_in, nr_in, nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, &
      pressure_in, w_in, dz_in
    real(wp) :: precip_sum
    character(len=20) :: dt_string, tt_string
    type(ty_tempo_driver_diags) :: tempo_driver_diags
    type(ty_tempo_cfgs) :: tempo_cfgs
    integer :: io1, io2, io3, io4, k, total_timesteps
    integer, parameter :: integration_time = 1200
    real(wp) :: re_min, re_max, bl_min, bl_max
    integer :: nbl

    write(dt_string, '(I7)') int(dt)

    ! read input file
    io1 = 11
    open (io1, file='../test/data/mpas_59lev_test.txt', status='old')
    read(io1,*) ! header
    do k = 1, nz
      read(io1,*) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), &
          qg_in(k), ni_in(k), nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), &
          theta_in(k), ng_in(k), volg_in(k), pressure_in(k), w_in(k), dz_in(k)
    end do
    close(io1)

    qv(1,:,1) = qv_in
    t(1,:,1) = theta_in * (pressure_in/100000.)**0.286
    p(1,:,1) = pressure_in
    dz(1,:,1) = dz_in
    w(1,:,1) = w_in
    qc(1,:,1) = qc_in
    nc(1,:,1) = nc_in
    qr(1,:,1) = qr_in
    nr(1,:,1) = nr_in
    qi(1,:,1) =  qi_in
    qs(1,:,1) = qs_in
    ni(1,:,1) = ni_in

    qc_bl(1,:,1) = 0._wp
    qcfrac_bl(1,:,1) = 0._wp
    do k = 1, nz
      if (k < 20) then
        qc_bl(1,k,1) = qc_in(k+15)*0.2_wp
      endif 
      if(qc_bl(1,k,1) > 0._wp) then
        qcfrac_bl(1,k,1) = 0.35_wp
      endif 
    enddo 
    qg = 0._wp
    ng = 0._wp
    qb = 0._wp

    ! set configs
    tempo_cfgs%turn_off_micro_flag = .true.
    tempo_cfgs%ml_for_bl_nc_flag = .true.
    tempo_cfgs%cloud_number_mixing_ratio_flag = .true.

    total_timesteps = int(integration_time/dt)

    do itimestep = 1, total_timesteps
      call  tempo_run(tempo_cfgs=tempo_cfgs, itimestep=itimestep, dt=dt, &
                      ids=ids, ide=ide, ims=ims, ime=ime, its=its, ite=ite, &
                      jds=jds, jde=jde, jms=jms, jme=jme, jts=jts, jte=jte, &
                      kds=kds, kde=kde, kms=kms, kme=kme, kts=kts, kte=kte, &
                      t=t, p=p, w=w, dz=dz, qv=qv, th=th, pii=pii, &
                      qc_bl=qc_bl, qcfrac_bl=qcfrac_bl, &
                      qc=qc, nc=nc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, &
                      tempo_diags=tempo_driver_diags)

      if (itimestep == 1) then
        open(newunit=io3, file="cloud_re_init.txt", status="new", action="write")
        do k = 1, nz
          write(io3,'(I5, 5E12.4)') k, qc(1,k,1), qc_bl(1,k,1), qcfrac_bl(1,k,1), &
            tempo_driver_diags%cloud_number_mixing_ratio(1,k,1), tempo_driver_diags%re_cloud(1,k,1)*1.e6_wp
        enddo 
      endif 
    enddo

    write(tt_string, '(I7)') integration_time
    open(newunit=io4, file="cloud_re_dt_"//trim(adjustl(dt_string))// &
      "_runtime"//trim(adjustl(tt_string))//".txt", status="new", action="write")
    do k = 1, nz
      write(io4,'(I5, 5E12.4)') k, qc(1,k,1), qc_bl(1,k,1), qcfrac_bl(1,k,1), &
        tempo_driver_diags%cloud_number_mixing_ratio(1,k,1), tempo_driver_diags%re_cloud(1,k,1)*1.e6_wp
    enddo 
    close(io4)

    ! PROPOSED (for review): 4 to 20 microns (the scheme clamps to 2.51 to 50 microns)
    re_min = huge(1._wp)
    re_max = 0._wp
    bl_min = huge(1._wp)
    bl_max = 0._wp
    nbl = 0
    do k = 1, nz
      if (qc(1,k,1) > cloud_qc_min) then
        re_min = min(re_min, tempo_driver_diags%re_cloud(1,k,1)*1.e6_wp)
        re_max = max(re_max, tempo_driver_diags%re_cloud(1,k,1)*1.e6_wp)
      elseif (qc_bl(1,k,1) > 1.e-9_wp .and. qcfrac_bl(1,k,1) > 0._wp) then
        nbl = nbl + 1
        bl_min = min(bl_min, tempo_driver_diags%re_cloud(1,k,1)*1.e6_wp)
        bl_max = max(bl_max, tempo_driver_diags%re_cloud(1,k,1)*1.e6_wp)
      endif
    enddo
    call check_range('test_ml_cloud_effective_radius', 'min re in resolved cloud (um)', re_min, 4._wp, 20._wp)
    call check_range('test_ml_cloud_effective_radius', 'max re in resolved cloud (um)', re_max, 4._wp, 20._wp)
    call check_range('test_ml_cloud_effective_radius', 'levels with only boundary-layer cloud', &
      real(nbl, wp), 1._wp, real(nz, wp))
    call check_range('test_ml_cloud_effective_radius', 'min re in boundary-layer cloud (um)', bl_min, 4._wp, 20._wp)
    call check_range('test_ml_cloud_effective_radius', 'max re in boundary-layer cloud (um)', bl_max, 4._wp, 20._wp)
  end subroutine test_ml_cloud_effective_radius


  subroutine test_water_conservation(dt, semi_sedi, tolerance, micro_off, aerosol_aware, forced, &
    one_moment_cloud, hail_aware, hail_hyperaware, residual_ratio)
    !! column water budget with microphysics and precipitation
    !!
    !! each step, total water W = sum(m * (qv+qc+qr+qi+qs+qg)) is computed before and
    !! after tempo_run using the same layer mass m = rho*dz, where rho is the density
    !! TEMPO computes from the state on entry to the step. With P the surface precipitation
    !! (rain, cloud, ice, snow, and graupel/hail) in kg m^-2 during the step, the water the
    !! scheme creates (+) or destroys (-) is R = (W_after - W_before) + P.
    !!
    !! the test reports the accumulated R as a fraction of the accumulated P and stops with
    !! an error if |R/P| exceeds the effective tolerance
    !!
    !! the effective tolerance is max(tolerance, sqrt(N) * epsilon(1._wp) * W0 / P), with
    !! N the number of steps and W0 the column water at the start of the run. Storing the
    !! state in working precision rounds each level every step, so R picks up noise of
    !! order epsilon * W per step that grows like a random walk, ~sqrt(N), over the run.
    !! In double precision this floor is far below tolerance and has no effect; in single
    !! precision it is ~1e-5 for dt = 1 s (1200 steps), above a fixed 1e-6
    !!
    !! semi-Lagrangian sedimentation in single precision also loses a small amount of
    !! mass every call (~3.5e-7 kg m^-2 for this column): the mass remapped into each
    !! level is divided by a thickness rebuilt from rounded interface positions, which
    !! differs from dz1d by up to ~1e-3 m near the model top. Unlike rounding noise this
    !! loss has one sign and grows like N, reaching |R/P| ~2e-5 at dt = 1 s. It is
    !! negligible at the time steps semi-Lagrangian sedimentation is used for
    !! (>= 60 s, |R/P| < 1e-6), so single-precision semi_sedi cases are allowed
    !! semi_sedi_sp_tolerance
    !!
    !! options:
    !!   micro_off = .true. turns off all microphysical processes so only sedimentation
    !!     acts; with no latent heating the density does not change, so R is round-off
    !!     and a failure points at sedimentation itself
    !!   aerosol_aware = .true. passes water- and ice-friendly aerosols (nwfa, nifa) so
    !!     droplet activation, ice nucleation, and aerosol scavenging are used
    !!   forced = .true. adds water vapor where w > 0 before each step, a stand-in for
    !!     the moistening by ascent that a host model's dynamics would provide, at
    !!     dqv/dt = forcing_gamma * min(w, forcing_w_max) throughout the run, so cloud
    !!     water and ice keep forming. The forcing is applied outside tempo_run,
    !!     before W is computed, so the budget for the step is unchanged; the injected
    !!     water F (kg m^-2) is reported
    !!   one_moment_cloud = .true. does not pass cloud number (nc), so TEMPO uses its
    !!     one-moment cloud water with a constant or ML-predicted number
    !!   hail_aware = .false. does not pass graupel number and volume (ng, qb) and turns
    !!     hail-aware and hail-hyperaware off. TEMPO must have been initialized with
    !!     hail-aware off (test_tempo_init(hailaware_flag=.false.)); the test stops if
    !!     the initialization does not match
    !!   hail_hyperaware = .false. keeps hail-aware graupel but turns off the
    !!     graupel/hail split
    use module_mp_tempo_params, only : wp, sp, dp, roverrv, rdry, min_qv, dim_nrhg, nrhg

    real(wp), intent(in) :: dt
    logical, intent(in) :: semi_sedi
    real(wp), intent(in) :: tolerance
    logical, intent(in), optional :: micro_off, aerosol_aware, forced, one_moment_cloud, &
      hail_aware, hail_hyperaware
    real(wp), intent(out), optional :: residual_ratio
    integer :: itimestep
    integer, parameter :: nz = 59
    integer, parameter :: ids = 1, ide = 1, ims = 1, ime = 1, its = 1, ite = 1
    integer, parameter :: jds = 1, jde = 1, jms = 1, jme = 1, jts = 1, jte = 1
    integer, parameter :: kds = 1, kde = nz, kms = 1, kme = nz, kts = 1, kte = nz
    real(wp), dimension(its:ite, kts:kte, jts:jte) :: qv, t, th, pii, p, w, dz, &
      qc, qr, qi, qs, qg, ni, nr
    ! optional fields: left unallocated when not used, which tempo_run sees as not present
    real(wp), dimension(:,:,:), allocatable :: nc, ng, qb, nwfa, nifa
    real(wp), dimension(nz) :: klevs_in, qv_in, qc_in, qr_in, qi_in, qs_in, &
      qg_in, ni_in, nr_in, nc_in, nwfa_in, nifa_in, theta_in, ng_in, volg_in, &
      pressure_in, w_in, dz_in
    real(wp), dimension(nz) :: layer_mass, forcing_step
    real(dp) :: water_before, water_after, precip_step, residual_step, &
      precip_sum, residual_sum, max_rel_step, ratio, forcing_sum, cloud_end, &
      water_start, tolerance_eff
    real(wp), parameter :: forcing_gamma = 1.e-6_wp !! vapor added per meter of ascent \([kg\; kg^{-1}\; m^{-1}]\)
    real(wp), parameter :: forcing_w_max = 4._wp !! vertical velocity cap for the forcing \([m\; s^{-1}]\)
    real(dp), parameter :: semi_sedi_sp_tolerance = 5.e-5_dp !! |R/P| allowed for semi_sedi in single precision
    character(len=20) :: dt_string
    character(len=20) :: semi_sedi_string
    character(len=80) :: case_string
    type(ty_tempo_driver_diags) :: tempo_driver_diags
    type(ty_tempo_cfgs) :: tempo_cfgs
    integer :: io1, io2, k, total_timesteps
    integer, parameter :: integration_time = 1200
    logical :: no_micro, aerosols, add_forcing, one_moment, hail, hyper

    add_forcing = .false.
    if (present(forced)) add_forcing = forced
    no_micro = .false.
    if (present(micro_off)) no_micro = micro_off
    aerosols = .false.
    if (present(aerosol_aware)) aerosols = aerosol_aware
    one_moment = .false.
    if (present(one_moment_cloud)) one_moment = one_moment_cloud
    hail = .true.
    if (present(hail_aware)) hail = hail_aware
    hyper = hail
    if (present(hail_hyperaware)) hyper = hail_hyperaware .and. hail

    ! the global graupel setup must match the hail-aware setting of this case
    if (hail .neqv. (dim_nrhg == nrhg)) then
      write(*,'(A,L1,A,I0)') 'test_water_conservation() --- hail_aware = ', hail, &
        ' but TEMPO was initialized with dim_nrhg = ', dim_nrhg
      error stop 'call test_tempo_init(hailaware_flag=...) to match hail_aware'
    endif

    write(dt_string, '(I7)') int(dt)
    if (semi_sedi) then
      write(semi_sedi_string, '(A)') '_semi_sedi'
    else
      write(semi_sedi_string, '(A)') ''
    endif
    case_string = ''
    if (no_micro) case_string = trim(case_string)//'_micro_off'
    if (aerosols) case_string = trim(case_string)//'_aerosol_aware'
    if (add_forcing) case_string = trim(case_string)//'_forced'
    if (one_moment) case_string = trim(case_string)//'_one_moment_cloud'
    if (.not. hail) case_string = trim(case_string)//'_no_hail_aware'
    if (hail .and. .not. hyper) case_string = trim(case_string)//'_no_hyperaware'

    ! read input file
    open(newunit=io1, file='../test/data/mpas_59lev_test.txt', status='old')
    read(io1,*) ! header
    do k = 1, nz
      read(io1,*) klevs_in(k), qv_in(k), qc_in(k), qr_in(k), qi_in(k), qs_in(k), &
          qg_in(k), ni_in(k), nr_in(k), nc_in(k), nwfa_in(k), nifa_in(k), &
          theta_in(k), ng_in(k), volg_in(k), pressure_in(k), w_in(k), dz_in(k)
    end do
    close(io1)

    ! all hydrometeors present and all processes on
    qv(1,:,1) = qv_in
    t(1,:,1) = theta_in * (pressure_in/100000.)**0.286
    p(1,:,1) = pressure_in
    dz(1,:,1) = dz_in
    w(1,:,1) = w_in
    qc(1,:,1) = qc_in
    qr(1,:,1) = qr_in
    nr(1,:,1) = nr_in
    qi(1,:,1) = qi_in
    ni(1,:,1) = ni_in
    qs(1,:,1) = qs_in
    qg(1,:,1) = qg_in
    if (.not. one_moment) then
      allocate(nc(its:ite, kts:kte, jts:jte))
      nc(1,:,1) = nc_in
    endif
    if (hail) then
      allocate(ng(its:ite, kts:kte, jts:jte), qb(its:ite, kts:kte, jts:jte))
      ng(1,:,1) = ng_in
      qb(1,:,1) = volg_in * 1000. ! convert meters^3 -> liters
    endif
    if (aerosols) then
      allocate(nwfa(its:ite, kts:kte, jts:jte), nifa(its:ite, kts:kte, jts:jte))
      nwfa(1,:,1) = nwfa_in
      nifa(1,:,1) = nifa_in
    endif

    ! set configs
    tempo_cfgs%turn_off_micro_flag = no_micro
    tempo_cfgs%semi_sedi_flag = semi_sedi
    tempo_cfgs%hailaware_flag = hail
    tempo_cfgs%hailhyperaware_flag = hyper

    total_timesteps = int(integration_time/dt)
    precip_sum = 0._dp
    residual_sum = 0._dp
    water_start = 0._dp
    max_rel_step = 0._dp
    forcing_sum = 0._dp
    forcing_step = 0._wp
    open(newunit=io2, file="water_budget_dt_"//trim(adjustl(dt_string))//trim(semi_sedi_string)// &
      trim(case_string)//".txt", &
      status="new", action="write")
    write(io2, '(A)') 'time water_column precip_sum residual_sum forcing_sum'

    do itimestep = 1, total_timesteps
      ! forcing: add water vapor in ascent, outside tempo_run
      if (add_forcing) then
        do k = 1, nz
          forcing_step(k) = forcing_gamma*min(max(w(1,k,1), 0._wp), forcing_w_max)*dt
          qv(1,k,1) = qv(1,k,1) + forcing_step(k)
        enddo
      endif

      ! layer mass from the density TEMPO computes on entry to the step
      do k = 1, nz
        layer_mass(k) = roverrv*p(1,k,1) / (rdry*t(1,k,1)*(max(min_qv, qv(1,k,1))+roverrv)) * dz(1,k,1)
      enddo
      water_before = column_water(layer_mass, qv(1,:,1), qc(1,:,1), qr(1,:,1), &
        qi(1,:,1), qs(1,:,1), qg(1,:,1))
      if (itimestep == 1) water_start = water_before
      forcing_sum = forcing_sum + dot_product(real(layer_mass, kind=dp), real(forcing_step, kind=dp))

      call  tempo_run(tempo_cfgs=tempo_cfgs, itimestep=itimestep, dt=dt, &
                      ids=ids, ide=ide, ims=ims, ime=ime, its=its, ite=ite, &
                      jds=jds, jde=jde, jms=jms, jme=jme, jts=jts, jte=jte, &
                      kds=kds, kde=kde, kms=kms, kme=kme, kts=kts, kte=kte, &
                      t=t, p=p, w=w, dz=dz, qv=qv, th=th, pii=pii, &
                      qc=qc, nc=nc, qr=qr, qi=qi, qs=qs, qg=qg, ni=ni, nr=nr, ng=ng, qb=qb, &
                      nwfa=nwfa, nifa=nifa, tempo_diags=tempo_driver_diags)

      water_after = column_water(layer_mass, qv(1,:,1), qc(1,:,1), qr(1,:,1), &
        qi(1,:,1), qs(1,:,1), qg(1,:,1))

      ! graupel_liquid_equiv_precip includes hail
      precip_step = tempo_driver_diags%rain_precip(1,1) + tempo_driver_diags%cloud_precip(1,1) + &
        tempo_driver_diags%ice_liquid_equiv_precip(1,1) + tempo_driver_diags%snow_liquid_equiv_precip(1,1) + &
        tempo_driver_diags%graupel_liquid_equiv_precip(1,1)

      residual_step = (water_after - water_before) + precip_step
      precip_sum = precip_sum + precip_step
      residual_sum = residual_sum + residual_step
      max_rel_step = max(max_rel_step, abs(residual_step)/water_before)
      write(io2, '(I7, 4E16.8)') int(itimestep*dt), water_after, precip_sum, residual_sum, forcing_sum
    enddo
    close(io2)

    ! cloud water + ice left at the end
    cloud_end = dot_product(real(layer_mass, kind=dp), real(qc(1,:,1) + qi(1,:,1), kind=dp))

    ratio = 0._dp
    if (precip_sum > 0._dp) ratio = residual_sum / precip_sum
    if (present(residual_ratio)) residual_ratio = real(ratio, kind=wp)

    ! allow for the round-off floor of the working precision (see above)
    tolerance_eff = real(tolerance, kind=dp)
    if (precip_sum > 0._dp) tolerance_eff = max(tolerance_eff, &
      sqrt(real(total_timesteps, kind=dp)) * real(epsilon(1._wp), kind=dp) * water_start / precip_sum)
    ! known single-precision mass loss in semi-Lagrangian sedimentation (see above)
    if (semi_sedi .and. epsilon(1._wp) > epsilon(1._dp)) &
      tolerance_eff = max(tolerance_eff, semi_sedi_sp_tolerance)

    write(*,'(A,I5,A,L1,A,L1,A,L1,A,L1,A,L1,A,L1,A,L1,A,ES11.4,A,ES11.4,A,ES11.4,A,ES11.4,A,ES10.2,A,ES10.2,A,ES10.2)') &
      'test_water_conservation() --- dt = ', int(dt), ' semi_sedi = ', semi_sedi, &
      ' micro_off = ', no_micro, ' aerosol_aware = ', aerosols, ' forced = ', add_forcing, &
      ' one_moment_cloud = ', one_moment, ' hail_aware = ', hail, ' hyperaware = ', hyper, &
      ' F = ', forcing_sum, ' P = ', precip_sum, ' qc+qi end = ', cloud_end, &
      ' kg m-2  R = ', residual_sum, ' kg m-2  R/P = ', ratio, '  max |R|/W per step = ', max_rel_step, &
      '  tolerance = ', tolerance_eff

    if (abs(ratio) > tolerance_eff) then
      write(*,'(A,ES10.2,A,ES10.2)') 'test_water_conservation() --- *** FAILED *** |R/P| = ', &
        abs(ratio), ' exceeds tolerance of ', tolerance_eff
      error stop 'water conservation test failed'
    endif
  end subroutine test_water_conservation


  function column_water(layer_mass, qv, qc, qr, qi, qs, qg) result(water)
    !! column-integrated total water \([kg\; m^{-2}]\)
    use module_mp_tempo_params, only : wp, dp

    real(wp), dimension(:), intent(in) :: layer_mass, qv, qc, qr, qi, qs, qg
    real(dp) :: water
    integer :: k

    water = 0._dp
    do k = 1, size(layer_mass)
      water = water + real(layer_mass(k), kind=dp) * &
        real(qv(k) + qc(k) + qr(k) + qi(k) + qs(k) + qg(k), kind=dp)
    enddo
  end function column_water

end module tests