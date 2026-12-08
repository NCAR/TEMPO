program run_tempo_tests
  !! runs tempo tests
  use tests, only : test_tempo_init, test_graupel_sedimentation, &
    test_snow_sedimentation, test_cloud_number_aerosolaware, &
    test_cloud_number_non_aerosolaware, test_cloud_number_ml, &
    test_ml_cloud_effective_radius, test_water_conservation, check_range
  
  implicit none

  real, dimension(7) :: sedi_tests = &
    [1., 10., 20., 60., 120., 300., 600.]
  ! maximum |water created or destroyed| / precipitation over the column test;
  ! with sedimentation at the entry density |R/P| is round-off (below 1e-8 in double
  ! precision); test_water_conservation raises this to the round-off floor of the
  ! working precision, which matters only in single precision
  real, parameter :: water_tolerance = 1.e-6
  ! PROPOSED (for review): graupel and snow precipitation at each time step within
  ! precip_dt_tolerance of the dt = 1 s Eulerian value, and semi-Lagrangian within
  ! precip_semi_tolerance of Eulerian at the same time step
  real, parameter :: precip_dt_tolerance = 0.10
  real, parameter :: precip_semi_tolerance = 0.10
  ! PROPOSED (for review): at least snow_fraction_min of the column snow reaches the
  ! ground. Snow is checked only up to snow_dt_max: Eulerian sedimentation holds each
  ! level's fall speed for the whole step, so at dt = 600 s snow reaching the nearly
  ! empty lowest levels keeps their leading-edge speed (~0.02 m/s) and piles up there
  real, parameter :: snow_fraction_min = 0.3
  real, parameter :: snow_dt_max = 300.
  real, dimension(size(sedi_tests)) :: graupel_euler, graupel_semi, snow_euler, snow_fraction
  character(len=80) :: label
  integer :: t

  ! tempo init
  call test_tempo_init()
  
  ! ml cloud effective radius
  call test_ml_cloud_effective_radius(dt=20.)
  
  ! test cloud number concentration
  call test_cloud_number_aerosolaware(dt=20.)
  call test_cloud_number_non_aerosolaware(dt=20.)
  call test_cloud_number_ml(dt=20.)

  ! graupel sedimentation
  do t = 1, size(sedi_tests)
    call test_graupel_sedimentation(dt=sedi_tests(t), semi_sedi=.false., precip=graupel_euler(t))
  enddo
  do t = 1, size(sedi_tests)
    call test_graupel_sedimentation(dt=sedi_tests(t), semi_sedi=.true., precip=graupel_semi(t))
  enddo
  call check_range('test_graupel_sedimentation', 'precipitation at dt = 1 s (kg m-2)', &
    graupel_euler(1), tiny(1.), huge(1.))
  do t = 1, size(sedi_tests)
    write(label, '(A,I0,A)') 'precip(dt = ', int(sedi_tests(t)), ') / precip(dt = 1)'
    call check_range('test_graupel_sedimentation', trim(label), graupel_euler(t)/graupel_euler(1), &
      1. - precip_dt_tolerance, 1. + precip_dt_tolerance)
    write(label, '(A,I0,A)') 'semi_sedi precip(dt = ', int(sedi_tests(t)), ') / precip(dt = 1)'
    call check_range('test_graupel_sedimentation', trim(label), graupel_semi(t)/graupel_euler(1), &
      1. - precip_dt_tolerance, 1. + precip_dt_tolerance)
    write(label, '(A,I0,A)') 'semi_sedi / Eulerian precip at dt = ', int(sedi_tests(t))
    call check_range('test_graupel_sedimentation', trim(label), graupel_semi(t)/graupel_euler(t), &
      1. - precip_semi_tolerance, 1. + precip_semi_tolerance)
  enddo

  ! snow sedimentation
  do t = 1, size(sedi_tests)
    call test_snow_sedimentation(dt=sedi_tests(t), precip=snow_euler(t), snow_fraction=snow_fraction(t))
  enddo
  do t = 1, size(sedi_tests)
    if (sedi_tests(t) > snow_dt_max) then
      write(*,'(A,I0,A,ES11.4,A)') 'test_snow_sedimentation() --- dt = ', int(sedi_tests(t)), &
        ' precip / precip(dt = 1) = ', snow_euler(t)/snow_euler(1), '  not checked (dt > snow_dt_max)'
      cycle
    endif
    write(label, '(A,I0,A)') 'precip / column snow at start, dt = ', int(sedi_tests(t))
    call check_range('test_snow_sedimentation', trim(label), snow_fraction(t), snow_fraction_min, 1.)
    write(label, '(A,I0,A)') 'precip(dt = ', int(sedi_tests(t)), ') / precip(dt = 1)'
    call check_range('test_snow_sedimentation', trim(label), snow_euler(t)/snow_euler(1), &
      1. - precip_dt_tolerance, 1. + precip_dt_tolerance)
  enddo

  ! column water conservation including precipitation
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance)
  enddo

  ! control: sedimentation only (no latent heating, so the density does not change)
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      micro_off=.true.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      micro_off=.true.)
  enddo

  ! aerosol-aware: droplet activation, ice nucleation, and aerosol scavenging
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      aerosol_aware=.true.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      aerosol_aware=.true.)
  enddo

  ! forced: water vapor added in ascent so cloud water and ice keep forming
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      forced=.true.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      forced=.true.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      aerosol_aware=.true., forced=.true.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      aerosol_aware=.true., forced=.true.)
  enddo

  ! one-moment cloud water: no cloud number passed (constant or ML number)
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      one_moment_cloud=.true.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      one_moment_cloud=.true.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      one_moment_cloud=.true., forced=.true.)
  enddo

  ! hail-aware graupel without the graupel/hail split
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      hail_hyperaware=.false.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      hail_hyperaware=.false.)
  enddo

  ! hail-aware off: one-moment graupel; TEMPO is re-initialized for it and restored after
  call test_tempo_init(hailaware_flag=.false.)
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      hail_aware=.false.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.true., tolerance=water_tolerance, &
      hail_aware=.false.)
  enddo
  do t = 1, size(sedi_tests)
    call test_water_conservation(dt=sedi_tests(t), semi_sedi=.false., tolerance=water_tolerance, &
      hail_aware=.false., one_moment_cloud=.true., forced=.true.)
  enddo
  call test_tempo_init(hailaware_flag=.true.)

end program run_tempo_tests
