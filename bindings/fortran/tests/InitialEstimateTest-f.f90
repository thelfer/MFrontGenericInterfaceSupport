subroutine test()
  use mgis
  use mgis_behaviour
  use mgis_testing_utilities
  implicit none
  type(Behaviour) b
  type(BehaviourData) d
  type(State) s1
  type(BehaviourIntegrationOptions) o
  real(kind=8), dimension (:), pointer :: stress => null()
  real(kind=8), dimension(6) :: e = (/ 1.d-3, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0 /)
  real(kind=8) :: reference ! first component of the stress
  integer :: ri             ! returned value of a behaviour integration
  logical :: supported, r
  call check_status(load_behaviour(b, &
       get_mfront_behaviour_test_library_path(), &
       'Gurson', 'Tridimensional'))
  call check_status(behaviour_uses_final_state_as_initial_estimate( &
       supported, b))
  call check_status(allocate_behaviour_data(d, b))
  call check_status(behaviour_data_get_state_1(s1, d))
  call check_status(state_set_scalar_external_state_variable_by_name( &
       s1, 'Temperature', 293.15d0))
  call check_status(update_behaviour_data(d))
  call check_status(behaviour_data_set_time_increment(d, 180.d0))
  call check_status(state_set_gradient_by_name(s1, 'Strain', e))
  call check_status(state_get_thermodynamic_forces(stress, s1))
  call check_status(create_behaviour_integration_options(o))
  call check_status(behaviour_integration_options_set_initial_estimate_flag( &
       o, INTEGRATION_WITHOUT_FINAL_STATE_AS_INITIAL_ESTIMATE))
  call check_status(integrate_with_options(ri, d, b, o))
  r = check(ri.eq.1, 'integration failed')
  reference = stress(1)
  call check_status(behaviour_integration_options_set_initial_estimate_flag( &
       o, INTEGRATION_WITH_FINAL_STATE_AS_INITIAL_ESTIMATE))
  call check_status(integrate_with_options(ri, d, b, o))
  r = check(ri.eq.1, 'integration failed')
  r = check(abs(stress(1) - reference) < 1.d-10 * abs(reference), &
       'the results depend on the initial estimate')
  call check_status(free_behaviour_integration_options(o))
  call check_status(free_behaviour_data(d))
  call check_status(free_behaviour(b))
end subroutine test

program main
  use mgis_testing_utilities
  call test()
  call tests_summary()
  if(.not. status) then
     stop -1
  end if
end program main
