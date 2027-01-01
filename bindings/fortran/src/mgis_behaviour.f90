!> \file   bindings/fortran/src/mgis_behaviour.f90
!> \brief  bindings of the `mgis::behaviour` namespace
!> \copyright Copyright (C) 2018-present CEA.
!  Use, modification and distribution are subject
!  to one of the following licences:
!  - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
!    file LICENCE-GNU-LGPL)
!  - CECILL-C,  Version 1.0 (See accompanying files
!    CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).

module mgis_behaviour
  use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr
  enum, bind(C)
     enumerator :: SCALAR = 0
     enumerator :: VECTOR = 2
     enumerator :: VECTOR_1D = 10
     enumerator :: VECTOR_2D = 18
     enumerator :: VECTOR_3D = 26
     enumerator :: STENSOR = 1
     enumerator :: STENSOR_1D = 9
     enumerator :: STENSOR_2D = 17
     enumerator :: STENSOR_3D = 25
     enumerator :: TENSOR = 3
     enumerator :: TENSOR_1D = 11
     enumerator :: TENSOR_2D = 19
     enumerator :: TENSOR_3D = 27
     enumerator :: HIGHER_ORDER_TENSOR = 4
     enumerator :: ARRAY = 5
  end enum
  enum, bind(C)
     enumerator :: ISOTROPIC   = 0
     enumerator :: ORTHOTROPIC = 1
  end enum
  enum, bind(C)
     enumerator :: GENERALBEHAVIOUR = 0
     enumerator :: STANDARDSTRAINBASEDBEHAVIOUR = 1
     enumerator :: STANDARDFINITESTRAINBEHAVIOUR = 2
     enumerator :: COHESIVEZONEMODEL = 3
  end enum
  enum, bind(C)
     enumerator :: UNDEFINEDKINEMATIC = 0
     enumerator :: SMALLSTRAINKINEMATIC = 1
     enumerator :: COHESIVEZONEKINEMATIC = 2
     enumerator :: FINITESTRAINKINEMATIC_F_CAUCHY = 3
     enumerator :: FINITESTRAINKINEMATIC_ETO_PK1 = 4
  end enum
  enum, bind(C)
     enumerator :: LOCAL_STORAGE    = 0
     enumerator :: EXTERNAL_STORAGE = 1
  end enum
  ! update policies, with the values of the enumeration
  ! mgis_bv_MaterialStateManagerUpdatePolicy of the C bindings
  enum, bind(C)
     enumerator :: NOUPDATE = 0
     enumerator :: UPDATE = 1
  end enum
  enum, bind(C)
     enumerator :: PREDICTION_TANGENT_OPERATOR = -3
     enumerator :: PREDICTION_SECANT_OPERATOR = -2
     enumerator :: PREDICTION_ELASTIC_OPERATOR = -1
     enumerator :: INTEGRATION_NO_TANGENT_OPERATOR = 0
     enumerator :: INTEGRATION_ELASTIC_OPERATOR = 1
     enumerator :: INTEGRATION_SECANT_OPERATOR = 2
     enumerator :: INTEGRATION_TANGENT_OPERATOR = 3
     enumerator :: INTEGRATION_CONSISTENT_TANGENT_OPERATOR = 4
  end enum
  enum, bind(C)
     enumerator :: INTEGRATION_WITHOUT_SPEED_OF_SOUND = 0
     enumerator :: INTEGRATION_WITH_SPEED_OF_SOUND = 1
  end enum
  enum, bind(C)
     enumerator :: INTEGRATION_WITHOUT_FINAL_STATE_AS_INITIAL_ESTIMATE = 0
     enumerator :: INTEGRATION_WITH_FINAL_STATE_AS_INITIAL_ESTIMATE = 1
  end enum
  enum, bind(C)
     enumerator :: CAUCHY = 0
     enumerator :: PK2 = 1
     enumerator :: PK1 = 2
  end enum
  enum, bind(C)
     enumerator :: DSIG_DF = 0
     enumerator :: DS_DEGL = 1
     enumerator :: DPK1_DF = 2
     enumerator :: DTAU_DDF = 3
  end enum
  type :: FiniteStrainBehaviourOptions
    private
    type(c_ptr) :: ptr = c_null_ptr
  end type FiniteStrainBehaviourOptions
  type :: Behaviour
    type(c_ptr) :: ptr = c_null_ptr
  end type Behaviour
  type :: BehaviourData
    private
    type(c_ptr) :: ptr = c_null_ptr
  end type BehaviourData
  type :: State
    private
    type(c_ptr) :: ptr = c_null_ptr
  end type State
  type :: MaterialStateManagerInitializer
    private
    type(c_ptr) :: ptr = c_null_ptr
  end type MaterialStateManagerInitializer
  type :: MaterialStateManager
    private
    type(c_ptr) :: ptr = c_null_ptr
  end type MaterialStateManager
  type :: BehaviourIntegrationOptions
    private
    type(c_ptr) :: ptr = c_null_ptr
  end type BehaviourIntegrationOptions
  type :: MaterialDataManagerInitializer
    private
    type(c_ptr) :: ptr = c_null_ptr
  end type MaterialDataManagerInitializer
  type :: MaterialDataManager
    private
    type(c_ptr) :: ptr = c_null_ptr
  end type MaterialDataManager
contains
  !
  function get_space_dimension(vs, h) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function get_space_dimension_wrapper(vs,h) &
            bind(c,name = 'mgis_bv_get_space_dimension') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: vs
         character(len=1,kind=c_char), dimension(*), intent(in) :: h
         type(mgis_status) :: r
       end function get_space_dimension_wrapper
    end interface
    integer(kind=c_int), intent(out) :: vs
    character(len=*), intent(in) :: h
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = get_space_dimension_wrapper(ns, convert_fortran_string(h))
    vs = ns
  end function get_space_dimension
  !
  function get_stensor_size(vs, h) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function get_stensor_size_wrapper(vs,h) &
            bind(c,name = 'mgis_bv_get_stensor_size') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: vs
         character(len=1,kind=c_char), dimension(*), intent(in) :: h
         type(mgis_status) :: r
       end function get_stensor_size_wrapper
    end interface
    integer(kind=c_int), intent(out) :: vs
    character(len=*), intent(in) :: h
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = get_stensor_size_wrapper(ns, convert_fortran_string(h))
    vs = ns
  end function get_stensor_size
  !
  function get_tensor_size(vs, h) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function get_tensor_size_wrapper(vs,h) &
            bind(c,name = 'mgis_bv_get_tensor_size') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: vs
         character(len=1,kind=c_char), dimension(*), intent(in) :: h
         type(mgis_status) :: r
       end function get_tensor_size_wrapper
    end interface
    integer(kind=c_int), intent(out) :: vs
    character(len=*), intent(in) :: h
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = get_tensor_size_wrapper(ns, convert_fortran_string(h))
    vs = ns
  end function get_tensor_size
  !
  function get_variable_size(vs, h, t) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function get_variable_size_wrapper(vs,h,t) &
            bind(c,name = 'mgis_bv_get_variable_size') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_char, c_int
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: vs
         character(len=1,kind=c_char), dimension(*), intent(in) :: h
         integer(kind=c_int), intent(in), value :: t
         type(mgis_status) :: r
       end function get_variable_size_wrapper
    end interface
    integer(kind=c_int), intent(out) :: vs
    character(len=*), intent(in) :: h
    integer(kind=c_int), intent(in) :: t
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = get_variable_size_wrapper(ns, convert_fortran_string(h), t)
    vs = ns
  end function get_variable_size
  !
  function create_finite_strain_behaviour_options(o) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function create_finite_strain_behaviour_options_wrapper(ptr) &
            bind(c,name = 'mgis_bv_create_finite_strain_behaviour_options') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: ptr
         type(mgis_status) :: r
       end function create_finite_strain_behaviour_options_wrapper
    end interface
    type(FiniteStrainBehaviourOptions), intent(out) :: o
    type(mgis_status) :: s
    s = create_finite_strain_behaviour_options_wrapper(o%ptr)
  end function create_finite_strain_behaviour_options
  !
  function finite_strain_behaviour_options_set_stress_measure(o, ss) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function fsb_opts_set_stress_measure_wrapper(o,ss) &
            bind(c,name = 'mgis_bv_finite_strain_behaviour_options_set_stress_measure') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: o
         integer(kind=c_int), intent(in),value :: ss
         type(mgis_status) :: r
       end function fsb_opts_set_stress_measure_wrapper
    end interface
    type(FiniteStrainBehaviourOptions), intent(in) :: o
    integer(kind=c_int), intent(in) :: ss
    type(mgis_status) :: s
    s = fsb_opts_set_stress_measure_wrapper(o%ptr,ss)
  end function finite_strain_behaviour_options_set_stress_measure
  !
  function finite_strain_behaviour_options_set_stress_measure_by_string(o, ss) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function fsb_opts_set_stress_measure_by_string_wrapper(o,ss) &
            bind(c,name = 'mgis_bv_finite_strain_behaviour_options_set_stress_measure_by_string') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: o
         character(len=1,kind=c_char), dimension(*), intent(in) :: ss
         type(mgis_status) :: r
       end function fsb_opts_set_stress_measure_by_string_wrapper
    end interface
    type(FiniteStrainBehaviourOptions), intent(in) :: o
    character(len=*), intent(in) :: ss
    type(mgis_status) :: s
    s = fsb_opts_set_stress_measure_by_string_wrapper(o%ptr, convert_fortran_string(ss))
  end function finite_strain_behaviour_options_set_stress_measure_by_string
  !
  function finite_strain_behaviour_options_set_tangent_operator(o, to) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function fsb_opts_set_tangent_operator_wrapper(o,to) &
            bind(c,name = 'mgis_bv_finite_strain_behaviour_options_set_tangent_operator') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: o
         integer(kind=c_int), intent(in),value :: to
         type(mgis_status) :: r
       end function fsb_opts_set_tangent_operator_wrapper
    end interface
    type(FiniteStrainBehaviourOptions), intent(in) :: o
    integer(kind=c_int), intent(in) :: to
    type(mgis_status) :: s
    s = fsb_opts_set_tangent_operator_wrapper(o%ptr,to)
  end function finite_strain_behaviour_options_set_tangent_operator
  !
  function finite_strain_behaviour_options_set_tangent_operator_by_string(o, to) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function fsb_opts_set_tangent_operator_by_string_wrapper(o,to) &
            bind(c,name = 'mgis_bv_finite_strain_behaviour_options_set_tangent_operator_by_string') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: o
         character(len=1,kind=c_char), dimension(*), intent(in) :: to
         type(mgis_status) :: r
       end function fsb_opts_set_tangent_operator_by_string_wrapper
    end interface
    type(FiniteStrainBehaviourOptions), intent(in) :: o
    character(len=*), intent(in) :: to
    type(mgis_status) :: s
    s = fsb_opts_set_tangent_operator_by_string_wrapper(o%ptr,convert_fortran_string(to))
  end function finite_strain_behaviour_options_set_tangent_operator_by_string
  !
  function free_finite_strain_behaviour_options(ptr) result(r)
    use, intrinsic :: iso_c_binding, only: c_associated
    use mgis
    implicit none
    interface
       function free_finite_strain_behaviour_options_wrapper(ptr) &
            bind(c, name='mgis_bv_free_finite_strain_behaviour_options') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis
         implicit none
         type(c_ptr), intent(inout) :: ptr
         type(mgis_status) :: r
       end function free_finite_strain_behaviour_options_wrapper
    end interface
    type(FiniteStrainBehaviourOptions), intent(inout) :: ptr
    type(mgis_status) :: r
    if (c_associated(ptr%ptr)) then
       r = free_finite_strain_behaviour_options_wrapper(ptr%ptr)
    else
       r = report_success()
    end if
  end function free_finite_strain_behaviour_options
  !
  function is_standard_finite_strain_behaviour(b,l,bn) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function is_standard_finite_strain_behaviour_wrapper(b,l,bn) &
            bind(c,name = 'mgis_bv_is_standard_finite_strain_behaviour') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_char, c_ptr, c_int
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: l
         character(len=1,kind=c_char), dimension(*), intent(in) :: bn
         type(mgis_status) :: r
       end function is_standard_finite_strain_behaviour_wrapper
    end interface
    logical, intent(out) :: b
    character(len=*), intent(in) :: l
    character(len=*), intent(in) :: bn
    type(mgis_status) :: s
    integer(kind=c_int) :: r
    s = is_standard_finite_strain_behaviour_wrapper(r, convert_fortran_string(l), &
         convert_fortran_string(bn))
    if (r .eq. 0) then
       b = .false.
    else
       b = .true.
    end if
  end function is_standard_finite_strain_behaviour
  !
  function load_behaviour(b,l,bn,h) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function load_behaviour_wrapper(ptr,l,b,h) &
            bind(c,name = 'mgis_bv_load_behaviour') result(r)
         use, intrinsic :: iso_c_binding, only: c_char, c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: ptr
         character(len=1,kind=c_char), dimension(*), intent(in) :: l
         character(len=1,kind=c_char), dimension(*), intent(in) :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: h
         type(mgis_status) :: r
       end function load_behaviour_wrapper
    end interface
    type(behaviour), intent(out) :: b
    character(len=*), intent(in) :: l
    character(len=*), intent(in) :: bn
    character(len=*), intent(in) :: h
    type(mgis_status) :: s
    s = load_behaviour_wrapper(b%ptr, convert_fortran_string(l), &
         convert_fortran_string(bn), &
         convert_fortran_string(h))
  end function load_behaviour
  !
  function load_finite_strain_behaviour(b,o,l,bn,h) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function load_finite_strain_behaviour_wrapper(ptr,o,l,b,h) &
            bind(c,name = 'mgis_bv_load_finite_strain_behaviour') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_char, c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: ptr
         type(c_ptr), intent(in), value :: o
         character(len=1,kind=c_char), dimension(*), intent(in) :: l
         character(len=1,kind=c_char), dimension(*), intent(in) :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: h
         type(mgis_status) :: r
       end function load_finite_strain_behaviour_wrapper
    end interface
    type(Behaviour), intent(out) :: b
    type(FiniteStrainBehaviourOptions), intent(in) :: o
    character(len=*), intent(in) :: l
    character(len=*), intent(in) :: bn
    character(len=*), intent(in) :: h
    type(mgis_status) :: s
    s = load_finite_strain_behaviour_wrapper(b%ptr, o%ptr, &
         convert_fortran_string(l), &
         convert_fortran_string(bn), &
         convert_fortran_string(h))
  end function load_finite_strain_behaviour
  !
  function rotate_gradients_in_place(g, b, r) result(res)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_gradients_in_place_wrapper(g, b, r) &
            bind(c,name = 'mgis_bv_behaviour_rotate_gradients_in_place') &
            result(res)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(inout) :: g
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(9), intent(in) :: r
         type(mgis_status) :: res
       end function rotate_gradients_in_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(inout) :: g
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(9), intent(in) :: r
    type(mgis_status) :: res
    res = rotate_gradients_in_place_wrapper(g, b%ptr, r)
  end function rotate_gradients_in_place
  !
  function rotate_gradients_out_of_place(mg, b, gg, r) result(res)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_gradients_out_of_place_wrapper(mg, b, gg, r) &
            bind(c,name = 'mgis_bv_behaviour_rotate_gradients_out_of_place') &
            result(res)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(out) :: mg
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(*), intent(in) :: gg
         real(c_double), dimension(9), intent(in) :: r
         type(mgis_status) :: res
       end function rotate_gradients_out_of_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(out) :: mg
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(:), intent(in) :: gg
    real(kind=8), dimension(9), intent(in) :: r
    type(mgis_status) :: res
    res = rotate_gradients_out_of_place_wrapper(mg, b%ptr, gg, r)
  end function rotate_gradients_out_of_place
  !
  function rotate_array_of_gradients_in_place(g, b, r, s) result(res)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_array_of_gradients_in_place_wrapper(g, b, r, s) &
            bind(c,name = 'mgis_bv_behaviour_rotate_array_of_gradients_in_place') &
            result(res)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(inout) :: g
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(9), intent(in) :: r
         integer(kind=c_size_t), intent(in), value :: s
         type(mgis_status) :: res
       end function rotate_array_of_gradients_in_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(inout) :: g
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(9), intent(in) :: r
    integer(kind=c_size_t) :: s
    type(mgis_status) :: res
    res = rotate_array_of_gradients_in_place_wrapper(g, b%ptr, r, s)
  end function rotate_array_of_gradients_in_place
  
  function rotate_array_of_gradients_out_of_place(mg, b, gg, r, s) result(res)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_array_of_gradients_out_of_place_wrapper(mg,b, gg, r, s) &
            bind(c,name = 'mgis_bv_behaviour_rotate_array_of_gradients_out_of_place') &
            result(res)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(out) :: mg
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(*), intent(in) :: gg
         real(c_double), dimension(9), intent(in) :: r
         integer(kind=c_size_t), intent(in), value :: s
         type(mgis_status) :: res
       end function rotate_array_of_gradients_out_of_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(out) :: mg
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(:), intent(in) :: gg
    integer(kind=c_size_t) :: s
    real(kind=8), dimension(9), intent(in) :: r
    type(mgis_status) :: res
    res = rotate_array_of_gradients_out_of_place_wrapper(mg, b%ptr, gg, r, s)
  end function rotate_array_of_gradients_out_of_place
  !
  function rotate_thermodynamic_forces_in_place(tf, b, r) result(res)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_thermodynamic_forces_in_place_wrapper(tf, b, r) &
            bind(c,name = 'mgis_bv_behaviour_rotate_thermodynamic_forces_in_place') &
            result(res)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(inout) :: tf
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(9), intent(in) :: r         
         type(mgis_status) :: res
       end function rotate_thermodynamic_forces_in_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(inout) :: tf
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(9), intent(in) :: r
    type(mgis_status) :: res
    res = rotate_thermodynamic_forces_in_place_wrapper(tf, b%ptr, r)
  end function rotate_thermodynamic_forces_in_place
  !
  function rotate_thermodynamic_forces_out_of_place(gtf, b, mtf, r) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_thermodynamic_forces_out_of_place_wrapper(gtf,b, mtf, r) &
            bind(c,name = 'mgis_bv_behaviour_rotate_thermodynamic_forces_out_of_place') &
            result(ret)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(out) :: gtf
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(*), intent(in) :: mtf
         real(c_double), dimension(9), intent(in) :: r
         type(mgis_status) :: ret
       end function rotate_thermodynamic_forces_out_of_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(out) :: gtf
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(:), intent(in) :: mtf
    real(kind=8), dimension(9), intent(in) :: r
    type(mgis_status) :: s
    s = rotate_thermodynamic_forces_out_of_place_wrapper(gtf, b%ptr, mtf, r)
  end function rotate_thermodynamic_forces_out_of_place
  !
  function rotate_array_of_thermodynamic_forces_in_place(tf, b, r, s) result(ret)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_array_of_thermodynamic_forces_in_place_wrapper(tf, b, r, s) &
            bind(c,name = 'mgis_bv_behaviour_rotate_array_of_thermodynamic_forces_in_place') &
            result(ret)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(inout) :: tf
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(9), intent(in) :: r
         integer(kind=c_size_t), intent(in), value :: s
         type(mgis_status) :: ret
       end function rotate_array_of_thermodynamic_forces_in_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(inout) :: tf
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(9), intent(in) :: r
    integer(kind=c_size_t) :: s
    type(mgis_status) :: ret
    ret = rotate_array_of_thermodynamic_forces_in_place_wrapper(tf, b%ptr, r, s)
  end function rotate_array_of_thermodynamic_forces_in_place
  
  function rotate_array_of_thermodynamic_forces_out_of_place(gtf, b, mtf, r, s) result(ret)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_array_of_thermodynamic_forces_out_of_place_wrapper(gtf,b, mtf, r, s) &
            bind(c,name = 'mgis_bv_behaviour_rotate_array_of_thermodynamic_forces_out_of_place') &
            result(ret)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(out) :: gtf
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(*), intent(in) :: mtf
         real(kind=8), dimension(9), intent(in) :: r
         integer(kind=c_size_t), intent(in), value :: s
         type(mgis_status) :: ret
       end function rotate_array_of_thermodynamic_forces_out_of_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(out) :: gtf
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(:), intent(in) :: mtf
    integer(kind=c_size_t) :: s
    real(kind=8), dimension(9), intent(in) :: r
    type(mgis_status) :: ret
    ret = rotate_array_of_thermodynamic_forces_out_of_place_wrapper(gtf, b%ptr, mtf, r, s)
  end function rotate_array_of_thermodynamic_forces_out_of_place
  !
  function rotate_tangent_operator_blocks_in_place(to, b, r) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_tangent_operator_blocks_in_place_wrapper(to,b, r) &
            bind(c,name = 'mgis_bv_behaviour_rotate_tangent_operator_blocks_in_place') &
            result(ret)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(inout) :: to
         type(c_ptr), intent(in), value :: b
         real(kind=8), dimension(9), intent(in) :: r         
         type(mgis_status) :: ret
       end function rotate_tangent_operator_blocks_in_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(inout) :: to
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(9), intent(in) :: r
    type(mgis_status) :: s
    s = rotate_tangent_operator_blocks_in_place_wrapper(to, b%ptr, r)
  end function rotate_tangent_operator_blocks_in_place
  
  function rotate_tangent_operator_blocks_out_of_place(gto, b, mto, r) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_tangent_operator_blocks_out_of_place_wrapper(gto,b, mto, r) &
            bind(c,name = 'mgis_bv_behaviour_rotate_tangent_operator_blocks_out_of_place') &
            result(ret)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(out) :: gto
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(*), intent(in) :: mto
         real(kind=8), dimension(9), intent(in) :: r         
         type(mgis_status) :: ret
       end function rotate_tangent_operator_blocks_out_of_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(out) :: gto
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(:), intent(in) :: mto
    real(kind=8), dimension(9), intent(in) :: r
    type(mgis_status) :: s
    s = rotate_tangent_operator_blocks_out_of_place_wrapper(gto, b%ptr, mto, r)
  end function rotate_tangent_operator_blocks_out_of_place
  !
  function rotate_array_of_tangent_operator_blocks_in_place(to, b, r, s) result(ret)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_array_of_tangent_operator_blocks_in_place_wrapper(to, b, r, s) &
            bind(c,name = 'mgis_bv_behaviour_rotate_array_of_tangent_operator_blocks_in_place') &
            result(res)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(inout) :: to
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(9), intent(in) :: r
         integer(kind=c_size_t), intent(in), value :: s
         type(mgis_status) :: res
       end function rotate_array_of_tangent_operator_blocks_in_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(inout) :: to
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(9), intent(in) :: r
    integer(kind=c_size_t) :: s
    type(mgis_status) :: ret
    ret = rotate_array_of_tangent_operator_blocks_in_place_wrapper(to, b%ptr, r, s)
  end function rotate_array_of_tangent_operator_blocks_in_place
  
  function rotate_array_of_tangent_operator_blocks_out_of_place(gto, b, mto, r, s) result(ret)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function rotate_array_of_tangent_operator_blocks_out_of_place_wrapper(gto,b, mto, r, s) &
            bind(c,name = 'mgis_bv_behaviour_rotate_array_of_tangent_operator_blocks_out_of_place') &
            result(ret)
         use, intrinsic :: iso_c_binding, only: c_double, c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         real(c_double), dimension(*), intent(out) :: gto
         type(c_ptr), intent(in), value :: b
         real(c_double), dimension(*), intent(in) :: mto
         real(c_double), dimension(9), intent(in) :: r
         integer(kind=c_size_t), intent(in), value :: s
         type(mgis_status) :: ret
       end function rotate_array_of_tangent_operator_blocks_out_of_place_wrapper
    end interface
    real(kind=8), dimension(:), intent(out) :: gto
    type(Behaviour), intent(in) :: b
    real(kind=8), dimension(:), intent(in) :: mto
    integer(kind=c_size_t) :: s
    real(kind=8), dimension(9), intent(in) :: r
    type(mgis_status) :: ret
    ret = rotate_array_of_tangent_operator_blocks_out_of_place_wrapper(gto, b%ptr, mto, r, s)
  end function rotate_array_of_tangent_operator_blocks_out_of_place
  ! behaviour_get_tangent_operator_array_size
  function behaviour_get_tangent_operator_array_size(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_tangent_operator_array_size_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_tangent_operator_array_size') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_tangent_operator_array_size_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_tangent_operator_array_size_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_tangent_operator_array_size
  ! behaviour_get_number_of_tangent_operator_blocks
  function behaviour_get_number_of_tangent_operator_blocks(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_number_of_tangent_operator_blocks_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_number_of_tangent_operator_blocks') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_number_of_tangent_operator_blocks_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_number_of_tangent_operator_blocks_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_number_of_tangent_operator_blocks
  ! behaviour_get_library
  function behaviour_get_library(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_library_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_library') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_library_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_library_wrapper(lp,b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_library
  ! behaviour_get_behaviour_name
  function behaviour_get_behaviour_name(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_behaviour_name_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_behaviour_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_behaviour_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_behaviour_name_wrapper(lp, b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_behaviour_name
  ! behaviour_get_function_name
  function behaviour_get_function_name(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_function_name_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_function_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_function_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_function_name_wrapper(lp, b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_function_name
  ! behaviour_get_source
  function behaviour_get_source(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_source_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_source') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_source_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_source_wrapper(lp, b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_source
  ! behaviour_get_author
  function behaviour_get_author(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_author_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_author') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_author_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_author_wrapper(lp, b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_author
  ! behaviour_get_date
  function behaviour_get_date(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_date_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_date') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_date_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_date_wrapper(lp, b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_date
  ! behaviour_get_validator
  function behaviour_get_validator(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_validator_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_validator') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_validator_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_validator_wrapper(lp, b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_validator
  ! behaviour_get_build_id
  function behaviour_get_build_id(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_build_id_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_build_id') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_build_id_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_build_id_wrapper(lp, b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_build_id
  ! behaviour_get_hypothesis
  function behaviour_get_hypothesis(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_hypothesis_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_hypothesis') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_hypothesis_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_hypothesis_wrapper(lp, b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_hypothesis
  ! behaviour_get_tfel_version
  function behaviour_get_tfel_version(l,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_tfel_version_wrapper(l,b) bind(c,name = 'mgis_bv_behaviour_get_tfel_version') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_tfel_version_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    type(c_ptr) :: lp
    s = behaviour_get_tfel_version_wrapper(lp, b%ptr)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_tfel_version
  !
  function behaviour_get_gradients_size(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_gradients_size_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_gradients_size') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_gradients_size_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_gradients_size_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_gradients_size
  !
  function behaviour_get_thermodynamic_forces_size(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_thermodynamic_forces_size_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_thermodynamic_forces_size') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_thermodynamic_forces_size_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_thermodynamic_forces_size_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_thermodynamic_forces_size
  !
  function behaviour_get_number_of_parameters(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_number_of_parameters_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_number_of_parameters') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_number_of_parameters_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_number_of_parameters_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_number_of_parameters
  !
  function behaviour_get_parameter_name(l, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_parameter_name_wrapper(l, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_parameter_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_parameter_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    type(c_ptr) :: lp
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_parameter_name_wrapper(lp, b%ptr, nc)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_parameter_name
  !
  function behaviour_get_parameter_default_value(v, b, n) result(r)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_parameter_default_value_wrapper(v, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_parameter_default_value') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_double
         use mgis, only: mgis_status
         implicit none
         real(kind=c_double), intent(out) :: v
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function behaviour_get_parameter_default_value_wrapper
    end interface
    real(kind=8), intent(out) :: v
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: r
    r = behaviour_get_parameter_default_value_wrapper(&
         v, b%ptr, convert_fortran_string(n))
  end function behaviour_get_parameter_default_value
  !
  function behaviour_get_number_of_material_properties(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_number_of_material_properties_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_number_of_material_properties') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_number_of_material_properties_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_number_of_material_properties_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_number_of_material_properties
  !
  function behaviour_get_material_property_name(l, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_material_property_name_wrapper(l, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_material_property_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_material_property_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    type(c_ptr) :: lp
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_material_property_name_wrapper(lp, b%ptr, nc)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_material_property_name
  !
  function behaviour_get_material_property_type(t, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_material_property_type_wrapper(t, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_material_property_type') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer t
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_material_property_type_wrapper
    end interface
    integer, intent (out) :: t
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_material_property_type_wrapper(t, b%ptr, nc)
  end function behaviour_get_material_property_type
  !
  function behaviour_get_internal_state_variables_size(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_internal_state_variables_size_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_internal_state_variables_size') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_internal_state_variables_size_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_internal_state_variables_size_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_internal_state_variables_size
  !
  function behaviour_get_number_of_internal_state_variables(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_number_of_internal_state_variables_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_number_of_internal_state_variables') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_number_of_internal_state_variables_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_number_of_internal_state_variables_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_number_of_internal_state_variables
  !
  function behaviour_get_internal_state_variable_name(l, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_internal_state_variable_name_wrapper(l, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_internal_state_variable_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_internal_state_variable_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    type(c_ptr) :: lp
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_internal_state_variable_name_wrapper(lp, b%ptr, nc)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_internal_state_variable_name
  !
  function behaviour_get_internal_state_variable_type(t, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_internal_state_variable_type_wrapper(t, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_internal_state_variable_type') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer t
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_internal_state_variable_type_wrapper
    end interface
    integer, intent (out) :: t
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    integer(kind = c_size_t) :: nc
        if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_internal_state_variable_type_wrapper(t, b%ptr, nc)
  end function behaviour_get_internal_state_variable_type
  !
  function behaviour_get_internal_state_variable_type_by_name(t, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_internal_state_variable_type_by_name_wrapper(t, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_internal_state_variable_type_by_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         integer t
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function behaviour_get_internal_state_variable_type_by_name_wrapper
    end interface
    integer, intent (out) :: t
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    s = behaviour_get_internal_state_variable_type_by_name_wrapper(t, b%ptr, convert_fortran_string(n))
  end function behaviour_get_internal_state_variable_type_by_name
  !
  function behaviour_get_internal_state_variable_offset(o, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_internal_state_variable_offset_wrapper(o, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_internal_state_variable_offset') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: o
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_internal_state_variable_offset_wrapper
    end interface
    integer, intent (out) :: o
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    integer(kind=c_size_t) offset
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_internal_state_variable_offset_wrapper(offset, b%ptr, nc)
    o = offset + 1
  end function behaviour_get_internal_state_variable_offset
  !
  function behaviour_get_internal_state_variable_offset_by_name(o, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_internal_state_variable_offset_by_name_wrapper(o, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_internal_state_variable_offset_by_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: o
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function behaviour_get_internal_state_variable_offset_by_name_wrapper
    end interface
    integer, intent (out) :: o
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_size_t) offset
    s = behaviour_get_internal_state_variable_offset_by_name_wrapper( &
         offset, b%ptr, convert_fortran_string(n))
    o = offset+1
  end function behaviour_get_internal_state_variable_offset_by_name
  !
  function behaviour_get_number_of_external_state_variables(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_number_of_external_state_variables_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_number_of_external_state_variables') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_number_of_external_state_variables_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_number_of_external_state_variables_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_number_of_external_state_variables
  !
  function behaviour_get_external_state_variable_name(l, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_external_state_variable_name_wrapper(l, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_external_state_variable_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_external_state_variable_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    type(c_ptr) :: lp
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_external_state_variable_name_wrapper(lp, b%ptr, nc)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_external_state_variable_name
  !
  function behaviour_get_external_state_variable_type(t, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_external_state_variable_type_wrapper(t, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_external_state_variable_type') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer t
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_external_state_variable_type_wrapper
    end interface
    integer, intent (out) :: t
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_external_state_variable_type_wrapper(t, b%ptr, nc)
  end function behaviour_get_external_state_variable_type
  !
  function behaviour_get_external_state_variable_type_by_name(t, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_external_state_variable_type_by_name_wrapper(t, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_external_state_variable_type_by_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         integer t
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function behaviour_get_external_state_variable_type_by_name_wrapper
    end interface
    integer, intent (out) :: t
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    s = behaviour_get_external_state_variable_type_by_name_wrapper(t, b%ptr, convert_fortran_string(n))
  end function behaviour_get_external_state_variable_type_by_name
  !
  function behaviour_get_external_state_variable_offset(o, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_external_state_variable_offset_wrapper(o, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_external_state_variable_offset') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: o
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_external_state_variable_offset_wrapper
    end interface
    integer, intent (out) :: o
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    integer(kind=c_size_t) offset
    integer(kind = c_size_t) :: nc
        if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_external_state_variable_offset_wrapper(offset, b%ptr, nc)
    o = offset+1
  end function behaviour_get_external_state_variable_offset
  !
  function behaviour_get_external_state_variable_offset_by_name(o, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_external_state_variable_offset_by_name_wrapper(o, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_external_state_variable_offset_by_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: o
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function behaviour_get_external_state_variable_offset_by_name_wrapper
    end interface
    integer, intent (out) :: o
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_size_t) offset
    s = behaviour_get_external_state_variable_offset_by_name_wrapper( &
         offset, b%ptr, convert_fortran_string(n))
    o = offset+1
  end function behaviour_get_external_state_variable_offset_by_name
  !
  function behaviour_computes_stored_energy(v, b) result(s)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_computes_stored_energy_wrapper(v, b) &
            bind(c,name='mgis_bv_behaviour_computes_stored_energy') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int
         use mgis, only: mgis_status
         integer(kind=c_int), intent(out) :: v
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: s
       end function behaviour_computes_stored_energy_wrapper
    end interface
    logical, intent(out) :: v
    type(Behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_int) :: vc
    s = behaviour_computes_stored_energy_wrapper(vc, b%ptr)
    if( s % exit_status .eq. MGIS_SUCCESS) then
       if (vc .eq. 1) then
          v = .TRUE.
       else
          v = .FALSE.
       end if
    else
       v = .FALSE.     
    end if
  end function behaviour_computes_stored_energy
  !
  function behaviour_computes_dissipated_energy(v, b) result(s)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_computes_dissipated_energy_wrapper(v, b) &
            bind(c,name='mgis_bv_behaviour_computes_dissipated_energy') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int
         use mgis, only: mgis_status
         integer(kind=c_int), intent(out) :: v
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: s
       end function behaviour_computes_dissipated_energy_wrapper
    end interface
    logical, intent(out) :: v
    type(Behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_int) :: vc
    s = behaviour_computes_dissipated_energy_wrapper(vc, b%ptr)
    if( s % exit_status .eq. MGIS_SUCCESS) then
       if (vc .eq. 1) then
          v = .TRUE.
       else
          v = .FALSE.
       end if
    else
       v = .FALSE.     
    end if
  end function behaviour_computes_dissipated_energy
  !
  function behaviour_uses_final_state_as_initial_estimate(v, b) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_uses_final_state_wrapper(v, b) &
            bind(c,name='mgis_bv_behaviour_uses_final_state_as_initial_estimate') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int
         use mgis, only: mgis_status
         integer(kind=c_int), intent(out) :: v
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: s
       end function behaviour_uses_final_state_wrapper
    end interface
    logical, intent(out) :: v
    type(Behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_int) :: vc
    s = behaviour_uses_final_state_wrapper(vc, b%ptr)
    if( s % exit_status .eq. MGIS_SUCCESS) then
       if (vc .eq. 1) then
          v = .TRUE.
       else
          v = .FALSE.
       end if
    else
       v = .FALSE.
    end if
  end function behaviour_uses_final_state_as_initial_estimate
  !
  function behaviour_has_bounds(r, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_has_bounds_wrapper(r, b, n) &
            bind(c,name='mgis_bv_behaviour_has_bounds') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_int
         use mgis, only: mgis_status
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_has_bounds_wrapper
    end interface
    logical, intent(out) :: r
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_int) :: rc
    s = behaviour_has_bounds_wrapper( &
         rc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       r = rc .eq. 1
    else
       r = .false.
    end if
  end function behaviour_has_bounds
  !
  function behaviour_has_lower_bound(r, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_has_lower_bound_wrapper(r, b, n) &
            bind(c,name='mgis_bv_behaviour_has_lower_bound') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_int
         use mgis, only: mgis_status
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_has_lower_bound_wrapper
    end interface
    logical, intent(out) :: r
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_int) :: rc
    s = behaviour_has_lower_bound_wrapper( &
         rc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       r = rc .eq. 1
    else
       r = .false.
    end if
  end function behaviour_has_lower_bound
  !
  function behaviour_get_lower_bound(v, b, n) result(s)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_c_binding, only: c_long_double
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_lower_bound_wrapper(v, b, n) &
            bind(c,name='mgis_bv_behaviour_get_lower_bound') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_long_double
         use mgis, only: mgis_status
         real(kind=c_long_double), intent(out) :: v
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_get_lower_bound_wrapper
    end interface
    real(kind=8), intent(out) :: v
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    real(kind=c_long_double) :: vc
    s = behaviour_get_lower_bound_wrapper( &
         vc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       v = vc
    else
       v = ieee_value(v, ieee_quiet_nan)
    end if
  end function behaviour_get_lower_bound
  !
  function behaviour_has_upper_bound(r, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_has_upper_bound_wrapper(r, b, n) &
            bind(c,name='mgis_bv_behaviour_has_upper_bound') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_int
         use mgis, only: mgis_status
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_has_upper_bound_wrapper
    end interface
    logical, intent(out) :: r
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_int) :: rc
    s = behaviour_has_upper_bound_wrapper( &
         rc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       r = rc .eq. 1
    else
       r = .false.
    end if
  end function behaviour_has_upper_bound
  !
  function behaviour_get_upper_bound(v, b, n) result(s)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_c_binding, only: c_long_double
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_upper_bound_wrapper(v, b, n) &
            bind(c,name='mgis_bv_behaviour_get_upper_bound') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_long_double
         use mgis, only: mgis_status
         real(kind=c_long_double), intent(out) :: v
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_get_upper_bound_wrapper
    end interface
    real(kind=8), intent(out) :: v
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    real(kind=c_long_double) :: vc
    s = behaviour_get_upper_bound_wrapper( &
         vc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       v = vc
    else
       v = ieee_value(v, ieee_quiet_nan)
    end if
  end function behaviour_get_upper_bound
  !
  function behaviour_has_physical_bounds(r, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_has_physical_bounds_wrapper(r, b, n) &
            bind(c,name='mgis_bv_behaviour_has_physical_bounds') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_int
         use mgis, only: mgis_status
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_has_physical_bounds_wrapper
    end interface
    logical, intent(out) :: r
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_int) :: rc
    s = behaviour_has_physical_bounds_wrapper( &
         rc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       r = rc .eq. 1
    else
       r = .false.
    end if
  end function behaviour_has_physical_bounds
  !
  function behaviour_has_lower_physical_bound(r, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_has_lower_physical_bound_wrapper(r, b, n) &
            bind(c,name='mgis_bv_behaviour_has_lower_physical_bound') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_int
         use mgis, only: mgis_status
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_has_lower_physical_bound_wrapper
    end interface
    logical, intent(out) :: r
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_int) :: rc
    s = behaviour_has_lower_physical_bound_wrapper( &
         rc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       r = rc .eq. 1
    else
       r = .false.
    end if
  end function behaviour_has_lower_physical_bound
  !
  function behaviour_get_lower_physical_bound(v, b, n) result(s)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_c_binding, only: c_long_double
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_lower_physical_bound_wrapper(v, b, n) &
            bind(c,name='mgis_bv_behaviour_get_lower_physical_bound') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_long_double
         use mgis, only: mgis_status
         real(kind=c_long_double), intent(out) :: v
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_get_lower_physical_bound_wrapper
    end interface
    real(kind=8), intent(out) :: v
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    real(kind=c_long_double) :: vc
    s = behaviour_get_lower_physical_bound_wrapper( &
         vc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       v = vc
    else
       v = ieee_value(v, ieee_quiet_nan)
    end if
  end function behaviour_get_lower_physical_bound
  !
  function behaviour_has_upper_physical_bound(r, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_has_upper_physical_bound_wrapper(r, b, n) &
            bind(c,name='mgis_bv_behaviour_has_upper_physical_bound') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_int
         use mgis, only: mgis_status
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_has_upper_physical_bound_wrapper
    end interface
    logical, intent(out) :: r
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_int) :: rc
    s = behaviour_has_upper_physical_bound_wrapper( &
         rc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       r = rc .eq. 1
    else
       r = .false.
    end if
  end function behaviour_has_upper_physical_bound
  !
  function behaviour_get_upper_physical_bound(v, b, n) result(s)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_c_binding, only: c_long_double
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_upper_physical_bound_wrapper(v, b, n) &
            bind(c,name='mgis_bv_behaviour_get_upper_physical_bound') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_long_double
         use mgis, only: mgis_status
         real(kind=c_long_double), intent(out) :: v
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function behaviour_get_upper_physical_bound_wrapper
    end interface
    real(kind=8), intent(out) :: v
    type(Behaviour), intent(in) :: b
    character(len=*), intent(in) :: n
    type(mgis_status) :: s
    real(kind=c_long_double) :: vc
    s = behaviour_get_upper_physical_bound_wrapper( &
         vc, b%ptr , convert_fortran_string(n))
    if( s % exit_status .eq. MGIS_SUCCESS) then
       v = vc
    else
       v = ieee_value(v, ieee_quiet_nan)
    end if
  end function behaviour_get_upper_physical_bound
  !
  function behaviour_get_number_of_initialize_functions(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_number_of_initialize_functions_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_number_of_initialize_functions') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_number_of_initialize_functions_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_number_of_initialize_functions_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_number_of_initialize_functions
  !
  function behaviour_get_initialize_function_name(l, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_initialize_function_name_wrapper(l, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_initialize_function_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_initialize_function_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    type(c_ptr) :: lp
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_initialize_function_name_wrapper(lp, b%ptr, nc)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_initialize_function_name
  !
  function behaviour_get_initialize_function_inputs_size(n, b, f) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_initialize_function_inputs_size_wrapper(l, b, f) &
            bind(c,name = 'mgis_bv_behaviour_get_initialize_function_inputs_size') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: f
         type(mgis_status) :: r
       end function behaviour_get_initialize_function_inputs_size_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: f
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_initialize_function_inputs_size_wrapper( &
         ns, b%ptr, convert_fortran_string(f))
    n = ns
  end function behaviour_get_initialize_function_inputs_size
  !
  function behaviour_get_number_of_initialize_function_inputs(n, b, f) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_number_of_initialize_function_inputs_wrapper(l, b, f) &
            bind(c,name = 'mgis_bv_behaviour_get_number_of_initialize_function_inputs') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: f
         type(mgis_status) :: r
       end function behaviour_get_number_of_initialize_function_inputs_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: f
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_number_of_initialize_function_inputs_wrapper( &
         ns, b%ptr, convert_fortran_string(f))
    n = ns
  end function behaviour_get_number_of_initialize_function_inputs
  !
  function behaviour_get_initialize_function_input_name(l, b, f, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_initialize_function_input_name_wrapper(l, b, f, n) &
            bind(c,name = 'mgis_bv_behaviour_get_initialize_function_input_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: f
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_initialize_function_input_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: f
    integer, intent (in) :: n
    type(mgis_status) :: s
    type(c_ptr) :: lp
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_initialize_function_input_name_wrapper( &
         lp, b%ptr, convert_fortran_string(f), nc)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_initialize_function_input_name
  !
  function behaviour_get_initialize_function_input_type(t, b, f, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_initialize_function_input_type_wrapper(t, b, f, n) &
            bind(c,name = 'mgis_bv_behaviour_get_initialize_function_input_type') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer t
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: f
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_initialize_function_input_type_wrapper
    end interface
    integer, intent (out) :: t
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: f
    integer, intent (in) :: n
    type(mgis_status) :: s
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_initialize_function_input_type_wrapper( &
         t, b%ptr, convert_fortran_string(f), nc)
  end function behaviour_get_initialize_function_input_type
  !
  function behaviour_get_initialize_function_input_offset(o, b, f, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_initialize_function_input_offset_wrapper(o, b, f, n) &
            bind(c,name = 'mgis_bv_behaviour_get_initialize_function_input_offset') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: o
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: f
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_initialize_function_input_offset_wrapper
    end interface
    integer, intent (out) :: o
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: f
    integer, intent (in) :: n
    type(mgis_status) :: s
    integer(kind=c_size_t) offset
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_initialize_function_input_offset_wrapper( &
         offset, b%ptr, convert_fortran_string(f), nc)
    o = offset + 1
  end function behaviour_get_initialize_function_input_offset
  !
  function behaviour_get_number_of_post_processings(n,b) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_number_of_post_processings_wrapper(l,b) &
            bind(c,name = 'mgis_bv_behaviour_get_number_of_post_processings') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function behaviour_get_number_of_post_processings_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_number_of_post_processings_wrapper(ns, b%ptr)
    n = ns
  end function behaviour_get_number_of_post_processings
  !
  function behaviour_get_post_processing_name(l, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_post_processing_name_wrapper(l, b, n) &
            bind(c,name = 'mgis_bv_behaviour_get_post_processing_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_post_processing_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    integer, intent (in) :: n
    type(mgis_status) :: s
    type(c_ptr) :: lp
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_post_processing_name_wrapper(lp, b%ptr, nc)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_post_processing_name
  !
  function behaviour_get_post_processing_outputs_size(n, b, p) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_post_processing_outputs_size_wrapper(l, b, p) &
            bind(c,name = 'mgis_bv_behaviour_get_post_processing_outputs_size') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: p
         type(mgis_status) :: r
       end function behaviour_get_post_processing_outputs_size_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: p
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_post_processing_outputs_size_wrapper( &
         ns, b%ptr, convert_fortran_string(p))
    n = ns
  end function behaviour_get_post_processing_outputs_size
  !
  function behaviour_get_number_of_post_processing_outputs(n, b, p) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_get_number_of_post_processing_outputs_wrapper(l, b, p) &
            bind(c,name = 'mgis_bv_behaviour_get_number_of_post_processing_outputs') result(r)
         use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: p
         type(mgis_status) :: r
       end function behaviour_get_number_of_post_processing_outputs_wrapper
    end interface
    integer :: n
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: p
    type(mgis_status) :: s
    integer(kind=c_size_t) :: ns
    s = behaviour_get_number_of_post_processing_outputs_wrapper( &
         ns, b%ptr, convert_fortran_string(p))
    n = ns
  end function behaviour_get_number_of_post_processing_outputs
  !
  function behaviour_get_post_processing_output_name(l, b, p, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_get_post_processing_output_name_wrapper(l, b, p, n) &
            bind(c,name = 'mgis_bv_behaviour_get_post_processing_output_name') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: l
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: p
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_post_processing_output_name_wrapper
    end interface
    character(len=:), allocatable, intent(out) :: l
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: p
    integer, intent (in) :: n
    type(mgis_status) :: s
    type(c_ptr) :: lp
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_post_processing_output_name_wrapper( &
         lp, b%ptr, convert_fortran_string(p), nc)
    if (s % exit_status == MGIS_SUCCESS) then
       call convert_c_string_to(lp, l)
    else
       allocate(character(len=0)::l)
    end if
  end function behaviour_get_post_processing_output_name
  !
  function behaviour_get_post_processing_output_type(t, b, p, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_post_processing_output_type_wrapper(t, b, p, n) &
            bind(c,name = 'mgis_bv_behaviour_get_post_processing_output_type') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer t
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: p
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_post_processing_output_type_wrapper
    end interface
    integer, intent (out) :: t
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: p
    integer, intent (in) :: n
    type(mgis_status) :: s
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_post_processing_output_type_wrapper( &
         t, b%ptr, convert_fortran_string(p), nc)
  end function behaviour_get_post_processing_output_type
  !
  function behaviour_get_post_processing_output_offset(o, b, p, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function behaviour_get_post_processing_output_offset_wrapper(o, b, p, n) &
            bind(c,name = 'mgis_bv_behaviour_get_post_processing_output_offset') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: o
         type(c_ptr), intent(in), value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: p
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function behaviour_get_post_processing_output_offset_wrapper
    end interface
    integer, intent (out) :: o
    type(behaviour), intent(in) :: b
    character(len=*), intent(in) :: p
    integer, intent (in) :: n
    type(mgis_status) :: s
    integer(kind=c_size_t) offset
    integer(kind = c_size_t) :: nc
    if(.not. convert_to_c_index(nc, n)) then
       s = report_failure("invalid index")
       return
    end if
    s = behaviour_get_post_processing_output_offset_wrapper( &
         offset, b%ptr, convert_fortran_string(p), nc)
    o = offset + 1
  end function behaviour_get_post_processing_output_offset
  ! free behaviour
  function free_behaviour(ptr) result(r)
    use, intrinsic :: iso_c_binding, only: c_associated
    use mgis
    implicit none
    interface
       function free_behaviour_wrapper(ptr) bind(c, name='mgis_bv_free_behaviour') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis
         implicit none
         type(c_ptr), intent(inout) :: ptr
         type(mgis_status) :: r
       end function free_behaviour_wrapper
    end interface
    type(Behaviour), intent(inout) :: ptr
    type(mgis_status) :: r
    if (c_associated(ptr%ptr)) then
       r = free_behaviour_wrapper(ptr%ptr)
    else
       r = report_success()
    end if
  end function free_behaviour
  !
  function allocate_behaviour_data(d,b) result(s)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function allocate_behaviour_data_wrapper(d,b) bind(c,name = 'mgis_bv_allocate_behaviour_data') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: d
         type(c_ptr), intent(in), value :: b
         type(mgis_status) :: r
       end function allocate_behaviour_data_wrapper
    end interface
    type(BehaviourData), intent(out) :: d
    type(Behaviour), intent(in) :: b
    type(mgis_status) :: s
    s = allocate_behaviour_data_wrapper(d%ptr, b%ptr)
  end function allocate_behaviour_data
  !
  function behaviour_data_get_behaviour(b, d) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_data_get_behaviour_wrapper(b, d) &
            bind(c,name = 'mgis_bv_behaviour_data_get_behaviour') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: b
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function behaviour_data_get_behaviour_wrapper
    end interface
    type(Behaviour), intent(out) :: b
    type(BehaviourData), intent(in) :: d
    type(mgis_status) :: s
    s = behaviour_data_get_behaviour_wrapper(b%ptr, d%ptr)
  end function behaviour_data_get_behaviour
  !
  function behaviour_data_get_state_0(s0,d) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_data_get_state_0_wrapper(s0, d) &
            bind(c,name = 'mgis_bv_behaviour_data_get_state_0') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: s0
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function behaviour_data_get_state_0_wrapper
    end interface
    type(State), intent(out) :: s0
    type(BehaviourData), intent(in) :: d
    type(mgis_status) :: s
    s = behaviour_data_get_state_0_wrapper(s0%ptr, d%ptr)
  end function behaviour_data_get_state_0
  !
  function behaviour_data_get_state_1(s1,d) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_data_get_state_1_wrapper(s1, d) &
            bind(c,name = 'mgis_bv_behaviour_data_get_state_1') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: s1
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function behaviour_data_get_state_1_wrapper
    end interface
    type(State), intent(out) :: s1
    type(BehaviourData), intent(in) :: d
    type(mgis_status) :: s
    s = behaviour_data_get_state_1_wrapper(s1%ptr, d%ptr)
  end function behaviour_data_get_state_1
  !
  function behaviour_data_set_time_increment(d, dt) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_data_set_time_increment_wrapper(d, v) &
            bind(c,name = 'mgis_bv_behaviour_data_set_time_increment') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         real(kind=c_double), intent(in), value :: v
         type(mgis_status) :: r
       end function behaviour_data_set_time_increment_wrapper
    end interface
    type(BehaviourData), intent(in) :: d
    real(kind = 8) :: dt
    type(mgis_status) :: s
    s = behaviour_data_set_time_increment_wrapper(d%ptr, dt)
  end function behaviour_data_set_time_increment
  !
  function behaviour_data_get_time_step_scaling_factor(rdt, d) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_data_get_time_step_scaling_factor_wrapper(v, d) &
            bind(c,name = 'mgis_bv_behaviour_data_get_time_step_scaling_factor')&
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double
         use mgis, only: mgis_status
         implicit none
         real(kind=c_double), intent(out) :: v
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function behaviour_data_get_time_step_scaling_factor_wrapper
    end interface
    real(kind = 8) :: rdt
    type(BehaviourData), intent(in) :: d
    type(mgis_status) :: s
    s = behaviour_data_get_time_step_scaling_factor_wrapper(rdt, d%ptr)
  end function behaviour_data_get_time_step_scaling_factor
  !
  function behaviour_data_set_time_step_scaling_factor(d, rdt) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function behaviour_data_set_time_step_scaling_factor_wrapper(d, v) &
            bind(c,name = 'mgis_bv_behaviour_data_set_time_step_scaling_factor')&
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         real(kind=c_double), intent(in), value :: v
         type(mgis_status) :: r
       end function behaviour_data_set_time_step_scaling_factor_wrapper
    end interface
    type(BehaviourData), intent(in) :: d
    real(kind = 8) :: rdt
    type(mgis_status) :: s
    s = behaviour_data_set_time_step_scaling_factor_wrapper(d%ptr, rdt)
  end function behaviour_data_set_time_step_scaling_factor
  ! \brief return the transpose of the tangent operator
  function behaviour_data_get_tangent_operator(K, d) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer
    use mgis, only: mgis_status, MGIS_SUCCESS, report_failure
    implicit none
    interface
       function behaviour_data_get_tangent_operator_wrapper(K, d) &
            bind(c,name = 'mgis_bv_behaviour_data_get_tangent_operator')&
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: K
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function behaviour_data_get_tangent_operator_wrapper
    end interface
    real(kind=8), dimension(:,:), pointer, intent(out) :: K
    type(BehaviourData), intent(in) :: d
    type(mgis_status) :: s
    type(c_ptr) :: p
    type(Behaviour) :: b
    integer gs
    integer ths
    integer nK
    integer nb
    nullify(K)
    s = behaviour_data_get_behaviour(b, d)
    if( s%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    s = behaviour_get_gradients_size(gs, b)
    if( s%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    s = behaviour_get_thermodynamic_forces_size(ths, b)
    if( s%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    s = behaviour_get_tangent_operator_array_size(nK, b)
    if( s%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    s = behaviour_get_number_of_tangent_operator_blocks(nb, b)
    if( s%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    ! the blocks are stored one after the other: several blocks are not the
    ! ths x gs matrix, even when their sizes add up to ths * gs
    if (nb .gt. 1) then
       s = report_failure("behaviour_data_get_tangent_operator: " // &
            "the tangent operator is not made of a single block")
       return
    end if
    if (nK .ne. ths * gs) then
       s = report_failure("behaviour_data_get_tangent_operator: " // &
            "the tangent operator is not the derivative of the " // &
            "thermodynamic forces with respect to the gradients")
       return
    end if
    s = behaviour_data_get_tangent_operator_wrapper(p, d%ptr)
    if( s%exit_status .eq. MGIS_SUCCESS) then
       ! the blocks are stored row by row: the Fortran array, stored column
       ! by column, is the transpose of the tangent operator
       call c_f_pointer(p,K,[gs,ths])
    end if
  end function behaviour_data_get_tangent_operator
  ! \brief return the array of the tangent operator blocks, whatever their
  ! layout. On input, its first value holds the type of integration.
  function behaviour_data_get_tangent_operator_array(K, d) result(s)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function behaviour_data_get_tangent_operator_wrapper(K, d) &
            bind(c,name = 'mgis_bv_behaviour_data_get_tangent_operator')&
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: K
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function behaviour_data_get_tangent_operator_wrapper
    end interface
    real(kind=8), dimension(:), pointer, intent(out) :: K
    type(BehaviourData), intent(in) :: d
    type(mgis_status) :: s
    type(c_ptr) :: p
    type(Behaviour) :: b
    integer nK
    nullify(K)
    s = behaviour_data_get_behaviour(b, d)
    if( s%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    s = behaviour_get_tangent_operator_array_size(nK, b)
    if( s%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    s = behaviour_data_get_tangent_operator_wrapper(p, d%ptr)
    if( s%exit_status .eq. MGIS_SUCCESS) then
       ! the array holds at least one value, the type of integration
       call c_f_pointer(p,K,[max(nK,1)])
    end if
  end function behaviour_data_get_tangent_operator_array
  !
  function update_behaviour_data(d) result(r)
    use mgis
    implicit none
    interface
       function update_behaviour_data_wrapper(ptr) &
            bind(c, name='mgis_bv_update_behaviour_data') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis
         implicit none
         type(c_ptr), intent(in), value :: ptr
         type(mgis_status) :: r
       end function update_behaviour_data_wrapper
    end interface
    type(BehaviourData), intent(in) :: d
    type(mgis_status) :: r
    r = update_behaviour_data_wrapper(d%ptr)
  end function update_behaviour_data
  !
  function revert_behaviour_data(d) result(r)
    use mgis
    implicit none
    interface
       function revert_behaviour_data_wrapper(ptr) &
            bind(c, name='mgis_bv_revert_behaviour_data') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis
         implicit none
         type(c_ptr), intent(in), value :: ptr
         type(mgis_status) :: r
       end function revert_behaviour_data_wrapper
    end interface
    type(BehaviourData), intent(in) :: d
    type(mgis_status) :: r
    r = revert_behaviour_data_wrapper(d%ptr)
  end function revert_behaviour_data
  !
  function free_behaviour_data(ptr) result(r)
    use, intrinsic :: iso_c_binding, only: c_associated
    use mgis
    implicit none
    interface
       function free_behaviour_data_wrapper(ptr) bind(c, name='mgis_bv_free_behaviour_data') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis
         implicit none
         type(c_ptr), intent(inout) :: ptr
         type(mgis_status) :: r
       end function free_behaviour_data_wrapper
    end interface
    type(BehaviourData), intent(inout) :: ptr
    type(mgis_status) :: r
    if (c_associated(ptr%ptr)) then
       r = free_behaviour_data_wrapper(ptr%ptr)
    else
       r = report_success()
    end if
  end function free_behaviour_data
  ! \note the behaviour is the one of the state: it must not be freed
  function state_get_behaviour(b, s) result(r)
    use mgis, only: mgis_status
    implicit none
    interface
       function state_get_behaviour_wrapper(b, s) &
            bind(c,name = 'mgis_bv_state_get_behaviour') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: b
         type(c_ptr), intent(in), value :: s
         type(mgis_status) :: r
       end function state_get_behaviour_wrapper
    end interface
    type(Behaviour), intent(out) :: b
    type(State), intent(in) :: s
    type(mgis_status) :: r
    r = state_get_behaviour_wrapper(b%ptr, s%ptr)
  end function state_get_behaviour
  !
  function state_set_mass_density(s, v) result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function state_set_mass_density_wrapper(s, v) &
            bind(c,name = 'mgis_bv_state_set_mass_density') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         real(c_double), intent(in),value :: v
         type(mgis_status) :: r
       end function state_set_mass_density_wrapper
    end interface
    type(State), intent(in) :: s
    real(kind=8) :: v
    type(mgis_status) :: r
    r = state_set_mass_density_wrapper(s%ptr, v)
  end function state_set_mass_density
  !
  function state_set_gradient_by_name(s, n, v) result(r)
    use, intrinsic :: iso_c_binding, only: c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function state_set_gradient_by_name_wrapper(s, n, v) &
            bind(c,name = 'mgis_bv_state_set_gradient_by_name') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(c_ptr), intent(in),value :: v
         type(mgis_status) :: r
       end function state_set_gradient_by_name_wrapper
    end interface
    type(State), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(*), target :: v
    type(mgis_status) :: r
    r = state_set_gradient_by_name_wrapper( &
         s%ptr, convert_fortran_string(n), c_loc(v(1)))
  end function state_set_gradient_by_name
  ! \brief return a pointer to the values of the gradients
  ! \note the pointer refers to the values stored in the state
  function state_get_gradients(g, s) result(r)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer, c_size_t
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function state_get_gradient_by_offset_wrapper(v, s, o) &
            bind(c,name = 'mgis_bv_state_get_gradient_by_offset') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: v
         type(c_ptr), intent(in),value :: s
         integer(kind=c_size_t), intent(in), value :: o
         type(mgis_status) :: r
       end function state_get_gradient_by_offset_wrapper
    end interface
    real(kind=8), dimension(:), pointer, intent(out) :: g
    type(State), intent(in) :: s
    type(mgis_status) :: r
    type(Behaviour) :: b
    type(c_ptr) :: g_ptr
    integer :: n
    nullify(g)
    r = state_get_behaviour(b, s)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_gradients_size(n, b)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    ! the first gradient is at offset 0
    r = state_get_gradient_by_offset_wrapper(g_ptr, s%ptr, 0_c_size_t)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    call c_f_pointer(g_ptr, g, [n])
  end function state_get_gradients
  !
  function state_set_thermodynamic_force_by_name(s, n, v) result(r)
    use, intrinsic :: iso_c_binding, only: c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function state_set_thermodynamic_force_by_name_wrapper(s, n, v) &
            bind(c,name = 'mgis_bv_state_set_thermodynamic_force_by_name') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(c_ptr), intent(in),value :: v
         type(mgis_status) :: r
       end function state_set_thermodynamic_force_by_name_wrapper
    end interface
    type(State), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(*), target :: v
    type(mgis_status) :: r
    r = state_set_thermodynamic_force_by_name_wrapper( &
         s%ptr, convert_fortran_string(n), c_loc(v(1)))
  end function state_set_thermodynamic_force_by_name
  ! \brief return a pointer to the values of the thermodynamic forces
  ! \note the pointer refers to the values stored in the state
  function state_get_thermodynamic_forces(tf, s) result(r)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer, c_size_t
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function state_get_thermodynamic_force_by_offset_wrapper(v, s, o) &
            bind(c,name = 'mgis_bv_state_get_thermodynamic_force_by_offset') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: v
         type(c_ptr), intent(in),value :: s
         integer(kind=c_size_t), intent(in), value :: o
         type(mgis_status) :: r
       end function state_get_thermodynamic_force_by_offset_wrapper
    end interface
    real(kind=8), dimension(:), pointer, intent(out) :: tf
    type(State), intent(in) :: s
    type(mgis_status) :: r
    type(Behaviour) :: b
    type(c_ptr) :: tf_ptr
    integer :: n
    nullify(tf)
    r = state_get_behaviour(b, s)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_thermodynamic_forces_size(n, b)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    ! the first thermodynamic force is at offset 0
    r = state_get_thermodynamic_force_by_offset_wrapper(tf_ptr, s%ptr, 0_c_size_t)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    call c_f_pointer(tf_ptr, tf, [n])
  end function state_get_thermodynamic_forces
  !
  function state_set_material_property_by_name(s, n, v) result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function state_set_material_property_by_name_wrapper(s1, n, v) &
            bind(c,name = 'mgis_bv_state_set_material_property_by_name') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s1
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         real(kind=c_double), intent(in), value :: v
         type(mgis_status) :: r
       end function state_set_material_property_by_name_wrapper
    end interface
    type(State), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), intent(in) :: v
    type(mgis_status) :: r
    r = state_set_material_property_by_name_wrapper(&
         s%ptr, convert_fortran_string(n), v)
  end function state_set_material_property_by_name
  ! \note the C function returns a pointer to the variable, the
  !       fortran funtion returns the value
  function state_get_material_property_by_name(v, s, n) result(r)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function state_get_material_property_by_name_wrapper(v, s1, n) &
            bind(c,name = 'mgis_bv_state_get_material_property_by_name') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: v
         type(c_ptr), intent(in),value :: s1
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function state_get_material_property_by_name_wrapper
    end interface
    real(kind=8), intent(out) :: v
    type(State), intent(in) :: s
    character(len=*), intent(in) :: n
    type(mgis_status) :: r
    real(kind=8), pointer :: fptr
    type(c_ptr) :: p
    r = state_get_material_property_by_name_wrapper(&
         p, s%ptr, convert_fortran_string(n))
    if (r % exit_status == MGIS_SUCCESS) then
       call c_f_pointer(p,fptr)
       v = fptr
    else
       v = ieee_value(v, ieee_quiet_nan)
    endif
  end function state_get_material_property_by_name
  !
  function state_set_internal_state_variable_by_name(s, n, v) result(r)
    use, intrinsic :: iso_c_binding, only: c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function state_set_internal_state_variable_by_name_wrapper(s, n, v) &
            bind(c,name = 'mgis_bv_state_set_internal_state_variable_by_name') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(c_ptr), intent(in),value :: v
         type(mgis_status) :: r
       end function state_set_internal_state_variable_by_name_wrapper
    end interface
    type(State), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(*), target :: v
    type(mgis_status) :: r
    r = state_set_internal_state_variable_by_name_wrapper( &
         s%ptr, convert_fortran_string(n), c_loc(v(1)))
  end function state_set_internal_state_variable_by_name
  ! \note the C function returns a pointer to the variable, the
  !       fortran funtion returns the value
  function state_get_internal_state_variable_by_offset(v, s, o) result(r)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer, c_size_t
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function state_get_internal_state_variable_by_offset_wrapper(v, s1, o) &
            bind(c,name = 'mgis_bv_state_get_internal_state_variable_by_offset') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: v
         type(c_ptr), intent(in),value :: s1
         integer(kind=c_size_t), intent(in), value :: o
         type(mgis_status) :: r
       end function state_get_internal_state_variable_by_offset_wrapper
    end interface
    real(kind=8), intent(out) :: v
    type(State), intent(in) :: s
    integer, intent(in) :: o
    type(mgis_status) :: r
    real(kind=8), pointer :: fptr
    type(c_ptr) :: p
    integer(kind=c_size_t) offset
    if(.not. convert_to_c_index(offset, o)) then
       r = report_failure("invalid index")
       return
    end if
    r = state_get_internal_state_variable_by_offset_wrapper(&
         p, s%ptr, offset)
    if (r % exit_status == MGIS_SUCCESS) then
       call c_f_pointer(p,fptr)
       v = fptr
    else
       v = ieee_value(v, ieee_quiet_nan)
    endif
  end function state_get_internal_state_variable_by_offset
  !
  function state_get_internal_state_variables(isvs, s, b) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_f_pointer
    use mgis, only: mgis_status, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function state_get_internal_state_variables_wrapper(isvs_ptr, s) &
            bind(c,name = 'mgis_bv_state_get_internal_state_variables') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         type(c_ptr), intent(out) :: isvs_ptr
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function state_get_internal_state_variables_wrapper
    end interface
    real(kind=8), dimension(:), pointer, intent(out) :: isvs
    type(State), intent(in) :: s
    type(Behaviour), intent(in) :: b
    type(mgis_status) :: r
    type(c_ptr) isvs_ptr
    integer n
    nullify(isvs)
    r = state_get_internal_state_variables_wrapper(isvs_ptr, s %ptr)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_internal_state_variables_size(n, b)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    call c_f_pointer(isvs_ptr, isvs, [n])
  end function state_get_internal_state_variables
  !
  function state_set_scalar_external_state_variable_by_name(s, n, v) result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function state_set_scalar_external_state_variable_by_name_wrapper(s1, n, v) &
            bind(c,name = 'mgis_bv_state_set_scalar_external_state_variable_by_name') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s1
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         real(kind=c_double), intent(in), value :: v
         type(mgis_status) :: r
       end function state_set_scalar_external_state_variable_by_name_wrapper
    end interface
    type(State), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), intent(in) :: v
    type(mgis_status) :: r
    r = state_set_scalar_external_state_variable_by_name_wrapper(&
         s%ptr, convert_fortran_string(n), v)
  end function state_set_scalar_external_state_variable_by_name
  !
  function state_set_external_state_variable_by_name(s, n, v) result(r)
    use, intrinsic :: iso_c_binding, only: c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function state_set_external_state_variable_by_name_wrapper(s, n, v) &
            bind(c,name = 'mgis_bv_state_set_external_state_variable_by_name') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(c_ptr), intent(in),value :: v
         type(mgis_status) :: r
       end function state_set_external_state_variable_by_name_wrapper
    end interface
    type(State), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(*), target :: v
    type(mgis_status) :: r
    r = state_set_external_state_variable_by_name_wrapper( &
         s%ptr, convert_fortran_string(n), c_loc(v(1)))
  end function state_set_external_state_variable_by_name
  ! \note the C function returns a pointer to the variable, the
  !       fortran funtion returns the value. The variable must have
  !       one value: state_get_external_state_variable_values_by_name
  !       gives access to the values of a variable of any type.
  function state_get_external_state_variable_by_name(v, s, n) result(r)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    implicit none
    interface
       function state_get_external_state_variable_by_name_wrapper(v, s1, n) &
            bind(c,name = 'mgis_bv_state_get_external_state_variable_by_name') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: v
         type(c_ptr), intent(in),value :: s1
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function state_get_external_state_variable_by_name_wrapper
    end interface
    real(kind=8), intent(out) :: v
    type(State), intent(in) :: s
    character(len=*), intent(in) :: n
    type(mgis_status) :: r
    real(kind=8), pointer :: fptr
    type(c_ptr) :: p
    type(Behaviour) :: b
    character(len=:), allocatable :: h
    integer :: t
    integer :: vs
    v = ieee_value(v, ieee_quiet_nan)
    r = state_get_behaviour(b, s)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_hypothesis(h, b)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_external_state_variable_type_by_name(t, b, n)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = get_variable_size(vs, h, t)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    if (vs .ne. 1) then
       r = report_failure("state_get_external_state_variable_by_name: " // &
            "external state variable '" // trim(n) // "' is not a scalar")
       return
    end if
    r = state_get_external_state_variable_by_name_wrapper(&
         p, s%ptr, convert_fortran_string(n))
    if (r % exit_status == MGIS_SUCCESS) then
       call c_f_pointer(p,fptr)
       v = fptr
    endif
  end function state_get_external_state_variable_by_name
  ! \brief return a pointer to the values of an external state variable
  ! \note the pointer refers to the values stored in the state
  function state_get_external_state_variable_values_by_name(v, s, n) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function state_get_external_state_variable_by_name_wrapper(v, s1, n) &
            bind(c,name = 'mgis_bv_state_get_external_state_variable_by_name') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: v
         type(c_ptr), intent(in),value :: s1
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function state_get_external_state_variable_by_name_wrapper
    end interface
    real(kind=8), dimension(:), pointer, intent(out) :: v
    type(State), intent(in) :: s
    character(len=*), intent(in) :: n
    type(mgis_status) :: r
    type(c_ptr) :: p
    type(Behaviour) :: b
    character(len=:), allocatable :: h
    integer :: t
    integer :: vs
    nullify(v)
    r = state_get_behaviour(b, s)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_hypothesis(h, b)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_external_state_variable_type_by_name(t, b, n)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = get_variable_size(vs, h, t)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = state_get_external_state_variable_by_name_wrapper(&
         p, s%ptr, convert_fortran_string(n))
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    call c_f_pointer(p, v, [vs])
  end function state_get_external_state_variable_values_by_name
  !
  ! \note the initializer stores the address of the array, not its
  !       values: the actual argument must be contiguous, have the target
  !       or pointer attribute, hold n values and outlive the material
  !       data manager created with this initializer. A non contiguous
  !       array section would be passed as a temporary copy, which no
  !       longer exists when this function returns.
  function msm_initializer_bind_gradients(st,a,n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function msm_initializer_bind_gradients_wrapper(stc,ac,nc) &
            bind(c,name = 'mgis_bv_material_state_manager_initializer_bind_gradients') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: stc
         type(c_ptr), intent(in), value :: ac
         integer(kind=c_size_t), intent(in), value :: nc
         type(mgis_status) :: r
       end function msm_initializer_bind_gradients_wrapper
    end interface
    type(MaterialStateManagerInitializer), intent(in) :: st
    real(kind=8), dimension(*), target :: a
    integer, intent(in) :: n
    type(mgis_status) :: s
    type(c_ptr) a_ptr
    integer(kind=c_size_t) nc
    nc=n
    a_ptr = c_loc(a)
    s = msm_initializer_bind_gradients_wrapper(st%ptr,a_ptr,nc)
  end function msm_initializer_bind_gradients
  ! \note the initializer stores the address of the array, not its
  !       values: the actual argument must be contiguous, have the target
  !       or pointer attribute, hold n values and outlive the material
  !       data manager created with this initializer. A non contiguous
  !       array section would be passed as a temporary copy, which no
  !       longer exists when this function returns.
  function msm_initializer_bind_thermodynamic_forces(st,a,n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function msm_initializer_bind_thermodynamic_forces_wrapper(stc,ac,nc) &
            bind(c,name = 'mgis_bv_material_state_manager_initializer_bind_thermodynamic_forces') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: stc
         type(c_ptr), intent(in), value :: ac
         integer(kind=c_size_t), intent(in), value :: nc
         type(mgis_status) :: r
       end function msm_initializer_bind_thermodynamic_forces_wrapper
    end interface
    type(MaterialStateManagerInitializer), intent(in) :: st
    real(kind=8), dimension(*), target :: a
    integer, intent(in) :: n
    type(mgis_status) :: s
    type(c_ptr) a_ptr
    integer(kind=c_size_t) nc
    nc=n
    a_ptr = c_loc(a)
    s = msm_initializer_bind_thermodynamic_forces_wrapper(st%ptr,a_ptr,nc)
  end function msm_initializer_bind_thermodynamic_forces
  ! \note the initializer stores the address of the array, not its
  !       values: the actual argument must be contiguous, have the target
  !       or pointer attribute, hold n values and outlive the material
  !       data manager created with this initializer. A non contiguous
  !       array section would be passed as a temporary copy, which no
  !       longer exists when this function returns.
  function msm_initializer_bind_internal_state_variables(st,a,n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function msm_initializer_bind_internal_state_variables_wrapper(stc,ac,nc) &
            bind(c,name = 'mgis_bv_material_state_manager_initializer_bind_internal_state_variables') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: stc
         type(c_ptr), intent(in), value :: ac
         integer(kind=c_size_t), intent(in), value :: nc
         type(mgis_status) :: r
       end function msm_initializer_bind_internal_state_variables_wrapper
    end interface
    type(MaterialStateManagerInitializer), intent(in) :: st
    real(kind=8), dimension(*), target :: a
    integer, intent(in) :: n
    type(mgis_status) :: s
    type(c_ptr) a_ptr
    integer(kind=c_size_t) nc
    nc=n
    a_ptr = c_loc(a)
    s = msm_initializer_bind_internal_state_variables_wrapper(st%ptr,a_ptr,nc)
  end function msm_initializer_bind_internal_state_variables
  ! \note the initializer stores the address of the array, not its
  !       values: the actual argument must be contiguous, have the target
  !       or pointer attribute, hold n values and outlive the material
  !       data manager created with this initializer. A non contiguous
  !       array section would be passed as a temporary copy, which no
  !       longer exists when this function returns.
  function msm_initializer_bind_stored_energies(st,a,n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function msm_initializer_bind_stored_energies_wrapper(stc,ac,nc) &
            bind(c,name = 'mgis_bv_material_state_manager_initializer_bind_stored_energies') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: stc
         type(c_ptr), intent(in), value :: ac
         integer(kind=c_size_t), intent(in), value :: nc
         type(mgis_status) :: r
       end function msm_initializer_bind_stored_energies_wrapper
    end interface
    type(MaterialStateManagerInitializer), intent(in) :: st
    real(kind=8), dimension(*), target :: a
    integer, intent(in) :: n
    type(mgis_status) :: s
    type(c_ptr) a_ptr
    integer(kind=c_size_t) nc
    nc=n
    a_ptr = c_loc(a)
    s = msm_initializer_bind_stored_energies_wrapper(st%ptr,a_ptr,nc)
  end function msm_initializer_bind_stored_energies
  ! \note the initializer stores the address of the array, not its
  !       values: the actual argument must be contiguous, have the target
  !       or pointer attribute, hold n values and outlive the material
  !       data manager created with this initializer. A non contiguous
  !       array section would be passed as a temporary copy, which no
  !       longer exists when this function returns.
  function msm_initializer_bind_dissipated_energies(st,a,n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function msm_initializer_bind_dissipated_energies_wrapper(stc,ac,nc) &
            bind(c,name = 'mgis_bv_material_state_manager_initializer_bind_dissipated_energies') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: stc
         type(c_ptr), intent(in), value :: ac
         integer(kind=c_size_t), intent(in), value :: nc
         type(mgis_status) :: r
       end function msm_initializer_bind_dissipated_energies_wrapper
    end interface
    type(MaterialStateManagerInitializer), intent(in) :: st
    real(kind=8), dimension(*), target :: a
    integer, intent(in) :: n
    type(mgis_status) :: s
    type(c_ptr) a_ptr
    integer(kind=c_size_t) nc
    nc=n
    a_ptr = c_loc(a)
    s = msm_initializer_bind_dissipated_energies_wrapper(st%ptr,a_ptr,nc)
  end function msm_initializer_bind_dissipated_energies
  !
  function create_material_data_manager_initializer(d) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function create_material_data_manager_initializer_wrapper(d) &
            bind(c,name = 'mgis_bv_create_material_data_manager_initializer') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: d
         type(mgis_status) :: r
       end function create_material_data_manager_initializer_wrapper
    end interface
    type(MaterialDataManagerInitializer), intent(out) :: d
    type(mgis_status) :: s
    s = create_material_data_manager_initializer_wrapper(d%ptr)
  end function create_material_data_manager_initializer
  !
  function material_data_manager_initializer_get_state_0_initializer(s0,d) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function mdm_initializer_get_state_0_initializer_wrapper(s0c,dc) &
            bind(c,name = 'mgis_bv_material_data_manager_initializer_get_state_0_initializer') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: s0c
         type(c_ptr), intent(in), value :: dc
         type(mgis_status) :: r
       end function mdm_initializer_get_state_0_initializer_wrapper
    end interface
    type(MaterialDataManagerInitializer), intent(in) :: d
    type(MaterialStateManagerInitializer), intent(out) :: s0
    type(mgis_status) :: s
    s = mdm_initializer_get_state_0_initializer_wrapper(s0%ptr, d%ptr)
  end function material_data_manager_initializer_get_state_0_initializer
  !
  function material_data_manager_initializer_get_state_1_initializer(s1,d) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function mdm_initializer_get_state_1_initializer_wrapper(s1c,dc) &
            bind(c,name = 'mgis_bv_material_data_manager_initializer_get_state_1_initializer') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: s1c
         type(c_ptr), intent(in), value :: dc
         type(mgis_status) :: r
       end function mdm_initializer_get_state_1_initializer_wrapper
    end interface
    type(MaterialDataManagerInitializer), intent(in) :: d
    type(MaterialStateManagerInitializer), intent(out) :: s1
    type(mgis_status) :: s
    s = mdm_initializer_get_state_1_initializer_wrapper(s1%ptr, d%ptr)
  end function material_data_manager_initializer_get_state_1_initializer 
  ! \note the initializer stores the address of the array, not its
  !       values: the actual argument must be contiguous, have the target
  !       or pointer attribute, hold n values and outlive the material
  !       data manager created with this initializer. A non contiguous
  !       array section would be passed as a temporary copy, which no
  !       longer exists when this function returns.
  function material_data_manager_initializer_bind_tangent_operator(d,K,n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function material_data_manager_initializer_bind_tangent_operator_wrapper(d,K,s) &
            bind(c,name = 'mgis_bv_material_data_manager_initializer_bind_tangent_operator') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         type(c_ptr), intent(in), value :: K
         integer(kind=c_size_t), intent(in), value :: s
         type(mgis_status) :: r
       end function material_data_manager_initializer_bind_tangent_operator_wrapper
    end interface
    type(MaterialDataManagerInitializer), intent(in) :: d
    real(kind=8), dimension(*), target :: K
    integer, intent(in) :: n
    type(mgis_status) :: s
    type(c_ptr) K_ptr
    integer(kind=c_size_t) nc
    nc=n
    K_ptr = c_loc(K)
    s = material_data_manager_initializer_bind_tangent_operator_wrapper(d%ptr,K_ptr,nc)
  end function material_data_manager_initializer_bind_tangent_operator
  ! \note the initializer stores the address of the array, not its
  !       values: the actual argument must be contiguous, have the target
  !       or pointer attribute, hold n values and outlive the material
  !       data manager created with this initializer. A non contiguous
  !       array section would be passed as a temporary copy, which no
  !       longer exists when this function returns.
  function material_data_manager_initializer_bind_speed_of_sound(d,p,n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_loc
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function material_data_manager_initializer_bind_speed_of_sound_wrapper(d,p,s) &
            bind(c,name = 'mgis_bv_material_data_manager_initializer_bind_speed_of_sound') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         type(c_ptr), intent(in), value :: p
         integer(kind=c_size_t), intent(in), value :: s
         type(mgis_status) :: r
       end function material_data_manager_initializer_bind_speed_of_sound_wrapper
    end interface
    type(MaterialDataManagerInitializer), intent(in) :: d
    real(kind=8), dimension(*), target :: p
    integer, intent(in) :: n
    type(mgis_status) :: s
    type(c_ptr) p_ptr
    integer(kind=c_size_t) nc
    nc=n
    p_ptr = c_loc(p)
    s = material_data_manager_initializer_bind_speed_of_sound_wrapper(d%ptr,p_ptr,nc)
  end function material_data_manager_initializer_bind_speed_of_sound
  !
  function free_material_data_manager_initializer(ptr) result(r)
    use, intrinsic :: iso_c_binding, only: c_associated
    use mgis
    implicit none
    interface
       function free_material_data_manager_initializer_wrapper(ptr) &
            bind(c, name='mgis_bv_free_material_data_manager_initializer') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis
         implicit none
         type(c_ptr), intent(inout) :: ptr
         type(mgis_status) :: r
       end function free_material_data_manager_initializer_wrapper
    end interface
    type(MaterialDataManagerInitializer), intent(inout) :: ptr
    type(mgis_status) :: r
    if (c_associated(ptr%ptr)) then
       r = free_material_data_manager_initializer_wrapper(ptr%ptr)
    else
       r = report_success()
    end if
  end function free_material_data_manager_initializer
  !
  function create_behaviour_integration_options(o) result(s)
   use mgis_fortran_utilities
   use mgis, only: mgis_status, report_failure
   implicit none
   interface
      function create_behaviour_integration_options_wrapper(ptr) &
           bind(c,name = 'mgis_bv_create_behaviour_integration_options') &
           result(r)
        use, intrinsic :: iso_c_binding, only: c_ptr
        use mgis, only: mgis_status
        implicit none
        type(c_ptr), intent(out) :: ptr
        type(mgis_status) :: r
      end function create_behaviour_integration_options_wrapper
   end interface
   type(BehaviourIntegrationOptions), intent(out) :: o
   type(mgis_status) :: s
   s = create_behaviour_integration_options_wrapper(o%ptr)
  end function create_behaviour_integration_options
  !
  function behaviour_integration_options_set_speed_of_sound_flag(o, ss) result(s)
   use, intrinsic :: iso_c_binding, only: c_int
   use mgis_fortran_utilities
   use mgis, only: mgis_status, report_failure
   implicit none
   interface
      function bin_opts_set_speed_of_sound_flag_wrapper(o, ss) &
           bind(c,name = 'mgis_bv_behaviour_integration_options_set_speed_of_sound_flag') &
           result(r)
        use, intrinsic :: iso_c_binding, only: c_ptr, c_int
        use mgis, only: mgis_status
        implicit none
        type(c_ptr), intent(in), value :: o
        integer(kind=c_int), intent(in),value :: ss
        type(mgis_status) :: r
      end function bin_opts_set_speed_of_sound_flag_wrapper
   end interface
   type(BehaviourIntegrationOptions), intent(in) :: o
   integer(kind=c_int), intent(in) :: ss
   type(mgis_status) :: s
   s = bin_opts_set_speed_of_sound_flag_wrapper(o%ptr,ss)
  end function behaviour_integration_options_set_speed_of_sound_flag
  !
  function behaviour_integration_options_set_initial_estimate_flag(o, f) result(s)
   use, intrinsic :: iso_c_binding, only: c_int
   use mgis_fortran_utilities
   use mgis, only: mgis_status, report_failure
   implicit none
   interface
      function bin_opts_set_initial_estimate_flag_wrapper(o, f) &
           bind(c,name = 'mgis_bv_behaviour_integration_options_set_initial_estimate_flag') &
           result(r)
        use, intrinsic :: iso_c_binding, only: c_ptr, c_int
        use mgis, only: mgis_status
        implicit none
        type(c_ptr), intent(in), value :: o
        integer(kind=c_int), intent(in),value :: f
        type(mgis_status) :: r
      end function bin_opts_set_initial_estimate_flag_wrapper
   end interface
   type(BehaviourIntegrationOptions), intent(in) :: o
   integer(kind=c_int), intent(in) :: f
   type(mgis_status) :: s
   s = bin_opts_set_initial_estimate_flag_wrapper(o%ptr,f)
  end function behaviour_integration_options_set_initial_estimate_flag
  !
  function behaviour_integration_options_set_integration_type(o, ss) result(s)
   use, intrinsic :: iso_c_binding, only: c_int
   use mgis_fortran_utilities
   use mgis, only: mgis_status, report_failure
   implicit none
   interface
      function bin_opts_set_integration_type_wrapper(o, ss) &
           bind(c,name = 'mgis_bv_behaviour_integration_options_set_integration_type') &
           result(r)
        use, intrinsic :: iso_c_binding, only: c_ptr, c_int
        use mgis, only: mgis_status
        implicit none
        type(c_ptr), intent(in), value :: o
        integer(kind=c_int), intent(in),value :: ss
        type(mgis_status) :: r
      end function bin_opts_set_integration_type_wrapper
   end interface
   type(BehaviourIntegrationOptions), intent(in) :: o
   integer(kind=c_int), intent(in) :: ss
   type(mgis_status) :: s
   s = bin_opts_set_integration_type_wrapper(o%ptr,ss)
  end function behaviour_integration_options_set_integration_type
  !
  function free_behaviour_integration_options(ptr) result(r)
   use, intrinsic :: iso_c_binding, only: c_associated
   use mgis
   implicit none
   interface
      function free_behaviour_integration_options_wrapper(ptr) &
           bind(c, name='mgis_bv_free_behaviour_integration_options') result(r)
        use, intrinsic :: iso_c_binding, only: c_ptr
        use mgis
        implicit none
        type(c_ptr), intent(inout) :: ptr
        type(mgis_status) :: r
      end function free_behaviour_integration_options_wrapper
   end interface
   type(BehaviourIntegrationOptions), intent(inout) :: ptr
   type(mgis_status) :: r
   if (c_associated(ptr%ptr)) then
      r = free_behaviour_integration_options_wrapper(ptr%ptr)
   else
      r = report_success()
   end if
  end function free_behaviour_integration_options
  !
  function create_material_data_manager(d, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function create_material_data_manager_wrapper(d, b, n) &
            bind(c,name = 'mgis_bv_create_material_data_manager') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: d
         type(c_ptr), intent(in), value :: b
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function create_material_data_manager_wrapper
    end interface
    type(MaterialDataManager), intent(out) :: d
    type(Behaviour), intent(in) :: b
    integer, intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_size_t) nc
    if (n.lt.1) then
       s = report_failure('invalid number of integration points')
       return
    end if
    nc = n
    s = create_material_data_manager_wrapper(d%ptr, b%ptr, nc)
  end function create_material_data_manager
  !
  function create_material_data_manager_with_initializer(d, b, i, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function create_material_data_manager_with_initializer_wrapper(d, b, n, i) &
            bind(c,name = 'mgis_bv_create_material_data_manager_with_initializer') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: d
         type(c_ptr), intent(in), value :: b
         type(c_ptr), intent(in), value :: i
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function create_material_data_manager_with_initializer_wrapper
    end interface
    type(MaterialDataManager), intent(out) :: d
    type(Behaviour), intent(in) :: b
    type(MaterialDataManagerInitializer), intent(in) :: i
    integer, intent(in) :: n
    type(mgis_status) :: s
    integer(kind=c_size_t) nc
    if (n.lt.1) then
       s = report_failure('invalid number of integration points')
       return
    end if
    nc = n
    s = create_material_data_manager_with_initializer_wrapper(d%ptr, b%ptr, nc, i%ptr)
  end function create_material_data_manager_with_initializer
  !
  function material_data_manager_set_thread_safe(d, b) result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis, only: mgis_status
    implicit none
    interface
       function material_data_manager_set_thread_safe_wrapper(d, b) &
            bind(c,name = 'mgis_bv_material_data_manager_set_thread_safe') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         integer(kind=c_size_t), intent(in), value :: b
         type(mgis_status) :: r
       end function material_data_manager_set_thread_safe_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    integer(kind=c_size_t), intent(in) :: b
    type(mgis_status) :: r
    r = material_data_manager_set_thread_safe_wrapper(d%ptr, b)
  end function material_data_manager_set_thread_safe
  !
  function material_data_manager_allocate_array_of_tangent_operator_blocks(d) result(r)
    use mgis, only: mgis_status
    implicit none
    interface
       function mdm_allocate_array_of_tangent_operator_blocks_wrapper(d) &
            bind(c,name = 'mgis_bv_material_data_manager_allocate_array_of_tangent_operator_blocks') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function mdm_allocate_array_of_tangent_operator_blocks_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    type(mgis_status) :: r
    r = mdm_allocate_array_of_tangent_operator_blocks_wrapper(d%ptr)
  end function material_data_manager_allocate_array_of_tangent_operator_blocks
  ! \note the material data manager stores the address of the array,
  !       not its values: the actual argument must be contiguous, have
  !       the target or pointer attribute, hold n values and remain
  !       valid until the array is released or the manager is freed. A
  !       non contiguous array section would be passed as a temporary
  !       copy, which no longer exists when this function returns.
  function material_data_manager_use_array_of_tangent_operator_blocks(d, p , n) result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_loc
    use mgis, only: mgis_status
    implicit none
    interface
       function mdm_use_array_of_tangent_operator_blocks_wrapper(d, p, n) &
            bind(c,name = 'mgis_bv_material_data_manager_use_external_array_of_tangent_operator_blocks') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         type(c_ptr), intent(in), value :: p
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function mdm_use_array_of_tangent_operator_blocks_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    real(kind=8), dimension(*), target :: p
    integer, intent(in) :: n
    type(mgis_status) :: r
    type(c_ptr) p_ptr
    integer(kind=c_size_t) nc
    nc=n
    p_ptr = c_loc(p)
    r = mdm_use_array_of_tangent_operator_blocks_wrapper(d%ptr, p_ptr, nc)
  end function material_data_manager_use_array_of_tangent_operator_blocks
  !
  function material_data_manager_release_array_of_tangent_operator_blocks(d) result(r)
    use mgis, only: mgis_status
    implicit none
    interface
       function mdm_release_array_of_tangent_operator_blocks_wrapper(d) &
            bind(c,name = 'mgis_bv_material_data_manager_release_array_of_tangent_operator_blocks') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function mdm_release_array_of_tangent_operator_blocks_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    type(mgis_status) :: r
    r = mdm_release_array_of_tangent_operator_blocks_wrapper(d%ptr)
  end function material_data_manager_release_array_of_tangent_operator_blocks
  !
  function material_data_manager_allocate_array_of_speed_of_sounds(d) result(r)
    use mgis, only: mgis_status
    implicit none
    interface
       function mdm_allocate_array_of_speed_of_sounds_wrapper(d) &
            bind(c,name = 'mgis_bv_material_data_manager_allocate_array_of_speed_of_sounds') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function mdm_allocate_array_of_speed_of_sounds_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    type(mgis_status) :: r
    r = mdm_allocate_array_of_speed_of_sounds_wrapper(d%ptr)
  end function material_data_manager_allocate_array_of_speed_of_sounds
  ! \note the material data manager stores the address of the array,
  !       not its values: the actual argument must be contiguous, have
  !       the target or pointer attribute, hold n values and remain
  !       valid until the array is released or the manager is freed. A
  !       non contiguous array section would be passed as a temporary
  !       copy, which no longer exists when this function returns.
  function material_data_manager_use_array_of_speed_of_sounds(d, p , n) result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_loc
    use mgis, only: mgis_status
    implicit none
    interface
       function mdm_use_array_of_speed_of_sounds_wrapper(d, p, n) &
            bind(c,name = 'mgis_bv_material_data_manager_use_external_array_of_speed_of_sounds') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         type(c_ptr), intent(in), value :: p
         integer(kind=c_size_t), intent(in), value :: n
         type(mgis_status) :: r
       end function mdm_use_array_of_speed_of_sounds_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    real(kind=8), dimension(*), target :: p
    integer, intent(in) :: n
    type(mgis_status) :: r
    type(c_ptr) p_ptr
    integer(kind=c_size_t) nc
    nc=n
    p_ptr = c_loc(p)
    r = mdm_use_array_of_speed_of_sounds_wrapper(d%ptr, p_ptr, nc)
  end function material_data_manager_use_array_of_speed_of_sounds
  !
  function material_data_manager_release_array_of_speed_of_sounds(d) result(r)
    use mgis, only: mgis_status
    implicit none
    interface
       function mdm_release_array_of_speed_of_sounds_wrapper(d) &
            bind(c,name = 'mgis_bv_material_data_manager_release_array_of_speed_of_sounds') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function mdm_release_array_of_speed_of_sounds_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    type(mgis_status) :: r
    r = mdm_release_array_of_speed_of_sounds_wrapper(d%ptr)
  end function material_data_manager_release_array_of_speed_of_sounds
  !
  function material_data_manager_get_state_0(s0,d) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function material_data_manager_get_state_0_wrapper(s0, d) &
            bind(c,name = 'mgis_bv_material_data_manager_get_state_0') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: s0
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function material_data_manager_get_state_0_wrapper
    end interface
    type(MaterialStateManager), intent(out) :: s0
    type(MaterialDataManager), intent(in) :: d
    type(mgis_status) :: s
    s = material_data_manager_get_state_0_wrapper(s0%ptr, d%ptr)
  end function material_data_manager_get_state_0
  !
  function material_data_manager_get_state_1(s1,d) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function material_data_manager_get_state_1_wrapper(s1, d) &
            bind(c,name = 'mgis_bv_material_data_manager_get_state_1') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: s1
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function material_data_manager_get_state_1_wrapper
    end interface
    type(MaterialStateManager), intent(out) :: s1
    type(MaterialDataManager), intent(in) :: d
    type(mgis_status) :: s
    s = material_data_manager_get_state_1_wrapper(s1%ptr, d%ptr)
  end function material_data_manager_get_state_1
  !
  function material_data_manager_get_time_step_scaling_factor(rdt, d) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function material_data_manager_get_time_step_scaling_factor_wrapper(v, d) &
            bind(c,name = 'mgis_bv_material_data_manager_get_time_step_scaling_factor')&
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double
         use mgis, only: mgis_status
         implicit none
         real(kind=c_double), intent(out) :: v
         type(c_ptr), intent(in), value :: d
         type(mgis_status) :: r
       end function material_data_manager_get_time_step_scaling_factor_wrapper
    end interface
    real(kind = 8) :: rdt
    type(MaterialDataManager), intent(in) :: d
    type(mgis_status) :: s
    s = material_data_manager_get_time_step_scaling_factor_wrapper(rdt, d%ptr)
  end function material_data_manager_get_time_step_scaling_factor
  !
  function material_data_manager_set_time_step_scaling_factor(d, rdt) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function material_data_manager_set_time_step_scaling_factor_wrapper(d, v) &
            bind(c,name = 'mgis_bv_material_data_manager_set_time_step_scaling_factor')&
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in), value :: d
         real(kind=c_double), intent(in), value :: v
         type(mgis_status) :: r
       end function material_data_manager_set_time_step_scaling_factor_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    real(kind = 8) :: rdt
    type(mgis_status) :: s
    s = material_data_manager_set_time_step_scaling_factor_wrapper(d%ptr, rdt)
  end function material_data_manager_set_time_step_scaling_factor
  ! \note the behaviour is the one of the state manager: it must not be freed
  function material_state_manager_get_behaviour(b, s) result(r)
    use mgis, only: mgis_status
    implicit none
    interface
       function material_state_manager_get_behaviour_wrapper(b, s) &
            bind(c,name = 'mgis_bv_material_state_manager_get_behaviour') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: b
         type(c_ptr), intent(in), value :: s
         type(mgis_status) :: r
       end function material_state_manager_get_behaviour_wrapper
    end interface
    type(Behaviour), intent(out) :: b
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    r = material_state_manager_get_behaviour_wrapper(b%ptr, s%ptr)
  end function material_state_manager_get_behaviour
  !
  function material_state_manager_get_number_of_integration_points(n, s) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis, only: mgis_status, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_get_number_of_integration_points_wrapper(nig, s) &
            bind(c,name = 'mgis_bv_material_state_manager_get_number_of_integration_points') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         integer(kind=c_size_t), intent(out) :: nig
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function msm_get_number_of_integration_points_wrapper
    end interface
    integer, intent(out) :: n
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    integer(kind=c_size_t) nig
    r = msm_get_number_of_integration_points_wrapper(nig, s %ptr)
    if( r%exit_status .eq. MGIS_SUCCESS) then
       n = nig
    else
       n = -1
    end if
  end function material_state_manager_get_number_of_integration_points
  !
  function material_state_manager_get_gradients_stride(g_stride, s) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis, only: mgis_status, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function material_state_manager_get_gradients_stride_wrapper(gs, s) &
            bind(c,name = 'mgis_bv_material_state_manager_get_gradients_stride') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         integer(kind=c_size_t), intent(out) :: gs
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function material_state_manager_get_gradients_stride_wrapper
    end interface
    integer, intent(out) :: g_stride
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    integer(kind=c_size_t) gs
    r = material_state_manager_get_gradients_stride_wrapper(gs, s %ptr)
    if( r%exit_status .eq. MGIS_SUCCESS) then
       g_stride = gs
    else
       g_stride = -1
    end if
  end function material_state_manager_get_gradients_stride
  !
  function material_state_manager_get_gradients(g, s) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_f_pointer
    use mgis, only: mgis_status, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function material_state_manager_get_gradients_wrapper(g_ptr, s) &
            bind(c,name = 'mgis_bv_material_state_manager_get_gradients') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         type(c_ptr), intent(out) :: g_ptr
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function material_state_manager_get_gradients_wrapper
    end interface
    real(kind=8), dimension(:,:), pointer, intent(out) :: g
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    type(c_ptr) g_ptr
    integer gs
    integer n
    nullify(g)
    r = material_state_manager_get_gradients_wrapper(g_ptr, s %ptr)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_gradients_stride(gs, s)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_number_of_integration_points(n, s)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    call c_f_pointer(g_ptr, g, [gs, n])
  end function material_state_manager_get_gradients
  !
  function material_state_manager_get_thermodynamic_forces_stride(tf_stride, s) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis, only: mgis_status, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_get_thermodynamic_forces_stride_wrapper(tfs, s) &
            bind(c,name = 'mgis_bv_material_state_manager_get_thermodynamic_forces_stride') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         integer(kind=c_size_t), intent(out) :: tfs
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function msm_get_thermodynamic_forces_stride_wrapper
    end interface
    integer, intent(out) :: tf_stride
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    integer(kind=c_size_t) tfs
    r = msm_get_thermodynamic_forces_stride_wrapper(tfs, s %ptr)
    if( r%exit_status .eq. MGIS_SUCCESS) then
       tf_stride = tfs
    else
       tf_stride = -1
    end if
  end function material_state_manager_get_thermodynamic_forces_stride
  !
  function material_state_manager_get_thermodynamic_forces(tf, s) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_f_pointer
    use mgis, only: mgis_status, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_get_thermodynamic_forces_wrapper(tf_ptr, s) &
            bind(c,name = 'mgis_bv_material_state_manager_get_thermodynamic_forces') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         type(c_ptr), intent(out) :: tf_ptr
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function msm_get_thermodynamic_forces_wrapper
    end interface
    real(kind=8), dimension(:,:), pointer, intent(out) :: tf
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    type(c_ptr) tf_ptr
    integer tfs
    integer n
    nullify(tf)
    r = msm_get_thermodynamic_forces_wrapper(tf_ptr, s %ptr)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_thermodynamic_forces_stride(tfs, s)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_number_of_integration_points(n, s)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    call c_f_pointer(tf_ptr, tf, [tfs, n])
  end function material_state_manager_get_thermodynamic_forces
  !
  function material_state_manager_set_uniform_scalar_material_property(s, n, v) &
       result(r)
    use mgis, only: mgis_status
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_set_uniform_scalar_material_property_wrapper(s, n, v) &
            bind(c,name = 'mgis_bv_material_state_manager_set_uniform_scalar_material_property') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         real(kind=c_double), intent(in), value :: v
         type(mgis_status) :: r
       end function msm_set_uniform_scalar_material_property_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8),     intent(in) :: v
    type(mgis_status) :: r
    r = msm_set_uniform_scalar_material_property_wrapper(s %ptr, &
         convert_fortran_string(n), v)
  end function material_state_manager_set_uniform_scalar_material_property
  ! \param[in] p: update policy (UPDATE or NOUPDATE)
  function material_state_manager_set_uniform_scalar_material_property2(s, n, v, p) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis, only: mgis_status
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_set_uniform_scalar_material_property2_wrapper(s, n, v, p) &
            bind(c,name = 'mgis_bv_material_state_manager_set_uniform_scalar_material_property2') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char, c_int
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         real(kind=c_double), intent(in), value :: v
         integer(kind=c_int), intent(in), value :: p
         type(mgis_status) :: r
       end function msm_set_uniform_scalar_material_property2_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8),     intent(in) :: v
    integer(kind=c_int), intent(in) :: p
    type(mgis_status) :: r
    r = msm_set_uniform_scalar_material_property2_wrapper(s %ptr, &
         convert_fortran_string(n), v, p)
  end function material_state_manager_set_uniform_scalar_material_property2
  ! \param[in] v: values of the material property at the integration points
  ! \param[in] sm: storage mode (LOCAL_STORAGE or EXTERNAL_STORAGE)
  ! \note with EXTERNAL_STORAGE, the material state manager uses the
  !       array given in argument, which must have the TARGET (or
  !       POINTER) attribute and outlive the material state manager
  function material_state_manager_set_non_uniform_material_property(s, n, v, sm) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis, only: mgis_status
    implicit none
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(:), target :: v
    integer(kind=c_int), intent(in) :: sm
    type(mgis_status) :: r
    r = material_state_manager_set_non_uniform_material_property2(s, n, v, sm, UPDATE)
  end function material_state_manager_set_non_uniform_material_property
  ! \param[in] p: update policy (UPDATE or NOUPDATE)
  function material_state_manager_set_non_uniform_material_property2(s, n, v, sm, p) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int, c_loc
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_set_non_uniform_material_property2_wrapper(s, n, v, sm, p) &
            bind(c,name = 'mgis_bv_material_state_manager_set_non_uniform_material_property2') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_int
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(c_ptr), intent(in),value :: v
         integer(kind=c_int), intent(in), value :: sm
         integer(kind=c_int), intent(in), value :: p
         type(mgis_status) :: r
       end function msm_set_non_uniform_material_property2_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(:), target :: v
    integer(kind=c_int), intent(in) :: sm
    integer(kind=c_int), intent(in) :: p
    type(mgis_status) :: r
    integer :: nip
    r = material_state_manager_get_number_of_integration_points(nip, s)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    if (size(v) .ne. nip) then
       r = report_failure("material_state_manager_set_non_uniform_material_property: " // &
            "invalid number of values")
       return
    end if
    if (.not. is_contiguous(v)) then
       r = report_failure("material_state_manager_set_non_uniform_material_property: " // &
            "the array must be contiguous")
       return
    end if
    r = msm_set_non_uniform_material_property2_wrapper(s %ptr, &
         convert_fortran_string(n), c_loc(v), sm, p)
  end function material_state_manager_set_non_uniform_material_property2
  !
  function material_state_manager_is_material_property_defined(b, s, n)&
       result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function msm_is_material_property_defined(b, s, n) &
            bind(c,name = 'mgis_bv_material_state_manager_is_material_property_defined') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: b
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function msm_is_material_property_defined
    end interface
    logical, intent(out) :: b
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    type(mgis_status) :: r
    integer bc
    r = msm_is_material_property_defined(&
         bc, s%ptr, convert_fortran_string(n))
    if( r % exit_status .eq. MGIS_SUCCESS) then
       b = bc .eq. 1
    else
       b = .false.
    end if
  end function material_state_manager_is_material_property_defined
  !
  function material_state_manager_is_material_property_uniform(b, s, n)&
       result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function msm_is_material_property_uniform(b, s, n) &
            bind(c,name = 'mgis_bv_material_state_manager_is_material_property_uniform') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: b
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function msm_is_material_property_uniform
    end interface
    logical, intent(out) :: b
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    type(mgis_status) :: r
    integer bc
    r = msm_is_material_property_uniform(&
         bc, s%ptr, convert_fortran_string(n))
    if( r % exit_status .eq. MGIS_SUCCESS) then
       b = bc .eq. 1
    else
       b = .false.
    end if
  end function material_state_manager_is_material_property_uniform
  !
  function material_state_manager_set_uniform_scalar_mass_density(s, v) &
       result(r)
    use mgis, only: mgis_status
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_set_uniform_scalar_mass_density_wrapper(s, v) &
            bind(c,name = 'mgis_bv_material_state_manager_set_uniform_scalar_mass_density') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         real(kind=c_double), intent(in), value :: v
         type(mgis_status) :: r
       end function msm_set_uniform_scalar_mass_density_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    real(kind=8),     intent(in) :: v
    type(mgis_status) :: r
    r = msm_set_uniform_scalar_mass_density_wrapper(s %ptr, v)
  end function material_state_manager_set_uniform_scalar_mass_density
  ! \param[in] p: update policy (UPDATE or NOUPDATE)
  function material_state_manager_set_uniform_scalar_mass_density2(s, v, p) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis, only: mgis_status
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_set_uniform_scalar_mass_density2_wrapper(s, v, p) &
            bind(c,name = 'mgis_bv_material_state_manager_set_uniform_scalar_mass_density2') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_int
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         real(kind=c_double), intent(in), value :: v
         integer(kind=c_int), intent(in), value :: p
         type(mgis_status) :: r
       end function msm_set_uniform_scalar_mass_density2_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    real(kind=8),     intent(in) :: v
    integer(kind=c_int), intent(in) :: p
    type(mgis_status) :: r
    r = msm_set_uniform_scalar_mass_density2_wrapper(s %ptr, v, p)
  end function material_state_manager_set_uniform_scalar_mass_density2
  ! \param[in] v: values of the mass density at the integration points
  ! \param[in] sm: storage mode (LOCAL_STORAGE or EXTERNAL_STORAGE)
  ! \note with EXTERNAL_STORAGE, the material state manager uses the
  !       array given in argument, which must have the TARGET (or
  !       POINTER) attribute and outlive the material state manager
  function material_state_manager_set_non_uniform_mass_density(s, v, sm) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis, only: mgis_status
    implicit none
    type(MaterialStateManager), intent(in) :: s
    real(kind=8), dimension(:), target :: v
    integer(kind=c_int), intent(in) :: sm
    type(mgis_status) :: r
    r = material_state_manager_set_non_uniform_mass_density2(s, v, sm, UPDATE)
  end function material_state_manager_set_non_uniform_mass_density
  ! \param[in] p: update policy (UPDATE or NOUPDATE)
  function material_state_manager_set_non_uniform_mass_density2(s, v, sm, p) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int, c_loc
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_set_non_uniform_mass_density2_wrapper(s, v, sm, p) &
            bind(c,name = 'mgis_bv_material_state_manager_set_non_uniform_mass_density2') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         type(c_ptr), intent(in),value :: v
         integer(kind=c_int), intent(in), value :: sm
         integer(kind=c_int), intent(in), value :: p
         type(mgis_status) :: r
       end function msm_set_non_uniform_mass_density2_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    real(kind=8), dimension(:), target :: v
    integer(kind=c_int), intent(in) :: sm
    integer(kind=c_int), intent(in) :: p
    type(mgis_status) :: r
    integer :: nip
    r = material_state_manager_get_number_of_integration_points(nip, s)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    if (size(v) .ne. nip) then
       r = report_failure("material_state_manager_set_non_uniform_mass_density: " // &
            "invalid number of values")
       return
    end if
    if (.not. is_contiguous(v)) then
       r = report_failure("material_state_manager_set_non_uniform_mass_density: " // &
            "the array must be contiguous")
       return
    end if
    r = msm_set_non_uniform_mass_density2_wrapper(s %ptr, &
         c_loc(v), sm, p)
  end function material_state_manager_set_non_uniform_mass_density2
  !
  function material_state_manager_is_mass_density_defined(b, s)&
       result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function msm_is_mass_density_defined(b, s) &
            bind(c,name = 'mgis_bv_material_state_manager_is_mass_density_defined') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: b
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function msm_is_mass_density_defined
    end interface
    logical, intent(out) :: b
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    integer bc
    r = msm_is_mass_density_defined(bc, s%ptr)
    if( r % exit_status .eq. MGIS_SUCCESS) then
       b = bc .eq. 1
    else
       b = .false.
    end if
  end function material_state_manager_is_mass_density_defined
  !
  function material_state_manager_is_mass_density_uniform(b, s)&
       result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function msm_is_mass_density_uniform(b, s) &
            bind(c,name = 'mgis_bv_material_state_manager_is_mass_density_uniform') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: b
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function msm_is_mass_density_uniform
    end interface
    logical, intent(out) :: b
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    integer bc
    r = msm_is_mass_density_uniform(bc, s%ptr)
    if( r % exit_status .eq. MGIS_SUCCESS) then
       b = bc .eq. 1
    else
       b = .false.
    end if
  end function material_state_manager_is_mass_density_uniform
  !
  function material_state_manager_get_internal_state_variables_stride(n_isvs, s) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis, only: mgis_status, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_get_internal_state_variables_stride_wrapper(nc_isvs, s) &
            bind(c,name = 'mgis_bv_material_state_manager_get_internal_state_variables_stride') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         integer(kind=c_size_t), intent(out) :: nc_isvs
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function msm_get_internal_state_variables_stride_wrapper
    end interface
    integer, intent(out) :: n_isvs
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    integer(kind=c_size_t) nc_isvs
    r = msm_get_internal_state_variables_stride_wrapper(nc_isvs, s %ptr)
    if( r%exit_status .eq. MGIS_SUCCESS) then
       n_isvs = nc_isvs
    else
       n_isvs = -1
    end if
  end function material_state_manager_get_internal_state_variables_stride
  !
  function material_state_manager_get_internal_state_variables(isvs, s) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_size_t, c_f_pointer
    use mgis, only: mgis_status, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_get_internal_state_variables_wrapper(isvs_ptr, s) &
            bind(c,name = 'mgis_bv_material_state_manager_get_internal_state_variables') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         type(c_ptr), intent(out) :: isvs_ptr
         type(c_ptr), intent(in),value :: s
         type(mgis_status) :: r
       end function msm_get_internal_state_variables_wrapper
    end interface
    real(kind=8), dimension(:,:), pointer, intent(out) :: isvs
    type(MaterialStateManager), intent(in) :: s
    type(mgis_status) :: r
    type(c_ptr) isvs_ptr
    integer n_isvs
    integer n
    nullify(isvs)
    r = msm_get_internal_state_variables_wrapper(isvs_ptr, s %ptr)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_internal_state_variables_stride(n_isvs, s)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_number_of_integration_points(n, s)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    call c_f_pointer(isvs_ptr, isvs, [n_isvs, n])
  end function material_state_manager_get_internal_state_variables
  !
  function material_state_manager_set_us_external_state_variable(s, n, v) &
       result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function msm_set_uniform_scalar_external_state_variable_wrapper(s, n, v) &
            bind(c,name = 'mgis_bv_material_state_manager_set_uniform_scalar_external_state_variable') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         real(kind=c_double), intent(in), value :: v
         type(mgis_status) :: r
       end function msm_set_uniform_scalar_external_state_variable_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8),     intent(in) :: v
    type(mgis_status) :: r
    r = msm_set_uniform_scalar_external_state_variable_wrapper(s %ptr, &
         convert_fortran_string(n), v)
  end function material_state_manager_set_us_external_state_variable
  ! \param[in] p: update policy (UPDATE or NOUPDATE)
  function material_state_manager_set_us_external_state_variable2(s, n, v, p) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function msm_set_uniform_scalar_external_state_variable2_wrapper(s, n, v, p) &
            bind(c,name = 'mgis_bv_material_state_manager_set_uniform_scalar_external_state_variable2') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_double, c_char, c_int
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         real(kind=c_double), intent(in), value :: v
         integer(kind=c_int), intent(in), value :: p
         type(mgis_status) :: r
       end function msm_set_uniform_scalar_external_state_variable2_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8),     intent(in) :: v
    integer(kind=c_int), intent(in) :: p
    type(mgis_status) :: r
    r = msm_set_uniform_scalar_external_state_variable2_wrapper(s %ptr, &
         convert_fortran_string(n), v, p)
  end function material_state_manager_set_us_external_state_variable2
  ! \param[in] v: values of the external state variable
  ! \param[in] sm: storage mode (LOCAL_STORAGE or EXTERNAL_STORAGE)
  ! \note with EXTERNAL_STORAGE, the material state manager uses the
  !       array given in argument, which must have the TARGET (or
  !       POINTER) attribute and outlive the material state manager
  function material_state_manager_set_uniform_external_state_variable(s, n, v, sm) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis, only: mgis_status
    implicit none
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(:), target :: v
    integer(kind=c_int), intent(in) :: sm
    type(mgis_status) :: r
    r = material_state_manager_set_uniform_external_state_variable2(s, n, v, sm, UPDATE)
  end function material_state_manager_set_uniform_external_state_variable
  ! \param[in] p: update policy (UPDATE or NOUPDATE)
  function material_state_manager_set_uniform_external_state_variable2(s, n, v, sm, p) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int, c_loc
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_set_uniform_external_state_variable2_wrapper(s, n, v, sm, p) &
            bind(c,name = 'mgis_bv_material_state_manager_set_uniform_external_state_variable2') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_int
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(c_ptr), intent(in),value :: v
         integer(kind=c_int), intent(in), value :: sm
         integer(kind=c_int), intent(in), value :: p
         type(mgis_status) :: r
       end function msm_set_uniform_external_state_variable2_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(:), target :: v
    integer(kind=c_int), intent(in) :: sm
    integer(kind=c_int), intent(in) :: p
    type(mgis_status) :: r
    type(Behaviour) :: b
    character(len=:), allocatable :: h
    integer :: t
    integer :: vs
    r = material_state_manager_get_behaviour(b, s)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_hypothesis(h, b)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_external_state_variable_type_by_name(t, b, n)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = get_variable_size(vs, h, t)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    if (size(v) .ne. vs) then
       r = report_failure("material_state_manager_set_uniform_external_state_variable: " // &
            "invalid number of values")
       return
    end if
    if (.not. is_contiguous(v)) then
       r = report_failure("material_state_manager_set_uniform_external_state_variable: " // &
            "the array must be contiguous")
       return
    end if
    r = msm_set_uniform_external_state_variable2_wrapper(s %ptr, &
         convert_fortran_string(n), c_loc(v), sm, p)
  end function material_state_manager_set_uniform_external_state_variable2
  ! \param[in] v: values of the external state variable at the integration points
  ! \param[in] sm: storage mode (LOCAL_STORAGE or EXTERNAL_STORAGE)
  ! \note with EXTERNAL_STORAGE, the material state manager uses the
  !       array given in argument, which must have the TARGET (or
  !       POINTER) attribute and outlive the material state manager
  function material_state_manager_set_non_uniform_external_state_variable(s, n, v, sm) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int
    use mgis, only: mgis_status
    implicit none
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(:), target :: v
    integer(kind=c_int), intent(in) :: sm
    type(mgis_status) :: r
    r = material_state_manager_set_non_uniform_external_state_variable2(s, n, v, sm, UPDATE)
  end function material_state_manager_set_non_uniform_external_state_variable
  ! \param[in] p: update policy (UPDATE or NOUPDATE)
  function material_state_manager_set_non_uniform_external_state_variable2(s, n, v, sm, p) &
       result(r)
    use, intrinsic :: iso_c_binding, only: c_int, c_loc
    use mgis, only: mgis_status, report_failure, MGIS_SUCCESS
    use mgis_fortran_utilities
    implicit none
    interface
       function msm_set_nu_external_state_variable2_wrapper(s, n, v, sm, p) &
            bind(c,name = 'mgis_bv_material_state_manager_set_non_uniform_external_state_variable2') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_char, c_int
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(c_ptr), intent(in),value :: v
         integer(kind=c_int), intent(in), value :: sm
         integer(kind=c_int), intent(in), value :: p
         type(mgis_status) :: r
       end function msm_set_nu_external_state_variable2_wrapper
    end interface
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    real(kind=8), dimension(:), target :: v
    integer(kind=c_int), intent(in) :: sm
    integer(kind=c_int), intent(in) :: p
    type(mgis_status) :: r
    type(Behaviour) :: b
    character(len=:), allocatable :: h
    integer :: t
    integer :: vs
    integer :: nip
    r = material_state_manager_get_number_of_integration_points(nip, s)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_behaviour(b, s)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_hypothesis(h, b)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = behaviour_get_external_state_variable_type_by_name(t, b, n)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = get_variable_size(vs, h, t)
    if (r % exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    if (size(v) .ne. nip * vs) then
       r = report_failure("material_state_manager_set_non_uniform_external_state_variable: " // &
            "invalid number of values")
       return
    end if
    if (.not. is_contiguous(v)) then
       r = report_failure("material_state_manager_set_non_uniform_external_state_variable: " // &
            "the array must be contiguous")
       return
    end if
    r = msm_set_nu_external_state_variable2_wrapper(s %ptr, &
         convert_fortran_string(n), c_loc(v), sm, p)
  end function material_state_manager_set_non_uniform_external_state_variable2
  !
  function material_state_manager_is_external_state_variable_defined(b, s, n)&
       result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function msm_is_external_state_variable_defined(b, s, n) &
            bind(c,name = 'mgis_bv_material_state_manager_is_external_state_variable_defined') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: b
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function msm_is_external_state_variable_defined
    end interface
    logical, intent(out) :: b
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    type(mgis_status) :: r
    integer bc
    r = msm_is_external_state_variable_defined(&
         bc, s%ptr, convert_fortran_string(n))
    if( r % exit_status .eq. MGIS_SUCCESS) then
       b = bc .eq. 1
    else
       b = .false.
    end if
  end function material_state_manager_is_external_state_variable_defined
  !
  function material_state_manager_is_external_state_variable_uniform(b, s, n)&
       result(r)
    use mgis_fortran_utilities
    use mgis, only: mgis_status, MGIS_SUCCESS
    implicit none
    interface
       function msm_is_external_state_variable_uniform(b, s, n) &
            bind(c,name = 'mgis_bv_material_state_manager_is_external_state_variable_uniform') &
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: b
         type(c_ptr), intent(in),value :: s
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: r
       end function msm_is_external_state_variable_uniform
    end interface
    logical, intent(out) :: b
    type(MaterialStateManager), intent(in) :: s
    character(len=*), intent(in) :: n
    type(mgis_status) :: r
    integer bc
    r = msm_is_external_state_variable_uniform(&
         bc, s%ptr, convert_fortran_string(n))
    if( r % exit_status .eq. MGIS_SUCCESS) then
       b = bc .eq. 1
    else
       b = .false.
    end if
  end function material_state_manager_is_external_state_variable_uniform
  ! \brief return the transpose of the tangent operator
  function material_data_manager_get_tangent_operator(K, m) result(r)
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer, c_size_t
    use mgis, only: mgis_status, MGIS_SUCCESS, report_failure
    implicit none
    interface
       function material_data_manager_get_tangent_operator_wrapper(K, m) &
            bind(c,name = 'mgis_bv_material_data_manager_get_tangent_operator')&
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis, only: mgis_status
         implicit none
         type(c_ptr), intent(out) :: K
         type(c_ptr), intent(in), value :: m
         type(mgis_status) :: r
       end function material_data_manager_get_tangent_operator_wrapper
       function material_data_manager_get_tangent_operator_stride_wrapper(s, m) &
            bind(c,name = 'mgis_bv_material_data_manager_get_tangent_operator_stride')&
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: s
         type(c_ptr), intent(in), value :: m
         type(mgis_status) :: r
       end function material_data_manager_get_tangent_operator_stride_wrapper
       function mdm_get_number_of_tangent_operator_blocks_wrapper(nb, m) &
            bind(c,name = 'mgis_bv_material_data_manager_get_number_of_tangent_operator_blocks')&
            result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_size_t), intent(out) :: nb
         type(c_ptr), intent(in), value :: m
         type(mgis_status) :: r
       end function mdm_get_number_of_tangent_operator_blocks_wrapper
    end interface
    real(kind=8), dimension(:,:,:), pointer, intent(out) :: K
    type(MaterialDataManager), intent(in) :: m
    type(mgis_status) :: r
    type(MaterialStateManager) :: s0
    type(c_ptr) :: p
    integer n
    integer gs
    integer ths
    integer(kind=c_size_t) nK
    integer(kind=c_size_t) nb
    nullify(K)
    r = material_data_manager_get_state_0(s0, m)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_data_manager_get_tangent_operator_wrapper(p, m %ptr)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_gradients_stride(gs, s0)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_thermodynamic_forces_stride(ths, s0)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_state_manager_get_number_of_integration_points(n, s0)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = material_data_manager_get_tangent_operator_stride_wrapper(nK, m %ptr)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    r = mdm_get_number_of_tangent_operator_blocks_wrapper(nb, m %ptr)
    if( r%exit_status .ne. MGIS_SUCCESS) then
       return
    end if
    ! the blocks are stored one after the other: several blocks are not the
    ! ths x gs matrix, even when their sizes add up to ths * gs
    if (nb .gt. 1) then
       r = report_failure("material_data_manager_get_tangent_operator: " // &
            "the tangent operator is not made of a single block")
       return
    end if
    if (nK .ne. ths * gs) then
       r = report_failure("material_data_manager_get_tangent_operator: " // &
            "the tangent operator is not the derivative of the " // &
            "thermodynamic forces with respect to the gradients")
       return
    end if
    ! the blocks are stored row by row: the Fortran array, stored column by
    ! column, is the transpose of the tangent operator at each point
    call c_f_pointer(p,K,[gs, ths, n])
  end function material_data_manager_get_tangent_operator
  !
  function free_material_data_manager(ptr) result(r)
    use, intrinsic :: iso_c_binding, only: c_associated
    use mgis
    implicit none
    interface
       function free_material_data_manager_wrapper(ptr) &
            bind(c, name='mgis_bv_free_material_data_manager') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis
         implicit none
         type(c_ptr), intent(inout) :: ptr
         type(mgis_status) :: r
       end function free_material_data_manager_wrapper
    end interface
    type(MaterialDataManager), intent(inout) :: ptr
    type(mgis_status) :: r
    if (c_associated(ptr%ptr)) then
       r = free_material_data_manager_wrapper(ptr%ptr)
    else
       r = report_success()
    end if
  end function free_material_data_manager
  !
  function update_material_data_manager(d) result(r)
    use mgis
    implicit none
    interface
       function update_material_data_manager_wrapper(ptr) &
            bind(c, name='mgis_bv_update_material_data_manager') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis
         implicit none
         type(c_ptr), intent(in), value :: ptr
         type(mgis_status) :: r
       end function update_material_data_manager_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    type(mgis_status) :: r
    r = update_material_data_manager_wrapper(d%ptr)
  end function update_material_data_manager
  !
  function revert_material_data_manager(d) result(r)
    use mgis
    implicit none
    interface
       function revert_material_data_manager_wrapper(ptr) &
            bind(c, name='mgis_bv_revert_material_data_manager') result(r)
         use, intrinsic :: iso_c_binding, only: c_ptr
         use mgis
         implicit none
         type(c_ptr), intent(in), value :: ptr
         type(mgis_status) :: r
       end function revert_material_data_manager_wrapper
    end interface
    type(MaterialDataManager), intent(in) :: d
    type(mgis_status) :: r
    r = revert_material_data_manager_wrapper(d%ptr)
  end function revert_material_data_manager
  ! integrate
  function integrate(r, d, b) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function integrate_wrapper(r, d, b) &
            bind(c,name = 'mgis_bv_integrate_2') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: d
         type(c_ptr), intent(in),value :: b
         type(mgis_status) :: s
       end function integrate_wrapper
    end interface
    integer, intent(out) :: r
    type(BehaviourData), intent(in) :: d
    type(Behaviour),     intent(in) :: b
    type(mgis_status) :: s
    s = integrate_wrapper(r, d%ptr, b%ptr)
  end function integrate
  ! integrate_with_options
  function integrate_with_options(r, d, b, o) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function integrate_with_options_wrapper(r, d, b, o) &
            bind(c,name = 'mgis_bv_integrate_with_options_2') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: d
         type(c_ptr), intent(in),value :: b
         type(c_ptr), intent(in),value :: o
         type(mgis_status) :: s
       end function integrate_with_options_wrapper
    end interface
    integer, intent(out) :: r
    type(BehaviourData), intent(in) :: d
    type(Behaviour),     intent(in) :: b
    type(BehaviourIntegrationOptions), intent(in) :: o
    type(mgis_status) :: s
    s = integrate_with_options_wrapper(r, d%ptr, b%ptr, o%ptr)
  end function integrate_with_options
  ! integrate_debug
  function integrate_debug(r, d, b) result(s)
    use mgis, only: mgis_status
    implicit none
    interface
       function integrate_debug_wrapper(r, d, b) &
            bind(c,name = 'mgis_bv_integrate_debug_2') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: d
         type(c_ptr), intent(in),value :: b
         type(mgis_status) :: s
       end function integrate_debug_wrapper
    end interface
    integer, intent(out) :: r
    type(BehaviourData), intent(in) :: d
    type(Behaviour),     intent(in) :: b
    type(mgis_status) :: s
    s = integrate_debug_wrapper(r, d%ptr, b%ptr)
  end function integrate_debug
  ! 
  function integrate_material_data_manager(r, p, m, i, dt) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities, only: convert_to_c_index
    use mgis, only: ThreadPool, mgis_status, report_failure
    implicit none
    interface
       function integrate_material_data_manager_wrapper(r, p, m, i, dt) &
            bind(c,name = 'mgis_bv_integrate_material_data_manager') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: p
         type(c_ptr), intent(in),value :: m
         integer,     intent(in),value :: i
         real(kind = c_double), intent(in),value :: dt
         type(mgis_status) :: s
       end function integrate_material_data_manager_wrapper
    end interface
    integer, intent(out) :: r
    type(ThreadPool),          intent(in) :: p
    type(MaterialDataManager), intent(in) :: m
    integer,                   intent(in) :: i
    real(kind = 8),            intent(in) :: dt
    type(mgis_status) :: s
    s = integrate_material_data_manager_wrapper(r, p%ptr, m%ptr, i, dt)
  end function integrate_material_data_manager
  ! 
  function integrate_debug_material_data_manager(r, p, m, i, dt) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities, only: convert_to_c_index
    use mgis, only: ThreadPool, mgis_status, report_failure
    implicit none
    interface
       function integrate_debug_material_data_manager_wrapper(r, p, m, i, dt) &
            bind(c,name = 'mgis_bv_integrate_debug_material_data_manager') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: p
         type(c_ptr), intent(in),value :: m
         integer,     intent(in),value :: i
         real(kind = c_double), intent(in),value :: dt
         type(mgis_status) :: s
       end function integrate_debug_material_data_manager_wrapper
    end interface
    integer, intent(out) :: r
    type(ThreadPool),          intent(in) :: p
    type(MaterialDataManager), intent(in) :: m
    integer,                   intent(in) :: i
    real(kind = 8),            intent(in) :: dt
    type(mgis_status) :: s
    s = integrate_debug_material_data_manager_wrapper(r, p%ptr, m%ptr, i, dt)
  end function integrate_debug_material_data_manager
  ! 
  function integrate_material_data_manager_with_options(r, p, m, i, dt) result(s)
   use, intrinsic :: iso_c_binding, only: c_size_t
   use mgis_fortran_utilities, only: convert_to_c_index
   use mgis, only: ThreadPool, mgis_status, report_failure
   implicit none
   interface
      function integrate_material_data_manager_with_options_wrapper(r, p, m, i, dt) &
           bind(c,name = 'mgis_bv_integrate_material_data_manager_with_options') &
           result(s)
        use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double
        use mgis, only: mgis_status
        implicit none
        integer(kind=c_int), intent(out) :: r
        type(c_ptr), intent(in),value :: p
        type(c_ptr), intent(in),value :: m
        type(c_ptr), intent(in),value :: i
        real(kind = c_double), intent(in),value :: dt
        type(mgis_status) :: s
      end function integrate_material_data_manager_with_options_wrapper
   end interface
   integer,                           intent(out) :: r
   type(ThreadPool),                  intent(in) :: p
   type(MaterialDataManager),         intent(in) :: m
   type(BehaviourIntegrationOptions), intent(in) :: i
   real(kind = 8), intent(in) :: dt
   type(mgis_status) :: s
   s = integrate_material_data_manager_with_options_wrapper(r, p%ptr, m%ptr, i%ptr, dt)
  end function integrate_material_data_manager_with_options
  ! 
  function integrate_debug_material_data_manager_with_options(r, p, m, i, dt) result(s)
   use, intrinsic :: iso_c_binding, only: c_size_t
   use mgis_fortran_utilities, only: convert_to_c_index
   use mgis, only: ThreadPool, mgis_status, report_failure
   implicit none
   interface
      function integrate_debug_material_data_manager_with_options_wrapper(r, p, m, i, dt) &
           bind(c,name = 'mgis_bv_integrate_debug_material_data_manager_with_options') &
           result(s)
        use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double
        use mgis, only: mgis_status
        implicit none
        integer(kind=c_int), intent(out) :: r
        type(c_ptr), intent(in),value :: p
        type(c_ptr), intent(in),value :: m
        type(c_ptr), intent(in),value :: i
        real(kind = c_double), intent(in),value :: dt
        type(mgis_status) :: s
      end function integrate_debug_material_data_manager_with_options_wrapper
   end interface
   integer,                           intent(out) :: r
   type(ThreadPool),                  intent(in) :: p
   type(MaterialDataManager),         intent(in) :: m
   type(BehaviourIntegrationOptions), intent(in) :: i
   real(kind = 8), intent(in) :: dt
   type(mgis_status) :: s
   s = integrate_debug_material_data_manager_with_options_wrapper(r, p%ptr, m%ptr, i%ptr, dt)
  end function integrate_debug_material_data_manager_with_options
  !
  function integrate_material_data_manager_with_options_2(r, tsf, p, m, i, dt) result(s)
   use mgis, only: ThreadPool, mgis_status
   implicit none
   interface
      function integrate_material_data_manager_with_options_2_wrapper(r, tsf, p, m, i, dt) &
           bind(c,name = 'mgis_bv_integrate_material_data_manager_with_options_2') &
           result(s)
        use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double
        use mgis, only: mgis_status
        implicit none
        integer(kind=c_int), intent(out) :: r
        real(kind = c_double), intent(out) :: tsf
        type(c_ptr), intent(in),value :: p
        type(c_ptr), intent(in),value :: m
        type(c_ptr), intent(in),value :: i
        real(kind = c_double), intent(in),value :: dt
        type(mgis_status) :: s
      end function integrate_material_data_manager_with_options_2_wrapper
   end interface
   integer,                           intent(out) :: r
   real(kind = 8),                    intent(out) :: tsf
   type(ThreadPool),                  intent(in) :: p
   type(MaterialDataManager),         intent(in) :: m
   type(BehaviourIntegrationOptions), intent(in) :: i
   real(kind = 8), intent(in) :: dt
   type(mgis_status) :: s
   s = integrate_material_data_manager_with_options_2_wrapper(r, tsf, p%ptr, m%ptr, i%ptr, dt)
  end function integrate_material_data_manager_with_options_2
  !
  function integrate_debug_material_data_manager_with_options_2(r, tsf, p, m, i, dt) result(s)
   use mgis, only: ThreadPool, mgis_status
   implicit none
   interface
      function integrate_debug_material_data_manager_with_options_2_wrapper(r, tsf, p, m, i, dt) &
           bind(c,name = 'mgis_bv_integrate_debug_material_data_manager_with_options_2') &
           result(s)
        use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double
        use mgis, only: mgis_status
        implicit none
        integer(kind=c_int), intent(out) :: r
        real(kind = c_double), intent(out) :: tsf
        type(c_ptr), intent(in),value :: p
        type(c_ptr), intent(in),value :: m
        type(c_ptr), intent(in),value :: i
        real(kind = c_double), intent(in),value :: dt
        type(mgis_status) :: s
      end function integrate_debug_material_data_manager_with_options_2_wrapper
   end interface
   integer,                           intent(out) :: r
   real(kind = 8),                    intent(out) :: tsf
   type(ThreadPool),                  intent(in) :: p
   type(MaterialDataManager),         intent(in) :: m
   type(BehaviourIntegrationOptions), intent(in) :: i
   real(kind = 8), intent(in) :: dt
   type(mgis_status) :: s
   s = integrate_debug_material_data_manager_with_options_2_wrapper(r, tsf, p%ptr, m%ptr, i%ptr, dt)
  end function integrate_debug_material_data_manager_with_options_2
  !
  function integrate_material_data_manager_part(r, m, i, dt, ni, ne) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities, only: convert_to_c_index
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function integrate_material_data_manager_part_wrapper(r, m, i, dt, ni, ne) &
            bind(c,name = 'mgis_bv_integrate_material_data_manager_part') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_int, c_double
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: m
         integer,     intent(in),value :: i
         real(kind = c_double), intent(in),value :: dt
         integer(kind = c_size_t), intent(in),value :: ni
         integer(kind = c_size_t), intent(in),value :: ne
         type(mgis_status) :: s
       end function integrate_material_data_manager_part_wrapper
    end interface
    integer, intent(out) :: r
    type(MaterialDataManager), intent(in) :: m
    integer,     intent(in),value :: i
    real(kind = 8),            intent(in) :: dt
    integer :: ni
    integer :: ne
    type(mgis_status) :: s
    integer(kind=c_size_t) :: nic
    integer(kind=c_size_t) :: nec
    if(.not. convert_to_c_index(nic, ni)) then
       s = report_failure("invalid index")
       return
    end if
    if(.not. convert_to_c_index(nec, ne)) then
       s = report_failure("invalid index")
       return
    end if
    nec = nec + 1
    s = integrate_material_data_manager_part_wrapper(r, m%ptr, i, dt, nic, nec)
  end function integrate_material_data_manager_part
  !
  function integrate_debug_material_data_manager_part(r, m, i, dt, ni, ne) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities, only: convert_to_c_index
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function integrate_debug_material_data_manager_part_wrapper(r, m, i, dt, ni, ne) &
            bind(c,name = 'mgis_bv_integrate_debug_material_data_manager_part') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_int, c_double
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: m
         integer,     intent(in),value :: i
         real(kind = c_double), intent(in),value :: dt
         integer(kind = c_size_t), intent(in),value :: ni
         integer(kind = c_size_t), intent(in),value :: ne
         type(mgis_status) :: s
       end function integrate_debug_material_data_manager_part_wrapper
    end interface
    integer, intent(out) :: r
    type(MaterialDataManager), intent(in) :: m
    integer,     intent(in),value :: i
    real(kind = 8),            intent(in) :: dt
    integer :: ni
    integer :: ne
    type(mgis_status) :: s
    integer(kind=c_size_t) :: nic
    integer(kind=c_size_t) :: nec
    if(.not. convert_to_c_index(nic, ni)) then
       s = report_failure("invalid index")
       return
    end if
    if(.not. convert_to_c_index(nec, ne)) then
       s = report_failure("invalid index")
       return
    end if
    nec = nec + 1
    s = integrate_debug_material_data_manager_part_wrapper(r, m%ptr, i, dt, nic, nec)
  end function integrate_debug_material_data_manager_part
  !
  function integrate_material_data_manager_part_2(r, tsf, m, i, dt, ni, ne) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities, only: convert_to_c_index
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function integrate_material_data_manager_part_2_wrapper(r, tsf, m, i, dt, ni, ne) &
            bind(c,name = 'mgis_bv_integrate_material_data_manager_part_2') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_int, c_double
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         real(kind = c_double), intent(out) :: tsf
         type(c_ptr), intent(in),value :: m
         integer,     intent(in),value :: i
         real(kind = c_double), intent(in),value :: dt
         integer(kind = c_size_t), intent(in),value :: ni
         integer(kind = c_size_t), intent(in),value :: ne
         type(mgis_status) :: s
       end function integrate_material_data_manager_part_2_wrapper
    end interface
    integer, intent(out) :: r
    real(kind = 8), intent(out) :: tsf
    type(MaterialDataManager), intent(in) :: m
    integer,     intent(in),value :: i
    real(kind = 8),            intent(in) :: dt
    integer :: ni
    integer :: ne
    type(mgis_status) :: s
    integer(kind=c_size_t) :: nic
    integer(kind=c_size_t) :: nec
    if(.not. convert_to_c_index(nic, ni)) then
       s = report_failure("invalid index")
       return
    end if
    if(.not. convert_to_c_index(nec, ne)) then
       s = report_failure("invalid index")
       return
    end if
    nec = nec + 1
    s = integrate_material_data_manager_part_2_wrapper(r, tsf, m%ptr, i, dt, nic, nec)
  end function integrate_material_data_manager_part_2
  !
  function integrate_debug_material_data_manager_part_2(r, tsf, m, i, dt, ni, ne) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities, only: convert_to_c_index
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function integrate_debug_material_data_manager_part_2_wrapper(r, tsf, m, i, dt, ni, ne) &
            bind(c,name = 'mgis_bv_integrate_debug_material_data_manager_part_2') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t, c_int, c_double
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         real(kind = c_double), intent(out) :: tsf
         type(c_ptr), intent(in),value :: m
         integer,     intent(in),value :: i
         real(kind = c_double), intent(in),value :: dt
         integer(kind = c_size_t), intent(in),value :: ni
         integer(kind = c_size_t), intent(in),value :: ne
         type(mgis_status) :: s
       end function integrate_debug_material_data_manager_part_2_wrapper
    end interface
    integer, intent(out) :: r
    real(kind = 8), intent(out) :: tsf
    type(MaterialDataManager), intent(in) :: m
    integer,     intent(in),value :: i
    real(kind = 8),            intent(in) :: dt
    integer :: ni
    integer :: ne
    type(mgis_status) :: s
    integer(kind=c_size_t) :: nic
    integer(kind=c_size_t) :: nec
    if(.not. convert_to_c_index(nic, ni)) then
       s = report_failure("invalid index")
       return
    end if
    if(.not. convert_to_c_index(nec, ne)) then
       s = report_failure("invalid index")
       return
    end if
    nec = nec + 1
    s = integrate_debug_material_data_manager_part_2_wrapper(r, tsf, m%ptr, i, dt, nic, nec)
  end function integrate_debug_material_data_manager_part_2
  ! execute_initialize_function
  function execute_initialize_function(r, d, b, n, inputs) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function execute_initialize_function_wrapper(r, d, b, n, i, ns) &
            bind(c,name = 'mgis_bv_execute_initialize_function_2') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char, c_double, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: d
         type(c_ptr), intent(in),value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         real(kind=c_double), dimension(*), intent(in) :: i
         integer(kind=c_size_t), intent(in),value :: ns
         type(mgis_status) :: s
       end function execute_initialize_function_wrapper
    end interface
    integer, intent(out) :: r
    type(BehaviourData), intent(in) :: d
    type(Behaviour),     intent(in) :: b
    character(len=*),    intent(in) :: n
    real(kind=8), dimension(:), intent(in) :: inputs
    type(mgis_status) :: s
    s = execute_initialize_function_wrapper(r, d%ptr, b%ptr, &
         convert_fortran_string(n), inputs, size(inputs, kind=c_size_t))
  end function execute_initialize_function
  !
  function execute_initialize_function_material_data_manager(r, p, m, n, inputs) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: ThreadPool, mgis_status
    implicit none
    interface
       function execute_initialize_function_material_data_manager_wrapper(r, p, m, n, i, ns) &
            bind(c,name = 'mgis_bv_execute_initialize_function_material_data_manager') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char, c_double, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: p
         type(c_ptr), intent(in),value :: m
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         real(kind=c_double), dimension(*), intent(in) :: i
         integer(kind=c_size_t), intent(in),value :: ns
         type(mgis_status) :: s
       end function execute_initialize_function_material_data_manager_wrapper
    end interface
    integer, intent(out) :: r
    type(ThreadPool),          intent(in) :: p
    type(MaterialDataManager), intent(in) :: m
    character(len=*),          intent(in) :: n
    real(kind=8), dimension(:), intent(in) :: inputs
    type(mgis_status) :: s
    s = execute_initialize_function_material_data_manager_wrapper(r, p%ptr, m%ptr, &
         convert_fortran_string(n), inputs, size(inputs, kind=c_size_t))
  end function execute_initialize_function_material_data_manager
  !
  function execute_initialize_function_material_data_manager_part(r, m, n, inputs, ni, ne) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function execute_initialize_function_material_data_manager_part_wrapper(r, m, n, i, ns, ni, ne) &
            bind(c,name = 'mgis_bv_execute_initialize_function_material_data_manager_part') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char, c_double, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         type(c_ptr), intent(in),value :: m
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         real(kind=c_double), dimension(*), intent(in) :: i
         integer(kind = c_size_t), intent(in),value :: ns
         integer(kind = c_size_t), intent(in),value :: ni
         integer(kind = c_size_t), intent(in),value :: ne
         type(mgis_status) :: s
       end function execute_initialize_function_material_data_manager_part_wrapper
    end interface
    integer, intent(out) :: r
    type(MaterialDataManager), intent(in) :: m
    character(len=*),          intent(in) :: n
    real(kind=8), dimension(:), intent(in) :: inputs
    integer :: ni
    integer :: ne
    type(mgis_status) :: s
    integer(kind=c_size_t) :: nic
    integer(kind=c_size_t) :: nec
    if(.not. convert_to_c_index(nic, ni)) then
       s = report_failure("invalid index")
       return
    end if
    if(.not. convert_to_c_index(nec, ne)) then
       s = report_failure("invalid index")
       return
    end if
    nec = nec + 1
    s = execute_initialize_function_material_data_manager_part_wrapper(r, m%ptr, &
         convert_fortran_string(n), inputs, size(inputs, kind=c_size_t), nic, nec)
  end function execute_initialize_function_material_data_manager_part
  ! execute_post_processing
  function execute_post_processing(r, outputs, d, b, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status
    implicit none
    interface
       function execute_post_processing_wrapper(r, o, ns, d, b, n) &
            bind(c,name = 'mgis_bv_execute_post_processing_2') result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char, c_double, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         real(kind=c_double), dimension(*), intent(out) :: o
         integer(kind=c_size_t), intent(in),value :: ns
         type(c_ptr), intent(in),value :: d
         type(c_ptr), intent(in),value :: b
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function execute_post_processing_wrapper
    end interface
    integer, intent(out) :: r
    real(kind=8), dimension(:), intent(out) :: outputs
    type(BehaviourData), intent(in) :: d
    type(Behaviour),     intent(in) :: b
    character(len=*),    intent(in) :: n
    type(mgis_status) :: s
    s = execute_post_processing_wrapper(r, outputs, size(outputs, kind=c_size_t), &
         d%ptr, b%ptr, convert_fortran_string(n))
  end function execute_post_processing
  !
  function execute_post_processing_material_data_manager(r, outputs, p, m, n) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: ThreadPool, mgis_status
    implicit none
    interface
       function execute_post_processing_material_data_manager_wrapper(r, o, ns, p, m, n) &
            bind(c,name = 'mgis_bv_execute_post_processing_material_data_manager') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char, c_double, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         real(kind=c_double), dimension(*), intent(out) :: o
         integer(kind=c_size_t), intent(in),value :: ns
         type(c_ptr), intent(in),value :: p
         type(c_ptr), intent(in),value :: m
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         type(mgis_status) :: s
       end function execute_post_processing_material_data_manager_wrapper
    end interface
    integer, intent(out) :: r
    real(kind=8), dimension(:), intent(out) :: outputs
    type(ThreadPool),          intent(in) :: p
    type(MaterialDataManager), intent(in) :: m
    character(len=*),          intent(in) :: n
    type(mgis_status) :: s
    s = execute_post_processing_material_data_manager_wrapper(r, outputs, &
         size(outputs, kind=c_size_t), p%ptr, m%ptr, convert_fortran_string(n))
  end function execute_post_processing_material_data_manager
  !
  function execute_post_processing_material_data_manager_part(r, outputs, m, n, ni, ne) result(s)
    use, intrinsic :: iso_c_binding, only: c_size_t
    use mgis_fortran_utilities
    use mgis, only: mgis_status, report_failure
    implicit none
    interface
       function execute_post_processing_material_data_manager_part_wrapper(r, o, ns, m, n, ni, ne) &
            bind(c,name = 'mgis_bv_execute_post_processing_material_data_manager_part') &
            result(s)
         use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_char, c_double, c_size_t
         use mgis, only: mgis_status
         implicit none
         integer(kind=c_int), intent(out) :: r
         real(kind=c_double), dimension(*), intent(inout) :: o
         integer(kind = c_size_t), intent(in),value :: ns
         type(c_ptr), intent(in),value :: m
         character(len=1,kind=c_char), dimension(*), intent(in) :: n
         integer(kind = c_size_t), intent(in),value :: ni
         integer(kind = c_size_t), intent(in),value :: ne
         type(mgis_status) :: s
       end function execute_post_processing_material_data_manager_part_wrapper
    end interface
    integer, intent(out) :: r
    real(kind=8), dimension(:), intent(inout) :: outputs
    type(MaterialDataManager), intent(in) :: m
    character(len=*),          intent(in) :: n
    integer :: ni
    integer :: ne
    type(mgis_status) :: s
    integer(kind=c_size_t) :: nic
    integer(kind=c_size_t) :: nec
    if(.not. convert_to_c_index(nic, ni)) then
       s = report_failure("invalid index")
       return
    end if
    if(.not. convert_to_c_index(nec, ne)) then
       s = report_failure("invalid index")
       return
    end if
    nec = nec + 1
    s = execute_post_processing_material_data_manager_part_wrapper(r, outputs, &
         size(outputs, kind=c_size_t), m%ptr, convert_fortran_string(n), nic, nec)
  end function execute_post_processing_material_data_manager_part
end module  mgis_behaviour
