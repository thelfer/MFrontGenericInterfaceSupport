!> \file   bindings/fortran/src/mgis_fortran_utilities.f90
!> \brief  utilities used by the Fortran bindings of `MGIS`
!> \copyright Copyright (C) 2018-present CEA.
!  Use, modification and distribution are subject
!  to one of the following licences:
!  - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
!    file LICENCE-GNU-LGPL)
!  - CECILL-C,  Version 1.0 (See accompanying files
!    CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).

module mgis_fortran_utilities
  interface
     ! exposes strlen to fortran
     function strlen_wrapper(s) bind(c,name='strlen') result(r)
       use, intrinsic :: iso_c_binding, only: c_ptr, c_size_t
       implicit none
       type(c_ptr),intent(in),value :: s
       integer(kind=c_size_t) :: r
     end function strlen_wrapper
  end interface
contains
  ! convert a fortran integer to a C size_type index
  function convert_to_c_index(nc,n) result(b)
    use, intrinsic :: iso_c_binding, only: c_size_t
    integer(kind=c_size_t), intent(out) :: nc
    integer, intent(in) :: n
    logical b
    if (n .ge. 1) then
       nc = n -1
       b = .true.
    else
       nc = HUGE(nc)
       b = .false.
    endif
  end function convert_to_c_index
  ! helper function returning an empty string
  function get_empty_string() result(s)
    character(len=:), allocatable :: s
    allocate(character(len=0)::s)
  end function get_empty_string
  ! convert C string to fortran string
  ! \note with gfortran, the length of the result is kept in static
  !       storage at each call site, so this function is not reentrant:
  !       use convert_c_string_to in code called from several threads.
  function convert_c_string (cs) result (s)
    use, intrinsic :: iso_c_binding, only: c_ptr
    implicit none
    type(c_ptr), intent(in) :: cs
    character(len=:), allocatable :: s
    call convert_c_string_to(cs, s)
  end function convert_c_string
  ! convert C string to fortran string (subroutine form, reentrant)
  subroutine convert_c_string_to (cs, s)
    use, intrinsic :: iso_c_binding, only: c_ptr,c_char,c_null_char,&
         c_size_t,c_f_pointer,c_associated
    implicit none
    type(c_ptr), intent(in) :: cs
    character(len=:), allocatable, intent(out) :: s
    character(kind=c_char), dimension(:), pointer :: fptr
    integer(kind=c_size_t) :: i,length
    if(.not. c_associated(cs)) then
       allocate(character(len=0)::s)
    else       
       length = strlen_wrapper(cs)
       allocate(character(len=length)::s)
       call c_f_pointer(cs,fptr,[length])
       do i=1,length
          s(i:i)=fptr(i)
       end do
    end if
  end subroutine convert_c_string_to
  ! convert fortran string to "c" string (trailing blanks are ignored)
  pure function convert_fortran_string (s) result (cs)
    use, intrinsic :: iso_c_binding, only: c_char, c_null_char
    implicit none
    character(len=*), intent(in) :: s
    character(len=1,kind=c_char) :: cs(len_trim(s)+1)
    integer                      :: n, i
    n = len_trim(s)
    do i = 1, n
       cs(i) = s(i:i)
    end do
    cs(n + 1) = c_null_char
  end function convert_fortran_string
end module mgis_fortran_utilities
