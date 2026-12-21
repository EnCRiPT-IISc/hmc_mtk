!** Reading of the collective variables of the input file. It is a submodule of
!** collective_variable so that it can name the concrete collective variables, which are
!** defined in modules that use collective_variable.
!** This file is the list of the collective variables that exist: a new one is added in
!** the select case below, with its module in the use statements.
submodule (collective_variable) collective_variable_read
  use radius, only: radius_cv
  use min_solvent, only: min_solvent_cv
  use volume, only: volume_cv
  implicit none

contains
  module subroutine read_cvs(jCore,p0,key,mtk,cvs)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0
    character(len=*), intent(in) :: key
    type(md_system), intent(in) :: mtk
    type(cv_container), dimension(:), allocatable, intent(out) :: cvs

    type(json_value), pointer :: p1, p2
    character(len=:), allocatable :: name
    integer :: var_type, n_cv, i
    logical :: is_found

    !** the entry is optional
    call jCore%get(p0,key,p1,is_found)
    if(.not. is_found)then
      allocate(cvs(0))
      return
    end if

    call jCore%info(p1,var_type=var_type,n_children=n_cv)
    if(var_type /= 3)n_cv=1    ! 3 is json_array of json-fortran

    allocate(cvs(n_cv))
    do i=1,n_cv
      if(var_type == 3)then
        call jCore%get_child(p1,i,p2)
      else
        p2=>p1
      end if

      call jCore%get(p2,"name",name,is_found)
      if(.not. is_found)call stop_with('"name" not found in a definition of "'//key//'"')
      name=trim(adjustl(name))
      if(len(name) == 0)call stop_with('"name" is empty in a definition of "'//key//'"')
      if(len(name) > strlen)call stop_with('"name" is too long in "'//key//'": "'//name//'"')

      !** a new collective variable is added here
      select case(name)
      case ('cluster radius','crystal radius')
        allocate(radius_cv :: cvs(i)%cv)
      case ('min solvent')
        allocate(min_solvent_cv :: cvs(i)%cv)
      case ('volume')
        allocate(volume_cv :: cvs(i)%cv)
      case default
        call stop_with('unknown collective variable "'//name//'" in "'//key//'"')
      end select
      cvs(i)%cv%name=name
      call cvs(i)%cv%read_params(mtk,jCore,p2)
    end do

  contains
    subroutine stop_with(message)
      character(len=*), intent(in) :: message
      write(*,'(2a)')'read_cvs: ',message
      error stop
    end subroutine stop_with
  end subroutine read_cvs

end submodule collective_variable_read
