!** Reading of the order parameters of the input file. It is a submodule of
!** order_parameter so that it can name the concrete order parameters, which are defined
!** in modules that use order_parameter.
submodule (order_parameter) order_parameter_read
  use steinhardt, only: parse_steinhardt_name, ql, lql, wl, ql_avg, wl_avg
  use coordination_number, only: c_no
  use mcg, only: mcg_op
  implicit none

contains
  module subroutine read_ops(jCore,p0,key,mtk,ops)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0
    character(len=*), intent(in) :: key
    type(md_system), intent(in) :: mtk
    type(op_container), dimension(:), allocatable, intent(out) :: ops

    type(json_value), pointer :: p1, p2
    character(len=:), allocatable :: type
    character(len=6) :: family
    integer :: var_type, n_op, i, l
    logical :: is_found

    call jCore%get(p0,key,p1,is_found)
    if(.not. is_found)call stop_with('entry "'//key//'" not found')

    call jCore%info(p1,var_type=var_type,n_children=n_op)
    if(var_type /= 3)n_op=1    ! 3 is json_array of json-fortran
    if(n_op == 0)call stop_with('entry "'//key//'" is empty')

    allocate(ops(n_op))
    do i=1,n_op
      if(var_type == 3)then
        call jCore%get_child(p1,i,p2)
      else
        p2=>p1
      end if
      type=read_op_type(jCore,p2)
      !** Steinhardt order parameters: the type holds the value of l, e.g. "q6", "lq4",
      !** "w6", "q6_avg", "w6_avg" (l itself is read by read_params of the order parameter)
      call parse_steinhardt_name(type,family,l)
      select case(family)
      case ('ql')
        allocate(ql :: ops(i)%op)
      case ('lql')
        allocate(lql :: ops(i)%op)
      case ('wl')
        allocate(wl :: ops(i)%op)
      case ('ql_avg')
        allocate(ql_avg :: ops(i)%op)
      case ('wl_avg')
        allocate(wl_avg :: ops(i)%op)
      case default
        !** a new order parameter is added here (and its module in the use statements)
        select case(type)
        case ('c_no')
          allocate(c_no :: ops(i)%op)
        case ('mcg')
          allocate(mcg_op :: ops(i)%op)
        case default
          call stop_with('unknown order parameter type "'//type//'" in "'//key//'"')
        end select
      end select
      call ops(i)%op%init(mtk,jCore,p2)
    end do
  end subroutine read_ops

end submodule order_parameter_read
