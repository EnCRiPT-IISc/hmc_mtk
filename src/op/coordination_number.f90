!** Coordination number of every atom: the number of atoms of the types neighbor_type
!** within rcut of an atom of the types center_type. In the input file:
!**   {"type": "c_no", "center_type": ["Na", "Cl"], "neighbor_type": ["Na", "Cl"], "rcut": 4.0}
!**
!** It is computed for the atoms marked in the argument flag of compute (cluster_flag of
!** the module cluster); op_value is zero for the other atoms.
module coordination_number
  use md_mtk, only: md_system, pr
  use json_module, only: json_core, json_value
  use order_parameter, only: base_op, read_types
  implicit none
  private

  type, extends(base_op) :: c_no
    !** atom types (type numbers of the md engine) of the central atoms and of the neighbors
    integer, dimension(:), allocatable :: center_type, neighbor_type
    real(pr) :: rcut=0._pr
    !** coordination number of every atom (indexed by atom ID); zero for the atoms for
    !** which it is not computed
    integer, dimension(:), allocatable :: op_value
  contains
    procedure :: read_params
    procedure :: compute
    procedure :: get_values
  end type c_no

  public :: c_no
contains
  !** Reads the parameters of the coordination number from its definition p0.
  !** rcut must not exceed the pair cutoff of the md engine.
  subroutine read_params(self,mtk,jCore,p0)
    class(c_no), intent(inout) :: self
    type(md_system), intent(in) :: mtk
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0

    logical :: is_found

    call read_types(jCore,p0,"center_type",mtk,self%center_type,who())
    call read_types(jCore,p0,"neighbor_type",mtk,self%neighbor_type,who())

    call jCore%get(p0,"rcut",self%rcut,is_found)
    if(.not. is_found)call stop_with('"rcut" not found')
    if(self%rcut <= 0._pr)call stop_with('"rcut" must be positive')
    if(self%rcut > mtk%cutoff())call stop_with('"rcut" must not exceed the pair cutoff of the md engine')

  contains
    !** names the order parameter in the error messages
    function who()
      character(len=:), allocatable :: who
      who='order parameter "'//trim(self%type)//'"'
    end function who

    subroutine stop_with(message)
      character(len=*), intent(in) :: message
      write(*,'(3a)')who(),': ',message
      error stop
    end subroutine stop_with
  end subroutine read_params

  !** op_value(i) = number of neighbors of atom i, for the atoms with flag(i) true.
  !** The md engine fills the neighbor list on rank 0 only: on the other ranks no atom
  !** has neighbors.
  subroutine compute(self,mtk,flag)
    class(c_no), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    logical, dimension(:), intent(in) :: flag

    integer, dimension(:), allocatable :: first, list
    real(pr), dimension(:), allocatable :: dx, dy, dz
    integer :: natoms, atm

    natoms=mtk%natoms()
    if(size(flag) /= natoms)then
      write(*,'(3a)')'order parameter "',trim(self%type),'": flag must have one element per atom'
      error stop
    end if
    call mtk%neighbors(self%rcut,first,list,dx,dy,dz,self%center_type,self%neighbor_type)

    if(allocated(self%op_value))then
      if(size(self%op_value) /= natoms)deallocate(self%op_value)
    end if
    if(.not. allocated(self%op_value))allocate(self%op_value(natoms))

    self%op_value=0
    do atm=1,natoms
      if(flag(atm))self%op_value(atm)=first(atm+1)-first(atm)
    end do
  end subroutine compute

  !** x(i) = op_value(i), as real numbers (see get_values of base_op)
  subroutine get_values(self,x)
    class(c_no), intent(in) :: self
    real(pr), dimension(:), intent(out) :: x

    if(.not. allocated(self%op_value))then
      write(*,'(3a)')'order parameter "',trim(self%type),'": get_values is called before compute'
      error stop
    end if
    if(size(x) /= size(self%op_value))then
      write(*,'(3a)')'order parameter "',trim(self%type),'": x must have one element per atom'
      error stop
    end if
    x=real(self%op_value,pr)
  end subroutine get_values

end module coordination_number
