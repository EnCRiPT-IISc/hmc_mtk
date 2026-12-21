!** Smallest distance of a solvent atom from the centroid of the largest cluster: the
!** solvent atoms are those of the types solvent_type. In the input file:
!**   {"name": "min solvent", "solvent_type": ["O"]}
!** The value is zero when the cluster has no atoms.
module min_solvent
  use md_mtk, only: md_system, pr
  use json_module, only: json_core, json_value
  use order_parameter, only: read_types
  use collective_variable, only: base_cv, centroid, smallest_distance
  implicit none
  private

  type, extends(base_cv) :: min_solvent_cv
    !** atom types of the solvent (type numbers of the md engine)
    integer, dimension(:), allocatable :: solvent_type
    !** atom IDs of the solvent atoms (set by init)
    integer, dimension(:), allocatable :: solvent_atoms
  contains
    procedure :: read_params
    procedure :: init
    procedure :: compute
  end type min_solvent_cv

  public :: min_solvent_cv
contains
  subroutine read_params(self,mtk,jCore,p0)
    class(min_solvent_cv), intent(inout) :: self
    type(md_system), intent(in) :: mtk
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0

    call read_types(jCore,p0,"solvent_type",mtk,self%solvent_type,'collective variable "'//trim(self%name)//'"')
  end subroutine read_params

  !** Lists the solvent atoms: the atom types do not change during a simulation.
  subroutine init(self,mtk)
    class(min_solvent_cv), intent(inout) :: self
    type(md_system), intent(in) :: mtk

    integer, dimension(:), allocatable :: ids, types
    integer :: natoms, k

    natoms=mtk%natoms()
    allocate(ids(natoms),types(natoms))
    call mtk%atoms(ids,types)
    self%solvent_atoms=pack(ids,[(any(self%solvent_type == types(k)),k=1,natoms)])
    if(size(self%solvent_atoms) == 0)then
      write(*,'(3a)')'collective variable "',trim(self%name),'": there are no atoms of the types in "solvent_type"'
      error stop
    end if
  end subroutine init

  subroutine compute(self,box,rx,ry,rz,cluster_flag,crystal_flag,value)
    class(min_solvent_cv), intent(in) :: self
    real(pr), intent(in) :: box
    real(pr), dimension(:), intent(in) :: rx, ry, rz
    logical, dimension(:), intent(in) :: cluster_flag, crystal_flag
    real(pr), intent(out) :: value

    real(pr) :: c(3)
    integer :: n

    value=0._pr
    call centroid(cluster_flag,box,rx,ry,rz,c,n)
    if(n > 0)value=smallest_distance(self%solvent_atoms,box,rx,ry,rz,c)
  end subroutine compute

end module min_solvent
