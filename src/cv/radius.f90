!** Radius of the largest cluster, or of the largest crystal in it: the largest distance
!** of one of its atoms from its centroid (unweighted). In the input file:
!**   {"name": "cluster radius"}
!**   {"name": "crystal radius"}
!** "crystal radius" uses the centroid of the crystal, not that of the cluster. The
!** radius is zero when the cluster or the crystal has no atoms.
module radius
  use md_mtk, only: md_system, pr
  use json_module, only: json_core, json_value
  use collective_variable, only: base_cv, centroid, largest_distance
  implicit none
  private

  type, extends(base_cv) :: radius_cv
    !** true for the radius of the crystal, false for that of the cluster
    logical :: of_crystal=.false.
  contains
    procedure :: read_params
    procedure :: init
    procedure :: compute
  end type radius_cv

  public :: radius_cv
contains
  !** There are no parameters to read: the name says which radius it is.
  subroutine read_params(self,mtk,jCore,p0)
    class(radius_cv), intent(inout) :: self
    type(md_system), intent(in) :: mtk
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0

    select case(trim(self%name))
    case ('cluster radius')
      self%of_crystal=.false.
    case ('crystal radius')
      self%of_crystal=.true.
    case default
      write(*,'(3a)')'collective variable "',trim(self%name),'": it is not a radius'
      error stop
    end select
  end subroutine read_params

  !** Nothing to prepare
  subroutine init(self,mtk)
    class(radius_cv), intent(inout) :: self
    type(md_system), intent(in) :: mtk
  end subroutine init

  subroutine compute(self,box,rx,ry,rz,cluster_flag,crystal_flag,value)
    class(radius_cv), intent(in) :: self
    real(pr), intent(in) :: box
    real(pr), dimension(:), intent(in) :: rx, ry, rz
    logical, dimension(:), intent(in) :: cluster_flag, crystal_flag
    real(pr), intent(out) :: value

    real(pr) :: c(3)
    integer :: n

    if(self%of_crystal)then
      call centroid(crystal_flag,box,rx,ry,rz,c,n)
      value=largest_distance(crystal_flag,box,rx,ry,rz,c)
    else
      call centroid(cluster_flag,box,rx,ry,rz,c,n)
      value=largest_distance(cluster_flag,box,rx,ry,rz,c)
    end if
  end subroutine compute

end module radius
