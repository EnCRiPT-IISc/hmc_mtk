!** Volume of the box, in A^3. It changes only if the simulation has a volume move
!** ("npt"). In the input file:
!**   {"name": "volume"}
module volume
  use md_mtk, only: md_system, pr
  use json_module, only: json_core, json_value
  use collective_variable, only: base_cv
  implicit none
  private

  type, extends(base_cv) :: volume_cv
  contains
    procedure :: read_params
    procedure :: init
    procedure :: compute
  end type volume_cv

  public :: volume_cv
contains
  !** There are no parameters to read
  subroutine read_params(self,mtk,jCore,p0)
    class(volume_cv), intent(inout) :: self
    type(md_system), intent(in) :: mtk
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0
  end subroutine read_params

  !** Nothing to prepare
  subroutine init(self,mtk)
    class(volume_cv), intent(inout) :: self
    type(md_system), intent(in) :: mtk
  end subroutine init

  subroutine compute(self,box,rx,ry,rz,cluster_flag,crystal_flag,value)
    class(volume_cv), intent(in) :: self
    real(pr), intent(in) :: box
    real(pr), dimension(:), intent(in) :: rx, ry, rz
    logical, dimension(:), intent(in) :: cluster_flag, crystal_flag
    real(pr), intent(out) :: value

    value=box**3
  end subroutine compute

end module volume
