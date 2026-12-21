!** Collective variables: one real number per configuration, computed from the positions
!** of the atoms and from the largest cluster and the largest crystal. They are listed in
!** the entry "CV" of the input file, are written to the log and to cls_data, and enter
!** the bias.
!**
!** The concrete collective variables depend on the application: they are in the folder
!** src/cv, each in its own module, with the reader that allocates them by name.
module collective_variable
  use md_mtk, only: md_system, pr, dp
  use json_module, only: json_core, json_value
  use order_parameter, only: strlen
  implicit none
  private

  !** A collective variable. The concrete collective variables extend base_cv; they hold
  !** their parameters but not their value, which compute returns (the values of the
  !** current and of the trial configuration are kept in the type properties of hmc).
  type, abstract :: base_cv
    !** value of "name" in the input file, e.g. "cluster radius" (set by read_cvs)
    character(len=strlen) :: name=''
  contains
    procedure(read_params_interface), deferred :: read_params
    procedure(init_interface), deferred :: init
    procedure(compute_interface), deferred :: compute
  end type base_cv

  abstract interface
    !** Reads the parameters of the collective variable from its definition p0 in the
    !** input file. self%name is set before the call. mtk is needed to convert atom type
    !** names to type numbers (read_types of the module order_parameter).
    subroutine read_params_interface(self,mtk,jCore,p0)
      import
      class(base_cv), intent(inout) :: self
      type(md_system), intent(in) :: mtk
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer :: p0
    end subroutine read_params_interface

    !** Prepares what does not change during a simulation, e.g. the list of the atoms of
    !** given types. Called once, after read_params, on all ranks.
    subroutine init_interface(self,mtk)
      import
      class(base_cv), intent(inout) :: self
      type(md_system), intent(in) :: mtk
    end subroutine init_interface

    !** Value of the collective variable for one configuration.
    !**   box                        box length
    !**   rx, ry, rz                 positions, indexed by atom ID
    !**   cluster_flag, crystal_flag the atoms of the largest cluster and of the largest
    !**                              crystal, one element per atom
    !** Called on rank 0 only, where the positions and the flags are filled. A collective
    !** variable must not call the md engine here: the caller gathers what is needed.
    subroutine compute_interface(self,box,rx,ry,rz,cluster_flag,crystal_flag,value)
      import
      class(base_cv), intent(in) :: self
      real(pr), intent(in) :: box
      real(pr), dimension(:), intent(in) :: rx, ry, rz
      logical, dimension(:), intent(in) :: cluster_flag, crystal_flag
      real(pr), intent(out) :: value
    end subroutine compute_interface
  end interface

  type :: cv_container
    class(base_cv), allocatable :: cv
  end type cv_container

  interface
    !** Reads the collective variables of the entry key of the input file, e.g. for
    !** key="CV":
    !**   "CV" : [{"name": "cluster radius"},
    !**           {"name": "min solvent", "solvent_type": ["O"]}]
    !** p0 is the root of the input file. The entry is an array of definitions, or a single
    !** definition; it may be absent, and cvs then has no elements. cvs is allocated with
    !** one element per definition: the element is allocated to the concrete collective
    !** variable of that "name", and its read_params then reads the parameters. mtk must
    !** be initialized before the call.
    !** The body is in the submodule collective_variable_read
    !** (cv/collective_variable_read.f90), which can name the concrete collective
    !** variables: they are defined in modules that use this one.
    module subroutine read_cvs(jCore,p0,key,mtk,cvs)
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer :: p0
      character(len=*), intent(in) :: key
      type(md_system), intent(in) :: mtk
      type(cv_container), dimension(:), allocatable, intent(out) :: cvs
    end subroutine read_cvs
  end interface

  public :: base_cv, cv_container, read_cvs, strlen
  public :: centroid, largest_distance, smallest_distance
contains
  !** Centroid c of the atoms with flag true (unweighted), and their number n. The atoms
  !** are taken at their images nearest to the first of them, so that a group of atoms
  !** that lies across a face of the box is not split; the group must be smaller than
  !** half the box. c is zero if there is no such atom.
  subroutine centroid(flag,box,rx,ry,rz,c,n)
    logical, dimension(:), intent(in) :: flag
    real(pr), intent(in) :: box
    real(pr), dimension(:), intent(in) :: rx, ry, rz
    real(pr), intent(out) :: c(3)
    integer, intent(out) :: n

    real(dp) :: total(3)
    real(pr) :: ref(3), vec(3)
    integer :: atm

    c=0._pr
    n=count(flag)
    if(n == 0)return

    atm=findloc(flag,.true.,1)
    ref=(/rx(atm),ry(atm),rz(atm)/)
    total=0._dp
    do atm=1,size(flag)
      if(.not. flag(atm))cycle
      vec=(/rx(atm),ry(atm),rz(atm)/)-ref
      vec=vec-box*anint(vec/box)
      total=total+real(vec,dp)
    end do
    c=ref+real(total/real(n,dp),pr)
  end subroutine centroid

  !** Largest distance from the point c of an atom with flag true (nearest image); zero
  !** if there is no such atom
  function largest_distance(flag,box,rx,ry,rz,c) result(dist)
    logical, dimension(:), intent(in) :: flag
    real(pr), intent(in) :: box
    real(pr), dimension(:), intent(in) :: rx, ry, rz
    real(pr), intent(in) :: c(3)
    real(pr) :: dist

    real(pr) :: vec(3), r2
    integer :: atm

    r2=0._pr
    do atm=1,size(flag)
      if(.not. flag(atm))cycle
      vec=(/rx(atm),ry(atm),rz(atm)/)-c
      vec=vec-box*anint(vec/box)
      r2=max(r2,sum(vec**2))
    end do
    dist=sqrt(r2)
  end function largest_distance

  !** Smallest distance from the point c of the atoms listed in atoms (atom IDs; nearest
  !** image); zero if the list is empty
  function smallest_distance(atoms,box,rx,ry,rz,c) result(dist)
    integer, dimension(:), intent(in) :: atoms
    real(pr), intent(in) :: box
    real(pr), dimension(:), intent(in) :: rx, ry, rz
    real(pr), intent(in) :: c(3)
    real(pr) :: dist

    real(pr) :: vec(3), r2
    integer :: k, atm

    dist=0._pr
    if(size(atoms) == 0)return
    r2=huge(r2)
    do k=1,size(atoms)
      atm=atoms(k)
      vec=(/rx(atm),ry(atm),rz(atm)/)-c
      vec=vec-box*anint(vec/box)
      r2=min(r2,sum(vec**2))
    end do
    dist=sqrt(r2)
  end function smallest_distance

end module collective_variable
