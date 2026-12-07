module verlet
  use mpi_f08 , only: MPI_Bcast, MPI_comm, MPI_LOGICAL
  use md_mtk, only: md_system, pr, dp, UNIT_TEMPERATURE, TO_KCAL
  use json_module, only: json_core, json_value
  use mcmoves, only: base_move
  use system_module, only: base_system
  implicit none
  private

  type, extends(base_move) :: verlet_move
    integer :: TrajectoryLength
  contains
    procedure :: read_params
    procedure :: execute
  end type verlet_move

  public :: verlet_move

contains
  subroutine read_params(self,jCore,p0)
    class(verlet_move), intent(inout) :: self
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0

    character(len=64) :: tag

    tag="Trajectory Length"
    call jCore%get(p0,tag,self%TrajectoryLength)
  end subroutine read_params

  subroutine execute(self,mtk,rank,communicator,system,cls_unit)
    class(verlet_move), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    integer, intent(in) :: rank
    type(MPI_comm), intent(in) :: communicator
    class(base_system), intent(inout), target :: system
    integer, intent(in) :: cls_unit

    real(pr), dimension(:), allocatable :: rx, ry, rz
    real(pr), dimension(:), allocatable, target :: new_xdata
    real(pr), dimension(:,:), pointer :: x
    real(dp) :: pe_old, ke_old, pe_new, ke_new
    real(dp) :: delta_energy, delta_bias, arg
    real(dp) :: kT
    real(dp) :: xrnd
    logical :: accpt
    integer :: natoms, ierror

    self%n_moves=self%n_moves+1
    natoms=mtk%natoms()
    allocate(rx(natoms),ry(natoms),rz(natoms))

    !** Execute MD trajectory
    !** new velocities from the Maxwell-Boltzmann distribution at the hmc temperature
    call mtk%new_velocities(system%temperature)
    !** energy before the trajectory (the kinetic energy is that of the new velocities)
    call mtk%energy(pe_old,ke_old)
    call mtk%run(self%TrajectoryLength)
    !** energy after the trajectory
    call mtk%energy(pe_new,ke_new)

    !** Gather atom positions (filled on rank 0 only)
    call mtk%positions(rx,ry,rz)

    accpt=.false.
    if(rank == 0)then
      allocate(new_xdata(3*natoms))
      new_xdata(1::3)=rx
      new_xdata(2::3)=ry
      new_xdata(3::3)=rz
      x(1:3,1:natoms)=>new_xdata

      !** compute properties
      call system%compute_properties(x,system%box)
      if(system%bias_flag)then
        !** compute biasing potential
        call system%compute_bias
        !** energies and kT are in kcal/mol; the temperature is that of the hmc input
        !** (T/UNIT_TEMPERATURE is kT in the units of the md engine)
        kT=real(system%temperature,dp)/UNIT_TEMPERATURE*TO_KCAL
        delta_energy=(pe_new+ke_new)-(pe_old+ke_old)
        delta_bias=system%new_bias-system%bias
        arg=delta_energy/kT+delta_bias
        xrnd=real(mtk%random_number(),dp)

        if(arg < 0._dp)then
          !** move accepted
          accpt=.true.
        elseif(arg < 75._dp .and. xrnd < exp(-arg))then
          !** move accepted
          accpt=.true.
        end if
        if(accpt)then
          self%n_accpt=self%n_accpt+1
          call system%update_properties
          call move_alloc(new_xdata,system%xdata)
        end if
      end if
      !** Save properties
      call system%save_properties(cls_unit)
    end if

    call MPI_Bcast(accpt, 1, MPI_LOGICAL, 0, communicator, ierror)
    if(accpt)then
      !** the new configuration becomes the one to return to
      call mtk%save_state
    else
      !** return to the configuration before the trajectory
      call mtk%restore_state
    end if

  end subroutine execute

end module verlet
