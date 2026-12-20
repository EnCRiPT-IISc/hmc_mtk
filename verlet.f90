module verlet
  use mpi_f08 , only: MPI_Bcast, MPI_comm, MPI_LOGICAL
  use md_mtk, only: pr, dp, UNIT_TEMPERATURE, TO_KCAL
  use json_module, only: json_core, json_value
  use montecarlo, only: hmc, base_move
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

  !** Makes one move of the simulation sim: an md trajectory, accepted or rejected
  subroutine execute(self,sim)
    class(verlet_move), intent(inout), target :: self
    class(hmc), intent(inout), target :: sim

    real(dp) :: pe_old, ke_old, pe_new, ke_new
    real(dp) :: delta_energy, delta_bias, arg
    real(dp) :: kT
    real(dp) :: xrnd
    real(pr) :: new_bias
    logical :: accpt
    integer :: ierror

    associate(mtk=>sim%mtk, rank=>sim%rank, communicator=>sim%communicator)
    self%n_moves=self%n_moves+1

    !** Execute MD trajectory
    !** new velocities from the Maxwell-Boltzmann distribution at the hmc temperature
    call mtk%new_velocities(sim%temperature)
    !** energy before the trajectory (the kinetic energy is that of the new velocities)
    call mtk%energy(pe_old,ke_old)
    call mtk%run(self%TrajectoryLength)
    !** energy after the trajectory
    call mtk%energy(pe_new,ke_new)

    !** Properties of the trial configuration, into sim%trial: the largest cluster and the
    !** largest crystal in it. This call is made on all ranks, outside the rank 0 block:
    !** it gathers neighbor lists from all the ranks of the md engine (the results are
    !** filled on rank 0 only).
    call sim%compute_properties

    accpt=.false.
    if(rank == 0)then
      !** biasing potential of the trial configuration
      new_bias=sim%compute_bias(sim%trial)
      !** energies and kT are in kcal/mol; the temperature is that of the hmc input
      !** (T/UNIT_TEMPERATURE is kT in the units of the md engine)
      kT=real(sim%temperature,dp)/UNIT_TEMPERATURE*TO_KCAL
      delta_energy=(pe_new+ke_new)-(pe_old+ke_old)
      delta_bias=new_bias-sim%bias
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
        sim%bias=new_bias
      end if
    end if

    call MPI_Bcast(accpt, 1, MPI_LOGICAL, 0, communicator, ierror)
    if(accpt)then
      !** the new configuration becomes the one to return to
      call mtk%save_state
      sim%current=sim%trial
    else
      !** return to the configuration before the trajectory
      call mtk%restore_state
    end if

    !** Save the properties of the current configuration
    if(rank == 0)call sim%save_properties
    end associate

  end subroutine execute

end module verlet
