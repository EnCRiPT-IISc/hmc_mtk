!** Volume move for simulations at constant pressure. The volume of the cubic box is
!** changed by a random amount and the molecules are moved with it; the change is
!** accepted or rejected with the Metropolis test. In the input file:
!**   {"name": "npt", "weight": 1, "pressure": 1.0, "max volume change": 200.0}
!** "pressure" is in atm, "max volume change" in A^3: the change of volume is drawn
!** uniformly between minus and plus that value.
!**
!** A molecule is moved as a whole. Its first atom (the one with the lowest atom ID) is
!** scaled with the box; every other atom keeps its vector from the first atom, so bond
!** lengths and angles do not change. The molecules are those of the md engine: atoms
!** joined by "Bonds" of the config file, the atoms of a rigid water, and single atoms.
!**
!** With V the volume, U the potential energy, N the number of molecules and the bias in
!** units of kT, the move from V to V' is accepted with probability min(1, exp(-arg)),
!**   arg = (U' - U + P (V' - V))/kT - N ln(V'/V) + bias' - bias
!** N is the number of molecules, not of atoms: one point per molecule is scaled.
module npt
  use mpi_f08, only: MPI_Bcast, MPI_LOGICAL, MPI_DOUBLE_PRECISION
  use md_mtk, only: pr, dp, UNIT_TEMPERATURE, TO_KCAL
  use json_module, only: json_core, json_value
  use montecarlo, only: hmc, base_move
  implicit none
  private

  !** 1 atm in kcal/(mol A^3): 101325 Pa x 1e-30 m^3/A^3 x 6.02214076e23 /mol / 4184 J/kcal
  real(dp), parameter :: ATM_TO_KCAL_PER_A3=101325._dp*1.e-30_dp*6.02214076e23_dp/4184._dp

  type, extends(base_move) :: npt_move
    !** pressure (atm) and largest change of volume in one move (A^3)
    real(dp) :: pressure=0._dp
    real(dp) :: max_volume_change=0._dp
    !** number of molecules; first(i) is the first atom (lowest atom ID) of the molecule
    !** of atom i. Set at the first move.
    integer :: n_mol=0
    integer, dimension(:), allocatable :: first
  contains
    procedure :: read_params
    procedure :: execute
  end type npt_move

  public :: npt_move

contains
  subroutine read_params(self,jCore,p0)
    class(npt_move), intent(inout) :: self
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0

    logical :: is_found

    call jCore%get(p0,"pressure",self%pressure,is_found)
    if(.not. is_found)call stop_with('"pressure" not found (in atm)')
    call jCore%get(p0,"max volume change",self%max_volume_change,is_found)
    if(.not. is_found)call stop_with('"max volume change" not found (in A^3)')
    if(self%max_volume_change <= 0._dp)call stop_with('"max volume change" must be positive')

    !** this move can ask for the run to be ended (see execute)
    self%may_stop_run=.true.

  contains
    subroutine stop_with(message)
      character(len=*), intent(in) :: message
      write(*,'(2a)')'move "npt": ',message
      error stop
    end subroutine stop_with
  end subroutine read_params

  !** Makes one move of the simulation sim: a change of volume, accepted or rejected
  subroutine execute(self,sim)
    class(npt_move), intent(inout), target :: self
    class(hmc), intent(inout), target :: sim

    real(pr), dimension(:), allocatable :: rx, ry, rz, sx, sy, sz
    integer, dimension(:), allocatable :: mol
    real(dp) :: pe_old, pe_new, ke
    real(dp) :: volume_old, volume_new, delta_volume, delta_bias, arg
    real(dp) :: kT
    real(dp) :: xrnd
    real(pr) :: box_old, box_new, box_min, box_max, scale, vec(3)
    character(len=256) :: text
    real(pr) :: new_bias
    logical :: accpt
    integer :: ierror, atm, k

    associate(mtk=>sim%mtk, rank=>sim%rank, communicator=>sim%communicator, natoms=>sim%natoms)

    !** the molecules, at the first move: they do not change during a run (nor between
    !** the simulations of a sequential run, which share the md engine)
    if(.not. allocated(self%first))then
      allocate(mol(natoms),self%first(natoms))
      call mtk%molecules(mol,self%n_mol)
      !** the atoms are visited in the order of their ID, so the first atom of a
      !** molecule met is its lowest one; self%first(1:n_mol) holds them for a moment
      self%first=0
      do atm=1,natoms
        if(self%first(mol(atm)) == 0)self%first(mol(atm))=atm
      end do
      self%first=self%first(mol)
    end if

    !** change of volume, drawn on rank 0 (the random numbers differ between the ranks)
    if(rank == 0)then
      xrnd=real(mtk%random_number(),dp)
      delta_volume=(2._dp*xrnd-1._dp)*self%max_volume_change
    end if
    call MPI_Bcast(delta_volume, 1, MPI_DOUBLE_PRECISION, 0, communicator, ierror)

    box_old=mtk%box_length()
    volume_old=real(box_old,dp)**3
    volume_new=volume_old+delta_volume
    if(volume_new <= 0._dp)then
      write(*,'(a)')'move "npt": "max volume change" is larger than the volume of the box'
      error stop
    end if
    box_new=real(volume_new**(1._dp/3._dp),pr)
    !** the volume that the box length in single precision really gives
    volume_new=real(box_new,dp)**3
    delta_volume=volume_new-volume_old
    scale=box_new/box_old

    !** The md engine accepts only box lengths close to that of its starting
    !** configuration, and aborts the program for others. If this move would leave that
    !** range, it is not made and the run is ended: the final configuration is then
    !** written, and a new run can start from it. (All ranks have the same box_new.)
    call mtk%box_limits(box_min,box_max)
    if(box_new < box_min .or. box_new > box_max)then
      write(text,'(a,f0.4,a,f0.4,a,f0.4,a)')'a volume move to the box length ',box_new,' A is outside the range ', &
        box_min,' to ',box_max,' A that the md engine allows around its starting box; restart from the final configuration'
      sim%stop_run=.true.
      sim%stop_reason=trim(text)
      return
    end if
    self%n_moves=self%n_moves+1

    !** positions before the move (gathered on all ranks, filled on rank 0), and the
    !** scaled ones
    allocate(rx(natoms),ry(natoms),rz(natoms),sx(natoms),sy(natoms),sz(natoms))
    call mtk%positions(rx,ry,rz)
    if(rank == 0)then
      do atm=1,natoms
        k=self%first(atm)
        !** vector from the first atom of the molecule (nearest image in the old box:
        !** the atoms of a molecule can be stored a box length apart)
        vec=(/rx(atm)-rx(k),ry(atm)-ry(k),rz(atm)-rz(k)/)
        vec=vec-box_old*anint(vec/box_old)
        sx(atm)=scale*rx(k)+vec(1)
        sy(atm)=scale*ry(k)+vec(2)
        sz(atm)=scale*rz(k)+vec(3)
      end do
    end if

    !** potential energy before and after; set_box recomputes forces and energy
    call mtk%energy(pe_old,ke)
    call mtk%set_box(box_new,sx,sy,sz)
    call mtk%energy(pe_new,ke)

    !** Properties of the trial configuration, into sim%trial (on all ranks)
    call sim%compute_properties

    accpt=.false.
    if(rank == 0)then
      new_bias=sim%compute_bias(sim%trial)
      !** energies and kT are in kcal/mol, the bias in units of kT
      kT=real(sim%temperature,dp)/UNIT_TEMPERATURE*TO_KCAL
      delta_bias=new_bias-sim%bias
      arg=(pe_new-pe_old+self%pressure*ATM_TO_KCAL_PER_A3*delta_volume)/kT &
          -real(self%n_mol,dp)*log(volume_new/volume_old)+delta_bias
      xrnd=real(mtk%random_number(),dp)

      if(arg < 0._dp)then
        accpt=.true.
      elseif(arg < 75._dp .and. xrnd < exp(-arg))then
        accpt=.true.
      end if
      if(accpt)then
        self%n_accpt=self%n_accpt+1
        sim%bias=new_bias
      end if
    end if

    call MPI_Bcast(accpt, 1, MPI_LOGICAL, 0, communicator, ierror)
    if(accpt)then
      !** the new configuration and its box become the ones to return to
      call mtk%save_state
      sim%current=sim%trial
    else
      !** return to the configuration and the box before the move
      call mtk%restore_state
    end if

    !** Save the properties of the current configuration
    if(rank == 0)call sim%save_properties
    end associate

  end subroutine execute

end module npt
