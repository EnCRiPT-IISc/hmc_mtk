module montecarlo
  use mpi_f08 , only: MPI_comm, MPI_Bcast, MPI_DOUBLE_PRECISION
  use md_mtk, only: md_system, pr, dp, sp
  use json_module, only: json_core, json_value
  use order_parameter, only: op_container
  use collective_variable, only: cv_container
  implicit none
  private

  !** Properties of a configuration, computed at the end of every Monte Carlo move
  type :: properties
    !** number of atoms of the largest cluster, and of the largest crystal in it
    integer :: cluster_size=0
    integer :: crystal_size=0
    !** one element per atom (atom ID): the atoms of the largest cluster and of the
    !** largest crystal. Filled on rank 0 only.
    logical, dimension(:), allocatable :: cluster_flag, crystal_flag
    !** values of the collective variables ("CV" of the input file), in their order
    !** there. Filled on rank 0 only.
    real(pr), dimension(:), allocatable :: cv
  end type properties

  !** A Monte Carlo move. The concrete moves extend base_move in their own modules.
  !** (base_move and hmc are defined in the same module because each refers to the
  !** other: a simulation holds its moves, and a move acts on the simulation.)
  type, abstract :: base_move
    integer :: n_moves=0,n_accpt=0
    integer :: frequency=0   ! 0 = stochastic; >0 = called every frequency steps (all replicas)
  contains
    procedure(read_params_interface), deferred :: read_params
    procedure(execute_interface), deferred :: execute
  end type base_move

  type :: move_container
    class(base_move), allocatable :: move
    real(sp) :: weight
  end type move_container

  !** A hybrid Monte Carlo simulation
  type :: hmc
    !** hmc variables
    real(pr) :: temperature
    integer :: number_of_moves
    integer :: display_frequency
    integer :: dump_frequency
    integer :: n_move_types

    !** md engine variables
    integer :: natoms, natom_types
    integer, dimension(:), allocatable :: AtomType

    !** box length and bias of the current configuration (bias on rank 0)
    real(pr) :: box, bias

    !** parameters of the bias of this simulation (see compute_bias)
    real(pr) :: kn, km
    real(pr) :: n0, m0
    !** and one pair per collective variable: force constant and target value
    real(pr), dimension(:), allocatable :: k_cv, cv0

    !** the md engine: only one can exist in a process
    type(md_system) :: mtk
    !** the Monte Carlo moves
    type(move_container), dimension(:), allocatable :: MC_Move
    !** the order parameters of the atoms of the largest cluster ("OP" of the input file).
    !** Their values are those of the configuration for which compute_properties was
    !** last called.
    type(op_container), dimension(:), allocatable :: cluster_op
    !** the collective variables ("CV" of the input file); there may be none. They hold
    !** their parameters: their values are in current and trial.
    type(cv_container), dimension(:), allocatable :: cv
    !** properties of the current configuration, and of the trial configuration of a move
    type(properties) :: current, trial

    !** set by init for execute and finalize: communicator and rank of the simulation,
    !** its number, and the units of its files (open on rank 0 only)
    type(MPI_comm) :: communicator
    integer :: rank, SimNo
    integer :: log_unit, cls_unit, dump_unit
  contains
    procedure :: init
    procedure :: execute
    procedure :: finalize
    procedure :: read_from_mtk
    procedure :: read_input
    procedure :: read_moves
    procedure :: compute_properties
    procedure :: compute_bias
    procedure :: print_log
    procedure :: save_properties
    procedure :: dump
  end type hmc

  abstract interface
    !** Reads the parameters of the move from its definition p0 in the input file
    subroutine read_params_interface(self,jCore,p0)
      import
      class(base_move), intent(inout) :: self
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer :: p0
    end subroutine read_params_interface

    !** Makes one move of the simulation sim. The move is one of sim%MC_Move, so it is
    !** also reached through sim: both arguments have the target attribute.
    subroutine execute_interface(self,sim)
      import
      class(base_move), intent(inout), target :: self
      class(hmc), intent(inout), target :: sim
    end subroutine execute_interface
  end interface

  interface
    !** Reads the input of simulation SimNo from input_file. self%mtk must be initialized
    !** before the call: the atom type names of the input file are converted to the type
    !** numbers of the md engine.
    !** The body is in the submodule montecarlo_read (montecarlo_read.f90).
    module subroutine read_input(self,input_file,SimNo)
      class(hmc), intent(inout), target :: self
      character(len=*), intent(in) :: input_file
      integer,          intent(in) :: SimNo
    end subroutine read_input

    !** Reads the entry "moves" of the input file into self%MC_Move, e.g.
    !**   "moves" : [{"name": "verlet", "weight": 10, "trajectory length": 5}]
    !** p0 is the root of the input file. Each move is allocated to the concrete move of
    !** that "name"; its read_params then reads the parameters.
    !** MC_Move and the moves that are already allocated are kept (only their parameters
    !** and weights are read again), so that the moves persist when the input is read
    !** once per simulation.
    !** The body is in the submodule montecarlo_read (montecarlo_read.f90).
    module subroutine read_moves(self,jCore,p0)
      class(hmc), intent(inout) :: self
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer :: p0
    end subroutine read_moves

    !** Reads the variables of the md engine self%mtk (number of atoms and of atom types,
    !** atom types, box length). Call on all ranks.
    !** The body is in the submodule montecarlo_read (montecarlo_read.f90).
    module subroutine read_from_mtk(self)
      class(hmc), intent(inout), target :: self
    end subroutine read_from_mtk

    !** Properties of the present configuration of the md engine, into self%trial: the largest
    !** cluster, the order parameters of its atoms, the largest crystal in it, and the
    !** collective variables.
    !** Call on all ranks: the neighbor lists and the positions are gathered from all the
    !** ranks of the md engine. The results are filled on rank 0 only.
    !** The body is in the submodule montecarlo_properties (montecarlo_properties.f90).
    module subroutine compute_properties(self)
      class(hmc), intent(inout), target :: self
    end subroutine compute_properties

    !** Bias of a configuration with the properties p, in units of kT:
    !**   kn (cluster size - n0)^2 + km (crystal size - m0)^2
    !**     + sum over the collective variables of k_cv (value - cv0)^2
    !** The body is in the submodule montecarlo_properties (montecarlo_properties.f90).
    module function compute_bias(self,p) result(bias)
      class(hmc), intent(in) :: self
      type(properties), intent(in) :: p
      real(pr) :: bias
    end function compute_bias

    !** Writes the properties of the current configuration and its bias to the log file
    !** (rank 0), every display_frequency moves: the sizes of the cluster and of the
    !** crystal, the collective variables, the bias. acceptance: fraction of the moves of
    !** the first type that were accepted.
    !** The body is in the submodule montecarlo_output (montecarlo_output.f90).
    module subroutine print_log(self,move_no,acceptance)
      class(hmc), intent(in) :: self
      integer, intent(in) :: move_no
      real(pr), intent(in) :: acceptance
    end subroutine print_log

    !** Writes the properties of the current configuration and its bias to the unformatted
    !** file cls_data (rank 0), as one record: cluster size, crystal size, number of
    !** collective variables (integers), their values and the bias (real(pr))
    !** The body is in the submodule montecarlo_output (montecarlo_output.f90).
    module subroutine save_properties(self)
      class(hmc), intent(in) :: self
    end subroutine save_properties

    !** Writes the present configuration of the md engine to the dump file in xyz format,
    !** every dump_frequency moves; never if dump_frequency is zero. The atoms are named
    !** by their type in the force field.
    !** Call on all ranks: the positions are gathered from all the ranks of the md engine.
    !** The file is written on rank 0.
    !** The body is in the submodule montecarlo_output (montecarlo_output.f90).
    module subroutine dump(self,move_no)
      class(hmc), intent(inout) :: self
      integer, intent(in) :: move_no
    end subroutine dump
  end interface

  public :: hmc, properties, base_move, move_container
contains
  !====================================================================================================
  !** Reads the input of simulation SimNo from input_file, opens the files of the
  !** simulation and computes the properties of the starting configuration.
  !** Before the call, self%mtk must be initialized.
  subroutine init(self,input_file,communicator,rank,SimNo)
    class(hmc), intent(inout), target :: self
    character(len=*), intent(in) :: input_file
    type(MPI_comm), intent(in) :: communicator
    integer, intent(in) :: rank, SimNo

    character(len=20) :: log_file, cls_file, dump_file
    integer :: i

    self%communicator=communicator
    self%rank=rank
    self%SimNo=SimNo

    !** read the input file
    call self%read_input(input_file,SimNo)

    !** read variables from md engine
    call self%read_from_mtk

    !** what the collective variables prepare once (on all ranks)
    do i=1,size(self%cv)
      call self%cv(i)%cv%init(self%mtk)
    end do

    !** properties and bias of the starting configuration (on all ranks)
    call self%compute_properties
    self%current=self%trial
    self%bias=self%compute_bias(self%current)

    !** Configure filenames
    if(SimNo < 10)then
      write(log_file,'(a,i1)')'SimulationLog.',SimNo
      write(cls_file,'(a,i1)')'cls_data.',SimNo
      write(dump_file,'(a,i1,a)')'dump.',SimNo,'.xyz'
    elseif(SimNo < 100)then
      write(log_file,'(a,i2)')'SimulationLog.',SimNo
      write(cls_file,'(a,i2)')'cls_data.',SimNo
      write(dump_file,'(a,i2,a)')'dump.',SimNo,'.xyz'
    elseif(SimNo < 1000)then
      write(log_file,'(a,i3)')'SimulationLog.',SimNo
      write(cls_file,'(a,i3)')'cls_data.',SimNo
      write(dump_file,'(a,i3,a)')'dump.',SimNo,'.xyz'
    else
      write(log_file,'(a,i4)')'SimulationLog.',SimNo
      write(cls_file,'(a,i4)')'cls_data.',SimNo
      write(dump_file,'(a,i4,a)')'dump.',SimNo,'.xyz'
    end if
    ! create a log file and cls_file
    if(rank == 0)then
      open(newunit=self%cls_unit,file=trim(cls_file),form='unformatted',action='write')
      open(newunit=self%log_unit,file=trim(log_file),action='write')
      open(newunit=self%dump_unit,file=trim(dump_file),action='write')
    end if

    !** first line of the log, for the starting configuration (the files must be open)
    if(rank==0)call self%print_log(0,0._pr)

    !** store the starting configuration: a rejected move returns to the last saved state
    call self%mtk%save_state
  end subroutine init

  !====================================================================================================
  !** Simulation Cycle
  !====================================================================================================
  subroutine execute(self)
    class(hmc), intent(inout), target :: self

    integer :: move_no, m, ierror
    real(dp) :: xrnd
    real(pr) :: acceptance

    associate(mtk=>self%mtk, MC_Move=>self%MC_Move, n_move_types=>self%n_move_types, rank=>self%rank, &
              communicator=>self%communicator)
      do move_no=1,self%number_of_moves
        !** Stochastic move selection (skip periodic moves)
        !** the random numbers of the md engine differ between the ranks: draw on rank 0
        if(rank == 0)xrnd=real(mtk%random_number(),dp)
        call MPI_Bcast(xrnd, 1, MPI_DOUBLE_PRECISION, 0, communicator, ierror)
        do m=1,n_move_types
          if(MC_Move(m)%move%frequency > 0) cycle
          if(xrnd < MC_Move(m)%weight)exit
        end do
        m = min(m, n_move_types)
        do while(MC_Move(m)%move%frequency > 0 .and. m > 1)
          m = m - 1
        end do
        call MC_Move(m)%move%execute(self)

        !** Periodic moves: all replicas call together at fixed intervals
        do m=1,n_move_types
          if(MC_Move(m)%move%frequency > 0) then
            if(mod(move_no, MC_Move(m)%move%frequency) == 0) &
              call MC_Move(m)%move%execute(self)
          end if
        end do

        !** Print log file
        if(rank==0)then
          !** the log shows the acceptance of the moves of the first type
          acceptance=0._pr
          if(MC_Move(1)%move%n_moves > 0) &
            acceptance=real(MC_Move(1)%move%n_accpt,pr)/real(MC_Move(1)%move%n_moves,pr)
          call self%print_log(move_no,acceptance)
        end if
        !** Print dump file (on all ranks: the positions are gathered from all of them)
        call self%dump(move_no)
      end do
    end associate
  end subroutine execute

  !====================================================================================================
  !** Writes the final configuration to config_file and closes the files of the simulation
  subroutine finalize(self,config_file)
    class(hmc), intent(inout), target :: self
    character(len=*), intent(in) :: config_file

    integer :: m

    call self%mtk%write_config(trim(config_file))

    !** close files
    if(self%rank == 0)then
      close(self%cls_unit)
      close(self%log_unit)
      close(self%dump_unit)
    end if
    !** Reset move statistics
    do m=1,self%n_move_types
      self%MC_Move(m)%move%n_moves=0
      self%MC_Move(m)%move%n_accpt=0
    end do

  end subroutine finalize

end module montecarlo
