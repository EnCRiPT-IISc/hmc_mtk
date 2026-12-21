module replica_exchange
  use mpi_f08, only: MPI_Bcast, MPI_Comm, MPI_COMM_WORLD, MPI_Datatype, MPI_REAL, MPI_DOUBLE_PRECISION, &
                     MPI_LOGICAL, MPI_INTEGER, MPI_STATUS_IGNORE, &
                     MPI_Comm_rank, MPI_Comm_size, MPI_Sendrecv, MPI_Send, MPI_Recv, &
                     MPI_Gather
  use md_mtk, only: pr, dp
  use json_module, only: json_core, json_value
  use montecarlo, only: hmc, base_move, properties
  implicit none
  private

  type, extends(base_move) :: replica_exchange_move
    integer :: trace_unit = 0   ! file unit for config_trace (world rank 0 only)
    integer :: config_id  = 0   ! 0 = not yet initialised; set to SimNo on first call
  contains
    procedure :: read_params
    procedure :: execute
  end type replica_exchange_move

  public :: replica_exchange_move

contains

  subroutine read_params(self, jCore, p0)
    class(replica_exchange_move), intent(inout) :: self
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0
    call jCore%get(p0, "frequency", self%frequency)
  end subroutine read_params

  !** Makes one move of the simulation sim: an exchange of configurations with a
  !** neighboring simulation
  subroutine execute(self, sim)
    class(replica_exchange_move), intent(inout), target :: self
    class(hmc), intent(inout), target :: sim

    real(pr), dimension(:), allocatable :: my_xdata, partner_xdata
    real(pr), dimension(:), allocatable :: rx, ry, rz
    integer,  allocatable :: all_config_ids(:), window_of_config(:)

    real(pr) :: delta
    real(dp) :: xrnd
    real(pr) :: partner_bias, my_new_bias, partner_new_bias
    real(pr) :: my_box, partner_box, box_min, box_max
    type(MPI_Datatype) :: MPI_PR
    logical :: accpt, bias_valid, partner_bias_valid, has_partner, i_am_lower
    integer :: ierror, natoms, natoms3
    integer :: world_rank, nprocs, sub_size
    integer :: SimNo, n_sims, partner_SimNo, partner_world_rank
    integer :: partner_config_id
    integer :: k, c, n_cv
    integer :: my_sizes(2), partner_sizes(2)
    type(properties) :: partner_props

    associate(mtk=>sim%mtk, rank=>sim%rank, communicator=>sim%communicator)
    !** Step 1: Increment counter and determine simulation identity
    self%n_moves = self%n_moves + 1
    natoms  = sim%natoms
    natoms3 = 3 * natoms

    !** MPI type of real(pr): pr is the precision of the md engine
    if (kind(1._pr) == kind(1._dp)) then
      MPI_PR = MPI_DOUBLE_PRECISION
    else
      MPI_PR = MPI_REAL
    end if

    call MPI_Comm_rank(MPI_COMM_WORLD, world_rank, ierror)
    call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierror)
    call MPI_Comm_size(communicator, sub_size, ierror)
    n_sims = nprocs / sub_size
    SimNo  = world_rank / sub_size + 1   ! matches main.f90: color = rank/NumberOfCores

    !** Step 2: Even-odd pairing based on n_moves parity
    !   Odd  round: pairs (1,2),(3,4),...  lower replica has odd  SimNo
    !   Even round: pairs (2,3),(4,5),...  lower replica has even SimNo
    if (mod(self%n_moves, 2) == 1) then
      if (mod(SimNo, 2) == 1) then
        partner_SimNo = SimNo + 1;  i_am_lower = .true.
      else
        partner_SimNo = SimNo - 1;  i_am_lower = .false.
      end if
    else
      if (mod(SimNo, 2) == 0) then
        partner_SimNo = SimNo + 1;  i_am_lower = .true.
      else
        partner_SimNo = SimNo - 1;  i_am_lower = .false.
      end if
    end if
    has_partner       = (partner_SimNo >= 1 .and. partner_SimNo <= n_sims)
    partner_world_rank = (partner_SimNo - 1) * sub_size   ! rank 0 of partner sub-comm

    !** Initialise config_id on first call; open config_trace on world rank 0
    if (rank == 0 .and. self%config_id == 0) then
      self%config_id = SimNo
      if (world_rank == 0) then
        open(newunit=self%trace_unit, file='config_trace', action='write')
        write(self%trace_unit, '(a)', advance='no') '# n_moves'
        do c = 1, n_sims
          write(self%trace_unit, '(a,i0,a)', advance='no') '    loc(', c, ')'
        end do
        write(self%trace_unit, *)
      end if
    end if

    accpt = .false.

    !** Positions of the current configuration, to send to the partner. The call is made
    !** on all ranks of the simulation (the md engine gathers the positions from all of
    !** them); the positions are filled on rank 0 only.
    if (has_partner) then
      allocate(rx(natoms), ry(natoms), rz(natoms))
      call mtk%positions(rx, ry, rz)
      if (rank == 0) then
        allocate(my_xdata(natoms3))
        my_xdata(1::3) = rx
        my_xdata(2::3) = ry
        my_xdata(3::3) = rz
      end if
    end if

    !** Step 3: Cross-replica exchange (rank 0 only, if has_partner)
    if (rank == 0 .and. has_partner) then

      !** Exchange current biases V_i(x_i) <-> V_j(x_j)
      call MPI_Sendrecv(sim%bias,     1, MPI_PR, partner_world_rank, 101, &
                        partner_bias, 1, MPI_PR, partner_world_rank, 101, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)

      !** Exchange config_id labels (origin window of each replica's current configuration)
      call MPI_Sendrecv(self%config_id,  1, MPI_INTEGER, partner_world_rank, 107, &
                        partner_config_id, 1, MPI_INTEGER, partner_world_rank, 107, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)

      !** Exchange box lengths: with a volume move the simulations have different boxes
      my_box=mtk%box_length()
      call MPI_Sendrecv(my_box,      1, MPI_PR, partner_world_rank, 110, &
                        partner_box, 1, MPI_PR, partner_world_rank, 110, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)

      !** Exchange coordinates
      allocate(partner_xdata(natoms3))
      call MPI_Sendrecv(my_xdata, natoms3, MPI_PR, partner_world_rank, 102, &
                        partner_xdata, natoms3, MPI_PR, partner_world_rank, 102, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)

      !** Exchange the properties that enter the bias (cluster and crystal sizes and
      !** collective variables of the current configurations) and evaluate OWN bias on
      !** those of the partner
      my_sizes=(/sim%current%cluster_size,sim%current%crystal_size/)
      call MPI_Sendrecv(my_sizes,      2, MPI_INTEGER, partner_world_rank, 108, &
                        partner_sizes, 2, MPI_INTEGER, partner_world_rank, 108, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)
      partner_props%cluster_size=partner_sizes(1)
      partner_props%crystal_size=partner_sizes(2)
      !** and the collective variables: both simulations have the same ones
      n_cv=size(sim%current%cv)
      allocate(partner_props%cv(n_cv))
      if (n_cv > 0) &
        call MPI_Sendrecv(sim%current%cv,   n_cv, MPI_PR, partner_world_rank, 109, &
                          partner_props%cv, n_cv, MPI_PR, partner_world_rank, 109, &
                          MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)
      my_new_bias=sim%compute_bias(partner_props)
      !** the exchange is possible only if the md engine of this simulation accepts the
      !** box of the partner's configuration (see the npt move); otherwise it is rejected
      call mtk%box_limits(box_min,box_max)
      bias_valid=(partner_box >= box_min .and. partner_box <= box_max)

      !** Exchange newly-computed biases V_i(x_j) <-> V_j(x_i) and validity flags
      call MPI_Sendrecv(my_new_bias,      1, MPI_PR, partner_world_rank, 104, &
                        partner_new_bias, 1, MPI_PR, partner_world_rank, 104, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)
      call MPI_Sendrecv(bias_valid,        1, MPI_LOGICAL, partner_world_rank, 105, &
                        partner_bias_valid, 1, MPI_LOGICAL, partner_world_rank, 105, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)

      !** H-REMD acceptance criterion
      !   U(x) cancels: all replicas share the same force field and temperature
      !   delta = V_i(x_j) + V_j(x_i) - V_i(x_i) - V_j(x_j)
      !   (bias already dimensionless; no beta factor needed — consistent with verlet.f90)
      !   Lower replica (i_am_lower) decides and sends result to partner
      if (i_am_lower) then
        if (.not. bias_valid .or. .not. partner_bias_valid) then
          accpt = .false.
        else
          delta = my_new_bias + partner_new_bias - sim%bias - partner_bias
          xrnd  = real(mtk%random_number(),dp)
          if (delta <= 0._pr) then
            accpt = .true.
          elseif (delta < 75._pr .and. xrnd < exp(-delta)) then
            accpt = .true.
          end if
        end if
        if (accpt) self%n_accpt = self%n_accpt + 1
        call MPI_Send(accpt, 1, MPI_LOGICAL, partner_world_rank, 106, MPI_COMM_WORLD, ierror)
      else
        call MPI_Recv(accpt, 1, MPI_LOGICAL, partner_world_rank, 106, MPI_COMM_WORLD, &
                      MPI_STATUS_IGNORE, ierror)
        if (accpt) self%n_accpt = self%n_accpt + 1
      end if

      !** Update config_id: on acceptance the configuration from partner's window arrives here
      if (accpt) self%config_id = partner_config_id

    end if  ! rank == 0 .and. has_partner

    !** Gather config_ids from all window-master ranks to world rank 0 and write config_trace
    allocate(all_config_ids(nprocs))
    call MPI_Gather(self%config_id, 1, MPI_INTEGER, &
                    all_config_ids, 1, MPI_INTEGER, &
                    0, MPI_COMM_WORLD, ierror)
    if (world_rank == 0) then
      allocate(window_of_config(n_sims))
      do k = 0, n_sims - 1
        window_of_config(all_config_ids(k*sub_size + 1)) = k + 1
      end do
      write(self%trace_unit, '(*(i8))') self%n_moves, (window_of_config(c), c = 1, n_sims)
      deallocate(window_of_config)
    end if
    deallocate(all_config_ids)

    !** Save properties on rank 0 (always, matching verlet.f90:111)
    if (rank == 0) call sim%save_properties

    !** Step 4: Broadcast decision to all ranks in sub-communicator (verlet.f90:114 pattern)
    call MPI_Bcast(accpt, 1, MPI_LOGICAL, 0, communicator, ierror)

    if (accpt) then
      !** Give the partner's configuration to the md engine — collective across sub-communicator.
      !** The positions are read on rank 0 only (rx, ry, rz were allocated above).
      if (rank == 0) then
        rx = partner_xdata(1::3)
        ry = partner_xdata(2::3)
        rz = partner_xdata(3::3)
      end if
      !** the box of the partner's configuration, known on rank 0, for all ranks
      call MPI_Bcast(partner_box, 1, MPI_PR, 0, communicator, ierror)
      !** set_box takes the box and the positions, assigns the atoms to the ranks and
      !** recomputes forces and energy (with an unchanged box it only sets the positions)
      call mtk%set_box(partner_box, rx, ry, rz)
      !** the new configuration becomes the one a rejected verlet move returns to
      call mtk%save_state
      !** properties of the configuration received (on all ranks of the simulation)
      call sim%compute_properties
      sim%current=sim%trial

      !** the bias of the configuration received was evaluated in Step 3
      if (rank == 0) sim%bias=my_new_bias
    end if
    end associate

  end subroutine execute

end module replica_exchange
