module replica_exchange
  use mpi_f08, only: MPI_Bcast, MPI_Comm, MPI_COMM_WORLD, MPI_Datatype, MPI_REAL, MPI_DOUBLE_PRECISION, &
                     MPI_LOGICAL, MPI_INTEGER, MPI_STATUS_IGNORE, &
                     MPI_Comm_rank, MPI_Comm_size, MPI_Sendrecv, MPI_Send, MPI_Recv, &
                     MPI_Gather
  use md_mtk, only: md_system, pr, dp
  use json_module, only: json_core, json_value
  use mcmoves, only: base_move
  use system_module, only: base_system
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

  subroutine execute(self, mtk, rank, communicator, system, cls_unit)
    class(replica_exchange_move), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    integer, intent(in) :: rank
    type(MPI_comm), intent(in) :: communicator
    class(base_system), intent(inout), target :: system
    integer, intent(in) :: cls_unit

    real(pr), dimension(:), allocatable :: partner_xdata
    real(pr), dimension(:), allocatable :: rx, ry, rz
    integer,  allocatable :: all_config_ids(:), window_of_config(:)

    real(pr) :: delta
    real(dp) :: xrnd
    real(pr) :: partner_bias, my_new_bias, partner_new_bias
    type(MPI_Datatype) :: MPI_PR
    logical :: accpt, bias_valid, partner_bias_valid, has_partner, i_am_lower
    integer :: ierror, natoms, natoms3
    integer :: world_rank, nprocs, sub_size
    integer :: SimNo, n_sims, partner_SimNo, partner_world_rank
    integer :: partner_config_id
    integer :: k, c

    !** Step 1: Increment counter and determine simulation identity
    self%n_moves = self%n_moves + 1
    natoms  = system%n_atoms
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

    !** Step 3: Cross-replica exchange (rank 0 only, if has_partner)
    if (rank == 0 .and. has_partner) then

      !** Exchange current biases V_i(x_i) <-> V_j(x_j)
      call MPI_Sendrecv(system%bias,  1, MPI_PR, partner_world_rank, 101, &
                        partner_bias, 1, MPI_PR, partner_world_rank, 101, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)

      !** Exchange config_id labels (origin window of each replica's current configuration)
      call MPI_Sendrecv(self%config_id,  1, MPI_INTEGER, partner_world_rank, 107, &
                        partner_config_id, 1, MPI_INTEGER, partner_world_rank, 107, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)

      !** Exchange coordinates (system%xdata is the current configuration, kept on rank 0)
      allocate(partner_xdata(natoms3))
      call MPI_Sendrecv(system%xdata, natoms3, MPI_PR, partner_world_rank, 102, &
                        partner_xdata, natoms3, MPI_PR, partner_world_rank, 102, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)

      !** Exchange partner's pre-computed properties and evaluate OWN bias on them
      call system%exchange_current_for_bias(partner_world_rank, my_new_bias, bias_valid)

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
          delta = my_new_bias + partner_new_bias - system%bias - partner_bias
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
    if (rank == 0) call system%save_properties(cls_unit)

    !** Step 4: Broadcast decision to all ranks in sub-communicator (verlet.f90:114 pattern)
    call MPI_Bcast(accpt, 1, MPI_LOGICAL, 0, communicator, ierror)

    if (accpt) then
      !** Give the partner's configuration to the md engine — collective across sub-communicator.
      !** The positions are read on rank 0 only.
      allocate(rx(natoms), ry(natoms), rz(natoms))
      if (rank == 0) then
        rx = partner_xdata(1::3)
        ry = partner_xdata(2::3)
        rz = partner_xdata(3::3)
      end if
      !** set_positions assigns the atoms to the ranks and recomputes forces and energy
      call mtk%set_positions(rx, ry, rz)
      !** the new configuration becomes the one a rejected verlet move returns to
      call mtk%save_state

      if (rank == 0) then
        !** compute_properties and compute_bias already called on partner_xdata in Step 3;
        !   update_properties copies system%new -> system%current to finalise the state
        call system%update_properties
        !** the current configuration is kept on rank 0
        call move_alloc(partner_xdata, system%xdata)
      end if

      deallocate(rx, ry, rz)

    else
      !** Rejected: clean up coord array allocated on rank 0 during the exchange
      if (rank == 0 .and. has_partner) deallocate(partner_xdata)
    end if

  end subroutine execute

end module replica_exchange
