module montecarlo
  use mpi_f08 , only: MPI_comm, MPI_Bcast, MPI_DOUBLE_PRECISION
  use md_mtk, only: md_system, dp
  use system_module, only: base_system
  use mcmoves, only: n_move_types, MC_Move
  implicit none
  public

contains
  !====================================================================================================
  !** mtk is the md engine, already initialized by the caller
  subroutine HMC_simulation(mtk,communicator,rank,SimNo,system)
    type(md_system), intent(inout) :: mtk
    type(MPI_comm), intent(in) :: communicator
    integer, intent(in) :: rank, SimNo
    class(base_system), intent(inout), allocatable, target :: system

    integer :: move_no, m, ierror
    real(dp) :: xrnd

    character(len=20) :: log_file, cls_file, dump_file
    character(len=32) :: config_file
    integer :: log_unit, cls_unit, dump_unit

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
      open(newunit=cls_unit,file=trim(cls_file),form='unformatted',action='write')
      open(newunit=log_unit,file=trim(log_file),action='write')
      open(newunit=dump_unit,file=trim(dump_file),action='write')
    end if

    !** store the starting configuration: a rejected move returns to the last saved state
    call mtk%save_state

    !** read variables from md engine
    call system%read_from_mtk(mtk)
    !** perform initial calculations
    if(rank==0)call system%initial_calculations(log_unit)
    !===================================================================================================
    !** Simulation Cycle
    !===================================================================================================
    do move_no=1,system%number_of_moves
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
      call MC_Move(m)%move%execute(mtk,rank,communicator,system,cls_unit)

      !** Periodic moves: all replicas call together at fixed intervals
      do m=1,n_move_types
        if(MC_Move(m)%move%frequency > 0) then
          if(mod(move_no, MC_Move(m)%move%frequency) == 0) &
            call MC_Move(m)%move%execute(mtk,rank,communicator,system,cls_unit)
        end if
      end do

      !** Print dump and log files
      if(rank==0)then
        call system%print_log(log_unit,move_no)
        call system%dump(dump_unit,move_no)
      end if
    end do

    !** Save final config
    if(SimNo < 10)then
      write(config_file,'(a,i1,a)')'config_final.',SimNo,'.json'
    elseif(SimNo < 100)then
      write(config_file,'(a,i2,a)')'config_final.',SimNo,'.json'
    elseif(SimNo < 1000)then
      write(config_file,'(a,i3,a)')'config_final.',SimNo,'.json'
    else
      write(config_file,'(a,i4,a)')'config_final.',SimNo,'.json'
    end if
    call mtk%write_config(trim(config_file))

    !** close files
    if(rank == 0)then
      close(cls_unit)
      close(log_unit)
      close(dump_unit)
    end if
    !** Reset move statistics
    do m=1,n_move_types
      MC_Move(m)%move%n_moves=0
      MC_Move(m)%move%n_accpt=0
    end do

  end subroutine HMC_simulation

end module montecarlo

