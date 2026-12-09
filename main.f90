program main
  use mpi_f08 , only: MPI_Init, MPI_Comm_rank, MPI_Comm_size, MPI_Finalize, MPI_comm, MPI_COMM_WORLD, MPI_Comm_Split, MPI_Barrier
  use md_mtk, only: md_system
  use montecarlo, only: HMC_simulation
  use input, only: ReadMPIConfig, ReadInput, SetMDInput
  use system_module, only: base_system

  implicit none

  type(MPI_comm) :: communicator
  integer :: ierror, rank, nprocs
  integer :: NumberOfSimulations, NumberOfCores
  integer :: SimNo,MyRank
  integer :: color,key
  character(len=20) :: sim_type
  character(len=64) :: md_input
  class(base_system), allocatable, target :: sim
  !** the md engine: only one can exist in a process
  type(md_system) :: mtk

  call MPI_Init (ierror)
  call MPI_Comm_rank (MPI_COMM_WORLD, rank, ierror)
  call MPI_Comm_size (MPI_COMM_WORLD, nprocs, ierror)

  call ReadMPIConfig('input.json', sim_type, NumberOfSimulations)

  select case(trim(sim_type))
  case ('parallel')
    !** Split the communicator for each simulation
    NumberOfCores=nprocs/NumberOfSimulations
    color=rank/NumberOfCores
    key=mod(rank,NumberOfCores)
    call MPI_Comm_Split(MPI_COMM_WORLD,color,key,communicator,ierror)

    !** Perform the HMC simulation
    SimNo=color+1
    MyRank=key
    call ReadInput('input.json', SimNo, sim)
    !** each simulation can start from its own configuration ("config file" in input.json):
    !** rank 0 of the simulation writes its md input file, then all its ranks read it
    call SetMDInput('input.json', SimNo, 'md.json', MyRank == 0, md_input)
    call MPI_Barrier(communicator, ierror)
    call mtk%init(trim(md_input),communicator)
    call HMC_simulation(mtk,communicator,MyRank,SimNo,sim)
  case ('sequential')
    !** the md engine is initialized once: each simulation starts from the configuration
    !** in which the previous one ended
    !** (the "config file" of the first simulation, if it has one)
    call SetMDInput('input.json', 1, 'md.json', rank == 0, md_input)
    call MPI_Barrier(MPI_COMM_WORLD, ierror)
    call mtk%init(trim(md_input),MPI_COMM_WORLD)
    do SimNo=1,NumberOfSimulations

      if(allocated(sim)) deallocate(sim)
      call ReadInput('input.json', SimNo, sim)
      call HMC_simulation(mtk,MPI_COMM_WORLD,rank,SimNo,sim)
    end do
  end select

  !** close MPI
  call MPI_Finalize(ierror)

end program main
