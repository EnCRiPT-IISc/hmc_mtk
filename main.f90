program main
  use mpi_f08 , only: MPI_Init, MPI_Comm_rank, MPI_Comm_size, MPI_Finalize, MPI_comm, MPI_COMM_WORLD, MPI_Comm_Split, MPI_Barrier
  use montecarlo, only: hmc
  use input, only: ReadMPIConfig, SetMDInput

  implicit none

  type(MPI_comm) :: communicator
  integer :: ierror, rank, nprocs
  integer :: NumberOfSimulations, NumberOfCores
  integer :: SimNo,MyRank
  integer :: color,key
  character(len=20) :: sim_type
  character(len=64) :: md_input
  !** the simulation; it holds the md engine, of which only one can exist in a process
  type(hmc), target :: sim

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
    !** each simulation can start from its own configuration ("config files" in input.json):
    !** rank 0 of the simulation writes its md input file, then all its ranks read it
    call SetMDInput('input.json', SimNo, 'md.json', MyRank == 0, md_input)
    call MPI_Barrier(communicator, ierror)
    call sim%mtk%init(trim(md_input),communicator)
    !** after mtk%init: the input names atom types of the md engine
    call sim%init('input.json',communicator,MyRank,SimNo)
    call sim%execute
    call sim%finalize
  case ('sequential')
    !** the md engine is initialized once: each simulation starts from the configuration
    !** in which the previous one ended
    !** (the first member of "config files", if input.json has that entry)
    call SetMDInput('input.json', 1, 'md.json', rank == 0, md_input)
    call MPI_Barrier(MPI_COMM_WORLD, ierror)
    call sim%mtk%init(trim(md_input),MPI_COMM_WORLD)
    do SimNo=1,NumberOfSimulations
      call sim%init('input.json',MPI_COMM_WORLD,rank,SimNo)
      call sim%execute
      call sim%finalize
    end do
  end select

  !** close MPI
  call MPI_Finalize(ierror)

end program main
