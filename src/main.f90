program main
  use mpi_f08 , only: MPI_Init, MPI_Comm_rank, MPI_Comm_size, MPI_Finalize, MPI_comm, MPI_COMM_WORLD, MPI_Comm_Split, &
                      MPI_Bcast, MPI_LOGICAL
  use montecarlo, only: hmc
  use input, only: ReadMPIConfig, MDInputName, FinalConfigName, CompareMDInputs

  implicit none

  type(MPI_comm) :: communicator
  integer :: ierror, rank, nprocs
  integer :: NumberOfSimulations, NumberOfCores
  integer :: SimNo,MyRank
  integer :: color,key
  character(len=20) :: sim_type
  character(len=:), allocatable :: md_prefix, md_input
  !** name of the hmc input file: the first argument of the command line
  character(len=:), allocatable :: input_file
  integer :: arg_length, arg_status
  logical :: lexist
  !** the simulation; it holds the md engine, of which only one can exist in a process
  type(hmc), target :: sim

  call MPI_Init (ierror)
  call MPI_Comm_rank (MPI_COMM_WORLD, rank, ierror)
  call MPI_Comm_size (MPI_COMM_WORLD, nprocs, ierror)

  !** the name of the hmc input file must be given on the command line, e.g.
  !**   mpirun -np 4 ./simulate input.json
  call get_command_argument(1, length=arg_length, status=arg_status)
  if(arg_status /= 0 .or. arg_length == 0)then
    if(rank == 0)then
      write(0,'(a)')' Error: the name of the input file must be given on the command line'
      write(0,'(a)')' Usage: simulate <input file>      e.g.  mpirun -np 4 ./simulate input.json'
    end if
    call MPI_Finalize(ierror)
    stop
  end if
  allocate(character(len=arg_length) :: input_file)
  call get_command_argument(1, input_file)
  inquire(file=input_file, exist=lexist)
  if(.not. lexist)then
    if(rank == 0)write(0,'(3a)')' Error: input file not found: "',input_file,'"'
    call MPI_Finalize(ierror)
    stop
  end if

  call ReadMPIConfig(input_file, sim_type, NumberOfSimulations, md_prefix)

  select case(trim(sim_type))
  case ('parallel')
    !** every simulation has its own input file of the md engine, <md_prefix>.<SimNo>.json,
    !** which names its starting configuration
    call check_md_inputs(NumberOfSimulations)

    !** Split the communicator for each simulation
    NumberOfCores=nprocs/NumberOfSimulations
    color=rank/NumberOfCores
    key=mod(rank,NumberOfCores)
    call MPI_Comm_Split(MPI_COMM_WORLD,color,key,communicator,ierror)

    !** Perform the HMC simulation
    SimNo=color+1
    MyRank=key
    md_input=MDInputName(md_prefix,SimNo)
    call sim%mtk%init(md_input,communicator)
    !** after mtk%init: the input names atom types of the md engine
    call sim%init(input_file,communicator,MyRank,SimNo)
    call sim%execute
    call sim%finalize(FinalConfigName(sim_type,md_input,SimNo))
  case ('sequential')
    !** the md engine is initialized once, from the input file of the first simulation:
    !** each simulation starts from the configuration in which the previous one ended
    call check_md_inputs(1)
    md_input=MDInputName(md_prefix,1)
    call sim%mtk%init(md_input,MPI_COMM_WORLD)
    do SimNo=1,NumberOfSimulations
      call sim%init(input_file,MPI_COMM_WORLD,rank,SimNo)
      call sim%execute
      call sim%finalize(FinalConfigName(sim_type,md_input,SimNo))
      !** a simulation that had to end early: the later ones would start from its
      !** configuration and meet the same problem
      if(sim%stop_run)then
        if(rank == 0 .and. SimNo < NumberOfSimulations) &
          write(*,'(a,i0,a)')' The simulations after number ',SimNo,' are not run.'
        exit
      end if
    end do
  end select

  !** close MPI
  call MPI_Finalize(ierror)

contains
  !** Checks that the input files of the md engine of simulations 1 .. n_sims exist, and
  !** that they name the same force field file and cutoff distance. If not,
  !** the program ends here, on all ranks, before any md engine is initialized.
  subroutine check_md_inputs(n_sims)
    integer, intent(in) :: n_sims

    integer :: k
    logical :: all_found, lexist, consistent

    all_found=.true.
    if(rank == 0)then
      do k=1,n_sims
        inquire(file=MDInputName(md_prefix,k), exist=lexist)
        if(.not. lexist)then
          write(0,'(a,i0,3a)')' Error: input file of the md engine for simulation ',k, &
                              ' not found: "',MDInputName(md_prefix,k),'"'
          all_found=.false.
        end if
      end do
      if(all_found)then
        call CompareMDInputs(md_prefix,n_sims,consistent)
        all_found=consistent
      end if
    end if
    call MPI_Bcast(all_found, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierror)
    if(.not. all_found)then
      call MPI_Finalize(ierror)
      stop
    end if
  end subroutine check_md_inputs

end program main
