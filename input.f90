module input
  use md_mtk, only: pr
  use json_module, only: json_file, json_core, json_value
  use system_module, only: base_system
  use mcmoves, only: MC_Move, n_move_types
  use nacl_module, only: nacl_system
  use verlet, only: verlet_move
  use replica_exchange, only: replica_exchange_move
  implicit none
  public
  save

contains
  subroutine ReadMPIConfig(input_file, sim_type, n_sims)
    character(len=*),  intent(in)  :: input_file
    character(len=20), intent(out) :: sim_type
    integer,           intent(out) :: n_sims

    type(json_file)  :: json
    type(json_core)  :: jCore
    type(json_value), pointer :: p0, p1
    character(len=:), allocatable :: sim_type_tmp

    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(input_file))
    call json%get_core(jCore)
    call json%get(p0)

    call jCore%get(p0, "sim_type", sim_type_tmp)
    sim_type = sim_type_tmp

    call jCore%get(p0, "simulations", p1)
    call jCore%info(p1, n_children=n_sims)

    call json%destroy()
  end subroutine ReadMPIConfig

  !** Gives the name of the md input file for simulation SimNo.
  !** If simulation SimNo has a "config file" in input_file, the md engine has to start
  !** from that configuration: a copy of md_file with its "Config file" replaced is
  !** written to md.<SimNo>.json, and that name is returned in md_input. Otherwise
  !** md_input is md_file itself.
  !** Call on all ranks; the file is written only where write_file is true (one rank).
  !** The other ranks must not read it before it is written (MPI_Barrier in the caller).
  subroutine SetMDInput(input_file, SimNo, md_file, write_file, md_input)
    character(len=*), intent(in) :: input_file, md_file
    integer,          intent(in) :: SimNo
    logical,          intent(in) :: write_file
    character(len=*), intent(out) :: md_input

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0, p1, p2
    character(len=:), allocatable :: config_file
    logical :: is_found, lexist

    !** configuration file of this simulation, if any
    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(input_file))
    call json%get_core(jCore)
    call json%get(p0)
    call jCore%get(p0, "simulations", p1)
    call jCore%get_child(p1, SimNo, p2)
    call jCore%get(p2, "config file", config_file, is_found)
    call json%destroy()

    if(.not. is_found)then
      md_input=md_file
      return
    end if

    write(md_input,'(a,i0,a)')'md.',SimNo,'.json'
    if(.not. write_file)return

    inquire(file=config_file, exist=lexist)
    if(.not. lexist)then
      write(0,'(a,i0,3a)')' Error: config file of simulation ',SimNo,' not found: "',config_file,'"'
      error stop
    end if

    !** copy of the md input file with the new configuration file
    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(md_file))
    call json%update("Config file", config_file, is_found)
    if(.not. is_found)then
      write(0,'(3a)')' Error: "Config file" not found in ',trim(md_file)
      error stop
    end if
    call json%print(trim(md_input))
    call json%destroy()
  end subroutine SetMDInput

  subroutine ReadInput(input_file, SimNo, system)
    character(len=*), intent(in) :: input_file
    integer,          intent(in) :: SimNo
    class(base_system), intent(inout), allocatable, target :: system

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0, p1, p2

    !** get handle to json file
    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(input_file))
    call json%get_core(jCore)
    call json%get(p0)

    !** Allocate system
    register_system:block
      character(len=:), allocatable :: system_name

      call jCore%get(p0, "system", system_name)
      select case(trim(system_name))
      case ('nacl')
        if(.not. allocated(system))allocate(nacl_system :: system)
      end select
    end block register_system

    !** Navigate to simulations(SimNo) for per-window params
    call jCore%get(p0, "simulations", p1)
    call jCore%get_child(p1, SimNo, p2)
    call system%read_params(jCore, p2)

    !** Read simulation settings
    call jCore%get(p0,"temperature",system%temperature)
    call jCore%get(p0,"number of moves",system%number_of_moves)
    call jCore%get(p0,"display frequency",system%display_frequency)
    call jCore%get(p0,"dump frequency",system%dump_frequency)

    !** set mc moves
    register_moves:block
      integer :: m
      character(len=:), allocatable :: move

      call jCore%get(p0,"moves",p1)
      call jCore%info(p1,n_children=n_move_types)
      if(.not. allocated(MC_Move))allocate(MC_Move(n_move_types))
      do m=1,n_move_types
        call jCore%get_child(p1,m,p2)

        call jCore%get(p2,"name",move)
        select case(trim(move))
        case ('verlet')
          if(.not. allocated(MC_Move(m)%move))allocate(verlet_move :: MC_Move(m)%move)
        case ('replica exchange')
          if(.not. allocated(MC_Move(m)%move))allocate(replica_exchange_move :: MC_Move(m)%move)
        end select

        call MC_Move(m)%move%read_params(jCore,p2)

        !** Periodic moves (frequency>0) are not part of the stochastic pool
        if (MC_Move(m)%move%frequency == 0) then
          call jCore%get(p2,"weight",MC_Move(m)%weight)
          if(m>1) MC_Move(m)%weight = MC_Move(m)%weight + MC_Move(m-1)%weight
        else
          if(m>1) MC_Move(m)%weight = MC_Move(m-1)%weight   ! carry cumul, no addition
        end if
      end do
      !** normalize stochastic weights by last cumulative value
      if(MC_Move(n_move_types)%weight > 0._pr) &
        MC_Move%weight = MC_Move%weight / MC_Move(n_move_types)%weight

    end block register_moves

    call json%destroy()
  end subroutine ReadInput

end module input
