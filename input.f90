module input
  use json_module, only: json_file, json_core, json_value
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
    integer :: var_type
    logical :: is_found

    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(input_file))
    call json%get_core(jCore)
    call json%get(p0)

    call jCore%get(p0, "sim_type", sim_type_tmp)
    sim_type = sim_type_tmp

    !** one member of "umbrella sampling" per simulation
    call jCore%get(p0, "umbrella sampling", p1, is_found)
    if(.not. is_found)then
      write(0,'(3a)')' Error: entry "umbrella sampling" not found in ',trim(input_file)
      error stop
    end if
    call jCore%info(p1, var_type=var_type, n_children=n_sims)
    if(var_type /= 3 .or. n_sims == 0)then    ! 3 is json_array of json-fortran
      write(0,'(a)')' Error: "umbrella sampling" must be an array with one member per simulation'
      error stop
    end if

    call json%destroy()
  end subroutine ReadMPIConfig

  !** Gives the name of the md input file for simulation SimNo.
  !** If input_file has the entry "config files", an array with one file name per
  !** simulation, e.g.
  !**   "config files" : ["config.1.json", "config.2.json"]
  !** the md engine has to start simulation SimNo from member SimNo: a copy of md_file
  !** with its "Config file" replaced is written to md.<SimNo>.json, and that name is
  !** returned in md_input. Otherwise md_input is md_file itself.
  !** Call on all ranks; the file is written only where write_file is true (one rank).
  !** The other ranks must not read it before it is written (MPI_Barrier in the caller).
  subroutine SetMDInput(input_file, SimNo, md_file, write_file, md_input)
    character(len=*), intent(in) :: input_file, md_file
    integer,          intent(in) :: SimNo
    logical,          intent(in) :: write_file
    character(len=*), intent(out) :: md_input

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0
    character(len=:), dimension(:), allocatable :: config_files
    character(len=:), allocatable :: config_file
    integer, dimension(:), allocatable :: ilen
    logical :: is_found, lexist

    !** configuration file of this simulation, if any
    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(input_file))
    call json%get_core(jCore)
    call json%get(p0)
    call jCore%get(p0, "config files", config_files, ilen, is_found)
    call json%destroy()

    if(.not. is_found)then
      md_input=md_file
      return
    end if
    if(SimNo > size(config_files))then
      write(0,'(a,i0)')' Error: "config files" has no member for simulation ',SimNo
      error stop
    end if
    config_file=trim(config_files(SimNo))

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

end module input
