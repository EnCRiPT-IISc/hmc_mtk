module input
  use json_module, only: json_file, json_core, json_value
  implicit none
  public
  save

contains
  !** Reads from input_file what main needs before a simulation is set up:
  !**   sim_type    "sim_type": "parallel" or "sequential"
  !**   n_sims      number of simulations: the number of members of "umbrella sampling"
  !**   md_prefix   "md input prefix": the input file of the md engine for simulation
  !**               SimNo is <md_prefix>.<SimNo>.json (see MDInputName)
  subroutine ReadMPIConfig(input_file, sim_type, n_sims, md_prefix)
    character(len=*),  intent(in)  :: input_file
    character(len=20), intent(out) :: sim_type
    integer,           intent(out) :: n_sims
    character(len=:), allocatable, intent(out) :: md_prefix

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

    call jCore%get(p0, "md input prefix", md_prefix, is_found)
    if(is_found)then
      md_prefix=trim(adjustl(md_prefix))
      is_found=(len(md_prefix) > 0)
    end if
    if(.not. is_found)then
      write(0,'(3a)')' Error: entry "md input prefix" not found in ',trim(input_file)
      error stop
    end if

    call json%destroy()
  end subroutine ReadMPIConfig

  !** Name of the input file of the md engine for simulation SimNo: <md_prefix>.<SimNo>.json,
  !** e.g. md.1.json for the prefix "md"
  function MDInputName(md_prefix, SimNo) result(md_input)
    character(len=*), intent(in) :: md_prefix
    integer,          intent(in) :: SimNo
    character(len=:), allocatable :: md_input

    character(len=12) :: c1

    write(c1,'(i0)')SimNo
    md_input=trim(md_prefix)//'.'//trim(c1)//'.json'
  end function MDInputName

  !** Checks that the input files of the md engine of simulations 1 .. n_sims agree on
  !** what the simulations must have in common: the same "Forcefield file" and "Cutoff
  !** distance" as the file of simulation 1 (a replica exchange assumes the same
  !** potential energy in all simulations). The files must exist. consistent is false,
  !** and a message is written for every difference, if they do not agree or if a file
  !** lacks one of the two entries.
  !** "Temperature" is not compared: it has no effect, as the velocities are drawn at
  !** the temperature of the hmc input file.
  subroutine CompareMDInputs(md_prefix, n_sims, consistent)
    character(len=*), intent(in)  :: md_prefix
    integer,          intent(in)  :: n_sims
    logical,          intent(out) :: consistent

    type(json_file) :: json
    character(len=:), allocatable :: forcefield, forcefield_1
    real(kind(1.d0)) :: cutoff, cutoff_1
    logical :: found(2)
    integer :: k

    consistent=.true.
    do k=1,n_sims
      call json%initialize(case_sensitive_keys=.false.)
      call json%load_file(MDInputName(md_prefix,k))
      call json%get("Forcefield file", forcefield, found(1))
      call json%get("Cutoff distance", cutoff, found(2))
      call json%destroy()

      if(.not. found(1))call complain('"Forcefield file" not found')
      if(.not. found(2))call complain('"Cutoff distance" not found')
      if(.not. all(found))cycle

      if(k == 1)then
        forcefield_1=forcefield
        cutoff_1=cutoff
      else if(allocated(forcefield_1))then
        if(trim(forcefield) /= trim(forcefield_1)) &
          call complain('"Forcefield file" differs from that of '//MDInputName(md_prefix,1))
        if(cutoff /= cutoff_1) &
          call complain('"Cutoff distance" differs from that of '//MDInputName(md_prefix,1))
      end if
    end do

  contains
    subroutine complain(message)
      character(len=*), intent(in) :: message
      write(0,'(4a)')' Error: ',MDInputName(md_prefix,k),': ',message
      consistent=.false.
    end subroutine complain
  end subroutine CompareMDInputs

  !** Name of the file to which the final configuration of simulation SimNo is written.
  !**   parallel:    config_final.<SimNo>.json
  !**   sequential:  the name of the starting configuration ("Config file" of md_input,
  !**                the input file of the md engine) with "<SimNo>." inserted before the
  !**                suffix .json, e.g. config.json gives config.2.json for simulation 2
  function FinalConfigName(sim_type, md_input, SimNo) result(config_file)
    character(len=*), intent(in) :: sim_type, md_input
    integer,          intent(in) :: SimNo
    character(len=:), allocatable :: config_file

    type(json_file) :: json
    character(len=:), allocatable :: start_file
    character(len=12) :: c1
    integer :: n
    logical :: is_found

    write(c1,'(i0)')SimNo
    if(trim(sim_type) /= 'sequential')then
      config_file='config_final.'//trim(c1)//'.json'
      return
    end if

    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(md_input))
    call json%get("Config file", start_file, is_found)
    call json%destroy()
    if(.not. is_found)then
      write(0,'(3a)')' Error: "Config file" not found in ',trim(md_input)
      error stop
    end if

    start_file=trim(start_file)
    n=len(start_file)
    if(n > 5)then
      if(start_file(n-4:n) == '.json')then
        config_file=start_file(1:n-4)//trim(c1)//'.json'
        return
      end if
    end if
    !** a name without the suffix .json
    config_file=start_file//'.'//trim(c1)
  end function FinalConfigName

end module input
