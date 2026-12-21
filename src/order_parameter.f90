module order_parameter
  use md_mtk, only: md_system, pr
  use json_module, only: json_core, json_value
  implicit none
  public

  integer, parameter :: strlen=32

  !** An order parameter. The concrete order parameters extend base_op; they hold their
  !** own parameters and values (which are real for some order parameters and integer
  !** for others) and provide read_params, compute and get_values.
  type, abstract :: base_op
    !** value of "type" in the input file, e.g. "lq4"
    character(len=strlen) :: type=''
    !** true for an order parameter that also finds pairs of connected atoms and gives
    !** them through get_pairs (it sets this in its read_params and overrides get_pairs)
    logical :: provides_pairs=.false.
  contains
    procedure :: init
    procedure :: get_pairs
    procedure(read_params_interface), deferred :: read_params
    procedure(compute_interface), deferred :: compute
    procedure(get_values_interface), deferred :: get_values
  end type base_op

  abstract interface
    !** Reads the parameters of the order parameter from its definition p0 in the input
    !** file. mtk is needed to convert atom type names to type numbers (mtk%type_index).
    subroutine read_params_interface(self,mtk,jCore,p0)
      import
      class(base_op), intent(inout) :: self
      type(md_system), intent(in) :: mtk
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer :: p0
    end subroutine read_params_interface

    !** Computes the order parameter of the atoms i (atom ID) with flag(i) true; flag has
    !** one element per atom. The caller passes cluster_flag of the module cluster.
    subroutine compute_interface(self,mtk,flag)
      import
      class(base_op), intent(inout) :: self
      type(md_system), intent(inout) :: mtk
      logical, dimension(:), intent(in) :: flag
    end subroutine compute_interface

    !** Returns the values of the order parameter as real numbers, whatever their kind in
    !** the concrete order parameter: x(i) is the value of atom i (atom ID), as computed
    !** by the last call of compute. x must have one element per atom.
    subroutine get_values_interface(self,x)
      import
      class(base_op), intent(in) :: self
      real(pr), dimension(:), intent(out) :: x
    end subroutine get_values_interface
  end interface

  type :: op_container
    class(base_op), allocatable :: op
  end type op_container

  interface
    !** Reads the order parameters of the entry key of the input file, e.g. for key="OP":
    !**   "OP" : [{"type": "lq4", "center_type": ["Na", "Cl"], "neighbor_type": ["Na", "Cl"], "rcut": 4.0}]
    !** p0 is the root of the input file. The entry is an array of definitions, or a single
    !** definition. ops is allocated with one element per definition: the element is
    !** allocated to the concrete order parameter of that "type", and init then reads its
    !** parameters. mtk must be initialized before the call.
    !** The body is in the submodule order_parameter_read (order_parameter_read.f90),
    !** which can name the concrete order parameters: they are defined in modules that
    !** use this one.
    module subroutine read_ops(jCore,p0,key,mtk,ops)
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer :: p0
      character(len=*), intent(in) :: key
      type(md_system), intent(in) :: mtk
      type(op_container), dimension(:), allocatable, intent(out) :: ops
    end subroutine read_ops
  end interface

contains
  !** Initializes an order parameter from its definition p0 in the input file, e.g.
  !**   {"type": "lq4", "center_type": ["Na", "Cl"], "neighbor_type": ["Na", "Cl"], "rcut": 4.0}
  !** "type" is read here; the other parameters are read by read_params of the concrete
  !** order parameter.
  subroutine init(self,mtk,jCore,p0)
    class(base_op), intent(inout) :: self
    type(md_system), intent(in) :: mtk
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0

    self%type=read_op_type(jCore,p0)
    call self%read_params(mtk,jCore,p0)
  end subroutine init

  !** Pairs of connected atoms found by the last call of compute, in the form of the
  !** neighbor list of the md engine: list(first(i):first(i+1)-1) are the atoms connected
  !** to atom i (atom ID); the list is full (j for i and i for j) and first has one
  !** element more than there are atoms. Only an order parameter with provides_pairs
  !** true has pairs: it overrides this procedure.
  subroutine get_pairs(self,first,list)
    class(base_op), intent(in) :: self
    integer, dimension(:), allocatable, intent(out) :: first, list

    write(*,'(3a)')'order parameter "',trim(self%type),'" does not provide pairs'
    error stop
  end subroutine get_pairs

  !** Value of "type" in the definition p0 of an order parameter
  function read_op_type(jCore,p0) result(type)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0
    character(len=:), allocatable :: type

    logical :: is_found

    call jCore%get(p0,"type",type,is_found)
    if(.not. is_found)call stop_with('"type" not found in the definition of an order parameter')
    type=trim(adjustl(type))
    if(len(type) == 0)call stop_with('"type" of an order parameter is empty')
    if(len(type) > strlen)call stop_with('"type" of an order parameter is too long: "'//type//'"')
  end function read_op_type

  !** Reads the list of atom type names under key in the definition p0, e.g.
  !**   "center_type": ["Na", "Cl"]
  !** and converts it to the type numbers of the md engine mtk ("Atom type" of the force
  !** field file), so mtk must be initialized before the call. who names the caller in
  !** the error messages.
  subroutine read_types(jCore,p0,key,mtk,types,who)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0
    character(len=*), intent(in) :: key, who
    type(md_system), intent(in) :: mtk
    integer, dimension(:), allocatable, intent(out) :: types

    character(len=:), dimension(:), allocatable :: names
    character(len=:), allocatable :: known
    integer, dimension(:), allocatable :: ilen
    integer :: k
    logical :: is_found

    call jCore%get(p0,key,names,ilen,is_found)
    if(.not. is_found)call stop_here('"'//key//'" not found (a list of atom type names is expected)')
    if(size(names) == 0)call stop_here('"'//key//'" is empty')

    allocate(types(size(names)))
    do k=1,size(names)
      types(k)=mtk%type_index(names(k))
      if(types(k) == 0)exit
    end do
    if(k <= size(names))then
      !** the names of all atom types of the force field, each preceded by a blank
      known=''
      do k=1,mtk%natom_types()
        known=known//' '//mtk%type_name(k)
      end do
      k=findloc(types,0,1)
      call stop_here('unknown atom type "'//trim(names(k))//'" in "'//key//'" (the force field has:'//known//')')
    end if

  contains
    subroutine stop_here(message)
      character(len=*), intent(in) :: message
      write(*,'(3a)')who,': ',message
      error stop
    end subroutine stop_here
  end subroutine read_types

  subroutine stop_with(message)
    character(len=*), intent(in) :: message
    write(*,'(2a)')'order_parameter: ',message
    error stop
  end subroutine stop_with

end module order_parameter
