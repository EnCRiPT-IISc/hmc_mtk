!** What hmc reads: the input file, with its entry "moves", and the variables of the md
!** engine. It is a submodule of montecarlo so that it can name the concrete moves
!** without montecarlo using their modules (which will use montecarlo once the moves
!** work on hmc).
submodule (montecarlo) montecarlo_read
  use json_module, only: json_file
  use verlet, only: verlet_move
  use replica_exchange, only: replica_exchange_move
  use npt, only: npt_move
  use cluster, only: read_cluster_params
  use crystal, only: read_crystal_params
  use order_parameter, only: read_ops
  use collective_variable, only: read_cvs
  implicit none

contains
  module subroutine read_input(self,input_file,SimNo)
    class(hmc), intent(inout), target :: self
    character(len=*), intent(in) :: input_file
    integer,          intent(in) :: SimNo

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0, p1, p2

    !** get handle to json file
    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(input_file))
    call json%get_core(jCore)
    call json%get(p0)

    !** The entries are read in the order in which they are written in the input file:
    !** settings of the simulation and its moves, output frequencies, cluster, order
    !** parameters, crystal, collective variables, and the bias last.
    call jCore%get(p0,"temperature",self%temperature)
    call jCore%get(p0,"number of moves",self%number_of_moves)

    !** set mc moves
    call self%read_moves(jCore,p0)

    call jCore%get(p0,"display frequency",self%display_frequency)
    call jCore%get(p0,"dump frequency",self%dump_frequency)

    !** definition of the cluster ("cluster"), the order parameters of its atoms ("OP"),
    !** and the definition of the crystal in it ("crystal")
    call read_cluster_params(jCore,p0,self%mtk)
    call read_ops(jCore,p0,"OP",self%mtk,self%cluster_op)
    call read_crystal_params(jCore,p0,self%mtk,size(self%cluster_op))

    !** the collective variables ("CV"; there may be none). They are read before the
    !** bias, whose number of parameters depends on their number.
    call read_cvs(jCore,p0,"CV",self%mtk,self%cv)

    !** parameters of the bias of this simulation: member SimNo of "umbrella sampling",
    !** which has one member per simulation. A member is an array of the four numbers
    !** kn, n0, km, m0, followed by one pair per collective variable, in the order of
    !** "CV": its force constant and its target value. With two collective variables:
    !**   "umbrella sampling" : [[0.01, 40, 0.05, 10,  0.5, 8.0,  0.0, 0.0],
    !**                          [0.01, 40, 0.05, 15,  0.5, 9.0,  0.0, 0.0]]
    !** The pairs are optional and may be given for the first collective variables only:
    !** a collective variable without a pair has a force constant of zero, which leaves
    !** it out of the bias (it is still computed and written). All the members must have
    !** the same number of numbers: a collective variable that is biased in one simulation
    !** is given a pair in all of them, with a force constant of zero where it is not.
    read_bias:block
      real(pr), dimension(:), allocatable :: params
      integer :: var_type, n_sims, n_cv, n_params, n_given, n_first, n_this, i
      logical :: is_found
      character(len=12) :: c1, c2, c3, c4, c5

      n_cv=size(self%cv)
      n_params=4+2*n_cv
      write(c1,'(i0)')SimNo
      write(c2,'(i0)')n_params
      write(c3,'(i0)')n_cv
      call jCore%get(p0,"umbrella sampling",p1,is_found)
      if(.not. is_found)call stop_input('entry "umbrella sampling" not found')
      call jCore%info(p1,var_type=var_type,n_children=n_sims)
      if(var_type /= 3)call stop_input('"umbrella sampling" must be an array with one member per simulation')    ! 3 is json_array of json-fortran
      if(SimNo > n_sims)call stop_input('"umbrella sampling" has no member for simulation '//trim(c1))
      !** the same number of numbers in every member
      do i=1,n_sims
        call jCore%get_child(p1,i,p2)
        call jCore%info(p2,n_children=n_this)
        if(i == 1)n_first=n_this
        if(n_this /= n_first)then
          write(c2,'(i0)')i
          write(c4,'(i0)')n_this
          write(c5,'(i0)')n_first
          call stop_input('member '//trim(c2)//' of "umbrella sampling" has '//trim(c4)//' numbers and member 1 has '// &
                          trim(c5)//': all the simulations must have the same number (use a force constant of zero'// &
                          ' for a collective variable that is not biased in a simulation)')
        end if
      end do
      write(c2,'(i0)')n_params
      call jCore%get_child(p1,SimNo,p2)
      call jCore%info(p2,var_type=var_type)
      if(var_type == 3)call jCore%get(p2,params)
      if(var_type /= 3 .or. jCore%failed()) &
        call stop_input('member '//trim(c1)//' of "umbrella sampling" must be an array of numbers')
      if(size(params) < 4) &
        call stop_input('member '//trim(c1)//' of "umbrella sampling" must have at least four numbers: kn, n0, km, m0')
      if(size(params) /= 4 .and. n_cv == 0) &
        call stop_input('member '//trim(c1)//' of "umbrella sampling" must have four numbers: kn, n0, km, m0'// &
                        ' (there are no collective variables in "CV")')
      if(size(params) > n_params) &
        call stop_input('member '//trim(c1)//' of "umbrella sampling" must have at most '//trim(c2)// &
                        ' numbers: kn, n0, km, m0, then a force constant and a target value for each of the '// &
                        trim(c3)//' collective variables of "CV"')
      if(mod(size(params),2) /= 0) &
        call stop_input('member '//trim(c1)//' of "umbrella sampling": after kn, n0, km, m0 the numbers come in pairs,'// &
                        ' a force constant and a target value for a collective variable')
      self%kn=params(1)
      self%n0=params(2)
      self%km=params(3)
      self%m0=params(4)
      !** the collective variables without a pair are not biased
      n_given=(size(params)-4)/2
      !** (in sequential mode the arrays are left from the previous simulation)
      if(allocated(self%k_cv))deallocate(self%k_cv,self%cv0)
      allocate(self%k_cv(n_cv),self%cv0(n_cv))
      self%k_cv=0._pr
      self%cv0=0._pr
      self%k_cv(1:n_given)=params(5:size(params):2)
      self%cv0(1:n_given)=params(6:size(params):2)
    end block read_bias

    call json%destroy()

  contains
    subroutine stop_input(message)
      character(len=*), intent(in) :: message
      write(*,'(2a)')'read_input: ',message
      error stop
    end subroutine stop_input
  end subroutine read_input

  module subroutine read_moves(self,jCore,p0)
    class(hmc), intent(inout) :: self
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0

    type(json_value), pointer :: p1, p2
    character(len=:), allocatable :: name
    integer :: m
    logical :: is_found

    call jCore%get(p0,"moves",p1,is_found)
    if(.not. is_found)call stop_with('entry "moves" not found')
    call jCore%info(p1,n_children=self%n_move_types)
    if(self%n_move_types == 0)call stop_with('entry "moves" is empty')

    if(.not. allocated(self%MC_Move))allocate(self%MC_Move(self%n_move_types))
    associate(MC_Move=>self%MC_Move, n_move_types=>self%n_move_types)
    do m=1,n_move_types
      call jCore%get_child(p1,m,p2)

      call jCore%get(p2,"name",name,is_found)
      if(.not. is_found)call stop_with('"name" not found in the definition of a move')
      if(.not. allocated(MC_Move(m)%move))then
        !** a new move is added here
        select case(trim(name))
        case ('verlet')
          allocate(verlet_move :: MC_Move(m)%move)
        case ('replica exchange')
          allocate(replica_exchange_move :: MC_Move(m)%move)
        case ('npt')
          allocate(npt_move :: MC_Move(m)%move)
        case default
          call stop_with('unknown move "'//trim(name)//'"')
        end select
      end if

      MC_Move(m)%move%name=trim(name)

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
    if(MC_Move(n_move_types)%weight > 0.) &
      MC_Move%weight = MC_Move%weight / MC_Move(n_move_types)%weight
    end associate

  contains
    subroutine stop_with(message)
      character(len=*), intent(in) :: message
      write(*,'(2a)')'read_moves: ',message
      error stop
    end subroutine stop_with
  end subroutine read_moves

  !** Reads the variables of the md engine self%mtk.
  !** Call on all ranks.
  module subroutine read_from_mtk(self)
    class(hmc), intent(inout), target :: self

    integer, dimension(:), allocatable :: ids, types
    integer :: n

    !** Number of atoms
    n=self%mtk%natoms()
    self%natoms=n
    self%natom_types=self%mtk%natom_types()

    !** Atom Types, stored by atom ID (the index of the positions)
    allocate(ids(n),types(n))
    call self%mtk%atoms(ids,types)
    if(allocated(self%AtomType))deallocate(self%AtomType)
    allocate(self%AtomType(n))
    self%AtomType(ids)=types

  end subroutine read_from_mtk

end submodule montecarlo_read
