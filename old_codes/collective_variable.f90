!======================================================================================================
module collective_variable

  type, abstract :: base_cv

  contains
    procedure(init_interface), deferred :: init
    procedure(compute_interface), deferred :: compute
  end type base_cv
  
end module collective_variable

!======================================================================================================
module cluster
  type, extends(base_cv) :: cluster_size
    character(len=strlen), dimension(:), allocatable :: op_names
    integer :: size
  contains
    procedure :: compute
  end type cluster_size
contains

  subroutine compute(self)
    class(cluster_size), intent(inout) :: self


    !** compute relevant order parameters
    do i=1,size(op_names)
      !** get op_num
      call op(op_num)%compute(x) !**computes op(op_num)%op_value(atm) and op_flag(atm)
    end do

    !** Classify
    do atm=1,natoms
      call self%classifier(self%op,cluster_op(atm)) !cluster_op(atm)=.true. or .false.
    end do

    !** Compute connection matrix conn_mat
  

    !** Identify Largest Cluster



  end subroutine compute
end module cluster

!======================================================================================================
module order_parameter
  type, abstract :: base_op
    character(len=strlen) :: name, type
  contains
    procedure(compute_interface), deferred :: compute
  end type base_move

  type, extends(base_op) :: coordination_op
    integer, dimension(:), allocatable :: op_value
  contains
    procedure :: compute
  end type coordination_op

  type, extends(base_op) :: cluster_atom
    logical, dimension(:), allocatable :: op_value
  contains
    procedure :: compute
  end type cluster_op

end module order_parameter
