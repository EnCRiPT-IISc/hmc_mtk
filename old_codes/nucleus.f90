module order_parameter

  type, abstract :: base_op
    integer, dimension(:), allocatable :: center_type, neighbor_type
    logical, dimension(:), allocatable :: op_flag
    real(pr) :: rcut
  contains
    procedure(compute_interface), deferred :: compute
  end type base_op
  abstract interface
    subroutine compute_interface(self)
      import
      class(base_op), intent(inout) :: self
    end subroutine compute_interface
  end interface

  type :: op_container
    class(base_op), allocatable :: op
  end type op_container
end module order_parameter

module coordination
  type, extends(base_op) :: c_no
    integer, dimension(:), allocatable :: op_value
  contains
    procedure :: compute
  end type c_no

contains
  subroutine compute(self)
    class(c_no), intent(inout) :: self

    call mtk%neighbors(self%rcut,first,list,self%center_type,self%neighbor_type)
    do atm=1,natoms
      self%op_value(atm)=first(atm+1)-first(atm)
    end do

  end subroutine compute

end module coordination

module steinhardt
  type, extends(base_op) :: ql
    integer :: l
    integer, dimension(:), allocatable :: center_type,neighbor_type
    real(pr) :: rcut
    real(pr), dimension(:), allocatable :: op_value
  contains
    procedure :: compute=>compute_ql
  end type ql

  type, extends(base_op) :: ql_avg
    integer :: l
    integer, dimension(:), allocatable :: center_type,neighbor_type
    real(pr) :: rcut
    real(pr), dimension(:), allocatable :: op_value
  contains
    procedure :: compute=>compute_ql_avg
  end type ql_avg

contains
  subroutine compute_ql(self)
    class(ql), intent(inout) :: self

    call mtk%neighbors(self%rcut,first,list,dx,dy,dz,self%center_type,self%neighbor_type)
    allocate(qlm(-self%l:self%l)
    do atm=1,natoms
      neigh(atm)=first(atm+1)-first(atm)
      self%op_flag(atm)=(neigh(atm) >= self%min_neigh)
      if(self%op_flag(atm))then
        qlm=(0._pr, 0._pr)
        do k=first(atm),first(atm+1)-1
          theta=f_theta(dx(k),dy(k),dz(k))
          phi=f_phi(dx(k),dy(k))
          do m=-l,l
            qlm(m)=qlm(m)+sp_hrmcs(l,m,theta,phi)
          end do
        end do
        qlm=qlm/neigh(atm)
        self%op_value(atm)=sqrt(real(dot_product(qlm,qlm)))
      end if
    end do

  end subroutine compute_ql

  subroutine compute_ql_avg(self)
    class(ql), intent(inout) :: self

    call mtk%neighbors(self%rcut,first,list,dx,dy,dz,self%center_type,self%neighbor_type)
    allocate(qlm(-self%l:self%l,natoms)
    do atm=1,natoms
      neigh(atm)=first(atm+1)-first(atm)
      self%op_flag(atm)=(neigh(atm) >= self%min_neigh)
      if(self%op_flag(atm))then
        qlm(:,atm)=(0._pr, 0._pr)
        do k=first(atm),first(atm+1)-1
          theta=f_theta(dx(k),dy(k),dz(k))
          phi=f_phi(dx(k),dy(k))
          do m=-l,l
            qlm(m,atm)=qlm(m,atm)+sp_hrmcs(l,m,theta,phi)
          end do
        end do
        qlm(:,atm)=qlm(:,atm)/neigh(atm)
        ql=sqrt(real(dot_product(qlm(:,atm),qlm(:,atm))))
        qlm(:,atm)=qlm(:,atm)/ql
      end if
    end do
    do atm=1,natoms
      if(self%op_flag(atm))then
        qlm_avg=qlm(:,atm)
        do k=first(atm),first(atm+1)-1
          atm2=list(k)
          qlm_avg=qlm_avg+qlm(:,atm2)
        end do
        qlm_avg=qlm_avg/neigh(atm)
        self%op_value(atm)=sqrt(real(dot_product(qlm_avg,qlm_avg)))
      end if
    end do

  end subroutine compute_ql_avg

end module steinhardt

module classifier

  type, abstract :: base_classifier
  contains
    procedure(classify_interface), deferred :: classify
  end type base_classifier

end module classifier

module nucleus

  type :: cluster_info
    type(op_container), dimension(:), allocatable :: cluster_op
    class(base_classifier), allocatable :: classifier
    logical, dimension(:), allocatable :: atom
    real(pr) :: rcut,rcutsq
    integer :: size
  contains
    procedure :: compute_size
  end type cluster_info


  class(base_op), allocatable :: cluster_op
  type(op_container), dimension(:), allocatable :: crystal_op

  class(base_classifier), allocatable :: cluster_classifier, crystal_classifier

  logical, dimension(:), allocatable :: cluster_atom, crystal_atom
  real(pr) :: rcutsq

contains
  subroutine compute_cluster_size

    call cluster_op%compute !** computes op_flag, op_value

    call cluster_classifier%classify((/cluster_op/),cluster_atom)

    call compute_connection_matrix(x,rcutsq,cluster_atom,conn_mat)

    row=cluster%atom
    call IdentifyLargestCluster(conn_mat,row,cluster%size)

  end subroutine compute_cluster_size

  !** SVM classifier
  subroutine classify(svm,op,atom)
    class(svm_classifier), intent(in) :: svm
    class(base_op), dimension(:), intent(inout) :: op
    logical, dimension(:), intent(out) :: atom

    n_coeffs=size(svm%coeff)
    do atm=1,natoms
      atom(atm)=all(op%op_flag(atm))
      if(atom(atm)then
        svm_value=0._pr
        do n=1,n_coeffs-1
          svm_value=svm_value+svm%coeff(n)*op(n)%op_value(atm)
        end do
        svm_value=svm_value+op(n_coeffs)%op_value(atm)
        select case (svm%direction)
        case (1)
          atom(atm)=(svm_value > svm%coeff(n_coeffs)
        case (-1)
          atom(atm)=(svm_value < svm%coeff(n_coeffs)
        end select
      end if
    end do

  end subroutine classify

  subroutine compute_connection_matrix

    call mtk%neighbors(rcut,first,list,dx,dy,dz,center_type,neighbor_type)
    !** Determine Connection Matrix
    conn_mat=.false.
    do atm1=1,natoms
      if(row(atm1))then
        conn_mat(atm1,atm1)=.true.
        do k=first(atm1),first(atm1+1)-1
          atm2=list(k)
          if(row(atm2))conn_mat(atm1,atm2)=.true.
        end do
      end if
    end do

  end subroutine compute_connection_matrix

end module nucleus

