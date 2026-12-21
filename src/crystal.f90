!** Largest crystal in the largest cluster.
!** An atom of the largest cluster is crystal-like if the classifier says so from its
!** order parameters. Two crystal-like atoms within rcut
!** of each other belong to the same crystal.
module crystal
  use json_module, only: json_core, json_value
  use md_mtk, only: md_system, pr
  use order_parameter, only: op_container
  use classifier, only: base_classifier, read_classifier
  use cluster, only: center_type
  use utils, only: IdentifyLargestCluster
  implicit none
  private
  save

  !** classifier that tells whether an atom is crystal-like from its order parameters
  class(base_classifier), allocatable :: clf
  !** two crystal-like atoms within rcut are connected
  real(pr) :: rcut

  public :: read_crystal_params, compute_crystal
contains
  !** Reads the entry "crystal" of the input file:
  !**   "crystal" : {"classifier": "svm", "weights": [1.0], "intercept": -0.35, "rcut": 3.5}
  !** "classifier" names the classifier; its parameters ("weights", "intercept", ... for
  !** "svm") are read by the classifier itself.
  !** p0 is the root of the input file. n_ops is the number of order parameters that
  !** will be given to compute_crystal: the classifier has one feature per order
  !** parameter. rcut must not exceed the pair cutoff of the md engine mtk, which must
  !** be initialized before the call.
  subroutine read_crystal_params(jCore,p0,mtk,n_ops)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer      :: p0
    type(md_system), intent(in)    :: mtk
    integer, intent(in)            :: n_ops

    type(json_value), pointer :: p1, p2
    integer :: var_type, n_children
    logical :: is_found

    call jCore%get(p0,"crystal",p1,is_found)
    if(.not. is_found)call stop_with('entry "crystal" not found')

    !** the entry is an object, or an array holding one object
    call jCore%info(p1,var_type=var_type,n_children=n_children)
    if(var_type == 3)then    ! json_array of json-fortran
      if(n_children /= 1)call stop_with('"crystal" must hold exactly one definition')
      call jCore%get_child(p1,1,p2)
    else
      p2=>p1
    end if

    !** the classifier and its parameters (one feature per order parameter)
    call read_classifier(jCore,p2,n_ops,clf)

    call jCore%get(p2,"rcut",rcut,is_found)
    if(.not. is_found)call stop_with('"rcut" not found')
    if(rcut <= 0._pr)call stop_with('"rcut" must be positive')
    if(rcut > mtk%cutoff())call stop_with('"rcut" must not exceed the pair cutoff of the md engine')

  contains
    subroutine stop_with(message)
      character(len=*), intent(in) :: message
      write(*,'(2a)')'read_crystal_params: ',message
      error stop
    end subroutine stop_with
  end subroutine read_crystal_params

  !** Largest crystal in the largest cluster of the present configuration of the md engine:
  !**   ops             the order parameters, computed for the atoms of the largest cluster
  !**   cluster_flag    one element per atom (atom ID): the atoms of the largest cluster
  !**   crystal_size    number of atoms of the largest crystal
  !**   crystal_flag    one element per atom: the atoms that belong to it (allocated here
  !**                   if needed)
  !** Call on all ranks; the result is filled on rank 0 only.
  subroutine compute_crystal(mtk,ops,cluster_flag,crystal_size,crystal_flag)
    type(md_system), intent(inout) :: mtk
    type(op_container), dimension(:), intent(in) :: ops
    logical, dimension(:), intent(in) :: cluster_flag
    integer, intent(out) :: crystal_size
    logical, dimension(:), allocatable, intent(inout) :: crystal_flag

    integer :: natoms, n, atm, i, k
    !** index(atm): position of a crystal-like atom among the crystal-like atoms, else 0;
    !** atom(i) is the atom ID at position i
    integer, dimension(:), allocatable :: index, atom
    logical, dimension(:,:), allocatable :: conn_mat
    logical, dimension(:), allocatable :: crystal_like, row
    integer, dimension(:), allocatable :: first,list
    real(pr), dimension(:), allocatable :: dx,dy,dz

    natoms=mtk%natoms()
    if(size(cluster_flag) /= natoms)then
      write(*,'(a)')'compute_crystal: cluster_flag must have one element per atom'
      error stop
    end if

    if(allocated(crystal_flag))then
      if(size(crystal_flag) /= natoms)deallocate(crystal_flag)
    end if
    if(.not. allocated(crystal_flag))allocate(crystal_flag(natoms))
    crystal_flag=.false.
    crystal_size=0

    !** the atoms of a cluster are of the types center_type of the cluster. The same types
    !** as centers and as neighbors: the list holds j for i and i for j.
    !** All the ranks of the md engine must make this call, also those that have no
    !** crystal-like atom (the list is filled on rank 0 only): it comes before any return.
    call mtk%neighbors(rcut,first,list,dx,dy,dz,center_type,center_type)

    !** crystal-like atoms of the largest cluster
    allocate(crystal_like(natoms))
    call classify(ops,cluster_flag,crystal_like)
    crystal_like=(crystal_like .and. cluster_flag)

    n=count(crystal_like)
    if(n == 0)return
    allocate(index(natoms),atom(n))
    index=0
    n=0
    do atm=1,natoms
      if(crystal_like(atm))then
        n=n+1
        index(atm)=n
        atom(n)=atm
      end if
    end do

    !** adjacency matrix of the crystal-like atoms (symmetric, as the list is)
    allocate(conn_mat(n,n),row(n))
    conn_mat=.false.
    do i=1,n
      !** every atom is connected to itself: an isolated atom is a crystal of size 1
      conn_mat(i,i)=.true.
      atm=atom(i)
      do k=first(atm),first(atm+1)-1
        if(index(list(k)) /= 0)conn_mat(i,index(list(k)))=.true.
      end do
    end do

    !** on return row marks the atoms of the largest crystal
    row=.true.
    call IdentifyLargestCluster(conn_mat,row,crystal_size)
    do i=1,n
      crystal_flag(atom(i))=row(i)
    end do

  end subroutine compute_crystal

  !** Tells which atoms are crystal-like from their order parameters:
  !**   flag(i)          the atoms to classify (the others are not crystal-like)
  !**   crystal_like(i)  the result
  !** The values of the order parameters ops, in their order, are the features of an atom
  !** for the classifier of this module. compute of every order parameter must have been
  !** called for the present configuration, with the same flag.
  subroutine classify(ops,flag,crystal_like)
    type(op_container), dimension(:), intent(in) :: ops
    logical, dimension(:), intent(in) :: flag
    logical, dimension(:), intent(out) :: crystal_like

    !** x(k,i): order parameter k of atom i
    real(pr), dimension(:,:), allocatable :: x
    real(pr), dimension(:), allocatable :: values
    integer :: k

    if(.not. allocated(clf))then
      write(*,'(a)')'compute_crystal: the classifier is not set (read_crystal_params comes first)'
      error stop
    end if
    if(size(ops) /= clf%n_features)then
      write(*,'(a)')'compute_crystal: the number of order parameters is not that given to read_crystal_params'
      error stop
    end if

    allocate(x(size(ops),size(flag)),values(size(flag)))
    do k=1,size(ops)
      call ops(k)%op%get_values(values)
      x(k,:)=values
    end do
    call clf%predict(x,flag,crystal_like)
  end subroutine classify

end module crystal
