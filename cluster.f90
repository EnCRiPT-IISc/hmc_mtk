module cluster
  use json_module, only: json_core, json_value
  use md_mtk, only: md_system, pr
  use order_parameter, only: read_types
  use utils, only: IdentifyLargestCluster
  implicit none
  private
  save

  !** atom types (type numbers of the md engine) of the atoms that can belong to a
  !** cluster; only atoms of these types are counted as their neighbors
  integer, dimension(:), allocatable :: center_type
  !** an atom belongs to a cluster if it has at least min_neighbors neighbors within rcut
  integer :: min_neighbors
  real(pr) :: rcut

  public :: read_cluster_params, compute_cluster, center_type
contains
  !** Reads the entry "cluster" of the input file:
  !**   "cluster" : [{"center_type": ["Na", "Cl"], "rcut": 4.0, "min_neighbors": 4}]
  !** p0 is the root of the input file. The atom type names of the input file are
  !** converted to the type numbers of the md engine mtk ("Atom type" of the force
  !** field file), so mtk must be initialized before the call.
  subroutine read_cluster_params(jCore,p0,mtk)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer      :: p0
    type(md_system), intent(in)    :: mtk

    type(json_value), pointer :: p1, p2
    integer :: var_type, n_children
    logical :: is_found

    call jCore%get(p0,"cluster",p1,is_found)
    if(.not. is_found)call stop_with('entry "cluster" not found')

    !** the entry is an object, or an array holding one object
    call jCore%info(p1,var_type=var_type,n_children=n_children)
    if(var_type == 3)then    ! json_array of json-fortran
      if(n_children /= 1)call stop_with('"cluster" must hold exactly one definition')
      call jCore%get_child(p1,1,p2)
    else
      p2=>p1
    end if

    call read_types(jCore,p2,"center_type",mtk,center_type,'read_cluster_params')

    call jCore%get(p2,"rcut",rcut,is_found)
    if(.not. is_found)call stop_with('"rcut" not found')
    if(rcut <= 0._pr)call stop_with('"rcut" must be positive')

    call jCore%get(p2,"min_neighbors",min_neighbors,is_found)
    if(.not. is_found)call stop_with('"min_neighbors" not found')
    if(min_neighbors < 0)call stop_with('"min_neighbors" must not be negative')

  contains
    subroutine stop_with(message)
      character(len=*), intent(in) :: message
      write(*,'(2a)')'read_cluster_params: ',message
      error stop
    end subroutine stop_with
  end subroutine read_cluster_params

  !** Largest cluster of the present configuration of the md engine:
  !**   cluster_size    its number of atoms
  !**   cluster_flag    one element per atom (atom ID): the atoms that belong to it
  !**                   (allocated here if needed)
  !** Call on all ranks; the result is filled on rank 0 only.
  subroutine compute_cluster(mtk,cluster_size,cluster_flag)
    type(md_system), intent(inout) :: mtk
    integer, intent(out) :: cluster_size
    logical, dimension(:), allocatable, intent(inout) :: cluster_flag

    integer :: natoms, n, atm, i, k
    !** index(atm): position of a candidate atom among the candidates, else 0;
    !** atom(i) is the atom ID at position i
    integer, dimension(:), allocatable :: index, atom
    logical, dimension(:,:), allocatable :: conn_mat
    logical, dimension(:), allocatable :: row
    integer, dimension(:), allocatable ::first,list
    real(pr), dimension(:), allocatable :: dx,dy,dz

    natoms=mtk%natoms()
    !** the same types as centers and as neighbors: the list holds j for i and i for j.
    !** All the ranks of the md engine must make this call (the list is filled on rank 0
    !** only): it comes before any return.
    call mtk%neighbors(rcut,first,list,dx,dy,dz,center_type,center_type)

    if(allocated(cluster_flag))then
      if(size(cluster_flag) /= natoms)deallocate(cluster_flag)
    end if
    if(.not. allocated(cluster_flag))allocate(cluster_flag(natoms))
    cluster_flag=.false.
    cluster_size=0

    !** candidates: an atom can belong to a cluster if it has at least min_neighbors
    !** neighbors. The adjacency matrix holds only these atoms, not all the atoms of the
    !** system.
    allocate(index(natoms))
    index=0
    n=0
    do atm=1,natoms
      if(first(atm+1)-first(atm) >= min_neighbors)then
        n=n+1
        index(atm)=n
      end if
    end do
    if(n == 0)return
    allocate(atom(n))
    do atm=1,natoms
      if(index(atm) /= 0)atom(index(atm))=atm
    end do

    !** adjacency matrix of the candidates (symmetric, as the list is)
    allocate(conn_mat(n,n),row(n))
    conn_mat=.false.
    do i=1,n
      !** every atom is connected to itself: an isolated atom is a cluster of size 1
      conn_mat(i,i)=.true.
      atm=atom(i)
      do k=first(atm),first(atm+1)-1
        if(index(list(k)) /= 0)conn_mat(i,index(list(k)))=.true.
      end do
    end do

    !** on return row marks the atoms of the largest cluster
    row=.true.
    call IdentifyLargestCluster(conn_mat,row,cluster_size)
    do i=1,n
      cluster_flag(atom(i))=row(i)
    end do

  end subroutine compute_cluster

end module cluster

