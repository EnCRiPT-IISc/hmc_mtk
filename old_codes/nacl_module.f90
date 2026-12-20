module nacl_module
  use json_module, only: json_core, json_value
  use md_mtk, only: pr, dp
  use mpi_f08, only: MPI_Sendrecv, MPI_COMM_WORLD, MPI_STATUS_IGNORE, &
                     MPI_Type_create_struct, MPI_Type_commit, MPI_Type_free, &
                     MPI_Get_address, MPI_Datatype, MPI_INTEGER, MPI_REAL, MPI_DOUBLE_PRECISION, &
                     MPI_ADDRESS_KIND
  use spherical_harmonics, only: sp_hrmcs
  use utils, only: IdentifyLargestCluster
  use system_module, only: base_system
  implicit none
  private
  save

  integer :: n_ion, n_water
  real(pr), dimension(2), parameter :: rcut=(/4._pr, 3.5_pr/) , rcutsq=rcut**2

  !** bias potential parameters
  integer :: n0, m0, s0
  real(pr) :: kn, km, ks

  !** properties and collective variables
  type :: properties
    integer :: n, m, s
    real(pr) :: centroid(3), radius, min_dist
  end type properties

  type, extends(base_system) :: nacl_system
    type(properties) :: current,new
  contains
    procedure :: read_params
    procedure :: init
    procedure :: dump 
    procedure :: compute_properties
    procedure :: update_properties
    procedure :: save_properties
    procedure :: print_log
    procedure :: compute_bias
    procedure :: exchange_current_for_bias
  end type nacl_system

  public :: nacl_system

contains
  subroutine read_params(system,jCore,p0)
    class(nacl_system), intent(inout), target :: system
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer      :: p0

    call jCore%get(p0,"n0",n0)
    call jCore%get(p0,"kn",kn)
    call jCore%get(p0,"m0",m0)
    call jCore%get(p0,"km",km)
    call jCore%get(p0,"s0",s0)
    call jCore%get(p0,"ks",ks)

  end subroutine read_params

  subroutine init(system)
    class(nacl_system), intent(inout), target :: system

    n_ion=count(system%AtomType==1)+count(system%AtomType==2)
    !** water: oxygen is type 3 (hydrogen is type 4)
    n_water=count(system%AtomType==3)

  end subroutine init

  !====================================================================================================
  subroutine compute_bias(system)
    class(nacl_system), intent(inout) :: system

    system%bias_flag=.true.
    system%new_bias=kn*(system%new%n-n0)**2+km*(system%new%m-m0)**2+ks*(system%new%s-s0)**2
      
  end subroutine compute_bias

  !====================================================================================================
  subroutine exchange_current_for_bias(system, partner_world_rank, my_new_bias, bias_valid)
    class(nacl_system), intent(inout) :: system
    integer, intent(in) :: partner_world_rank
    real(pr), intent(out) :: my_new_bias
    logical, intent(out) :: bias_valid

    type(properties) :: partner_props
    type(MPI_Datatype) :: mpi_props
    integer, parameter :: nblocks = 4
    integer(MPI_ADDRESS_KIND) :: base_addr, displacements(nblocks)
    integer :: blocklengths(nblocks), ierror
    type(MPI_Datatype) :: types(nblocks), MPI_PR

    !** MPI type of real(pr): pr is the precision of the md engine
    if (kind(1._pr) == kind(1._dp)) then
      MPI_PR = MPI_DOUBLE_PRECISION
    else
      MPI_PR = MPI_REAL
    end if

    ! Block layout: [n,m,s]=3 integers | centroid=3 reals | radius=1 real | min_dist=1 real
    blocklengths = [3, 3, 1, 1]
    types        = [MPI_INTEGER, MPI_PR, MPI_PR, MPI_PR]

    call MPI_Get_address(system%current%n,       displacements(1), ierror)
    call MPI_Get_address(system%current%centroid, displacements(2), ierror)
    call MPI_Get_address(system%current%radius,   displacements(3), ierror)
    call MPI_Get_address(system%current%min_dist, displacements(4), ierror)
    base_addr    = displacements(1)
    displacements = displacements - base_addr

    call MPI_Type_create_struct(nblocks, blocklengths, displacements, types, mpi_props, ierror)
    call MPI_Type_commit(mpi_props, ierror)

    call MPI_Sendrecv(system%current, 1, mpi_props, partner_world_rank, 108, &
                      partner_props,  1, mpi_props, partner_world_rank, 108, &
                      MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierror)

    call MPI_Type_free(mpi_props, ierror)

    system%new = partner_props
    call system%compute_bias
    my_new_bias = system%new_bias
    bias_valid  = system%bias_flag
  end subroutine exchange_current_for_bias

  !====================================================================================================
  subroutine compute_properties(system,x,box)
    class(nacl_system), intent(inout) :: system
    real(pr), dimension(:,:), intent(in) :: x
    real(pr), intent(in) :: box

    logical, allocatable :: conn_mat(:,:,:), cluster(:), atom_list(:)
    integer, allocatable :: neigh(:)

    integer :: atm1, atm2
    real(pr) :: vec(3), rijsq

    allocate(conn_mat(n_ion,n_ion,2), &
             cluster(n_ion), &
             atom_list(n_ion), &
             neigh(n_ion))

    !** the ions come first, then the waters as O, H, H: water holds the oxygens
    associate(ion=>x(1:3,1:n_ion), &
              water=>x(1:3,n_ion+1::3))

    system%bias_flag=.true.
    !** Determine Connection Matrix
    neigh=0
    conn_mat=.false.
    do atm1=1,n_ion
      conn_mat(atm1,atm1,:)=.true.
      do atm2=atm1+1,n_ion
        vec=ion(:,atm1)-ion(:,atm2)
        vec=vec-box*anint(vec/box)
        rijsq=vec(1)**2+vec(2)**2+vec(3)**2
        if(rijsq < rcutsq(1))then
          conn_mat(atm1,atm2,1)=.true.
          conn_mat(atm2,atm1,1)=.true.
          neigh(atm1)=neigh(atm1)+1
          neigh(atm2)=neigh(atm2)+1
        end if
        if(rijsq < rcutsq(2))then
          conn_mat(atm1,atm2,2)=.true.
          conn_mat(atm2,atm1,2)=.true.
        end if
      end do
    end do

    !** Identify Largest Cluster: cluster marks its ions
    cluster=.true.
    call IdentifyLargestCluster(conn_mat(:,:,1),cluster,system%new%n)

    !** Compute solvation state of the largest cluster
    call compute_solvation_state(system%new,ion,water,box,neigh,cluster)

    !** Determine crystallinity of the ions of the largest cluster
    call IdentifyCrystalAtoms(ion,box,conn_mat(:,:,1),cluster,atom_list)
    !** Identify Largest Crystal (inside the largest cluster)
    call IdentifyLargestCluster(conn_mat(:,:,2),atom_list,system%new%m)

    end associate

    deallocate(conn_mat, cluster, atom_list, neigh)
  end subroutine compute_properties

  !====================================================================================================
  !** cluster marks the ions of the largest cluster: only these are used
  subroutine compute_solvation_state(new,ion,water,box,neigh,cluster)
    type(properties), intent(inout) :: new
    real(pr), dimension(:,:), intent(in) :: ion, water
    real(pr), intent(in) :: box
    integer, dimension(:), intent(in) :: neigh
    logical, dimension(:), intent(in) :: cluster

    integer :: icount, atm, ref
    real(pr) :: vec(3), rij

    !Compute centroid of the Cluster (positions are taken relative to its first ion)
    ref=findloc(cluster,.true.,1)
    new%centroid=0._pr
    icount=0
    do atm=1,n_ion
      if(.not. cluster(atm))cycle
      vec=ion(:,atm)-ion(:,ref)
      vec=vec-box*anint(vec/box)
      new%centroid=new%centroid+(vec+ion(:,ref))*real(neigh(atm)+1,pr)
      icount=icount+neigh(atm)+1
    end do
    new%centroid=new%centroid/real(icount,pr)
     
    !Compute radius of nucleus
    new%radius=0._pr
    do atm=1,n_ion
      if(.not. cluster(atm))cycle
      vec=ion(:,atm)-new%centroid
      vec=vec-box*anint(vec/box)
      rij=sqrt(vec(1)**2+vec(2)**2+vec(3)**2)
      new%radius=max(new%radius,rij)
    end do
  
    !Determine the solvation state of the nucleus
    new%min_dist=100._pr
    do atm=1,n_water
      vec=water(:,atm)-new%centroid
      vec=vec-box*anint(vec/box)
      rij=sqrt(vec(1)**2+vec(2)**2+vec(3)**2)
      new%min_dist=min(new%min_dist,rij)
    end do
    new%s=int(10._pr*(new%radius-new%min_dist))

  end subroutine compute_solvation_state

  !=========================================================================================================================
  !** cluster marks the ions of the largest cluster: only these can be crystalline
  subroutine IdentifyCrystalAtoms(ion,box,conn_mat,cluster,crys_atoms)
    real(pr), dimension(:,:), intent(in) :: ion
    real(pr), intent(in) :: box
    logical, dimension(:,:), intent(in) :: conn_mat
    logical, dimension(:), intent(in) :: cluster
    logical, dimension(:), intent(out) :: crys_atoms

    real(pr), parameter :: op_cut=0.35
    integer, parameter :: N_cut=4
    integer, dimension(:), allocatable :: N

    integer :: atm1, atm2
    real(pr) :: rij(3), theta, phi
    integer :: m

    integer, parameter :: l=4
    complex(pr), dimension(:,:), allocatable :: qlm
    real(pr), dimension(:), allocatable :: ql

    allocate(ql(n_ion),qlm(-l:l,n_ion),N(n_ion))
    ql=0._pr
    qlm=(0._pr, 0._pr)

    !** Unaveraged Order Parameter
    do atm1=1,n_ion
      N(atm1)=0
      if(.not. cluster(atm1))cycle
      do atm2=1,n_ion
        if(conn_mat(atm1,atm2) .and. atm1 /= atm2)then
          N(atm1)=N(atm1)+1
          rij=ion(:,atm1)-ion(:,atm2)
          rij=rij-box*anint(rij/box)
          theta=atan2(sqrt(rij(1)**2+rij(2)**2),rij(3))
          phi=atan2(rij(2),rij(1))
          do m=-l,l
            !** the spherical harmonics are computed in double precision
            qlm(m,atm1)=qlm(m,atm1)+cmplx(sp_hrmcs(l,m,real(theta,dp),real(phi,dp)),kind=pr)
          end do
        end if
      end do
      !** an ion without neighbors has no order parameter (qlm stays zero)
      if(N(atm1) == 0)cycle
      qlm(:,atm1)=qlm(:,atm1)/real(N(atm1),pr)
      ql(atm1)=sqrt(real(dot_product(qlm(:,atm1),qlm(:,atm1))))
      !** normalize qlm
      if(ql(atm1) > 0._pr)qlm(:,atm1)=qlm(:,atm1)/ql(atm1)
    end do

    !** Averaged Order Parameter
    do atm1=1,n_ion
      N(atm1)=0
      if(.not. cluster(atm1))cycle
      do atm2=1,n_ion
        if(conn_mat(atm1,atm2) .and. atm1 /= atm2)then
          if(real(dot_product(qlm(:,atm1),qlm(:,atm2))) > op_cut)N(atm1)=N(atm1)+1
        end if
      end do
    end do

    where(N >= N_cut)
      crys_atoms=.true.
    elsewhere
      crys_atoms=.false.
    end where

    deallocate(ql, qlm)
  end subroutine IdentifyCrystalAtoms

  !=========================================================================================
  subroutine update_properties(system)
    class(nacl_system), intent(inout) :: system

    system%current%n=system%new%n
    system%current%m=system%new%m
    system%current%s=system%new%s
    system%current%radius=system%new%radius
    system%current%min_dist=system%new%min_dist
    system%current%centroid=system%new%centroid
    system%bias=system%new_bias

  end subroutine update_properties

  !=========================================================================================
  subroutine save_properties(system,cls_unit)
    class(nacl_system), intent(inout) :: system
    integer, intent(in) :: cls_unit

    write(cls_unit)system%current,system%bias

  end subroutine save_properties

  !=========================================================================================
  subroutine print_log(system,log_unit,move_no,acceptance)
    class(nacl_system), intent(in) :: system
    integer, intent(in) :: log_unit, move_no
    real(pr), intent(in) :: acceptance

    if(mod(move_no,system%display_frequency)/=0)return

    associate(P=>system%current)
    if(move_no==0)then
      write(log_unit,100)'#Iter','n','m','s','radius','min_dist','verlet'
      write(log_unit,200)move_no,P%n,P%m,P%s,P%radius,P%min_dist,0.0
    else
      write(log_unit,200)move_no,P%n,P%m,P%s,P%radius,P%min_dist,acceptance
    end if
    end associate
    call flush(log_unit)

100 format(a10,7(4x,a10))
200 format(4(i10,4x),3(f10.4,4x),es10.2,3i7)
  end subroutine print_log

  !=========================================================================================
  subroutine dump(system,dump_unit,move_no)
    class(nacl_system), intent(in), target :: system
    integer, intent(in) :: dump_unit,move_no

    real(pr), dimension(:,:), pointer :: x
    integer :: atm, atype

    if(system%dump_frequency == 0)then
      return
    elseif(mod(move_no,system%dump_frequency)/=0)then
      return
    end if

    x(1:3,1:size(system%xdata)/3)=>system%xdata
    write(dump_unit,*)system%natoms
    write(dump_unit,*)
    do atm=1,system%natoms
      atype=system%AtomType(atm)
      select case(atype)
      case (1)
        write(dump_unit,100)'Na',x(:,atm)
      case (2)
        write(dump_unit,100)'Cl',x(:,atm)
      case (3)
        write(dump_unit,100)'O',x(:,atm)
      case (4)
        write(dump_unit,100)'H',x(:,atm)
      case (5)
        write(dump_unit,100)'K',x(:,atm)
      case (6)
        write(dump_unit,100)'F',x(:,atm)
      end select
    end do

100 format(a5,3f15.4)

  end subroutine dump

end module nacl_module
