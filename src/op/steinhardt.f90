!** Steinhardt bond-orientational order parameters of every atom.
!**
!** With the neighbors j of atom i (atoms of the types neighbor_type within rcut),
!**   q_lm(i) = (1/N_b(i)) sum_j Y_lm(r_ij)
!** the order parameters, named in the input file with the value of l in place of "l"
!** (e.g. "q6", "lq4", "w6", "q6_avg", "w6_avg"), are
!**   ql      q_l(i) = sqrt( 4 pi/(2l+1) sum_m |q_lm(i)|^2 )
!**   wl      w_l(i) = sum_{m1+m2+m3=0} (l l l; m1 m2 m3) q_lm1(i) q_lm2(i) q_lm3(i)
!**                    / ( sum_m |q_lm(i)|^2 )^(3/2)
!**   ql_avg  q_l of the averaged  qbar_lm(i) = ( q_lm(i) + sum_j q_lm(j) )/( N_b(i) + 1 )
!**   wl_avg  w_l of qbar_lm(i)
!**   lql     (1/N_b(i)) sum_j Re( qhat_l(i) . qhat_l(j)* ),  qhat_lm = q_lm/sqrt(sum_m |q_lm|^2)
!** l is between 2 and 16, and even for wl and wl_avg (w_l vanishes for odd l).
!**
!** The order parameter is computed for the atoms marked in the argument flag of compute
!** (cluster_flag of the module cluster); op_value is zero for the other atoms, and for
!** an atom without neighbors.
!** The sums are computed in double precision, the result is stored in the precision pr.
module steinhardt
  use md_mtk, only: md_system, pr, dp, PI
  use json_module, only: json_core, json_value
  use order_parameter, only: base_op, read_types
  use spherical_harmonics, only: sp_hrmcs, SteinhardtW
  implicit none
  private

  integer, parameter :: L_MIN=2, L_MAX=16
  !** below this value of sum_m |q_lm|^2 the direction of q_lm is not defined:
  !** w_l and the normalized qhat_lm are set to zero
  real(dp), parameter :: QSQ_MIN=1.e-12_dp

  !** What all the Steinhardt order parameters share
  type, abstract, extends(base_op) :: steinhardt_op
    integer :: l=0
    !** atom types (type numbers of the md engine) of the central atoms and of the neighbors
    integer, dimension(:), allocatable :: center_type, neighbor_type
    real(pr) :: rcut=0._pr
    !** value of the order parameter of every atom (indexed by atom ID); zero for the
    !** atoms for which it is not computed
    real(pr), dimension(:), allocatable :: op_value
  contains
    procedure :: read_params
    procedure :: compute_qlm
    procedure :: get_values
  end type steinhardt_op

  type, extends(steinhardt_op) :: ql
  contains
    procedure :: compute=>compute_ql
  end type ql

  type, extends(steinhardt_op) :: lql
  contains
    procedure :: compute=>compute_lql
  end type lql

  type, extends(steinhardt_op) :: wl
  contains
    procedure :: compute=>compute_wl
  end type wl

  type, extends(steinhardt_op) :: ql_avg
  contains
    procedure :: compute=>compute_ql_avg
  end type ql_avg

  type, extends(steinhardt_op) :: wl_avg
  contains
    procedure :: compute=>compute_wl_avg
  end type wl_avg

  public :: steinhardt_op, ql, lql, wl, ql_avg, wl_avg, parse_steinhardt_name
contains
  !** Splits the name of a Steinhardt order parameter, e.g. "q6_avg", into its family
  !** ("ql", "lql", "wl", "ql_avg" or "wl_avg") and the value of l (here 6).
  !** family is blank if name is not the name of a Steinhardt order parameter.
  !** The range of l is not checked here (read_params does it).
  subroutine parse_steinhardt_name(name,family,l)
    character(len=*), intent(in) :: name
    character(len=6), intent(out) :: family
    integer, intent(out) :: l

    character(len=:), allocatable :: s
    logical :: is_local, is_avg
    integer :: n, ios

    family=''
    l=0
    s=trim(adjustl(name))

    n=len(s)
    is_avg=.false.
    if(n > 4)is_avg=(s(n-3:n) == '_avg')
    if(is_avg)s=s(1:n-4)

    is_local=(s(1:min(1,len(s))) == 'l')
    if(is_local)s=s(2:)

    !** what remains is q or w followed by the digits of l
    n=len(s)
    if(n < 2 .or. n > 4)return
    if(verify(s(2:n),'0123456789') /= 0)return
    read(s(2:n),*,iostat=ios)l
    if(ios /= 0)return

    select case(s(1:1))
    case ('q')
      if(is_local .and. is_avg)return
      if(is_local)then
        family='lql'
      elseif(is_avg)then
        family='ql_avg'
      else
        family='ql'
      end if
    case ('w')
      if(is_local)return
      if(is_avg)then
        family='wl_avg'
      else
        family='wl'
      end if
    end select
  end subroutine parse_steinhardt_name

  !** Reads the parameters of a Steinhardt order parameter from its definition p0, e.g.
  !**   {"type": "lq4", "center_type": ["Na", "Cl"], "neighbor_type": ["Na", "Cl"], "rcut": 4.0}
  !** l is taken from "type", which init has stored in self%type.
  !** rcut must not exceed the pair cutoff of the md engine.
  subroutine read_params(self,mtk,jCore,p0)
    class(steinhardt_op), intent(inout) :: self
    type(md_system), intent(in) :: mtk
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0

    character(len=6) :: family
    logical :: is_found
    integer :: k

    call parse_steinhardt_name(self%type,family,self%l)
    if(family == '')call stop_with('not a Steinhardt order parameter')
    if(self%l < L_MIN .or. self%l > L_MAX)call stop_with('l must be between 2 and 16')
    if((family == 'wl' .or. family == 'wl_avg') .and. mod(self%l,2) == 1) &
      call stop_with('l must be even (w_l vanishes for odd l)')

    call read_types(jCore,p0,"center_type",mtk,self%center_type,who())
    call read_types(jCore,p0,"neighbor_type",mtk,self%neighbor_type,who())
    !** these use q_lm of the neighbors, which only central atoms have
    if(family == 'lql' .or. family == 'ql_avg' .or. family == 'wl_avg')then
      do k=1,size(self%neighbor_type)
        if(all(self%center_type /= self%neighbor_type(k))) &
          call stop_with('every type of "neighbor_type" must also be in "center_type"')
      end do
    end if

    call jCore%get(p0,"rcut",self%rcut,is_found)
    if(.not. is_found)call stop_with('"rcut" not found')
    if(self%rcut <= 0._pr)call stop_with('"rcut" must be positive')
    if(self%rcut > mtk%cutoff())call stop_with('"rcut" must not exceed the pair cutoff of the md engine')

  contains
    !** names the order parameter in the error messages
    function who()
      character(len=:), allocatable :: who
      who='order parameter "'//trim(self%type)//'"'
    end function who

    subroutine stop_with(message)
      character(len=*), intent(in) :: message
      write(*,'(3a)')who(),': ',message
      error stop
    end subroutine stop_with
  end subroutine read_params

  !** x(i) = op_value(i), as real numbers (see get_values of base_op)
  subroutine get_values(self,x)
    class(steinhardt_op), intent(in) :: self
    real(pr), dimension(:), intent(out) :: x

    if(.not. allocated(self%op_value))then
      write(*,'(3a)')'order parameter "',trim(self%type),'": get_values is called before compute'
      error stop
    end if
    if(size(x) /= size(self%op_value))then
      write(*,'(3a)')'order parameter "',trim(self%type),'": x must have one element per atom'
      error stop
    end if
    x=self%op_value
  end subroutine get_values

  !** Neighbor list of the order parameter and q_lm of the atoms that need it:
  !**   flag(i)        the atoms whose order parameter is wanted
  !**   with_neighbors q_lm is computed for the neighbors of these atoms as well
  !**   first, list    the neighbors of atom i are list(first(i):first(i+1)-1)
  !**   qlm(m,i)       m=-l..l; zero for the other atoms and for an atom without neighbors
  !** Sets op_value to zero. The md engine fills the neighbor list on rank 0 only: on the
  !** other ranks no atom has neighbors.
  subroutine compute_qlm(self,mtk,flag,with_neighbors,first,list,qlm)
    class(steinhardt_op), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    logical, dimension(:), intent(in) :: flag
    logical, intent(in) :: with_neighbors
    integer, dimension(:), allocatable, intent(out) :: first, list
    complex(dp), dimension(:,:), allocatable, intent(out) :: qlm

    real(pr), dimension(:), allocatable :: dx, dy, dz
    logical, dimension(:), allocatable :: needed
    integer :: natoms, atm, k, m, nb
    real(dp) :: x, y, z, theta, phi
    complex(dp) :: ylm

    natoms=mtk%natoms()
    if(size(flag) /= natoms)then
      write(*,'(3a)')'order parameter "',trim(self%type),'": flag must have one element per atom'
      error stop
    end if
    call mtk%neighbors(self%rcut,first,list,dx,dy,dz,self%center_type,self%neighbor_type)

    if(allocated(self%op_value))then
      if(size(self%op_value) /= natoms)deallocate(self%op_value)
    end if
    if(.not. allocated(self%op_value))allocate(self%op_value(natoms))
    self%op_value=0._pr

    !** the atoms whose q_lm is needed
    needed=flag
    if(with_neighbors)then
      do atm=1,natoms
        if(flag(atm))needed(list(first(atm):first(atm+1)-1))=.true.
      end do
    end if

    associate(l=>self%l)
      allocate(qlm(-l:l,natoms))
      qlm=(0._dp,0._dp)
      do atm=1,natoms
        if(.not. needed(atm))cycle
        nb=first(atm+1)-first(atm)
        if(nb == 0)cycle
        do k=first(atm),first(atm+1)-1
          x=real(dx(k),dp); y=real(dy(k),dp); z=real(dz(k),dp)
          theta=atan2(sqrt(x*x+y*y),z)
          phi=atan2(y,x)
          !** Y_l,-m = (-1)^m conjg(Y_lm)
          qlm(0,atm)=qlm(0,atm)+sp_hrmcs(l,0,theta,phi)
          do m=1,l
            ylm=sp_hrmcs(l,m,theta,phi)
            qlm(m,atm)=qlm(m,atm)+ylm
            qlm(-m,atm)=qlm(-m,atm)+(-1)**m*conjg(ylm)
          end do
        end do
        qlm(:,atm)=qlm(:,atm)/real(nb,dp)
      end do
    end associate
  end subroutine compute_qlm

  !** For the atoms i with flag(i) true, qbar_lm(i) = ( q_lm(i) + sum_j q_lm(j) )/( N_b(i) + 1 )
  !** in place of q_lm(i); zero for the other atoms
  subroutine average_qlm(flag,first,list,qlm)
    logical, dimension(:), intent(in) :: flag
    integer, dimension(:), intent(in) :: first, list
    complex(dp), dimension(:,:), allocatable, intent(inout) :: qlm

    complex(dp), dimension(:,:), allocatable :: qbar
    integer :: atm, k

    allocate(qbar,mold=qlm)
    qbar=(0._dp,0._dp)
    do atm=1,size(qlm,2)
      if(.not. flag(atm))cycle
      qbar(:,atm)=qlm(:,atm)
      do k=first(atm),first(atm+1)-1
        qbar(:,atm)=qbar(:,atm)+qlm(:,list(k))
      end do
      qbar(:,atm)=qbar(:,atm)/real(first(atm+1)-first(atm)+1,dp)
    end do
    call move_alloc(qbar,qlm)
  end subroutine average_qlm

  !** sum_m |q_lm|^2
  pure function norm_sq(q)
    complex(dp), dimension(:), intent(in) :: q
    real(dp) :: norm_sq
    norm_sq=real(dot_product(q,q),dp)
  end function norm_sq

  !** op_value(i) = sqrt( 4 pi/(2l+1) sum_m |qlm(m,i)|^2 ) for the atoms with flag(i) true
  subroutine set_q(self,flag,qlm)
    class(steinhardt_op), intent(inout) :: self
    logical, dimension(:), intent(in) :: flag
    complex(dp), dimension(:,:), intent(in) :: qlm
    integer :: atm

    do atm=1,size(qlm,2)
      if(flag(atm))self%op_value(atm)=real(sqrt(4._dp*PI/real(2*self%l+1,dp)*norm_sq(qlm(:,atm))),pr)
    end do
  end subroutine set_q

  !** op_value(i) = w_l of qlm(:,i) for the atoms with flag(i) true
  subroutine set_w(self,flag,qlm)
    class(steinhardt_op), intent(inout) :: self
    logical, dimension(:), intent(in) :: flag
    complex(dp), dimension(:,:), intent(in) :: qlm
    integer :: atm
    real(dp) :: qsq

    do atm=1,size(qlm,2)
      if(.not. flag(atm))cycle
      qsq=norm_sq(qlm(:,atm))
      if(qsq > QSQ_MIN)self%op_value(atm)=real(SteinhardtW(self%l,qlm(:,atm),sqrt(qsq)),pr)
    end do
  end subroutine set_w

  subroutine compute_ql(self,mtk,flag)
    class(ql), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    logical, dimension(:), intent(in) :: flag
    integer, dimension(:), allocatable :: first, list
    complex(dp), dimension(:,:), allocatable :: qlm

    call self%compute_qlm(mtk,flag,.false.,first,list,qlm)
    call set_q(self,flag,qlm)
  end subroutine compute_ql

  subroutine compute_wl(self,mtk,flag)
    class(wl), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    logical, dimension(:), intent(in) :: flag
    integer, dimension(:), allocatable :: first, list
    complex(dp), dimension(:,:), allocatable :: qlm

    call self%compute_qlm(mtk,flag,.false.,first,list,qlm)
    call set_w(self,flag,qlm)
  end subroutine compute_wl

  subroutine compute_ql_avg(self,mtk,flag)
    class(ql_avg), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    logical, dimension(:), intent(in) :: flag
    integer, dimension(:), allocatable :: first, list
    complex(dp), dimension(:,:), allocatable :: qlm

    call self%compute_qlm(mtk,flag,.true.,first,list,qlm)
    call average_qlm(flag,first,list,qlm)
    call set_q(self,flag,qlm)
  end subroutine compute_ql_avg

  subroutine compute_wl_avg(self,mtk,flag)
    class(wl_avg), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    logical, dimension(:), intent(in) :: flag
    integer, dimension(:), allocatable :: first, list
    complex(dp), dimension(:,:), allocatable :: qlm

    call self%compute_qlm(mtk,flag,.true.,first,list,qlm)
    call average_qlm(flag,first,list,qlm)
    call set_w(self,flag,qlm)
  end subroutine compute_wl_avg

  subroutine compute_lql(self,mtk,flag)
    class(lql), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    logical, dimension(:), intent(in) :: flag
    integer, dimension(:), allocatable :: first, list
    complex(dp), dimension(:,:), allocatable :: qlm
    integer :: atm, k, nb
    real(dp) :: qsq, s

    call self%compute_qlm(mtk,flag,.true.,first,list,qlm)
    !** normalize q_lm
    do atm=1,size(qlm,2)
      qsq=norm_sq(qlm(:,atm))
      if(qsq > QSQ_MIN)then
        qlm(:,atm)=qlm(:,atm)/sqrt(qsq)
      else
        qlm(:,atm)=(0._dp,0._dp)
      end if
    end do
    do atm=1,size(qlm,2)
      if(.not. flag(atm))cycle
      nb=first(atm+1)-first(atm)
      if(nb == 0)cycle
      s=0._dp
      do k=first(atm),first(atm+1)-1
        s=s+real(dot_product(qlm(:,atm),qlm(:,list(k))),dp)
      end do
      self%op_value(atm)=real(s/real(nb,dp),pr)
    end do
  end subroutine compute_lql

end module steinhardt
