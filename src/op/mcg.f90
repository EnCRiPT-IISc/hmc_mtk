!** Mutually coordinated guest (MCG) order parameter for the nucleation of gas hydrates
!** (Barnes et al., J. Chem. Phys. 140, 164506 (2014)). In the input file:
!**   {"type": "mcg", "center_type": ["CH4"], "water_type": ["O"]}
!** with the optional members "rcut" (9.0), "water_rcut" (6.0), "angle" (45.0) and
!** "min_shared_waters" (5); the values in brackets are taken when a member is absent.
!**
!** The guests are the atoms of the types center_type (one site per guest) and the
!** waters the atoms of the types water_type (the oxygens). Two guests i and j are a
!** mutually coordinated pair if
!**   - they are within rcut of each other, and
!**   - at least min_shared_waters waters are shared: within water_rcut of both guests
!**     and, seen from each guest, within "angle" degrees of the line to the other guest.
!**
!** The value of a guest marked in the argument flag of compute (cluster_flag of the
!** module cluster) is the number of its mutually coordinated partners, marked or not;
!** it is zero for the other atoms. The pairs of which both guests are marked are kept
!** and given by get_pairs: with "connectivity": "op" the module crystal connects the
!** guests of a crystal through them.
module mcg
  use md_mtk, only: md_system, pr
  use json_module, only: json_core, json_value
  use order_parameter, only: base_op, read_types
  implicit none
  private

  type, extends(base_op) :: mcg_op
    !** atom types (type numbers of the md engine) of the guests and of the waters
    integer, dimension(:), allocatable :: center_type, water_type
    !** two guests within rcut can be a pair; a water within water_rcut of a guest is
    !** in its shell
    real(pr) :: rcut=9._pr, water_rcut=6._pr
    !** opening angle of the cone (degrees) and its cosine
    real(pr) :: angle=45._pr, cos_cut=0._pr
    !** smallest number of shared waters of a mutually coordinated pair
    integer :: min_shared=5
    !** number of mutually coordinated partners of every atom (indexed by atom ID); zero
    !** for the atoms for which it is not computed
    integer, dimension(:), allocatable :: op_value
    !** the mutually coordinated pairs of which both guests are marked, in the form of
    !** the neighbor list of the md engine: pair_list(pair_first(i):pair_first(i+1)-1)
    !** are the partners of atom i
    integer, dimension(:), allocatable :: pair_first, pair_list
  contains
    procedure :: read_params
    procedure :: compute
    procedure :: get_values
    procedure :: get_pairs
  end type mcg_op

  public :: mcg_op
contains
  !** Reads the parameters from the definition p0. rcut must not exceed the pair cutoff
  !** of the md engine, and the box must be large enough for a water to have one image
  !** only near a pair of guests.
  subroutine read_params(self,mtk,jCore,p0)
    class(mcg_op), intent(inout) :: self
    type(md_system), intent(in) :: mtk
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0

    real(pr), parameter :: pi=3.14159265358979_pr
    real(pr) :: value, box_min, box_max
    integer :: ivalue
    logical :: is_found

    self%provides_pairs=.true.

    call read_types(jCore,p0,"center_type",mtk,self%center_type,who())
    call read_types(jCore,p0,"water_type",mtk,self%water_type,who())

    !** the optional members: the default stays when one is absent
    call jCore%get(p0,"rcut",value,is_found)
    if(is_found)self%rcut=value
    call jCore%get(p0,"water_rcut",value,is_found)
    if(is_found)self%water_rcut=value
    call jCore%get(p0,"angle",value,is_found)
    if(is_found)self%angle=value
    call jCore%get(p0,"min_shared_waters",ivalue,is_found)
    if(is_found)self%min_shared=ivalue

    if(self%rcut <= 0._pr)call stop_with('"rcut" must be positive')
    if(self%rcut > mtk%cutoff())call stop_with('"rcut" must not exceed the pair cutoff of the md engine')
    if(self%water_rcut <= 0._pr)call stop_with('"water_rcut" must be positive')
    if(self%water_rcut > self%rcut)call stop_with('"water_rcut" must not exceed "rcut"')
    if(self%angle <= 0._pr .or. self%angle > 90._pr)call stop_with('"angle" must be above 0 and at most 90 degrees')
    if(self%min_shared < 1)call stop_with('"min_shared_waters" must be at least 1')
    self%cos_cut=cos(self%angle*pi/180._pr)

    !** the vectors from the two guests of a pair to a shared water must end at the same
    !** image of the water: true if the box, also the smallest one that a volume move
    !** can reach, is longer than rcut + 2 water_rcut
    call mtk%box_limits(box_min,box_max)
    if(box_min <= self%rcut+2._pr*self%water_rcut)&
      call stop_with('the box is too small: it must be longer than "rcut" + 2 "water_rcut"')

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

  !** op_value(i) = number of mutually coordinated partners of guest i, for the guests
  !** with flag(i) true; the pairs of two such guests are stored for get_pairs.
  !** The md engine fills the neighbor lists on rank 0 only: on the other ranks no guest
  !** has partners.
  subroutine compute(self,mtk,flag)
    class(mcg_op), intent(inout) :: self
    type(md_system), intent(inout) :: mtk
    logical, dimension(:), intent(in) :: flag

    !** guests within rcut of every guest, and waters within water_rcut of every guest
    integer, dimension(:), allocatable :: g_first, g_list, w_first, w_list
    real(pr), dimension(:), allocatable :: gx, gy, gz, wx, wy, wz
    !** entry(w): position of water w in the list of the present guest i, else 0
    integer, dimension(:), allocatable :: entry
    !** the pairs to store, each once
    integer, dimension(:), allocatable :: pair_a, pair_b, fill
    integer :: natoms, n_pairs, i, j, k, kg, ki, kj, n_shared
    real(pr) :: r(3), vi(3), vj(3), d, di, dj
    logical :: both

    natoms=mtk%natoms()
    if(size(flag) /= natoms)then
      write(*,'(3a)')'order parameter "',trim(self%type),'": flag must have one element per atom'
      error stop
    end if
    !** all the ranks of the md engine make these two calls. The lists hold every guest,
    !** marked or not: a partner outside the cluster has its list of waters too.
    call mtk%neighbors(self%rcut,g_first,g_list,gx,gy,gz,self%center_type,self%center_type)
    call mtk%neighbors(self%water_rcut,w_first,w_list,wx,wy,wz,self%center_type,self%water_type)

    if(allocated(self%op_value))then
      if(size(self%op_value) /= natoms)deallocate(self%op_value)
    end if
    if(.not. allocated(self%op_value))allocate(self%op_value(natoms))
    self%op_value=0

    allocate(entry(natoms),pair_a(size(g_list)),pair_b(size(g_list)))
    entry=0
    n_pairs=0
    do i=1,natoms
      if(.not. flag(i))cycle
      if(g_first(i+1) == g_first(i))cycle
      do ki=w_first(i),w_first(i+1)-1
        entry(w_list(ki))=ki
      end do

      do kg=g_first(i),g_first(i+1)-1
        j=g_list(kg)
        !** a pair of two marked guests is examined once, from the guest of lower ID
        both=flag(j)
        if(both .and. j < i)cycle

        !** shared waters: in the shells of i and of j, and inside the cone at each
        !** guest around the line to the other one
        r=[gx(kg),gy(kg),gz(kg)]
        d=sqrt(sum(r**2))
        n_shared=0
        do kj=w_first(j),w_first(j+1)-1
          ki=entry(w_list(kj))
          if(ki == 0)cycle
          vi=[wx(ki),wy(ki),wz(ki)]
          vj=[wx(kj),wy(kj),wz(kj)]
          di=sqrt(sum(vi**2))
          dj=sqrt(sum(vj**2))
          if(di < 1.e-5_pr .or. dj < 1.e-5_pr .or. d < 1.e-5_pr)cycle
          if(dot_product(vi,r) >= self%cos_cut*di*d .and. -dot_product(vj,r) >= self%cos_cut*dj*d)&
            n_shared=n_shared+1
        end do

        if(n_shared >= self%min_shared)then
          self%op_value(i)=self%op_value(i)+1
          if(both)then
            self%op_value(j)=self%op_value(j)+1
            n_pairs=n_pairs+1
            pair_a(n_pairs)=i
            pair_b(n_pairs)=j
          end if
        end if
      end do

      do ki=w_first(i),w_first(i+1)-1
        entry(w_list(ki))=0
      end do
    end do

    !** the stored pairs as a full list: j for i and i for j
    if(allocated(self%pair_first))deallocate(self%pair_first)
    if(allocated(self%pair_list))deallocate(self%pair_list)
    allocate(self%pair_first(natoms+1),self%pair_list(2*n_pairs),fill(natoms))
    fill=0
    do k=1,n_pairs
      fill(pair_a(k))=fill(pair_a(k))+1
      fill(pair_b(k))=fill(pair_b(k))+1
    end do
    self%pair_first(1)=1
    do i=1,natoms
      self%pair_first(i+1)=self%pair_first(i)+fill(i)
    end do
    fill=0
    do k=1,n_pairs
      i=pair_a(k)
      j=pair_b(k)
      self%pair_list(self%pair_first(i)+fill(i))=j
      self%pair_list(self%pair_first(j)+fill(j))=i
      fill(i)=fill(i)+1
      fill(j)=fill(j)+1
    end do
  end subroutine compute

  !** x(i) = op_value(i), as real numbers (see get_values of base_op)
  subroutine get_values(self,x)
    class(mcg_op), intent(in) :: self
    real(pr), dimension(:), intent(out) :: x

    if(.not. allocated(self%op_value))then
      write(*,'(3a)')'order parameter "',trim(self%type),'": get_values is called before compute'
      error stop
    end if
    if(size(x) /= size(self%op_value))then
      write(*,'(3a)')'order parameter "',trim(self%type),'": x must have one element per atom'
      error stop
    end if
    x=real(self%op_value,pr)
  end subroutine get_values

  !** The mutually coordinated pairs of marked guests found by the last call of compute
  !** (see get_pairs of base_op)
  subroutine get_pairs(self,first,list)
    class(mcg_op), intent(in) :: self
    integer, dimension(:), allocatable, intent(out) :: first, list

    if(.not. allocated(self%pair_first))then
      write(*,'(3a)')'order parameter "',trim(self%type),'": get_pairs is called before compute'
      error stop
    end if
    first=self%pair_first
    list=self%pair_list
  end subroutine get_pairs

end module mcg
