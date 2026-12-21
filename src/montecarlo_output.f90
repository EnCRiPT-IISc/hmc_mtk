!** What hmc writes during a simulation: the log, the properties (cls_data) and the dump.
submodule (montecarlo) montecarlo_output
  use collective_variable, only: strlen
  implicit none

contains
  module subroutine print_log(self,move_no,acceptance)
    class(hmc), intent(in) :: self
    integer, intent(in) :: move_no
    real(pr), intent(in) :: acceptance

    character(len=:), allocatable :: head_format, line_format
    character(len=strlen), dimension(:), allocatable :: title
    character(len=12) :: width, decimals
    integer :: i, j, w, d

    if(mod(move_no,self%display_frequency) /= 0)return

    !** One column per collective variable, between those of the crystal and of the
    !** bias. It is headed by the name with its blanks replaced by underscores, and is as
    !** wide as the name if that is longer than the 10 characters of the other columns.
    !** A value is written with four decimals, or with fewer if it is too large for the
    !** column (a volume, for example).
    allocate(title(size(self%cv)))
    head_format='(a10,2(4x,a10)'
    line_format='(3(i10,4x)'
    do i=1,size(self%cv)
      title(i)=self%cv(i)%cv%name
      do j=1,len_trim(title(i))
        if(title(i)(j:j) == ' ')title(i)(j:j)='_'
      end do
      w=max(10,len_trim(title(i)))
      d=4
      associate(value=>self%current%cv(i))
        !** w-d-1 digits before the point, one less for a negative value
        do while(d > 0 .and. abs(value) >= 10._pr**(w-d-1-merge(1,0,value < 0._pr)))
          d=d-1
        end do
      end associate
      write(width,'(i0)')w
      write(decimals,'(i0)')d
      head_format=head_format//',4x,a'//trim(width)
      line_format=line_format//',f'//trim(width)//'.'//trim(decimals)//',4x'
    end do
    head_format=head_format//',2(4x,a10))'
    line_format=line_format//',f10.4,4x,f10.4)'

    if(move_no == 0)write(self%log_unit,head_format)'#Iter','cluster','crystal', &
      (adjustr(title(i)(1:max(10,len_trim(title(i))))),i=1,size(title)),'bias','verlet'
    write(self%log_unit,line_format)move_no,self%current%cluster_size,self%current%crystal_size, &
      self%current%cv,self%bias,acceptance
    call flush(self%log_unit)
  end subroutine print_log

  module subroutine save_properties(self)
    class(hmc), intent(in) :: self

    write(self%cls_unit)self%current%cluster_size,self%current%crystal_size,size(self%current%cv), &
      self%current%cv,self%bias
  end subroutine save_properties

  module subroutine dump(self,move_no)
    class(hmc), intent(inout) :: self
    integer, intent(in) :: move_no

    real(pr), dimension(:), allocatable :: rx, ry, rz
    integer :: atm

    if(self%dump_frequency == 0)return
    if(mod(move_no,self%dump_frequency) /= 0)return

    !** gather atom positions (on all ranks; filled on rank 0 only)
    allocate(rx(self%natoms),ry(self%natoms),rz(self%natoms))
    call self%mtk%positions(rx,ry,rz)
    if(self%rank /= 0)return

    write(self%dump_unit,*)self%natoms
    !** the comment line of the xyz format holds the box length
    write(self%dump_unit,'(a,f12.5)')'box length ',self%mtk%box_length()
    do atm=1,self%natoms
      write(self%dump_unit,100)self%mtk%type_name(self%AtomType(atm)),rx(atm),ry(atm),rz(atm)
    end do

100 format(a5,3f15.4)
  end subroutine dump

end submodule montecarlo_output
