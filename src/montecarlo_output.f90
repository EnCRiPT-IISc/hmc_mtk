!** What hmc writes during a simulation: the log, the properties (cls_data) and the dump.
submodule (montecarlo) montecarlo_output
  implicit none

contains
  module subroutine print_log(self,move_no,acceptance)
    class(hmc), intent(in) :: self
    integer, intent(in) :: move_no
    real(pr), intent(in) :: acceptance

    if(mod(move_no,self%display_frequency) /= 0)return

    if(move_no == 0)write(self%log_unit,100)'#Iter','cluster','crystal','bias','verlet'
    write(self%log_unit,200)move_no,self%current%cluster_size,self%current%crystal_size,self%bias,acceptance
    call flush(self%log_unit)

100 format(a10,4(4x,a10))
200 format(3(i10,4x),2(f10.4,4x))
  end subroutine print_log

  module subroutine save_properties(self)
    class(hmc), intent(in) :: self

    write(self%cls_unit)self%current%cluster_size,self%current%crystal_size,self%bias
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
    write(self%dump_unit,*)
    do atm=1,self%natoms
      write(self%dump_unit,100)self%mtk%type_name(self%AtomType(atm)),rx(atm),ry(atm),rz(atm)
    end do

100 format(a5,3f15.4)
  end subroutine dump

end submodule montecarlo_output
