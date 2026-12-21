!** The properties of a configuration (with the collective variables) and the bias
!** computed from them.
submodule (montecarlo) montecarlo_properties
  use cluster, only: compute_cluster
  use crystal, only: compute_crystal
  implicit none

contains
  module subroutine compute_properties(self)
    class(hmc), intent(inout), target :: self

    real(pr), dimension(:), allocatable :: rx, ry, rz
    real(pr) :: box
    integer :: i

    associate(mtk => self%mtk, ops => self%cluster_op, cvs => self%cv, p => self%trial)
      call compute_cluster(mtk,p%cluster_size,p%cluster_flag)
      do i=1,size(ops)
        call ops(i)%op%compute(mtk,p%cluster_flag)
      end do
      call compute_crystal(mtk,ops,p%cluster_flag,p%crystal_size,p%crystal_flag)

      !** collective variables. They need the positions, which are gathered here on all
      !** ranks (and only if there are collective variables); the values are computed on
      !** rank 0, where the positions and the flags are filled.
      if(.not. allocated(p%cv))allocate(p%cv(size(cvs)))
      p%cv=0._pr
      if(size(cvs) > 0)then
        allocate(rx(self%natoms),ry(self%natoms),rz(self%natoms))
        call mtk%positions(rx,ry,rz)
        !** the box length of this configuration: a volume move changes it
        box=mtk%box_length()
        if(self%rank == 0)then
          do i=1,size(cvs)
            call cvs(i)%cv%compute(box,rx,ry,rz,p%cluster_flag,p%crystal_flag,p%cv(i))
          end do
        end if
      end if
    end associate
  end subroutine compute_properties

  module function compute_bias(self,p) result(bias)
    class(hmc), intent(in) :: self
    type(properties), intent(in) :: p
    real(pr) :: bias

    bias=self%kn*(real(p%cluster_size,pr)-self%n0)**2+self%km*(real(p%crystal_size,pr)-self%m0)**2
    if(size(self%k_cv) > 0)bias=bias+sum(self%k_cv*(p%cv-self%cv0)**2)
  end function compute_bias

end submodule montecarlo_properties
