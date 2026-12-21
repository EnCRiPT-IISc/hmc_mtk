!** The properties of a configuration and the bias computed from them.
submodule (montecarlo) montecarlo_properties
  use cluster, only: compute_cluster
  use crystal, only: compute_crystal
  implicit none

contains
  module subroutine compute_properties(self)
    class(hmc), intent(inout), target :: self

    integer :: i

    associate(mtk => self%mtk, ops => self%cluster_op, p => self%trial)
      call compute_cluster(mtk,p%cluster_size,p%cluster_flag)
      do i=1,size(ops)
        call ops(i)%op%compute(mtk,p%cluster_flag)
      end do
      call compute_crystal(mtk,ops,p%cluster_flag,p%crystal_size,p%crystal_flag)
    end associate
  end subroutine compute_properties

  module function compute_bias(self,p) result(bias)
    class(hmc), intent(in) :: self
    type(properties), intent(in) :: p
    real(pr) :: bias

    bias=self%kn*(real(p%cluster_size,pr)-self%n0)**2+self%km*(real(p%crystal_size,pr)-self%m0)**2
  end function compute_bias

end submodule montecarlo_properties
