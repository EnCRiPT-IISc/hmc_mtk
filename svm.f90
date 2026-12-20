!** Linear support vector machine. An atom with the features x(1..n) is crystal-like if
!**
!**   f(x) = intercept + sum_k weights(k) (x(k)-mean(k))/scale(k)  >  0
!**
!** mean and scale are those of the standardization of the features used when the
!** machine was trained (mean 0 and scale 1 if the features were not standardized).
!** In the input file (the entry "crystal"), for two order parameters:
!**   "classifier": "svm", "weights": [1.5, -0.8], "intercept": -0.35,
!**   "mean": [0.4, 6.0], "scale": [0.1, 2.0]
!** "mean" and "scale" are optional. The numbers are in the order of the order
!** parameters in the input file.
module svm
  use md_mtk, only: pr, dp
  use json_module, only: json_core, json_value
  use classifier, only: base_classifier
  implicit none
  private

  type, extends(base_classifier) :: svm_classifier
    !** one element per feature
    real(pr), dimension(:), allocatable :: weights, mean, scale
    real(pr) :: intercept=0._pr
  contains
    procedure :: read_params
    procedure :: predict
    procedure :: decision
  end type svm_classifier

  public :: svm_classifier
contains
  !** Reads the parameters of the machine from its definition p0 in the input file.
  !** n_features is the number of features: "weights", "mean" and "scale" must have that
  !** many numbers.
  subroutine read_params(self,jCore,p0,n_features)
    class(svm_classifier), intent(inout) :: self
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0
    integer, intent(in) :: n_features

    logical :: is_found

    self%n_features=n_features

    call jCore%get(p0,"weights",self%weights,is_found)
    if(.not. is_found)call stop_with('"weights" not found (a list of numbers is expected)')
    call check_size("weights",size(self%weights))

    call jCore%get(p0,"intercept",self%intercept,is_found)
    if(.not. is_found)call stop_with('"intercept" not found')

    !** standardization of the features (optional)
    call jCore%get(p0,"mean",self%mean,is_found)
    if(is_found)then
      call check_size("mean",size(self%mean))
    else
      if(allocated(self%mean))deallocate(self%mean)
      allocate(self%mean(n_features))
      self%mean=0._pr
    end if

    call jCore%get(p0,"scale",self%scale,is_found)
    if(is_found)then
      call check_size("scale",size(self%scale))
      if(any(self%scale <= 0._pr))call stop_with('the numbers of "scale" must be positive')
    else
      if(allocated(self%scale))deallocate(self%scale)
      allocate(self%scale(n_features))
      self%scale=1._pr
    end if

  contains
    subroutine check_size(key,n)
      character(len=*), intent(in) :: key
      integer, intent(in) :: n
      character(len=12) :: c1, c2

      if(n == n_features)return
      write(c1,'(i0)')n
      write(c2,'(i0)')n_features
      call stop_with('"'//key//'" has '//trim(c1)//' numbers, but there are '//trim(c2)// &
                     ' order parameters')
    end subroutine check_size

    subroutine stop_with(message)
      character(len=*), intent(in) :: message
      write(*,'(2a)')'classifier "svm": ',message
      error stop
    end subroutine stop_with
  end subroutine read_params

  !** Value f(x) of the decision function for an atom with the features x (computed in
  !** double precision)
  function decision(self,x) result(f)
    class(svm_classifier), intent(in) :: self
    real(pr), dimension(:), intent(in) :: x
    real(dp) :: f

    f=real(self%intercept,dp) &
     +sum(real(self%weights,dp)*(real(x,dp)-real(self%mean,dp))/real(self%scale,dp))
  end function decision

  !** crystal_like(i) = (f(x(:,i)) > 0) for the atoms with flag(i) true; false for the
  !** other atoms (see predict of base_classifier)
  subroutine predict(self,x,flag,crystal_like)
    class(svm_classifier), intent(in) :: self
    real(pr), dimension(:,:), intent(in) :: x
    logical, dimension(:), intent(in) :: flag
    logical, dimension(:), intent(out) :: crystal_like

    integer :: atm

    if(.not. allocated(self%weights))then
      write(*,'(a)')'classifier "svm": predict is called before read_params'
      error stop
    end if
    if(size(x,1) /= self%n_features)then
      write(*,'(a)')'classifier "svm": x must have one row per order parameter'
      error stop
    end if
    if(size(x,2) /= size(flag) .or. size(crystal_like) /= size(flag))then
      write(*,'(a)')'classifier "svm": x, flag and crystal_like must have one element per atom'
      error stop
    end if

    crystal_like=.false.
    do atm=1,size(flag)
      if(flag(atm))crystal_like(atm)=(self%decision(x(:,atm)) > 0._dp)
    end do
  end subroutine predict

end module svm
