!** Reading of the classifier of the input file. It is a submodule of classifier so that
!** it can name the concrete classifiers, which are defined in modules that use
!** classifier.
submodule (classifier) classifier_read
  use svm, only: svm_classifier
  implicit none

contains
  module subroutine read_classifier(jCore,p0,n_features,clf)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p0
    integer, intent(in) :: n_features
    class(base_classifier), allocatable, intent(out) :: clf

    character(len=:), allocatable :: type
    logical :: is_found

    call jCore%get(p0,"classifier",type,is_found)
    if(.not. is_found)call stop_with('"classifier" not found')
    type=trim(adjustl(type))
    if(len(type) > strlen)call stop_with('the name of the classifier is too long: "'//type//'"')
    if(n_features < 1)call stop_with('a classifier needs at least one order parameter')

    !** a new classifier is added here (and its module in the use statements)
    select case(type)
    case ('svm')
      allocate(svm_classifier :: clf)
    case default
      call stop_with('unknown classifier "'//type//'"')
    end select
    clf%type=type
    call clf%read_params(jCore,p0,n_features)

  contains
    subroutine stop_with(message)
      character(len=*), intent(in) :: message
      write(*,'(2a)')'read_classifier: ',message
      error stop
    end subroutine stop_with
  end subroutine read_classifier

end submodule classifier_read
