!** A classifier tells, from the order parameters of an atom, whether the atom is
!** crystal-like. The concrete classifiers (e.g. a support vector machine) extend
!** base_classifier in their own modules.
!**
!** A classifier does not know the order parameters themselves: it works on their
!** values, the features of an atom.
module classifier
  use md_mtk, only: pr
  use json_module, only: json_core, json_value
  implicit none
  private

  integer, parameter :: strlen=32

  type, abstract :: base_classifier
    !** value of "classifier" in the input file, e.g. "svm"
    character(len=strlen) :: type=''
    !** number of features of an atom (the number of order parameters)
    integer :: n_features=0
  contains
    procedure(read_params_interface), deferred :: read_params
    procedure(predict_interface), deferred :: predict
  end type base_classifier

  abstract interface
    !** Reads the parameters of the classifier from its definition p0 in the input file.
    !** n_features is the number of features the classifier will be given: the reader
    !** checks that its parameters are for that number, and stores it in self%n_features.
    subroutine read_params_interface(self,jCore,p0,n_features)
      import
      class(base_classifier), intent(inout) :: self
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer :: p0
      integer, intent(in) :: n_features
    end subroutine read_params_interface

    !** Classifies the atoms i (atom ID) with flag(i) true:
    !**   x(k,i)           feature k of atom i (k = 1 .. n_features, in the order of the
    !**                    order parameters in the input file)
    !**   flag(i)          the atoms to classify
    !**   crystal_like(i)  true if atom i is classified as crystal-like; false for the
    !**                    atoms that are not classified
    !** flag and crystal_like have one element per atom, x one column per atom.
    subroutine predict_interface(self,x,flag,crystal_like)
      import
      class(base_classifier), intent(in) :: self
      real(pr), dimension(:,:), intent(in) :: x
      logical, dimension(:), intent(in) :: flag
      logical, dimension(:), intent(out) :: crystal_like
    end subroutine predict_interface
  end interface

  interface
    !** Reads the classifier of the definition p0 of the input file (the entry "crystal"),
    !** e.g.
    !**   {"classifier": "svm", "weights": [1.5, -0.8], "intercept": -0.35, ...}
    !** clf is allocated to the concrete classifier named by "classifier"; its read_params
    !** then reads the parameters. n_features is the number of features the classifier
    !** will be given (the number of order parameters).
    !** The body is in the submodule classifier_read (classifier_read.f90), which can name
    !** the concrete classifiers: they are defined in modules that use this one.
    module subroutine read_classifier(jCore,p0,n_features,clf)
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer :: p0
      integer, intent(in) :: n_features
      class(base_classifier), allocatable, intent(out) :: clf
    end subroutine read_classifier
  end interface

  public :: base_classifier, read_classifier, strlen
end module classifier
