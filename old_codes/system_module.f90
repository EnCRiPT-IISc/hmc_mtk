module system_module
  use md_mtk, only: pr
  use json_module, only: json_core, json_value
  implicit none
  public
  save

  type, abstract :: base_system
    !** hmc variables
    real(pr) :: temperature
    integer :: number_of_moves
    integer :: display_frequency
    integer :: dump_frequency
    integer :: n_move_types

    !** md engine variables
    integer :: natoms, natom_types
    real(pr), dimension(:), allocatable :: xdata
    integer, dimension(:), allocatable :: AtomType

    !** box length and bias
    real(pr) :: box, bias
    real(pr) :: new_box, new_bias
    logical :: bias_flag
  contains
    procedure(read_interface), deferred :: read_params
    procedure(init_interface), deferred :: init
    procedure(dump_interface), deferred :: dump
    procedure(compute_interface), deferred :: compute_properties
    procedure(update_interface), deferred :: update_properties
    procedure(save_interface), deferred :: save_properties
    procedure(print_interface), deferred :: print_log
    procedure(bias_interface), deferred :: compute_bias
    procedure(exchange_current_interface), deferred :: exchange_current_for_bias
  end type base_system

  abstract interface
    subroutine read_interface(system,jCore,p0)
      import
      class(base_system), intent(inout), target :: system
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer      :: p0
    end subroutine read_interface

    subroutine init_interface(system)
      import
      class(base_system), intent(inout), target :: system
    end subroutine init_interface

    subroutine dump_interface(system,dump_unit,move_no)
      import
      class(base_system), intent(in), target :: system
      integer, intent(in) :: dump_unit, move_no
    end subroutine dump_interface

    subroutine compute_interface(system,x,box)
      import
      class(base_system), intent(inout) :: system
      real(pr), dimension(:,:), intent(in) :: x
      real(pr), intent(in) :: box
    end subroutine compute_interface

    subroutine update_interface(system)
      import
      class(base_system), intent(inout) :: system
    end subroutine update_interface

    subroutine save_interface(system,cls_unit)
      import
      class(base_system), intent(inout) :: system
      integer, intent(in) :: cls_unit
    end subroutine save_interface

    !** acceptance: fraction of the moves of the first type that were accepted
    subroutine print_interface(system,log_unit,move_no,acceptance)
      import
      class(base_system), intent(in) :: system
      integer, intent(in) :: log_unit, move_no
      real(pr), intent(in) :: acceptance
    end subroutine print_interface

    subroutine bias_interface(system)
      import
      class(base_system), intent(inout) :: system
    end subroutine bias_interface

    subroutine exchange_current_interface(system, partner_world_rank, my_new_bias, bias_valid)
      import
      class(base_system), intent(inout) :: system
      integer, intent(in) :: partner_world_rank
      real(pr), intent(out) :: my_new_bias
      logical, intent(out) :: bias_valid
    end subroutine exchange_current_interface
  end interface

end module system_module
