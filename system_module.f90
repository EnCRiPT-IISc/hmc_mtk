module system_module
  use md_mtk, only: md_system, pr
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
    integer :: n_atoms
    real(pr), dimension(:), allocatable :: xdata
    integer, dimension(:), allocatable :: AtomType

    !** box length and bias
    real(pr) :: box, bias
    real(pr) :: new_box, new_bias
    logical :: bias_flag
  contains
    procedure :: read_from_mtk
    procedure :: initial_calculations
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

    subroutine print_interface(system,log_unit,move_no)
      import
      class(base_system), intent(in) :: system
      integer, intent(in) :: log_unit, move_no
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

contains
  !** Reads the variables of the md engine.
  !** Call on all ranks. Positions are available on rank 0 only (zero on the other ranks)
  subroutine read_from_mtk(system,mtk)
    class(base_system), intent(inout), target :: system
    type(md_system), intent(inout) :: mtk

    real(pr), dimension(:), allocatable :: rx, ry, rz
    integer, dimension(:), allocatable :: ids, types
    integer :: n

    !** Number of atoms
    n=mtk%natoms()
    system%n_atoms=n

    !** Atom Types, stored by atom ID (the index of the positions)
    allocate(ids(n),types(n))
    call mtk%atoms(ids,types)
    if(allocated(system%AtomType))deallocate(system%AtomType)
    allocate(system%AtomType(n))
    system%AtomType(ids)=types

    !** box size
    system%box=mtk%box_length()

    !** Gather atoms positions
    allocate(rx(n),ry(n),rz(n))
    rx=0._pr
    ry=0._pr
    rz=0._pr
    call mtk%positions(rx,ry,rz)
    if(allocated(system%xdata))deallocate(system%xdata)
    allocate(system%xdata(3*n))
    system%xdata(1::3)=rx
    system%xdata(2::3)=ry
    system%xdata(3::3)=rz

  end subroutine read_from_mtk

  subroutine initial_calculations(system,log_unit)
    class(base_system), intent(inout), target :: system
    integer, intent(in) :: log_unit

    real(pr), dimension(:,:), pointer :: x

    !** initialize variables of system
    call system%init

    !** compute properties
    x(1:3,1:size(system%xdata)/3)=>system%xdata
    call system%compute_properties(x,system%box)
    !** compute biasing potential
    call system%update_properties
    call system%compute_bias
    !** update properties
    call system%update_properties
    !** print log
    call system%print_log(log_unit,0)
  end subroutine initial_calculations

end module system_module
