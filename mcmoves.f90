module mcmoves
  use mpi_f08, only: MPI_comm
  use md_mtk, only: md_system, sp
  use json_module, only: json_core, json_value
  use system_module, only: base_system
  implicit none
  public

  type, abstract :: base_move
    integer :: n_moves=0,n_accpt=0
    integer :: frequency=0   ! 0 = stochastic; >0 = called every frequency steps (all replicas)
  contains
    procedure(read_params_interface), deferred :: read_params
    procedure(execute_interface), deferred :: execute  
  end type base_move
  abstract interface
    subroutine read_params_interface(self,jCore,p0)
      import
      class(base_move), intent(inout) :: self
      type(json_core), intent(inout) :: jCore
      type(json_value), pointer :: p0
    end subroutine read_params_interface

    subroutine execute_interface(self,mtk,rank,communicator,system,cls_unit)
      import
      class(base_move), intent(inout) :: self
      type(md_system), intent(inout) :: mtk
      integer, intent(in) :: rank
      type(MPI_comm), intent(in) :: communicator
      class(base_system), intent(inout), target :: system
      integer, intent(in) :: cls_unit
    end subroutine execute_interface
  end interface

  type :: move_container
    class(base_move), allocatable :: move
    real(sp) :: weight
  end type move_container

  type(move_container), dimension(:), allocatable :: MC_Move
  integer :: n_move_types

end module mcmoves
