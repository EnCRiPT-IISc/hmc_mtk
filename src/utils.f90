module utils
  use md_mtk, only: pr
  implicit none
  public

contains
  !====================================================================================================
  !** matrix is the (symmetric) connection matrix. On input, row marks the atoms to be
  !** considered; on output, it marks the atoms of the largest cluster. cls_size is the
  !** size of that cluster.
  pure subroutine IdentifyLargestCluster(matrix,row,cls_size)
    logical, dimension(:,:), intent(in) :: matrix
    logical, dimension(:), intent(inout)   :: row
    integer, intent(out) :: cls_size

    integer :: natoms, loc
    logical, dimension(:,:), allocatable :: tmp_matrix
    logical, dimension(:), allocatable :: head
    integer, dimension(:), allocatable :: n

    natoms=size(matrix,1)
    allocate(head(natoms),n(natoms))
    tmp_matrix=matrix
    call IdentifyClusters(tmp_matrix,row,head)
    where(head)
      n=count(tmp_matrix,2)
    elsewhere
      n=0
    end where
    cls_size=maxval(n)
    loc=maxloc(n,1)
    !** the row of a cluster's head holds all the atoms of the cluster
    row=tmp_matrix(loc,:)
    deallocate(head, tmp_matrix)
    
  end subroutine IdentifyLargestCluster
  !====================================================================================================
  pure subroutine IdentifyClusters(matrix,row,head)
    logical, dimension(:,:), intent(inout) :: matrix
    logical, dimension(:), intent(inout)   :: row
    logical, dimension(:), intent(out)     :: head

    integer :: atm1, atm2, natoms
    integer :: icount

    !** identify the clusters
    natoms=size(matrix,1)
    do atm1=1,natoms
      if(.not. row(atm1))then
        matrix(atm1,:)=.false.
        matrix(:,atm1)=.false.
      end if
    end do
    head=.false.
    do atm1=1,natoms
      if(row(atm1))then
        row(atm1)=.false.
        head(atm1)=.true.
        !**keep combining rows until all matrix(atm1,atm2)=1 have row(atm2)=false**
        do
          icount=0        
          do atm2=atm1+1,natoms
            if(matrix(atm1,atm2) .and. row(atm2)) then
              icount=icount+1
              row(atm2)=.false.
              !**determine union of the two rows**
              matrix(atm1,:)=matrix(atm1,:) .or. matrix(atm2,:)
            endif
          enddo
          if(icount == 0)exit
        end do
      endif
    enddo
    
  end subroutine IdentifyClusters

  !=========================================================================================
  ! Calculates the cross product of two vectors
  !=========================================================================================
  pure function CROSS_PRODUCT(array1,array2) result(array)
    real(PR), dimension(3), intent(In) :: array1,array2
    real(PR), dimension(3)             :: array

    array(1)=array1(2)*array2(3)- array1(3)*array2(2)
    array(2)=array1(3)*array2(1)- array1(1)*array2(3)
    array(3)=array1(1)*array2(2)- array1(2)*array2(1)
  end function CROSS_PRODUCT

end module utils
