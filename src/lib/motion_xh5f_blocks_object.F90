!< MOTIOn, the table of the blocks of all the processes.
module motion_xh5f_blocks_object
!< MOTIOn, the table of the blocks of all the processes.
!<
!< One row for each block, those of process 0 first, each process its own in the order it gave them: the same table on every
!< process. The columns are those of `/xh5f/blocks` of the XH5F v1 layout, and the process that has the block.
use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_value
use motion_error_object, only : MOTION_ERROR_TOO_LARGE, MOTION_OK
use mpi
use penf, only : I4P, I8P, R8P
use stringifor, only : string

implicit none
private
public :: xh5f_blocks_object
public :: XH5F_KIND_UNIFORM, XH5F_KIND_RECTILINEAR, XH5F_KIND_CURVILINEAR

integer(I4P), parameter :: XH5F_KIND_UNIFORM     = 1_I4P !< Block of constant spacing.
integer(I4P), parameter :: XH5F_KIND_RECTILINEAR = 2_I4P !< Block with the nodes along each axis.
integer(I4P), parameter :: XH5F_KIND_CURVILINEAR = 3_I4P !< Block with all its nodes.

integer(I4P), parameter :: INTEGERS = 11_I4P !< Integers of a row: kind, level, cells, ghosts.
integer(I4P), parameter :: REALS    = 6_I4P  !< Reals of a row: origin, spacing.

type :: xh5f_blocks_object
   !< The table of the blocks of all the processes.
   integer(I4P)              :: n=0_I4P       !< Number of blocks.
   type(string), allocatable :: name(:)       !< Names [n].
   integer(I4P), allocatable :: owner(:)      !< Process that has the block, its rank in the communicator [n].
   integer(I4P), allocatable :: kind(:)       !< 1 uniform, 2 rectilinear, 3 curvilinear [n].
   integer(I4P), allocatable :: level(:)      !< AMR level, -1 if not given [n].
   integer(I8P), allocatable :: cells(:,:)    !< Stored cells along x, y, z, ghosts included [3,n].
   integer(I4P), allocatable :: ghosts(:,:,:) !< Ghost layers stored at the low and high side of x, y, z, -1 if not given [2,3,n].
   real(R8P),    allocatable :: origin(:,:)   !< Corner of the first stored cell, x, y, z, NaN if not given [3,n].
   real(R8P),    allocatable :: spacing(:,:)  !< Spacing, x, y, z, NaN if not given [3,n].
   contains
      procedure, pass(self) :: append  !< Add a block to the table.
      procedure, pass(self) :: find    !< Return the row of a block.
      procedure, pass(self) :: gather  !< Fill the table with the blocks of all the processes.
      procedure, pass(self) :: reserve !< Make room for some blocks.
endtype xh5f_blocks_object
contains
   subroutine append(self, name, owner, kind, cells, level, ghosts, origin, spacing)
   !< Add a block to the table. The arrays grow by doubling: they may have more elements than the blocks.
   class(xh5f_blocks_object), intent(inout)        :: self        !< The table.
   character(*),              intent(in)           :: name        !< Name of the block.
   integer(I4P),              intent(in)           :: owner       !< Process that has it.
   integer(I4P),              intent(in)           :: kind        !< Its kind.
   integer(I8P),              intent(in)           :: cells(3)    !< Its stored cells.
   integer(I4P),              intent(in), optional :: level       !< Its AMR level.
   integer(I4P),              intent(in), optional :: ghosts(2,3) !< Its ghost layers.
   real(R8P),                 intent(in), optional :: origin(3)   !< The corner of its first stored cell.
   real(R8P),                 intent(in), optional :: spacing(3)  !< Its spacing.
   integer(I4P)                                    :: room        !< Blocks that the arrays hold.

   room = 0_I4P ; if (allocated(self%name)) room = size(self%name, kind=I4P)
   if (self%n + 1_I4P > room) call self%reserve(max(8_I4P, 2_I4P * self%n))
   self%n = self%n + 1_I4P
   self%name(self%n) = trim(adjustl(name))
   self%owner(self%n) = owner
   self%kind(self%n) = kind
   self%cells(:,self%n) = cells
   self%level(self%n) = -1_I4P ; if (present(level)) self%level(self%n) = level
   self%ghosts(:,:,self%n) = -1_I4P ; if (present(ghosts)) self%ghosts(:,:,self%n) = ghosts
   self%origin(:,self%n) = ieee_value(1._R8P, ieee_quiet_nan) ; if (present(origin)) self%origin(:,self%n) = origin
   self%spacing(:,self%n) = ieee_value(1._R8P, ieee_quiet_nan) ; if (present(spacing)) self%spacing(:,self%n) = spacing
   endsubroutine append

   function find(self, name, from) result(row)
   !< Return the row of a block, 0 if it is not there. The search starts from a row, and goes round: blocks looked for in the order
   !< of the table are found at once.
   class(xh5f_blocks_object), intent(in) :: self !< The table.
   character(*),              intent(in) :: name !< Name of the block.
   integer(I4P),              intent(in) :: from !< Row to start from.
   integer(I4P)                          :: row  !< The row.
   integer(I4P)                          :: b    !< Counter.

   do b=0_I4P, self%n - 1_I4P
      row = mod(max(from, 1_I4P) - 1_I4P + b, self%n) + 1_I4P
      if (self%name(row)%chars() == name) return
   enddo
   row = 0_I4P
   endfunction find

   subroutine reserve(self, room)
   !< Make room for some blocks, with those that are there: all the arrays are allocated from here on.
   class(xh5f_blocks_object), intent(inout) :: self !< The table.
   integer(I4P),              intent(in)    :: room !< Blocks to make room for.
   type(xh5f_blocks_object)                 :: new  !< The table with more room.
   integer(I4P)                             :: n    !< Blocks that are there.

   n = self%n
   allocate(new%name(room), new%owner(room), new%kind(room), new%level(room), new%cells(3,room), new%ghosts(2,3,room), &
            new%origin(3,room), new%spacing(3,room))
   if (n > 0_I4P) then
      new%name(1:n) = self%name(1:n)
      new%owner(1:n) = self%owner(1:n)
      new%kind(1:n) = self%kind(1:n)
      new%level(1:n) = self%level(1:n)
      new%cells(:,1:n) = self%cells(:,1:n)
      new%ghosts(:,:,1:n) = self%ghosts(:,:,1:n)
      new%origin(:,1:n) = self%origin(:,1:n)
      new%spacing(:,1:n) = self%spacing(:,1:n)
   endif
   call move_alloc(new%name, self%name)
   call move_alloc(new%owner, self%owner)
   call move_alloc(new%kind, self%kind)
   call move_alloc(new%level, self%level)
   call move_alloc(new%cells, self%cells)
   call move_alloc(new%ghosts, self%ghosts)
   call move_alloc(new%origin, self%origin)
   call move_alloc(new%spacing, self%spacing)
   endsubroutine reserve

   subroutine gather(self, comm, name, kind, cells, level, ghosts, origin, spacing, code)
   !< Fill the table with the blocks of all the processes of a communicator: they all call it, each with its own blocks, or none.
   class(xh5f_blocks_object), intent(inout)        :: self          !< The table.
   integer(I4P),              intent(in)           :: comm          !< The communicator.
   character(*),              intent(in)           :: name(:)       !< Names of the blocks of this process.
   integer(I4P),              intent(in)           :: kind(:)       !< Their kind.
   integer(I8P),              intent(in)           :: cells(:,:)    !< Their stored cells.
   integer(I4P),              intent(in), optional :: level(:)      !< Their AMR level.
   integer(I4P),              intent(in), optional :: ghosts(:,:,:) !< Their ghost layers.
   real(R8P),                 intent(in), optional :: origin(:,:)   !< The corner of their first stored cell.
   real(R8P),                 intent(in), optional :: spacing(:,:)  !< Their spacing.
   integer(I4P),              intent(out)          :: code          !< The error: the same on all the processes.
   integer(I4P), allocatable                       :: blocks(:)     !< Blocks of each process.
   integer(I4P), allocatable                       :: before(:)     !< Blocks of the processes before each one.
   integer(I8P), allocatable                       :: mine_i(:,:)   !< Integers of my rows.
   integer(I8P), allocatable                       :: all_i(:,:)    !< Integers of all the rows.
   real(R8P),    allocatable                       :: mine_r(:,:)   !< Reals of my rows.
   real(R8P),    allocatable                       :: all_r(:,:)    !< Reals of all the rows.
   character(:), allocatable                       :: mine_c        !< Names of my blocks, one after the other.
   character(:), allocatable                       :: all_c         !< Names of all the blocks.
   integer(I8P)                                    :: total         !< Blocks of all the processes.
   integer(I4P)                                    :: length        !< Length of a name, the longest of all.
   integer(I4P)                                    :: my_length     !< The longest of mine.
   integer(I4P)                                    :: n             !< My blocks.
   integer(I4P)                                    :: procs         !< Number of processes.
   integer(I4P)                                    :: mpi_error_    !< MPI status.
   integer(I4P)                                    :: b, p          !< Counter.

   code = MOTION_OK
   n = size(name, kind=I4P)
   call MPI_COMM_SIZE(comm, procs, mpi_error_)
   allocate(blocks(procs), before(procs))
   call MPI_ALLGATHER(n, 1_I4P, MPI_INTEGER, blocks, 1_I4P, MPI_INTEGER, comm, mpi_error_)
   my_length = 1_I4P
   do b=1, n
      my_length = max(my_length, len_trim(adjustl(name(b)), kind=I4P))
   enddo
   call MPI_ALLREDUCE(my_length, length, 1_I4P, MPI_INTEGER, MPI_MAX, comm, mpi_error_)
   total = sum(int(blocks, I8P))
   if (total * max(INTEGERS, length) > int(huge(1_I4P), I8P)) then ! the counts of MPI are 32 bits
      code = MOTION_ERROR_TOO_LARGE
      return
   endif
   before(1) = 0_I4P
   do p=2, procs
      before(p) = before(p-1) + blocks(p-1)
   enddo
   ! my rows
   allocate(mine_i(INTEGERS,n), mine_r(REALS,n))
   allocate(character(len=length*n) :: mine_c)
   mine_i = -1_I8P
   mine_r = ieee_value(1._R8P, ieee_quiet_nan)
   do b=1, n
      mine_c((b-1)*length+1:b*length) = adjustl(name(b))
      mine_i(1,b) = kind(b)
      if (present(level)) mine_i(2,b) = level(b)
      mine_i(3:5,b) = cells(1:3,b)
      if (present(ghosts)) mine_i(6:11,b) = reshape(ghosts(1:2,1:3,b), [6])
      if (present(origin)) mine_r(1:3,b) = origin(1:3,b)
      if (present(spacing)) mine_r(4:6,b) = spacing(1:3,b)
   enddo
   ! all the rows
   self%n = int(total, I4P)
   allocate(all_i(INTEGERS,self%n), all_r(REALS,self%n))
   allocate(character(len=length*self%n) :: all_c)
   call MPI_ALLGATHERV(mine_i, INTEGERS*n, MPI_INTEGER8, all_i, INTEGERS*blocks, INTEGERS*before, MPI_INTEGER8, comm, mpi_error_)
   call MPI_ALLGATHERV(mine_r, REALS*n, MPI_REAL8, all_r, REALS*blocks, REALS*before, MPI_REAL8, comm, mpi_error_)
   call MPI_ALLGATHERV(mine_c, length*n, MPI_CHARACTER, all_c, length*blocks, length*before, MPI_CHARACTER, comm, mpi_error_)
   if (allocated(self%name)) deallocate(self%name, self%owner, self%kind, self%level, self%cells, self%ghosts, self%origin, &
                                        self%spacing)
   allocate(self%name(self%n), self%owner(self%n), self%kind(self%n), self%level(self%n), self%cells(3,self%n), &
            self%ghosts(2,3,self%n), self%origin(3,self%n), self%spacing(3,self%n))
   do p=1, procs
      self%owner(before(p)+1:before(p)+blocks(p)) = p - 1_I4P
   enddo
   do b=1, self%n
      self%name(b) = trim(all_c((b-1)*length+1:b*length))
      self%kind(b) = int(all_i(1,b), I4P)
      self%level(b) = int(all_i(2,b), I4P)
      self%cells(:,b) = all_i(3:5,b)
      self%ghosts(:,:,b) = reshape(int(all_i(6:11,b), I4P), [2,3])
      self%origin(:,b) = all_r(1:3,b)
      self%spacing(:,b) = all_r(4:6,b)
   enddo
   endsubroutine gather
endmodule motion_xh5f_blocks_object
