!< MOTIOn, abstract file object class.
module motion_file_abst_object
!< MOTIOn, abstract file object class.

use, intrinsic :: iso_fortran_env, only : stderr=>error_unit
use motion_error_object, only : motion_error, MOTION_OK
use penf
use stringifor
use mpi

implicit none
private
public :: file_base_object
public :: FILE_PARAMETERS

type :: file_parameters_object
   !< Global named constants (paramters) class (container) for files handling.
   character(8) :: FILE_ACTION_READONLY  = 'readonly'  !< Open file in readonly, exit fail if it does not exist.
   character(9) :: FILE_ACTION_OVERWRITE = 'overwrite' !< Open new file, overwrite is already exist.
   character(7) :: FILE_ACTION_NEWFILE   = 'newfile'   !< Open new file, exit fail if already exist.
endtype file_parameters_object
type(file_parameters_object), parameter :: FILE_PARAMETERS=file_parameters_object() !< List of file named constants.

type :: file_base_object
   !< Abstract file object class.
   type(string) :: filename=string()  !< File name.
   integer(I4P) :: procs_number=1_I4P !< Number of MPI processes.
   integer(I4P) :: myrank=0_I4P       !< MPI ID process.
   integer(I4P) :: error=0_I4P        !< Code of the last operation, 0 if nothing went wrong.
   integer(I4P) :: comm=MPI_COMM_WORLD !< MPI communicator of the processes that write together.
   type(motion_error), private :: pending !< First error of the operation going on.
   contains
      ! public methods
      procedure, pass(self) :: initialize !< Initialize file class.
      procedure, pass(self) :: agree      !< Share an error among the processes of the communicator.
      procedure, pass(self) :: conclude   !< End an operation: return its error, or stop the program.
      procedure, pass(self) :: note       !< Note an error of the operation going on.
      procedure, pass(self) :: pending_code !< Return the code of the error of the operation going on.
endtype file_base_object

contains
   ! public methods
   subroutine initialize(self, comm)
   !< Initialize file class.
   class(file_base_object), intent(inout)        :: self               !< File handler.
   integer(I4P),            intent(in), optional :: comm               !< MPI communicator, MPI_COMM_WORLD by default.
   logical                                       :: is_mpi_initialized !< MPI env status.

   ! reset file handler
   select type(self)
   type is(file_base_object)
      self = file_base_object()
   endselect
   ! initialize MPI env
   call MPI_INITIALIZED(is_mpi_initialized, self%error)
   if (.not.is_mpi_initialized) call MPI_INIT(self%error)
   self%comm = MPI_COMM_WORLD ; if (present(comm)) self%comm = comm
   call MPI_COMM_SIZE(self%comm, self%procs_number, self%error)
   call MPI_COMM_RANK(self%comm, self%myrank, self%error)
   endsubroutine initialize

   subroutine agree(self)
   !< Share an error among the processes of the communicator: all of them have it, or none. They all call this.
   class(file_base_object), intent(inout) :: self       !< File handler.
   integer(I4P)                           :: mine(2)    !< Code of the error and rank.
   integer(I4P)                           :: theirs(2)  !< The largest code, and who has it.
   integer(I4P)                           :: mpi_error_ !< MPI status.

   if (self%procs_number == 1_I4P) return
   mine = [self%pending%code, self%myrank]
   call MPI_ALLREDUCE(mine, theirs, 1_I4P, MPI_2INTEGER, MPI_MAXLOC, self%comm, mpi_error_)
   if (theirs(1) == MOTION_OK .or. self%pending%failed()) return
   call self%note(theirs(1), 'an error of process '//trim(str(theirs(2), .true.)))
   endsubroutine agree

   subroutine conclude(self, error)
   !< End an operation: return its error to the caller, or stop the program with a message if the caller does not take it.
   class(file_base_object), intent(inout)         :: self       !< File handler.
   type(motion_error),      intent(out), optional :: error      !< The error.
   integer(I4P)                                   :: mpi_error_ !< MPI status.

   self%error = self%pending%code
   if (present(error)) then
      error = self%pending
   elseif (self%pending%failed()) then
      write(stderr, '(A)') 'error: MOTIOn, process '//trim(str(self%myrank, .true.))//', '//trim(self%pending%message)
      flush(stderr)
      call MPI_ABORT(self%comm, self%pending%code, mpi_error_)
      error stop ! MPI_ABORT may return
   endif
   self%pending = motion_error()
   endsubroutine conclude

   subroutine note(self, code, message)
   !< Note an error of the operation going on: the first one is kept.
   class(file_base_object), intent(inout) :: self    !< File handler.
   integer(I4P),            intent(in)    :: code    !< Its code; nothing is noted if it is `MOTION_OK`.
   character(*),            intent(in)    :: message !< What happened.

   if (code == MOTION_OK .or. self%pending%failed()) return
   self%pending%code = code
   self%pending%message = message
   endsubroutine note

   pure function pending_code(self) result(code)
   !< Return the code of the error of the operation going on.
   class(file_base_object), intent(in) :: self !< File handler.
   integer(I4P)                        :: code !< The code, `MOTION_OK` if there is none.

   code = self%pending%code
   endfunction pending_code
endmodule motion_file_abst_object
