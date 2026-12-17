!< MOTIOn, the header of an XH5F file: what its data are.
module motion_xh5f_header_object
!< MOTIOn, the header of an XH5F file: what its data are.
!<
!< The group `/xh5f` of the XH5F v1 layout, `docs/guide/xh5f-v1.md`. The blocks and the fields are noted while they are saved, the
!< rest comes from the program with `set`; `save` writes the group before the file is closed, if the program has called `set`.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_quiet_nan, ieee_value
use motion_error_object
use motion_hdf5_file_object, only : hdf5_file_object
use motion_xh5f_blocks_object, only : xh5f_blocks_object
use mpi
use penf, only : cton, I4P, I8P, R8P, str
use stringifor, only : string

implicit none
private
public :: xh5f_header_object

integer(I4P), parameter :: XH5F_VERSION = 1_I4P            !< Version of the layout.
character(*), parameter :: GROUP = '/xh5f/'                !< The group of the header.
character(*), parameter :: DATASET_RULE='<block>-<field>'  !< Name of the dataset of a field.

type :: xh5f_header_object
   !< The header of an XH5F file.
   private
   logical                   :: is_asked=.false.      !< The program has given its metadata: the header is written.
   integer(I4P)              :: null_axes(3)=[-1_I4P, -1_I4P, -1_I4P] !< 1 if nothing varies along x, y, z, 0 if it does, -1 if not
                                                      !< given. Not `=-1`: nvfortran 26.9 sets the first one alone.
   integer(I8P)              :: time_iteration=-1_I8P !< The iteration, -1 if not given.
   character(:), allocatable :: time_unit             !< Unit of time, not allocated if not given.
   character(:), allocatable :: length_unit           !< Unit of length, not allocated if not given.
   type(string), allocatable :: constant_name(:)      !< Names of the constants of the run.
   real(R8P),    allocatable :: constant_value(:)     !< Their values.
   type(string), allocatable :: unit_field(:)         !< Fields whose unit is given.
   type(string), allocatable :: unit(:)               !< Their units.
   real(R8P)                 :: time_least=huge(1._R8P)     !< The least time of the blocks.
   real(R8P)                 :: time_greatest=-huge(1._R8P) !< The greatest time of the blocks.
   type(xh5f_blocks_object)  :: blocks                !< The blocks that this process has saved.
   integer(I4P)              :: fields_number=0_I4P   !< Number of fields.
   integer(I4P)              :: declared_number=0_I4P !< Number of those declared, the first ones.
   type(string), allocatable :: field_name(:)         !< Their names.
   type(string), allocatable :: field_center(:)       !< Their centers.
   integer(I4P), allocatable :: field_components(:)   !< Their components, 0 without an axis for them.
   integer(I4P)              :: aliases_number=0_I4P  !< Fields of a block whose dataset does not follow the rule.
   type(string), allocatable :: alias_block(:)        !< Their blocks.
   type(string), allocatable :: alias_field(:)        !< Their names.
   type(string), allocatable :: alias_dataset(:)      !< Their datasets.
   contains
      procedure, pass(self) :: add_alias     !< Note a field of a block whose dataset does not follow the rule.
      procedure, pass(self) :: add_block     !< Note a block that is saved.
      procedure, pass(self) :: add_field     !< Note a field of a block that is saved.
      procedure, pass(self) :: declare_field !< Note a field of all the blocks.
      procedure, pass(self) :: save          !< Write the header.
      procedure, pass(self) :: set           !< Set what the program knows of the file.
endtype xh5f_header_object
contains
   subroutine add_block(self, name, owner, kind, cells, level, ghosts, origin, spacing, time)
   !< Note a block that is saved.
   class(xh5f_header_object), intent(inout)        :: self        !< The header.
   character(*),              intent(in)           :: name        !< Name of the block.
   integer(I4P),              intent(in)           :: owner       !< Process that has it.
   integer(I4P),              intent(in)           :: kind        !< Its kind.
   integer(I8P),              intent(in)           :: cells(3)    !< Its stored cells.
   integer(I4P),              intent(in), optional :: level       !< Its AMR level.
   integer(I4P),              intent(in), optional :: ghosts(2,3) !< Its ghost layers.
   real(R8P),                 intent(in), optional :: origin(3)   !< The corner of its first stored cell.
   real(R8P),                 intent(in), optional :: spacing(3)  !< Its spacing.
   real(R8P),                 intent(in), optional :: time        !< Its time.

   call self%blocks%append(name=name, owner=owner, kind=kind, cells=cells, level=level, ghosts=ghosts, origin=origin, &
                           spacing=spacing)
   if (present(time)) then
      if (.not.ieee_is_nan(time)) then
         self%time_least = min(self%time_least, time)
         self%time_greatest = max(self%time_greatest, time)
      endif
   endif
   endsubroutine add_block

   subroutine add_field(self, block, field, dataset, center, components)
   !< Note a field of a block that is saved, and the name of its dataset if it does not follow the rule.
   class(xh5f_header_object), intent(inout) :: self       !< The header.
   character(*),              intent(in)    :: block      !< Name of the block.
   character(*),              intent(in)    :: field      !< Name of the field.
   character(*),              intent(in)    :: dataset    !< Name of its dataset, maybe with the `/` of the root group.
   character(*),              intent(in)    :: center     !< Its center.
   integer(I4P),              intent(in)    :: components !< Its components.
   character(:), allocatable                :: dataset_   !< Name of its dataset, without it.
   integer(I4P)                             :: f          !< Counter.

   dataset_ = dataset(verify(dataset//'.', '/'):)
   do f=1, self%declared_number ! a field declared may have another name in the XDMF file
      if (dataset_ == block//'-'//self%field_name(f)%chars()) return
   enddo
   call self%declare_field(field=field, center=center, components=components)
   if (dataset_ /= block//'-'//field) call self%add_alias(block=block, field=field, dataset=dataset_)
   endsubroutine add_field

   subroutine add_alias(self, block, field, dataset)
   !< Note a field of a block whose dataset does not follow the rule.
   class(xh5f_header_object), intent(inout) :: self    !< The header.
   character(*),              intent(in)    :: block   !< Name of the block.
   character(*),              intent(in)    :: field   !< Name of the field.
   character(*),              intent(in)    :: dataset !< Name of its dataset.
   integer(I4P)                             :: room    !< Aliases that the arrays hold.

   room = 0_I4P ; if (allocated(self%alias_block)) room = size(self%alias_block, kind=I4P)
   if (self%aliases_number + 1_I4P > room) then
      call grow(self%alias_block, self%aliases_number)
      call grow(self%alias_field, self%aliases_number)
      call grow(self%alias_dataset, self%aliases_number)
   endif
   self%aliases_number = self%aliases_number + 1_I4P
   self%alias_block(self%aliases_number) = block
   self%alias_field(self%aliases_number) = field
   self%alias_dataset(self%aliases_number) = dataset
   endsubroutine add_alias

   subroutine declare_field(self, field, center, components, is_declared)
   !< Note a field, once for each center and number of components.
   class(xh5f_header_object), intent(inout) :: self          !< The header.
   character(*),              intent(in)    :: field         !< Name of the field.
   character(*),              intent(in)    :: center        !< Its center.
   integer(I4P),              intent(in)    :: components    !< Its components.
   logical,         intent(in), optional    :: is_declared   !< All the blocks have it: declared, before any is saved.
   integer(I4P), allocatable                :: components_(:) !< The components, with more room.
   integer(I4P)                             :: room          !< Fields that the arrays hold.
   integer(I4P)                             :: f             !< Counter.

   do f=1, self%fields_number
      if (self%field_components(f) /= components) cycle
      if (self%field_name(f)%chars() == field .and. self%field_center(f)%chars() == center) return
   enddo
   room = 0_I4P ; if (allocated(self%field_name)) room = size(self%field_name, kind=I4P)
   if (self%fields_number + 1_I4P > room) then
      call grow(self%field_name, self%fields_number)
      call grow(self%field_center, self%fields_number)
      allocate(components_(size(self%field_name)))
      if (room > 0_I4P) components_(1:room) = self%field_components
      call move_alloc(components_, self%field_components)
   endif
   self%fields_number = self%fields_number + 1_I4P
   self%field_name(self%fields_number) = field
   self%field_center(self%fields_number) = center
   self%field_components(self%fields_number) = components
   if (present(is_declared)) self%declared_number = merge(self%fields_number, self%declared_number, is_declared)
   endsubroutine declare_field

   subroutine set(self, null_axes, time_iteration, time_unit, length_unit, constant_name, constant_value, field_name, field_unit, &
                  error)
   !< Set what the program knows of the file: what is given replaces what was there. From here on the file has a header.
   class(xh5f_header_object), intent(inout)        :: self              !< The header.
   logical,                   intent(in), optional :: null_axes(3)      !< Nothing varies along x, y, z.
   integer(I8P),              intent(in), optional :: time_iteration    !< The iteration.
   character(*),              intent(in), optional :: time_unit         !< Unit of time.
   character(*),              intent(in), optional :: length_unit       !< Unit of length.
   character(*),              intent(in), optional :: constant_name(:)  !< Names of the constants of the run.
   real(R8P),                 intent(in), optional :: constant_value(:) !< Their values.
   character(*),              intent(in), optional :: field_name(:)     !< Names of some fields.
   character(*),              intent(in), optional :: field_unit(:)     !< Their units.
   type(motion_error),        intent(out)          :: error             !< The error: nothing is set.

   if (present(constant_name) .neqv. present(constant_value)) then
      call fail('the constants of a file need their names and their values')
   elseif (present(field_name) .neqv. present(field_unit)) then
      call fail('the units of the fields need the names of the fields')
   endif
   if (error%failed()) return
   if (present(constant_name)) then
      if (size(constant_name) /= size(constant_value)) &
         call fail('the constants of a file need a value for each name')
   endif
   if (present(field_name)) then
      if (size(field_name) /= size(field_unit)) &
         call fail('the units of the fields need a unit for each name')
   endif
   if (error%failed()) return
   self%is_asked = .true.
   if (present(null_axes)) self%null_axes = merge(1_I4P, 0_I4P, null_axes)
   if (present(time_iteration)) self%time_iteration = time_iteration
   if (present(time_unit)) self%time_unit = trim(adjustl(time_unit))
   if (present(length_unit)) self%length_unit = trim(adjustl(length_unit))
   if (present(constant_name)) then
      call copy_texts(constant_name, self%constant_name)
      self%constant_value = constant_value
   endif
   if (present(field_name)) then
      call copy_texts(field_name, self%unit_field)
      call copy_texts(field_unit, self%unit)
   endif
   contains
      subroutine fail(message)
      !< Set the error.
      character(*), intent(in) :: message !< What is wrong.

      error%code = MOTION_ERROR_ARGUMENT
      error%message = message
      endsubroutine fail
   endsubroutine set

   subroutine save(self, hdf5, declared, error)
   !< Write the header, if the program has asked for it. In a file written by all the processes they all call it.
   class(xh5f_header_object), intent(in)    :: self         !< The header.
   type(hdf5_file_object),    intent(inout) :: hdf5         !< The file, open to be written.
   type(xh5f_blocks_object),  intent(in)    :: declared     !< The blocks declared, of all the processes.
   type(motion_error),        intent(out)   :: error        !< The first error.
   type(motion_error)                       :: inner        !< Error of a dataset.
   type(xh5f_blocks_object)                 :: blocks       !< The blocks of the file.
   type(xh5f_header_object)                 :: whole        !< The fields and the aliases of the file.
   type(string), allocatable                :: unit(:)      !< Units of the fields.
   real(R8P)                                :: time         !< The time of the blocks.
   integer(I8P), allocatable                :: scalar(:)    !< Dimensions of a scalar: none.
   integer(I4P)                             :: rank         !< Process that writes the file, -1 for all.
   integer(I8P)                             :: n            !< Blocks.
   integer(I4P)                             :: asked(2)     !< [1, -1] if this process has asked for the header, [0, 0] if not.
   integer(I4P)                             :: all_asked(2) !< The greatest of all the processes.
   integer(I4P)                             :: code         !< Error of the tables.
   integer(I4P)                             :: mpi_error_   !< MPI status.
   integer(I4P)                             :: f, u         !< Counter.

   if (hdf5%is_shared) then
      asked = 0_I4P ; if (self%is_asked) asked = [1_I4P, -1_I4P]
      call MPI_ALLREDUCE(asked, all_asked, 2_I4P, MPI_INTEGER, MPI_MAX, hdf5%comm, mpi_error_)
      if (all_asked(1) == 0_I4P) return
      if (all_asked(2) == 0_I4P) then
         error%code = MOTION_ERROR_ARGUMENT
         error%message = hdf5%filename%chars()//': the metadata of a file written by all the processes are set by all of them'
         call hdf5%spoil
         return
      endif
   elseif (.not.self%is_asked) then
      return
   endif
   call table_of_blocks(self%blocks, declared, hdf5, blocks, code)
   if (code == MOTION_OK) call table_of_fields(self, hdf5, whole, code)
   if (code /= MOTION_OK) then
      error%code = code
      error%message = hdf5%filename%chars()//': the tables of the header are more than MPI can gather'
      call hdf5%spoil
      return
   endif
   call time_of_blocks(self%time_least, self%time_greatest, hdf5, time)
   allocate(unit(whole%fields_number))
   if (allocated(self%unit_field)) then
      do f=1, whole%fields_number
         do u=1, size(self%unit_field, kind=I4P)
            if (self%unit_field(u)%chars() == whole%field_name(f)%chars()) unit(f) = self%unit(u)%chars()
         enddo
      enddo
   endif
   allocate(scalar(0))
   rank = hdf5%myrank ; if (hdf5%is_shared) rank = -1_I4P
   n = int(blocks%n, I8P)
   call hdf5%save_once(GROUP//'time', scalar, [time], inner)
   call keep
   call hdf5%save_once(GROUP//'time_iteration', scalar, [self%time_iteration], inner)
   call keep
   call hdf5%save_once(GROUP//'time_unit', scalar, [text_of(self%time_unit)], inner)
   call keep
   call hdf5%save_once(GROUP//'length_unit', scalar, [text_of(self%length_unit)], inner)
   call keep
   call hdf5%save_once(GROUP//'rank', scalar, [rank], inner)
   call keep
   call hdf5%save_once(GROUP//'ranks', scalar, [hdf5%procs_number], inner)
   call keep
   call hdf5%save_once(GROUP//'null_axes', [3_I8P], self%null_axes, inner)
   call keep
   call hdf5%save_once(GROUP//'dataset_rule', scalar, [DATASET_RULE], inner)
   call keep
   call save_texts('blocks/name', blocks%name, blocks%n)
   call hdf5%save_once(GROUP//'blocks/kind', [n], blocks%kind(1:n), inner)
   call keep
   call hdf5%save_once(GROUP//'blocks/level', [n], blocks%level(1:n), inner)
   call keep
   call hdf5%save_once(GROUP//'blocks/cells', [3_I8P, n], reshape(blocks%cells(:,1:n), [3_I8P*n]), inner)
   call keep
   call hdf5%save_once(GROUP//'blocks/ghosts', [2_I8P, 3_I8P, n], reshape(blocks%ghosts(:,:,1:n), [6_I8P*n]), inner)
   call keep
   call hdf5%save_once(GROUP//'blocks/origin', [3_I8P, n], reshape(blocks%origin(:,1:n), [3_I8P*n]), inner)
   call keep
   call hdf5%save_once(GROUP//'blocks/spacing', [3_I8P, n], reshape(blocks%spacing(:,1:n), [3_I8P*n]), inner)
   call keep
   call save_texts('fields/name', whole%field_name, whole%fields_number)
   call save_texts('fields/center', whole%field_center, whole%fields_number)
   n = int(whole%fields_number, I8P)
   if (n > 0_I8P) then
      call hdf5%save_once(GROUP//'fields/components', [n], whole%field_components(1:n), inner)
      call keep
   else
      call hdf5%save_once(GROUP//'fields/components', [0_I8P], [integer(I4P) ::], inner)
      call keep
   endif
   call save_texts('fields/unit', unit, whole%fields_number)
   call save_texts('fields/alias/block', whole%alias_block, whole%aliases_number)
   call save_texts('fields/alias/field', whole%alias_field, whole%aliases_number)
   call save_texts('fields/alias/dataset', whole%alias_dataset, whole%aliases_number)
   if (allocated(self%constant_name)) then
      n = size(self%constant_name, kind=I8P)
      call save_texts('constants/name', self%constant_name, int(n, I4P))
      call hdf5%save_once(GROUP//'constants/value', [n], self%constant_value, inner)
      call keep
   else
      call save_texts('constants/name', self%constant_name, 0_I4P)
      call hdf5%save_once(GROUP//'constants/value', [0_I8P], [real(R8P) ::], inner)
      call keep
   endif
   call hdf5%save_once(GROUP//'version', scalar, [XH5F_VERSION], inner)
   call keep ! the last: a header without it is not whole
   contains
      subroutine keep
      !< Keep the first error.

      if (.not.error%failed()) error = inner
      endsubroutine keep

      subroutine save_texts(name, x, n)
      !< Write a list of texts, as long as the longest.
      character(*),              intent(in) :: name   !< Name of the dataset in the group.
      type(string), allocatable, intent(in) :: x(:)   !< The texts: not allocated if there are none.
      integer(I4P),              intent(in) :: n      !< Their number.
      character(:), allocatable             :: t(:)   !< The texts, of the same length.
      integer(I4P)                          :: length !< Length of the longest.
      integer(I4P)                          :: i      !< Counter.

      length = 1_I4P
      do i=1, n
         length = max(length, len(x(i)%chars(), kind=I4P))
      enddo
      allocate(character(len=length) :: t(n))
      do i=1, n
         t(i) = x(i)%chars()
      enddo
      call hdf5%save_once(GROUP//name, [int(n, I8P)], t, inner)
      call keep
      endsubroutine save_texts
   endsubroutine save

   ! private procedures
   subroutine copy_texts(x, y)
   !< Copy a list of texts, without the blanks around them.
   character(*),              intent(in)  :: x(:) !< The texts.
   type(string), allocatable, intent(out) :: y(:) !< The copy.
   integer(I4P)                           :: i    !< Counter.

   allocate(y(size(x)))
   do i=1, size(x, kind=I4P)
      y(i) = trim(adjustl(x(i)))
   enddo
   endsubroutine copy_texts

   subroutine grow(x, n)
   !< Make room for more texts: twice as many.
   type(string), allocatable, intent(inout) :: x(:)   !< The texts.
   integer(I4P),              intent(in)    :: n      !< Those that are there.
   type(string), allocatable                :: new(:) !< The texts, with more room.

   allocate(new(max(8_I4P, 2_I4P * n)))
   if (n > 0_I4P) new(1:n) = x(1:n)
   call move_alloc(new, x)
   endsubroutine grow

   subroutine gather_texts(x, n, hdf5, y, code)
   !< Gather the texts of all the processes that write the file, those of the first before: in a file of one process its own.
   type(string), allocatable, intent(in)  :: x(:)      !< Texts of this process: not allocated if there are none.
   integer(I4P),              intent(in)  :: n         !< Their number.
   type(hdf5_file_object),    intent(in)  :: hdf5      !< The file.
   type(string), allocatable, intent(out) :: y(:)      !< The texts of all.
   integer(I4P),              intent(out) :: code      !< The error: the same on all the processes.
   integer(I4P), allocatable              :: number(:) !< Texts of each process.
   integer(I4P), allocatable              :: before(:) !< Texts of the processes before each one.
   character(:), allocatable              :: mine      !< My texts, one after the other.
   character(:), allocatable              :: all_      !< Those of all.
   integer(I8P)                           :: total     !< Their number.
   integer(I4P)                           :: my_length !< Length of my longest text.
   integer(I4P)                           :: length    !< Length of the longest of all.
   integer(I4P)                           :: mpi_error_ !< MPI status.
   integer(I4P)                           :: i         !< Counter.

   code = MOTION_OK
   if (.not.hdf5%is_shared) then
      allocate(y(n))
      do i=1, n
         y(i) = x(i)%chars()
      enddo
      return
   endif
   allocate(number(hdf5%procs_number), before(hdf5%procs_number))
   call MPI_ALLGATHER(n, 1_I4P, MPI_INTEGER, number, 1_I4P, MPI_INTEGER, hdf5%comm, mpi_error_)
   my_length = 1_I4P
   do i=1, n
      my_length = max(my_length, len(x(i)%chars(), kind=I4P))
   enddo
   call MPI_ALLREDUCE(my_length, length, 1_I4P, MPI_INTEGER, MPI_MAX, hdf5%comm, mpi_error_)
   total = sum(int(number, I8P))
   if (total * length > int(huge(1_I4P), I8P)) then ! the counts of MPI are 32 bits
      code = MOTION_ERROR_TOO_LARGE
      return
   endif
   before(1) = 0_I4P
   do i=2, hdf5%procs_number
      before(i) = before(i-1) + number(i-1)
   enddo
   allocate(character(len=length*n) :: mine)
   allocate(character(len=length*int(total, I4P)) :: all_)
   do i=1, n
      mine((i-1)*length+1:i*length) = x(i)%chars()
   enddo
   call MPI_ALLGATHERV(mine, length*n, MPI_CHARACTER, all_, length*number, length*before, MPI_CHARACTER, hdf5%comm, mpi_error_)
   allocate(y(total))
   do i=1, int(total, I4P)
      y(i) = trim(all_((i-1)*length+1:i*length))
   enddo
   endsubroutine gather_texts

   subroutine table_of_blocks(saved, declared, hdf5, blocks, code)
   !< Make the table of the blocks of the file: those saved, by this process or, in a file written by all of them, by any. They are
   !< in the order they were declared, if they were, and what was given declaring them is there if it was not given saving them.
   !< A block declared and not saved is not there: the file has zeros in the place of its geometry.
   type(xh5f_blocks_object), intent(in)  :: saved     !< The blocks that this process has saved.
   type(xh5f_blocks_object), intent(in)  :: declared  !< The blocks declared, of all the processes.
   type(hdf5_file_object),   intent(in)  :: hdf5      !< The file.
   type(xh5f_blocks_object), intent(out) :: blocks    !< The blocks of the file.
   integer(I4P),             intent(out) :: code      !< The error: the same on all the processes.
   type(xh5f_blocks_object)              :: whole     !< The blocks saved, in the order they were.
   character(:), allocatable             :: names(:)  !< Names of the blocks that this process has saved.
   integer(I4P), allocatable             :: place(:)  !< Row among the blocks saved of each one declared, 0 if there is none.
   logical, allocatable                  :: is_declared(:) !< A block saved was declared.
   integer(I4P)                          :: length    !< Length of the longest name.
   integer(I4P)                          :: row       !< Row of a block among those declared.
   integer(I4P)                          :: b         !< Counter.

   code = MOTION_OK
   call whole%reserve(saved%n)
   length = 1_I4P
   do b=1, saved%n
      call copy_row(saved, b, whole)
      length = max(length, len(saved%name(b)%chars(), kind=I4P))
   enddo
   if (hdf5%is_shared) then
      allocate(character(len=length) :: names(saved%n))
      do b=1, saved%n
         names(b) = saved%name(b)%chars()
      enddo
      blocks = whole ! the rows of this process: those of all take their place
      call whole%gather(comm=hdf5%comm, name=names, kind=blocks%kind(1:saved%n), cells=blocks%cells(:,1:saved%n), &
                        level=blocks%level(1:saved%n), ghosts=blocks%ghosts(:,:,1:saved%n), origin=blocks%origin(:,1:saved%n), &
                        spacing=blocks%spacing(:,1:saved%n), code=code)
      if (code /= MOTION_OK) return
   endif
   allocate(place(declared%n), is_declared(whole%n))
   place = 0_I4P
   row = 0_I4P
   do b=1, whole%n
      row = declared%find(name=whole%name(b)%chars(), from=row+1_I4P)
      is_declared(b) = row > 0_I4P
      if (row == 0_I4P) cycle
      place(row) = b
      if (whole%level(b) == -1_I4P) whole%level(b) = declared%level(row)
      if (all(whole%ghosts(:,:,b) == -1_I4P)) whole%ghosts(:,:,b) = declared%ghosts(:,:,row)
   enddo
   blocks = xh5f_blocks_object()
   call blocks%reserve(whole%n)
   do row=1, declared%n
      if (place(row) > 0_I4P) call copy_row(whole, place(row), blocks)
   enddo
   do b=1, whole%n
      if (.not.is_declared(b)) call copy_row(whole, b, blocks)
   enddo
   contains
      subroutine copy_row(from, b, to)
      !< Add a row of a table to another.
      type(xh5f_blocks_object), intent(in)    :: from !< The table.
      integer(I4P),             intent(in)    :: b    !< The row.
      type(xh5f_blocks_object), intent(inout) :: to   !< The other table.

      call to%append(name=from%name(b)%chars(), owner=from%owner(b), kind=from%kind(b), cells=from%cells(:,b), &
                     level=from%level(b), ghosts=from%ghosts(:,:,b), origin=from%origin(:,b), spacing=from%spacing(:,b))
      endsubroutine copy_row
   endsubroutine table_of_blocks

   subroutine table_of_fields(header, hdf5, whole, code)
   !< Make the tables of the fields and of the aliases of the file: those of this process or, in a file written by all of them, of
   !< any: the fields once each, those declared first.
   type(xh5f_header_object), intent(in)    :: header       !< The header of this process.
   type(hdf5_file_object),   intent(in)    :: hdf5         !< The file.
   type(xh5f_header_object), intent(inout) :: whole        !< The header with the tables of the file.
   integer(I4P),             intent(out)   :: code         !< The error: the same on all the processes.
   type(string), allocatable               :: number(:)    !< Components of the fields of this process, as texts.
   type(string), allocatable               :: name(:)      !< Names of the fields, or of those of the aliases, of all.
   type(string), allocatable               :: center(:)    !< Centers of the fields of all.
   type(string), allocatable               :: components(:) !< Components of the fields of all.
   type(string), allocatable               :: block(:)     !< Blocks of the aliases of all.
   type(string), allocatable               :: dataset(:)   !< Datasets of the aliases of all.
   integer(I4P)                            :: i, c         !< Counter, number of components.

   allocate(number(header%fields_number))
   do i=1, header%fields_number
      number(i) = trim(str(header%field_components(i), .true.))
   enddo
   call gather_texts(header%field_name, header%fields_number, hdf5, name, code)
   if (code == MOTION_OK) call gather_texts(header%field_center, header%fields_number, hdf5, center, code)
   if (code == MOTION_OK) call gather_texts(number, header%fields_number, hdf5, components, code)
   if (code /= MOTION_OK) return
   do i=1, size(name, kind=I4P)
      c = cton(components(i)%chars(), knd=1_I4P)
      call whole%declare_field(field=name(i)%chars(), center=center(i)%chars(), components=c)
   enddo
   call gather_texts(header%alias_block, header%aliases_number, hdf5, block, code)
   if (code == MOTION_OK) call gather_texts(header%alias_field, header%aliases_number, hdf5, name, code)
   if (code == MOTION_OK) call gather_texts(header%alias_dataset, header%aliases_number, hdf5, dataset, code)
   if (code /= MOTION_OK) return
   do i=1, size(block, kind=I4P)
      call whole%add_alias(block=block(i)%chars(), field=name(i)%chars(), dataset=dataset(i)%chars())
   enddo
   endsubroutine table_of_fields

   function text_of(x) result(text)
   !< Return a text that has one character at least, as HDF5 wants.
   character(:), allocatable, intent(in) :: x    !< The text, maybe empty or not allocated.
   character(:), allocatable             :: text !< The text, a blank if there is none.

   text = ' '
   if (allocated(x)) then
      if (len(x) > 0) text = x
   endif
   endfunction text_of

   subroutine time_of_blocks(least, greatest, hdf5, time)
   !< Find the time of the blocks of the file.
   real(R8P),              intent(in)  :: least        !< The least time of the blocks that this process has saved.
   real(R8P),              intent(in)  :: greatest     !< The greatest.
   type(hdf5_file_object), intent(in)  :: hdf5         !< The file.
   real(R8P),              intent(out) :: time         !< The time, NaN if none has one or they are not the same.
   real(R8P)                           :: times(2)     !< The opposite of the least, and the greatest.
   real(R8P)                           :: all_times(2) !< The same, of all the processes.
   integer(I4P)                        :: mpi_error_   !< MPI status.

   times = [-least, greatest]
   if (hdf5%is_shared) then
      call MPI_ALLREDUCE(times, all_times, 2_I4P, MPI_REAL8, MPI_MAX, hdf5%comm, mpi_error_)
      times = all_times
   endif
   time = ieee_value(1._R8P, ieee_quiet_nan)
   if (-times(1) == times(2)) time = times(2)
   endsubroutine time_of_blocks
endmodule motion_xh5f_header_object
