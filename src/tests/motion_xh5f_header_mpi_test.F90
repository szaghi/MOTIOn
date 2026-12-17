!< MOTIOn test: the header of the XH5F files, version 1 of the layout (`docs/guide/xh5f-v1.md`).
program motion_xh5f_header_mpi_test
!< MOTIOn test: the header of the XH5F files, version 1 of the layout (`docs/guide/xh5f-v1.md`).
!<
!< Every process writes blocks of the three kinds, some processes none, and the header is read back with HDFor: every value must be
!< the one given, and what is not given must be written as such. The files are those that `scripts/check_xh5f.py` checks.
!<
!< Built without the macro MOTION_SHARED_FILE, the file written by all the processes is not tried.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use hdfor, only : hdf5_error, hdf5_file
use motion
use mpi
use penf, only : I4P, I8P, R4P, R8P
implicit none
character(*), parameter :: BASE = 'motion_xh5f_header_mpi_test' !< Base of the file names.
integer(I4P), parameter :: BLOCKS_OF(0:6) = [3_I4P, 3_I4P, 0_I4P, 1_I4P, 2_I4P, 3_I4P, 0_I4P] !< Blocks of each process.
integer(I4P), parameter :: FULL = 1_I4P !< All is given.
integer(I4P), parameter :: BARE = 2_I4P !< Only the iteration is.
integer(I4P), parameter :: NO_HEADER = 3_I4P !< No metadata.
integer(I4P), parameter :: DECLARED = 4_I4P !< Ghosts, level: declared.
real(R8P), parameter    :: TIME = 0.56_R8P !< The time.
type(xh5f_file_object)  :: xh5f       !< An XH5F file.
type(motion_error)      :: error      !< The error.
type(hdf5_file)         :: h5         !< The file, read back.
type(hdf5_error)        :: h5_error   !< Error of reading it.
integer(I4P)            :: rank       !< Rank of the process.
integer(I4P)            :: np         !< Number of processes.
integer(I4P)            :: failed     !< Checks failed.
integer(I4P)            :: all_failed !< Checks failed by all the processes.
integer(I4P)            :: ierr       !< MPI status.

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
call MPI_COMM_SIZE(MPI_COMM_WORLD, np, ierr)
failed = 0_I4P
call write_file('full', FULL, .false.)
call check_header('full', FULL, .false.)
call write_file('bare', BARE, .false.)
call check_header('bare', BARE, .false.)
call write_file('declared', DECLARED, .false.)
call check_header('declared', DECLARED, .false.)
call write_file('none', NO_HEADER, .false.)
call h5%open(name_of_file('none', .false.), h5_error)
call require(.not.h5%has('/xh5f'), 'no header without set_metadata')
call h5%close(h5_error)
#ifdef MOTION_SHARED_FILE
call write_file('shared', FULL, .true.)
call check_header('shared', FULL, .true.)
call write_file('shared-bare', BARE, .true.)
call check_header('shared-bare', BARE, .true.)
call write_file('shared-none', NO_HEADER, .true.)
call h5%open(name_of_file('shared-none', .true.), h5_error)
call require(.not.h5%has('/xh5f'), 'no header without set_metadata in the file of all')
call h5%close(h5_error)
#endif
call test_times
call test_shapes
call test_failed_block
call test_save_once
#ifdef MOTION_SHARED_FILE
call test_undeclared
call test_not_opened
#endif
call test_errors
call MPI_ALLREDUCE(failed, all_failed, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
if (rank == 0_I4P .and. all_failed == 0_I4P) print '(A)', 'the header of the XH5F files: passed'
call MPI_FINALIZE(ierr)
if (all_failed > 0_I4P) error stop 'motion_xh5f_header_mpi_test: failed'
contains
   subroutine require(passed, what)
   !< Count a failed check, and tell which one.
   logical,      intent(in) :: passed !< The check holds.
   character(*), intent(in) :: what   !< What is checked.

   if (passed) return
   failed = failed + 1_I4P
   print '(A,I0,A)', 'process ', rank, ', failed: '//what
   endsubroutine require

   subroutine check(code, what)
   !< Check the code of the last error.
   integer(I4P), intent(in) :: code !< The code expected.
   character(*), intent(in) :: what !< What is checked.
   character(16)            :: got  !< The code found.

   write(got, '(I0)') error%code
   call require(error%code == code, what//': '//trim(got)//' '//trim(error%message))
   endsubroutine check

   ! the blocks
   pure function blocks_before(p) result(first)
   !< Return the number of blocks of the processes before one.
   integer(I4P), intent(in) :: p     !< The process.
   integer(I4P)             :: first !< The blocks.
   integer(I4P)             :: q     !< Counter.

   first = 0_I4P
   do q = 0_I4P, p - 1_I4P
      first = first + BLOCKS_OF(mod(q, 7_I4P))
   enddo
   endfunction blocks_before

   pure function cells_of(g) result(cells)
   !< Return the cells of a block: another number along each axis.
   integer(I4P), intent(in) :: g        !< The block, from 1.
   integer(I8P)             :: cells(3) !< Its cells.

   cells = [7_I8P + mod(g, 4_I4P), 5_I8P, 6_I8P]
   endfunction cells_of

   pure function ghosts_of(g) result(ghosts)
   !< Return the ghost layers of a block: another number on each side.
   integer(I4P), intent(in) :: g           !< The block, from 1.
   integer(I4P)             :: ghosts(2,3) !< Its ghost layers.

   ghosts = reshape([mod(g, 3_I4P), 1_I4P, 2_I4P, 0_I4P, 1_I4P, 3_I4P], [2,3])
   endfunction ghosts_of

   pure function kind_of(g) result(kind_)
   !< Return the kind of a block: the three of them in turn.
   integer(I4P), intent(in) :: g     !< The block, from 1.
   integer(I4P)             :: kind_ !< Its kind.

   kind_ = mod(g - 1_I4P, 3_I4P) + 1_I4P
   endfunction kind_of

   function name_of(g) result(name)
   !< Return the name of a block: there is a `-` in it, and they are not all of the same length.
   integer(I4P), intent(in)  :: g      !< The block, from 1.
   character(:), allocatable :: name   !< Its name.
   character(16)             :: number !< Its number.

   write(number, '(I0)') 10_I4P**mod(g, 4_I4P) + g
   name = 'block-'//trim(number)
   endfunction name_of

   function name_of_file(what, is_shared) result(filename)
   !< Return the name of the file of this process, or of all.
   character(*), intent(in)  :: what      !< What the file is.
   logical,      intent(in)  :: is_shared !< One file for all the processes.
   character(:), allocatable :: filename  !< Its name.
   character(16)             :: number    !< The rank.

   filename = BASE//'-'//what//'.h5'
   if (is_shared) return
   write(number, '(I0)') rank
   filename = BASE//'-'//what//'-'//trim(number)//'.h5'
   endfunction name_of_file

   function type_of(g) result(block_type)
   !< Return the type of a block.
   integer(I4P), intent(in) :: g          !< The block, from 1.
   character(17)            :: block_type !< Its type.

   select case(kind_of(g))
   case(XH5F_KIND_UNIFORM)
      block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM
   case(XH5F_KIND_RECTILINEAR)
      block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN
   case default
      block_type = XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR
   endselect
   endfunction type_of

   subroutine write_file(what, given, is_shared)
   !< Write the blocks of this process.
   character(*), intent(in)   :: what           !< What the file is.
   integer(I4P), intent(in)   :: given          !< What is given for the header.
   logical,      intent(in)   :: is_shared      !< One file for all the processes.
   character(16), allocatable :: names(:)       !< Names of my blocks.
   character(17), allocatable :: types(:)       !< Their types.
   integer(I8P), allocatable  :: nijk(:,:)      !< Their cells.
   integer(I4P), allocatable  :: level(:)       !< Their levels.
   integer(I4P), allocatable  :: ghosts(:,:,:)  !< Their ghost layers.
   integer(I4P)               :: first, nb, b   !< Blocks before mine, mine, counter.

   first = blocks_before(rank)
   nb = BLOCKS_OF(mod(rank, 7_I4P))
   allocate(names(nb), types(nb), nijk(3,nb), level(nb), ghosts(2,3,nb))
   do b = 1_I4P, nb
      names(b) = name_of(first+b)
      types(b) = type_of(first+b)
      nijk(:,b) = cells_of(first+b)
      level(b) = first + b
      ghosts(:,:,b) = ghosts_of(first+b)
   enddo
   call xh5f%open_file(filename_hdf5=name_of_file(what, is_shared), filename_xdmf=BASE//'-'//what//'.xdmf', &
                       act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=is_shared, error=error)
   call check(MOTION_OK, what//': open the file')
   if (given == FULL) then ! before the blocks, and in two times: the second replaces what it gives
      call xh5f%set_metadata(null_axes=[.false., .true., .false.], time_iteration=-7_I8P, time_unit='h', length_unit=' mm ', &
                             constant_name=['gamma', 'R    '], constant_value=[1.4_R8P, 287.05_R8P], &
                             field_name=['velocity', 'p       ', 'missing '], field_unit=['m/s', 'Pa ', 'K  '], error=error)
      call check(MOTION_OK, what//': set the metadata')
      call xh5f%set_metadata(time_iteration=3000000000_I8P, time_unit='s', error=error)
      call check(MOTION_OK, what//': set the metadata again')
   endif
   if (given == DECLARED) then
      call xh5f%declare_blocks(block_name=names, block_type=types, nijk=nijk, level=level, ghosts=ghosts, error=error)
      call check(MOTION_OK, what//': declare the blocks')
   elseif (is_shared) then
      ! the ghost layers come from `open_block`, and so do origin and spacing; a level declared is replaced by that of `open_block`
      level = 99_I4P
      if (given == FULL) then
         call xh5f%declare_blocks(block_name=names, block_type=types, nijk=nijk, level=level, error=error)
      else
         call xh5f%declare_blocks(block_name=names, block_type=types, nijk=nijk, error=error)
      endif
      call check(MOTION_OK, what//': declare the blocks')
      call xh5f%declare_field(field_name='p', field_kind='R8P', error=error)
      call xh5f%declare_field(field_name='velocity', field_kind='R4P', components=3_I8P, error=error)
      call xh5f%declare_field(field_name='at-nodes', field_kind='R8P', field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_NODE, &
                              error=error)
      call xh5f%declare_field(field_name='dt', field_kind='R8P', field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID, error=error)
      call check(MOTION_OK, what//': declare the fields')
   endif
   call xh5f%open_grid(grid_name='blocks', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC, error=error)
   do b = nb, 1_I4P, -1_I4P ! not in the order they are declared
      call write_block(first + b, what, given, is_shared)
   enddo
   call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC, error=error)
   if (given == BARE .or. given == DECLARED) then ! after the blocks
      call xh5f%set_metadata(time_iteration=0_I8P, error=error)
      call check(MOTION_OK, what//': set the iteration')
   endif
   call xh5f%close_file(error=error)
   call check(MOTION_OK, what//': close the file')
   endsubroutine write_file

   subroutine write_block(g, what, given, is_shared)
   !< Write a block.
   integer(I4P), intent(in)  :: g                !< The block, from 1.
   character(*), intent(in)  :: what             !< What the file is.
   integer(I4P), intent(in)  :: given            !< What is given for the header.
   logical,      intent(in)  :: is_shared        !< One file for all the processes.
   character(:), allocatable :: name             !< Name of the block.
   real(R8P), allocatable    :: nodes(:,:,:,:)   !< Its nodes.
   real(R8P), allocatable    :: p(:,:,:)         !< A field.
   real(R4P), allocatable    :: velocity(:,:,:,:) !< A field with components.
   integer(I8P)              :: n(3)             !< Its cells.
   integer(I8P)              :: i, j, k          !< Counter.

   name = name_of(g)
   n = cells_of(g)
   allocate(nodes(3,n(1)+1,n(2)+1,n(3)+1), p(n(1),n(2),n(3)), velocity(3,n(1),n(2),n(3)))
   do k = 1_I8P, n(3) + 1_I8P
      do j = 1_I8P, n(2) + 1_I8P
         do i = 1_I8P, n(1) + 1_I8P
            nodes(:,i,j,k) = [real(g + i, R8P), 0.5_R8P * j, 0.25_R8P * k]
         enddo
      enddo
   enddo
   p = real(g, R8P)
   velocity = real(g, R4P)
   if (given == FULL) then
      call xh5f%open_block(block_type=trim(type_of(g)), block_name=name, nijk=n, emin=origin_of(g), dxyz=spacing_of(g), &
                           x=nodes(1,:,1,1), y=nodes(2,1,:,1), z=nodes(3,1,1,:), nodes=nodes, time=TIME, error=error, &
                           ghosts=ghosts_of(g), level=g)
   else
      call xh5f%open_block(block_type=trim(type_of(g)), block_name=name, nijk=n, emin=origin_of(g), dxyz=spacing_of(g), &
                           x=nodes(1,:,1,1), y=nodes(2,1,:,1), z=nodes(3,1,1,:), nodes=nodes, error=error)
   endif
   call check(MOTION_OK, what//': open a block')
   call xh5f%save_block_field(xdmf_field_name='p', nd=n, field=p, hdf5_field_name=name//'-p', error=error)
   call check(MOTION_OK, what//': save p')
   call xh5f%save_block_field(xdmf_field_name='velocity', nd=[3_I8P, n], field=velocity, hdf5_field_name=name//'-velocity', &
                              error=error)
   call check(MOTION_OK, what//': save velocity')
   call xh5f%save_block_field(xdmf_field_name='at-nodes', nd=n+1_I8P, field=nodes(1,:,:,:), &
                              field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_NODE, hdf5_field_name=name//'-at-nodes', error=error)
   call check(MOTION_OK, what//': save at-nodes')
   call xh5f%save_block_field(xdmf_field_name='dt', field=0.1_R8P, hdf5_field_name=name//'-dt', error=error)
   call check(MOTION_OK, what//': save dt')
   call xh5f%save_block_field(xdmf_field_name='in-xdmf', field=1._R8P, error=error, &
                              field_format=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_XML)
   call check(MOTION_OK, what//': save in the XDMF file alone')
   if (.not.is_shared .and. kind_of(g) == XH5F_KIND_UNIFORM) then ! a dataset that does not follow the rule, not in all the blocks
      call xh5f%save_block_field(xdmf_field_name='T', nd=n, field=p, hdf5_field_name='temperature-of-'//name, error=error)
      call check(MOTION_OK, what//': save T')
   endif
   call xh5f%close_block(error=error)
   endsubroutine write_block

   pure function origin_of(g) result(origin)
   !< Return the origin of a block.
   integer(I4P), intent(in) :: g         !< The block, from 1.
   real(R8P)                :: origin(3) !< Its origin.

   origin = [real(g, R8P) / 3._R8P, -2._R8P, 1.e-3_R8P]
   endfunction origin_of

   pure function spacing_of(g) result(spacing)
   !< Return the spacing of a block.
   integer(I4P), intent(in) :: g          !< The block, from 1.
   real(R8P)                :: spacing(3) !< Its spacing.

   spacing = [0.5_R8P, 0.25_R8P, 1._R8P / real(g, R8P)]
   endfunction spacing_of

   ! the header
   subroutine check_header(what, given, is_shared)
   !< Check every value of the header of a file.
   character(*), intent(in)  :: what          !< What the file is.
   integer(I4P), intent(in)  :: given         !< What is given for the header.
   logical,      intent(in)  :: is_shared     !< One file for all the processes.
   integer(I4P), allocatable :: kind_(:)      !< Kinds of the blocks.
   integer(I4P), allocatable :: level(:)      !< Their levels.
   integer(I8P), allocatable :: cells(:,:)    !< Their cells.
   integer(I4P), allocatable :: ghosts(:,:,:) !< Their ghost layers.
   real(R8P), allocatable    :: origin(:,:)   !< Their origins.
   real(R8P), allocatable    :: spacing(:,:)  !< Their spacings.
   real(R8P), allocatable    :: values(:)     !< Values of the constants.
   integer(I4P), allocatable :: components(:) !< Components of the fields.
   integer(I4P)              :: null_axes(3)  !< The null axes.
   integer(I4P)              :: first, nb     !< Blocks before those of the file, and in it.
   integer(I4P)              :: nf            !< Fields.
   integer(I4P)              :: b, g          !< Counter, a block.
   real(R8P)                 :: time_         !< The time.
   integer(I8P)              :: iteration     !< The iteration.
   character(:), allocatable :: expected      !< Names expected, one after the other.

   call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   first = blocks_before(rank)
   nb = BLOCKS_OF(mod(rank, 7_I4P))
   if (is_shared) then
      first = 0_I4P
      nb = blocks_before(np)
   endif
   call h5%open(name_of_file(what, is_shared), h5_error)
   call done(what//': open the file read')
   call require(integer_of('/xh5f/version') == 1_I4P, what//': the version')
   call require(integer_of('/xh5f/rank') == merge(-1_I4P, rank, is_shared), what//': the rank')
   call require(integer_of('/xh5f/ranks') == np, what//': the ranks')
   call h5%read('/xh5f/time', time_, h5_error)
   call done(what//': read the time')
   if (given == FULL .and. nb > 0_I4P) then
      call require(time_ == TIME, what//': the time')
   else
      call require(ieee_is_nan(time_), what//': no time')
   endif
   call h5%read('/xh5f/time_iteration', iteration, h5_error)
   call require(iteration == merge(3000000000_I8P, 0_I8P, given == FULL), what//': the iteration')
   call h5%read('/xh5f/null_axes', null_axes, h5_error)
   call done(what//': read the null axes')
   if (given == FULL) then
      call require(all(null_axes == [0_I4P, 1_I4P, 0_I4P]), what//': the null axes')
   else
      call require(all(null_axes == -1_I4P), what//': no null axes')
   endif
   call check_texts('/xh5f/dataset_rule', '<block>-<field>|', what)
   call check_texts('/xh5f/time_unit', merge('s|', ' |', given == FULL), what)
   call check_texts('/xh5f/length_unit', merge('mm|', ' | ', given == FULL), what)
   ! the blocks
   allocate(kind_(nb), level(nb), cells(3,nb), ghosts(2,3,nb), origin(3,nb), spacing(3,nb))
   call h5%read('/xh5f/blocks/kind', kind_, h5_error)
   call done(what//': read the kinds')
   call h5%read('/xh5f/blocks/level', level, h5_error)
   call done(what//': read the levels')
   call h5%read('/xh5f/blocks/cells', cells, h5_error)
   call done(what//': read the cells')
   call h5%read('/xh5f/blocks/ghosts', ghosts, h5_error)
   call done(what//': read the ghost layers')
   call h5%read('/xh5f/blocks/origin', origin, h5_error)
   call done(what//': read the origins')
   call h5%read('/xh5f/blocks/spacing', spacing, h5_error)
   call done(what//': read the spacings')
   expected = ''
   do b = 1_I4P, nb
      g = first + b
      if (.not.is_shared .and. given /= DECLARED) g = first + nb + 1_I4P - b ! not declared: the order they are written in
      expected = expected//name_of(g)//'|'
      call require(kind_(b) == kind_of(g), what//': the kind')
      call require(all(cells(:,b) == cells_of(g)), what//': the cells')
      if (given == BARE) then
         call require(level(b) == -1_I4P .and. all(ghosts(:,:,b) == -1_I4P), what//': no level, no ghost layers')
      else
         call require(level(b) == g, what//': the level')
         call require(all(ghosts(:,:,b) == ghosts_of(g)), what//': the ghost layers')
      endif
      if (kind_of(g) == XH5F_KIND_UNIFORM) then
         call require(all(origin(:,b) == origin_of(g)), what//': the origin')
         call require(all(spacing(:,b) == spacing_of(g)), what//': the spacing')
      else
         call require(all(ieee_is_nan(origin(:,b))) .and. all(ieee_is_nan(spacing(:,b))), what//': no origin, no spacing')
      endif
   enddo
   call check_texts('/xh5f/blocks/name', expected, what)
   ! the fields
   nf = merge(4_I4P, 0_I4P, nb > 0_I4P .or. is_shared)
   expected = '' ; if (nf > 0_I4P) expected = 'p|velocity|at-nodes|dt|'
   if (.not.is_shared .and. nb > 0_I4P) then ! a block in three has another field, the first block of a process has it
      if (any([(kind_of(first+b) == XH5F_KIND_UNIFORM, b=1_I4P, nb)])) then
         nf = nf + 1_I4P
         expected = expected//'T|'
      endif
   endif
   call check_texts('/xh5f/fields/name', expected, what)
   allocate(components(nf))
   call h5%read('/xh5f/fields/components', components, h5_error)
   call done(what//': read the components')
   if (nf > 0_I4P) then
      call require(all(components(1:4) == [0_I4P, 3_I4P, 0_I4P, 0_I4P]), what//': the components')
      call check_texts('/xh5f/fields/center', 'Cell|Cell|Node|Grid|'//repeat('Cell|', nf - 4_I4P), what)
      if (given == FULL) then
         call check_texts('/xh5f/fields/unit', 'Pa|m/s|||'//repeat('|', nf - 4_I4P), what)
      else
         call check_texts('/xh5f/fields/unit', repeat('|', nf), what)
      endif
   else
      call check_texts('/xh5f/fields/center', '', what)
      call check_texts('/xh5f/fields/unit', '', what)
   endif
   call check_alias('block', '', '|', first, merge(0_I4P, nb, is_shared), what)
   call check_alias('dataset', 'temperature-of-', '|', first, merge(0_I4P, nb, is_shared), what)
   ! the constants
   if (given == FULL) then
      call check_texts('/xh5f/constants/name', 'gamma|R|', what)
      allocate(values(2))
      call h5%read('/xh5f/constants/value', values, h5_error)
      call done(what//': read the constants')
      call require(all(values == [1.4_R8P, 287.05_R8P]), what//': the constants')
   else
      call check_texts('/xh5f/constants/name', '', what)
      allocate(values(0))
      call h5%read('/xh5f/constants/value', values, h5_error)
      call done(what//': read no constants')
   endif
   call h5%close(h5_error)
   endsubroutine check_header

   subroutine check_alias(column, before, after, first, nb, what)
   !< Check a column of the aliases: the uniform blocks have one each.
   character(*), intent(in)  :: column        !< The column.
   character(*), intent(in)  :: before, after !< What is around the name of the block.
   integer(I4P), intent(in)  :: first, nb     !< Blocks before those of the file, and in it.
   character(*), intent(in)  :: what          !< What the file is.
   character(:), allocatable :: expected      !< Texts expected.
   integer(I4P)              :: g             !< Counter.

   expected = ''
   do g = first + nb, first + 1_I4P, -1_I4P
      if (kind_of(g) == XH5F_KIND_UNIFORM) expected = expected//before//name_of(g)//after
   enddo
   call check_texts('/xh5f/fields/alias/'//column, expected, what)
   endsubroutine check_alias

   subroutine check_texts(path, expected, what)
   !< Check a dataset of texts.
   character(*), intent(in)  :: path     !< The dataset.
   character(*), intent(in)  :: expected !< Its texts, each followed by a `|`.
   character(*), intent(in)  :: what     !< What the file is.
   character(:), allocatable :: texts(:) !< Texts read.
   character(:), allocatable :: text     !< Text read.
   character(:), allocatable :: found    !< All of them.
   integer(I8P), allocatable :: nd(:)    !< Dimensions.
   integer(I4P)              :: i        !< Counter.

   call h5%dims(path, nd, h5_error)
   call done(what//': dimensions of '//path)
   found = ''
   if (size(nd) == 0) then
      call h5%read_allocatable(path, text, h5_error)
      found = trim(text)//'|'
   else
      call h5%read_allocatable(path, texts, h5_error)
      do i = 1_I4P, size(texts, kind=I4P)
         found = found//trim(texts(i))//'|'
      enddo
   endif
   call done(what//': read '//path)
   if (expected == ' |') then
      call require(found == '|', what//': '//path//' is "'//found//'", not blank')
   else
      call require(found == trim(expected), what//': '//path//' is "'//found//'", not "'//trim(expected)//'"')
   endif
   endsubroutine check_texts

   subroutine done(what)
   !< Check that HDFor has no error.
   character(*), intent(in) :: what !< What is done.

   call require(.not.h5_error%failed(), what//': '//trim(h5_error%message))
   endsubroutine done

   function integer_of(path) result(value)
   !< Read an integer.
   character(*), intent(in) :: path  !< The dataset.
   integer(I4P)             :: value !< Its value.

   value = -777_I4P
   call h5%read(path, value, h5_error)
   call done('read '//path)
   endfunction integer_of

   ! the other cases
   subroutine test_times
   !< Two blocks of the same file with two times: the file has none.
   real(R8P) :: time_ !< The time read.

   call xh5f%open_file(filename_hdf5=name_of_file('times', .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call xh5f%set_metadata(error=error)
   call check(MOTION_OK, 'metadata without any')
   call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name='a', nijk=cells_of(1), &
                        emin=origin_of(1), dxyz=spacing_of(1), time=1._R8P, error=error)
   call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name='b', nijk=cells_of(1), &
                        emin=origin_of(1), dxyz=spacing_of(1), time=2._R8P, error=error)
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close the file of two times')
   call h5%open(name_of_file('times', .false.), h5_error)
   call h5%read('/xh5f/time', time_, h5_error)
   call done('read the time of the file of two times')
   call require(ieee_is_nan(time_), 'no time for two times')
   call h5%close(h5_error)
   endsubroutine test_times

   subroutine test_shapes
   !< The header says the shape of the dataset, that is `nd`, not the shape of the array.
   real(R8P)    :: scalar_as_vector(1,4,5,6) !< A field with an axis of one component.
   real(R8P)    :: scalar(4,5,6)             !< A field without.
   integer(I4P) :: components(4)             !< The components read.

   scalar_as_vector = 1._R8P
   scalar = 1._R8P
   call xh5f%open_file(filename_hdf5=name_of_file('shapes', .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call xh5f%set_metadata(error=error)
   call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name='b', nijk=[4_I8P, 5_I8P, 6_I8P], &
                        emin=origin_of(1), dxyz=spacing_of(1), error=error)
   call xh5f%save_block_field(xdmf_field_name='a', nd=[4_I8P, 5_I8P, 6_I8P], field=scalar_as_vector, hdf5_field_name='b-a', &
                              error=error)
   call xh5f%save_block_field(xdmf_field_name='c', nd=[1_I8P, 4_I8P, 5_I8P, 6_I8P], field=scalar, hdf5_field_name='/b-c', &
                              error=error)
   call xh5f%save_block_field(xdmf_field_name='g', nd=[1_I8P, 1_I8P, 1_I8P], field=scalar(1:1,1:1,1:1), hdf5_field_name='b-g', &
                              field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID, error=error)
   call xh5f%save_block_field(xdmf_field_name='v', nd=[3_I8P, 1_I8P, 1_I8P, 1_I8P], field=scalar(1:3,1:1,1:1), &
                              hdf5_field_name='b-v', field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID, error=error)
   call check(MOTION_OK, 'save arrays of other shapes')
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close the file of the shapes')
   call h5%open(name_of_file('shapes', .false.), h5_error)
   call check_texts('/xh5f/fields/name', 'a|c|g|v|', 'shapes')
   call check_texts('/xh5f/fields/center', 'Cell|Cell|Grid|Grid|', 'shapes')
   call check_texts('/xh5f/fields/alias/dataset', '', 'shapes')
   call h5%read('/xh5f/fields/components', components, h5_error)
   call done('read the components of the shapes')
   call require(all(components == [0_I4P, 1_I4P, 0_I4P, 3_I4P]), 'the components are those of the dataset')
   call h5%close(h5_error)
   endsubroutine test_shapes

   subroutine test_failed_block
   !< A block whose nodes are not saved is not in the header, and neither are its fields.
   real(R8P) :: x(4), p(3,3,3) !< Nodes, a field.

   x = [1._R8P, 2._R8P, 3._R8P, 4._R8P]
   p = 1._R8P
   call xh5f%open_file(filename_hdf5=name_of_file('failed', .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call xh5f%set_metadata(error=error)
   call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN, block_name='b', nijk=[3_I8P, 3_I8P, 3_I8P], x=x, y=x, &
                        z=x(1:2), error=error)
   call check(MOTION_ERROR_SHAPE, 'a block with too few nodes')
   call xh5f%save_block_field(xdmf_field_name='p', nd=[3_I8P, 3_I8P, 3_I8P], field=p, hdf5_field_name='p-of-b', error=error)
   call check(MOTION_OK, 'a field of a block without nodes')
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close the file of a block without nodes')
   call h5%open(name_of_file('failed', .false.), h5_error)
   call check_texts('/xh5f/blocks/name', '', 'failed')
   call check_texts('/xh5f/fields/name', '', 'failed')
   call check_texts('/xh5f/fields/alias/block', '', 'failed')
   call h5%close(h5_error)
   endsubroutine test_failed_block

   subroutine test_save_once
   !< A dataset that the file has once has the dimensions given, or is an error.
   type(hdf5_file_object) :: h5_file !< An HDF5 file.

   call h5_file%open_file(filename=name_of_file('once', .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call h5_file%save_once('few', [10_I8P], [1_I4P, 2_I4P, 3_I4P], error)
   call check(MOTION_ERROR_SHAPE, 'fewer elements than the dimensions')
   call h5_file%save_once('many', [2_I8P], [1_I4P, 2_I4P, 3_I4P], error)
   call check(MOTION_ERROR_SHAPE, 'more elements than the dimensions')
   call h5_file%save_once('rank', [1_I8P, 1_I8P, 1_I8P, 1_I8P, 1_I8P, 1_I8P, 1_I8P, 1_I8P], [1_I4P], error)
   call check(MOTION_ERROR_SHAPE, 'eight dimensions')
   call h5_file%save_once('text', [2_I8P, 2_I8P], ['a', 'b', 'c', 'd'], error)
   call check(MOTION_ERROR_SHAPE, 'texts in two dimensions')
   call h5_file%save_once('right', [2_I8P, 2_I8P], [1_I4P, 2_I4P, 3_I4P, 4_I4P], error)
   call check(MOTION_OK, 'four elements in two dimensions')
   call h5_file%close_file(error=error)
   call check(MOTION_OK, 'close the file of the datasets that it has once')
   endsubroutine test_save_once

#ifdef MOTION_SHARED_FILE
   subroutine test_undeclared
   !< In the file of all the processes a program may declare datasets by itself, with `declare_dataset`: blocks, fields that some
   !< blocks do not have, names that do not follow the rule. What one process saves is in the header all the same.
   character(:), allocatable :: blocks, fields, aliases !< What is expected in the header.
   character(16)             :: number                  !< The rank.
   real(R8P)                 :: p(4,5,6)                !< A field.
   integer(I4P)              :: r                       !< Counter.

   p = 1._R8P
   blocks = '' ; aliases = '' ; fields = ''
   call xh5f%open_file(filename_hdf5=BASE//'-undeclared.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., error=error)
   call xh5f%set_metadata(error=error)
   do r = 0_I4P, np - 1_I4P
      write(number, '(I0)') r
      call xh5f%hdf5%declare_dataset(dset_name='b'//trim(number)//'-origin', dset_kind='R8P', nd=[3_I8P], owner=r, error=error)
      call xh5f%hdf5%declare_dataset(dset_name='b'//trim(number)//'-dxdydz', dset_kind='R8P', nd=[3_I8P], owner=r, error=error)
      call xh5f%hdf5%declare_dataset(dset_name='b'//trim(number)//'-only'//trim(number), dset_kind='R8P', &
                                     nd=[4_I8P, 5_I8P, 6_I8P], owner=r, error=error)
      call xh5f%hdf5%declare_dataset(dset_name='T-of-'//trim(number), dset_kind='R8P', nd=[4_I8P, 5_I8P, 6_I8P], owner=r, &
                                     error=error)
      blocks = blocks//'b'//trim(number)//'|'
      if (r == 0_I4P) then
         fields = 'only0|T|'
      else
         fields = fields//'only'//trim(number)//'|'
      endif
      aliases = aliases//'T-of-'//trim(number)//'|'
   enddo
   write(number, '(I0)') rank
   call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name='b'//trim(number), &
                        nijk=[4_I8P, 5_I8P, 6_I8P], emin=origin_of(rank+1_I4P), dxyz=spacing_of(rank+1_I4P), error=error)
   call check(MOTION_OK, 'open a block declared by the program')
   call xh5f%save_block_field(xdmf_field_name='only'//trim(number), nd=[4_I8P, 5_I8P, 6_I8P], field=p, error=error)
   call check(MOTION_OK, 'save a field of one block')
   call xh5f%save_block_field(xdmf_field_name='T', nd=[4_I8P, 5_I8P, 6_I8P], field=p, hdf5_field_name='T-of-'//trim(number), &
                              error=error)
   call check(MOTION_OK, 'save a field of another name')
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close the file of what the program declared')
   call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   call h5%open(BASE//'-undeclared.h5', h5_error)
   call done('open the file of what the program declared')
   call check_texts('/xh5f/blocks/name', blocks, 'undeclared')
   call check_texts('/xh5f/fields/name', fields, 'undeclared')
   call check_texts('/xh5f/fields/alias/block', blocks, 'undeclared')
   call check_texts('/xh5f/fields/alias/dataset', aliases, 'undeclared')
   call h5%close(h5_error)
   endsubroutine test_undeclared

   subroutine test_not_opened
   !< A block declared and never opened has zeros in the place of its geometry: it is not in the header.
   character(8) :: name !< Name of the block of this process.

   write(name, '(A,I0)') 'b', rank
   call xh5f%open_file(filename_hdf5=BASE//'-not-opened.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., error=error)
   call xh5f%set_metadata(error=error)
   call xh5f%declare_blocks(block_name=[name], block_type=[XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM], &
                            nijk=reshape([4_I8P, 5_I8P, 6_I8P], [3,1]), emin=reshape([7._R8P, 8._R8P, 9._R8P], [3,1]), &
                            dxyz=reshape([1._R8P, 1._R8P, 1._R8P], [3,1]), error=error)
   if (rank == 0_I4P) call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name=trim(name), &
                                           nijk=[4_I8P, 5_I8P, 6_I8P], emin=origin_of(1), dxyz=spacing_of(1), error=error)
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close the file of the blocks not opened')
   call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   call h5%open(BASE//'-not-opened.h5', h5_error)
   call check_texts('/xh5f/blocks/name', 'b0|', 'not opened')
   call h5%close(h5_error)
   endsubroutine test_not_opened
#endif

   subroutine test_errors
   !< What cannot be set.

   call xh5f%set_metadata(time_iteration=1_I8P, error=error)
   call check(MOTION_ERROR_STATE, 'metadata without a file')
   call xh5f%open_file(filename_hdf5=name_of_file('times', .false.), error=error)
   call xh5f%set_metadata(time_iteration=1_I8P, error=error)
   call check(MOTION_ERROR_STATE, 'metadata of a file to read')
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close the file to read')
   call xh5f%open_file(filename_hdf5=name_of_file('errors', .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call xh5f%set_metadata(constant_name=['gamma'], error=error)
   call check(MOTION_ERROR_ARGUMENT, 'constants without values')
   call xh5f%set_metadata(constant_name=['gamma'], constant_value=[1._R8P, 2._R8P], error=error)
   call check(MOTION_ERROR_ARGUMENT, 'more values than constants')
   call xh5f%set_metadata(field_unit=['m'], error=error)
   call check(MOTION_ERROR_ARGUMENT, 'units without fields')
   call xh5f%set_metadata(field_name=['a', 'b'], field_unit=['m'], error=error)
   call check(MOTION_ERROR_ARGUMENT, 'more fields than units')
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close a file whose metadata are wrong')
   call h5%open(name_of_file('errors', .false.), h5_error)
   call require(.not.h5%has('/xh5f'), 'no header from metadata that are wrong')
   call h5%close(h5_error)
#ifdef MOTION_SHARED_FILE
   if (np == 1_I4P) return
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., error=error)
   if (rank == 0_I4P) call xh5f%set_metadata(time_iteration=1_I8P, error=error)
   call xh5f%close_file(error=error)
   call check(MOTION_ERROR_ARGUMENT, 'metadata of one process alone in the file of all')
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', error=error)
   call require(error%failed(), 'the file of all is not a good one')
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., error=error)
   if (rank == 0_I4P) then
      call xh5f%set_metadata(constant_name=['a', 'b'], constant_value=[1._R8P, 2._R8P], error=error)
   else
      call xh5f%set_metadata(error=error)
   endif
   call xh5f%close_file(error=error)
   call require(error%failed(), 'metadata that are not the same in the file of all')
#endif
   endsubroutine test_errors
endprogram motion_xh5f_header_mpi_test
