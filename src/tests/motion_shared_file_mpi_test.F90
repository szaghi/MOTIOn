!< MOTIOn test: one HDF5 file written by all the processes, against a file for each.
program motion_shared_file_mpi_test
!< MOTIOn test: one HDF5 file written by all the processes, against a file for each.
!<
!< The same calls write both; the shared file must hold the datasets of the others, all and no more, bit by bit. Some processes
!< have no blocks. The errors must reach every process, and no process must wait for another: the test ends.
!<
!< With the environment variable MOTION_TEST_LARGE, a directory with 5 GB free, a file above 4 GB is written and read back. With
!< MOTION_TEST_SMALL_DISK, a directory on a disk of some MB, a full disk is tried.
!<
!< Built without the macro MOTION_SHARED_FILE, only the refusal of such a file is tested.
use hdfor, only : hdf5_error, hdf5_file
use motion
use mpi
use penf, only : I1P, I2P, I4P, I8P, R4P, R8P
implicit none
integer(I4P), parameter   :: BLOCKS_OF(0:6) = [3_I4P, 0_I4P, 2_I4P, 1_I4P, 0_I4P, 2_I4P, 4_I4P] !< Blocks of each process.
character(*), parameter   :: BASE = 'motion_shared_file_mpi_test' !< Base of the names of the files.
real(R8P), parameter      :: TIME = 0.56_R8P !< The time.
type(xh5f_file_object)    :: xh5f       !< An XH5F file.
type(motion_error)        :: error      !< The error.
integer(I4P)              :: rank       !< Rank of the process.
integer(I4P)              :: np         !< Number of processes.
integer(I4P)              :: failed     !< Checks failed.
integer(I4P)              :: all_failed !< Checks failed by all the processes.
integer(I4P)              :: half       !< Communicator of half of the processes.
integer(I4P)              :: color      !< The half.
integer(I4P)              :: ierr       !< MPI status.
character(512)            :: large      !< Directory of a large file.
character(512)            :: small      !< Directory of a small disk.

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
call MPI_COMM_SIZE(MPI_COMM_WORLD, np, ierr)
failed = 0_I4P
#ifdef MOTION_SHARED_FILE
call write_files(BASE//'-each', MPI_COMM_WORLD, .false.)
call write_files(BASE//'-shared', MPI_COMM_WORLD, .true.)
call read_blocks(BASE//'-shared', MPI_COMM_WORLD)
if (rank == 0_I4P) call compare_files(np)
! the options of the file system: gathered writes leave the file as it was, aligned data are read back
call write_files(BASE//'-gather', MPI_COMM_WORLD, .true., gather=65536_I4P)
if (rank == 0_I4P) call require(is_same_file(BASE//'-shared.h5', BASE//'-gather.h5'), &
                                'gathered writes: the same file, byte for byte')
call write_files(BASE//'-aligned', MPI_COMM_WORLD, .true., align=4096_I4P, threshold=512_I4P)
call read_blocks(BASE//'-aligned', MPI_COMM_WORLD)
! two halves of the processes, in another order, write two files at once
color = merge(1_I4P, 2_I4P, rank < (np + 1_I4P) / 2_I4P)
call MPI_COMM_SPLIT(MPI_COMM_WORLD, color, -rank, half, ierr)
call write_files(BASE//'-half'//char(48_I4P + color), half, .true.)
call read_blocks(BASE//'-half'//char(48_I4P + color), half)
call MPI_COMM_FREE(half, ierr)
call test_errors
call get_environment_variable('MOTION_TEST_LARGE', large)
if (large /= '') call test_large(trim(large))
call get_environment_variable('MOTION_TEST_SMALL_DISK', small)
if (small /= '') call test_full_disk(trim(small))
#else
call xh5f%open_file(filename_hdf5=BASE//'.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., error=error)
call check(MOTION_ERROR_UNSUPPORTED, 'a shared file, not compiled')
#endif

call MPI_ALLREDUCE(failed, all_failed, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
#ifdef MOTION_SHARED_FILE
if (rank == 0_I4P .and. all_failed == 0_I4P) print '(A)', 'one file written by all the processes: passed'
#else
if (rank == 0_I4P .and. all_failed == 0_I4P) print '(A)', 'one file written by all the processes: not compiled, and refused'
#endif
call MPI_FINALIZE(ierr)
if (all_failed > 0_I4P) error stop 'motion_shared_file_mpi_test: failed'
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

#ifdef MOTION_SHARED_FILE
   subroutine my_blocks(comm, first, nb)
   !< Find the blocks of this process in a communicator.
   integer(I4P), intent(in)  :: comm  !< The communicator.
   integer(I4P), intent(out) :: first !< Blocks of the processes before it.
   integer(I4P), intent(out) :: nb    !< Its blocks.
   integer(I4P)              :: me    !< Its rank.
   integer(I4P)              :: p     !< Counter.

   call MPI_COMM_RANK(comm, me, ierr)
   first = 0_I4P
   do p = 0_I4P, me - 1_I4P
      first = first + BLOCKS_OF(mod(p, 7_I4P))
   enddo
   nb = BLOCKS_OF(mod(me, 7_I4P))
   endsubroutine my_blocks

   pure function cells_of(g) result(cells)
   !< Return the cells of a block.
   integer(I4P), intent(in) :: g        !< The block, from 1.
   integer(I8P)             :: cells(3) !< Its cells.

   cells = [3_I8P + g, 2_I8P + mod(g, 3_I4P), 2_I8P + mod(g, 2_I4P)]
   endfunction cells_of

   pure function type_of(g) result(block_type)
   !< Return the type of a block: the three of them in turn.
   integer(I4P), intent(in) :: g          !< The block, from 1.
   character(17)            :: block_type !< Its type.

   select case(mod(g, 3_I4P))
   case(1)
      block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM
   case(2)
      block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN
   case default
      block_type = XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR
   endselect
   endfunction type_of

   function name_of(g) result(name)
   !< Return the name of a block.
   integer(I4P), intent(in) :: g    !< The block, from 1.
   character(8)             :: name !< Its name.

   write(name, '(A,I0)') 'block_', g
   endfunction name_of

   pure function field_of(g, nc, n) result(field)
   !< Return the values of a field of a block.
   integer(I4P), intent(in) :: g                       !< The block, from 1.
   integer(I8P), intent(in) :: nc                      !< Its components.
   integer(I8P), intent(in) :: n(3)                    !< Its cells, or nodes.
   real(R8P)                :: field(nc,n(1),n(2),n(3)) !< The values.
   integer(I8P)             :: c, i, j, k              !< Counter.

   do k = 1_I8P, n(3)
      do j = 1_I8P, n(2)
         do i = 1_I8P, n(1)
            do c = 1_I8P, nc
               field(c,i,j,k) = real(g, R8P) / 3._R8P + real(c + 10_I8P * i + 100_I8P * j + 1000_I8P * k, R8P)
            enddo
         enddo
      enddo
   enddo
   field(1,1,1,1) = -0._R8P
   endfunction field_of

   subroutine write_files(basename, comm, shared, align, threshold, gather)
   !< Write the blocks of the processes of a communicator, in a file or in one for each, with the options of the file system given.
   character(*), intent(in)           :: basename  !< Base of the names of the files.
   integer(I4P), intent(in)           :: comm      !< The communicator.
   logical,      intent(in)           :: shared    !< One file.
   integer(I4P), intent(in), optional :: align     !< Bytes: the data start at a multiple of them.
   integer(I4P), intent(in), optional :: threshold !< Bytes of the smallest data aligned.
   integer(I4P), intent(in), optional :: gather    !< Bytes: writes that follow one another, as one.
   character(64)             :: h5name           !< Name of the HDF5 file.
   character(8), allocatable :: names(:)         !< Names of my blocks.
   character(17), allocatable :: types(:)        !< Their types.
   integer(I8P), allocatable :: nijk(:,:)        !< Their cells.
   real(R8P), allocatable    :: emin(:,:)        !< Their origins.
   real(R8P), allocatable    :: dxyz(:,:)        !< Their spacings.
   integer(I4P), allocatable :: level(:)         !< Their levels.
   integer(I4P), allocatable :: ghosts(:,:,:)    !< Their ghost layers.
   real(R8P), allocatable    :: nodes(:,:,:,:)   !< Nodes of a block.
   real(R8P), allocatable    :: p(:,:,:)         !< A field with two ghost layers.
   real(R8P), allocatable    :: u(:,:,:,:)       !< A field.
   integer(I8P)              :: n(3)             !< Cells of a block.
   integer(I8P)              :: m(3)             !< Its nodes along x, y, z.
   integer(I4P)              :: me               !< Rank in the communicator.
   integer(I4P)              :: first, nb        !< Blocks before mine, and mine.
   integer(I4P)              :: b, g             !< Counter.

   call MPI_COMM_RANK(comm, me, ierr)
   call my_blocks(comm, first, nb)
   h5name = basename//'.h5'
   if (.not.shared) write(h5name, '(A,I0,A)') basename//'-', me, '.h5'
   allocate(names(nb), types(nb), nijk(3,nb), emin(3,nb), dxyz(3,nb), level(nb), ghosts(2,3,nb))
   do b = 1_I4P, nb
      g = first + b
      names(b) = name_of(g)
      types(b) = type_of(g)
      nijk(:,b) = cells_of(g)
      emin(:,b) = [real(g, R8P), 2._R8P, 3._R8P]
      dxyz(:,b) = [0.5_R8P, 0.25_R8P, real(g, R8P)]
      level(b) = g
      ghosts(:,:,b) = reshape([g, 1_I4P, 2_I4P, 3_I4P, 4_I4P, 5_I4P], [2,3])
   enddo
   call xh5f%open_file(filename_hdf5=trim(h5name), filename_xdmf=basename//'.xdmf', comm=comm, &
                       act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=shared, align=align, threshold=threshold, &
                       gather=gather, error=error)
   call check(MOTION_OK, 'open '//trim(h5name))
   call xh5f%declare_blocks(block_name=names, block_type=types, nijk=nijk, emin=emin, dxyz=dxyz, level=level, ghosts=ghosts, &
                            error=error)
   call check(MOTION_OK, 'declare the blocks')
   call check_table(comm)
   call declare('p', 'R8P')
   call declare('velocity', 'R8P', components=3_I8P)
   call declare('one', 'R8P', components=1_I8P)
   call declare('p-R4P', 'R4P')
   call declare('p-I8P', 'I8P')
   call declare('p-I4P', 'I4P')
   call declare('p-I2P', 'I2P')
   call declare('p-I1P', 'I1P')
   call declare('at_nodes', 'R8P', center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_NODE)
   call declare('time', 'R8P', center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID)
   call xh5f%open_grid(grid_name='all', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC, error=error)
   call xh5f%open_grid(grid_name='mine', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION, error=error)
   do b = nb, 1_I4P, -1_I4P ! not in the order they are declared
      g = first + b
      n = cells_of(g)
      m = n + 1_I8P ! a variable: nvfortran 26.9 does not take n + 1 as the actual argument that gives the shape of the result
      nodes = field_of(g, 3_I8P, m)
      call xh5f%open_block(block_type=trim(types(b)), block_name=names(b), nijk=n, emin=emin(:,b), dxyz=dxyz(:,b), &
                           x=nodes(1,:,1,1), y=nodes(1,1,:,1), z=nodes(1,1,1,:), nodes=nodes, time=TIME, error=error)
      call check(MOTION_OK, 'open a block')
      u = field_of(g, 1_I8P, n)
      if (allocated(p)) deallocate(p)
      allocate(p(-1:n(1)+2,-1:n(2)+2,-1:n(3)+2))
      p = -777._R8P
      p(1:n(1),1:n(2),1:n(3)) = u(1,:,:,:)
      if (shared) then ! the dataset has the name of the block and of the field by itself
         call xh5f%save_block_field(xdmf_field_name='p', nd=n, field=p(1:n(1),1:n(2),1:n(3)), error=error)
      else
         call xh5f%save_block_field(xdmf_field_name='p', nd=n, field=p(1:n(1),1:n(2),1:n(3)), &
                                    hdf5_field_name=trim(names(b))//'-p', error=error)
      endif
      call check(MOTION_OK, 'save p')
      call xh5f%save_block_field(xdmf_field_name='one', nd=[1_I8P, n], field=u, hdf5_field_name=trim(names(b))//'-one', error=error)
      call check(MOTION_OK, 'save one')
      call xh5f%save_block_field(xdmf_field_name='p-R4P', nd=n, field=real(u(1,:,:,:), R4P), &
                                 hdf5_field_name=trim(names(b))//'-p-R4P', error=error)
      call check(MOTION_OK, 'save R4P')
      call xh5f%save_block_field(xdmf_field_name='p-I8P', nd=n, field=int(u(1,:,:,:), I8P), &
                                 hdf5_field_name=trim(names(b))//'-p-I8P', error=error)
      call check(MOTION_OK, 'save I8P')
      call xh5f%save_block_field(xdmf_field_name='p-I4P', nd=n, field=int(u(1,:,:,:), I4P), &
                                 hdf5_field_name=trim(names(b))//'-p-I4P', error=error)
      call check(MOTION_OK, 'save I4P')
      call xh5f%save_block_field(xdmf_field_name='p-I2P', nd=n, field=int(u(1,:,:,:), I2P), &
                                 hdf5_field_name=trim(names(b))//'-p-I2P', error=error)
      call check(MOTION_OK, 'save I2P')
      call xh5f%save_block_field(xdmf_field_name='p-I1P', nd=n, field=int(u(1,:,:,:) / 100._R8P, I1P), &
                                 hdf5_field_name=trim(names(b))//'-p-I1P', error=error)
      call check(MOTION_OK, 'save I1P')
      u = field_of(g, 3_I8P, n)
      call xh5f%save_block_field(xdmf_field_name='velocity', nd=[3_I8P, n], field=u, &
                                 hdf5_field_name=trim(names(b))//'-velocity', error=error)
      call check(MOTION_OK, 'save velocity')
      call xh5f%save_block_field(xdmf_field_name='at_nodes', nd=m, field=nodes(2,:,:,:), &
                                 field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_NODE, &
                                 hdf5_field_name=trim(names(b))//'-at_nodes', error=error)
      call check(MOTION_OK, 'save at_nodes')
      call xh5f%save_block_field(xdmf_field_name='time', field=TIME, field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID, &
                                 hdf5_field_name=trim(names(b))//'-time', error=error)
      call check(MOTION_OK, 'save time')
      call xh5f%close_block(error=error)
   enddo
   call xh5f%close_grid(error=error)
   call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC, error=error)
   call check(MOTION_OK, 'close grid')
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close '//trim(h5name))
   endsubroutine write_files

   subroutine declare(name, kind_, components, center)
   !< Declare a field.
   character(*), intent(in)           :: name       !< Its name.
   character(*), intent(in)           :: kind_      !< Its kind.
   integer(I8P), intent(in), optional :: components !< Its components.
   character(*), intent(in), optional :: center     !< Its center.

   call xh5f%declare_field(field_name=name, field_kind=kind_, components=components, field_center=center, error=error)
   call check(MOTION_OK, 'declare '//name)
   endsubroutine declare

   subroutine check_table(comm)
   !< Check the table of the blocks of all the processes.
   integer(I4P), intent(in) :: comm !< The communicator.
   integer(I4P)             :: n    !< Its processes.
   integer(I4P)             :: g    !< A block.
   integer(I4P)             :: b, p !< Counter.

   call MPI_COMM_SIZE(comm, n, ierr)
   g = 0_I4P
   do p = 0_I4P, n - 1_I4P
      do b = 1_I4P, BLOCKS_OF(mod(p, 7_I4P))
         g = g + 1_I4P
         if (g > xh5f%blocks%n) exit
         call require(xh5f%blocks%name(g)%chars() == trim(name_of(g)), 'the name in the table')
         call require(xh5f%blocks%owner(g) == p, 'the owner in the table')
         call require(xh5f%blocks%kind(g) == merge(3_I4P, mod(g, 3_I4P), mod(g, 3_I4P) == 0_I4P), 'the kind in the table')
         call require(all(xh5f%blocks%cells(:,g) == cells_of(g)), 'the cells in the table')
         call require(xh5f%blocks%level(g) == g, 'the level in the table')
         call require(all(xh5f%blocks%ghosts(:,1,g) == [g, 1_I4P]) .and. all(xh5f%blocks%ghosts(:,3,g) == [4_I4P, 5_I4P]), &
                      'the ghosts in the table')
         call require(all(xh5f%blocks%origin(:,g) == [real(g, R8P), 2._R8P, 3._R8P]), 'the origin in the table')
         call require(all(xh5f%blocks%spacing(:,g) == [0.5_R8P, 0.25_R8P, real(g, R8P)]), 'the spacing in the table')
      enddo
   enddo
   call require(g == xh5f%blocks%n, 'the number of blocks in the table')
   endsubroutine check_table

   subroutine read_blocks(basename, comm)
   !< Read the blocks of this process back from the file of all: each process opens it alone.
   character(*), intent(in) :: basename      !< Base of the names of the files.
   integer(I4P), intent(in) :: comm          !< The communicator.
   real(R8P), allocatable   :: u(:,:,:,:)    !< A field read.
   integer(I8P)             :: n(3)          !< Cells of a block.
   integer(I4P)             :: first, nb     !< Blocks before mine, and mine.
   integer(I4P)             :: g             !< Counter.

   call my_blocks(comm, first, nb)
   call xh5f%open_file(filename_hdf5=basename//'.h5', comm=comm, shared=.true., error=error)
   call check(MOTION_OK, 'open the file of all to read it')
   do g = first + 1_I4P, first + nb
      n = cells_of(g)
      if (allocated(u)) deallocate(u)
      allocate(u(3,n(1),n(2),n(3)))
      u = 0._R8P
      call xh5f%load_block_field(nd=[3_I8P, n], field=u, hdf5_field_name=trim(name_of(g))//'-velocity', error=error)
      call check(MOTION_OK, 'read velocity')
      call require(all(transfer(u, [0_I8P]) == transfer(field_of(g, 3_I8P, n), [0_I8P])), 'the values of velocity')
   enddo
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close the file read')
   endsubroutine read_blocks

   function is_same_file(a, b) result(is_same)
   !< Return true if two files have the same bytes.
   character(*), intent(in)     :: a, b       !< The files.
   logical                      :: is_same    !< They have.
   integer(I1P), allocatable    :: x(:), y(:) !< Their bytes.
   integer(I8P)                 :: na, nb     !< Their sizes.
   integer(I4P)                 :: unit       !< A unit.

   inquire(file=a, size=na)
   inquire(file=b, size=nb)
   is_same = na == nb .and. na > 0_I8P
   if (.not.is_same) return
   allocate(x(na), y(nb))
   open(newunit=unit, file=a, access='stream', form='unformatted', status='old', action='read')
   read(unit) x
   close(unit)
   open(newunit=unit, file=b, access='stream', form='unformatted', status='old', action='read')
   read(unit) y
   close(unit)
   is_same = all(x == y)
   endfunction is_same_file

   subroutine compare_files(n)
   !< Compare the file of all the processes with those of each: the same datasets, the same bits.
   integer(I4P), intent(in)   :: n         !< The processes.
   type(hdf5_file)            :: one       !< The file of all.
   type(hdf5_file)            :: each      !< The file of one.
   type(hdf5_file_object)     :: a, b      !< The same, for the values: a file is open once at a time.
   type(hdf5_error)           :: failure   !< The error.
   character(:), allocatable  :: list(:)   !< Datasets of the file of one.
   character(16), allocatable :: kinds(:)  !< Their kinds.
   integer(I8P), allocatable  :: nd(:)     !< Dimensions of a dataset.
   integer(I8P), allocatable  :: nd1(:)    !< Dimensions of it in the file of all.
   character(64)              :: filename  !< Name of a file.
   integer(I4P)               :: total     !< Datasets of the file of all.
   integer(I4P)               :: found     !< Datasets compared.
   integer(I4P)               :: p, d      !< Counter.

   call one%open(BASE//'-shared.h5', failure)
   call require(.not.failure%failed(), 'open the file of all: '//trim(failure%message))
   call one%names('/', list, failure)
   total = size(list, kind=I4P)
   call one%close(failure)
   found = 0_I4P
   do p = 0_I4P, n - 1_I4P
      write(filename, '(A,I0,A)') BASE//'-each-', p, '.h5'
      call one%open(BASE//'-shared.h5', failure)
      call each%open(trim(filename), failure)
      call require(.not.failure%failed(), 'open '//trim(filename))
      call each%names('/', list, failure)
      if (allocated(kinds)) deallocate(kinds)
      allocate(kinds(size(list)))
      do d = 1_I4P, size(list, kind=I4P)
         kinds(d) = each%kind_of(trim(list(d)), failure)
         call require(kinds(d) == one%kind_of(trim(list(d)), failure), trim(list(d))//': its kind')
         call each%dims(trim(list(d)), nd, failure)
         call one%dims(trim(list(d)), nd1, failure)
         call require(.not.failure%failed(), trim(list(d))//' is in the file of all')
         call require(size(nd) == size(nd1), trim(list(d))//': its rank')
         if (size(nd) == size(nd1)) call require(all(nd == nd1), trim(list(d))//': its dimensions')
      enddo
      call each%close(failure)
      call one%close(failure)
      call a%open_file(filename=trim(filename))
      call b%open_file(filename=BASE//'-shared.h5')
      do d = 1_I4P, size(list, kind=I4P)
         call a%get_dataset_dims(dset_name=trim(list(d)), nd=nd)
         call require(is_equal(a, b, trim(list(d)), product(nd), trim(kinds(d))), trim(list(d))//': its bits')
         found = found + 1_I4P
      enddo
      call a%close_file
      call b%close_file
   enddo
   call require(found == total, 'the file of all has no other datasets')
   call require(found > 0_I4P, 'there are datasets')
   endsubroutine compare_files

   function is_equal(a, b, name, n, kind_)
   !< Return true if a dataset has the same bits in the file of a process and in that of all.
   type(hdf5_file_object), intent(inout) :: a  !< File of the process.
   type(hdf5_file_object), intent(inout) :: b  !< File of all.
   character(*), intent(in)  :: name           !< The dataset.
   integer(I8P), intent(in)  :: n              !< Its elements.
   character(*), intent(in)  :: kind_          !< Its kind.
   logical                   :: is_equal       !< The bits are the same.
   real(R8P),    allocatable :: r8a(:), r8b(:) !< Elements.
   real(R4P),    allocatable :: r4a(:), r4b(:) !< Elements.
   integer(I8P), allocatable :: i8a(:), i8b(:) !< Elements.
   integer(I4P), allocatable :: i4a(:), i4b(:) !< Elements.
   integer(I2P), allocatable :: i2a(:), i2b(:) !< Elements.
   integer(I1P), allocatable :: i1a(:), i1b(:) !< Elements.

   is_equal = .false.
   select case(kind_)
   case('R8P')
      allocate(r8a(n), r8b(n))
      call a%load_dataset(dset_name=name, nd=[n], dset=r8a)
      call b%load_dataset(dset_name=name, nd=[n], dset=r8b)
      is_equal = all(transfer(r8a, [0_I8P]) == transfer(r8b, [0_I8P]))
   case('R4P')
      allocate(r4a(n), r4b(n))
      call a%load_dataset(dset_name=name, nd=[n], dset=r4a)
      call b%load_dataset(dset_name=name, nd=[n], dset=r4b)
      is_equal = all(transfer(r4a, [0_I4P]) == transfer(r4b, [0_I4P]))
   case('I8P')
      allocate(i8a(n), i8b(n))
      call a%load_dataset(dset_name=name, nd=[n], dset=i8a)
      call b%load_dataset(dset_name=name, nd=[n], dset=i8b)
      is_equal = all(i8a == i8b)
   case('I4P')
      allocate(i4a(n), i4b(n))
      call a%load_dataset(dset_name=name, nd=[n], dset=i4a)
      call b%load_dataset(dset_name=name, nd=[n], dset=i4b)
      is_equal = all(i4a == i4b)
   case('I2P')
      allocate(i2a(n), i2b(n))
      call a%load_dataset(dset_name=name, nd=[n], dset=i2a)
      call b%load_dataset(dset_name=name, nd=[n], dset=i2b)
      is_equal = all(i2a == i2b)
   case('I1P')
      allocate(i1a(n), i1b(n))
      call a%load_dataset(dset_name=name, nd=[n], dset=i1a)
      call b%load_dataset(dset_name=name, nd=[n], dset=i1b)
      is_equal = all(i1a == i1b)
   endselect
   endfunction is_equal

   subroutine open_bad
   !< Create the file that the errors spoil, with a block for each process.
   character(8) :: name(1) !< Name of my block.

   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', filename_xdmf=BASE//'-bad.xdmf', shared=.true., &
                       act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call check(MOTION_OK, 'a good file after a bad one')
   name(1) = name_of(rank + 1_I4P)
   call xh5f%declare_blocks(block_name=name, block_type=[XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR], &
                            nijk=reshape([2_I8P, 2_I8P, 2_I8P], [3,1]), error=error)
   call check(MOTION_OK, 'one block for each process')
   call require(all(xh5f%blocks%level == -1_I4P) .and. all(xh5f%blocks%ghosts == -1_I4P) .and. &
                all(xh5f%blocks%origin /= xh5f%blocks%origin) .and. all(xh5f%blocks%spacing /= xh5f%blocks%spacing), &
                'what is not given in the table')
   endsubroutine open_bad

   subroutine close_bad(code, what)
   !< Close a file that cannot be finished: every process has the error, and it is not an HDF5 file.
   integer(I4P), intent(in) :: code !< The code expected by this process: `MOTION_OK` if the file is a good one all the same.
   character(*), intent(in) :: what !< What went wrong.

   call xh5f%close_file(error=error)
   call check(code, 'close the file after '//what)
   if (code == MOTION_OK) return
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', error=error)
   call require(error%failed(), 'the file is not a good one after '//what)
   endsubroutine close_bad

   subroutine test_errors
   !< Errors of one process, or of all: all have them.
   type(hdf5_file_object) :: h5       !< An HDF5 file.
   real(R8P)              :: q(2,2,2) !< A field.
   character(64)          :: filename !< Name of a file.

   q = 1._R8P
   ! opening
   write(filename, '(A,I0,A)') BASE//'-bad-', rank, '.h5'
   call xh5f%open_file(filename_hdf5=trim(filename), shared=.true., act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call check(merge(MOTION_ERROR_ARGUMENT, MOTION_OK, np > 1_I4P), 'a name for each process')
   if (np == 1_I4P) call xh5f%close_file(error=error)
   call xh5f%open_file(filename_hdf5='no_such_directory/a.h5', shared=.true., act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, &
                       error=error)
   call check(MOTION_ERROR_OPEN, 'a missing directory')
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', filename_xdmf='no_such_directory/a.xdmf', shared=.true., &
                       act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call check(MOTION_ERROR_OPEN, 'the XDMF file in a missing directory')
   call xh5f%open_file(filename_hdf5=BASE//'-shared.h5', shared=.true., act=FILE_PARAMETERS%FILE_ACTION_NEWFILE, error=error)
   call check(MOTION_ERROR_EXISTS, 'a new file that exists')
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', shared=.true., act='sometimes', error=error)
   call check(MOTION_ERROR_ARGUMENT, 'an unknown action')
   ! declaring
   call h5%open_file(filename=trim(filename), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call h5%declare_dataset(dset_name='a', dset_kind='R8P', nd=[1_I8P], owner=0_I4P, error=error)
   call check(MOTION_ERROR_STATE, 'a dataset declared in the file of one process')
   call h5%close_file(error=error)
   call h5%open_file(filename=trim(filename), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, align=4096_I4P, error=error)
   call check(MOTION_ERROR_ARGUMENT, 'the options of the file system for the file of one process')
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', shared=.true., act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, &
                       align=-1_I4P, error=error)
   call check(MOTION_ERROR_ARGUMENT, 'a negative alignment')
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', shared=.true., act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call xh5f%declare_field(field_name='q', field_kind='R8P', error=error)
   call check(MOTION_ERROR_STATE, 'a field before the blocks')
   call xh5f%declare_blocks(block_name=[name_of(rank + 1_I4P)], nijk=reshape([2_I8P, 2_I8P, 2_I8P], [3,1]), &
                            block_type=[merge('round      ', 'curvilinear', rank == np - 1_I4P)], error=error)
   call check(MOTION_ERROR_ARGUMENT, 'a block of an unknown type on the last process')
   call xh5f%declare_blocks(block_name=[name_of(rank + 1_I4P)], nijk=reshape([2_I8P, 2_I8P, 2_I8P, 2_I8P, 2_I8P, 2_I8P], [3,2]), &
                            block_type=['curvilinear'], error=error)
   call check(MOTION_ERROR_ARGUMENT, 'arrays of different sizes')
   call xh5f%close_file(error=error)
   call check(MOTION_OK, 'close the file with nothing in it')
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', shared=.true., act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call xh5f%declare_blocks(block_name=['a', 'a'], nijk=reshape([2_I8P, 2_I8P, 2_I8P, 2_I8P, 2_I8P, 2_I8P], [3,2]), &
                            block_type=['curvilinear', 'curvilinear'], error=error)
   call check(MOTION_ERROR_EXISTS, 'two blocks of the same name')
   call xh5f%close_file(error=error)
   call open_bad
   call xh5f%declare_blocks(block_name=[name_of(rank + 1_I4P)], nijk=reshape([2_I8P, 2_I8P, 2_I8P], [3,1]), &
                            block_type=['curvilinear'], error=error)
   call check(MOTION_ERROR_STATE, 'the blocks declared twice')
   call xh5f%declare_field(field_name='q', field_kind='R16P', error=error)
   call check(MOTION_ERROR_ARGUMENT, 'a field of an unknown kind')
   call xh5f%declare_field(field_name='q', field_kind='R8P', field_center='Edge', error=error)
   call check(MOTION_ERROR_ARGUMENT, 'a field of another center')
   call xh5f%declare_field(field_name='q', field_kind='R8P', error=error)
   call check(MOTION_OK, 'a field declared after some errors')
   ! saving: the process that has the error gives the file up, also if it is alone, and has a code of its own when it closes it
   call xh5f%save_block_field(xdmf_field_name='q', nd=[2_I8P, 2_I8P, 2_I8P], field=q, &
                              hdf5_field_name=trim(name_of(rank + 1_I4P))//'-q', error=error)
   call check(MOTION_OK, 'the field saved')
   call xh5f%load_block_field(nd=[2_I8P, 2_I8P, 2_I8P], field=q, hdf5_field_name=trim(name_of(rank + 1_I4P))//'-q', error=error)
   call check(MOTION_ERROR_STATE, 'a field read back before the file is closed')
   call require(.not.xh5f%hdf5%does_dataset_exist(dset_name=trim(name_of(rank + 1_I4P))//'-q', error=error), &
               'no answer before the file is closed')
   call check(MOTION_ERROR_STATE, 'a dataset asked for before the file is closed')
   if (rank == np - 1_I4P) then
      call xh5f%save_block_field(xdmf_field_name='r', nd=[2_I8P, 2_I8P, 2_I8P], field=q, error=error)
      call check(merge(MOTION_ERROR_STATE, MOTION_OK, np > 1_I4P), 'a field that is not declared')
   endif
   call close_bad(merge(merge(MOTION_ERROR_STATE, MOTION_ERROR_IO, rank == np - 1_I4P), MOTION_OK, np > 1_I4P), &
                  'a field that is not declared')
   call open_bad
   call xh5f%declare_field(field_name='q', field_kind='R8P', error=error)
   if (rank == 0_I4P) then
      call xh5f%save_block_field(xdmf_field_name='q', nd=[2_I8P, 2_I8P, 1_I8P], field=q(:,:,1:1), &
                                 hdf5_field_name='block_1-q', error=error)
      call check(MOTION_ERROR_SHAPE, 'a field of another shape')
   endif
   call close_bad(merge(MOTION_ERROR_STATE, MOTION_ERROR_IO, rank == 0_I4P), 'a field of another shape')
   ! errors that MOTIOn finds itself, before HDFor
   call open_bad
   call xh5f%declare_field(field_name='q', field_kind='R8P', error=error)
   if (rank == 0_I4P) then
      call xh5f%save_block_field(xdmf_field_name='q', nd=[2_I8P, 2_I8P, 2_I8P], field=q(:,:,1:1), hdf5_field_name='block_1-q', &
                                 error=error)
      call check(MOTION_ERROR_SHAPE, 'an array smaller than its dataset')
   endif
   call close_bad(merge(MOTION_ERROR_STATE, MOTION_ERROR_IO, rank == 0_I4P), 'an array smaller than its dataset')
   call open_bad
   if (rank == np - 1_I4P) then
      call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR, block_name=trim(name_of(np)), &
                           nijk=[2_I8P, 2_I8P, 2_I8P], error=error)
      call check(MOTION_ERROR_ARGUMENT, 'a block without its nodes')
   endif
   call close_bad(merge(MOTION_ERROR_STATE, MOTION_ERROR_IO, rank == np - 1_I4P), 'a block without its nodes')
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., error=error)
   if (rank == 0_I4P) call xh5f%open_block(block_type='round', error=error)
   call close_bad(merge(MOTION_ERROR_STATE, MOTION_ERROR_IO, rank == 0_I4P), &
                  'a block of an unknown type, without an XDMF file')
   call open_bad
   call xh5f%declare_field(field_name=merge('q', 'r', rank == 0_I4P), field_kind='R8P', error=error)
   call check(MOTION_OK, 'a field, another on the first process')
   call close_bad(merge(MOTION_ERROR_STATE, MOTION_OK, np > 1_I4P), 'fields that are not the same')
   endsubroutine test_errors

   subroutine test_full_disk(directory)
   !< The last process writes more than the disk holds: every process has the error when the file is closed, at the latest.
   character(*), intent(in) :: directory       !< A directory on a small disk.
   real(R8P), allocatable   :: p(:,:,:)        !< A field that does not fit.
   integer(I8P), parameter  :: n = 200_I8P     !< Cells of a block in a direction.
   integer(I4P)             :: nb              !< My blocks.
   integer(I4P)             :: b               !< Counter.
   logical                  :: has_failed      !< The save has failed here.

   nb = merge(1_I4P, 0_I4P, rank == np - 1_I4P)
   has_failed = .false.
   call xh5f%open_file(filename_hdf5=directory//'/full-shared.h5', filename_xdmf=directory//'/full-shared.xdmf', shared=.true., &
                       act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call check(MOTION_OK, 'files on a small disk')
   call xh5f%declare_blocks(block_name=[('b', b=1_I4P, nb)], nijk=reshape([(n, b=1_I4P, 3_I4P * nb)], [3_I4P, nb]), &
                            block_type=[(XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, b=1_I4P, nb)], error=error)
   call check(MOTION_OK, 'a block of the last process alone')
   call xh5f%declare_field(field_name='large', field_kind='R8P', error=error)
   if (nb == 1_I4P) then
      allocate(p(n,n,n))
      p = 1._R8P
      call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name='b', nijk=[n, n, n], &
                           emin=[0._R8P, 0._R8P, 0._R8P], dxyz=[1._R8P, 1._R8P, 1._R8P], error=error)
      call xh5f%save_block_field(xdmf_field_name='large', nd=[n, n, n], field=p, error=error)
      has_failed = error%failed()
      call xh5f%close_block(error=error)
   endif
   call xh5f%close_file(error=error)
   call check(merge(MOTION_ERROR_STATE, MOTION_ERROR_IO, has_failed), 'a full disk')
   endsubroutine test_full_disk

   subroutine test_large(directory)
   !< Write and read back 18 blocks of 256 MiB.
   character(*), intent(in)  :: directory             !< A directory with 5 GB free.
   integer(I8P), parameter   :: n(3) = [512_I8P, 256_I8P, 256_I8P] !< Cells of a block.
   integer(I4P), parameter   :: NB = 18_I4P           !< Blocks.
   character(8), allocatable :: names(:)              !< Names of my blocks.
   character(17), allocatable :: types(:)             !< Their types.
   integer(I8P), allocatable :: nijk(:,:)             !< Their cells.
   real(R8P), allocatable    :: p(:,:,:)              !< A field.
   character(:), allocatable :: filename              !< Name of the file.
   integer(I8P)              :: bytes                 !< Its size.
   integer(I8P)              :: wrong                 !< Values that are not right.
   integer(I8P)              :: i, j, k               !< Counter.
   integer(I4P)              :: g, b, mine, step      !< Counter.

   filename = directory//'/'//BASE//'-large.h5'
   mine = count([(mod(g, np) == rank, g=1_I4P, NB)], kind=I4P)
   allocate(names(mine), types(mine), nijk(3,mine), p(n(1),n(2),n(3)))
   b = 0_I4P
   do g = 1_I4P, NB
      if (mod(g, np) /= rank) cycle
      b = b + 1_I4P
      names(b) = name_of(g)
      types(b) = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM
      nijk(:,b) = n
   enddo
   call xh5f%open_file(filename_hdf5=filename, filename_xdmf=directory//'/'//BASE//'-large.xdmf', shared=.true., &
                       act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call check(MOTION_OK, 'create a large file')
   call xh5f%declare_blocks(block_name=names, block_type=types, nijk=nijk, error=error)
   call xh5f%declare_field(field_name='p', field_kind='R8P', error=error)
   do step = 1_I4P, 2_I4P ! write, then read
      if (step == 2_I4P) call xh5f%open_file(filename_hdf5=filename, error=error)
      call check(MOTION_OK, 'the large file')
      do g = 1_I4P, NB
         if (mod(g, np) /= rank) cycle
         if (step == 1_I4P) then
            do k = 1_I8P, n(3)
               do j = 1_I8P, n(2)
                  do i = 1_I8P, n(1)
                     p(i,j,k) = real(i + n(1) * (j - 1_I8P + n(2) * (k - 1_I8P + n(3) * g)), R8P)
                  enddo
               enddo
            enddo
            call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name=name_of(g), nijk=n, &
                                 emin=[0._R8P, 0._R8P, real(g, R8P)], dxyz=[1._R8P, 1._R8P, 1._R8P], error=error)
            call xh5f%save_block_field(xdmf_field_name='p', nd=n, field=p, error=error)
            call check(MOTION_OK, 'save a large block')
            call xh5f%close_block(error=error)
         else
            p = 0._R8P
            call xh5f%load_block_field(nd=n, field=p, hdf5_field_name=trim(name_of(g))//'-p', error=error)
            call check(MOTION_OK, 'load a large block')
            wrong = 0_I8P
            do k = 1_I8P, n(3)
               do j = 1_I8P, n(2)
                  do i = 1_I8P, n(1)
                     if (p(i,j,k) /= real(i + n(1) * (j - 1_I8P + n(2) * (k - 1_I8P + n(3) * g)), R8P)) wrong = wrong + 1_I8P
                  enddo
               enddo
            enddo
            call require(wrong == 0_I8P, 'the values of a large block')
         endif
      enddo
      call xh5f%close_file(error=error)
      call check(MOTION_OK, 'close the large file')
      call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   enddo
   inquire(file=filename, size=bytes)
   call require(bytes > 4294967296_I8P, 'the file is above 4 GB')
   endsubroutine test_large
#endif
endprogram motion_shared_file_mpi_test
