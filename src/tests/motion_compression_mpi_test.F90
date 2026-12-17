!< MOTIOn test: compressed fields, in a file for each process and in one for all.
program motion_compression_mpi_test
!< MOTIOn test: compressed fields, in a file for each process and in one for all.
!<
!< The same blocks are written without compression and with it. Every field and node read back must have the same bits, the XDMF
!< files must be the same but for the names, and the compressed files must be smaller. Some processes have no blocks.
!<
!< Built without the macro MOTION_SHARED_FILE, the file written by all the processes is not tried.
use motion
use mpi
use penf, only : I1P, I2P, I4P, I8P, R4P, R8P
implicit none
character(*), parameter :: BASE = 'motion_compression_mpi_test' !< Base of the names of the files.
integer(I4P), parameter :: BLOCKS_OF(0:6) = [3_I4P, 2_I4P, 0_I4P, 1_I4P, 3_I4P, 0_I4P, 2_I4P] !< Blocks of each process.
integer(I8P), parameter :: N(3) = [40_I8P, 33_I8P, 20_I8P] !< Cells of a block: more than a chunk.
type(xh5f_file_object)  :: xh5f       !< An XH5F file.
type(hdf5_file_object)  :: h5         !< An HDF5 file.
type(motion_error)      :: error      !< The error.
integer(I4P)            :: rank       !< Rank of the process.
integer(I4P)            :: np         !< Number of processes.
integer(I4P)            :: failed     !< Checks failed.
integer(I4P)            :: all_failed !< Checks failed by all the processes.
integer(I4P)            :: ierr       !< MPI status.
integer(I4P)            :: level      !< Level of compression.

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
call MPI_COMM_SIZE(MPI_COMM_WORLD, np, ierr)
failed = 0_I4P
call write_file('plain', .false.)
do level = 0_I4P, 9_I4P, 3_I4P
   call write_file('level'//char(48_I4P + level), .false., level)
   call read_file('level'//char(48_I4P + level), .false.)
   call compare_xdmf('plain', 'level'//char(48_I4P + level))
enddo
call compare_sizes('plain', 'level0', .false., 1._R8P, 1._R8P)
call compare_sizes('plain', 'level6', .false., 0._R8P, 0.6_R8P)
call test_small
call test_errors
#ifdef MOTION_SHARED_FILE
call write_file('shared', .true.)
call write_file('shared6', .true., 6_I4P)
call read_file('shared6', .true.)
call compare_xdmf('shared', 'shared6')
call compare_sizes('shared', 'shared6', .true., 0._R8P, 0.6_R8P)
call test_errors_shared
#endif
call MPI_ALLREDUCE(failed, all_failed, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
if (rank == 0_I4P .and. all_failed == 0_I4P) print '(A)', 'compressed fields: passed'
call MPI_FINALIZE(ierr)
if (all_failed > 0_I4P) error stop 'motion_compression_mpi_test: failed'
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

   function name_of(g) result(name)
   !< Return the name of a block.
   integer(I4P), intent(in) :: g    !< The block, from 1.
   character(8)             :: name !< Its name.

   write(name, '(A,I0)') 'block_', g
   endfunction name_of

   function name_of_file(what, is_shared) result(filename)
   !< Return the name of the HDF5 file of this process, or of all.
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
   !< Return the type of a block: the three of them in turn.
   integer(I4P), intent(in) :: g          !< The block, from 1.
   character(17)            :: block_type !< Its type.

   select case(mod(g, 3_I4P))
   case(1)
      block_type = XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR
   case(2)
      block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM
   case default
      block_type = XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN
   endselect
   endfunction type_of

   pure subroutine set_field(g, p)
   !< Set a field, smooth as those of a simulation, and some values that are hard to keep: -0 and one that is not normal.
   integer(I4P), intent(in)  :: g          !< The block, from 1.
   real(R8P),    intent(out) :: p(:,:,:,:) !< The field [components,cells].
   integer(I8P)              :: c, i, j, k !< Counter.

   do k = 1_I8P, size(p, dim=4, kind=I8P)
      do j = 1_I8P, size(p, dim=3, kind=I8P)
         do i = 1_I8P, size(p, dim=2, kind=I8P)
            do c = 1_I8P, size(p, dim=1, kind=I8P)
               p(c,i,j,k) = merge(1._R8P, 0.125_R8P, i + c < 20_I8P) * real(g, R8P) + 0.25_R8P * real(mod(j, 4_I8P) + k, R8P)
            enddo
         enddo
      enddo
   enddo
   p(1,1,1,1) = -0._R8P
   p(1,2,1,1) = tiny(1._R8P) / 8._R8P
   endsubroutine set_field

   subroutine write_file(what, is_shared, compression)
   !< Write the blocks of this process.
   character(*), intent(in)           :: what            !< What the file is.
   logical,      intent(in)           :: is_shared       !< One file for all the processes.
   integer(I4P), intent(in), optional :: compression     !< Level of compression.
   character(8),  allocatable         :: names(:)        !< Names of my blocks.
   character(17), allocatable         :: types(:)        !< Their types.
   integer(I8P),  allocatable         :: nijk(:,:)       !< Their cells.
   real(R8P),     allocatable         :: nodes(:,:,:,:)  !< Nodes of a block.
   real(R8P),     allocatable         :: u(:,:,:,:)      !< A field.
   real(R8P),     allocatable         :: p(:,:,:)        !< A field with ghost layers.
   integer(I4P)                       :: first, nb, b, g !< Blocks before mine, mine, counter, a block.
   integer(I8P)                       :: i               !< Counter.

   first = sum([(BLOCKS_OF(mod(g, 7_I4P)), g=0_I4P, rank - 1_I4P)])
   nb = BLOCKS_OF(mod(rank, 7_I4P))
   allocate(names(nb), types(nb), nijk(3,nb), nodes(3,N(1)+1,N(2)+1,N(3)+1), u(3,N(1),N(2),N(3)), p(0:N(1)+1,0:N(2)+1,0:N(3)+1))
   do b = 1_I4P, nb
      names(b) = name_of(first+b)
      types(b) = type_of(first+b)
      nijk(:,b) = N
   enddo
   call xh5f%open_file(filename_hdf5=name_of_file(what, is_shared), filename_xdmf=BASE//'-'//what//'.xdmf', &
                       act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=is_shared, compression=compression, error=error)
   call check(MOTION_OK, what//': open the file')
   call xh5f%set_metadata(time_iteration=1_I8P, error=error)
   call xh5f%declare_blocks(block_name=names, block_type=types, nijk=nijk, error=error)
   call xh5f%declare_field(field_name='p', field_kind='R8P', error=error)
   call xh5f%declare_field(field_name='u', field_kind='R8P', components=3_I8P, error=error)
   call xh5f%declare_field(field_name='r4', field_kind='R4P', error=error)
   call xh5f%declare_field(field_name='i8', field_kind='I8P', error=error)
   call xh5f%declare_field(field_name='i4', field_kind='I4P', error=error)
   call xh5f%declare_field(field_name='i2', field_kind='I2P', error=error)
   call xh5f%declare_field(field_name='i1', field_kind='I1P', error=error)
   call xh5f%declare_field(field_name='time', field_kind='R8P', field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID, error=error)
   call check(MOTION_OK, what//': declare the fields')
   call xh5f%open_grid(grid_name='blocks', grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC, error=error)
   do b = 1_I4P, nb
      g = first + b
      call set_field(g, nodes)
      call xh5f%open_block(block_type=trim(types(b)), block_name=trim(names(b)), nijk=N, emin=[0._R8P, 1._R8P, 2._R8P], &
                           dxyz=[1._R8P, 1._R8P, 1._R8P], x=[(real(i, R8P), i=0_I8P, N(1))], y=[(real(i, R8P), i=0_I8P, N(2))], &
                           z=[(real(i, R8P), i=0_I8P, N(3))], nodes=nodes, time=0.5_R8P, error=error)
      call check(MOTION_OK, what//': open a block')
      call set_field(g, u)
      p = -777._R8P
      p(1:N(1),1:N(2),1:N(3)) = u(1,:,:,:)
      call xh5f%save_block_field(xdmf_field_name='p', nd=N, field=p(1:N(1),1:N(2),1:N(3)), &
                                 hdf5_field_name=trim(names(b))//'-p', error=error)
      call check(MOTION_OK, what//': save p')
      call xh5f%save_block_field(xdmf_field_name='u', nd=[3_I8P, N], field=u, hdf5_field_name=trim(names(b))//'-u', error=error)
      call check(MOTION_OK, what//': save u')
      call xh5f%save_block_field(xdmf_field_name='r4', nd=N, field=real(u(2,:,:,:), R4P), &
                                 hdf5_field_name=trim(names(b))//'-r4', error=error)
      call check(MOTION_OK, what//': save r4')
      call xh5f%save_block_field(xdmf_field_name='i8', nd=N, field=int(u(1,:,:,:), I8P), &
                                 hdf5_field_name=trim(names(b))//'-i8', error=error)
      call check(MOTION_OK, what//': save i8')
      call xh5f%save_block_field(xdmf_field_name='i4', nd=N, field=int(u(1,:,:,:), I4P), &
                                 hdf5_field_name=trim(names(b))//'-i4', error=error)
      call check(MOTION_OK, what//': save i4')
      call xh5f%save_block_field(xdmf_field_name='i2', nd=N, field=int(u(1,:,:,:), I2P), &
                                 hdf5_field_name=trim(names(b))//'-i2', error=error)
      call check(MOTION_OK, what//': save i2')
      call xh5f%save_block_field(xdmf_field_name='i1', nd=N, field=int(u(1,:,:,:), I1P), &
                                 hdf5_field_name=trim(names(b))//'-i1', error=error)
      call check(MOTION_OK, what//': save i1')
      call xh5f%save_block_field(xdmf_field_name='time', field=0.5_R8P, hdf5_field_name=trim(names(b))//'-time', &
                                 field_center=XDMF_PARAMETERS%XDMF_ATTR_CENTER_GRID, error=error)
      call check(MOTION_OK, what//': save the time')
      call xh5f%close_block(error=error)
   enddo
   call xh5f%close_grid(grid_type=XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC, error=error)
   call xh5f%close_file(error=error)
   call check(MOTION_OK, what//': close the file')
   call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   endsubroutine write_file

   subroutine read_file(what, is_shared)
   !< Read back the blocks of this process, from the file of all those of every process: the bits must be those written.
   character(*), intent(in)   :: what           !< What the file is.
   logical,      intent(in)   :: is_shared      !< One file for all the processes.
   real(R8P),    allocatable  :: nodes(:,:,:,:) !< Nodes of a block.
   real(R8P),    allocatable  :: u(:,:,:,:)     !< A field.
   real(R8P),    allocatable  :: v(:,:,:,:)     !< A field read.
   real(R8P),    allocatable  :: p(:,:,:)       !< A field read in the middle of a larger array.
   real(R4P),    allocatable  :: r4(:,:,:)      !< A field read.
   integer(I8P), allocatable  :: i8(:,:,:)      !< A field read.
   integer(I4P), allocatable  :: i4(:,:,:)      !< A field read.
   integer(I2P), allocatable  :: i2(:,:,:)      !< A field read.
   integer(I1P), allocatable  :: i1(:,:,:)      !< A field read.
   character(:), allocatable  :: name           !< Name of a block.
   integer(I4P)               :: first, last, g !< Blocks to read, a block.

   first = sum([(BLOCKS_OF(mod(g, 7_I4P)), g=0_I4P, rank - 1_I4P)]) + 1_I4P
   last = first - 1_I4P + BLOCKS_OF(mod(rank, 7_I4P))
   if (is_shared) then
      first = 1_I4P
      last = sum([(BLOCKS_OF(mod(g, 7_I4P)), g=0_I4P, np - 1_I4P)])
   endif
   allocate(u(3,N(1),N(2),N(3)), v(3,N(1),N(2),N(3)), p(0:N(1)+1,0:N(2)+1,0:N(3)+1), r4(N(1),N(2),N(3)), i8(N(1),N(2),N(3)), &
            i4(N(1),N(2),N(3)), i2(N(1),N(2),N(3)), i1(N(1),N(2),N(3)))
   call h5%open_file(filename=name_of_file(what, is_shared), error=error)
   call check(MOTION_OK, what//': open the file to read it')
   do g = first, last
      name = trim(name_of(g))
      call set_field(g, u)
      p = -777._R8P
      call h5%load_dataset(dset_name=name//'-p', nd=N, dset=p(1:N(1),1:N(2),1:N(3)), error=error)
      call check(MOTION_OK, what//': read p')
      call require(same(reshape(p(1:N(1),1:N(2),1:N(3)), [product(N)]), reshape(u(1,:,:,:), [product(N)])), what//': p')
      call require(count(p == -777._R8P) == size(p) - product(N), what//': around p')
      call h5%load_dataset(dset_name=name//'-u', nd=[3_I8P, N], dset=v, error=error)
      call check(MOTION_OK, what//': read u')
      call require(same(reshape(v, [3_I8P*product(N)]), reshape(u, [3_I8P*product(N)])), what//': u')
      call h5%load_dataset(dset_name=name//'-r4', nd=N, dset=r4, error=error)
      call require(all(r4 == real(u(2,:,:,:), R4P)), what//': r4')
      call h5%load_dataset(dset_name=name//'-i8', nd=N, dset=i8, error=error)
      call require(all(i8 == int(u(1,:,:,:), I8P)), what//': i8')
      call h5%load_dataset(dset_name=name//'-i4', nd=N, dset=i4, error=error)
      call require(all(i4 == int(u(1,:,:,:), I4P)), what//': i4')
      call h5%load_dataset(dset_name=name//'-i2', nd=N, dset=i2, error=error)
      call require(all(i2 == int(u(1,:,:,:), I2P)), what//': i2')
      call h5%load_dataset(dset_name=name//'-i1', nd=N, dset=i1, error=error)
      call require(all(i1 == int(u(1,:,:,:), I1P)), what//': i1')
      call check(MOTION_OK, what//': read i1')
      if (trim(type_of(g)) == XH5F_PARAMETERS%XH5F_BLOCK_CURVILINEAR) then
         allocate(nodes(3,N(1)+1,N(2)+1,N(3)+1))
         if (allocated(v)) deallocate(v)
         allocate(v(3,N(1)+1,N(2)+1,N(3)+1))
         call set_field(g, v)
         call h5%load_dataset(dset_name=name//'-nodes', nd=[3_I8P, N+1_I8P], dset=nodes, error=error)
         call check(MOTION_OK, what//': read the nodes')
         call require(same(reshape(nodes, [size(nodes, kind=I8P)]), reshape(v, [size(v, kind=I8P)])), what//': nodes')
         deallocate(nodes, v)
         allocate(v(3,N(1),N(2),N(3)))
      endif
   enddo
   call h5%close_file(error=error)
   endsubroutine read_file

   pure function same(a, b)
   !< Return true if two lists of reals have the same bits.
   real(R8P), intent(in) :: a(:) !< Reals.
   real(R8P), intent(in) :: b(:) !< Reals.
   logical               :: same !< They are the same.

   same = all(transfer(a, [0_I8P]) == transfer(b, [0_I8P]))
   endfunction same

   ! the files
   subroutine compare_sizes(plain, packed, is_shared, least, most)
   !< Check the size of a file against that of another.
   character(*), intent(in) :: plain, packed  !< The files.
   logical,      intent(in) :: is_shared      !< They are of all the processes.
   real(R8P),    intent(in) :: least, most    !< Limits of the ratio, if this process has blocks.
   integer(I8P)             :: a, b           !< The sizes.

   if (.not.is_shared .and. BLOCKS_OF(mod(rank, 7_I4P)) == 0_I4P) return
   inquire(file=name_of_file(plain, is_shared), size=a)
   inquire(file=name_of_file(packed, is_shared), size=b)
   call require(real(b, R8P) >= least * a .and. real(b, R8P) <= most * a, packed//': the size of the file')
   endsubroutine compare_sizes

   subroutine compare_xdmf(a, b)
   !< Check that two XDMF files are the same, but for the names of the HDF5 files.
   character(*), intent(in) :: a, b         !< What the files are.
   character(1024)          :: line_a, line_b !< Lines.
   integer(I4P)             :: ua, ub       !< Units.
   integer(I4P)             :: ia, ib, i    !< Status, a place.

   if (rank /= 0_I4P) return
   open(newunit=ua, file=BASE//'-'//a//'.xdmf', status='old', action='read')
   open(newunit=ub, file=BASE//'-'//b//'.xdmf', status='old', action='read')
   do
      read(ua, '(A)', iostat=ia) line_a
      read(ub, '(A)', iostat=ib) line_b
      call require((ia == 0_I4P) .eqv. (ib == 0_I4P), b//': the length of the XDMF file')
      if (ia /= 0_I4P .or. ib /= 0_I4P) exit
      i = index(line_b, BASE//'-'//b)
      if (i > 0_I4P) line_b = line_b(1:i-1)//BASE//'-'//a//line_b(i+len(BASE//'-'//b):)
      call require(line_a == line_b, b//': the XDMF file')
   enddo
   close(ua)
   close(ub)
   endsubroutine compare_xdmf

   ! the other cases
   subroutine test_small
   !< A dataset so small that it would not pay is written as without compression: the files are the same.
   integer(I4P)  :: file, unit !< Counter, a unit.
   integer(I8P)  :: sizes(2)   !< Sizes of the files.
   character(6)  :: names(2)   !< What the files are.

   names = ['small0', 'small9']
   do file = 1_I4P, 2_I4P
      call h5%open_file(filename=name_of_file(names(file), .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, &
                        compression=9_I4P * (file - 1_I4P), error=error)
      call h5%save_dataset(dset_name='three', nd=3_I8P, dset=[1._R8P, 1._R8P, 1._R8P], error=error)
      call h5%save_dataset(dset_name='number', dset=1_I4P, error=error)
      call check(MOTION_OK, 'save small datasets')
      call h5%close_file(error=error)
      call check(MOTION_OK, 'close the file of small datasets')
      open(newunit=unit, file=name_of_file(names(file), .false.), status='old', action='read')
      inquire(unit, size=sizes(file))
      close(unit)
   enddo
   call require(sizes(1) == sizes(2), 'small datasets are not compressed')
   endsubroutine test_small

   subroutine test_errors
   !< Levels that are none.

   call h5%open_file(filename=name_of_file('bad', .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, compression=10_I4P, &
                     error=error)
   call check(MOTION_ERROR_ARGUMENT, 'level 10')
   call xh5f%open_file(filename_hdf5=name_of_file('bad', .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, &
                       compression=-1_I4P, error=error)
   call check(MOTION_ERROR_ARGUMENT, 'level -1')
   ! the level of a file is not that of the next
   call h5%open_file(filename=name_of_file('next', .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, compression=9_I4P, &
                     error=error)
   call h5%close_file(error=error)
   call h5%open_file(filename=name_of_file('next', .false.), act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, error=error)
   call h5%save_dataset(dset_name='zeros', nd=10000_I8P, dset=spread(0._R8P, 1, 10000), error=error)
   call h5%close_file(error=error)
   call check(MOTION_OK, 'a file without compression after one with it')
   call compare_next
   endsubroutine test_errors

   subroutine compare_next
   !< Check that the file without compression has all its bytes.
   integer(I8P) :: bytes !< Its size.

   inquire(file=name_of_file('next', .false.), size=bytes)
   call require(bytes > 80000_I8P, 'the level of a file is not that of the next')
   endsubroutine compare_next

#ifdef MOTION_SHARED_FILE
   subroutine test_errors_shared
   !< Errors in the file of all the processes: all have them.
   character(8) :: name !< Name of my block.

   if (np == 1_I4P) return
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., &
                       compression=merge(5_I4P, 6_I4P, rank == np - 1_I4P), error=error)
   call check(MOTION_ERROR_ARGUMENT, 'a level for each process')
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., &
                       compression=merge(11_I4P, 6_I4P, rank == 0_I4P), error=error)
   call check(MOTION_ERROR_ARGUMENT, 'a level that is none, on the first process')
   ! a compressed dataset declared must be saved
   write(name, '(A,I0)') 'b', rank
   call xh5f%open_file(filename_hdf5=BASE//'-bad.h5', act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., &
                       compression=6_I4P, error=error)
   call check(MOTION_OK, 'open a file of all, compressed')
   call xh5f%declare_blocks(block_name=[name], block_type=[XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM], &
                            nijk=reshape(N, [3,1]), error=error)
   call xh5f%declare_field(field_name='p', field_kind='R8P', error=error)
   call check(MOTION_OK, 'declare a field, compressed')
   call xh5f%close_file(error=error)
   call check(MOTION_ERROR_STATE, 'a compressed field declared and not saved')
   endsubroutine test_errors_shared
#endif
endprogram motion_compression_mpi_test
