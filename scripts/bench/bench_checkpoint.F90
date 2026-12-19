!< MOTIOn#6 G4: a checkpoint written by five writers in turn, and read back.
program bench_checkpoint
!< A checkpoint of NB blocks a process, each of 24^3 cells and 6 fields in double precision, written REPS times by five writers
!< in turn: a file a process and one file of all, each plain and at compression level 1, and the HDF5 library writing one file
!< (built with -DBENCH_HDF5). After each writing every process reads its blocks back with MOTIOn and compares the bits; then
!< the files are deleted. Rank 0 prints, for each writer, the size and the median and least seconds of writing and reading.
!<
!< bench_checkpoint DIR NB REPS; the environment variable BENCH_ALIGN gives the shared files an alignment in bytes (threshold 1).
use motion
use mpi
use penf
use, intrinsic :: iso_fortran_env, only : output_unit
#ifdef BENCH_HDF5
use hdf5
#endif
implicit none
integer(I4P), parameter  :: NV = 6_I4P                             !< Fields.
integer(I4P), parameter  :: NI = 24_I4P                            !< Cells along a side.
integer(I8P), parameter  :: NIJK(3) = [24_I8P, 24_I8P, 24_I8P]      !< Cells of a block.
integer(I4P), parameter  :: NW = 5_I4P                             !< Writers.
character(9), parameter  :: WRITER(NW) = ['each     ', 'each-z1  ', 'one      ', 'one-z1   ', 'hdf5-lib ']
real(R8P),    allocatable :: q(:,:,:,:,:)                          !< The fields of my blocks.
real(R8P),    allocatable :: tw(:,:), tr(:,:)                      !< Seconds of writing and reading [reps, writers].
integer(I8P)              :: bytes(NW)                             !< Size of the files of each writer.
character(512)            :: dir, arg                              !< Arguments.
character(:), allocatable :: fn                                    !< A file.
integer(I4P)              :: nb, reps, me, np, ierr, w, r, b, v, i, j, k !< Counters, ranks, status.
real(R8P)                 :: t                                     !< A time.
logical                   :: bad, anybad                           !< A bit that is not right.
integer(I4P)              :: align                                 !< Alignment of the shared files, 0 for none.

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, me, ierr)
call MPI_COMM_SIZE(MPI_COMM_WORLD, np, ierr)
call get_command_argument(1, dir)
call get_command_argument(2, arg) ; read(arg, *) nb
call get_command_argument(3, arg) ; read(arg, *) reps
call get_environment_variable('BENCH_ALIGN', arg)
align = 0_I4P ; if (len_trim(arg) > 0) read(arg, *) align
allocate(q(NI,NI,NI,NV,nb), tw(reps,NW), tr(reps,NW))
do b = 1, nb ; do v = 1, NV ; do k = 1, NI ; do j = 1, NI ; do i = 1, NI
   q(i,j,k,v,b) = sin(0.1_R8P*i + 0.01_R8P*me)*cos(0.2_R8P*j) + 0.01_R8P*k + v + 10._R8P*b + 1000._R8P*me
enddo ; enddo ; enddo ; enddo ; enddo
bad = .false.
bytes = 0_I8P
tw = 0._R8P
tr = 0._R8P
do r = 1, reps
   do w = 1, NW
#ifndef BENCH_HDF5
      if (w == NW) cycle
#endif
      fn = trim(dir)//'/bench-'//trim(WRITER(w))
      if (w <= 2) then
         fn = fn//'-'//trim(strz(me, 6))//'.h5'
      else
         fn = fn//'.h5'
      endif
      if (me == 0) call execute_command_line('sync -f '//trim(dir))
      call MPI_BARRIER(MPI_COMM_WORLD, ierr)
      t = MPI_WTIME()
      select case(w)
      case(1, 2, 3, 4)
         call write_motion(fn, shared=w >= 3, level=merge(1_I4P, 0_I4P, mod(w, 2_I4P) == 0_I4P))
#ifdef BENCH_HDF5
      case(5)
         call write_hdf5(fn)
#endif
      endselect
      call MPI_BARRIER(MPI_COMM_WORLD, ierr)
      tw(r,w) = MPI_WTIME() - t
      call MPI_BARRIER(MPI_COMM_WORLD, ierr)
      t = MPI_WTIME()
      call read_back(fn)
      call MPI_BARRIER(MPI_COMM_WORLD, ierr)
      tr(r,w) = MPI_WTIME() - t
      if (r == 1) bytes(w) = size_of(fn, w <= 2)
      if (me == 0) then
         print '(A,I3,1X,A9,A,2F10.3)', 'repetition', r, WRITER(w), ' write read', tw(r,w), tr(r,w)
         flush(output_unit)
      endif
      if (w <= 2 .or. me == 0) call delete(fn)
      call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   enddo
enddo
call MPI_ALLREDUCE(bad, anybad, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
if (me == 0) then
   print '(A,I0,A,I0,A,F10.1,A,I0,A,I0)', 'processes ', np, ', blocks a process ', nb, ', data ', &
         real(np, R8P)*nb*NV*product(NIJK)*8._R8P/1.e6_R8P, ' MB, ', reps, ' repetitions, alignment of one file ', align
   do w = 1, NW
#ifndef BENCH_HDF5
      if (w == NW) cycle
#endif
      print '(A9,A,F10.1,A,2F9.3,A,2F9.3)', WRITER(w), ' size MB', bytes(w)/1.e6_R8P, '  write med min', median(tw(:,w)), &
            minval(tw(:,w)), '  read med min', median(tr(:,w)), minval(tr(:,w))
   enddo
   print '(A,L1)', 'a bit that is not right: ', anybad
endif
call MPI_FINALIZE(ierr)
if (anybad) error stop 1
contains
   function name_of(b) result(name)
   !< Return the name of one of my blocks.
   integer(I4P), intent(in)  :: b    !< The block.
   character(:), allocatable :: name !< Its name.

   name = 'block_'//trim(strz(b, 9))//'-proc'//trim(strz(me, 6))
   endfunction name_of

   subroutine write_motion(fn, shared, level)
   !< Write my blocks with MOTIOn, in a file of mine or in one of all.
   character(*), intent(in)  :: fn     !< The file.
   logical,      intent(in)  :: shared !< One file of all.
   integer(I4P), intent(in)  :: level  !< Level of compression.
   type(xh5f_file_object)    :: xh5f   !< The file.
   character(26)             :: names(nb) !< Names of my blocks.
   integer(I4P)              :: b, v   !< Counters.

   if (shared .and. align > 0_I4P) then
      call xh5f%open_file(filename_hdf5=fn, act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=.true., compression=level, &
                          align=align, threshold=1_I4P)
   else
      call xh5f%open_file(filename_hdf5=fn, act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE, shared=shared, compression=level)
   endif
   if (shared) then
      do b = 1, nb
         names(b) = name_of(b)
      enddo
      call xh5f%declare_blocks(block_name=names, block_type=[(XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, b=1, nb)], &
                               nijk=spread(NIJK, 2, nb))
      do v = 1, NV
         call xh5f%declare_field(field_name='q'//trim(str(v, .true.)), field_kind='R8P')
      enddo
   endif
   do b = 1, nb
      call xh5f%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name=name_of(b), nijk=NIJK, &
                           emin=origin_of(b), dxyz=[0.1_R8P, 0.2_R8P, 0.3_R8P])
      do v = 1, NV
         call xh5f%save_block_field(xdmf_field_name='q'//trim(str(v, .true.)), nd=NIJK, field=q(:,:,:,v,b), &
                                    hdf5_field_name=name_of(b)//'-q'//trim(str(v, .true.)))
      enddo
      call xh5f%close_block
   enddo
   call xh5f%close_file
   endsubroutine write_motion

   pure function origin_of(b) result(origin)
   !< Return the origin of one of my blocks.
   integer(I4P), intent(in) :: b         !< The block.
   real(R8P)                :: origin(3) !< Its origin.

   origin = [real(b, R8P), real(me, R8P), 0._R8P]
   endfunction origin_of

#ifdef BENCH_HDF5
   subroutine write_hdf5(fn)
   !< Write the blocks of all, one file, with the HDF5 library: every process creates and closes every dataset, the owner writes
   !< it (independent transfer), the datasets MOTIOn writes for a uniform block (origin, spacing, the fields), contiguous.
   character(*), intent(in) :: fn                      !< The file.
   integer(HID_T)           :: fapl, file, space3, space1, dset !< Handles.
   integer(HSIZE_T)         :: d3(3), d1(1)             !< Dimensions.
   integer                  :: err                      !< Status.
   integer(I4P)             :: p, b, v                  !< Counters.
   character(:), allocatable :: name                    !< A block.
   real(R8P)                :: e(3)                     !< An origin.

   d3 = int(NIJK, HSIZE_T)
   d1 = 3_HSIZE_T
   call h5open_f(err)
   call h5pcreate_f(H5P_FILE_ACCESS_F, fapl, err)
   call h5pset_fapl_mpio_f(fapl, MPI_COMM_WORLD, MPI_INFO_NULL, err)
   call h5fcreate_f(fn, H5F_ACC_TRUNC_F, file, err, access_prp=fapl)
   call h5screate_simple_f(3, d3, space3, err)
   call h5screate_simple_f(1, d1, space1, err)
   do p = 0, np - 1
      do b = 1, nb
         name = 'block_'//trim(strz(b, 9))//'-proc'//trim(strz(p, 6))
         call h5dcreate_f(file, name//'-dxdydz', H5T_NATIVE_DOUBLE, space1, dset, err)
         if (p == me) call h5dwrite_f(dset, H5T_NATIVE_DOUBLE, [0.3_R8P, 0.2_R8P, 0.1_R8P], d1, err) ! z, y, x, as MOTIOn
         call h5dclose_f(dset, err)
         call h5dcreate_f(file, name//'-origin', H5T_NATIVE_DOUBLE, space1, dset, err)
         e = origin_of(b)
         if (p == me) call h5dwrite_f(dset, H5T_NATIVE_DOUBLE, e(3:1:-1), d1, err)
         call h5dclose_f(dset, err)
         do v = 1, NV
            call h5dcreate_f(file, name//'-q'//trim(str(v, .true.)), H5T_NATIVE_DOUBLE, space3, dset, err)
            if (p == me) call h5dwrite_f(dset, H5T_NATIVE_DOUBLE, q(:,:,:,v,b), d3, err)
            call h5dclose_f(dset, err)
         enddo
      enddo
   enddo
   call h5sclose_f(space3, err)
   call h5sclose_f(space1, err)
   call h5pclose_f(fapl, err)
   call h5fclose_f(file, err)
   call h5close_f(err)
   endsubroutine write_hdf5
#endif

   subroutine read_back(fn)
   !< Read my blocks back with MOTIOn, every process alone, and compare the bits.
   character(*), intent(in) :: fn           !< The file.
   type(hdf5_file_object)   :: h5           !< The file.
   real(R8P)                :: x(NI,NI,NI)  !< A field read.
   real(R8P)                :: o(3)         !< An origin read.
   real(R8P)                :: e(3)         !< The origin written.
   integer(I4P)             :: b, v         !< Counters.

   call h5%open_file(filename=fn)
   do b = 1, nb
      call h5%load_dataset(dset_name=name_of(b)//'-origin', nd=[3_I8P], dset=o)
      e = origin_of(b)
      if (any(transfer(o, [0_I8P]) /= transfer(e(3:1:-1), [0_I8P]))) call wrong(fn, name_of(b)//'-origin') ! z, y, x
      do v = 1, NV
         call h5%load_dataset(dset_name=name_of(b)//'-q'//trim(str(v, .true.)), nd=NIJK, dset=x)
         if (any(transfer(x, [0_I8P]) /= transfer(q(:,:,:,v,b), [0_I8P]))) call wrong(fn, name_of(b)//'-q'//trim(str(v, .true.)))
      enddo
   enddo
   call h5%close_file
   endsubroutine read_back

   subroutine wrong(fn, dset)
   !< Note a dataset read back with a bit that is not right; the first of a process is printed.
   character(*), intent(in) :: fn   !< The file.
   character(*), intent(in) :: dset !< The dataset.

   if (.not.bad) print '(A)', 'process '//trim(str(me, .true.))//', '//fn//': '//dset//' is not what was written'
   bad = .true.
   endsubroutine wrong

   function size_of(fn, each) result(total)
   !< Return the bytes of the files of a writer: the sum of those of all, or the one file.
   character(*), intent(in) :: fn    !< The file of this process, or of all.
   logical,      intent(in) :: each  !< A file a process.
   integer(I8P)             :: total !< The bytes.
   integer(I8P)             :: mine  !< Of my file.

   inquire(file=fn, size=mine)
   total = mine
   if (each) call MPI_ALLREDUCE(mine, total, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, ierr)
   endfunction size_of

   subroutine delete(fn)
   !< Delete a file.
   character(*), intent(in) :: fn   !< The file.
   integer(I4P)             :: unit !< Its unit.

   open(newunit=unit, file=fn, status='old')
   close(unit, status='delete')
   endsubroutine delete

   function median(x) result(m)
   !< Return the median of some values.
   real(R8P), intent(in) :: x(:)       !< The values.
   real(R8P)             :: m          !< Their median.
   real(R8P)             :: y(size(x)) !< Sorted.
   real(R8P)             :: s          !< A value.
   integer(I4P)          :: i, j       !< Counters.

   y = x
   do i = 2, size(y)
      s = y(i)
      j = i - 1
      do while (j > 0)
         if (y(j) <= s) exit
         y(j+1) = y(j)
         j = j - 1
      enddo
      y(j+1) = s
   enddo
   m = y((size(y) + 1)/2)
   endfunction median
endprogram bench_checkpoint
