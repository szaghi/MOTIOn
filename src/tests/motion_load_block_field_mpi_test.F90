!< Round trip an XH5F scalar, a 3D field and a component-first 4D field.
program motion_load_block_field_mpi_test
use motion, only: FILE_PARAMETERS, MOTION_ERROR_ARGUMENT, motion_error, XDMF_PARAMETERS, XH5F_PARAMETERS, xh5f_file_object
use mpi, only: MPI_COMM_WORLD, MPI_COMM_RANK, MPI_FINALIZE, MPI_INIT
use penf, only: I4P, I8P, R8P
implicit none

integer(I8P), parameter :: cells(3) = [2_I8P, 3_I8P, 4_I8P]
integer(I8P), parameter :: vector_dims(4) = [3_I8P, cells]
integer(I8P), parameter :: step = 9007199254740993_I8P
character(*), parameter :: xdmf_name = 'motion_load_block_field_mpi_test.xdmf'
character(48) :: hdf5_name
character(:), allocatable :: xml
integer(I4P) :: ierr, rank, i, j, k, xml_size, tag_start, tag_end
integer(I8P) :: read_step
real(R8P) :: pressure(2,3,4), read_pressure(2,3,4)
integer(I4P) :: vector(3,2,3,4), read_vector(3,2,3,4)
type(xh5f_file_object) :: file
type(motion_error) :: error

call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
write(hdf5_name, '(a,i0,a)') 'motion_load_block_field_mpi_test-', rank, '.h5'

pressure = reshape([(real(i + 100_I4P*rank, R8P)/8.0_R8P, i=1_I4P, 24_I4P)], shape(pressure))
pressure(1,1,1) = -0.0_R8P
vector = reshape([(1000_I4P*rank - i, i=1_I4P, 72_I4P)], shape(vector))
call file%open_file(filename_hdf5=trim(hdf5_name), filename_xdmf=xdmf_name, act=FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
call file%open_block(block_type=XH5F_PARAMETERS%XH5F_BLOCK_CARTESIAN_UNIFORM, block_name='block_01', nijk=cells, &
                     emin=[0.0_R8P, 0.0_R8P, 0.0_R8P], dxyz=[0.25_R8P, 0.5_R8P, 1.0_R8P])
call file%save_block_field(xdmf_field_name='step', field=step)
call file%save_block_field(xdmf_field_name='pressure', nd=cells, field=pressure)
call file%save_block_field(xdmf_field_name='velocity', hdf5_field_name='block_01-velocity', nd=vector_dims, field=vector, &
                           field_format=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF)
call file%close_block()
call file%close_file()

call file%open_file(filename_hdf5=trim(hdf5_name), filename_xdmf=xdmf_name)
if (file%hdf5%error /= 0_I4P.or.file%xdmf%error /= 0_I4P) error stop 'could not reopen test files'
read_step = -1_I8P
read_pressure = -1.0_R8P
read_vector = 0_I4P

call file%load_block_field(nd=cells, field=read_pressure, xdmf_field_name='pressure')
if (file%error /= 0_I4P) error stop 'could not load default-named 3D field'
do k = 1_I4P, size(pressure, 3)
   do j = 1_I4P, size(pressure, 2)
      do i = 1_I4P, size(pressure, 1)
         if (transfer(read_pressure(i,j,k), 0_I8P) /= transfer(pressure(i,j,k), 0_I8P)) error stop '3D field differs'
      enddo
   enddo
enddo
call file%load_block_field(nd=vector_dims, field=read_vector, xdmf_field_name='velocity', hdf5_field_name='block_01-velocity', &
                           field_format=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_HDF)
if (file%error /= 0_I4P.or.any(read_vector /= vector)) error stop '4D field differs'
call file%load_block_field(field=read_step, xdmf_field_name='step', &
                           field_format=XDMF_PARAMETERS%XDMF_DATAITEM_NUMBER_FORMAT_XML, error=error)
if (error%code /= MOTION_ERROR_ARGUMENT.or.file%error == 0_I4P.or.read_step /= -1_I8P) &
   error stop 'XML load did not report an error'
call file%load_block_field(field=read_step, error=error)
if (error%code /= MOTION_ERROR_ARGUMENT.or.file%error == 0_I4P.or.read_step /= -1_I8P) &
   error stop 'unnamed load did not report an error'
call file%load_block_field(field=read_step, hdf5_field_name='step')
if (file%error /= 0_I4P.or.read_step /= step) error stop 'scalar field differs'

if (rank == 0_I4P) then
   inquire(unit=file%xdmf%xml, size=xml_size)
   allocate(character(xml_size) :: xml)
   read(file%xdmf%xml, pos=1) xml
   tag_start = index(xml, '<Attribute Name="pressure"')
   if (tag_start == 0_I4P) error stop 'pressure attribute is missing'
   tag_end = index(xml(tag_start:), '</Attribute>')
   if (tag_end == 0_I4P) error stop 'pressure attribute is incomplete'
   if (index(xml(tag_start:tag_start+tag_end-1_I4P), 'Format="HDF"') == 0_I4P) error stop 'missing default XDMF format'
endif
call file%close_file()

if (rank == 0_I4P) print '(a)', 'XH5F block field round trip passed'
call MPI_FINALIZE(ierr)
endprogram motion_load_block_field_mpi_test
