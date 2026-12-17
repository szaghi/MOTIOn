!< MOTIOn, XDMF file object class.
module motion_xdmf_file_object
!< MOTIOn, XDMF file object class.

use motion_error_object
use motion_file_abst_object
use foxy
use penf
use stringifor
use mpi

implicit none
private
public :: xdmf_file_object
public :: XDMF_PARAMETERS

character(1), parameter :: NL = new_line('a') !< New line (end record) character.

integer(I8P), parameter :: ASYNC_TAGS_CHUNK = 65536_I8P              !< Minimum asyncronous tags buffer capacity.
integer(I8P), parameter :: ASYNC_TAGS_MAX   = int(huge(1_I4P), I8P)  !< Maximum asyncronous tags buffer capacity.

type :: xdmf_parameters_object
   !< Global named constants (paramters) class (container) of XDMF syntax.
   character(4)  :: XDMF_ATTR_CENTER_NODE              = 'Node'            !< XDMF attribute node  centered.
   character(4)  :: XDMF_ATTR_CENTER_EDGE              = 'Edge'            !< XDMF attribute edge  centered.
   character(4)  :: XDMF_ATTR_CENTER_FACE              = 'Face'            !< XDMF attribute face  centered.
   character(4)  :: XDMF_ATTR_CENTER_CELL              = 'Cell'            !< XDMF attribute cell  centered.
   character(4)  :: XDMF_ATTR_CENTER_GRID              = 'Grid'            !< XDMF attribute grid  centered.
   character(5)  :: XDMF_ATTR_CENTER_OTHER             = 'Other'           !< XDMF attribute other centered.
   character(6)  :: XDMF_ATTR_TYPE_SCALAR              = 'Scalar'          !< XDMF attribute type scalar.
   character(6)  :: XDMF_ATTR_TYPE_VECTOR              = 'Vector'          !< XDMF attribute type vector.
   character(6)  :: XDMF_ATTR_TYPE_TENSOR              = 'Tensor'          !< XDMF attribute type tensor.
   character(7)  :: XDMF_ATTR_TYPE_TENSOR6             = 'Tensor6'         !< XDMF attribute type tensor6.
   character(6)  :: XDMF_ATTR_TYPE_MATRIX              = 'Matrix'          !< XDMF attribute type matrix.
   character(8)  :: XDMF_ATTR_TYPE_GLOBALID            = 'GlobalID'        !< XDMF attribute type global ID.
   character(2)  :: XDMF_ATTR_ELEM_FAMILY_CG           = 'CG'              !< XDMF attribute element family CG.
   character(2)  :: XDMF_ATTR_ELEM_FAMILY_DG           = 'DG'              !< XDMF attribute element family DG.
   character(1)  :: XDMF_ATTR_ELEM_FAMILY_Q            = 'Q'               !< XDMF attribute element family Q.
   character(2)  :: XDMF_ATTR_ELEM_FAMILY_DQ           = 'DQ'              !< XDMF attribute element family DQ.
   character(2)  :: XDMF_ATTR_ELEM_FAMILY_RT           = 'RT'              !< XDMF attribute element family RT.
   character(8)  :: XDMF_ATTR_ELEM_CELL_INTERVAL       = 'interval'        !< XDMF attribute element cell interval.
   character(8)  :: XDMF_ATTR_ELEM_CELL_TRIANGLE       = 'triangle'        !< XDMF attribute element cell triangle.
   character(11) :: XDMF_ATTR_ELEM_CELL_TETRAHEDRON    = 'tetrahedron'     !< XDMF attribute element cell tetrahedron.
   character(13) :: XDMF_ATTR_ELEM_CELL_QUADRILATERAL  = 'quadrilateral'   !< XDMF attribute element cell quadrilateral.
   character(10) :: XDMF_ATTR_ELEM_CELL_HEXAHEDRON     = 'hexahedron'      !< XDMF attribute element cell hexahedron.
   character(7)  :: XDMF_DATAITEM_ITEMTYPE_UNIFORM     = 'Uniform'         !< XDMF dataitem item type Uniform
   character(10) :: XDMF_DATAITEM_ITEMTYPE_COLLECTION  = 'Collection'      !< XDMF dataitem item type collection
   character(4)  :: XDMF_DATAITEM_ITEMTYPE_TREE        = 'tree'            !< XDMF dataitem item type tree
   character(9)  :: XDMF_DATAITEM_ITEMTYPE_HYPERSLAB   = 'HyperSlab'       !< XDMF dataitem item type hyperSlab
   character(11) :: XDMF_DATAITEM_ITEMTYPE_COORDINATES = 'coordinates'     !< XDMF dataitem item type coordinates
   character(8)  :: XDMF_DATAITEM_ITEMTYPE_FUNCTION    = 'Function'        !< XDMF dataitem item type function
   character(3)  :: XDMF_DATAITEM_NUMBER_FORMAT_HDF    = 'HDF'             !< XDMF dataitem number format HDF.
   character(3)  :: XDMF_DATAITEM_NUMBER_FORMAT_XML    = 'XML'             !< XDMF dataitem number format XML.
   character(6)  :: XDMF_DATAITEM_NUMBER_FORMAT_BINARY = 'Binary'          !< XDMF dataitem number format Binary.
   character(5)  :: XDMF_DATAITEM_NUMBER_TYPE_FLOAT    = 'Float'           !< XDMF dataitem number type float.
   character(3)  :: XDMF_DATAITEM_NUMBER_TYPE_INT      = 'Int'             !< XDMF dataitem number type int.
   character(4)  :: XDMF_DATAITEM_NUMBER_TYPE_UINT     = 'UInt'            !< XDMF dataitem number type uInt.
   character(4)  :: XDMF_DATAITEM_NUMBER_TYPE_CHAR     = 'Char'            !< XDMF dataitem number type char.
   character(5)  :: XDMF_DATAITEM_NUMBER_TYPE_UCHAR    = 'UChar'           !< XDMF dataitem number type uChar.
   character(1)  :: XDMF_DATAITEM_NUMBER_PRECISION_1   = '1'               !< XDMF dataitem number precision 1.
   character(1)  :: XDMF_DATAITEM_NUMBER_PRECISION_2   = '2'               !< XDMF dataitem number precision 2.
   character(1)  :: XDMF_DATAITEM_NUMBER_PRECISION_4   = '4'               !< XDMF dataitem number precision 4.
   character(1)  :: XDMF_DATAITEM_NUMBER_PRECISION_8   = '8'               !< XDMF dataitem number precision 8.
   character(6)  :: XDMF_DATAITEM_ENDIAN_NATIVE        = 'Native'          !< XDMF dataitem number endian native.
   character(3)  :: XDMF_DATAITEM_ENDIAN_BIG           = 'Big'             !< XDMF dataitem number endian big.
   character(6)  :: XDMF_DATAITEM_ENDIAN_LITTLE        = 'Little'          !< XDMF dataitem number endian little.
   character(3)  :: XDMF_DATAITEM_COMPRESSION_RAW      = 'Raw'             !< XDMF dataitem number compression raw.
   character(4)  :: XDMF_DATAITEM_COMPRESSION_ZLIB     = 'Zlib'            !< XDMF dataitem number compression zlib.
   character(5)  :: XDMF_DATAITEM_COMPRESSION_BZIP2    = 'BZip2'           !< XDMF dataitem number compression bzip2.
   character(3)  :: XDMF_GEOMETRY_TYPE_XYZ             = 'XYZ'             !< XDMF geometry type xyz (interlaced values).
   character(2)  :: XDMF_GEOMETRY_TYPE_XY              = 'XY'              !< XDMF geometry type xy.
   character(5)  :: XDMF_GEOMETRY_TYPE_X_Y_Z           = 'X_Y_Z'           !< XDMF geometry type xyz (separated values).
   character(6)  :: XDMF_GEOMETRY_TYPE_VXVYVZ          = 'VXVYVZ'          !< XDMF geometry type xyz (3 arrays).
   character(13) :: XDMF_GEOMETRY_TYPE_ODXYZ           = 'ORIGIN_DXDYDZ'   !< XDMF geometry type origin-dxyz.
   character(11) :: XDMF_GEOMETRY_TYPE_ODXY            = 'ORIGIN_DXDY'     !< XDMF geometry type origin-dxy.
   character(7)  :: XDMF_GRID_TYPE_UNIFORM             = 'Uniform'         !< XDMF grid type uniform.
   character(10) :: XDMF_GRID_TYPE_COLLECTION          = 'Collection'      !< XDMF grid type collection.
   character(15) :: XDMF_GRID_TYPE_COLLECTION_ASYNC    = 'CollectionAsync' !< XDMF grid type collection.
   character(4)  :: XDMF_GRID_TYPE_TREE                = 'Tree'            !< XDMF grid type tree.
   character(6)  :: XDMF_GRID_TYPE_SUBSET              = 'Subset'          !< XDMF grid type subset.
   character(7)  :: XDMF_GRID_COLLECTION_TYPE_SPATIAL  = 'Spatial'         !< XDMF grid collection type spatial.
   character(8)  :: XDMF_GRID_COLLECTION_TYPE_TEMPORAL = 'Temporal'        !< XDMF grid collection type spatial.
   character(8)  :: XDMF_GRID_SECTION_DATAITEM         = 'DataItem'        !< XDMF grid section dataitem.
   character(3)  :: XDMF_GRID_SECTION_ALL              = 'All'             !< XDMF grid section all.
   character(6)  :: XDMF_TIME_TYPE_SINGLE              = 'Single'          !< XDMF time type single.
   character(9)  :: XDMF_TIME_TYPE_HYPERSLAB           = 'HyperSlab'       !< XDMF time type hyperslab.
   character(4)  :: XDMF_TIME_TYPE_LIST                = 'List'            !< XDMF time type list.
   character(5)  :: XDMF_TIME_TYPE_RANGE               = 'Range'           !< XDMF time type range.
   character(7)  :: XDMF_TOPOLOGY_TYPE_3DSMESH         = '3DSMesh'         !< XDMF topology type curvilinear mesh, 3D.
   character(10) :: XDMF_TOPOLOGY_TYPE_3DRECTMESH      = '3DRectMesh'      !< XDMF topology type cartesian mesh, 3D.
   character(12) :: XDMF_TOPOLOGY_TYPE_3DCORECTMESH    = '3DCoRectMesh'    !< XDMF topology type cart uniform mesh, 3D.
   character(7)  :: XDMF_TOPOLOGY_TYPE_2DSMESH         = '2DSMesh'         !< XDMF topology type curvilinear mesh, 2D.
   character(10) :: XDMF_TOPOLOGY_TYPE_2DRECTMESH      = '2DRectMesh'      !< XDMF topology type cartesian mesh, 2D.
   character(12) :: XDMF_TOPOLOGY_TYPE_2DCORECTMESH    = '2DCoRectMesh'    !< XDMF topology type cart uniform mesh, 2D.
   character(10) :: XDMF_TOPOLOGY_TYPE_POLYVERTEX      = 'Polyvertex'      !< XDMF topology type polyvertex.
   character(8)  :: XDMF_TOPOLOGY_TYPE_POLYLINE        = 'Polyline'        !< XDMF topology type polyline.
   character(7)  :: XDMF_TOPOLOGY_TYPE_POLYGON         = 'Polygon'         !< XDMF topology type polygon.
   character(8)  :: XDMF_TOPOLOGY_TYPE_TRIANGLE        = 'Triangle'        !< XDMF topology type triangle.
   character(13) :: XDMF_TOPOLOGY_TYPE_QUADRILATERAL   = 'Quadrilateral'   !< XDMF topology type quadrilateral.
   character(11) :: XDMF_TOPOLOGY_TYPE_TETRAHEDRON     = 'Tetrahedron'     !< XDMF topology type tetrahedron.
   character(7)  :: XDMF_TOPOLOGY_TYPE_PYRAMID         = 'Pyramid'         !< XDMF topology type pyramid.
   character(5)  :: XDMF_TOPOLOGY_TYPE_WEDGE           = 'Wedge'           !< XDMF topology type wedge.
   character(10) :: XDMF_TOPOLOGY_TYPE_HEXAHEDRON      = 'Hexahedron'      !< XDMF topology type hexahedron.
   character(6)  :: XDMF_TOPOLOGY_TYPE_EDGE_3          = 'Edge_3'          !< XDMF topology type edge_3.
   character(10) :: XDMF_TOPOLOGY_TYPE_TRIANGLE_6      = 'Triangle_6'      !< XDMF topology type triangle_6.
   character(15) :: XDMF_TOPOLOGY_TYPE_QUADRILATERAL_8 = 'Quadrilateral_8' !< XDMF topology type quadrilateral_8.
   character(14) :: XDMF_TOPOLOGY_TYPE_TETRAHEDRON_10  = 'Tetrahedron_10'  !< XDMF topology type tetrahedron_10.
   character(10) :: XDMF_TOPOLOGY_TYPE_PYRAMID_13      = 'Pyramid_13'      !< XDMF topology type pyramid_13.
   character(8)  :: XDMF_TOPOLOGY_TYPE_WEDGE_15        = 'Wedge_15'        !< XDMF topology type wedge_15.
   character(13) :: XDMF_TOPOLOGY_TYPE_HEXAHEDRON_20   = 'Hexahedron_20'   !< XDMF topology type hexahedron_20.
   character(5)  :: XDMF_TOPOLOGY_TYPE_MIXED           = 'Mixed'           !< XDMF topology type mixed.
endtype xdmf_parameters_object
type(xdmf_parameters_object), parameter :: XDMF_PARAMETERS=xdmf_parameters_object() !< List of XDMF named constants.

type, extends(file_base_object) :: xdmf_file_object
   !< XDMF file object class.
   integer(I4P)   :: indent=0_I4P     !< Indent count.
   integer(I4P)   :: xml=0_I4P        !< XML Logical unit.
   type(xml_tag)  :: tag              !< XML tags handler.
   logical        :: is_async=.false. !< Asyncronous saving.
   logical :: is_readonly=.false. !< Opened for reading.
   character(:), allocatable :: async_tags           !< Asyncronous tags data, only `1:async_tags_len` is meaningful.
   integer(I8P)              :: async_tags_len=0_I8P !< Asyncronous tags data length, bytes used in `async_tags`.
   integer(I8P), private     :: async_tags_size=0_I8P !< Length of `async_tags`: `len` is wrong after `move_alloc`, nvfortran 26.9.
   type(xml_file) :: dom              !< XMDF file parsed as linearized DOM.
   contains
      ! public methods
      ! file methods
      procedure, pass(self) :: close_file !< Close XDMF file.
      procedure, pass(self) :: open_file  !< Open XDMF file.
      procedure, pass(self) :: parse_file !< Parse XDMF file.
      ! XDMF tag methods
      ! attribute tag
      procedure, pass(self) :: close_attribute_tag !< Close `Attribute` tag.
      procedure, pass(self) :: open_attribute_tag  !< Open `Attribute` tag.
      ! dataitem tag
      procedure, pass(self) :: dataitem_tag_attr  !< Return `DataItem` tag attributes as string.
      ! procedure, pass(self) :: dataitem_tag_str   !< Return `DataItem` tag as string.
      procedure, pass(self) :: write_dataitem_tag !< Write `DataItem` tag.
      ! domain tag
      procedure, pass(self) :: close_domain_tag !< Close `Domain` tag.
      procedure, pass(self) :: open_domain_tag  !< Open `Domain` tag.
      ! geometry tag
      procedure, pass(self) :: close_geometry_tag !< Close `Geometry` tag.
      procedure, pass(self) :: open_geometry_tag  !< Open `Geometry` tag.
      ! grid tag
      procedure, pass(self) :: close_grid_tag !< Close `Grid` tag.
      procedure, pass(self) :: open_grid_tag  !< Open `Grid` tag.
      ! async tags
      procedure, pass(self) :: write_async_tags !< Write async tags of other (not mine...) processes.
      ! header tag
      procedure, pass(self) :: write_header_tag !< Write header tag.
      ! time tag
      procedure, pass(self) :: write_time_tag !< Write `Time` tag.
      ! topology tag
      procedure, pass(self) :: write_topology_tag !< Write `Topology` tag.
      ! generic tag methods
      procedure, pass(self) :: tag_str                !< Return tag as string.
      procedure, pass(self) :: write_end_tag          !< Write `</tag_name>` end tag.
      procedure, pass(self) :: write_self_closing_tag !< Write self closing tag.
      procedure, pass(self) :: write_start_tag        !< Write start tag.
      procedure, pass(self) :: write_tag              !< Write tag.
      ! MPI methods
      procedure, pass(self) :: gather_async_tags !< Gather async tags.
      procedure, pass(self) :: give_up !< Close the file as it is, after a failure.
      ! private methods: they note the failures, the public ones return them
      procedure, pass(self), private :: put_end_tag
      procedure, pass(self), private :: put_self_closing_tag
      procedure, pass(self), private :: put_start_tag
      procedure, pass(self), private :: put_tag
      procedure, pass(self), private :: put_async_tags
      procedure, pass(self), private :: put_header_tag
      procedure, pass(self), private :: join_async_tags
      procedure, pass(self), private :: note_io
      procedure, pass(self), private :: can_write
      procedure, pass(self), private :: append_async_tags !< Append a tag to the async tags buffer.
endtype xdmf_file_object

interface xdmf_file_object
   !< Overload class name with initializer function.
   module procedure new
endinterface xdmf_file_object
contains
   ! operators
   function new() result(xdmf)
   !< Return a new initialized class instance, overload class name.
   type(xdmf_file_object) :: xdmf !< XDMF file handler new instance.
   endfunction new

   ! files methods
   subroutine close_file(self, error)
   !< Close XDMF file. With `error` all the processes of the communicator call it, and all have the error of any of them.
   class(xdmf_file_object), intent(inout)         :: self  !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   integer(I4P)                                   :: io    !< IO status.

   if (.not.self%is_async .and. self%xml /= 0_I4P) then
      if (.not.self%is_readonly) then
         call self%put_end_tag(name='Xdmf')
         ! a full disk shows here and not at the close: nvfortran 26.9 does again a close that fails when the program ends, which
         ! aborts (szaghi/HDFor#3, B3)
         flush(unit=self%xml, iostat=io)
         call self%note_io(io)
      endif
      close(unit=self%xml, iostat=io)
      self%xml = 0_I4P
      call self%note_io(io)
   endif
   if (present(error) .and. .not.self%is_readonly) call self%agree
   call self%conclude(error)
   endsubroutine close_file

   subroutine open_file(self, filename, act, comm, error)
   !< Open XDMF file: the first process of the communicator does, for all.
   !<
   !< With `error` all of them call it, and all have the error of any of them; a file to read is of each process alone.
   class(xdmf_file_object), intent(inout)        :: self     !< File handler.
   character(*),            intent(in)           :: filename !< File name.
   character(*),            intent(in), optional :: act      !< File action ['readonly, overwrite'...].
   integer(I4P),            intent(in), optional :: comm     !< MPI communicator, MPI_COMM_WORLD by default.
   type(motion_error),      intent(out), optional :: error   !< The error: without it a failure stops the program.
   character(:), allocatable                     :: act_     !< File action, local var.
   integer(I4P)                                  :: io       !< IO status.

   act_ = FILE_PARAMETERS%FILE_ACTION_READONLY ; if (present(act)) act_ = trim(adjustl(act))
   ! reset file handler
   select type(self)
   type is(xdmf_file_object)
      self = xdmf_file_object()
   endselect
   call self%file_base_object%initialize(comm=comm)
   io = 0_I4P
   self%async_tags = ''
   self%async_tags_len = 0_I8P
   self%async_tags_size = 0_I8P
   self%filename = trim(adjustl(filename))
   self%is_readonly = act_==FILE_PARAMETERS%FILE_ACTION_READONLY
   if (self%myrank/=0_I4P) self%is_async = .true.
   if (.not.self%is_async) then
      ! open file
      select case(act_)
      case(FILE_PARAMETERS%FILE_ACTION_READONLY)
         ! open file in readonly, exit fail if it does not exist
         call self%dom%parse(filename=self%filename%chars(), iostat=io)
         if (io == 0_I4P) open(newunit=self%xml,           &
              file=self%filename%chars(), &
              form='UNFORMATTED',         &
              access='STREAM',            &
              action='READ',              &
              status='OLD',               &
              iostat=io)
      case(FILE_PARAMETERS%FILE_ACTION_OVERWRITE)
         ! create new file, overwrite if already exist
         open(newunit=self%xml,           &
              file=self%filename%chars(), &
              form='UNFORMATTED',         &
              access='STREAM',            &
              action='WRITE',             &
              status='REPLACE',           &
              iostat=io)
      case(FILE_PARAMETERS%FILE_ACTION_NEWFILE)
         ! create new file, exit fail if already exist
         open(newunit=self%xml,           &
              file=self%filename%chars(), &
              form='UNFORMATTED',         &
              access='STREAM',            &
              action='WRITE',             &
              status='NEW',               &
              iostat=io)
      case default
         call self%note(MOTION_ERROR_ARGUMENT, 'file action "'//act_//'" is unknown')
      endselect
   endif
   if (io /= 0_I4P) then
      self%xml = 0_I4P
      call self%note(MOTION_ERROR_OPEN, self%filename%chars()//': cannot be opened')
   endif
   if (present(error) .and. .not.self%is_readonly) call self%agree
   if (.not.self%is_readonly .and. (self%is_async .or. self%xml /= 0_I4P)) call self%put_header_tag
   call self%conclude(error)
   endsubroutine open_file

   subroutine give_up(self)
   !< Close the file as it is, after a failure.
   class(xdmf_file_object), intent(inout) :: self !< File handler.
   integer(I4P)                           :: io   !< IO status.

   if (.not.self%is_async .and. self%xml /= 0_I4P) then
      if (.not.self%is_readonly) flush(unit=self%xml, iostat=io) ! as in `close_file`
      close(unit=self%xml, iostat=io)
   endif
   self%xml = 0_I4P
   endsubroutine give_up

   subroutine parse_file(self, filename, error)
   !< Parse XDMF file.
   class(xdmf_file_object), intent(inout)         :: self     !< File handler.
   character(*),            intent(in)            :: filename !< File name.
   type(motion_error),      intent(out), optional :: error    !< The error: without it a failure stops the program.
   integer(I4P)                                   :: io       !< IO status.

   call self%dom%parse(filename=filename, iostat=io)
   if (io /= 0_I4P) call self%note(MOTION_ERROR_OPEN, trim(filename)//': cannot be read')
   call self%conclude(error)
   endsubroutine parse_file

   ! XDMF tag methods
   ! attribute tag
   subroutine close_attribute_tag(self, error)
   !< Close `Attribute` tag.
   class(xdmf_file_object), intent(inout) :: self !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.

   call self%put_end_tag(name='Attribute')
   call self%conclude(error)
   endsubroutine close_attribute_tag

   subroutine open_attribute_tag(self,attribute_name,attribute_center,attribute_type,attribute_item_type, &
                                 element_family,element_degree,element_cell, error)
   !< Open `Attribute` tag.
   !< @NOTE Attribute tag has the following attributes:
   !< ```
   !< ->            default value
   !< Name          (no default)
   !< Center        Node | Edge | Face | Cell | Grid | Other
   !< AttributeType Scalar | Vector | Tensor (9 values expected) | Tensor6 (summetric tensor) | Matrix (arbitrary NxM matrix)
   !< -> Only Meaningful if ItemType="FiniteElementFunction"
   !< ItemType      (no default) | FiniteElementFunction
   !< ElementFamily (no default) | CG | DG | Q | DQ | RT
   !< ElementDegree (no default) Arbitrary integer value
   !< ElementCell   (no default) | interval | triangle | tetrahedron | quadrilateral | hexahedron
   !< ```
   class(xdmf_file_object), intent(inout)        :: self                !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   character(*),            intent(in), optional :: attribute_name      !< Attribute name.
   character(*),            intent(in), optional :: attribute_center    !< Attribute center.
   character(*),            intent(in), optional :: attribute_type      !< Attribute type.
   character(*),            intent(in), optional :: attribute_item_type !< Attribute item type.
   character(*),            intent(in), optional :: element_family      !< Attribute element family.
   character(*),            intent(in), optional :: element_degree      !< Attribute element degree.
   character(*),            intent(in), optional :: element_cell        !< Attribute element cell.
   character(:), allocatable                     :: attr                !< Attributes list.

   attr = '' ; if (present(attribute_name     )) attr =        'Name="'         //trim(adjustl(attribute_name     ))//'"'
               if (present(attribute_center   )) attr = attr//' Center="'       //trim(adjustl(attribute_center   ))//'"'
               if (present(attribute_type     )) attr = attr//' AttributeType="'//trim(adjustl(attribute_type     ))//'"'
               if (present(attribute_item_type)) attr = attr//' ItemType="'     //trim(adjustl(attribute_item_type))//'"'
               if (present(element_family     )) attr = attr//' ElementFamily="'//trim(adjustl(element_family     ))//'"'
               if (present(element_degree     )) attr = attr//' ElementDegree="'//trim(adjustl(element_degree     ))//'"'
               if (present(element_cell       )) attr = attr//' ElementCell="'  //trim(adjustl(element_cell       ))//'"'
   call self%put_start_tag(name='Attribute', attributes=attr)
   call self%conclude(error)
   endsubroutine open_attribute_tag

   ! dataitem tag
   function dataitem_tag_attr(self,             &
                              item_type,        &
                              item_dimensions,  &
                              number_type,      &
                              number_precision, &
                              number_format,    &
                              endian,           &
                              compression,      &
                              seek) result(attr)
   !< Return `DataItem` tag attributes as string.
   !< @NOTE DataItem tag has the following attributes:
   !< ```
   !< ->          default value
   !< Name        (no default)
   !< ItemType    Uniform | Collection | tree | HyperSlab | coordinates | Function
   !< Dimensions  (no default) in KJI Order
   !< NumberType  Float | Int | UInt | Char | UChar
   !< Precision   4 | 1 | 2 (Int or UInt only) | 8
   !< Format      XML | HDF | Binary
   !< Endian      Native | Big | Little (applicable only to Binary format)
   !< Compression Raw|Zlib|BZip2 (applicable only to Binary format and depend on xdmf configuration)
   !< Seek        0 (number of bytes to skip, applicable only to Binary format with Raw compression)
   !< ```
   class(xdmf_file_object), intent(inout)        :: self             !< File handler.
   character(*),            intent(in), optional :: item_type        !< Item type.
   character(*),            intent(in), optional :: item_dimensions  !< Item dimensions, external given.
   character(*),            intent(in), optional :: number_type      !< Number type.
   character(*),            intent(in), optional :: number_precision !< Number precision.
   character(*),            intent(in), optional :: number_format    !< Number format.
   character(*),            intent(in), optional :: endian           !< Bits endian.
   character(*),            intent(in), optional :: compression      !< Data compression.
   character(*),            intent(in), optional :: seek             !< Bytes to skip.
   character(:), allocatable                     :: attr             !< Attributes list.

   attr = '' ; if (present(item_type       )) attr =        'ItemType="'    //trim(adjustl(item_type       ))//'"'
               if (present(item_dimensions )) attr = attr//' Dimensions="'  //trim(adjustl(item_dimensions ))//'"'
               if (present(number_type     )) attr = attr//' DataType="'    //trim(adjustl(number_type     ))//'"'
               if (present(number_precision)) attr = attr//' Precision="'   //trim(adjustl(number_precision))//'"'
               if (present(number_format   )) attr = attr//' Format="'      //trim(adjustl(number_format   ))//'"'
               if (present(endian          )) attr = attr//' Endian="'      //trim(adjustl(endian          ))//'"'
               if (present(compression     )) attr = attr//' Compression="' //trim(adjustl(compression     ))//'"'
               if (present(seek            )) attr = attr//' Seek="'        //trim(adjustl(seek            ))//'"'
   endfunction dataitem_tag_attr

   function dataitem_tag_str(self,             &
                             content,          &
                             item_type,        &
                             item_dimensions,  &
                             number_type,      &
                             number_precision, &
                             number_format,    &
                             endian,           &
                             compression,      &
                             seek)
   !< Return `DataItem` tag as string.
   class(xdmf_file_object), intent(inout)        :: self             !< File handler.
   character(*),            intent(in)           :: content          !< Data item content.
   character(*),            intent(in), optional :: item_type        !< Item type.
   character(*),            intent(in), optional :: item_dimensions  !< Item dimensions, external given.
   character(*),            intent(in), optional :: number_type      !< Number type.
   character(*),            intent(in), optional :: number_precision !< Number precision.
   character(*),            intent(in), optional :: number_format    !< Number format.
   character(*),            intent(in), optional :: endian           !< Bits endian.
   character(*),            intent(in), optional :: compression      !< Data compression.
   character(*),            intent(in), optional :: seek             !< Bytes to skip.
   character(:), allocatable                     :: dataitem_tag_str !< Dataitem tag as string.
   character(:), allocatable                     :: attr             !< Attributes list.

   attr = self%dataitem_tag_attr(item_type        = item_type,        &
                                 item_dimensions  = item_dimensions,  &
                                 number_type      = number_type,      &
                                 number_precision = number_precision, &
                                 number_format    = number_format,    &
                                 endian           = endian,           &
                                 compression      = compression,      &
                                 seek             = seek)
   dataitem_tag_str = self%tag_str(name='DataItem', attributes=attr, content=content)
   endfunction dataitem_tag_str

   subroutine write_dataitem_tag(self,             &
                                 content,          &
                                 item_type,        &
                                 item_dimensions,  &
                                 number_type,      &
                                 number_precision, &
                                 number_format,    &
                                 endian,           &
                                 compression,      &
                                 seek, error)
   !< Write `DataItem` tag.
   class(xdmf_file_object), intent(inout)        :: self             !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   character(*),            intent(in)           :: content          !< Data item content.
   character(*),            intent(in), optional :: item_type        !< Item type.
   character(*),            intent(in), optional :: item_dimensions  !< Item dimensions, external given.
   character(*),            intent(in), optional :: number_type      !< Number type.
   character(*),            intent(in), optional :: number_precision !< Number precision.
   character(*),            intent(in), optional :: number_format    !< Number format.
   character(*),            intent(in), optional :: endian           !< Bits endian.
   character(*),            intent(in), optional :: compression      !< Data compression.
   character(*),            intent(in), optional :: seek             !< Bytes to skip.
   character(:), allocatable                     :: attr             !< Attributes list.

   attr = self%dataitem_tag_attr(item_type        = item_type,        &
                                 item_dimensions  = item_dimensions,  &
                                 number_type      = number_type,      &
                                 number_precision = number_precision, &
                                 number_format    = number_format,    &
                                 endian           = endian,           &
                                 compression      = compression,      &
                                 seek             = seek)
   call self%put_tag(name='DataItem', attributes=attr, content=content)
   call self%conclude(error)
   endsubroutine write_dataitem_tag

   ! domain tag
   subroutine close_domain_tag(self, error)
   !< Close `Domain` tag.
   class(xdmf_file_object), intent(inout) :: self !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.

   if (self%is_readonly) then
      call self%conclude(error)
      return
   endif
   if (.not.self%is_async) then
      call self%put_end_tag(name='Domain')
   else
      ! in asyncronous mode do not for Domain tag, only update indent number
      self%indent = self%indent - 2
   endif
   call self%conclude(error)
   endsubroutine close_domain_tag

   subroutine open_domain_tag(self, error)
   !< Open `Domain` tag.
   class(xdmf_file_object), intent(inout) :: self !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.

   if (self%is_readonly) then
      call self%conclude(error)
      return
   endif
   if (.not.self%is_async) then
      call self%put_start_tag(name='Domain')
   else
      ! in asyncronous mode do not for Domain tag, only update indent number
      self%indent = self%indent + 2
   endif
   call self%conclude(error)
   endsubroutine open_domain_tag

   ! geometry tag
   subroutine close_geometry_tag(self, error)
   !< Close `Geometry` tag.
   class(xdmf_file_object), intent(inout) :: self !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.

   call self%put_end_tag(name='Geometry')
   call self%conclude(error)
   endsubroutine close_geometry_tag

   subroutine open_geometry_tag(self, geometry_type, error)
   !< Open `Geometry` tag.
   !< @NOTE Geometry type has the following values:
   !< ```
   !< XYZ - Interlaced locations (default)
   !< XY - Z is set to 0.0
   !< X_Y_Z - X,Y, and Z are separate arrays
   !< VXVYVZ - Three arrays, one for each axis
   !< ORIGIN_DXDYDZ - Six Values : Ox,Oy,Oz + Dx,Dy,Dz
   !< ORIGIN_DXDY - Four Values : Ox,Oy + Dx,Dy
   !< ```
   class(xdmf_file_object), intent(inout)        :: self           !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   character(*),            intent(in), optional :: geometry_type  !< Geometry type.
   character(:), allocatable                     :: attr           !< Attributes list.

   attr = '' ; if (present(geometry_type)) attr = 'Type="'//trim(adjustl(geometry_type))//'"'
   call self%put_start_tag(name='Geometry', attributes=attr)
   call self%conclude(error)
   endsubroutine open_geometry_tag

   ! grid tag
   subroutine close_grid_tag(self, grid_type, error)
   !< Close `Grid` tag.
   class(xdmf_file_object), intent(inout)        :: self       !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   character(*),            intent(in), optional :: grid_type  !< Grid type.
   character(:), allocatable                     :: grid_type_ !< Grid type, local var.

   grid_type_ = '' ; if (present(grid_type)) grid_type_ = trim(adjustl(grid_type))
   if (grid_type_==XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC) then
      if (self%is_async) then
         ! close asyncrounous collection of async MPI process, update indent
         self%indent = self%indent - 2
      endif
      ! close asyncrounous collection of master MPI process, gather async tags before closing
      call self%join_async_tags
      if (self%myrank==0_I4P) call self%put_async_tags(async_tags=self%async_tags(1:self%async_tags_len))
   endif
   call self%put_end_tag(name='Grid')
   call self%conclude(error)
   endsubroutine close_grid_tag

   subroutine open_grid_tag(self, grid_name, grid_type, grid_collection_type, grid_section, error)
   !< Open `Grid` tag.
   !< @NOTE Grid tag has the following attributes:
   !< ```
   !< ->              default value
   !< Name            (no default)
   !< GridType        Uniform | Collection | Tree | Subset
   !< CollectionType  Spatial | Temporal (Only Meaningful if GridType="Collection")
   !< Section         DataItem | All  (Only Meaningful if GridType="Subset")
   !< ```
   class(xdmf_file_object), intent(inout)        :: self                 !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   character(*),            intent(in), optional :: grid_name            !< Grid name.
   character(*),            intent(in), optional :: grid_type            !< Grid type.
   character(*),            intent(in), optional :: grid_collection_type !< Grid collection type.
   character(*),            intent(in), optional :: grid_section         !< Grid section.
   character(:), allocatable                     :: grid_type_           !< Grid type, local var.
   character(:), allocatable                     :: attr                 !< Attributes list.

   grid_type_ = '' ; if (present(grid_type)) grid_type_ = trim(adjustl(grid_type))
   if (grid_type_==XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION_ASYNC) then
      if (self%is_async) then
         ! asyncrounous collection of async MPI process, just update indent
         self%indent = self%indent + 2
         call self%conclude(error)
         return
      else
         ! asyncrounous collection of master MPI process, convert grid type to standard collection
         grid_type_ = XDMF_PARAMETERS%XDMF_GRID_TYPE_COLLECTION
      endif
   endif
   attr = '' ; if (present(grid_name           )) attr =        'Name="'          //trim(adjustl(grid_name           ))//'"'
               if (present(grid_type           )) attr = attr//' GridType="'      //trim(adjustl(grid_type_          ))//'"'
               if (present(grid_collection_type)) attr = attr//' CollectionType="'//trim(adjustl(grid_collection_type))//'"'
               if (present(grid_section        )) attr = attr//' Section="'       //trim(adjustl(grid_section        ))//'"'
   call self%put_start_tag(name='Grid', attributes=attr)
   call self%conclude(error)
   endsubroutine open_grid_tag

   ! async tags
   subroutine append_async_tags(self, tag_text)
   !< Append a tag to the asyncronous tags buffer, a new line being added after it.
   !<
   !< The buffer capacity grows geometrically and the tag is copied straight into the spare capacity, thus appending costs
   !< `O(len(tag_text))` amortised and allocates only when the buffer is actually grown.
   !<
   !< @NOTE Do **not** go back to `self%async_tags = self%async_tags//tag_text//NL`: that expression re-materialises the whole
   !< accumulated buffer on **every** call, which is `O(N^2)` in the number of tags and, worse, LLVM Flang (amdflang, and so
   !< every ROCm build) places those intermediate character temporaries on the **stack**. The accumulation then dies with
   !< SIGSEGV as soon as the tags outgrow `RLIMIT_STACK`, i.e. after only ~4 MB of tags with the usual 8 MB stack limit.
   class(xdmf_file_object), intent(inout) :: self     !< File handler.
   character(*),            intent(in)    :: tag_text !< Tag text to append.
   character(:), allocatable              :: buffer   !< Grown buffer.
   integer(I8P)                           :: n        !< Bytes to append, trailing new line included.
   integer(I8P)                           :: wanted   !< Wanted buffer capacity.

   n = len(tag_text, kind=I8P) + 1_I8P
   if (.not.allocated(self%async_tags)) self%async_tags_size = 0_I8P
   if (self%async_tags_len + n > self%async_tags_size) then
      wanted = max(2_I8P * self%async_tags_size, self%async_tags_len + n, ASYNC_TAGS_CHUNK)
      if (wanted > ASYNC_TAGS_MAX) then
         call self%note(MOTION_ERROR_TOO_LARGE, 'the XDMF tags of a process exceed '//trim(str(ASYNC_TAGS_MAX))// &
                                                ' bytes, they cannot be gathered by MPI')
         return
      endif
      allocate(character(len=wanted) :: buffer)
      if (self%async_tags_len > 0_I8P) buffer(1:self%async_tags_len) = self%async_tags(1:self%async_tags_len)
      call move_alloc(from=buffer, to=self%async_tags)
      self%async_tags_size = wanted
   endif
   self%async_tags(self%async_tags_len+1_I8P:self%async_tags_len+n-1_I8P) = tag_text
   self%async_tags(self%async_tags_len+n:self%async_tags_len+n) = NL
   self%async_tags_len = self%async_tags_len + n
   endsubroutine append_async_tags

   subroutine put_async_tags(self, async_tags)
   !< Write async tags of other (not mine...) processes.
   class(xdmf_file_object), intent(inout) :: self       !< File handler.
   character(*),            intent(in)    :: async_tags !< Asyncronous tags data.
   integer(I4P)                           :: io         !< IO status.

   if (.not.self%can_write()) return
   write(unit=self%xml, iostat=io) async_tags
   call self%note_io(io)
   endsubroutine put_async_tags

   ! header tag
   subroutine put_header_tag(self)
   !< Write header tag.
   class(xdmf_file_object), intent(inout) :: self   !< File handler.
   type(string)                           :: buffer !< Buffer string.
   integer(I4P)                           :: io     !< IO status.

   if (.not.self%can_write()) return
   if (.not.self%is_async) then
      buffer =         '<?xml version="1.0" encoding="utf-8"?>'//NL
      buffer = buffer//'<Xdmf xmlns:xi="http://www.w3.org/2001/XInclude" Version="3.0">'
      write(unit=self%xml, iostat=io) buffer//NL
      call self%note_io(io)
   endif
   self%indent = 2
   endsubroutine put_header_tag

   ! topolgy tag
   subroutine write_time_tag(self,time_value,time_type,time_dimensions,time_number_type,time_number_precision,time_number_format, &
                             error)
   !< Write `Time` tag.
   !< @NOTE Time tag has the following attributes:
   !< ```
   !< ->        default value
   !< TimeType  Single | HyperSlab | List | Range
   !< Value     (no default - Only valid for TimeType="Single")
   !< ```
   class(xdmf_file_object), intent(inout)        :: self                  !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   character(*),            intent(in)           :: time_value            !< Time value.
   character(*),            intent(in), optional :: time_type             !< Time type.
   character(*),            intent(in), optional :: time_dimensions       !< Time (list) dimensions.
   character(*),            intent(in), optional :: time_number_type      !< Time number type.
   character(*),            intent(in), optional :: time_number_precision !< Time number precision.
   character(*),            intent(in), optional :: time_number_format    !< Time number format.
   character(:), allocatable                     :: time_type_            !< Time type, local var.

   time_type_ = XDMF_PARAMETERS%XDMF_TIME_TYPE_SINGLE ; if (present(time_type)) time_type_ = trim(adjustl(time_type))
   if (time_type_==XDMF_PARAMETERS%XDMF_TIME_TYPE_SINGLE) then
      call self%put_self_closing_tag(name='Time', attributes='Value="'//trim(adjustl(time_value))//'"')
   else
      call self%put_start_tag(name='Time', attributes='TimeType="'//time_type_//'"')
      call self%put_tag(name='DataItem', content=time_value,                                     &
                        attributes=self%dataitem_tag_attr(item_dimensions  = time_dimensions,       &
                                                          number_type      = time_number_type,      &
                                                          number_precision = time_number_precision, &
                                                          number_format    = time_number_format))
      call self%put_end_tag(name='Time')
   endif
   call self%conclude(error)
   endsubroutine write_time_tag

   ! topolgy tag
   subroutine write_topology_tag(self, topology_type, topology_dimensions, error)
   !< Write `Topology` tag.
   !< @NOTE Topology tag has the following attributes:
   !< ```
   !< ->               default value
   !< Name             (no default)
   !< TopologyType     Polyvertex | Polyline | Polygon |
   !<                  Triangle | Quadrilateral | Tetrahedron | Pyramid| Wedge | Hexahedron |
   !<                  Edge_3 | Triangle_6 | Quadrilateral_8 | Tetrahedron_10 | Pyramid_13 |
   !<                  Wedge_15 | Hexahedron_20 |
   !<                  Mixed |
   !<                  2DSMesh | 2DRectMesh | 2DCoRectMesh |
   !<                  3DSMesh | 3DRectMesh | 3DCoRectMesh
   !< NodesPerElement  (no default) Only Important for Polyvertex, Polygon and Polyline
   !< NumberOfElements (no default)
   !<     OR
   !< Dimensions       (no default)
   !< Order            each cell type has its own default
   !< ```
   class(xdmf_file_object), intent(inout) :: self                !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.
   character(*),            intent(in)    :: topology_type       !< Topology type.
   character(*),            intent(in)    :: topology_dimensions !< Topology dimensions.

   call self%put_self_closing_tag(name='Topology', &
                                    attributes='Type="'//trim(adjustl(topology_type))//'" '//&
                                               'Dimensions="'//trim(adjustl(topology_dimensions))//'"')
   call self%conclude(error)
   endsubroutine write_topology_tag

   ! generic tag methods
   function tag_str(self, name, attributes, content)
   !< Return tag as string
   class(xdmf_file_object), intent(inout)        :: self       !< File handler.
   character(*),            intent(in)           :: name       !< Tag name.
   character(*),            intent(in), optional :: attributes !< Tag attributes.
   character(*),            intent(in), optional :: content    !< Tag content.
   character(:), allocatable                     :: tag_str    !< Tas as string.

   self%tag = xml_tag(name=name, attributes_stream=attributes, sanitize_attributes_value=.true., content=content, &
                      indent=self%indent)
   tag_str = self%tag%stringify(is_indented=.true., is_content_indented=.true.)
   endfunction tag_str

   subroutine put_end_tag(self, name)
   !< Write `</tag_name>` end tag.
   class(xdmf_file_object), intent(inout) :: self !< File handler.
   character(*),            intent(in)    :: name !< Tag name.
   integer(I4P) :: io !< IO status.

   if (.not.self%can_write()) return
   self%indent = self%indent - 2
   self%tag = xml_tag(name=name, indent=self%indent)
   if (.not.self%is_async) then
      call self%tag%write(unit=self%xml, iostat=io, is_indented=.true., end_record=NL, only_end=.true.)
      call self%note_io(io)
   else
      call self%append_async_tags(tag_text=self%tag%stringify(is_indented=.true., only_end=.true.))
   endif
   endsubroutine put_end_tag

   subroutine put_self_closing_tag(self, name, attributes)
   !< Write `<tag_name.../>` self closing tag.
   class(xdmf_file_object), intent(inout)        :: self       !< File handler.
   character(*),            intent(in)           :: name       !< Tag name.
   character(*),            intent(in), optional :: attributes !< Tag attributes.
   integer(I4P) :: io !< IO status.

   if (.not.self%can_write()) return
   self%tag = xml_tag(name=name, attributes_stream=attributes, sanitize_attributes_value=.true., indent=self%indent, &
                      is_self_closing=.true.)
   if (.not.self%is_async) then
      call self%tag%write(unit=self%xml, iostat=io, is_indented=.true., end_record=NL)
      call self%note_io(io)
   else
      call self%append_async_tags(tag_text=self%tag%stringify(is_indented=.true.))
   endif
   endsubroutine put_self_closing_tag

   subroutine put_start_tag(self, name, attributes)
   !< Write `<tag_name...>` start tag.
   class(xdmf_file_object), intent(inout)        :: self       !< File handler.
   character(*),            intent(in)           :: name       !< Tag name.
   character(*),            intent(in), optional :: attributes !< Tag attributes.
   integer(I4P) :: io !< IO status.

   if (.not.self%can_write()) return
   self%tag = xml_tag(name=name, attributes_stream=attributes, sanitize_attributes_value=.true., indent=self%indent)
   if (.not.self%is_async) then
      call self%tag%write(unit=self%xml, iostat=io, is_indented=.true., end_record=NL, only_start=.true.)
      call self%note_io(io)
   else
      call self%append_async_tags(tag_text=self%tag%stringify(is_indented=.true., only_start=.true.))
   endif
   self%indent = self%indent + 2
   endsubroutine put_start_tag

   subroutine put_tag(self, name, attributes, content)
   !< Write `<tag_name...>...</tag_name>` tag.
   class(xdmf_file_object), intent(inout)        :: self       !< File handler.
   character(*),            intent(in)           :: name       !< Tag name.
   character(*),            intent(in), optional :: attributes !< Tag attributes.
   character(*),            intent(in), optional :: content    !< Tag content.
   integer(I4P) :: io !< IO status.

   if (.not.self%can_write()) return
   self%tag = xml_tag(name=name, attributes_stream=attributes, sanitize_attributes_value=.true., content=content, &
                      indent=self%indent)
   if (.not.self%is_async) then
      call self%tag%write(unit=self%xml, iostat=io, is_indented=.true., is_content_indented=.true., end_record=NL)
      call self%note_io(io)
   else
      call self%append_async_tags(tag_text=self%tag%stringify(is_indented=.true., is_content_indented=.true.))
   endif
   endsubroutine put_tag

   ! public writers of tags
   subroutine write_async_tags(self, async_tags, error)
   !< Write async tags of other (not mine...) processes.
   class(xdmf_file_object), intent(inout)         :: self       !< File handler.
   character(*),            intent(in)            :: async_tags !< Asyncronous tags data.
   type(motion_error),      intent(out), optional :: error      !< The error: without it a failure stops the program.

   call self%put_async_tags(async_tags=async_tags)
   call self%conclude(error)
   endsubroutine write_async_tags

   subroutine write_header_tag(self, error)
   !< Write header tag.
   class(xdmf_file_object), intent(inout)         :: self  !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.

   call self%put_header_tag
   call self%conclude(error)
   endsubroutine write_header_tag

   subroutine write_end_tag(self, name, error)
   !< Write `</tag_name>` end tag.
   class(xdmf_file_object), intent(inout)         :: self  !< File handler.
   character(*),            intent(in)            :: name  !< Tag name.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.

   call self%put_end_tag(name=name)
   call self%conclude(error)
   endsubroutine write_end_tag

   subroutine write_self_closing_tag(self, name, attributes, error)
   !< Write `<tag_name.../>` self closing tag.
   class(xdmf_file_object), intent(inout)         :: self       !< File handler.
   character(*),            intent(in)            :: name       !< Tag name.
   character(*),            intent(in),  optional :: attributes !< Tag attributes.
   type(motion_error),      intent(out), optional :: error      !< The error: without it a failure stops the program.

   call self%put_self_closing_tag(name=name, attributes=attributes)
   call self%conclude(error)
   endsubroutine write_self_closing_tag

   subroutine write_start_tag(self, name, attributes, error)
   !< Write `<tag_name...>` start tag.
   class(xdmf_file_object), intent(inout)         :: self       !< File handler.
   character(*),            intent(in)            :: name       !< Tag name.
   character(*),            intent(in),  optional :: attributes !< Tag attributes.
   type(motion_error),      intent(out), optional :: error      !< The error: without it a failure stops the program.

   call self%put_start_tag(name=name, attributes=attributes)
   call self%conclude(error)
   endsubroutine write_start_tag

   subroutine write_tag(self, name, attributes, content, error)
   !< Write `<tag_name...>...</tag_name>` tag.
   class(xdmf_file_object), intent(inout)         :: self       !< File handler.
   character(*),            intent(in)            :: name       !< Tag name.
   character(*),            intent(in),  optional :: attributes !< Tag attributes.
   character(*),            intent(in),  optional :: content    !< Tag content.
   type(motion_error),      intent(out), optional :: error      !< The error: without it a failure stops the program.

   call self%put_tag(name=name, attributes=attributes, content=content)
   call self%conclude(error)
   endsubroutine write_tag

   subroutine gather_async_tags(self, error)
   !< Gather async tags: all the processes of the communicator call it.
   class(xdmf_file_object), intent(inout)         :: self  !< File handler.
   type(motion_error),      intent(out), optional :: error !< The error: without it a failure stops the program.

   call self%join_async_tags
   call self%conclude(error)
   endsubroutine gather_async_tags

   function can_write(self)
   !< Return true if tags can be written: to the file, or to the tags that the first process will gather. If not, it is noted.
   class(xdmf_file_object), intent(inout) :: self      !< File handler.
   logical                                :: can_write !< Tags can be written.

   can_write = self%is_async .or. self%xml /= 0_I4P
   if (.not.can_write) call self%note(MOTION_ERROR_STATE, 'the XDMF file is not open')
   endfunction can_write

   subroutine note_io(self, io)
   !< Note the failure of a write to the XDMF file.
   class(xdmf_file_object), intent(inout) :: self !< File handler.
   integer(I4P),            intent(in)    :: io   !< IO status.

   if (io /= 0_I4P) call self%note(MOTION_ERROR_IO, self%filename%chars()//': cannot be written')
   endsubroutine note_io

   ! MPI methods
   subroutine join_async_tags(self)
   !< Gather async tags.
   !< @NOTE master process (myrank==0) gather the asyncronous tags of other MPI procs and save them
   !< into its own async_tags string.
   class(xdmf_file_object), intent(inout) :: self               !< File handler.
   integer(I4P)                           :: my_async_tags_len  !< Length of my async tags.
   integer(I8P)                           :: all_async_tags_len !< Length of all async tags, total lenght.
   integer(I4P), allocatable              :: recvcounts(:)      !< Size of chars from other processes.
   integer(I4P), allocatable              :: offset(:)          !< Offset in receive buffer.
   character(:), allocatable              :: recvbuf            !< Receive buffer.
   integer(I8P)                           :: my_len             !< Length of my async tags, 64 bits.
   integer(I4P)                           :: mpi_error_         !< MPI status.
   integer(I4P)                           :: i                  !< Counter.

   if (.not.allocated(self%async_tags)) then ! nothing has been appended, normalize the buffer
      self%async_tags = ''
      self%async_tags_len = 0_I8P
      self%async_tags_size = 0_I8P
   endif

   if (self%procs_number==1) return ! no multi MPI procs, nothing to gather

   call MPI_BARRIER(self%comm, mpi_error_) ! all MPI procs must close their XDMF async tags

   ! the gathered tags must be addressable by the 32 bits integer offsets/counts of MPI_GATHERV: every process knows the total,
   ! so that all of them give up, or none
   my_len = self%async_tags_len
   call MPI_ALLREDUCE(my_len, all_async_tags_len, 1_I4P, MPI_INTEGER8, MPI_SUM, self%comm, mpi_error_)
   if (all_async_tags_len > ASYNC_TAGS_MAX) then
      call self%note(MOTION_ERROR_TOO_LARGE, 'the XDMF tags of all the processes are '//trim(str(all_async_tags_len, .true.))// &
                                             ' bytes, more than the '//trim(str(ASYNC_TAGS_MAX, .true.))//' that MPI can gather')
      return
   endif
   ! gather all async tags lengths
   my_async_tags_len = int(self%async_tags_len, I4P) ! safe, `append_async_tags` caps the buffer at `ASYNC_TAGS_MAX`
   allocate(recvcounts(self%procs_number))
   allocate(offset(self%procs_number))
   call MPI_GATHER(my_async_tags_len, 1_I4P, MPI_INTEGER, recvcounts, 1_I4P, MPI_INTEGER, 0_I4P, self%comm, mpi_error_)
   ! compute the offsets
   if (self%myrank == 0_I4P) then
      offset(1) = 0_I4P
      do i = 2, self%procs_number
         offset(i) = offset(i-1) + recvcounts(i-1)
      enddo
      allocate(character(len=all_async_tags_len) :: recvbuf)
   else
      allocate(character(len=1) :: recvbuf)
   endif
   ! gather async tags
   call MPI_GATHERV(self%async_tags(1:self%async_tags_len), my_async_tags_len, MPI_CHARACTER, &
                    recvbuf, recvcounts, offset, MPI_CHARACTER, &
                    0_I4P, self%comm, mpi_error_)
   if (self%myrank==0_I4P) then
      self%async_tags_len = all_async_tags_len
      self%async_tags_size = all_async_tags_len
      call move_alloc(from=recvbuf, to=self%async_tags) ! avoids copying the whole gathered buffer
   endif
   endsubroutine join_async_tags
endmodule motion_xdmf_file_object
