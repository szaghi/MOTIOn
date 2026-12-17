   ! MOTIOn, HDF5 load/save dataset agnostic implementation, for a kind (KKP)
   !
   ! An array that is not contiguous goes through a copy made here: nvfortran 26.9 does not pack an assumed-shape argument handed on
   ! to a contiguous one, and the dataset would hold the neighbours of a section.
   subroutine LOAD_KKP(self, dset_name, nd, dset, failure)
   !< Load a dataset into the elements of an array of another shape.
   class(hdf5_file_object), intent(inout)                     :: self                 !< File handler.
   character(*),            intent(in)                        :: dset_name            !< Dataset name.
   integer(I8P),            intent(in)                        :: nd(:)                !< Dimensions of the dataset.
   VARTYPE(KKP),            intent(inout), contiguous, target :: dset(:)              !< Elements.
   type(hdf5_error),        intent(inout)                     :: failure              !< The error.
   VARTYPE(KKP), pointer, contiguous :: p2(:,:) !< The elements with 2 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p3(:,:,:) !< The elements with 3 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p4(:,:,:,:) !< The elements with 4 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p5(:,:,:,:,:) !< The elements with 5 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p6(:,:,:,:,:,:) !< The elements with 6 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p7(:,:,:,:,:,:,:) !< The elements with 7 dimensions.
   select case(size(nd))
   case(0)
      call self%hdf5%read(dset_name, dset(1), failure)
   case(1)
      call self%hdf5%read(dset_name, dset, failure)
   case(2)
      p2(1:nd(1),1:nd(2)) => dset
      call self%hdf5%read(dset_name, p2, failure)
   case(3)
      p3(1:nd(1),1:nd(2),1:nd(3)) => dset
      call self%hdf5%read(dset_name, p3, failure)
   case(4)
      p4(1:nd(1),1:nd(2),1:nd(3),1:nd(4)) => dset
      call self%hdf5%read(dset_name, p4, failure)
   case(5)
      p5(1:nd(1),1:nd(2),1:nd(3),1:nd(4),1:nd(5)) => dset
      call self%hdf5%read(dset_name, p5, failure)
   case(6)
      p6(1:nd(1),1:nd(2),1:nd(3),1:nd(4),1:nd(5),1:nd(6)) => dset
      call self%hdf5%read(dset_name, p6, failure)
   case(7)
      p7(1:nd(1),1:nd(2),1:nd(3),1:nd(4),1:nd(5),1:nd(6),1:nd(7)) => dset
      call self%hdf5%read(dset_name, p7, failure)
   endselect
   endsubroutine LOAD_KKP

   subroutine SAVE_KKP(self, dset_name, nd, dset, level, failure)
   !< Save the first elements of an array with other dimensions.
   class(hdf5_file_object), intent(inout)                  :: self                 !< File handler.
   character(*),            intent(in)                     :: dset_name            !< Dataset name.
   integer(I8P),            intent(in)                     :: nd(:)                !< Dimensions of the dataset.
   VARTYPE(KKP),            intent(in), contiguous, target :: dset(:)              !< Elements.
   integer(I4P),            intent(in)                     :: level                !< Level of compression.
   type(hdf5_error),        intent(inout)                  :: failure              !< The error.
   VARTYPE(KKP), pointer, contiguous :: p2(:,:) !< The elements with 2 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p3(:,:,:) !< The elements with 3 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p4(:,:,:,:) !< The elements with 4 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p5(:,:,:,:,:) !< The elements with 5 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p6(:,:,:,:,:,:) !< The elements with 6 dimensions.
   VARTYPE(KKP), pointer, contiguous :: p7(:,:,:,:,:,:,:) !< The elements with 7 dimensions.
   select case(size(nd))
   case(0)
      call self%hdf5%write(dset_name, dset(1), failure)
   case(1)
      call self%hdf5%write(dset_name, dset(1:nd(1)), failure, compression=level)
   case(2)
      p2(1:nd(1),1:nd(2)) => dset(1:product(nd))
      call self%hdf5%write(dset_name, p2, failure, compression=level)
   case(3)
      p3(1:nd(1),1:nd(2),1:nd(3)) => dset(1:product(nd))
      call self%hdf5%write(dset_name, p3, failure, compression=level)
   case(4)
      p4(1:nd(1),1:nd(2),1:nd(3),1:nd(4)) => dset(1:product(nd))
      call self%hdf5%write(dset_name, p4, failure, compression=level)
   case(5)
      p5(1:nd(1),1:nd(2),1:nd(3),1:nd(4),1:nd(5)) => dset(1:product(nd))
      call self%hdf5%write(dset_name, p5, failure, compression=level)
   case(6)
      p6(1:nd(1),1:nd(2),1:nd(3),1:nd(4),1:nd(5),1:nd(6)) => dset(1:product(nd))
      call self%hdf5%write(dset_name, p6, failure, compression=level)
   case(7)
      p7(1:nd(1),1:nd(2),1:nd(3),1:nd(4),1:nd(5),1:nd(6),1:nd(7)) => dset(1:product(nd))
      call self%hdf5%write(dset_name, p7, failure, compression=level)
   endselect
   endsubroutine SAVE_KKP

   subroutine SAVE_ONCE_KKP(self, dset_name, nd, dset, error)
   !< Save a dataset that the file has once, kind KKP.
   class(hdf5_file_object), intent(inout)         :: self      !< File handler.
   character(*),            intent(in)            :: dset_name !< Dataset name.
   integer(I8P),            intent(in)            :: nd(:)     !< Its dimensions: none for a scalar.
   VARTYPE(KKP),            intent(in), contiguous, target :: dset(:) !< Its elements.
   type(motion_error),      intent(out), optional :: error     !< The error: without it a failure stops the program.
   type(hdf5_error)                               :: failure   !< The error, local var.
#ifdef MOTION_SHARED_FILE
   VARTYPE(KKP), parameter                        :: mold=0    !< A number of this kind.
#endif

   if (.not.self%is_writing()) then
      call failure%set(HDF5_ERROR_STATE, 'the file is not open to be written')
   elseif (size(nd) > 7 .or. product(nd) /= size(dset, kind=I8P)) then
      call failure%set(HDF5_ERROR_SHAPE, dset_name//': '//trim(str(size(dset), .true.))//' elements do not fill '// &
                                         trim(str(size(nd), .true.))//' dimensions, 7 at most, of '// &
                                         trim(str(product(nd), .true.)))
   else
#ifdef MOTION_SHARED_FILE
      if (self%is_shared) call self%hdf5%declare(dset_name, mold, nd, failure, owner=0_I4P)
#endif
      if (.not.failure%failed() .and. (.not.self%is_shared .or. self%myrank == 0_I4P)) &
         call SAVE_KKP(self, dset_name, nd, dset, 0_I4P, failure)
   endif
   call self%report_save(failure, error)
   endsubroutine SAVE_ONCE_KKP

   subroutine LOAD_DATASET_KKP_0D(self, dset_name, dset, error)
   !< Load dataset in dataspace, kind KKP, rank 0D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   VARTYPE(KKP),            intent(inout) :: dset      !< Dataset.
   VARTYPE(KKP)                           :: dset_(1)  !< Dataset, local var.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions of the dataset.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.

   call find_dims(self, dset_name, 1_I8P, dims, failure)
   if (.not.failure%failed()) call LOAD_KKP(self, trim(adjustl(dset_name)), dims, dset_, failure)
   if (.not.failure%failed()) dset = dset_(1)
   call self%report(failure, error)
   endsubroutine LOAD_DATASET_KKP_0D

   subroutine LOAD_DATASET_KKP_1D(self, dset_name, nd, dset, error)
   !< Load dataset in dataspace, kind KKP, rank 1D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(inout) :: dset(:) !< Dataset.
   VARTYPE(KKP), allocatable              :: flat(:)   !< Its elements.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions in the file: the ones that count.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.

   call find_dims(self, dset_name, size(dset, kind=I8P), dims, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%read(trim(adjustl(dset_name)), dset, failure)
      else
         allocate(flat(size(dset, kind=I8P)))
         call LOAD_KKP(self, trim(adjustl(dset_name)), dims, flat, failure)
         if (.not.failure%failed()) dset = reshape(flat, shape(dset))
      endif
   endif
   call self%report(failure, error)
   endsubroutine LOAD_DATASET_KKP_1D

   subroutine LOAD_DATASET_KKP_2D(self, dset_name, nd, dset, error)
   !< Load dataset in dataspace, kind KKP, rank 2D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(inout) :: dset(:,:) !< Dataset.
   VARTYPE(KKP), allocatable              :: flat(:)   !< Its elements.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions in the file: the ones that count.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.

   call find_dims(self, dset_name, size(dset, kind=I8P), dims, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%read(trim(adjustl(dset_name)), dset, failure)
      else
         allocate(flat(size(dset, kind=I8P)))
         call LOAD_KKP(self, trim(adjustl(dset_name)), dims, flat, failure)
         if (.not.failure%failed()) dset = reshape(flat, shape(dset))
      endif
   endif
   call self%report(failure, error)
   endsubroutine LOAD_DATASET_KKP_2D

   subroutine LOAD_DATASET_KKP_3D(self, dset_name, nd, dset, error)
   !< Load dataset in dataspace, kind KKP, rank 3D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(inout) :: dset(:,:,:) !< Dataset.
   VARTYPE(KKP), allocatable              :: flat(:)   !< Its elements.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions in the file: the ones that count.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.

   call find_dims(self, dset_name, size(dset, kind=I8P), dims, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%read(trim(adjustl(dset_name)), dset, failure)
      else
         allocate(flat(size(dset, kind=I8P)))
         call LOAD_KKP(self, trim(adjustl(dset_name)), dims, flat, failure)
         if (.not.failure%failed()) dset = reshape(flat, shape(dset))
      endif
   endif
   call self%report(failure, error)
   endsubroutine LOAD_DATASET_KKP_3D

   subroutine LOAD_DATASET_KKP_4D(self, dset_name, nd, dset, error)
   !< Load dataset in dataspace, kind KKP, rank 4D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(inout) :: dset(:,:,:,:) !< Dataset.
   VARTYPE(KKP), allocatable              :: flat(:)   !< Its elements.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions in the file: the ones that count.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.

   call find_dims(self, dset_name, size(dset, kind=I8P), dims, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%read(trim(adjustl(dset_name)), dset, failure)
      else
         allocate(flat(size(dset, kind=I8P)))
         call LOAD_KKP(self, trim(adjustl(dset_name)), dims, flat, failure)
         if (.not.failure%failed()) dset = reshape(flat, shape(dset))
      endif
   endif
   call self%report(failure, error)
   endsubroutine LOAD_DATASET_KKP_4D

   subroutine LOAD_DATASET_KKP_5D(self, dset_name, nd, dset, error)
   !< Load dataset in dataspace, kind KKP, rank 5D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(inout) :: dset(:,:,:,:,:) !< Dataset.
   VARTYPE(KKP), allocatable              :: flat(:)   !< Its elements.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions in the file: the ones that count.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.

   call find_dims(self, dset_name, size(dset, kind=I8P), dims, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%read(trim(adjustl(dset_name)), dset, failure)
      else
         allocate(flat(size(dset, kind=I8P)))
         call LOAD_KKP(self, trim(adjustl(dset_name)), dims, flat, failure)
         if (.not.failure%failed()) dset = reshape(flat, shape(dset))
      endif
   endif
   call self%report(failure, error)
   endsubroutine LOAD_DATASET_KKP_5D

   subroutine LOAD_DATASET_KKP_6D(self, dset_name, nd, dset, error)
   !< Load dataset in dataspace, kind KKP, rank 6D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(inout) :: dset(:,:,:,:,:,:) !< Dataset.
   VARTYPE(KKP), allocatable              :: flat(:)   !< Its elements.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions in the file: the ones that count.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.

   call find_dims(self, dset_name, size(dset, kind=I8P), dims, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%read(trim(adjustl(dset_name)), dset, failure)
      else
         allocate(flat(size(dset, kind=I8P)))
         call LOAD_KKP(self, trim(adjustl(dset_name)), dims, flat, failure)
         if (.not.failure%failed()) dset = reshape(flat, shape(dset))
      endif
   endif
   call self%report(failure, error)
   endsubroutine LOAD_DATASET_KKP_6D

   subroutine LOAD_DATASET_KKP_7D(self, dset_name, nd, dset, error)
   !< Load dataset in dataspace, kind KKP, rank 7D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(inout) :: dset(:,:,:,:,:,:,:) !< Dataset.
   VARTYPE(KKP), allocatable              :: flat(:)   !< Its elements.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions in the file: the ones that count.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.

   call find_dims(self, dset_name, size(dset, kind=I8P), dims, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%read(trim(adjustl(dset_name)), dset, failure)
      else
         allocate(flat(size(dset, kind=I8P)))
         call LOAD_KKP(self, trim(adjustl(dset_name)), dims, flat, failure)
         if (.not.failure%failed()) dset = reshape(flat, shape(dset))
      endif
   endif
   call self%report(failure, error)
   endsubroutine LOAD_DATASET_KKP_7D

   subroutine SAVE_DATASET_KKP_0D(self, dset_name, dset, error)
   !< Save dataset in dataspace, kind KKP, rank 0D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   VARTYPE(KKP),            intent(in)    :: dset      !< Dataset.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions of the dataset.
   integer(I4P)                           :: level     !< Level of compression.

   call save_dims(self, [1_I8P], storage_size(dset) / 8_I4P, dims, level, failure)
   if (.not.failure%failed()) call SAVE_KKP(self, trim(adjustl(dset_name)), dims, [dset], level, failure)
   call self%report_save(failure, error)
   endsubroutine SAVE_DATASET_KKP_0D

   subroutine SAVE_DATASET_KKP_1D(self, dset_name, nd, dset, error)
   !< Save dataset in dataspace, kind KKP, rank 1D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd        !< Dataspace datasets dimension.
   VARTYPE(KKP),            intent(in)    :: dset(:) !< Dataset.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions of the dataset.
   integer(I4P)                           :: level     !< Level of compression.

   call save_dims(self, shape(dset, kind=I8P), storage_size(dset) / 8_I4P, dims, level, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%write(trim(adjustl(dset_name)), dset, failure, compression=level)
      else
         call SAVE_KKP(self, trim(adjustl(dset_name)), dims, reshape(dset, [size(dset, kind=I8P)]), level, failure)
      endif
   endif
   call self%report_save(failure, error)
   endsubroutine SAVE_DATASET_KKP_1D

   subroutine SAVE_DATASET_KKP_2D(self, dset_name, nd, dset, error)
   !< Save dataset in dataspace, kind KKP, rank 2D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(in)    :: dset(:,:) !< Dataset.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions of the dataset.
   integer(I4P)                           :: level     !< Level of compression.

   call save_dims(self, shape(dset, kind=I8P), storage_size(dset) / 8_I4P, dims, level, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%write(trim(adjustl(dset_name)), dset, failure, compression=level)
      else
         call SAVE_KKP(self, trim(adjustl(dset_name)), dims, reshape(dset, [size(dset, kind=I8P)]), level, failure)
      endif
   endif
   call self%report_save(failure, error)
   endsubroutine SAVE_DATASET_KKP_2D

   subroutine SAVE_DATASET_KKP_3D(self, dset_name, nd, dset, error)
   !< Save dataset in dataspace, kind KKP, rank 3D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(in)    :: dset(:,:,:) !< Dataset.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions of the dataset.
   integer(I4P)                           :: level     !< Level of compression.

   call save_dims(self, shape(dset, kind=I8P), storage_size(dset) / 8_I4P, dims, level, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%write(trim(adjustl(dset_name)), dset, failure, compression=level)
      else
         call SAVE_KKP(self, trim(adjustl(dset_name)), dims, reshape(dset, [size(dset, kind=I8P)]), level, failure)
      endif
   endif
   call self%report_save(failure, error)
   endsubroutine SAVE_DATASET_KKP_3D

   subroutine SAVE_DATASET_KKP_4D(self, dset_name, nd, dset, error)
   !< Save dataset in dataspace, kind KKP, rank 4D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(in)    :: dset(:,:,:,:) !< Dataset.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions of the dataset.
   integer(I4P)                           :: level     !< Level of compression.

   call save_dims(self, shape(dset, kind=I8P), storage_size(dset) / 8_I4P, dims, level, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%write(trim(adjustl(dset_name)), dset, failure, compression=level)
      else
         call SAVE_KKP(self, trim(adjustl(dset_name)), dims, reshape(dset, [size(dset, kind=I8P)]), level, failure)
      endif
   endif
   call self%report_save(failure, error)
   endsubroutine SAVE_DATASET_KKP_4D

   subroutine SAVE_DATASET_KKP_5D(self, dset_name, nd, dset, error)
   !< Save dataset in dataspace, kind KKP, rank 5D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(in)    :: dset(:,:,:,:,:) !< Dataset.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions of the dataset.
   integer(I4P)                           :: level     !< Level of compression.

   call save_dims(self, shape(dset, kind=I8P), storage_size(dset) / 8_I4P, dims, level, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%write(trim(adjustl(dset_name)), dset, failure, compression=level)
      else
         call SAVE_KKP(self, trim(adjustl(dset_name)), dims, reshape(dset, [size(dset, kind=I8P)]), level, failure)
      endif
   endif
   call self%report_save(failure, error)
   endsubroutine SAVE_DATASET_KKP_5D

   subroutine SAVE_DATASET_KKP_6D(self, dset_name, nd, dset, error)
   !< Save dataset in dataspace, kind KKP, rank 6D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(in)    :: dset(:,:,:,:,:,:) !< Dataset.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions of the dataset.
   integer(I4P)                           :: level     !< Level of compression.

   call save_dims(self, shape(dset, kind=I8P), storage_size(dset) / 8_I4P, dims, level, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%write(trim(adjustl(dset_name)), dset, failure, compression=level)
      else
         call SAVE_KKP(self, trim(adjustl(dset_name)), dims, reshape(dset, [size(dset, kind=I8P)]), level, failure)
      endif
   endif
   call self%report_save(failure, error)
   endsubroutine SAVE_DATASET_KKP_6D

   subroutine SAVE_DATASET_KKP_7D(self, dset_name, nd, dset, error)
   !< Save dataset in dataspace, kind KKP, rank 7D.
   class(hdf5_file_object), intent(inout) :: self      !< File handler.
   character(*),            intent(in)    :: dset_name !< Dataset name.
   integer(I8P),            intent(in)    :: nd(:)     !< Dataspace datasets dimensions.
   VARTYPE(KKP),            intent(in)    :: dset(:,:,:,:,:,:,:) !< Dataset.
   type(motion_error), intent(out), optional :: error  !< The error: without it a failure stops the program.
   type(hdf5_error)                       :: failure   !< The error, local var.
   integer(I8P), allocatable              :: dims(:)   !< Dimensions of the dataset.
   integer(I4P)                           :: level     !< Level of compression.

   call save_dims(self, shape(dset, kind=I8P), storage_size(dset) / 8_I4P, dims, level, failure)
   if (.not.failure%failed()) then
      if (is_same(dims, shape(dset, kind=I8P)) .and. is_contiguous(dset)) then
         call self%hdf5%write(trim(adjustl(dset_name)), dset, failure, compression=level)
      else
         call SAVE_KKP(self, trim(adjustl(dset_name)), dims, reshape(dset, [size(dset, kind=I8P)]), level, failure)
      endif
   endif
   call self%report_save(failure, error)
   endsubroutine SAVE_DATASET_KKP_7D
#undef KKP
#undef VARTYPE
#undef LOAD_DATASET_KKP_0D
#undef LOAD_DATASET_KKP_1D
#undef LOAD_DATASET_KKP_2D
#undef LOAD_DATASET_KKP_3D
#undef LOAD_DATASET_KKP_4D
#undef LOAD_DATASET_KKP_5D
#undef LOAD_DATASET_KKP_6D
#undef LOAD_DATASET_KKP_7D
#undef SAVE_DATASET_KKP_0D
#undef SAVE_DATASET_KKP_1D
#undef SAVE_DATASET_KKP_2D
#undef SAVE_DATASET_KKP_3D
#undef SAVE_DATASET_KKP_4D
#undef SAVE_DATASET_KKP_5D
#undef SAVE_DATASET_KKP_6D
#undef SAVE_DATASET_KKP_7D
#undef LOAD_KKP
#undef SAVE_KKP
#undef SAVE_ONCE_KKP
