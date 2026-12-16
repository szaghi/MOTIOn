   ! MOTIOn test, the datasets of a kind (KKP), rank 0 to 7: included once for each kind
   subroutine SAVE_ALL
   !< Write a dataset of each rank.
   VARTYPE(KKP)   :: x(288) !< The elements.
   VARTYPE(KKP)   :: y(5,4,3,2) !< An array to take a section of.
   integer(int64) :: j      !< Counter.

   do j = 1_int64, 288_int64
      x(j) = CONVERT(mod(7_int64 * j + rank, 100_int64) - 50_int64, KKP)
   enddo
   call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[1_int64])
   call file_%save_dataset(dset_name=NAME//'_0', dset=x(5))
   call file_%close_dspace
   call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=N(1:1))
   call file_%save_dataset(dset_name=NAME//'_1', nd=N(1), dset=x(1:2))
   call file_%close_dspace
   call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=N(1:2))
   call file_%save_dataset(dset_name=NAME//'_2', nd=N(1:2), dset=reshape(x(1:6), [2,3]))
   call file_%close_dspace
   call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=N(1:3))
   call file_%save_dataset(dset_name=NAME//'_3', nd=N(1:3), dset=reshape(x(1:24), [2,3,4]))
   call file_%close_dspace
   call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=N(1:4))
   call file_%save_dataset(dset_name=NAME//'_4', nd=N(1:4), dset=reshape(x(1:48), [2,3,4,2]))
   call file_%close_dspace
   call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=N(1:5))
   call file_%save_dataset(dset_name=NAME//'_5', nd=N(1:5), dset=reshape(x(1:48), [2,3,4,2,1]))
   call file_%close_dspace
   call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=N(1:6))
   call file_%save_dataset(dset_name=NAME//'_6', nd=N(1:6), dset=reshape(x(1:144), [2,3,4,2,1,3]))
   call file_%close_dspace
   call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=N(1:7))
   call file_%save_dataset(dset_name=NAME//'_7', nd=N(1:7), dset=reshape(x(1:288), [2,3,4,2,1,3,2]))
   call file_%close_dspace
   y = reshape(x(1:120), [5, 4, 3, 2])
   call file_%open_dspace(dataspace_type=HDF5_PARAMETERS%HDF5_DATASPACE_TYPE_SIMPLE, nd=[3_int64, 2_int64, 3_int64, 2_int64])
   call file_%save_dataset(dset_name=NAME//'_section', nd=[3_int64, 2_int64, 3_int64, 2_int64], dset=y(2:4,1:3:2,:,:))
   call file_%close_dspace
   endsubroutine SAVE_ALL

   subroutine LOAD_ALL
   !< Load the dataset of each rank and compare it.
   VARTYPE(KKP)   :: x(288) !< The elements.
   VARTYPE(KKP)   :: y0     !< A value.
   VARTYPE(KKP)   :: y(5,4,3,2) !< An array to load a section of.
   VARTYPE(KKP)   :: z(5,4,3,2) !< The same, as it was saved.
   VARTYPE(KKP)   :: y1(2) !< An array.
   VARTYPE(KKP)   :: y2(2,3) !< An array.
   VARTYPE(KKP)   :: y3(2,3,4) !< An array.
   VARTYPE(KKP)   :: y4(2,3,4,2) !< An array.
   VARTYPE(KKP)   :: y5(2,3,4,2,1) !< An array.
   VARTYPE(KKP)   :: y6(2,3,4,2,1,3) !< An array.
   VARTYPE(KKP)   :: y7(2,3,4,2,1,3,2) !< An array.
   integer(int64) :: j      !< Counter.

   do j = 1_int64, 288_int64
      x(j) = CONVERT(mod(7_int64 * j + rank, 100_int64) - 50_int64, KKP)
   enddo
   call file_%load_dataset(dset_name=NAME//'_0', dset=y0)
   call check(file_%error == 0_I4P .and. y0 == x(5), NAME//' rank 0')
   call file_%load_dataset(dset_name=NAME//'_1', nd=N(1:1), dset=y1)
   call check(file_%error == 0_I4P .and. all(reshape(y1, [2]) == x(1:2)), NAME//' rank 1')
   call file_%load_dataset(dset_name=NAME//'_2', nd=N(1:2), dset=y2)
   call check(file_%error == 0_I4P .and. all(reshape(y2, [6]) == x(1:6)), NAME//' rank 2')
   call file_%load_dataset(dset_name=NAME//'_3', nd=N(1:3), dset=y3)
   call check(file_%error == 0_I4P .and. all(reshape(y3, [24]) == x(1:24)), NAME//' rank 3')
   call file_%load_dataset(dset_name=NAME//'_4', nd=N(1:4), dset=y4)
   call check(file_%error == 0_I4P .and. all(reshape(y4, [48]) == x(1:48)), NAME//' rank 4')
   call file_%load_dataset(dset_name=NAME//'_5', nd=N(1:5), dset=y5)
   call check(file_%error == 0_I4P .and. all(reshape(y5, [48]) == x(1:48)), NAME//' rank 5')
   call file_%load_dataset(dset_name=NAME//'_6', nd=N(1:6), dset=y6)
   call check(file_%error == 0_I4P .and. all(reshape(y6, [144]) == x(1:144)), NAME//' rank 6')
   call file_%load_dataset(dset_name=NAME//'_7', nd=N(1:7), dset=y7)
   call check(file_%error == 0_I4P .and. all(reshape(y7, [288]) == x(1:288)), NAME//' rank 7')
   y = 1
   z = reshape(x(1:120), [5, 4, 3, 2])
   call file_%load_dataset(dset_name=NAME//'_section', nd=[3_int64, 2_int64, 3_int64, 2_int64], dset=y(2:4,1:3:2,:,:))
   call check(file_%error == 0_I4P .and. all(y(2:4,1:3:2,:,:) == z(2:4,1:3:2,:,:)), NAME//' section')
   y(2:4,1:3:2,:,:) = 1
   call check(all(y == 1), NAME//' around a section')
   endsubroutine LOAD_ALL
#undef KKP
#undef VARTYPE
#undef CONVERT
#undef NAME
#undef SAVE_ALL
#undef LOAD_ALL
