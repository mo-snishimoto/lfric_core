!-----------------------------------------------------------------------------
! (C) Crown copyright Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------

!> @brief Calculate dz/dx1, dz/dx2 and (dz/dx3) / detj at Wtheta points
!> @details Calculate the derivatives of height with respect to the computational
!!          coordinates at Wtheta points.
module sci_calc_dzdx_at_wtheta_kernel_mod

  use argument_mod,          only: arg_type, func_type,                        &
                                   GH_FIELD, GH_REAL,                          &
                                   GH_READ, GH_WRITE,                          &
                                   CELL_COLUMN,                                &
                                   ANY_SPACE_9,                                &
                                   GH_DIFF_BASIS,                              &
                                   GH_EVALUATOR
  use constants_mod,         only: r_def, i_def
  use fs_continuity_mod,     only: W2, Wtheta
  use kernel_mod,            only: kernel_type
  use reference_element_mod, only: B

  implicit none

  private

  !---------------------------------------------------------------------------
  ! Public types
  !---------------------------------------------------------------------------
  !> The type declaration for the kernel. Contains the metadata needed by the
  !> Psy layer.
  type, public, extends(kernel_type) :: sci_calc_dzdx_at_wtheta_kernel_type
    private
    type(arg_type) :: meta_args(5) = (/                                        &
         arg_type(GH_FIELD, GH_REAL, GH_WRITE, Wtheta),                        & ! dzdx1
         arg_type(GH_FIELD, GH_REAL, GH_WRITE, Wtheta),                        & ! dzdx2
         arg_type(GH_FIELD, GH_REAL, GH_WRITE, Wtheta),                        & ! dzdx3_ov_detj
         arg_type(GH_FIELD, GH_REAL, GH_READ,  W2),                            & ! detj_above
         arg_type(GH_FIELD, GH_REAL, GH_READ,  ANY_SPACE_9)                    & ! chi3
         /)
    type(func_type) :: meta_funcs(1) = (/                                      &
         func_type(ANY_SPACE_9, GH_DIFF_BASIS)                                 &
         /)
    integer :: operates_on = CELL_COLUMN
    integer :: gh_shape = GH_EVALUATOR
  contains
    procedure, nopass :: sci_calc_dzdx_at_wtheta_code
  end type

  !---------------------------------------------------------------------------
  ! Contained functions/subroutines
  !---------------------------------------------------------------------------
  public :: sci_calc_dzdx_at_wtheta_code

contains

!> @brief Calculate dz/dx1, dz/dx2 and (dz/dx3) / detj at Wtheta points
!! @param[in]     nlayers        Number of layers
!! @param[in,out] dzdx1          dz/dx1 at Wtheta points
!! @param[in,out] dzdx2          dz/dx2 at Wtheta points
!! @param[in,out] dzdx3_ov_detj  dz/dx3 divided by detj at Wtheta points
!! @param[in]     detj_above     Jacobian at the cell interface above each cell
!! @param[in]     chi3           Third coordinate field in Wchi
!! @param[in]     ndf_wt         Number of DOFs for Wtheta space
!! @param[in]     undf_wt        Number of unique DOFs for Wtheta space
!! @param[in]     map_wt         DoF map for Wtheta
!! @param[in]     ndf_w2         Number of DOFs for W2 space
!! @param[in]     undf_w2        Number of unique DOFs for W2 space
!! @param[in]     map_w2         DoF map for W2
!! @param[in]     ndf_wx         Number of DOFs for Wchi space
!! @param[in]     undf_wx        Number of unique DOFs for Wchi space
!! @param[in]     map_wx         DoF map for Wchi
!! @param[in]     diff_basis_wx  Differential basis functions for Wchi
!!                               evaluated at Wtheta DoFs
subroutine sci_calc_dzdx_at_wtheta_code(nlayers,                               &
                                        dzdx1,                                 &
                                        dzdx2,                                 &
                                        dzdx3_ov_detj,                         &
                                        detj_above,                            &
                                        chi3,                                  &
                                        ndf_wt, undf_wt, map_wt,               &
                                        ndf_w2, undf_w2, map_w2,               &
                                        ndf_wx, undf_wx, map_wx,               &
                                        diff_basis_wx                          &
                                       )
  implicit none

  ! Arguments
  integer(kind=i_def), intent(in) :: nlayers
  integer(kind=i_def), intent(in) :: ndf_wt, undf_wt
  integer(kind=i_def), intent(in) :: map_wt(ndf_wt)
  integer(kind=i_def), intent(in) :: ndf_w2, undf_w2
  integer(kind=i_def), intent(in) :: map_w2(ndf_w2)
  integer(kind=i_def), intent(in) :: ndf_wx, undf_wx
  integer(kind=i_def), intent(in) :: map_wx(ndf_wx)

  real(kind=r_def), dimension(undf_wt),         intent(inout) :: dzdx1
  real(kind=r_def), dimension(undf_wt),         intent(inout) :: dzdx2
  real(kind=r_def), dimension(undf_wt),         intent(inout) :: dzdx3_ov_detj
  real(kind=r_def), dimension(undf_w2),         intent(in)    :: detj_above
  real(kind=r_def), dimension(undf_wx),         intent(in)    :: chi3
  real(kind=r_def), dimension(3,ndf_wx,ndf_wt), intent(in)    :: diff_basis_wx

  ! Internal variables
  integer(kind=i_def) :: df, idxs, idxe
  integer(kind=i_def), parameter :: bt = 1, tp = 2

  idxs = map_wt(bt)
  idxe = map_wt(bt) + nlayers
  dzdx1(idxs:idxe) = 0.0_r_def
  dzdx2(idxs:idxe) = 0.0_r_def
  dzdx3_ov_detj(idxs:idxe) = 0.0_r_def

  ! Calculate dz/dx[12] and (dz/dx3) / detj at the cell interface
  ! dz/dx3 and detj are discontinuous at the cell interface
  ! But their ratio is continuous, so it can be stored in a single Wtheta field.
  do df = 1, ndf_wx
    idxs = map_wx(df)
    idxe = map_wx(df) + nlayers - 1
    dzdx1(map_wt(bt):map_wt(bt)+nlayers-1) = dzdx1(map_wt(bt):map_wt(bt)+nlayers-1) + &
      chi3(idxs:idxe)*diff_basis_wx(1, df, bt)
    dzdx2(map_wt(bt):map_wt(bt)+nlayers-1) = dzdx2(map_wt(bt):map_wt(bt)+nlayers-1) + &
      chi3(idxs:idxe)*diff_basis_wx(2, df, bt)
    dzdx3_ov_detj(map_wt(bt):map_wt(bt)+nlayers-1) = &
      dzdx3_ov_detj(map_wt(bt):map_wt(bt)+nlayers-1) + &
      chi3(idxs:idxe)*diff_basis_wx(3, df, bt)
    ! The toppest cell interface
    dzdx1(map_wt(tp)+nlayers-1) = dzdx1(map_wt(tp)+nlayers-1) + &
      chi3(map_wx(df)+nlayers-1)*diff_basis_wx(1, df, tp)
    dzdx2(map_wt(tp)+nlayers-1) = dzdx2(map_wt(tp)+nlayers-1) + &
      chi3(map_wx(df)+nlayers-1)*diff_basis_wx(2, df, tp)
    dzdx3_ov_detj(map_wt(tp)+nlayers-1) = dzdx3_ov_detj(map_wt(tp)+nlayers-1) + &
      chi3(map_wx(df)+nlayers-1)*diff_basis_wx(3, df, tp)
  end do
  dzdx3_ov_detj(map_wt(bt):map_wt(bt)+nlayers) = &
    dzdx3_ov_detj(map_wt(bt):map_wt(bt)+nlayers) / detj_above(map_w2(B):map_w2(B)+nlayers)

end subroutine sci_calc_dzdx_at_wtheta_code

end module sci_calc_dzdx_at_wtheta_kernel_mod
