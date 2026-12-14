!-----------------------------------------------------------------------------
! (C) Crown copyright Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------

!> @brief Do conversion between physical wind on faces and prognostic u in LFRic
!> @details Here, physical wind refers to the wind component of the wind that is
!!          perpendicular to cell face for horizontal dofs (W, E, S, N),
!!          and the component parallel to gravity for the vertical dofs (B, T).
module sci_convert_w2_wind_kernel_mod

  use argument_mod,                  only: arg_type, func_type,                &
                                           GH_FIELD, GH_SCALAR,                &
                                           GH_INTEGER, GH_REAL, GH_LOGICAL,    &
                                           GH_READ, GH_WRITE,                  &
                                           CELL_COLUMN,                        &
                                           ANY_DISCONTINUOUS_SPACE_1
  use constants_mod,                 only: r_def, i_def, l_def
  use fs_continuity_mod,             only: Wtheta, W2
  use kernel_mod,                    only: kernel_type
  use reference_element_mod,         only: W, S, E, N, B, T
  use sci_face_selector_support_mod, only: face_from_face_selector

  implicit none

  private

  !---------------------------------------------------------------------------
  ! Public types
  !---------------------------------------------------------------------------
  !> The type declaration for the kernel. Contains the metadata needed by the
  !> Psy layer.
  type, public, extends(kernel_type) :: sci_convert_w2_wind_kernel_type
    private
    type(arg_type) :: meta_args(11) = (/                                       &
         arg_type(GH_FIELD,  GH_REAL,    GH_WRITE, W2),                        & ! u_out
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,  W2),                        & ! u_in
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,  W2),                        & ! detj_w2_above
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,  W2),                        & ! detj_w2_below
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,  W2),                        & ! dA
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,  Wtheta),                    & ! dzdx1
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,  Wtheta),                    & ! dzdx2
         arg_type(GH_FIELD,  GH_REAL,    GH_READ,  Wtheta),                    & ! dzdx3_ov_detj
         arg_type(GH_FIELD,  GH_INTEGER, GH_READ,  ANY_DISCONTINUOUS_SPACE_1), & ! face_selector_ew
         arg_type(GH_FIELD,  GH_INTEGER, GH_READ,  ANY_DISCONTINUOUS_SPACE_1), & ! face_selector_ns
         arg_type(GH_SCALAR, GH_LOGICAL, GH_READ)                              & ! prog_to_phys
         /)
    integer :: operates_on = CELL_COLUMN
  contains
    procedure, nopass :: sci_convert_w2_wind_code
  end type

  !---------------------------------------------------------------------------
  ! Contained functions/subroutines
  !---------------------------------------------------------------------------
  public :: sci_convert_w2_wind_code

contains

!> @brief Do conversion between physical wind on faces and prognostic u in LFRic
!! @param[in]     nlayers             Number of layers
!! @param[in,out] u_out               Output W2 wind field
!! @param[in]     u_in                Input W2 wind field
!! @param[in]     detj_w2_above       Jacobian at W2 point above
!! @param[in]     detj_w2_below       Jacobian at W2 point below
!! @param[in]     dA                  Area element in W2
!! @param[in]     dzdx1               dz/dx1 at the bottom of each cell
!! @param[in]     dzdx2               dz/dx2 at the bottom of each cell
!! @param[in]     dzdx3_ov_detj       dz/dx3 divided by detj at the bottom of each cell
!! @param[in]     face_selector_ew    Field indicating which W/E faces to loop
!! @param[in]     face_selector_ns    Field indicating which N/S faces to loop
!! @param[in]     prog_to_phys        Switch for conversion direction
!! @param[in]     ndf_w2              Number of DOFs for W2 space
!! @param[in]     undf_w2             Number of unique DOFs for W2 space
!! @param[in]     map_w2              DoF map for W2
!! @param[in]     ndf_wt              Number of DOFs for Wtheta space
!! @param[in]     undf_wt             Number of unique DOFs for Wtheta space
!! @param[in]     map_wt              DoF map for Wtheta
!! @param[in]     ndf_2d              Number of DOFs for 2D W3 space
!! @param[in]     undf_2d             Number of unique DOFs for 2D W3 space
!! @param[in]     map_2d              DoF map for 2D W3
subroutine sci_convert_w2_wind_code(nlayers,                                   &
                                    u_out,                                     &
                                    u_in,                                      &
                                    detj_w2_above,                             &
                                    detj_w2_below,                             &
                                    dA,                                        &
                                    dzdx1, dzdx2, dzdx3_ov_detj,               &
                                    face_selector_ew,                          &
                                    face_selector_ns,                          &
                                    prog_to_phys,                              &
                                    ndf_w2, undf_w2, map_w2,                   &
                                    ndf_wt, undf_wt, map_wt,                   &
                                    ndf_2d, undf_2d, map_2d                    &
                                    )
  implicit none

  ! Arguments
  integer(kind=i_def), intent(in) :: nlayers
  integer(kind=i_def), intent(in) :: ndf_w2, undf_w2
  integer(kind=i_def), intent(in) :: map_w2(ndf_w2)
  integer(kind=i_def), intent(in) :: ndf_wt, undf_wt
  integer(kind=i_def), intent(in) :: map_wt(ndf_wt)
  integer(kind=i_def), intent(in) :: ndf_2d, undf_2d
  integer(kind=i_def), intent(in) :: map_2d(ndf_2d)

  real(kind=r_def),    dimension(undf_w2),  intent(inout) :: u_out
  real(kind=r_def),    dimension(undf_w2),  intent(in)    :: u_in,             &
                                                             detj_w2_above,    &
                                                             detj_w2_below,    &
                                                             dA
  real(kind=r_def),    dimension(undf_wt),  intent(in)    :: dzdx1, dzdx2,     &
                                                             dzdx3_ov_detj
  integer(kind=i_def), dimension(undf_2d),  intent(in)    :: face_selector_ew
  integer(kind=i_def), dimension(undf_2d),  intent(in)    :: face_selector_ns
  logical(kind=l_def),                      intent(in)    :: prog_to_phys

  ! Internal variables
  integer(kind=i_def) :: j, k, df
  real(kind=r_def), dimension(nlayers+1) :: rmult_wt
  integer(kind=i_def), parameter :: bt = 1, tp = 2

  rmult_wt(1) = 1.0_r_def
  rmult_wt(2:nlayers) = 0.5_r_def
  rmult_wt(nlayers+1) = 1.0_r_def

  if (prog_to_phys) then
    ! Calculate horizontal component
    do j = 1, ABS(face_selector_ew(map_2d(1))) + ABS(face_selector_ns(map_2d(1)))
      df = face_from_face_selector(j, face_selector_ew(map_2d(1)), &
                                      face_selector_ns(map_2d(1)))
      do k = 1, nlayers
        u_out(map_w2(df)+k-1) = u_in(map_w2(df)+k-1) / dA(map_w2(df)+k-1)
      end do
    end do

    ! Calculate vertical component
    u_out(map_w2(B):map_w2(B)+nlayers) = 0.0_r_def
    ! Calculate contribution from above side of cell interface)
    do k = 1, nlayers
      u_out(map_w2(B)+k-1) = u_out(map_w2(B)+k-1) + ( &
          0.5_r_def*(u_in(map_w2(W)+k-1) + u_in(map_w2(E)+k-1))*dzdx1(map_wt(bt)+k-1) -    &
          0.5_r_def*(u_in(map_w2(S)+k-1) + u_in(map_w2(N)+k-1))*dzdx2(map_wt(bt)+k-1) )    &
        / detj_w2_above(map_w2(B)+k-1)                                        &
        + u_in(map_w2(B)+k-1)*dzdx3_ov_detj(map_wt(bt)+k-1)
    end do
    ! Calculate contribution from below side of cell interface)
    do k = 1, nlayers
      u_out(map_w2(T)+k-1) = u_out(map_w2(T)+k-1) + ( &
          0.5_r_def*(u_in(map_w2(W)+k-1) + u_in(map_w2(E)+k-1))*dzdx1(map_wt(tp)+k-1) -  &
          0.5_r_def*(u_in(map_w2(S)+k-1) + u_in(map_w2(N)+k-1))*dzdx2(map_wt(tp)+k-1) )  &
        / detj_w2_below(map_w2(T)+k-1)                                        &
        + u_in(map_w2(T)+k-1)*dzdx3_ov_detj(map_wt(tp)+k-1)
    end do
    u_out(map_w2(B):map_w2(B)+nlayers) = &
      rmult_wt(:) * u_out(map_w2(B):map_w2(B)+nlayers)

  else ! from physical to prognostic u

    ! Calculate horizontal component
    do j = 1, ABS(face_selector_ew(map_2d(1))) + ABS(face_selector_ns(map_2d(1)))
      df = face_from_face_selector(j, face_selector_ew(map_2d(1)),            &
                                      face_selector_ns(map_2d(1)))
      do k = 1, nlayers
        u_out(map_w2(df)+k-1) = u_in(map_w2(df)+k-1) * dA(map_w2(df)+k-1)
      end do
    end do

    ! Calculate vertical component
    u_out(map_w2(B):map_w2(B)+nlayers) = u_in(map_w2(B):map_w2(B)+nlayers)
    ! Calculate contribution from above side of cell interface
    do k = 1, nlayers
      u_out(map_w2(B)+k-1) = u_out(map_w2(B)+k-1) -                          &
        rmult_wt(k) * 0.5_r_def * (                                          &
          ( u_in(map_w2(W)+k-1)*dA(map_w2(W)+k-1) +                          &
            u_in(map_w2(E)+k-1)*dA(map_w2(E)+k-1)                            &
          ) * dzdx1(map_wt(bt)+k-1) -                                        &
          ( u_in(map_w2(S)+k-1)*dA(map_w2(S)+k-1) +                          &
            u_in(map_w2(N)+k-1)*dA(map_w2(N)+k-1)                            &
          ) * dzdx2(map_wt(bt)+k-1)                                          &
        ) / detj_w2_above(map_w2(B)+k-1)
    end do
    ! Calculate contribution from below side of cell interface
    do k = 1, nlayers
      u_out(map_w2(T)+k-1) = u_out(map_w2(T)+k-1) -                          &
        rmult_wt(k+1) * 0.5_r_def * (                                        &
          ( u_in(map_w2(W)+k-1)*dA(map_w2(W)+k-1) +                          &
            u_in(map_w2(E)+k-1)*dA(map_w2(E)+k-1)                            &
          ) * dzdx1(map_wt(tp)+k-1) -                                        &
          ( u_in(map_w2(S)+k-1)*dA(map_w2(S)+k-1) +                          &
            u_in(map_w2(N)+k-1)*dA(map_w2(N)+k-1)                            &
          ) * dzdx2(map_wt(tp)+k-1)                                          &
        ) / detj_w2_below(map_w2(T)+k-1)
    end do
    u_out(map_w2(B):map_w2(B)+nlayers) =                                     &
      u_out(map_w2(B):map_w2(B)+nlayers) / dzdx3_ov_detj(map_wt(bt):map_wt(bt)+nlayers)

  end if

end subroutine sci_convert_w2_wind_code

end module sci_convert_w2_wind_kernel_mod
