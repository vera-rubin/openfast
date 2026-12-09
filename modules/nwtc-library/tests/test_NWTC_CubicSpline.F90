!*********************************************************************************************************************************
! LICENSING
! Copyright (C) 2026  National Laboratory of the Rockies
!
!    This file is part of the NWTC Subroutine Library.
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.
!*********************************************************************************************************************************
module test_NWTC_CubicSpline

! The spline initialization routines build natural cubic splines (zero second derivative at both ends).
! Reference values are those of the natural cubic spline through the points.

use testdrive, only: new_unittest, unittest_type, error_type, check
use NWTC_Base
use NWTC_Num

implicit none
private
public :: test_NWTC_CubicSpline_suite

real(ReKi), parameter :: Tol = 1.0e-5_ReKi

! irregular points: S'' = 0, -3, 3, 0; S(0.5) = 1.6875, S(2) = 1, S(3.5) = 0.3125
real(ReKi), parameter :: XIrr(4) = [0.0_ReKi, 1.0_ReKi, 3.0_ReKi, 4.0_ReKi]
real(ReKi), parameter :: YIrr(4) = [1.0_ReKi, 2.0_ReKi, 0.0_ReKi, 1.0_ReKi]
real(ReKi), parameter :: SppIrr(4) = [0.0_ReKi, -3.0_ReKi, 3.0_ReKi, 0.0_ReKi]
real(ReKi), parameter :: SIrr(3) = [1.6875_ReKi, 1.0_ReKi, 0.3125_ReKi]

! regular points: S'' = 0, -6, 6, 0; S(0.5) = 1.875, S(1.5) = 1, S(2.5) = 0.125
real(ReKi), parameter :: XReg(4) = [0.0_ReKi, 1.0_ReKi, 2.0_ReKi, 3.0_ReKi]
real(ReKi), parameter :: YReg(4) = [1.0_ReKi, 2.0_ReKi, 0.0_ReKi, 1.0_ReKi]
real(ReKi), parameter :: SppReg(4) = [0.0_ReKi, -6.0_ReKi, 6.0_ReKi, 0.0_ReKi]
real(ReKi), parameter :: SReg(3) = [1.875_ReKi, 1.0_ReKi, 0.125_ReKi]

contains

subroutine test_NWTC_CubicSpline_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("CubicSplineInit natural spline", test_CubicSplineInit), &
               new_unittest("CubicSplineInitM natural spline", test_CubicSplineInitM), &
               new_unittest("RegCubicSplineInit natural spline", test_RegCubicSplineInit), &
               new_unittest("RegCubicSplineInitM natural spline", test_RegCubicSplineInitM) &
               ]
end subroutine

! Compares the second derivatives at the knots and the values at the segment midpoints with the natural spline.
subroutine check_spline(error, XAry, Coef, Spp, S, Scale)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi), intent(in)                     :: XAry(:), Coef(:,0:), Spp(:), S(:), Scale
   real(ReKi)                                 :: D
   integer                                    :: I, N

   N = size(XAry)
   do I = 1, N-1
      call check(error, 2.0_ReKi*Coef(I,2), Scale*Spp(I), thr=Tol, &
                 message="second derivative at knot "//trim(Num2LStr(I))); if (allocated(error)) return
      D = 0.5_ReKi*( XAry(I+1) - XAry(I) )
      call check(error, Coef(I,0) + D*( Coef(I,1) + D*( Coef(I,2) + D*Coef(I,3) ) ), Scale*S(I), thr=Tol, &
                 message="value in segment "//trim(Num2LStr(I))); if (allocated(error)) return
   end do
   D = XAry(N) - XAry(N-1)
   call check(error, 2.0_ReKi*Coef(N-1,2) + 6.0_ReKi*D*Coef(N-1,3), Scale*Spp(N), thr=Tol, &
              message="second derivative at the last knot")
end subroutine

subroutine test_CubicSplineInit(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)                                 :: Coef(3,0:3)
   integer(IntKi)                             :: ErrStat
   character(ErrMsgLen)                       :: ErrMsg

   call CubicSplineInit(4, XIrr, YIrr, Coef, ErrStat, ErrMsg)
   call check(error, ErrStat, ErrID_None, message=trim(ErrMsg)); if (allocated(error)) return
   call check_spline(error, XIrr, Coef, SppIrr, SIrr, 1.0_ReKi)
end subroutine

subroutine test_CubicSplineInitM(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)                                 :: Y(4,2), Coef(3,2,0:3)
   integer(IntKi)                             :: ErrStat
   character(ErrMsgLen)                       :: ErrMsg

   Y(:,1) = YIrr
   Y(:,2) = 2.0_ReKi*YIrr
   call CubicSplineInitM(XIrr, Y, Coef, ErrStat, ErrMsg)
   call check(error, ErrStat, ErrID_None, message=trim(ErrMsg)); if (allocated(error)) return
   call check_spline(error, XIrr, Coef(:,1,:), SppIrr, SIrr, 1.0_ReKi); if (allocated(error)) return
   call check_spline(error, XIrr, Coef(:,2,:), SppIrr, SIrr, 2.0_ReKi)
end subroutine

subroutine test_RegCubicSplineInit(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)                                 :: Coef(3,0:3), DelX
   integer(IntKi)                             :: ErrStat
   character(ErrMsgLen)                       :: ErrMsg

   call RegCubicSplineInit(4, XReg, YReg, DelX, Coef, ErrStat, ErrMsg)
   call check(error, ErrStat, ErrID_None, message=trim(ErrMsg)); if (allocated(error)) return
   call check(error, DelX, 1.0_ReKi, thr=Tol); if (allocated(error)) return
   call check_spline(error, XReg, Coef, SppReg, SReg, 1.0_ReKi)
end subroutine

subroutine test_RegCubicSplineInitM(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)                                 :: Y(4,2), Coef(3,2,0:3), DelX
   integer(IntKi)                             :: ErrStat
   character(ErrMsgLen)                       :: ErrMsg

   Y(:,1) = YReg
   Y(:,2) = 2.0_ReKi*YReg
   call RegCubicSplineInitM(XReg, Y, DelX, Coef, ErrStat, ErrMsg)
   call check(error, ErrStat, ErrID_None, message=trim(ErrMsg)); if (allocated(error)) return
   call check_spline(error, XReg, Coef(:,1,:), SppReg, SReg, 1.0_ReKi); if (allocated(error)) return
   call check_spline(error, XReg, Coef(:,2,:), SppReg, SReg, 2.0_ReKi)
end subroutine

end module
