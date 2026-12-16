! *****************************COPYRIGHT*******************************
!>  Copyright 2012 Jan Skowron & Andrew Gould
!>
!>   Licensed under the Apache License, Version 2.0 (the "License");
!>   you may not use this file except in compliance with the License.
!>   You may obtain a copy of the License at
!>
!>       http://www.apache.org/licenses/LICENSE-2.0
!>
!>   Unless required by applicable law or agreed to in writing, software
!>   distributed under the License is distributed on an "AS IS" BASIS,
!>   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!>   See the License for the specific language governing permissions and
!>   limitations under the License.
!>
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: A package of some root finding routines.
!    This package is a derived work from Jan Skowron & Andrew Gould 2012,
!    "General COMPLEX Polynomial Root Solver and Its Further Optimization for
!    Binary Microlenses".
!
!  PARSEC Model Original: IMAU Cloud Parcel Model (2009).
!    Developed by G.J. Roelofs, IMAU, Utrecht University, November 2009
!  Updated to PARSEC (2023):
!    Daniel Partridge, University of Exeter
!    Paul Bowen, University of Exeter
!    Jamie Knight, University of Exeter
!  PARSEC code can be found: https://github.com/UoE-ACC/parsec
!  PARSEC-UKCA branch can be found: https://github.com/UoE-ACC/parsec-ukca
!
!  UKCA is a community model supported by The Met Office and
!  NCAS, with components provided by The University of Cambridge,
!  University of Leeds, University of Oxford and The Met Office.
!  See www.ukca.ac.uk
!
! Code Owners: D. G. Partridge (UoE), P. Bowen (UoE), J. Knight (UoE)
! Funding acknowledgements: NERC CLOSURE Grant, Reference : NE/W001713/1
!
! This file belongs in section: UKCA
!
!  Code Description:
!    Language:  FORTRAN 90
!
! ######################################################################
!
! Subroutine Interface:
! ----------------------------------------------------------------------

!> A package of some root finding routines. This package is a derived work from
!> Jan Skowron & Andrew Gould 2012, "General COMPLEX Polynomial Root Solver and
!> Its Further Optimization for Binary Microlenses".
!>
!> Changes made by Paul Bowen, May 2023:
!>  - Replacing KIND=8 to KIND=wp for portability.
!>  - Replacing d0 with _wp for portability.
!>  - Replacing d* with e*_wp for portability.
!>  - Modifying spacing around IF statements to be consistent with rest of codebase
!>  - Changing capitalisation of key words to be consistent with rest of codebase
!>  - Changing a few integers to reals where multiplication occurs with reals
!>
!>
!>
!> ORIGINAL PACKAGE INFORMATION:
!> -----------------------------------------------------------------------------
!>  Copyright 2012 Jan Skowron & Andrew Gould
!>
!>   Licensed under the Apache License, Version 2.0 (the "License");
!>   you may not use this file except in compliance with the License.
!>   You may obtain a copy of the License at
!>
!>       http://www.apache.org/licenses/LICENSE-2.0
!>
!>   Unless required by applicable law or agreed to in writing, software
!>   distributed under the License is distributed on an "AS IS" BASIS,
!>   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!>   See the License for the specific language governing permissions and
!>   limitations under the License.
!>
!>-------------------------------------------------------------------!
!>
!> The authors also release this file under the GNU Lesser General
!> Public License version 2 or any later version, as well as under
!> a "customary scientific license", which implies
!> that if this code was important in the scientific process or
!> for the results of your scientific work, we ask for the
!> appropriate citation of the Paper (Skowron & Gould 2012).
!>
!>-------------------------------------------------------------------!
!>
!>    No    SUBROUTINE
!>
!>     1   cmplx_roots_gen               - general polynomial solver, works for random degree, not as fast or robust as cmplx_roots_5
!>     2   cmplx_roots_5                 - COMPLEX roots finding algorithm taylored for 5th order polynomial (with failsafes for polishing)
!>     3   sort_5_points_by_separation   - sorting of an array of 5 points, 1st most isolated, 4th and 5th - closest
!>     4   sort_5_points_by_separation_i - sorting same as above, returns array of indicies rather than sorted array
!>     5   find_2_closest_from_5         - finds closest pair of 5 points
!>     6   cmplx_laguerre                - Laguerre's method with simplified Adams' stopping criterion
!>     7   cmplx_newton_spec             - Newton's method with stopping criterion calculated every 10 steps
!>     8   cmplx_laguerre2newton         - three regime method: Laguerre's, Second-order General method and Newton's
!>     9   solve_quadratic_eq            - quadratic equation solver
!>    10   solve_cubic_eq                - cubic equation solver based on Lagrange's method
!>    11   divide_poly_1                 - division of the polynomial by (x-p)
!>
!> fortran 90 code
!>
!> Paper:  Skowron & Gould 2012
!>         "General COMPLEX Polynomial Root Solver and Its Further Optimization for Binary Microlenses"
!>
!> for a full text see:
!>     http://www.astrouw.edu.pl/~jskowron/cmplx_roots_sg/
!>     or http://arxiv.org/find/astro-ph
!>     or http://www.adsabs.harvard.edu/abstract_service.html
!> see also file NOTICE and LICENSE
!>
MODULE mo_parsec_roots

  USE mo_parsec_kind,       ONLY: wp
  USE mo_parsec_iostreams,  ONLY: std_out, std_err

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(LEN=errormessagelength) :: cmessage
  CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='mo_parsec_roots'
  INTEGER :: icode

  !-------------------------------------
  ! Declare SUBROUTINEs as PUBLIC/PRIVATE
  PUBLIC :: cmplx_roots_gen, solve_cubic_eq
  PRIVATE ::  cmplx_roots_5, sort_5_points_by_separation, &
              sort_5_points_by_separation_i, find_2_closest_from_5, &
              cmplx_laguerre, cmplx_newton_spec, cmplx_laguerre2newton, &
              solve_quadratic_eq, divide_poly_1, eval_poly, &
              multiply_poly_1, create_poly_from_roots


!-------------------------------------------------------------------------------
CONTAINS
!-------------------------------------------------------------------------------


!-------------------------------------------------------------------------------

  !>-------------------------------------------------------------------!
  !> _1_                  CMPLX_ROOTS_GEN                              !
  !>-------------------------------------------------------------------!
  !> This SUBROUTINE finds roots of a COMPLEX polynomial.
  !> It is general, however less fast or robust than cmplx_roots_5
  !> which contains failsafe checks in the polishing stage, but is
  !> designed only for 5th order polynomials.
  !> It uses a new dynamic root finding algorithm (see the Paper).
  !>
  !> It can use Laguerre's method (SUBROUTINE cmplx_laguerre)
  !> or Laguerre->SG->Newton method (SUBROUTINE
  !> cmplx_laguerre2newton - this is default choice) to find
  !> roots. It divides polynomial one by one by found roots. At the
  !> end it finds last root from Viete's formula for quadratic
  !> equation. Finally, it polishes all found roots using a full
  !> polynomial and Newton's or Laguerre's method (default is
  !> Laguerre's - SUBROUTINE cmplx_laguerre).
  !> You can change default choices by commenting out and uncommenting
  !> certain lines in the code below.
  !>
  !> Note:
  !> - we solve for the last root with Viete's formula rather
  !>   than doing full Laguerre step (which is time consuming
  !>   and unnecessary)
  !> - we do not introduce any preference to real roots
  !> - in Laguerre implementation we omit unneccesarry calculation of
  !>   absolute values of denominator
  !> - we do not sort roots. If you need to sort
  !>   roots - we have provided sorting SUBROUTINE called:
  !>   sort_5_points_by_separation, which sorts points from most
  !>   isolated to most close. Algorithm in this routine can be
  !>   easily used for number of points different than 5.
  !>
  SUBROUTINE cmplx_roots_gen(roots, poly, degree, polish_roots_after, use_roots_as_starting_points)
    IMPLICIT NONE
    ! roots  - array which will hold all roots that had been found.
    !          If the flag 'use_roots_as_starting_points' is set to
    !          .true., then instead of point (0,0) we use value from
    !          this array as starting point for cmplx_laguerre
    ! poly -   is an array of polynomial cooefs, length = degree+1,
    !          poly(1) is a constant term:
    !               1              2             3
    !          poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + ...
    ! degree - degree of the polynomial and size of 'roots' array
    ! polish_roots_after - after all roots have been found by dividing
    !          original polynomial by each root found,
    !          you can opt in to polish all roots using full
    !          polynomial
    ! use_roots_as_starting_points - usually we start Laguerre's
    !          method from point (0,0), but you can decide to use the
    !          values of 'roots' array as starting point for each new
    !          root that is searched for. This is useful if you have
    !          very rough idea where some of the roots can be.
    !
    INTEGER, INTENT(IN) :: degree
    COMPLEX(KIND=wp), DIMENSION(degree+1), INTENT(IN) :: poly ! coeffs of the polynomial
    COMPLEX(KIND=wp), DIMENSION(degree), INTENT(INOUT) :: roots
    LOGICAL, INTENT(IN) :: polish_roots_after, use_roots_as_starting_points

    COMPLEX(KIND=wp), DIMENSION(degree+1) :: poly2
    COMPLEX(KIND=wp), PARAMETER :: zero = cmplx(0._wp,0._wp,wp)
    INTEGER :: i, n, iter
    LOGICAL :: success
    COMPLEX(KIND=wp) :: coef, prev

    CHARACTER(len=*), PARAMETER :: RoutineName = 'cmplx_roots_gen'

    poly2=poly

    ! initialize starting points
    IF (.not.use_roots_as_starting_points) roots=zero

    ! skip small degree polynomials from doing Laguerre's method
    IF (degree<=1) THEN
      IF (degree==1) roots(1)=-poly(2)/poly(1)
      RETURN
    END IF


    DO n=degree, 3, -1

      ! find root with Laguerre's method
      ! CALL cmplx_laguerre(poly2, n, roots(n), iter, success)
      ! or
      ! find root with (Laguerre's method -> SG method -> Newton's method)
      CALL cmplx_laguerre2newton(poly2, n, roots(n), iter, success, 2)
      IF (.not.success) THEN
        roots(n)=zero
      CALL cmplx_laguerre(poly2, n, roots(n), iter, success)
      !   ! IF (.not.success) THEN
      !   !   WRITE(umMessage,FMT='(a)') 'Error: not success returned from cmplx_laguerre2newton'
      !   !   CALL umPrint(umMessage,src=RoutineName)
      !   !   cmessage = 'Error: not success returned from cmplx_laguerre2newton flag 1'
      !   !   icode = 1
      !   !   CALL ereport(Modulename//':'//RoutineName,icode,cmessage)
      !   ! END IF
      END IF

      ! divide the polynomial by this root
      coef=poly2(n+1)
      DO i=n,1,-1
        prev=poly2(i)
        poly2(i)=coef
        coef=prev+roots(n)*coef
      END DO
      ! variable coef now holds a remainder - should be close to 0

    END DO

    ! find all but last root with Laguerre's method
    ! CALL cmplx_laguerre(poly2, 2, roots(2), iter, success)
    ! or
    CALL cmplx_laguerre2newton(poly2, 2, roots(2), iter, success, 2)
    IF (.not.success) THEN
      CALL solve_quadratic_eq(roots(2),roots(1),poly2)
    else
      ! calculate last root from Viete's formula
      roots(1)=-(roots(2)+poly2(2)/poly2(3))
    END IF


    IF (polish_roots_after) THEN
      DO n=1, degree ! polish roots one-by-one with a full polynomial
        CALL cmplx_laguerre(poly, degree, roots(n), iter, success)
        !CALL cmplx_newton_spec(poly, degree, roots(n), iter, success)
      END DO
    END IF

    RETURN
  END


  !>-------------------------------------------------------------------!
  !> _2_                     CMPLX_ROOTS_5                             !
  !>-------------------------------------------------------------------!
  !> SUBROUTINE finds or polishes roots of a COMPLEX polynomial
  !> (degree=5)
  !> This routine is especially tailored for solving binary lens
  !> equation in form of 5th order polynomial.
  !>
  !> Use of this routine, in comparission to 'cmplx_roots_gen' can yield
  !> consideribly faster code, because it makes polishing of the roots
  !> (that come in as a guess from previous solutions) secure by
  !> implementing additional checks on the result of polishing.
  !> If those checks are not satisfied then routine reverts to the
  !> robust algorithm. These checks are designed to work for 5th order
  !> polynomial originated from binary lens equation.
  !>
  !> Usage:
  !>
  !> polish_only == false - I do not know the roots, routine should
  !>                find them from scratch. At the end it
  !>                sorts roots from the most distant to closest.
  !>                Two last roots are the closest (in no particular
  !>                order).
  !> polish_only = true - I do know the roots pretty well, for example
  !>                I have changed the coefficiens of the polynomial
  !>                only a bit, so the two closest roots are
  !>                most likely still the closest ones.
  !>                If the output flag 'first_3_roots_order_changed'
  !>                is returned as 'false', then first 3 returned roots
  !>                are in the same order as initialy given to the
  !>                routine. The last two roots are the closest ones,
  !>                but in no specific order (!).
  !>                If 'first_3_roots_order_changed' is 'true' then
  !>                it means that all roots had been resorted.
  !>                Two last roots are the closest ones. First is most
  !>                isolated one.
  !>
  !>
  !> If you do not know the position of the roots just use flag
  !> polish_only=.false. In this case routine will find the roots by
  !> itself.
  !> Returns all five roots in the 'roots' array.
  !>
  !> poly  - is an array of polynomial cooefs, length = degree+1
  !>       poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + poly(4) x^3 + ...
  !> roots - roots of the polynomial ('out' and optionally 'in')
  !>
  !>
  !> Jan Skowron 2011
  !>
  SUBROUTINE cmplx_roots_5(roots, first_3_roots_order_changed, poly, polish_only)
    IMPLICIT NONE
    INTEGER, PARAMETER :: degree=5
    COMPLEX(KIND=wp), DIMENSION(degree), INTENT(INOUT) :: roots
    LOGICAL, INTENT(OUT) :: first_3_roots_order_changed
    COMPLEX(KIND=wp), DIMENSION(degree+1), INTENT(IN)  :: poly
    LOGICAL, INTENT(IN) :: polish_only
    !------------------------------------------------------------------
    !
    COMPLEX(KIND=wp) :: remainder, roots_robust(degree)
    real(KIND=wp) :: d2min
    INTEGER :: iter, loops, go_to_robust, m, root4, root5, i, i2
    COMPLEX(KIND=wp), DIMENSION(degree+1) :: poly2
    !INTEGER, DIMENSION(degree) :: sorted_ind
    COMPLEX(KIND=wp), PARAMETER :: zero=cmplx(0._wp,0._wp,wp)
    LOGICAL :: succ


    !---------------------------------------


    go_to_robust=0
    IF (.not.polish_only) THEN
      ! initialize roots
      roots=zero
      go_to_robust=1
    END IF
    first_3_roots_order_changed=.false.

    DO loops=1,3

      ! ROBUST
      ! (we do not know the roots)
      IF (go_to_robust>0) THEN

        IF (go_to_robust>2) THEN  ! something is wrong
          roots=roots_robust    ! RETURN not-polished roots, because polishing creates errors
          RETURN
        END IF

        poly2=poly ! copy coeffs
        DO m=degree,4,-1 ! find the roots one-by-one (until 3 are left to be found)
          CALL cmplx_laguerre2newton(poly2, m, roots(m), iter, succ, 2)
          IF (.not.succ) THEN
            roots(m)=zero
            CALL cmplx_laguerre(poly2, m, roots(m), iter, succ)
          END IF
          ! divide polynomial by this root
          CALL divide_poly_1(poly2, remainder, roots(m), poly2, m)
        END DO
        ! find last 3 roots with cubic euqation solver (Lagrange's method)
        CALL solve_cubic_eq(roots(1),roots(2),roots(3),poly2)
        ! all roots found

        ! sort roots - first will be most isolated, last two will be the closest
        CALL sort_5_points_by_separation(roots)
        ! copy roots in case something will go wrong during polishing
        roots_robust=roots

        ! set flag, that roots have been resorted
        first_3_roots_order_changed=.true.
      END IF  ! go_to_robust>0

      ! POLISH
      ! (we know the roots approximately, and we guess that last two are closest)
      !---------------------
        poly2=poly ! copy coeffs

        DO m=1,degree-2
        !DO m=1,degree                      ! POWN - polish only with Newton (option)

          ! polish roots with full polynomial
          CALL cmplx_newton_spec(poly2, degree, roots(m), iter, succ)

          IF (.not.succ) THEN
            ! go back to robust
            go_to_robust=go_to_robust+1
            roots=zero
            exit
          END IF
        END DO ! m=1,degree-2


        IF (succ) THEN

          ! comment out division and quadratic IF you (POWN) polish with Newton only
          DO m=1,degree-2
            CALL divide_poly_1(poly2, remainder, roots(m), poly2, degree-m+1)
          END DO
          ! last two roots are found with quadratic equation solver
          ! (this is faster and more robust, although little less accurate)
          CALL solve_quadratic_eq(roots(degree-1), &
                                  roots(degree  ),poly2)
          ! all roots found and polished

          ! TEST ORDER
          ! test closest roots if they are the same pair as given to polish
          CALL find_2_closest_from_5(root4,root5, d2min, roots)

          ! check if the closest roots are not too close, this could happen
          ! when using polishing with Newton only, when two roots erroneously
          ! colapsed to the same root. This check is not needed for polishing
          ! 3 roots by Newton and using quadratic for the remaining two.
          ! If the real roots are so close indeed (very low probability), this will just
          ! take more time and the unpolished result be returned at the end
          ! but algorithm will work, and will RETURN accurate enough result
          !IF (d2min<1d-18) THEN             ! POWN - polish only with Newton
          !  go_to_robust=go_to_robust+1    ! POWN - polish only with Newton
          !else                             ! POWN - polish only with Newton

          IF ((root4<degree-1).or.(root5<degree-1)) THEN
            ! after polishing some of the 3 far roots become one of the 2 closest ones
            ! go back to robust
            IF (go_to_robust>0) THEN
              ! if came from robust
              ! copy two most isolated roots as starting points for new robust
              DO i=1,degree-3
                roots(degree-i+1)=roots_robust(i)
              END DO
            else
              ! came from users initial guess
              ! copy some 2 roots (except the closest ones)
              i2=degree
              DO i=1,degree
                IF ((i/=root4).and.(i/=root5)) THEN
                  roots(i2)=roots(i)
                  i2=i2-1
                END IF
                IF (i2<=3) exit ! do not copy those that will be done by cubic in robust
              END DO
            END IF
            go_to_robust=go_to_robust+1
          else
            ! root4 and root5 comes from the initial closest pair
            ! most common case
            RETURN
          END IF

          !END IF                            ! POWN - polish only with Newton
        END IF !
      !---------------------
    END DO ! loops

    RETURN
  END SUBROUTINE cmplx_roots_5


  !>-------------------------------------------------------------------!
  !> _3_                SORT_5_POINTS_BY_SEPARATION                    !
  !>-------------------------------------------------------------------!
  !> Sort array of five points
  !> Most isolated point will become the first point in the array
  !> The closest points will be the last two points in the array
  !>
  !> Algorithm works well for all dimensions. We put n=5 as
  !> a hardcoded value just for optimization purposes.
  SUBROUTINE sort_5_points_by_separation(points)
    IMPLICIT NONE
    INTEGER, PARAMETER :: n=5 !  works for different n as well, but is faster for n as constant (optimization)
    COMPLEX(KIND=wp), DIMENSION(n), INTENT(INOUT) :: points

    INTEGER, DIMENSION(n) :: sorted_points
    COMPLEX(KIND=wp), DIMENSION(n) :: savepoints
    INTEGER :: i

    CALL sort_5_points_by_separation_i(sorted_points, points)
    savepoints=points
    DO i=1,n
      points(i)=savepoints(sorted_points(i))
    END DO
    RETURN
  END SUBROUTINE sort_5_points_by_separation


  !-------------------------------------------------------------------!
  ! _4_              SORT_5_POINTS_BY_SEPARATION_I                    !
  !-------------------------------------------------------------------!
  !> RETURN index array that sorts array of five points
  !> Index of the most isolated point will appear on the firts place
  !> of the output array.
  !> The indices of the closest 2 points will be at the last two
  !> places in the 'sorted_points' array
  !>
  !> Algorithm works well for all dimensions. We put n=5 as
  !> a hardcoded value just for optimization purposes.
  SUBROUTINE sort_5_points_by_separation_i(sorted_points, points)
    IMPLICIT NONE
    INTEGER, PARAMETER :: n=5 !  works for different n as well, but is faster for n as constant (optimization)
    INTEGER, DIMENSION(n), INTENT(OUT) :: sorted_points
    COMPLEX(KIND=wp), DIMENSION(n), INTENT(IN) :: points

    real(KIND=wp) :: dmin, d1, d2, d
    real(KIND=wp), DIMENSION(n,n) :: distances2
    INTEGER :: ki, kj, ind2, put
    real(KIND=wp), DIMENSION(n) :: neigh1st, neigh2nd
    COMPLEX(KIND=wp) :: p

    distances2=1d100
    dmin=1d100

    DO kj=1, n
      DO ki=1, kj-1
        p=points(ki)-points(kj)
        d=conjg(p)*p
        distances2(ki,kj)=d
        distances2(kj,ki)=d
      END DO
    END DO

    ! find neighbours
    neigh1st=1d100
    neigh2nd=1d100
    DO kj=1, n
      DO ki=1, n
        d=distances2(kj,ki)
        IF (d<neigh2nd(kj)) THEN
          IF (d<neigh1st(kj)) THEN
            neigh2nd(kj)=neigh1st(kj)
            neigh1st(kj)=d
          else
            neigh2nd(kj)=d
          END IF
        END IF
      END DO
    END DO

    ! initialize sorted_points
    DO ki=1,n
      sorted_points(ki)=ki
    END DO

    ! sort the rest 1..n-2
    DO kj=2,n
      d1=neigh1st(kj)
      d2=neigh2nd(kj)
      put=1
      DO ki=kj-1,1,-1
        ind2=sorted_points(ki)
        d=neigh1st(ind2)
        IF (d>=d1) THEN
          IF (d==d1) THEN
            IF (neigh2nd(ind2)>d2) THEN
              put=ki+1
              exit
            END IF
          else
            put=ki+1
            exit
          END IF
        END IF
        sorted_points(ki+1)=sorted_points(ki)
      END DO
      sorted_points(put)=kj
    END DO

    RETURN
  END SUBROUTINE sort_5_points_by_separation_i


  !>-------------------------------------------------------------------!
  !> _5_                     FIND_2_CLOSEST_FROM_5                     !
  !>-------------------------------------------------------------------!
  !> Returns indices of the two closest points out of array of 5
  SUBROUTINE find_2_closest_from_5(i1,i2, d2min, points)
    IMPLICIT NONE
    INTEGER, PARAMETER :: n=5 ! will work for other n too, but it is faster with n as constant
    INTEGER, INTENT(OUT) :: i1, i2
    !real(KIND=wp), DIMENSION(n,n) :: distances2
    COMPLEX(KIND=wp), DIMENSION(n), INTENT(IN) :: points
    real(KIND=wp), INTENT(OUT) :: d2min  ! square of minimal distance

    real(KIND=wp) :: d2min1, d2
    INTEGER :: i,j
    COMPLEX(KIND=wp) :: p

    d2min1=1e100_wp
    DO j=1,n
      !distances2(j,j)=0._wp
      DO i=1,j-1
        p=points(i)-points(j)
        d2=conjg(p)*p
        !distances2(i,j)=d2
        !distances2(j,i)=d2
        IF (d2<=d2min1) THEN
          i1=i
          i2=j
          d2min1=d2
        END IF
      END DO
    END DO

    d2min=d2min1

  END SUBROUTINE find_2_closest_from_5


  !>-------------------------------------------------------------------!
  !> _6_                     CMPLX_LAGUERRE                            !
  !>-------------------------------------------------------------------!
  !> SUBROUTINE finds one root of a COMPLEX polynomial using
  !> Laguerre's method. In every loop it calculates simplified
  !> Adams' stopping criterion for the value of the polynomial.
  !>
  !> Uses 'root' value as a starting point (!!!!!)
  !> Remember to initialize 'root' to some initial guess or to
  !> point (0,0) if you have no prior knowledge.
  !>
  !> poly - is an array of polynomial cooefs
  !>        length = degree+1, poly(1) is constant
  !>               1              2             3
  !>          poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + ...
  !> degree - a degree of the polynomial
  !> root - input: guess for the value of a root
  !>        output: a root of the polynomial
  !> iter - number of iterations performed (the number of polynomial
  !>        evaluations and stopping criterion evaluation)
  !> success - is false if routine reaches maximum number of iterations
  !>
  !> For a summary of the method go to:
  !> http://en.wikipedia.org/wiki/Laguerre's_method
  !>
  RECURSIVE SUBROUTINE cmplx_laguerre(poly, degree, root, iter, success)
    IMPLICIT NONE
    ! INTEGER, PARAMETER :: MAX_ITERS=40   ! Laguerre is used as a failsafe
    INTEGER, PARAMETER :: MAX_ITERS=200   ! Laguerre is used as a failsafe
    !TODO: we have swapped out MAX_ITERS for a lower value, we should test convergence
    ! constants needed to break cycles in the scheme
    INTEGER, PARAMETER :: FRAC_JUMP_EVERY=10
    INTEGER, PARAMETER :: FRAC_JUMP_LEN=10
    real(KIND=wp), DIMENSION(FRAC_JUMP_LEN), PARAMETER :: FRAC_JUMPS=(/0.64109297_wp, &
                                          0.91577881_wp, 0.25921289_wp,  0.50487203_wp, &
                                          0.08177045_wp, 0.13653241_wp,  0.306162_wp  , &
                                          0.37794326_wp, 0.04618805_wp,  0.75132137_wp/) ! some random numbers
    real(KIND=wp), PARAMETER :: pi = 3.141592653589793_wp
    real(KIND=wp) :: faq ! jump length
    real(KIND=wp), PARAMETER :: FRAC_ERR = 2.0e-15_wp  ! fractional error for KIND=8 (see. Adams 1967 Eqs 9 and 10)
    ! real(KIND=wp), PARAMETER :: FRAC_ERR = 2.0e-4_wp  ! fractional error for KIND=8 (see. Adams 1967 Eqs 9 and 10)

    INTEGER, INTENT(IN) :: degree
    COMPLEX(KIND=wp), DIMENSION(degree+1), INTENT(IN)  :: poly
    INTEGER, INTENT(OUT) :: iter
    COMPLEX(KIND=wp), INTENT(INOUT) :: root
    LOGICAL, INTENT(OUT) :: success


    COMPLEX(KIND=wp) :: p         ! value of polynomial
    COMPLEX(KIND=wp) :: dp        ! value of 1st derivative
    COMPLEX(KIND=wp) :: d2p_half  ! value of 2nd derivative
    INTEGER :: i, k
    LOGICAL :: good_to_go
    !COMPLEX(KIND=wp) :: G, H, G2
    COMPLEX(KIND=wp) :: denom, denom_sqrt, dx, newroot
    real(KIND=wp) :: ek, absroot, abs2p
    COMPLEX(KIND=wp) :: fac_netwon, fac_extra, F_half, c_one_nth
    real(KIND=wp) :: one_nth, n_1_nth, two_n_div_n_1
    COMPLEX(KIND=wp), PARAMETER :: c_one=cmplx(1._wp,0._wp,wp)
    COMPLEX(KIND=wp), PARAMETER :: zero=cmplx(0._wp,0._wp,wp)
    real(KIND=wp) :: stopping_crit2

    CHARACTER(len=*), PARAMETER :: RoutineName = 'cmplx_laguerre'

    !---------------------------------------

    iter=0
    success=.true.

    ! next if-END IF block is an EXTREME failsafe, not usually needed, and thus turned off in this version.
    ! **** Why are the ture/false oposite to PARSEC-main? ****
    IF (.false.) THEN ! change false-->true if you would like to use caution about having first coefficient == 0
      IF (degree<0) THEN
        WRITE(umMessage,FMT='(a)') 'Error: cmplx_laguerre: degree<0'
        CALL umPrint(umMessage,src=RoutineName)
        cmessage = 'fail flag 1ab failed : cmplx_laguerre: degree<0'
        icode = 1
        CALL ereport(Modulename//':'//RoutineName,icode,cmessage)
      END IF
      IF (poly(degree+1)==zero) THEN
        IF (degree==0) RETURN
        CALL cmplx_laguerre(poly, degree-1, root, iter, success)
        RETURN
      END IF
      IF (degree<=1) THEN
        IF (degree==0) THEN  ! we know from previous check than poly(1) not equal zero
          success=.false.
          ! WRITE(std_out,FMT='(a)') 'Warning: cmplx_laguerre: degree=0 and poly(1)/=0, no roots'
          WRITE(umMessage,FMT='(a)') 'Warning: cmplx_laguerre: degree=0 and poly(1)/=0, no roots'
          CALL umPrint(umMessage,src=RoutineName)
          cmessage = 'fail flag 1as failed : cmplx_laguerre: degree=0 and poly(1)/=0, no roots'
          icode = 1
          CALL ereport(Modulename//':'//RoutineName,icode,cmessage)
          RETURN
        else
          root=-poly(1)/poly(2)
          RETURN
        END IF
      END IF
    END IF
    !  END EXTREME failsafe

    good_to_go=.false.
    one_nth=1._wp/degree
    n_1_nth=(degree-1._wp)*one_nth
    two_n_div_n_1=2._wp/n_1_nth
    c_one_nth=cmplx(one_nth,0._wp,wp)


    DO i=1,MAX_ITERS
      ! prepare stoping criterion
      ek=abs(poly(degree+1))
      absroot=abs(root)
      ! calculate value of polynomial and its first two derivatives
      p  =poly(degree+1)
      dp =zero
      d2p_half=zero
      DO k=degree,1,-1 ! Horner Scheme, see for eg.  Numerical Recipes Sec. 5.3 how to evaluate polynomials and derivatives
        d2p_half=dp + d2p_half*root
        dp =p + dp*root
        p  =poly(k)+p*root    ! b_k
        ! Adams, Duane A., 1967, "A stopping criterion for polynomial root finding",
        ! Communications of the ACM, Volume 10 Issue 10, Oct. 1967, p. 655
        ! ftp://reports.stanford.edu/pub/cstr/reports/cs/tr/67/55/CS-TR-67-55.pdf
        ! Eq 8.
        ek=absroot*ek+abs(p)
      END DO
      iter=iter+1

      abs2p=conjg(p)*p
      IF (abs2p==0._wp) RETURN
      stopping_crit2=(FRAC_ERR*ek)**2
      IF (abs2p<stopping_crit2) THEN ! (simplified a little Eq. 10 of Adams 1967)
        ! do additional iteration if we are less than 10x from stopping criterion
        IF (abs2p<0.01_wp*stopping_crit2) THEN
          RETURN ! RETURN immediately, because we are at very good place
        else
          good_to_go=.true. ! do one iteration more
        END IF
      else
        good_to_go=.false.  ! reset if we are outside the zone of the root
      END IF

      faq=1._wp

      fac_netwon=p/dp
      fac_extra=d2p_half/dp
      F_half=fac_netwon*fac_extra

      denom_sqrt=sqrt(c_one-two_n_div_n_1*F_half)

      !G=dp/p  ! gradient of ln(p)
      !G2=G*G
      !H=G2-2._wp*d2p_half/p  ! second derivative of ln(p)
      !denom_sqrt=sqrt( (degree-1)*(degree*H-G2) )

      ! NEXT LINE PROBABLY CAN BE COMMENTED OUT
      IF (real(denom_sqrt,wp)>=0._wp) THEN
        ! real part of a square root is positive for probably all compilers. You can
        ! test this on your compiler and if so, you can omit this check
        denom=c_one_nth+n_1_nth*denom_sqrt
      else
        denom=c_one_nth-n_1_nth*denom_sqrt
      END IF
      IF (denom==zero) THEN !test if demoninators are > 0.0 not to divide by zero
        dx=(absroot+1._wp)*exp(cmplx(0._wp,FRAC_JUMPS(mod(i,FRAC_JUMP_LEN)+1)*2._wp*pi,wp)) ! make some random jump
      else
        dx=fac_netwon/denom
        !dx=degree/denom
      END IF

      newroot=root-dx
      IF (newroot==root) RETURN ! nothing changes -> RETURN
      IF (good_to_go) THEN       ! this was jump already after stopping criterion was met
        root=newroot
        RETURN
      END IF

      IF (mod(i,FRAC_JUMP_EVERY)==0) THEN ! decide whether to do a jump of modified length (to break cycles)
        faq=FRAC_JUMPS(mod(i/FRAC_JUMP_EVERY-1,FRAC_JUMP_LEN)+1)
        newroot=root-faq*dx ! do jump of some semi-random length (0<faq<1)
      END IF
      root=newroot
    END DO
    success=.false.
    ! too many iterations here
  END SUBROUTINE cmplx_laguerre


  !>-------------------------------------------------------------------!
  !> _7_                     CMPLX_NEWTON_SPEC                         !
  !>-------------------------------------------------------------------!
  !> SUBROUTINE finds one root of a COMPLEX polynomial using
  !> Newton's method. It calculates simplified Adams' stopping
  !> criterion for the value of the polynomial once per 10 iterations (!),
  !> after initial iteration. This is done to speed up calculations
  !> when polishing roots that are known preety well, and stopping
  !> criterion does significantly change in their neighborhood.
  !>
  !> Uses 'root' value as a starting point (!!!!!)
  !> Remember to initialize 'root' to some initial guess.
  !> Do not initilize 'root' to point (0,0) if the polynomial
  !> coefficients are strictly real, because it will make going
  !> to imaginary roots impossible.
  !>
  !> poly - is an array of polynomial cooefs
  !>        length = degree+1, poly(1) is constant
  !>               1              2             3
  !>          poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + ...
  !> degree - a degree of the polynomial
  !> root - input: guess for the value of a root
  !>        output: a root of the polynomial
  !> iter - number of iterations performed (the number of polynomial
  !>        evaluations)
  !> success - is false if routine reaches maximum number of iterations
  !>
  !> For a summary of the method go to:
  !> http://en.wikipedia.org/wiki/Newton's_method
  !>
  RECURSIVE SUBROUTINE cmplx_newton_spec(poly, degree, root, iter, success)
    IMPLICIT NONE
    INTEGER, PARAMETER :: MAX_ITERS=50
    ! constants needed to break cycles in the scheme
    INTEGER, PARAMETER :: FRAC_JUMP_EVERY=10
    INTEGER, PARAMETER :: FRAC_JUMP_LEN=10
    real(KIND=wp), DIMENSION(FRAC_JUMP_LEN), PARAMETER :: FRAC_JUMPS=(/0.64109297_wp, &
                                          0.91577881_wp, 0.25921289_wp,  0.50487203_wp, &
                                          0.08177045_wp, 0.13653241_wp,  0.306162_wp  , &
                                          0.37794326_wp, 0.04618805_wp,  0.75132137_wp/) ! some random numbers
    real(KIND=wp), PARAMETER :: pi = 3.141592653589793_wp
    real(KIND=wp) :: faq ! jump length
    real(KIND=wp), PARAMETER :: FRAC_ERR = 2.0e-15_wp  ! fractional error for KIND=wp (see. Adams 1967 Eqs 9 and 10)

    INTEGER, INTENT(IN) :: degree
    COMPLEX(KIND=wp), DIMENSION(degree+1), INTENT(IN)  :: poly
    INTEGER, INTENT(OUT) :: iter
    COMPLEX(KIND=wp), INTENT(INOUT) :: root
    LOGICAL, INTENT(OUT) :: success


    COMPLEX(KIND=wp) :: p    ! value of polynomial
    COMPLEX(KIND=wp) :: dp   ! value of 1st derivative
    INTEGER :: i, k
    LOGICAL :: good_to_go
    COMPLEX(KIND=wp) :: dx, newroot
    real(KIND=wp) :: ek, absroot, abs2p
    COMPLEX(KIND=wp), PARAMETER :: zero=cmplx(0._wp,0._wp,wp)
    real(KIND=wp) :: stopping_crit2

    CHARACTER(len=*), PARAMETER :: RoutineName = 'cmplx_newton_spec'

    !---------------------------------------


    iter=0
    success=.true.

    ! next if-END IF block is an EXTREME failsafe, not usually needed, and thus turned off in this version.
    IF (.false.) THEN ! change false-->true if you would like to use caution about having first coefficient == 0
      IF (degree<0) THEN
        WRITE(umMessage,FMT='(a)') 'Error: cmplx_newton_spec: degree<0'
        CALL umPrint(umMessage,src=RoutineName)
        cmessage = 'fail flag 1ad failed'
        icode = 1
        CALL ereport(Modulename//':'//RoutineName,icode,cmessage)
      END IF
      IF (poly(degree+1)==zero) THEN
        IF (degree==0) RETURN
        CALL cmplx_newton_spec(poly, degree-1, root, iter, success)
        RETURN
      END IF
      IF (degree<=1) THEN
        IF (degree==0) THEN  ! we know from previous check than poly(1) not equal zero
          success=.false.
          ! WRITE(std_out,FMT='(a)') 'Warning: cmplx_newton_spec: degree=0 and poly(1)/=0, no roots'
          RETURN
        else
          root=-poly(1)/poly(2)
          RETURN
        END IF
      END IF
    END IF
    !  end EXTREME failsafe

    good_to_go=.false.

    DO i=1,MAX_ITERS
      faq=1._wp

      ! prepare stoping criterion
      ! calculate value of polynomial and its first two derivatives
      p  =poly(degree+1)
      dp =zero

      IF (mod(i,10)==1) THEN ! calculate stopping criterion every tenth iteration
        ek=abs(poly(degree+1))
        absroot=abs(root)
        DO k=degree,1,-1 ! Horner Scheme, see for eg.  Numerical Recipes Sec. 5.3 how to evaluate polynomials and derivatives
          dp =p + dp*root
          p  =poly(k)+p*root    ! b_k
          ! Adams, Duane A., 1967, "A stopping criterion for polynomial root finding",
          ! Communications of the ACM, Volume 10 Issue 10, Oct. 1967, p. 655
          ! ftp://reports.stanford.edu/pub/cstr/reports/cs/tr/67/55/CS-TR-67-55.pdf
          ! Eq 8.
          ek=absroot*ek+abs(p)
        END DO
        stopping_crit2=(FRAC_ERR*ek)**2
      else               ! calculate just the value and derivative
        DO k=degree,1,-1 ! Horner Scheme, see for eg.  Numerical Recipes Sec. 5.3 how to evaluate polynomials and derivatives
          dp =p + dp*root
          p  =poly(k)+p*root    ! b_k
        END DO
      END IF
      iter=iter+1


      abs2p=conjg(p)*p
      IF (abs2p==0._wp) RETURN

      IF (abs2p<stopping_crit2) THEN ! (simplified a little Eq. 10 of Adams 1967)
        IF (dp==zero) RETURN ! if we have problem with zero, but we are close to the root, just accept
        ! DO additional iteration if we are less than 10x from stopping criterion
        IF (abs2p<0.01_wp*stopping_crit2) THEN
          RETURN ! RETURN immediately, because we are at very good place
        else
          good_to_go=.true. ! do one iteration more
        END IF
      else
        good_to_go=.false. ! reset if we are outside the zone of the root
      END IF


      IF (dp==zero) THEN
        ! problem with zero
        dx=(abs(root)+1._wp)*exp(cmplx(0._wp,FRAC_JUMPS(mod(i,FRAC_JUMP_LEN)+1)*2._wp*pi,wp)) ! make some random jump
      else
        dx=p/dp  ! Newton method, see http://en.wikipedia.org/wiki/Newton's_method
      END IF



      newroot=root-dx
      IF (newroot==root) RETURN ! nothing changes -> RETURN
      IF (good_to_go) THEN       ! this was jump already after stopping criterion was met
        root=newroot
        RETURN
      END IF

      IF (mod(i,FRAC_JUMP_EVERY)==0) THEN ! decide whether to do a jump of modified length (to break cycles)
        faq=FRAC_JUMPS(mod(i/FRAC_JUMP_EVERY-1,FRAC_JUMP_LEN)+1)
        newroot=root-faq*dx ! do jump of some semi-random length (0<faq<1)
      END IF
      root=newroot
    END DO
    success=.false.
    RETURN
    ! too many iterations here
  END SUBROUTINE cmplx_newton_spec


  !>-------------------------------------------------------------------!
  !> _8_                     CMPLX_LAGUERRE2NEWTON                     !
  !>-------------------------------------------------------------------!
  !> SUBROUTINE finds one root of a COMPLEX polynomial using
  !> Laguerre's method, Second-order General method and Newton's
  !> method - depending on the value of function F, which is a
  !> combination of second derivative, first derivative and
  !> value of polynomial [F=-(p"*p)/(p'p')].
  !>
  !> SUBROUTINE has 3 modes of operation. It starts with mode=2
  !> which is the Laguerre's method, and continues until F
  !> becames F<0.50, at which point, it switches to mode=1,
  !> i.e., SG method (see paper). While in the first two
  !> modes, routine calculates stopping criterion once per every
  !> iteration. Switch to the last mode, Newton's method, (mode=0)
  !> happens when becomes F<0.05. In this mode, routine calculates
  !> stopping criterion only once, at the beginning, under an
  !> assumption that we are already very close to the root.
  !> If there are more than 10 iterations in Newton's mode,
  !> it means that in fact we were far from the root, and
  !> routine goes back to Laguerre's method (mode=2).
  !>
  !> Uses 'root' value as a starting point (!!!!!)
  !> Remember to initialize 'root' to some initial guess or to
  !> point (0,0) if you have no prior knowledge.
  !>
  !> poly - is an array of polynomial cooefs
  !>        length = degree+1, poly(1) is constant
  !>               1              2             3
  !>          poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + ...
  !> degree - a degree of the polynomial
  !> root - input: guess for the value of a root
  !>        output: a root of the polynomial
  !> iter - number of iterations performed (the number of polynomial
  !>        evaluations and stopping criterion evaluation)
  !> success - is false if routine reaches maximum number of iterations
  !> starting_mode - this should be by default = 2. However if you
  !>                 choose to start with SG method put 1 instead.
  !>                 Zero will cause the routine to
  !>                 start with Newton for first 10 iterations, and
  !>                 then go back to mode 2.
  !>
  !>
  !> For a summary of the method see the paper: Skowron & Gould (2012)
  !>
  RECURSIVE SUBROUTINE cmplx_laguerre2newton(poly, degree, root, iter, success, starting_mode)
    IMPLICIT NONE
    INTEGER, PARAMETER :: MAX_ITERS=50
    ! constants needed to break cycles in the scheme
    INTEGER, PARAMETER :: FRAC_JUMP_EVERY=10
    INTEGER, PARAMETER :: FRAC_JUMP_LEN=10
    real(KIND=wp), DIMENSION(FRAC_JUMP_LEN), PARAMETER :: FRAC_JUMPS=(/0.64109297_wp, &
                                          0.91577881_wp, 0.25921289_wp,  0.50487203_wp, &
                                          0.08177045_wp, 0.13653241_wp,  0.306162_wp  , &
                                          0.37794326_wp, 0.04618805_wp,  0.75132137_wp/) ! some random numbers
    real(KIND=wp), PARAMETER :: pi = 3.141592653589793_wp
    real(KIND=wp) :: faq ! jump length
    real(KIND=wp), PARAMETER :: FRAC_ERR = 2.0d-15  ! fractional error for KIND=wp (see. Adams 1967 Eqs 9 and 10)
    ! real(KIND=wp), PARAMETER :: FRAC_ERR = 2.0d-7  ! fractional error for KIND=wp (see. Adams 1967 Eqs 9 and 10)

    INTEGER, INTENT(IN) :: degree
    COMPLEX(KIND=wp), DIMENSION(degree+1), INTENT(IN)  :: poly
    INTEGER, INTENT(OUT) :: iter
    COMPLEX(KIND=wp), INTENT(INOUT) :: root
    INTEGER, INTENT(IN) :: starting_mode
    LOGICAL, INTENT(OUT) :: success


    COMPLEX(KIND=wp) :: p         ! value of polynomial
    COMPLEX(KIND=wp) :: dp        ! value of 1st derivative
    COMPLEX(KIND=wp) :: d2p_half  ! value of 2nd derivative
    INTEGER :: i, j, k
    LOGICAL :: good_to_go
    !COMPLEX(KIND=wp) :: G, H, G2
    COMPLEX(KIND=wp) :: denom, denom_sqrt, dx, newroot
    real(KIND=wp) :: ek, absroot, abs2p, abs2_F_half
    COMPLEX(KIND=wp) :: fac_netwon, fac_extra, F_half, c_one_nth
    real(KIND=wp) :: one_nth, n_1_nth, two_n_div_n_1
    INTEGER :: mode
    COMPLEX(KIND=wp), PARAMETER :: c_one=cmplx(1._wp,0._wp,wp)
    COMPLEX(KIND=wp), PARAMETER :: zero=cmplx(0._wp,0._wp,wp)
    real(KIND=wp) :: stopping_crit2

    CHARACTER(len=*), PARAMETER :: RoutineName = 'cmplx_laguerre2newton'

    iter=0
    success=.true.

    ! next if-END IF block is an EXTREME failsafe, not usually needed, and thus turned off in this version.
    IF (.false.) THEN ! change false-->true if you would like to use caution about having first coefficient == 0
      IF (degree<0) THEN
        WRITE(umMessage,FMT='(a)')  'Error: cmplx_laguerre2newton: degree<0'
        CALL umPrint(umMessage,src=RoutineName)
        cmessage = 'fail 1ac failed'
        icode = 1
        CALL ereport(Modulename//':'//RoutineName,icode,cmessage)
      END IF
      IF (poly(degree+1)==zero) THEN
        IF (degree==0) RETURN
        CALL cmplx_laguerre2newton(poly, degree-1, root, iter, success, starting_mode)
        RETURN
      END IF
      IF (degree<=1) THEN
        IF (degree==0) THEN  ! we know from previous check than poly(1) not equal zero
          success=.false.
          ! WRITE(std_out,FMT='(a)') 'Warning: cmplx_laguerre2newton: degree=0 and poly(1)/=0, no roots'
          RETURN
        else
          root=-poly(1)/poly(2)
          RETURN
        END IF
      END IF
    END IF
    !  end EXTREME failsafe

    j=1
    good_to_go=.false.

    mode=starting_mode  ! mode=2 full laguerre, mode=1 SG, mode=0 newton

    DO ! infinite loop, just to be able to come back from newton, if more than 10 iteration there

    !------------------------------------------------------------- mode 2
    IF (mode>=2) THEN  ! LAGUERRE'S METHOD
      one_nth=1._wp/degree
      n_1_nth=(degree-1._wp)*one_nth
      two_n_div_n_1=2._wp/n_1_nth
      c_one_nth=cmplx(one_nth,0._wp,wp)

      DO i=1,MAX_ITERS  !
        faq=1._wp

        ! prepare stoping criterion
        ek=abs(poly(degree+1))
        absroot=abs(root)
        ! calculate value of polynomial and its first two derivatives
        p  =poly(degree+1)
        dp =zero
        d2p_half=zero
        DO k=degree,1,-1 ! Horner Scheme, see for eg.  Numerical Recipes Sec. 5.3 how to evaluate polynomials and derivatives
          d2p_half=dp + d2p_half*root
          dp =p + dp*root
          p  =poly(k)+p*root    ! b_k
          ! Adams, Duane A., 1967, "A stopping criterion for polynomial root finding",
          ! Communications of the ACM, Volume 10 Issue 10, Oct. 1967, p. 655
          ! ftp://reports.stanford.edu/pub/cstr/reports/cs/tr/67/55/CS-TR-67-55.pdf
          ! Eq 8.
          ek=absroot*ek+abs(p)
        END DO
        abs2p=conjg(p)*p !abs(p)
        iter=iter+1
        IF (abs2p==0._wp) RETURN

        stopping_crit2=(FRAC_ERR*ek)**2
        IF (abs2p<stopping_crit2) THEN ! (simplified a little Eq. 10 of Adams 1967)
          ! do additional iteration if we are less than 10x from stopping criterion
          IF (abs2p<0.01_wp*stopping_crit2) THEN ! ten times better than stopping criterion
            RETURN ! RETURN immediately, because we are at very good place
          else
            good_to_go=.true. ! do one iteration more
          END IF
        else
          good_to_go=.false. ! reset if we are outside the zone of the root
        END IF


        fac_netwon=p/dp
        fac_extra=d2p_half/dp
        F_half=fac_netwon*fac_extra

        abs2_F_half=conjg(F_half)*F_half
        IF (abs2_F_half<=0.0625_wp) THEN     ! F<0.50, F/2<0.25
          ! go to SG method
          IF (abs2_F_half<=0.000625_wp) THEN ! F<0.05, F/2<0.025
            mode=0 ! go to Newton's
          else
            mode=1 ! go to SG
          END IF
        END IF


        denom_sqrt=sqrt(c_one-two_n_div_n_1*F_half)

        ! NEXT LINE PROBABLY CAN BE COMMENTED OUT
        IF (real(denom_sqrt,wp)>=0._wp) THEN
          ! real part of a square root is positive for probably all compilers. You can
          ! test this on your compiler and if so, you can omit this check
          denom=c_one_nth+n_1_nth*denom_sqrt
        else
          denom=c_one_nth-n_1_nth*denom_sqrt
        END IF
        IF (denom==zero) THEN !test if demoninators are > 0.0 not to divide by zero
          dx=(abs(root)+1._wp)*exp(cmplx(0._wp,FRAC_JUMPS(mod(i,FRAC_JUMP_LEN)+1)*2._wp*pi,wp)) ! make some random jump
        else
          dx=fac_netwon/denom
        END IF

        newroot=root-dx
        IF (newroot==root) RETURN ! nothing changes -> RETURN
        IF (good_to_go) THEN       ! this was jump already after stopping criterion was met
          root=newroot
          RETURN
        END IF

        IF (mode/=2) THEN
          root=newroot
          j=i+1    ! remember iteration index
          exit     ! go to Newton's or SG
        END IF

        IF (mod(i,FRAC_JUMP_EVERY)==0) THEN ! decide whether to do a jump of modified length (to break cycles)
          faq=FRAC_JUMPS(mod(i/FRAC_JUMP_EVERY-1,FRAC_JUMP_LEN)+1)
          newroot=root-faq*dx ! do jump of some semi-random length (0<faq<1)
        END IF
        root=newroot
      END DO ! do mode 2

      IF (i>=MAX_ITERS) THEN
        success=.false.
        RETURN
      END IF

    END IF ! if mode 2


    !------------------------------------------------------------- mode 1
    IF (mode==1) THEN  ! SECOND-ORDER GENERAL METHOD (SG)

      DO i=j,MAX_ITERS  !
        faq=1._wp

        ! calculate value of polynomial and its first two derivatives
        p  =poly(degree+1)
        dp =zero
        d2p_half=zero
        IF (mod(i-j,10)==0) THEN
          ! prepare stoping criterion
          ek=abs(poly(degree+1))
          absroot=abs(root)
          DO k=degree,1,-1 ! Horner Scheme, see for eg.  Numerical Recipes Sec. 5.3 how to evaluate polynomials and derivatives
            d2p_half=dp + d2p_half*root
            dp =p + dp*root
            p  =poly(k)+p*root    ! b_k
            ! Adams, Duane A., 1967, "A stopping criterion for polynomial root finding",
            ! Communications of the ACM, Volume 10 Issue 10, Oct. 1967, p. 655
            ! ftp://reports.stanford.edu/pub/cstr/reports/cs/tr/67/55/CS-TR-67-55.pdf
            ! Eq 8.
            ek=absroot*ek+abs(p)
          END DO
          stopping_crit2=(FRAC_ERR*ek)**2
        else
          DO k=degree,1,-1 ! Horner Scheme, see for eg.  Numerical Recipes Sec. 5.3 how to evaluate polynomials and derivatives
            d2p_half=dp + d2p_half*root
            dp =p + dp*root
            p  =poly(k)+p*root    ! b_k
          END DO
        END IF


        abs2p=conjg(p)*p !abs(p)**2
        iter=iter+1
        IF (abs2p==0._wp) RETURN


        IF (abs2p<stopping_crit2) THEN ! (simplified a little Eq. 10 of Adams 1967)
          IF (dp==zero) RETURN
          ! do additional iteration if we are less than 10x from stopping criterion
          IF (abs2p<0.01_wp*stopping_crit2) THEN ! ten times better than stopping criterion
            RETURN ! RETURN immediately, because we are at very good place
          else
            good_to_go=.true. ! do one iteration more
          END IF
        else
          good_to_go=.false. ! reset if we are outside the zone of the root
        END IF

        IF (dp==zero) THEN !test if demoninators are > 0.0 not to divide by zero
          dx=(abs(root)+1._wp)*exp(cmplx(0._wp,FRAC_JUMPS(mod(i,FRAC_JUMP_LEN)+1)*2._wp*pi,wp)) ! make some random jump
        else
          fac_netwon=p/dp
          fac_extra=d2p_half/dp
          F_half=fac_netwon*fac_extra

          abs2_F_half=conjg(F_half)*F_half
          IF (abs2_F_half<=0.000625_wp) THEN ! F<0.05, F/2<0.025
            mode=0 ! set Newton's, go there after jump
          END IF

          dx=fac_netwon*(c_one+F_half)  ! SG
        END IF

        newroot=root-dx
        IF (newroot==root) RETURN ! nothing changes -> RETURN
        IF (good_to_go) THEN       ! this was jump already after stopping criterion was met
          root=newroot
          RETURN
        END IF

        IF (mode/=1) THEN
          root=newroot
          j=i+1    ! remember iteration number
          exit     ! go to Newton's
        END IF

        IF (mod(i,FRAC_JUMP_EVERY)==0) THEN ! decide whether to do a jump of modified length (to break cycles)
          faq=FRAC_JUMPS(mod(i/FRAC_JUMP_EVERY-1,FRAC_JUMP_LEN)+1)
          newroot=root-faq*dx ! do jump of some semi-random length (0<faq<1)
        END IF
        root=newroot



      END DO ! do mode 1

      IF (i>=MAX_ITERS) THEN
        success=.false.
        RETURN
      END IF

    END IF ! if mode 1


    !------------------------------------------------------------- mode 0
    IF (mode==0) THEN  ! NEWTON'S METHOD

      DO i=j,j+10  ! do only 10 iterations the most, THEN go back to full Laguerre's
        faq=1._wp


        ! calculate value of polynomial and its first two derivatives
        p  =poly(degree+1)
        dp =zero
        IF (i==j) THEN ! calculate stopping crit only once at the begining
          ! prepare stoping criterion
          ek=abs(poly(degree+1))
          absroot=abs(root)
          DO k=degree,1,-1 ! Horner Scheme, see for eg.  Numerical Recipes Sec. 5.3 how to evaluate polynomials and derivatives
            dp =p + dp*root
            p  =poly(k)+p*root    ! b_k
            ! Adams, Duane A., 1967, "A stopping criterion for polynomial root finding",
            ! Communications of the ACM, Volume 10 Issue 10, Oct. 1967, p. 655
            ! ftp://reports.stanford.edu/pub/cstr/reports/cs/tr/67/55/CS-TR-67-55.pdf
            ! Eq 8.
            ek=absroot*ek+abs(p)
          END DO
          stopping_crit2=(FRAC_ERR*ek)**2
        else        !
          DO k=degree,1,-1 ! Horner Scheme, see for eg.  Numerical Recipes Sec. 5.3 how to evaluate polynomials and derivatives
            dp =p + dp*root
            p  =poly(k)+p*root    ! b_k
          END DO
        END IF
        abs2p=conjg(p)*p !abs(p)**2
        iter=iter+1
        IF (abs2p==0._wp) RETURN


        IF (abs2p<stopping_crit2) THEN ! (simplified a little Eq. 10 of Adams 1967)
          IF (dp==zero) RETURN
          ! do additional iteration if we are less than 10x from stopping criterion
          IF (abs2p<0.01_wp*stopping_crit2) THEN ! ten times better than stopping criterion
            RETURN ! RETURN immediately, because we are at very good place
          else
            good_to_go=.true. ! do one iteration more
          END IF
        else
          good_to_go=.false. ! reset if we are outside the zone of the root
        END IF

        IF (dp==zero) THEN ! test if demoninators are > 0.0 not to divide by zero
          dx=(abs(root)+1._wp)*exp(cmplx(0._wp,FRAC_JUMPS(mod(i,FRAC_JUMP_LEN)+1)*2._wp*pi,wp)) ! make some random jump
        else
          dx=p/dp
        END IF

        newroot=root-dx
        IF (newroot==root) RETURN ! nothing changes -> RETURN
        IF (good_to_go) THEN
          root=newroot
          RETURN
        END IF

        ! this loop is done only 10 times. So skip this check
        !IF (mod(i,FRAC_JUMP_EVERY)==0) THEN ! decide whether to do a jump of modified length (to break cycles)
        !  faq=FRAC_JUMPS(mod(i/FRAC_JUMP_EVERY-1,FRAC_JUMP_LEN)+1)
        !  newroot=root-faq*dx ! do jump of some semi-random length (0<faq<1)
        !END IF
        root=newroot

      END DO ! do mode 0 10 times

      IF (iter>=MAX_ITERS) THEN
        ! too many iterations here
        success=.false.
        RETURN
      END IF
      mode=2 ! go back to Laguerre's. This happens when we were unable to converge in 10 iterations with Newton's

    END IF ! IF mode 0

    END DO ! end of infinite loop

    !-------------------------------------------------------------
    success=.false.
  END SUBROUTINE cmplx_laguerre2newton


  !>-------------------------------------------------------------------!
  !> _9_                     SOLVE_QUADRATIC_EQ                        !
  !>-------------------------------------------------------------------!
  !> Quadratic equation solver for COMPLEX polynomial (degree=2)
  SUBROUTINE solve_quadratic_eq(x0,x1,poly)
    IMPLICIT NONE
    COMPLEX(KIND=wp), INTENT(OUT) :: x0, x1
    COMPLEX(KIND=wp), DIMENSION(*), INTENT(IN) :: poly ! coeffs of the polynomial
    ! poly - is an array of polynomial cooefs, length = degree+1, poly(1) is constant
    !             1              2             3
    !        poly(1) x^0 + poly(2) x^1 + poly(3) x^2
    COMPLEX(KIND=wp) :: a, b, c, b2, delta

    COMPLEX(KIND=wp) :: val, x
    INTEGER :: i

    a=poly(3)
    b=poly(2)
    c=poly(1)
    ! quadratic equation: a z^2 + b z + c = 0

    b2=b*b
    delta=sqrt(b2-4._wp*(a*c))
    IF ( real(conjg(b)*delta,wp)>=0._wp ) THEN  ! scallar product to decide the sign yielding bigger magnitude
      x0=-0.5_wp*(b+delta)
    else
      x0=-0.5_wp*(b-delta)
    END IF
    IF (x0==cmplx(0._wp,0._wp,wp)) THEN
      x1=cmplx(0._wp,0._wp,wp)
    else ! Viete's formula
      x1=c/x0
      x0=x0/a
    END IF


    IF (.false.) THEN  ! print the results

      x=x0
      val=poly(3)
      DO i=2,1,-1
        val=val*x+poly(i)
      END DO
      ! WRITE(std_out,FMT='(2f19.15,a3,2f19.15)') x,' ->',val

      x=x1
      val=poly(3)
      DO i=2,1,-1
        val=val*x+poly(i)
      END DO
      ! WRITE(std_out,FMT='(2f19.15,a3,2f19.15)') x,' ->',val

    END IF

  END SUBROUTINE solve_quadratic_eq


  !>-------------------------------------------------------------------!
  !> _10_                    SOLVE_CUBIC_EQ                            !
  !>-------------------------------------------------------------------!
  !> Cubic equation solver for COMPLEX polynomial (degree=3)
  !> http://en.wikipedia.org/wiki/Cubic_function   Lagrange's method
  SUBROUTINE solve_cubic_eq(x0,x1,x2,poly)
    IMPLICIT NONE
    COMPLEX(KIND=wp), INTENT(OUT) :: x0, x1, x2
    COMPLEX(KIND=wp), DIMENSION(*), INTENT(IN) :: poly ! coeffs of the polynomial
    ! poly - is an array of polynomial cooefs, length = degree+1, poly(1) is constant
    !             1              2             3             4
    !        poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + poly(4) x^3
    COMPLEX(KIND=wp), PARAMETER :: zeta =cmplx(-0.5_wp, 0.8660254037844386_wp, wp)  ! sqrt3(1)
    COMPLEX(KIND=wp), PARAMETER :: zeta2=cmplx(-0.5_wp,-0.8660254037844386_wp, wp)  ! sqrt3(1)**2
    real(KIND=wp), PARAMETER    :: third=0.3333333333333333_wp                    ! 1/3
    COMPLEX(KIND=wp) :: s0, s1, s2
    COMPLEX(KIND=wp) :: E1 ! x0+x1+x2
    COMPLEX(KIND=wp) :: E2 ! x0x1+x1x2+x2x0
    COMPLEX(KIND=wp) :: E3 ! x0x1x2
    COMPLEX(KIND=wp) :: A, B, a_1, E12
    COMPLEX(KIND=wp) :: delta, A2

    COMPLEX(KIND=wp) :: val, x
    INTEGER :: i

    a_1=poly(4)**(-1)
    E1=-poly(3)*a_1
    E2=poly(2)*a_1
    E3=-poly(1)*a_1

    s0=E1
    E12=E1*E1
    A=2._wp*E1*E12-9._wp*E1*E2+27._wp*E3  ! =  s1^3 + s2^3
    B=E12-3._wp*E2                    !  = s1 s2
    ! quadratic equation: z^2-Az+B^3=0  where roots are equal to s1^3 and s2^3
    A2=A*A
    delta=sqrt(A2-4._wp*(B*B*B))
    IF ( real(conjg(A)*delta,wp)>=0._wp ) THEN ! scallar product to decide the sign yielding bigger magnitude
      s1=(0.5_wp*(A+delta))**third
    else
      s1=(0.5_wp*(A-delta))**third
    END IF
    IF (s1==cmplx(0._wp,0._wp,wp)) THEN
      s2=cmplx(0._wp,0._wp,wp)
    else
      s2=B/s1
    END IF


    x0=third*(s0+s1+s2)
    x1=third*(s0+s1*zeta2+s2*zeta )
    x2=third*(s0+s1*zeta +s2*zeta2)


    IF (.false.) THEN  ! print the results

      x=x0
      val=poly(4)
      DO i=3,1,-1
        val=val*x+poly(i)
      END DO
      ! WRITE(std_out,FMT='(2f19.15,a3,2f19.15)') x,' ->',val

      x=x1
      val=poly(4)
      DO i=3,1,-1
        val=val*x+poly(i)
      END DO
      ! WRITE(std_out,FMT='(2f19.15,a3,2f19.15)') x,' ->',val

      x=x2
      val=poly(4)
      DO i=3,1,-1
        val=val*x+poly(i)
      END DO
      ! WRITE(std_out,FMT='(2f19.15,a3,2f19.15)') x,' ->',val


    END IF
  END SUBROUTINE solve_cubic_eq


  !>-------------------------------------------------------------------!
  !> _11_                    DIVIDE_POLY_1                             !
  !>-------------------------------------------------------------------!
  !> SUBROUTINE will divide polynomial 'polyin' by (x-p)
  !> results will be returned in polynomial 'polyout' of degree-1
  !> The remainder of the division will be returned in 'remainder'
  !>
  !> You can provide same array as 'polyin' and 'polyout' - this
  !> routine will work fine, though it will not set to zero the
  !> unused, highest coefficient in the output array. You just have
  !> remember the proper degree of a polynomial.
  SUBROUTINE divide_poly_1(polyout, remainder, p, polyin, degree)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: degree
    COMPLEX(KIND=wp), DIMENSION(degree), INTENT(OUT) :: polyout
    COMPLEX(KIND=wp), INTENT(OUT) :: remainder
    COMPLEX(KIND=wp), INTENT(IN) :: p
    COMPLEX(KIND=wp), DIMENSION(degree+1), INTENT(IN) :: polyin ! coeffs of the polynomial
    ! poly - is an array of polynomial cooefs, length = degree+1, poly(1) is constant
    !             1              2             3
    !        poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + ...
    INTEGER :: i
    COMPLEX(KIND=wp) :: coef, prev

    coef=polyin(degree+1)
    polyout=polyin(1:degree)
    DO i=degree,1,-1
      prev=polyout(i)
      polyout(i)=coef
      coef=prev+p*coef
    END DO
    remainder=coef
    RETURN
  END SUBROUTINE divide_poly_1


  !>-------------------------------------------------------------------!
  !> _12_                    EVAL_POLY                                 !
  !>-------------------------------------------------------------------!
  !> Evaluation of the COMPLEX polynomial 'poly' of a given degree
  !> at the point 'x'. This routine calculates also the simplified
  !> Adams' (1967) stopping criterion. ('errk' should be multiplied
  !> by 2d-15 for double precisioni,real*8, arithmetic)
  COMPLEX(KIND=wp) function eval_poly(x, poly, degree, errk)
    IMPLICIT NONE
    COMPLEX(KIND=wp), INTENT(IN) :: x
    INTEGER, INTENT(IN) :: degree
    real(KIND=wp), INTENT(OUT) :: errk !
    COMPLEX(KIND=wp), DIMENSION(degree+1), INTENT(IN) :: poly ! coeffs of the polynomial
    ! poly - is an array of polynomial cooefs, length = degree+1, poly(1) is constant
    !             1              2             3
    !        poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + ...
    INTEGER :: i
    COMPLEX(KIND=wp) :: val
    real(KIND=wp) :: absx

    ! prepare stoping criterion
    errk=abs(poly(degree+1))
    val=poly(degree+1)
    absx=abs(x)
    DO i=degree,1,-1  ! Horner Scheme, see for eg.  Numerical Recipes Sec. 5.3 how to evaluate polynomials and derivatives
      val=val*x+poly(i)
      ! Adams, Duane A., 1967, "A stopping criterion for polynomial root finding",
      ! Communications of the ACM, Volume 10 Issue 10, Oct. 1967, p. 655
      ! ftp://reports.stanford.edu/pub/cstr/reports/cs/tr/67/55/CS-TR-67-55.pdf
      ! Eq 8.
      errk=errk*absx+abs(val)
    END DO
    eval_poly=val

    ! IF (abs(val)<2d-15*errk) RETURN  ! (simplified a little Eq. 10 of Adams 1967)

    RETURN
  END function eval_poly


  !>-------------------------------------------------------------------!
  !> _13_                    MULTIPLY_POLY_1                           !
  !>-------------------------------------------------------------------!
  !> SUBROUTINE will multiply polynomial 'polyin' by (x-p)
  !> results will be returned in polynomial 'polyout' of degree+1
  !>
  !> You can provide same array as 'polyin' and 'polyout' - this
  !> routine will work fine.
  SUBROUTINE multiply_poly_1(polyout, p, polyin, degree)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: degree  ! OLD degree, new will be +1
    COMPLEX(KIND=wp), DIMENSION(degree+2), INTENT(OUT) :: polyout
    COMPLEX(KIND=wp), INTENT(IN) :: p
    COMPLEX(KIND=wp), DIMENSION(degree+1), INTENT(IN) :: polyin ! coeffs of the polynomial
    ! poly - is an array of polynomial cooefs, length = degree+1, poly(1) is constant
    !             1              2             3
    !        poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + ...
    INTEGER :: i

    polyout(1:degree+1)=polyin(1:degree+1) ! copy

    polyout(degree+2)=polyout(degree+1)
    DO i=degree+1,2,-1
      polyout(i)=polyout(i-1)-polyout(i)*p
    END DO
    polyout(1)=-polyout(1)*p
    RETURN
  END SUBROUTINE multiply_poly_1


  !>-------------------------------------------------------------------!
  !> _14_                    CREATE_POLY_FROM_ROOTS                    !
  !>-------------------------------------------------------------------!
  !> Routine will build polynomial from a set of points given in
  !> the array 'roots'. These points will be zeros of the resulting
  !> polynomial.
  !>
  !> poly - is an array of polynomial cooefs, length = degree+1, poly(1) is constant
  !>             1              2             3
  !>        poly(1) x^0 + poly(2) x^1 + poly(3) x^2 + ...
  !> degree - is and INTEGER denoting size of the 'roots' array
  !> a - gives the leading coefficient of the resutling polynomial
  !> roots - input array of points, size=degree
  !>
  !> This SUBROUTINE works, but it is not optimal - it will work
  !> up to a polynomial of degree~50, if you would like to have
  !> more robust routine, up to a degree ~ 2000, you should
  !> split your factors into a binary tree, and then multiply
  !> leafs level by level from down up with SUBROUTINE like:
  !> multiply_poly for arbitraty polynomial multiplications
  !> not multiply_poly_1.
  SUBROUTINE create_poly_from_roots(poly, degree, a, roots)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: degree
    COMPLEX(KIND=wp), DIMENSION(degree+1), INTENT(OUT) :: poly
    COMPLEX(KIND=wp), INTENT(IN) :: a
    COMPLEX(KIND=wp), DIMENSION(degree), INTENT(IN) :: roots
    !
    INTEGER :: i
    !
    poly=cmplx(0._wp,0._wp,wp)
    poly(1)=a  ! leading coeff of the polynomial
    DO i=1,degree
      CALL multiply_poly_1(poly, roots(i), poly, i-1)
    END DO
  END SUBROUTINE create_poly_from_roots


  !-------------------------------------------------------------------!


END MODULE mo_parsec_roots


