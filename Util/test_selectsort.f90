program test_selectsort
  ! Regression test for audit issue H-5 (issues_qwen_291126.md):
  ! SelectSort mis-used the relative MINLOC index (MINLOC on the section
  ! a(j:) returns a position relative to the section), so for j >= 2 the
  ! sort swapped the wrong element and corrupted the already-sorted prefix.
  ! The four real roots from the code-31 path of QuarticRoots therefore
  ! came back in arbitrary order, e.g. (1,3,4,2) instead of (1,2,3,4).
  !
  ! The discrete recombination/ionization callers test the roots in the
  ! order t1 -> t2 -> t3 -> t4 and take the first crossing time inside the
  ! step, so they rely on ascending order.
  !
  ! Build and run (from the repo root):
  !   gfortran -O1 -fcheck=bounds,do -c src/mod_polynomialroots.F90 -o /tmp/mod_pr.o
  !   gfortran -O1 /tmp/mod_pr.o Util/test_selectsort.f90 -o /tmp/test_selectsort
  !   /tmp/test_selectsort        (exits 0 on success, 1 on failure)
  use mod_polynomialroots
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp), dimension(5) :: a
  complex(dp), dimension(4) :: z
  integer :: code, i, nfail
  real(dp), dimension(4) :: expect

  nfail = 0

  ! (x-1)(x-2)(x-3)(x-4) = x^4 - 10x^3 + 35x^2 - 50x + 24
  a = (/ 24.0d0, -50.0d0, 35.0d0, -10.0d0, 1.0d0 /)
  call QuarticRoots(a, z, code)
  if (code /= 31) then
    print *, 'FAIL: expected outputCode 31, got ', code
    nfail = nfail + 1
  end if
  expect = (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0 /)
  do i = 1, 4
    if (abs(z(i) - expect(i)) > 1.0d-10) then
      print *, 'FAIL: z(', i, ') = ', z(i), ' expected ', expect(i)
      nfail = nfail + 1
    end if
  end do

  ! (x+1)(x+2)(x+3)(x+10) = x^4 + 16x^3 + 71x^2 + 116x + 60;
  ! a second case with a different root layout.
  a = (/ 60.0d0, 116.0d0, 71.0d0, 16.0d0, 1.0d0 /)
  call QuarticRoots(a, z, code)
  if (code /= 31) then
    print *, 'FAIL: expected outputCode 31, got ', code
    nfail = nfail + 1
  end if
  expect = (/ -10.0d0, -3.0d0, -2.0d0, -1.0d0 /)
  do i = 1, 4
    if (abs(z(i) - expect(i)) > 1.0d-8) then
      print *, 'FAIL: z(', i, ') = ', z(i), ' expected ', expect(i)
      nfail = nfail + 1
    end if
  end do

  if (nfail == 0) then
    print *, 'PASS: QuarticRoots code-31 roots returned in ascending order'
  else
    print *, nfail, ' check(s) FAILED'
    stop 1
  end if
end program test_selectsort