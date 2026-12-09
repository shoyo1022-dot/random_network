!===============================================================================
! run_laplacian.f90
!   エッジリストを読み込み、グラフラプラシアン行列 (L = D - A) と
!   降順の全固有値を計算してファイル出力するプログラム
!
!   コンパイル:
!     gfortran -O2 adjacency_list_mod.f90 laplacian_mod.f90 run_laplacian.f90 -o run_laplacian.exe -llapack -lblas
!
!   実行例:
!     .\run_laplacian.exe                                              ! edge_list.txt -> eigenvalues.txt, laplacian.txt
!     .\run_laplacian.exe edge_list_2D.txt eigenvalues_2D.txt laplacian_2D.txt
!===============================================================================
program run_laplacian
  use iso_fortran_env,    only: real64
  use adjacency_list_mod, only: read_edge_list
  use laplacian_mod,      only: build_laplacian_matrix, compute_laplacian_eigen, &
                                write_laplacian, write_eigenvalues
  implicit none

  character(len=256) :: in_file, eig_file, lap_file
  integer :: nargs, V, E, k, n_zero
  integer, allocatable :: edge_list(:, :)
  real(real64), allocatable :: L(:, :), eigvals(:)
  real(real64) :: lambda2

  in_file  = 'edge_list.txt'
  eig_file = 'eigenvalues.txt'
  lap_file = 'laplacian.txt'

  nargs = command_argument_count()
  if (nargs >= 1) call get_command_argument(1, in_file)
  if (nargs >= 2) call get_command_argument(2, eig_file)
  if (nargs >= 3) call get_command_argument(3, lap_file)

  call read_edge_list(trim(in_file), V, E, edge_list)
  call build_laplacian_matrix(V, E, edge_list, L)
  call compute_laplacian_eigen(L, eigvals)

  n_zero  = count(abs(eigvals) < 1.0e-10_real64)
  lambda2 = 0.0_real64
  do k = V, 1, -1
    if (abs(eigvals(k)) >= 1.0e-10_real64) then
      lambda2 = eigvals(k); exit
    end if
  end do

  write(*, '(a,a,a,i0,a,i0)') 'input=', trim(in_file), '  V=', V, '  E=', E
  write(*, '(a,i0,a,f0.8,a,f0.8)') 'zero_eigs=', n_zero, '  lambda_max=', eigvals(1), '  lambda2=', lambda2
  write(*, '(a)') '--- largest 5 / smallest 5 eigenvalues ---'
  do k = 1, min(5, V)
    write(*, '(a,i4,a,f14.8)') '  mode ', k, ' : ', eigvals(k)
  end do
  if (V > 5) then
    do k = max(6, V - 4), V
      write(*, '(a,i4,a,f14.8)') '  mode ', k, ' : ', eigvals(k)
    end do
  end if

  if (trim(lap_file) /= 'none') then
    call write_laplacian(trim(lap_file), L)
    write(*, '(a,a)') 'saved laplacian:   ', trim(lap_file)
  end if
  if (trim(eig_file) /= 'none') then
    call write_eigenvalues(trim(eig_file), eigvals)
    write(*, '(a,a)') 'saved eigenvalues: ', trim(eig_file)
  end if
end program run_laplacian
