!===============================================================================
! laplacian_mod.f90
!   グラフラプラシアン行列 (L = D - A) の構築・出力と、
!   LAPACK (dsyev) による全固有値 (降順) の計算・出力モジュール
!===============================================================================
module laplacian_mod
  use iso_fortran_env, only: real64
  implicit none
  private
  public :: build_laplacian_matrix, compute_laplacian_eigen, &
            write_laplacian, write_eigenvalues

  interface
    subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
      import :: real64
      character(len=1), intent(in) :: jobz, uplo
      integer, intent(in) :: n, lda, lwork
      integer, intent(out) :: info
      real(real64), intent(inout) :: a(lda, *)
      real(real64), intent(out) :: w(*), work(*)
    end subroutine dsyev
  end interface

contains

  ! エッジリスト (2, E) から V x V グラフラプラシアン行列 L = D - A を構築
  subroutine build_laplacian_matrix(V, E, edge_list, L)
    integer, intent(in) :: V, E, edge_list(2, E)
    real(real64), allocatable, intent(out) :: L(:, :)
    integer :: k, u, w

    allocate(L(V, V))
    L = 0.0_real64
    do k = 1, E
      u = edge_list(1, k); w = edge_list(2, k)
      if (u == w) cycle
      L(u, u) = L(u, u) + 1.0_real64; L(w, w) = L(w, w) + 1.0_real64
      L(u, w) = L(u, w) - 1.0_real64; L(w, u) = L(w, u) - 1.0_real64
    end do
  end subroutine build_laplacian_matrix

  ! LAPACK dsyev で全固有値を降順 (eigvals(1) >= ... >= eigvals(n)) に計算
  subroutine compute_laplacian_eigen(L, eigvals)
    real(real64), intent(in) :: L(:, :)
    real(real64), allocatable, intent(out) :: eigvals(:)
    integer :: n, lwork, info
    real(real64) :: wquery(1)
    real(real64), allocatable :: a(:, :), work(:)

    n = size(L, 1)
    allocate(eigvals(n), a(n, n))
    a = L
    call dsyev('N', 'U', n, a, n, eigvals, wquery, -1, info)
    lwork = max(1, nint(wquery(1)))
    allocate(work(lwork))
    call dsyev('N', 'U', n, a, n, eigvals, work, lwork, info)
    if (info /= 0) stop 'compute_laplacian_eigen: dsyev failed'
    eigvals = eigvals(n:1:-1)
  end subroutine compute_laplacian_eigen

  ! グラフラプラシアン行列 (V x V) を整数形式で書き出し
  subroutine write_laplacian(filename, L)
    character(len=*), intent(in) :: filename
    real(real64), intent(in) :: L(:, :)
    integer :: unit, ios, i

    open(newunit=unit, file=filename, status='replace', action='write', iostat=ios)
    if (ios /= 0) stop 'write_laplacian: ファイルを作成できません'
    do i = 1, size(L, 1)
      write(unit, '(*(i0,:,1x))') nint(L(i, :))
    end do
    close(unit)
  end subroutine write_laplacian

  ! 固有値一覧 (1行に "モード番号 固有値") を書き出し
  subroutine write_eigenvalues(filename, eigvals)
    character(len=*), intent(in) :: filename
    real(real64), intent(in) :: eigvals(:)
    integer :: unit, ios, k

    open(newunit=unit, file=filename, status='replace', action='write', iostat=ios)
    if (ios /= 0) stop 'write_eigenvalues: ファイルを作成できません'
    do k = 1, size(eigvals)
      write(unit, '(i0,1x,es24.16e3)') k, eigvals(k)
    end do
    close(unit)
  end subroutine write_eigenvalues

end module laplacian_mod
