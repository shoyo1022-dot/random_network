!===============================================================================
! laplacian_mod.f90
!   グラフラプラシアン行列 (D - A / 正規化ラプラシアン) の構築と
!   LAPACK (dsyev) による固有値・固有ベクトル計算モジュール
!
!   コンパイル例:
!     gfortran -O2 adjacency_list_mod.f90 laplacian_mod.f90 run_laplacian.f90 -o run_laplacian.exe -llapack -lblas
!     (高速版: -lopenblas)
!===============================================================================
module laplacian_mod
  use iso_fortran_env, only: real64
  implicit none
  private
  public :: build_laplacian_matrix, build_laplacian_from_adj, &
            compute_laplacian_eigen, solve_laplacian_from_edges, &
            write_laplacian, write_eigenvalues, write_eigenvector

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

  !-----------------------------------------------------------------------------
  ! エッジリスト (2, E) から V x V グラフラプラシアン行列 L を構築
  !   normalized=.false. (既定): L = D - A
  !   normalized=.true.        : L_sym = I - D^(-1/2) A D^(-1/2)
  !-----------------------------------------------------------------------------
  subroutine build_laplacian_matrix(V, E, edge_list, L, normalized)
    integer, intent(in) :: V, E
    integer, intent(in) :: edge_list(2, E)
    real(real64), allocatable, intent(out) :: L(:, :)
    logical, intent(in), optional :: normalized
    integer :: k, u, w

    if (V < 1) stop 'build_laplacian_matrix: V must be >= 1'
    allocate(L(V, V))
    L = 0.0_real64

    do k = 1, E
      u = edge_list(1, k)
      w = edge_list(2, k)
      if (u < 1 .or. u > V .or. w < 1 .or. w > V) stop 'build_laplacian_matrix: index out of range'
      if (u == w) cycle
      L(u, u) = L(u, u) + 1.0_real64
      L(w, w) = L(w, w) + 1.0_real64
      L(u, w) = L(u, w) - 1.0_real64
      L(w, u) = L(w, u) - 1.0_real64
    end do

    if (present(normalized)) then
      if (normalized) call normalize_laplacian(L)
    end if
  end subroutine build_laplacian_matrix

  !-----------------------------------------------------------------------------
  ! 隣接リスト adj_list(V, 0:max_deg) から L を構築
  !-----------------------------------------------------------------------------
  subroutine build_laplacian_from_adj(adj_list, L, normalized)
    integer, intent(in) :: adj_list(:, 0:)
    real(real64), allocatable, intent(out) :: L(:, :)
    logical, intent(in), optional :: normalized
    integer :: V, i, j, w

    V = size(adj_list, 1)
    if (V < 1) stop 'build_laplacian_from_adj: V must be >= 1'
    allocate(L(V, V))
    L = 0.0_real64

    do i = 1, V
      do j = 1, adj_list(i, 0)
        w = adj_list(i, j)
        if (w < 1 .or. w > V) stop 'build_laplacian_from_adj: index out of range'
        if (w == i) cycle
        L(i, i) = L(i, i) + 1.0_real64
        L(i, w) = L(i, w) - 1.0_real64
      end do
    end do

    if (present(normalized)) then
      if (normalized) call normalize_laplacian(L)
    end if
  end subroutine build_laplacian_from_adj

  !-----------------------------------------------------------------------------
  ! LAPACK dsyev で全固有値 (降順) および任意で全固有ベクトルを計算
  !-----------------------------------------------------------------------------
  subroutine compute_laplacian_eigen(L, eigvals, eigvecs)
    real(real64), intent(in) :: L(:, :)
    real(real64), allocatable, intent(out) :: eigvals(:)
    real(real64), allocatable, intent(out), optional :: eigvecs(:, :)

    integer :: n, lwork, info, k
    character(len=1) :: jobz
    real(real64) :: wquery(1), tmp_val
    real(real64), allocatable :: a(:, :), work(:), tmp_vec(:)

    n = size(L, 1)
    if (size(L, 2) /= n .or. n < 1) stop 'compute_laplacian_eigen: L must be a non-empty square matrix'

    jobz = merge('V', 'N', present(eigvecs))
    allocate(eigvals(n), a(n, n))
    a = L

    ! 最適作業配列サイズを取得して対角化を実行
    call dsyev(jobz, 'U', n, a, n, eigvals, wquery, -1, info)
    if (info /= 0) stop 'compute_laplacian_eigen: dsyev workspace query failed'
    lwork = max(1, nint(wquery(1)))
    allocate(work(lwork))

    call dsyev(jobz, 'U', n, a, n, eigvals, work, lwork, info)
    if (info /= 0) stop 'compute_laplacian_eigen: dsyev failed to converge'

    ! dsyev は昇順で返すため降順 (eigvals(1) >= ... >= eigvals(n)) に反転
    if (present(eigvecs)) allocate(tmp_vec(n))
    do k = 1, n / 2
      tmp_val = eigvals(k)
      eigvals(k) = eigvals(n - k + 1)
      eigvals(n - k + 1) = tmp_val
      if (present(eigvecs)) then
        tmp_vec = a(:, k)
        a(:, k) = a(:, n - k + 1)
        a(:, n - k + 1) = tmp_vec
      end if
    end do
    if (present(eigvecs)) then
      call move_alloc(a, eigvecs)
      deallocate(tmp_vec)
    end if
    deallocate(work)
  end subroutine compute_laplacian_eigen

  !-----------------------------------------------------------------------------
  ! エッジリストから一発で固有値 (+ 任意で固有ベクトル) を計算
  !-----------------------------------------------------------------------------
  subroutine solve_laplacian_from_edges(V, E, edge_list, eigvals, eigvecs, normalized)
    integer, intent(in) :: V, E
    integer, intent(in) :: edge_list(2, E)
    real(real64), allocatable, intent(out) :: eigvals(:)
    real(real64), allocatable, intent(out), optional :: eigvecs(:, :)
    logical, intent(in), optional :: normalized
    real(real64), allocatable :: L(:, :)

    call build_laplacian_matrix(V, E, edge_list, L, normalized=normalized)
    if (present(eigvecs)) then
      call compute_laplacian_eigen(L, eigvals, eigvecs=eigvecs)
    else
      call compute_laplacian_eigen(L, eigvals)
    end if
  end subroutine solve_laplacian_from_edges

  !-----------------------------------------------------------------------------
  ! グラフラプラシアン行列・固有値・固有ベクトルのファイル書き出し
  !   write_laplacian: V x V 行列 (1行に1行分を空白区切りで出力)
  !     全要素が整数 (組合せラプラシアン) なら整数形式、小数が含まれれば実数形式で出力
  !-----------------------------------------------------------------------------
  subroutine write_laplacian(filename, L)
    character(len=*), intent(in) :: filename
    real(real64), intent(in) :: L(:, :)
    integer :: unit, ios, i, n
    logical :: is_int

    open(newunit=unit, file=filename, status='replace', action='write', iostat=ios)
    if (ios /= 0) stop 'write_laplacian: ファイルを作成できません'

    n = size(L, 1)
    is_int = all(abs(L - real(nint(L), real64)) < 1.0e-12_real64)

    if (is_int) then
      do i = 1, n
        write(unit, '(*(i0,:,1x))') nint(L(i, :))
      end do
    else
      do i = 1, n
        write(unit, '(*(es22.14e3,:,1x))') L(i, :)
      end do
    end if
    close(unit)
  end subroutine write_laplacian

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

  subroutine write_eigenvector(filename, vec)
    character(len=*), intent(in) :: filename
    real(real64), intent(in) :: vec(:)
    integer :: unit, ios, i

    open(newunit=unit, file=filename, status='replace', action='write', iostat=ios)
    if (ios /= 0) stop 'write_eigenvector: ファイルを作成できません'
    do i = 1, size(vec)
      write(unit, '(i0,1x,es24.16e3)') i, vec(i)
    end do
    close(unit)
  end subroutine write_eigenvector

  !-----------------------------------------------------------------------------
  ! 内部補助: 組合せラプラシアンを対称正規化ラプラシアンへ変換
  !-----------------------------------------------------------------------------
  subroutine normalize_laplacian(L)
    real(real64), intent(inout) :: L(:, :)
    integer :: n, i, j
    real(real64), allocatable :: s(:)

    n = size(L, 1)
    allocate(s(n))
    do i = 1, n
      s(i) = merge(1.0_real64 / sqrt(L(i, i)), 0.0_real64, L(i, i) > 0.0_real64)
    end do
    do j = 1, n
      do i = 1, n
        L(i, j) = L(i, j) * s(i) * s(j)
      end do
    end do
  end subroutine normalize_laplacian

end module laplacian_mod
