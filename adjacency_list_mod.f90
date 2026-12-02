!===============================================================================
! adjacency_list_mod.f90
!   無向グラフのエッジリスト -> 隣接リスト変換モジュール
!
!   adj_list(i,0)        : 頂点 i の次数
!   adj_list(i,1:次数)   : 頂点 i の隣接頂点番号
!   それ以外              : 0
!
!   コンパイル: gfortran -O2 adjacency_list_mod.f90 run_adjacency.f90 -o run_adjacency
!===============================================================================
module adjacency_list_mod
  implicit none
  private
  public :: build_adjacency_list, read_edge_list, write_edge_list, print_adjacency_list

contains

  !---------------------------------------------------------------------------
  ! エッジリスト -> 隣接リスト
  !   V         : 頂点数 (頂点番号は 1..V)
  !   E         : 辺数
  !   edge_list : (2,E)
  !   adj_list  : (V,0:max_degree) に allocate されて返る
  ! 備考: 自己ループ(u,u)は次数に1回だけ数える。多重辺はそのまま重複して格納。
  !---------------------------------------------------------------------------
  subroutine build_adjacency_list(V, E, edge_list, adj_list)
    integer, intent(in) :: V, E
    integer, intent(in) :: edge_list(2, E)
    integer, allocatable, intent(out) :: adj_list(:, :)
    integer, allocatable :: fill(:)
    integer :: k, u, w, max_degree

    ! (1) 次数をカウント
    allocate(fill(V))
    fill = 0
    do k = 1, E
      u = edge_list(1, k)
      w = edge_list(2, k)
      if (u < 1 .or. u > V .or. w < 1 .or. w > V) then
        stop 'build_adjacency_list: 頂点番号が 1..V の範囲外です'
      end if
      fill(u) = fill(u) + 1
      if (w /= u) fill(w) = fill(w) + 1
    end do
    max_degree = maxval(fill)

    ! (2) 確保・0初期化, (3) 0列目に次数
    allocate(adj_list(V, 0:max_degree))
    adj_list = 0
    adj_list(:, 0) = fill

    ! (4) 隣接頂点を格納 (fill を挿入位置カウンタとして再利用)
    fill = 0
    do k = 1, E
      u = edge_list(1, k)
      w = edge_list(2, k)
      fill(u) = fill(u) + 1
      adj_list(u, fill(u)) = w
      if (w /= u) then
        fill(w) = fill(w) + 1
        adj_list(w, fill(w)) = u
      end if
    end do

    deallocate(fill)
  end subroutine build_adjacency_list

  !---------------------------------------------------------------------------
  ! ファイルからエッジリストを読み込む (任意サイズ対応)
  !   書式: 1行に2整数 (空白/タブ/カンマ区切り、CRLF可)。
  !   1回目: 行数をカウント → allocate → 2回目: 読み込み
  !   V は指定がなければ出現する最大頂点番号。
  !---------------------------------------------------------------------------
  subroutine read_edge_list(filename, V, E, edge_list)
    character(len=*), intent(in) :: filename
    integer, intent(out) :: V, E
    integer, allocatable, intent(out) :: edge_list(:, :)
    integer :: unit, ios, a, b, k

    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) stop 'read_edge_list: ファイルを開けません'

    E = 0
    do
      read(unit, *, iostat=ios) a, b
      if (ios /= 0) exit
      E = E + 1
    end do

    allocate(edge_list(2, E))
    rewind(unit)
    do k = 1, E
      read(unit, *) edge_list(1, k), edge_list(2, k)
    end do
    close(unit)

    if (E > 0) then
      V = maxval(edge_list)
    else
      V = 0
    end if
  end subroutine read_edge_list

  !---------------------------------------------------------------------------
  ! エッジリストをファイルへ書き出す (Mathematica 等での検算・再利用向け)
  !   書式: 1行に2整数 "u w" (read_edge_list と互換、Mathematica では Import[file, "Table"])
  !---------------------------------------------------------------------------
  subroutine write_edge_list(filename, E, edge_list)
    character(len=*), intent(in) :: filename
    integer, intent(in) :: E
    integer, intent(in) :: edge_list(2, E)
    integer :: unit, ios, k

    open(newunit=unit, file=filename, status='replace', action='write', iostat=ios)
    if (ios /= 0) stop 'write_edge_list: ファイルを作成できません'

    do k = 1, E
      write(unit, '(i0,1x,i0)') edge_list(1, k), edge_list(2, k)
    end do
    close(unit)
  end subroutine write_edge_list

  !---------------------------------------------------------------------------
  subroutine print_adjacency_list(adj_list, nmax)
    integer, intent(in) :: adj_list(:, 0:)
    integer, intent(in), optional :: nmax   ! 表示する頂点数の上限
    integer :: i, n
    n = size(adj_list, 1)
    if (present(nmax)) n = min(n, nmax)
    do i = 1, n
      write(*, '(a,i0,a,i0,a)', advance='no') 'vertex ', i, ' (deg=', adj_list(i,0), '): '
      write(*, '(*(i0,1x))') adj_list(i, 1:adj_list(i,0))
    end do
  end subroutine print_adjacency_list

end module adjacency_list_mod