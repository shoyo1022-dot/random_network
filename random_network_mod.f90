!===============================================================================
! random_network_mod.f90
!   次数の上限つきランダムネットワーク (単純無向グラフ) を生成するモジュール
!
!   手順:
!     1. 初期グラフ生成:
!        次数が max_deg 未満の頂点集合からランダムにペア (u, w) を選び、
!        自己ループ・多重辺を避けて E_target 本の辺を張る。
!        (正則グラフ付近で終盤に詰まった場合は辺の組み替え挿入で補完)
!     2. 辺の入れ替え (Double-Edge Swap / 2-switch) によるランダム化:
!        自己ループや多重辺を除外する初期生成過程で生じ得る僅かな偏りを
!        取り除くため、各頂点の次数を保ったまま 2 本の辺 (u,v), (x,y) を
!        ランダムに選び、(u,y), (x,v) へ入れ替える操作を十分に多く行う。
!        (McKay & Wormald (1990) の厳密な重み付き棄却補正の代わりに、
!         マルコフ連鎖的な辺の入れ替えで一様分布へ近づける実用的手法)
!
!   メモリ計算量: O(V * max_deg + E) の疎構造 (V=10000 以上でも省メモリ・高速)
!===============================================================================
module random_network_mod
  use iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: make_random_network, rewire_double_edge_swap, verify_simple_graph

  integer(int64), parameter :: DEFAULT_SWAP_FACTOR = 100_int64

contains

  !-----------------------------------------------------------------------------
  ! 次数の上限つきランダムネットワークを生成する
  !   V              : 頂点数 (V >= 2)
  !   E_target       : 目標辺数 (0 <= E_target <= V * min(max_deg, V-1) / 2)
  !   max_deg        : 次数の上限 (E_target = V*max_deg/2 なら max_deg-正則グラフ)
  !   seed           : 乱数シード (同じ seed で同一のネットワークを再現)
  !   E              : 実際に生成された辺数
  !   edge_list      : (2, E) のエッジリスト
  !   n_swaps        : (任意) 辺の入れ替え試行回数 (省略または <0 で 100*E 回)
  !   accepted_swaps : (任意) 実際に受理された入れ替え回数
  !-----------------------------------------------------------------------------
  subroutine make_random_network(V, E_target, max_deg, seed, E, edge_list, n_swaps, accepted_swaps)
    integer, intent(in)  :: V, E_target, max_deg, seed
    integer, intent(out) :: E
    integer, allocatable, intent(out) :: edge_list(:, :)
    integer(int64), intent(in),  optional :: n_swaps
    integer(int64), intent(out), optional :: accepted_swaps

    integer :: eff_max_deg, n_avail, iu, iw, u, w
    integer :: fail_streak, max_fail_streak, aug_round
    integer(int64) :: max_possible_E, target_swaps, acc_swaps, dummy_acc
    integer, allocatable :: deg(:), nbr(:, :), tmp(:, :), avail(:), pos_avail(:)
    real(real64) :: r(2)
    logical :: added

    if (V < 2) stop 'make_random_network: V must be >= 2'
    if (max_deg < 0) stop 'make_random_network: max_deg must be >= 0'
    if (E_target < 0) stop 'make_random_network: E_target must be >= 0'

    eff_max_deg = min(max_deg, V - 1)
    max_possible_E = int(V, int64) * int(eff_max_deg, int64) / 2_int64
    if (int(E_target, int64) > max_possible_E) then
      stop 'make_random_network: E_target is too large for given V and max_deg'
    end if

    call init_rng(seed)

    if (E_target == 0) then
      E = 0
      allocate(edge_list(2, 0))
      if (present(accepted_swaps)) accepted_swaps = 0_int64
      return
    end if

    allocate(deg(V), nbr(V, eff_max_deg), tmp(2, E_target))
    allocate(avail(V), pos_avail(V))
    deg = 0
    nbr = 0
    do u = 1, V
      avail(u) = u
      pos_avail(u) = u
    end do
    n_avail = V
    E = 0

    !---------------------------------------------------------------------------
    ! Phase 1A: 次数に余裕のある頂点リストから O(1) でランダムに辺を追加
    !---------------------------------------------------------------------------
    fail_streak = 0
    do while (E < E_target .and. n_avail >= 2)
      max_fail_streak = max(100, 4 * n_avail)
      if (fail_streak >= max_fail_streak) exit

      call random_number(r)
      iu = rand_int_from_real(r(1), n_avail)
      iw = rand_int_from_real(r(2), n_avail - 1)
      if (iw >= iu) iw = iw + 1
      u = avail(iu)
      w = avail(iw)

      if (has_edge(u, w, deg, nbr)) then
        fail_streak = fail_streak + 1
        cycle
      end if

      call add_edge_internal(u, w, eff_max_deg, E, tmp, deg, nbr, avail, pos_avail, n_avail)
      fail_streak = 0
    end do

    !---------------------------------------------------------------------------
    ! Phase 1B: 終盤に未飽和頂点同士が既に隣接して詰まった場合の補完
    !           (正則グラフ E_target = V*max_deg/2 等でも確実に E_target に到達)
    !---------------------------------------------------------------------------
    aug_round = 0
    do while (E < E_target .and. aug_round < 1000)
      call augment_one_edge(eff_max_deg, E, tmp, deg, nbr, avail, pos_avail, n_avail, added)
      if (added) then
        aug_round = 0
      else
        aug_round = aug_round + 1
        if (E >= 2) then
          call rewire_with_nbr(E, tmp, deg, nbr, int(max(10, E), int64), dummy_acc)
        end if
      end if
    end do

    if (E < E_target) then
      print '(a,i0,a,i0)', 'Warning: could only create edges: requested=', E_target, ' created=', E
    end if

    allocate(edge_list(2, E))
    edge_list = tmp(:, 1:E)

    !---------------------------------------------------------------------------
    ! Phase 2: 辺の入れ替え (Double-Edge Swap) による偏りの除去・ランダム化
    !---------------------------------------------------------------------------
    if (present(n_swaps)) then
      if (n_swaps < 0_int64) then
        target_swaps = DEFAULT_SWAP_FACTOR * int(E, int64)
      else
        target_swaps = n_swaps
      end if
    else
      target_swaps = DEFAULT_SWAP_FACTOR * int(E, int64)
    end if

    acc_swaps = 0_int64
    if (E >= 2 .and. target_swaps > 0_int64) then
      call rewire_with_nbr(E, edge_list, deg, nbr, target_swaps, acc_swaps)
    end if
    if (present(accepted_swaps)) accepted_swaps = acc_swaps
  end subroutine make_random_network

  !-----------------------------------------------------------------------------
  ! 既存の単純グラフに対して辺の入れ替え (Double-Edge Swap) を単体実行する
  !   ・各頂点の次数を完全に保存
  !   ・自己ループ・多重辺を一切作らない
  !   ・詳細釣り合いを満たし、十分大きい n_swaps で一様分布へ収束する
  !-----------------------------------------------------------------------------
  subroutine rewire_double_edge_swap(V, E, edge_list, n_swaps, accepted_swaps)
    integer, intent(in) :: V, E
    integer, intent(inout) :: edge_list(2, E)
    integer(int64), intent(in) :: n_swaps
    integer(int64), intent(out), optional :: accepted_swaps

    integer, allocatable :: deg(:), nbr(:, :)
    integer :: k, u, w, max_d
    integer(int64) :: acc

    acc = 0_int64
    if (E < 2 .or. n_swaps <= 0_int64) then
      if (present(accepted_swaps)) accepted_swaps = acc
      return
    end if

    allocate(deg(V))
    deg = 0
    do k = 1, E
      u = edge_list(1, k)
      w = edge_list(2, k)
      deg(u) = deg(u) + 1
      deg(w) = deg(w) + 1
    end do
    max_d = maxval(deg)

    allocate(nbr(V, max_d))
    deg = 0
    nbr = 0
    do k = 1, E
      u = edge_list(1, k)
      w = edge_list(2, k)
      deg(u) = deg(u) + 1
      nbr(u, deg(u)) = w
      deg(w) = deg(w) + 1
      nbr(w, deg(w)) = u
    end do

    call rewire_with_nbr(E, edge_list, deg, nbr, n_swaps, acc)
    if (present(accepted_swaps)) accepted_swaps = acc
  end subroutine rewire_double_edge_swap

  !-----------------------------------------------------------------------------
  ! 生成結果が要件を満たす単純無向グラフか検証する
  !   確認項目: 頂点範囲 1..V / 自己ループなし / 多重辺なし / 次数 <= max_deg
  !-----------------------------------------------------------------------------
  subroutine verify_simple_graph(V, E, max_deg, edge_list, is_valid, err_msg)
    integer, intent(in) :: V, E, max_deg
    integer, intent(in) :: edge_list(2, E)
    logical, intent(out) :: is_valid
    character(len=*), intent(out) :: err_msg

    integer, allocatable :: deg(:), nbr(:, :)
    integer :: k, u, w

    is_valid = .false.
    err_msg = ''

    if (V < 1) then
      err_msg = 'V < 1'
      return
    end if
    if (E == 0) then
      is_valid = .true.
      err_msg = 'OK'
      return
    end if

    allocate(deg(V))
    deg = 0
    do k = 1, E
      u = edge_list(1, k)
      w = edge_list(2, k)
      if (u < 1 .or. u > V .or. w < 1 .or. w > V) then
        err_msg = 'vertex index out of range'
        return
      end if
      if (u == w) then
        err_msg = 'self-loop detected'
        return
      end if
      deg(u) = deg(u) + 1
      deg(w) = deg(w) + 1
      if (deg(u) > max_deg .or. deg(w) > max_deg) then
        err_msg = 'degree exceeds max_deg'
        return
      end if
    end do

    allocate(nbr(V, maxval(deg)))
    deg = 0
    nbr = 0
    do k = 1, E
      u = edge_list(1, k)
      w = edge_list(2, k)
      if (has_edge(u, w, deg, nbr)) then
        err_msg = 'multiple edge detected'
        return
      end if
      deg(u) = deg(u) + 1
      nbr(u, deg(u)) = w
      deg(w) = deg(w) + 1
      nbr(w, deg(w)) = u
    end do

    if (sum(int(deg, int64)) /= 2_int64 * int(E, int64)) then
      err_msg = 'handshaking lemma mismatch'
      return
    end if

    is_valid = .true.
    err_msg = 'OK'
  end subroutine verify_simple_graph

  !=============================================================================
  ! 内部補助ルーチン
  !=============================================================================

  subroutine init_rng(seed)
    integer, intent(in) :: seed
    integer :: n, i
    integer, allocatable :: seed_arr(:)
    integer(int64) :: s

    call random_seed(size=n)
    allocate(seed_arr(n))
    s = int(seed, int64)
    if (s == 0_int64) s = 123456789_int64
    do i = 1, n
      ! ビット演算のみで安全にシード配列を拡散 (符号付きオーバーフロー回避)
      s = ieor(s, ishft(s, -12))
      s = ieor(s, ishft(s, 25))
      s = ieor(s, ishft(s, -27))
      s = ieor(s, int(i, int64) * 1000003_int64)
      seed_arr(i) = int(ibits(s, 0, 31))
      if (seed_arr(i) == 0) seed_arr(i) = i
    end do
    call random_seed(put=seed_arr)
  end subroutine init_rng

  pure integer function rand_int_from_real(r, hi) result(val)
    real(real64), intent(in) :: r
    integer, intent(in) :: hi
    val = int(r * real(hi, real64)) + 1
    if (val > hi) val = hi
    if (val < 1)  val = 1
  end function rand_int_from_real

  pure logical function has_edge(u, w, deg, nbr) result(res)
    integer, intent(in) :: u, w
    integer, intent(in) :: deg(:), nbr(:, :)
    integer :: i
    res = .false.
    do i = 1, deg(u)
      if (nbr(u, i) == w) then
        res = .true.
        return
      end if
    end do
  end function has_edge

  subroutine replace_neighbor(u, old_nbr, new_nbr, deg, nbr)
    integer, intent(in) :: u, old_nbr, new_nbr
    integer, intent(in) :: deg(:)
    integer, intent(inout) :: nbr(:, :)
    integer :: i
    do i = 1, deg(u)
      if (nbr(u, i) == old_nbr) then
        nbr(u, i) = new_nbr
        return
      end if
    end do
    stop 'replace_neighbor: internal consistency error'
  end subroutine replace_neighbor

  subroutine remove_from_avail(v, avail, pos_avail, n_avail)
    integer, intent(in) :: v
    integer, intent(inout) :: avail(:), pos_avail(:), n_avail
    integer :: idx, last_v
    idx = pos_avail(v)
    if (idx <= 0 .or. idx > n_avail) return
    last_v = avail(n_avail)
    avail(idx) = last_v
    pos_avail(last_v) = idx
    pos_avail(v) = 0
    n_avail = n_avail - 1
  end subroutine remove_from_avail

  subroutine add_edge_internal(u, w, eff_max_deg, E, edge_list, deg, nbr, avail, pos_avail, n_avail)
    integer, intent(in) :: u, w, eff_max_deg
    integer, intent(inout) :: E, edge_list(:, :), deg(:), nbr(:, :), avail(:), pos_avail(:), n_avail

    deg(u) = deg(u) + 1
    nbr(u, deg(u)) = w
    deg(w) = deg(w) + 1
    nbr(w, deg(w)) = u
    E = E + 1
    edge_list(1, E) = u
    edge_list(2, E) = w

    if (deg(u) >= eff_max_deg) call remove_from_avail(u, avail, pos_avail, n_avail)
    if (deg(w) >= eff_max_deg) call remove_from_avail(w, avail, pos_avail, n_avail)
  end subroutine add_edge_internal

  subroutine augment_one_edge(eff_max_deg, E, edge_list, deg, nbr, avail, pos_avail, n_avail, added)
    integer, intent(in) :: eff_max_deg
    integer, intent(inout) :: E, edge_list(:, :), deg(:), nbr(:, :), avail(:), pos_avail(:), n_avail
    logical, intent(out) :: added

    integer :: i, j, k, e0, edge_idx, u, w, x, y
    real(real64) :: r

    added = .false.
    if (n_avail <= 0) return

    ! (1) 未飽和頂点同士でまだ結ばれていないペアがあれば直接追加
    do i = 1, n_avail - 1
      u = avail(i)
      do j = i + 1, n_avail
        w = avail(j)
        if (.not. has_edge(u, w, deg, nbr)) then
          call add_edge_internal(u, w, eff_max_deg, E, edge_list, deg, nbr, avail, pos_avail, n_avail)
          added = .true.
          return
        end if
      end do
    end do

    if (E == 0) return
    call random_number(r)
    e0 = rand_int_from_real(r, E)

    ! (2) 未飽和頂点が 2 つ以上: 既存辺 (x,y) を (u,x) + (w,y) に組み替えて辺数を +1
    if (n_avail >= 2) then
      u = avail(1)
      w = avail(2)
      do k = 0, E - 1
        edge_idx = mod(e0 - 1 + k, E) + 1
        x = edge_list(1, edge_idx)
        y = edge_list(2, edge_idx)
        if (x == u .or. x == w .or. y == u .or. y == w) cycle

        if (.not. has_edge(u, x, deg, nbr) .and. .not. has_edge(w, y, deg, nbr)) then
          call replace_neighbor(x, y, u, deg, nbr)
          call replace_neighbor(y, x, w, deg, nbr)
          deg(u) = deg(u) + 1; nbr(u, deg(u)) = x
          deg(w) = deg(w) + 1; nbr(w, deg(w)) = y
          edge_list(1, edge_idx) = u; edge_list(2, edge_idx) = x
          E = E + 1
          edge_list(1, E) = w; edge_list(2, E) = y
          if (deg(u) >= eff_max_deg) call remove_from_avail(u, avail, pos_avail, n_avail)
          if (deg(w) >= eff_max_deg) call remove_from_avail(w, avail, pos_avail, n_avail)
          added = .true.
          return
        else if (.not. has_edge(u, y, deg, nbr) .and. .not. has_edge(w, x, deg, nbr)) then
          call replace_neighbor(y, x, u, deg, nbr)
          call replace_neighbor(x, y, w, deg, nbr)
          deg(u) = deg(u) + 1; nbr(u, deg(u)) = y
          deg(w) = deg(w) + 1; nbr(w, deg(w)) = x
          edge_list(1, edge_idx) = u; edge_list(2, edge_idx) = y
          E = E + 1
          edge_list(1, E) = w; edge_list(2, E) = x
          if (deg(u) >= eff_max_deg) call remove_from_avail(u, avail, pos_avail, n_avail)
          if (deg(w) >= eff_max_deg) call remove_from_avail(w, avail, pos_avail, n_avail)
          added = .true.
          return
        end if
      end do

    ! (3) 未飽和頂点が 1 つだけ (deg(u) <= eff_max_deg - 2): (x,y) を (u,x) + (u,y) へ
    else if (n_avail == 1) then
      u = avail(1)
      if (deg(u) > eff_max_deg - 2) return
      do k = 0, E - 1
        edge_idx = mod(e0 - 1 + k, E) + 1
        x = edge_list(1, edge_idx)
        y = edge_list(2, edge_idx)
        if (x == u .or. y == u) cycle
        if (.not. has_edge(u, x, deg, nbr) .and. .not. has_edge(u, y, deg, nbr)) then
          call replace_neighbor(x, y, u, deg, nbr)
          call replace_neighbor(y, x, u, deg, nbr)
          deg(u) = deg(u) + 1; nbr(u, deg(u)) = x
          deg(u) = deg(u) + 1; nbr(u, deg(u)) = y
          edge_list(1, edge_idx) = u; edge_list(2, edge_idx) = x
          E = E + 1
          edge_list(1, E) = u; edge_list(2, E) = y
          if (deg(u) >= eff_max_deg) call remove_from_avail(u, avail, pos_avail, n_avail)
          added = .true.
          return
        end if
      end do
    end if
  end subroutine augment_one_edge

  !-----------------------------------------------------------------------------
  ! 内部用 Double-Edge Swap (2-switch) ループ
  !   2本の辺 e1=(u,v), e2=(x,y) を一様ランダムに選び (e2 の向きも 1/2 で反転)、
  !   4頂点が全て異なり、新辺 (u,y), (x,v) が未存在なら入れ替える。
  !   対称遷移 P(G->G') = P(G'->G) を厳密に満たす。
  !-----------------------------------------------------------------------------
  subroutine rewire_with_nbr(E, edge_list, deg, nbr, n_swaps, accepted_swaps)
    integer, intent(in) :: E
    integer, intent(inout) :: edge_list(:, :), nbr(:, :)
    integer, intent(in) :: deg(:)
    integer(int64), intent(in) :: n_swaps
    integer(int64), intent(out) :: accepted_swaps

    integer(int64) :: step
    integer :: e1, e2, u, v, x, y
    real(real64) :: r(3)

    accepted_swaps = 0_int64
    if (E < 2 .or. n_swaps <= 0_int64) return

    do step = 1_int64, n_swaps
      call random_number(r)
      e1 = rand_int_from_real(r(1), E)
      e2 = rand_int_from_real(r(2), E)
      if (e1 == e2) cycle

      u = edge_list(1, e1)
      v = edge_list(2, e1)
      ! e2 の向きを等確率で選び、全2通りの組み替えを対称に提案する
      if (r(3) < 0.5_real64) then
        x = edge_list(1, e2)
        y = edge_list(2, e2)
      else
        x = edge_list(2, e2)
        y = edge_list(1, e2)
      end if

      ! 4頂点がすべて異なることを保証 (自己ループ防止)
      if (u == x .or. u == y .or. v == x .or. v == y) cycle
      ! 新たに作る2辺が既に存在するなら棄却 (多重辺防止)
      if (has_edge(u, y, deg, nbr)) cycle
      if (has_edge(x, v, deg, nbr)) cycle

      call replace_neighbor(u, v, y, deg, nbr)
      call replace_neighbor(v, u, x, deg, nbr)
      call replace_neighbor(x, y, v, deg, nbr)
      call replace_neighbor(y, x, u, deg, nbr)
      edge_list(1, e1) = u
      edge_list(2, e1) = y
      edge_list(1, e2) = x
      edge_list(2, e2) = v
      accepted_swaps = accepted_swaps + 1_int64
    end do
  end subroutine rewire_with_nbr

end module random_network_mod
