!===============================================================================
! random_network_mod.f90
!   次数の上限つきランダムネットワーク・立方格子 (単純無向グラフ) の生成および
!   リンク入れ替え (Double-Edge Swap / 切断・再接続型リワイヤリング) モジュール
!
!   主な機能:
!     1. make_random_network:
!        次数上限つきランダム単純グラフの生成 + Double-Edge Swap によるランダム化
!     2. make_cubic_lattice:
!        3次元立方格子 (Lx x Ly x Lz, 周期境界条件 / 開放境界条件) の生成
!     3. rewire_cut_and_reconnect:
!        リンクを切断してから片端を維持して別頂点へ再接続 (Watts-Strogatz 型)。
!        元の最大次数 (または指定された max_deg) を超えない単純グラフを維持する。
!     4. rewire_double_edge_swap:
!        2本の辺を入れ替える次数保存ランダム化 (2-switch)
!     5. verify_simple_graph:
!        単純無向グラフ性・次数上限の検証
!
!   メモリ計算量: O(V * max_deg + E) の疎構造 (V=10000 以上でも省メモリ・高速)
!===============================================================================
module random_network_mod
  use iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: make_random_network, make_cubic_lattice, &
            rewire_cut_and_reconnect, rewire_double_edge_swap, &
            verify_simple_graph, count_connected_components

  integer(int64), parameter :: DEFAULT_SWAP_FACTOR = 100_int64

contains

  !-----------------------------------------------------------------------------
  ! 次数の上限つきランダムネットワークを生成する
  !   V                : 頂点数 (V >= 2)
  !   E_target         : 目標辺数 (0 <= E_target <= V * min(max_deg, V-1) / 2)
  !   max_deg          : 次数の上限 (E_target = V*max_deg/2 なら max_deg-正則グラフ)
  !   seed             : 乱数シード (同じ seed で同一のネットワークを再現)
  !   E                : 実際に生成された辺数
  !   edge_list        : (2, E) のエッジリスト
  !   n_swaps          : (任意) 辺の入れ替え試行回数 (省略または <0 で 100*E 回)
  !   accepted_swaps   : (任意) 実際に受理された入れ替え回数
  !   ensure_connected : (任意) .true. (既定) なら連結グラフを保証 (E_target >= V-1 時)
  !-----------------------------------------------------------------------------
  subroutine make_random_network(V, E_target, max_deg, seed, E, edge_list, &
                                 n_swaps, accepted_swaps, ensure_connected)
    integer, intent(in)  :: V, E_target, max_deg, seed
    integer, intent(out) :: E
    integer, allocatable, intent(out) :: edge_list(:, :)
    integer(int64), intent(in),  optional :: n_swaps
    integer(int64), intent(out), optional :: accepted_swaps
    logical, intent(in), optional :: ensure_connected

    integer :: eff_max_deg, n_avail, iu, iw, u, w, i, j, tmp_i
    integer :: fail_streak, max_fail_streak, aug_round
    integer(int64) :: max_possible_E, target_swaps, acc_swaps, dummy_acc
    integer, allocatable :: deg(:), nbr(:, :), tmp(:, :), avail(:), pos_avail(:), perm(:)
    real(real64) :: r(2), r1
    logical :: added, do_connect

    if (V < 2) stop 'make_random_network: V must be >= 2'
    if (max_deg < 0) stop 'make_random_network: max_deg must be >= 0'
    if (E_target < 0) stop 'make_random_network: E_target must be >= 0'

    do_connect = .true.
    if (present(ensure_connected)) do_connect = ensure_connected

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
    ! Phase 1-0: 連結性保証時はランダム全域木 (ハミルトンパス) で全頂点を接続
    !---------------------------------------------------------------------------
    if (do_connect .and. E_target >= V - 1 .and. (eff_max_deg >= 2 .or. (V == 2 .and. eff_max_deg >= 1))) then
      allocate(perm(V))
      do i = 1, V
        perm(i) = i
      end do
      do i = V, 2, -1
        call random_number(r1)
        j = rand_int_from_real(r1, i)
        tmp_i = perm(i)
        perm(i) = perm(j)
        perm(j) = tmp_i
      end do
      do i = 1, V - 1
        call add_edge_internal(perm(i), perm(i + 1), eff_max_deg, E, tmp, deg, nbr, avail, pos_avail, n_avail)
      end do
      deallocate(perm)
    end if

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
    if (do_connect .and. E >= V - 1 .and. (eff_max_deg >= 2 .or. (V == 2 .and. eff_max_deg >= 1))) then
      call ensure_graph_connected(V, E, edge_list, deg, nbr, use_coords=.false.)
    end if
    if (present(accepted_swaps)) accepted_swaps = acc_swaps
  end subroutine make_random_network

  !-----------------------------------------------------------------------------
  ! 3次元立方格子 (Lx x Ly x Lz) の単純無向グラフを生成する
  !   Lx, Ly, Lz       : 各軸方向の格子点数 (>= 1, V = Lx*Ly*Lz >= 2)
  !   periodic         : .true. で周期境界条件, .false. で開放境界条件
  !                      (単純グラフ保証のため、軸長 L=2 の周期方向は多重辺を作らず1本のみ接続)
  !   V                : 頂点数 (= Lx * Ly * Lz)
  !   E                : 辺数
  !   edge_list        : (2, E) のエッジリスト (頂点番号は 1 + x + Lx*(y + Ly*z))
  !   max_deg          : (任意) この格子の最大次数 (Lx,Ly,Lz >= 3 なら 6)
  !   bond_prob        : (任意) 各辺を残す確率 (0.0 <= bond_prob <= 1.0, 既定 1.0)
  !   seed             : (任意) bond_prob < 1.0 のときに使う乱数シード
  !   ensure_connected : (任意) .true. (既定) なら間引き後も元の格子辺を最小限復活して連結保証
  !-----------------------------------------------------------------------------
  subroutine make_cubic_lattice(Lx, Ly, Lz, periodic, V, E, edge_list, max_deg, &
                                bond_prob, seed, ensure_connected)
    integer, intent(in) :: Lx, Ly, Lz
    logical, intent(in) :: periodic
    integer, intent(out) :: V, E
    integer, allocatable, intent(out) :: edge_list(:, :)
    integer, intent(out), optional :: max_deg
    real(real64), intent(in), optional :: bond_prob
    integer, intent(in), optional :: seed
    logical, intent(in), optional :: ensure_connected

    integer :: ex_line, ey_line, ez_line
    integer :: x, y, z, u, w, k, i, j, tmp_i, E_full, E_kept, n_drop, n_comp
    integer, allocatable :: kept_edges(:, :), drop_idx(:), uf_parent(:)
    real(real64) :: bp, r1
    logical :: do_connect

    if (Lx < 1 .or. Ly < 1 .or. Lz < 1) then
      stop 'make_cubic_lattice: Lx, Ly, Lz must be >= 1'
    end if
    V = Lx * Ly * Lz
    if (V < 2) then
      stop 'make_cubic_lattice: total vertices V = Lx*Ly*Lz must be >= 2'
    end if

    if (Lx <= 1) then
      ex_line = 0
    else if (periodic .and. Lx >= 3) then
      ex_line = Lx
    else
      ex_line = Lx - 1
    end if

    if (Ly <= 1) then
      ey_line = 0
    else if (periodic .and. Ly >= 3) then
      ey_line = Ly
    else
      ey_line = Ly - 1
    end if

    if (Lz <= 1) then
      ez_line = 0
    else if (periodic .and. Lz >= 3) then
      ez_line = Lz
    else
      ez_line = Lz - 1
    end if

    E = ex_line * Ly * Lz + Lx * ey_line * Lz + Lx * Ly * ez_line
    allocate(edge_list(2, E))

    k = 0
    do z = 0, Lz - 1
      do y = 0, Ly - 1
        do x = 0, Lx - 1
          u = 1 + x + Lx * (y + Ly * z)

          ! +x 方向
          if (x < ex_line) then
            w = 1 + mod(x + 1, Lx) + Lx * (y + Ly * z)
            k = k + 1
            edge_list(1, k) = u
            edge_list(2, k) = w
          end if

          ! +y 方向
          if (y < ey_line) then
            w = 1 + x + Lx * (mod(y + 1, Ly) + Ly * z)
            k = k + 1
            edge_list(1, k) = u
            edge_list(2, k) = w
          end if

          ! +z 方向
          if (z < ez_line) then
            w = 1 + x + Lx * (y + Ly * mod(z + 1, Lz))
            k = k + 1
            edge_list(1, k) = u
            edge_list(2, k) = w
          end if
        end do
      end do
    end do

    bp = 1.0_real64
    if (present(bond_prob)) bp = bond_prob
    if (bp < 0.0_real64 .or. bp > 1.0_real64) then
      stop 'make_cubic_lattice: bond_prob must be in [0, 1]'
    end if
    do_connect = .true.
    if (present(ensure_connected)) do_connect = ensure_connected

    if (k /= E) stop 'make_cubic_lattice: internal edge count mismatch'

    if (bp < 1.0_real64) then
      if (present(seed)) call init_rng(seed)
      E_full = E
      allocate(kept_edges(2, E_full), drop_idx(E_full), uf_parent(V))
      do i = 1, V
        uf_parent(i) = i
      end do
      n_comp = V
      E_kept = 0
      n_drop = 0

      do k = 1, E_full
        call random_number(r1)
        if (bp > 0.0_real64 .and. r1 < bp) then
          u = edge_list(1, k)
          w = edge_list(2, k)
          E_kept = E_kept + 1
          kept_edges(1, E_kept) = u
          kept_edges(2, E_kept) = w
          if (uf_union(uf_parent, u, w)) n_comp = n_comp - 1
        else
          n_drop = n_drop + 1
          drop_idx(n_drop) = k
        end if
      end do

      ! 連結保証: 分断されている場合は削除された元の格子辺からランダムに必要最小本数を復活
      if (do_connect .and. n_comp > 1 .and. n_drop > 0) then
        do i = n_drop, 2, -1
          call random_number(r1)
          j = rand_int_from_real(r1, i)
          tmp_i = drop_idx(i)
          drop_idx(i) = drop_idx(j)
          drop_idx(j) = tmp_i
        end do
        do i = 1, n_drop
          if (n_comp <= 1) exit
          k = drop_idx(i)
          u = edge_list(1, k)
          w = edge_list(2, k)
          if (uf_union(uf_parent, u, w)) then
            E_kept = E_kept + 1
            kept_edges(1, E_kept) = u
            kept_edges(2, E_kept) = w
            n_comp = n_comp - 1
          end if
        end do
      end if

      deallocate(edge_list, drop_idx, uf_parent)
      E = E_kept
      allocate(edge_list(2, E))
      if (E > 0) edge_list = kept_edges(:, 1:E)
      deallocate(kept_edges)
    end if

    if (present(max_deg)) then
      max_deg = min(2, Lx - 1) + min(2, Ly - 1) + min(2, Lz - 1)
    end if
  end subroutine make_cubic_lattice

  !-----------------------------------------------------------------------------
  ! リンクを切断してから別の頂点へ再接続する (片端維持 / Watts-Strogatz 型)
  !   手順:
  !     Phase 1 (切断):
  !       rewire_prob (各辺を独立に確率 p で選択) または n_rewire (一様ランダムに指定本数を選択)
  !       により選んだ辺 (u, v) をグラフから切断する。片方の端点 u を維持し、もう片方 v を解放する。
  !       no_isolated=.true. (既定) のときは、解放端が孤立(deg+reserved<=1)しそうなら
  !       反対端と役割を入れ替え (A案)、両端とも次数1ならその辺は切断せずスキップする。
  !     Phase 2 (再接続):
  !       各維持端点 u について、自己ループ・多重辺・元の相手 v を避けつつ、
  !       最大次数上限 cap_deg (既定: 元の最大次数) を超えない別の頂点 w を選んで (u, w) を接続する。
  !       sigma > 0 かつ Lx, Ly, Lz 指定時は、格子距離 r に対するガウス重み
  !       W(r) = exp(-r^2 / (2*sigma^2)) に比例した確率で近い頂点を優先的に選ぶ。
  !     Phase 3 (連結修復):
  !       ensure_connected=.true. (既定) かつ E >= V-1 のとき、分断が生じていれば
  !       非橋辺の2-switchにより辺数・次数上限・単純グラフ性を保ったまま連結グラフへ修復する。
  !
  !   V                : 頂点数
  !   E                : 辺数
  !   edge_list        : (2, E) 入力かつ書き換え後のエッジリスト
  !   rewire_prob      : (任意) 各辺を切断・再接続する確率 p (0.0 <= p <= 1.0)
  !   seed             : (任意) 乱数シード (省略時は現在の乱数状態を使用)
  !   max_deg          : (任意) 再接続時の最大次数上限 (省略時は元の最大次数を維持)
  !   n_rewire         : (任意) 切断・再接続する本数の直接指定 (>= 0 で rewire_prob より優先)
  !   attempted_cuts   : (任意) 実際に切断された辺数
  !   rewired_edges    : (任意) 元の接続先とは異なる頂点へ再接続できた辺数
  !   no_isolated      : (任意) .true. (既定) で孤立頂点を作らない切断(A案)
  !   ensure_connected : (任意) .true. (既定) で再接続後の連結グラフを保証
  !   sigma            : (任意) > 0 でガウス距離重み exp(-r^2/(2*sigma^2)) を使用
  !   Lx, Ly, Lz       : (任意) 格子サイズ (sigma > 0 または近距離連結修復時に使用)
  !   periodic         : (任意) 周期境界条件かどうか (既定 .true.)
  !-----------------------------------------------------------------------------
  subroutine rewire_cut_and_reconnect(V, E, edge_list, rewire_prob, seed, &
                                      max_deg, n_rewire, attempted_cuts, rewired_edges, &
                                      no_isolated, ensure_connected, sigma, Lx, Ly, Lz, periodic)
    integer, intent(in) :: V, E
    integer, intent(inout) :: edge_list(2, E)
    real(real64), intent(in), optional :: rewire_prob
    integer, intent(in), optional :: seed
    integer, intent(in), optional :: max_deg
    integer, intent(in), optional :: n_rewire
    integer, intent(out), optional :: attempted_cuts
    integer, intent(out), optional :: rewired_edges
    logical, intent(in), optional :: no_isolated
    logical, intent(in), optional :: ensure_connected
    real(real64), intent(in), optional :: sigma
    integer, intent(in), optional :: Lx, Ly, Lz
    logical, intent(in), optional :: periodic

    integer, allocatable :: deg(:), nbr(:, :), reserved(:), avail(:), pos_avail(:)
    integer, allocatable :: cut_idx(:), eff_cut_idx(:), anchor_u(:), old_v(:), perm(:), reconn_edges(:)
    integer, allocatable :: cand_v(:)
    real(real64), allocatable :: cand_r2(:), cand_w(:)
    logical, allocatable :: is_active(:), selected(:)
    integer :: k, i, j, m, u, v_old, w, x, y, ej, uj, wj, e_idx, e_act
    integer :: orig_max_deg, cap_deg, n_cut, n_cut_eff, n_avail, n_reconn, n_rewired
    integer :: max_probes, probe, start_idx, start_j, idx_a, idx_j, tmp_i, n_cand
    integer :: lx_val, ly_val, lz_val
    real(real64) :: p, r1, sig_val, inv_2s2, min_r2, r2, arg_exp, total_w, target_w, acc_w
    logical :: use_count, connected, do_no_iso, do_connect, has_coords, use_gaussian, per_bc

    if (present(seed)) call init_rng(seed)
    if (present(attempted_cuts)) attempted_cuts = 0
    if (present(rewired_edges)) rewired_edges = 0

    if (V < 2 .or. E <= 0) return

    do_no_iso = .true.
    if (present(no_isolated)) do_no_iso = no_isolated
    do_connect = .true.
    if (present(ensure_connected)) do_connect = ensure_connected

    has_coords = present(Lx) .and. present(Ly) .and. present(Lz)
    lx_val = 1; ly_val = 1; lz_val = 1
    if (has_coords) then
      if (Lx * Ly * Lz /= V) stop 'rewire_cut_and_reconnect: Lx*Ly*Lz does not match V'
      lx_val = Lx; ly_val = Ly; lz_val = Lz
    end if
    per_bc = .true.
    if (present(periodic)) per_bc = periodic

    sig_val = 0.0_real64
    if (present(sigma)) sig_val = sigma
    use_gaussian = (has_coords .and. sig_val > 0.0_real64)
    if (use_gaussian) inv_2s2 = 0.5_real64 / (sig_val * sig_val)

    use_count = .false.
    if (present(n_rewire)) then
      if (n_rewire >= 0) use_count = .true.
    end if

    if (.not. use_count) then
      p = 0.0_real64
      if (present(rewire_prob)) p = rewire_prob
      if (p < 0.0_real64 .or. p > 1.0_real64) then
        stop 'rewire_cut_and_reconnect: rewire_prob must be in [0, 1]'
      end if
      if (p <= 0.0_real64) return
    else
      if (n_rewire == 0) return
    end if

    ! 現在の次数と最大次数を取得
    allocate(deg(V))
    deg = 0
    do k = 1, E
      u = edge_list(1, k)
      w = edge_list(2, k)
      if (u < 1 .or. u > V .or. w < 1 .or. w > V) then
        stop 'rewire_cut_and_reconnect: vertex index out of range'
      end if
      deg(u) = deg(u) + 1
      deg(w) = deg(w) + 1
    end do
    orig_max_deg = maxval(deg)

    if (present(max_deg)) then
      if (max_deg < orig_max_deg) then
        stop 'rewire_cut_and_reconnect: max_deg is smaller than existing max degree'
      end if
      cap_deg = min(max_deg, V - 1)
    else
      cap_deg = min(orig_max_deg, V - 1)
    end if
    if (cap_deg <= 0) return

    ! 隣接構造を構築
    allocate(nbr(V, cap_deg))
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

    ! 切断する辺を選択
    if (use_count) then
      n_cut = min(n_rewire, E)
      allocate(perm(E), cut_idx(n_cut))
      do k = 1, E
        perm(k) = k
      end do
      do i = 1, n_cut
        call random_number(r1)
        j = i + rand_int_from_real(r1, E - i + 1) - 1
        tmp_i = perm(i)
        perm(i) = perm(j)
        perm(j) = tmp_i
        cut_idx(i) = perm(i)
      end do
      deallocate(perm)
    else
      allocate(selected(E))
      selected = .false.
      n_cut = 0
      do k = 1, E
        call random_number(r1)
        if (r1 < p) then
          selected(k) = .true.
          n_cut = n_cut + 1
        end if
      end do
      if (n_cut == 0) then
        deallocate(selected)
        return
      end if
      allocate(cut_idx(n_cut))
      i = 0
      do k = 1, E
        if (selected(k)) then
          i = i + 1
          cut_idx(i) = k
        end if
      end do
      deallocate(selected)
      ! 再接続順序の偏りを防ぐためシャッフル
      do i = n_cut, 2, -1
        call random_number(r1)
        j = rand_int_from_real(r1, i)
        tmp_i = cut_idx(i)
        cut_idx(i) = cut_idx(j)
        cut_idx(j) = tmp_i
      end do
    end if

    !---------------------------------------------------------------------------
    ! Phase 1: 選択したリンクを切断し、維持する片端を予約する
    !          do_no_iso=.true. のときは、解放端が孤立(deg+reserved<=1)するなら
    !          反対端を維持端に入れ替え (A案)、両端とも次数1なら切断をスキップする
    !---------------------------------------------------------------------------
    allocate(eff_cut_idx(n_cut), anchor_u(n_cut), old_v(n_cut), reconn_edges(n_cut))
    allocate(reserved(V), avail(V), pos_avail(V), is_active(E))
    if (use_gaussian) allocate(cand_v(V), cand_r2(V), cand_w(V))
    reserved = 0
    avail = 0
    pos_avail = 0
    is_active = .true.
    n_cut_eff = 0

    do i = 1, n_cut
      e_idx = cut_idx(i)
      call random_number(r1)
      if (r1 < 0.5_real64) then
        u     = edge_list(1, e_idx)
        v_old = edge_list(2, e_idx)
      else
        u     = edge_list(2, e_idx)
        v_old = edge_list(1, e_idx)
      end if

      if (do_no_iso) then
        if (deg(v_old) + reserved(v_old) <= 1) then
          if (deg(u) + reserved(u) >= 2) then
            ! A案: 次数1の頂点側 (v_old) を維持端にし、もう一方を解放する
            tmp_i = u
            u     = v_old
            v_old = tmp_i
          else
            ! 両端とも孤立してしまうため、この辺は切断しない
            cycle
          end if
        end if
      end if

      n_cut_eff = n_cut_eff + 1
      eff_cut_idx(n_cut_eff) = e_idx
      anchor_u(n_cut_eff)    = u
      old_v(n_cut_eff)       = v_old

      ! リンク (u, v_old) をグラフから切断
      call remove_neighbor(u, v_old, deg, nbr)
      call remove_neighbor(v_old, u, deg, nbr)
      is_active(e_idx) = .false.
      reserved(u) = reserved(u) + 1
    end do

    if (present(attempted_cuts)) attempted_cuts = n_cut_eff
    if (n_cut_eff == 0) return

    ! 再接続先の候補 (deg(x) + reserved(x) < cap_deg を満たす頂点集合) を構築
    n_avail = 0
    do x = 1, V
      if (deg(x) + reserved(x) < cap_deg) then
        n_avail = n_avail + 1
        avail(n_avail) = x
        pos_avail(x) = n_avail
      end if
    end do

    !---------------------------------------------------------------------------
    ! Phase 2: 切断した各リンクの維持端点 u を別の頂点 w へ再接続する
    !---------------------------------------------------------------------------
    n_reconn = 0
    n_rewired = 0

    do i = 1, n_cut_eff
      e_idx = eff_cut_idx(i)
      u     = anchor_u(i)
      v_old = old_v(i)
      connected = .false.

      ! (1) 候補集合 avail から新しい接続先 w を探索
      if (n_avail > 0) then
        w = 0
        if (use_gaussian) then
          ! ガウス重み W(r) = exp(-r^2 / (2*sigma^2)) に従って近距離優先で選択
          n_cand = 0
          min_r2 = huge(1.0_real64)
          do m = 1, n_avail
            x = avail(m)
            if (x /= u .and. x /= v_old) then
              if (.not. has_edge(u, x, deg, nbr)) then
                r2 = lattice_dist2(u, x, lx_val, ly_val, lz_val, per_bc)
                n_cand = n_cand + 1
                cand_v(n_cand) = x
                cand_r2(n_cand) = r2
                if (r2 < min_r2) min_r2 = r2
              end if
            end if
          end do

          if (n_cand > 0) then
            total_w = 0.0_real64
            do m = 1, n_cand
              arg_exp = (cand_r2(m) - min_r2) * inv_2s2
              if (arg_exp > 50.0_real64) then
                cand_w(m) = 0.0_real64
              else
                cand_w(m) = exp(-arg_exp)
              end if
              total_w = total_w + cand_w(m)
            end do
            call random_number(r1)
            target_w = r1 * total_w
            acc_w = 0.0_real64
            w = cand_v(n_cand)
            do m = 1, n_cand
              acc_w = acc_w + cand_w(m)
              if (acc_w >= target_w) then
                w = cand_v(m)
                exit
              end if
            end do
          end if
        else
          max_probes = min(n_avail, 32)
          do probe = 1, max_probes
            call random_number(r1)
            idx_a = rand_int_from_real(r1, n_avail)
            x = avail(idx_a)
            if (x /= u .and. x /= v_old) then
              if (.not. has_edge(u, x, deg, nbr)) then
                w = x
                exit
              end if
            end if
          end do

          ! ランダム探索で見つからない場合は avail を全走査
          if (w == 0) then
            call random_number(r1)
            start_idx = rand_int_from_real(r1, n_avail)
            do m = 0, n_avail - 1
              idx_a = mod(start_idx - 1 + m, n_avail) + 1
              x = avail(idx_a)
              if (x /= u .and. x /= v_old) then
                if (.not. has_edge(u, x, deg, nbr)) then
                  w = x
                  exit
                end if
              end if
            end do
          end if
        end if

        if (w > 0) then
          deg(u) = deg(u) + 1; nbr(u, deg(u)) = w
          deg(w) = deg(w) + 1; nbr(w, deg(w)) = u
          reserved(u) = reserved(u) - 1
          edge_list(1, e_idx) = u
          edge_list(2, e_idx) = w
          is_active(e_idx) = .true.
          if (deg(w) + reserved(w) >= cap_deg) then
            call remove_from_avail(w, avail, pos_avail, n_avail)
          end if
          n_reconn = n_reconn + 1
          reconn_edges(n_reconn) = e_idx
          n_rewired = n_rewired + 1
          connected = .true.
        end if
      end if

      ! (2) 終盤で残りの候補 w が u と隣接済等で直接繋げない場合:
      !     このバッチ内で既に再接続済の辺 (uj, wj) と相手先を入れ替えて (uj, w) + (u, wj) へ接続
      if (.not. connected .and. n_reconn > 0 .and. n_avail > 0) then
        call random_number(r1)
        start_idx = rand_int_from_real(r1, n_avail)
        call random_number(r1)
        start_j = rand_int_from_real(r1, n_reconn)

        outer_reconn: do m = 0, n_avail - 1
          w = avail(mod(start_idx - 1 + m, n_avail) + 1)
          do j = 0, n_reconn - 1
            idx_j = mod(start_j - 1 + j, n_reconn) + 1
            ej = reconn_edges(idx_j)
            uj = edge_list(1, ej)
            wj = edge_list(2, ej)
            if (w == uj .or. wj == u .or. wj == v_old) cycle
            if (has_edge(uj, w, deg, nbr)) cycle
            if (has_edge(u, wj, deg, nbr)) cycle

            call replace_neighbor(uj, wj, w, deg, nbr)
            call replace_neighbor(wj, uj, u, deg, nbr)
            deg(w) = deg(w) + 1; nbr(w, deg(w)) = uj
            deg(u) = deg(u) + 1; nbr(u, deg(u)) = wj
            reserved(u) = reserved(u) - 1
            edge_list(2, ej) = w
            edge_list(1, e_idx) = u
            edge_list(2, e_idx) = wj
            is_active(e_idx) = .true.
            if (deg(w) + reserved(w) >= cap_deg) then
              call remove_from_avail(w, avail, pos_avail, n_avail)
            end if
            n_reconn = n_reconn + 1
            reconn_edges(n_reconn) = e_idx
            n_rewired = n_rewired + 1
            connected = .true.
            exit outer_reconn
          end do
        end do outer_reconn
      end if

      ! (3) フォールバック1: 正則グラフで切断本数が1本のみ等の場合、元の辺 (u, v_old) を復元
      if (.not. connected) then
        if (deg(v_old) + reserved(v_old) < cap_deg) then
          if (.not. has_edge(u, v_old, deg, nbr)) then
            deg(u) = deg(u) + 1; nbr(u, deg(u)) = v_old
            deg(v_old) = deg(v_old) + 1; nbr(v_old, deg(v_old)) = u
            reserved(u) = reserved(u) - 1
            edge_list(1, e_idx) = u
            edge_list(2, e_idx) = v_old
            is_active(e_idx) = .true.
            if (deg(v_old) + reserved(v_old) >= cap_deg) then
              call remove_from_avail(v_old, avail, pos_avail, n_avail)
            end if
            connected = .true.
          end if
        end if
      end if

      ! (4) フォールバック2: 既存の有効辺 (x, y) を組み替えて辺数 E を必ず保存
      if (.not. connected .and. n_avail > 0) then
        call random_number(r1)
        start_idx = rand_int_from_real(r1, n_avail)
        call random_number(r1)
        start_j = rand_int_from_real(r1, E)

        outer_aug: do m = 0, n_avail - 1
          w = avail(mod(start_idx - 1 + m, n_avail) + 1)
          do j = 0, E - 1
            e_act = mod(start_j - 1 + j, E) + 1
            if (.not. is_active(e_act)) cycle
            x = edge_list(1, e_act)
            y = edge_list(2, e_act)

            if (x /= u .and. y /= w) then
              if (.not. has_edge(u, x, deg, nbr) .and. .not. has_edge(w, y, deg, nbr)) then
                call replace_neighbor(x, y, u, deg, nbr)
                call replace_neighbor(y, x, w, deg, nbr)
                deg(u) = deg(u) + 1; nbr(u, deg(u)) = x
                deg(w) = deg(w) + 1; nbr(w, deg(w)) = y
                reserved(u) = reserved(u) - 1
                edge_list(1, e_act) = w
                edge_list(2, e_act) = y
                edge_list(1, e_idx) = u
                edge_list(2, e_idx) = x
                is_active(e_idx) = .true.
                if (deg(w) + reserved(w) >= cap_deg) then
                  call remove_from_avail(w, avail, pos_avail, n_avail)
                end if
                n_rewired = n_rewired + 1
                connected = .true.
                exit outer_aug
              end if
            end if

            if (y /= u .and. x /= w) then
              if (.not. has_edge(u, y, deg, nbr) .and. .not. has_edge(w, x, deg, nbr)) then
                call replace_neighbor(y, x, u, deg, nbr)
                call replace_neighbor(x, y, w, deg, nbr)
                deg(u) = deg(u) + 1; nbr(u, deg(u)) = y
                deg(w) = deg(w) + 1; nbr(w, deg(w)) = x
                reserved(u) = reserved(u) - 1
                edge_list(1, e_act) = w
                edge_list(2, e_act) = x
                edge_list(1, e_idx) = u
                edge_list(2, e_idx) = y
                is_active(e_idx) = .true.
                if (deg(w) + reserved(w) >= cap_deg) then
                  call remove_from_avail(w, avail, pos_avail, n_avail)
                end if
                n_rewired = n_rewired + 1
                connected = .true.
                exit outer_aug
              end if
            end if
          end do
        end do outer_aug
      end if

      if (.not. connected) then
        stop 'rewire_cut_and_reconnect: could not reconnect cut edge within max_deg'
      end if
    end do

    !---------------------------------------------------------------------------
    ! Phase 3: 連結性保証 (分断していれば非橋辺の 2-switch で連結グラフへ修復)
    !---------------------------------------------------------------------------
    if (do_connect .and. E >= V - 1) then
      if (has_coords) then
        call ensure_graph_connected(V, E, edge_list, deg, nbr, use_coords=.true., &
                                    Lx=lx_val, Ly=ly_val, Lz=lz_val, periodic=per_bc)
      else
        call ensure_graph_connected(V, E, edge_list, deg, nbr, use_coords=.false.)
      end if
    end if

    if (present(rewired_edges)) rewired_edges = n_rewired
  end subroutine rewire_cut_and_reconnect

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

  subroutine remove_neighbor(u, target, deg, nbr)
    integer, intent(in) :: u, target
    integer, intent(inout) :: deg(:), nbr(:, :)
    integer :: i
    do i = 1, deg(u)
      if (nbr(u, i) == target) then
        nbr(u, i) = nbr(u, deg(u))
        nbr(u, deg(u)) = 0
        deg(u) = deg(u) - 1
        return
      end if
    end do
    stop 'remove_neighbor: internal consistency error'
  end subroutine remove_neighbor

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

  !-----------------------------------------------------------------------------
  ! 無向グラフの連結成分数を返す (1 なら連結グラフ)
  !-----------------------------------------------------------------------------
  integer function count_connected_components(V, E, edge_list) result(n_comp)
    integer, intent(in) :: V, E
    integer, intent(in) :: edge_list(2, E)
    integer, allocatable :: parent(:)
    integer :: i, k

    if (V <= 0) then
      n_comp = 0
      return
    end if
    allocate(parent(V))
    do i = 1, V
      parent(i) = i
    end do
    n_comp = V
    do k = 1, E
      if (uf_union(parent, edge_list(1, k), edge_list(2, k))) then
        n_comp = n_comp - 1
      end if
    end do
    deallocate(parent)
  end function count_connected_components

  !-----------------------------------------------------------------------------
  ! Union-Find 補助関数 (経路圧縮つき)
  !-----------------------------------------------------------------------------
  integer function uf_find(parent, x) result(r)
    integer, intent(inout) :: parent(:)
    integer, intent(in) :: x
    integer :: cur, nxt
    r = x
    do while (parent(r) /= r)
      r = parent(r)
    end do
    cur = x
    do while (parent(cur) /= r)
      nxt = parent(cur)
      parent(cur) = r
      cur = nxt
    end do
  end function uf_find

  logical function uf_union(parent, a, b) result(merged)
    integer, intent(inout) :: parent(:)
    integer, intent(in) :: a, b
    integer :: ra, rb
    ra = uf_find(parent, a)
    rb = uf_find(parent, b)
    if (ra == rb) then
      merged = .false.
    else
      parent(rb) = ra
      merged = .true.
    end if
  end function uf_union

  !-----------------------------------------------------------------------------
  ! 格子上の2頂点 u, w 間の二乗距離 (周期境界条件 / 開放境界条件対応)
  !-----------------------------------------------------------------------------
  pure real(real64) function lattice_dist2(u, w, Lx, Ly, Lz, periodic) result(d2)
    integer, intent(in) :: u, w, Lx, Ly, Lz
    logical, intent(in) :: periodic
    integer :: ku, kw, ux, uy, uz, wx, wy, wz, dx, dy, dz

    ku = u - 1
    ux = mod(ku, Lx)
    uy = mod(ku / Lx, Ly)
    uz = ku / (Lx * Ly)

    kw = w - 1
    wx = mod(kw, Lx)
    wy = mod(kw / Lx, Ly)
    wz = kw / (Lx * Ly)

    dx = abs(ux - wx)
    dy = abs(uy - wy)
    dz = abs(uz - wz)
    if (periodic) then
      dx = min(dx, Lx - dx)
      dy = min(dy, Ly - dy)
      dz = min(dz, Lz - dz)
    end if

    d2 = real(dx * dx + dy * dy + dz * dz, real64)
  end function lattice_dist2

  !-----------------------------------------------------------------------------
  ! 非連結グラフを辺数・最大次数上限・単純グラフ性を保ったまま連結グラフへ修復する
  !   手法: Union-Find で全域森を作り、非木辺 (サイクル上の非橋辺) e1=(u,v) を1本選んで
  !         別成分の辺 e2=(x,y) と 2-switch (次数完全保存)、または孤立点 w へ付け替える。
  !         座標が指定されている場合は距離が最小になる別成分の相手を優先する。
  !-----------------------------------------------------------------------------
  subroutine ensure_graph_connected(V, E, edge_list, deg, nbr, use_coords, Lx, Ly, Lz, periodic)
    integer, intent(in) :: V, E
    integer, intent(inout) :: edge_list(:, :), deg(:), nbr(:, :)
    logical, intent(in) :: use_coords
    integer, intent(in), optional :: Lx, Ly, Lz
    logical, intent(in), optional :: periodic

    integer, allocatable :: parent(:), root(:), non_tree(:)
    integer :: iter, i, k, n_comp, n_nt, e1, e2, best_e2, best_w
    integer :: u1, v1, x, y, c1, start_e, lx_v, ly_v, lz_v
    real(real64) :: r1, best_cost, cost_a, cost_b, d2
    logical :: per_v, best_flip

    if (V <= 1 .or. E < V - 1) return

    lx_v = 1; ly_v = 1; lz_v = 1
    if (present(Lx)) lx_v = Lx
    if (present(Ly)) ly_v = Ly
    if (present(Lz)) lz_v = Lz
    per_v = .true.
    if (present(periodic)) per_v = periodic

    allocate(parent(V), root(V), non_tree(E))

    do iter = 1, V
      do i = 1, V
        parent(i) = i
      end do
      n_comp = V
      n_nt = 0
      do k = 1, E
        if (uf_union(parent, edge_list(1, k), edge_list(2, k))) then
          n_comp = n_comp - 1
        else
          n_nt = n_nt + 1
          non_tree(n_nt) = k
        end if
      end do

      if (n_comp <= 1) exit
      if (n_nt == 0) exit

      do i = 1, V
        root(i) = uf_find(parent, i)
      end do

      ! 非橋辺 e1=(u1,v1) を1本ランダムに選択
      call random_number(r1)
      e1 = non_tree(rand_int_from_real(r1, n_nt))
      u1 = edge_list(1, e1)
      v1 = edge_list(2, e1)
      c1 = root(u1)

      ! 別成分に属する辺 e2=(x,y) を探索
      best_e2 = 0
      best_flip = .false.
      best_cost = huge(1.0_real64)

      if (use_coords) then
        do k = 1, E
          x = edge_list(1, k)
          if (root(x) == c1) cycle
          y = edge_list(2, k)
          cost_a = lattice_dist2(u1, y, lx_v, ly_v, lz_v, per_v) + &
                   lattice_dist2(x, v1, lx_v, ly_v, lz_v, per_v)
          cost_b = lattice_dist2(u1, x, lx_v, ly_v, lz_v, per_v) + &
                   lattice_dist2(y, v1, lx_v, ly_v, lz_v, per_v)
          if (cost_a < best_cost) then
            best_cost = cost_a
            best_e2 = k
            best_flip = .false.
          end if
          if (cost_b < best_cost) then
            best_cost = cost_b
            best_e2 = k
            best_flip = .true.
          end if
        end do
      else
        call random_number(r1)
        start_e = rand_int_from_real(r1, E)
        do i = 0, E - 1
          k = mod(start_e - 1 + i, E) + 1
          if (root(edge_list(1, k)) /= c1) then
            best_e2 = k
            call random_number(r1)
            best_flip = (r1 >= 0.5_real64)
            exit
          end if
        end do
      end if

      if (best_e2 > 0) then
        ! 異なる成分間なので4頂点は必ず相異なり、新辺も既存辺と重複しない
        e2 = best_e2
        x  = edge_list(1, e2)
        y  = edge_list(2, e2)
        if (.not. best_flip) then
          call replace_neighbor(u1, v1, y, deg, nbr)
          call replace_neighbor(v1, u1, x, deg, nbr)
          call replace_neighbor(x, y, v1, deg, nbr)
          call replace_neighbor(y, x, u1, deg, nbr)
          edge_list(1, e1) = u1; edge_list(2, e1) = y
          edge_list(1, e2) = x;  edge_list(2, e2) = v1
        else
          call replace_neighbor(u1, v1, x, deg, nbr)
          call replace_neighbor(v1, u1, y, deg, nbr)
          call replace_neighbor(x, y, u1, deg, nbr)
          call replace_neighbor(y, x, v1, deg, nbr)
          edge_list(1, e1) = u1; edge_list(2, e1) = x
          edge_list(1, e2) = y;  edge_list(2, e2) = v1
        end if
      else
        ! 他の全成分が孤立頂点の場合: e1=(u1,v1) を (u1, best_w) に付け替え
        best_w = 0
        best_cost = huge(1.0_real64)
        do i = 1, V
          if (root(i) == c1) cycle
          if (use_coords) then
            d2 = lattice_dist2(u1, i, lx_v, ly_v, lz_v, per_v)
            if (d2 < best_cost) then
              best_cost = d2
              best_w = i
            end if
          else
            best_w = i
            exit
          end if
        end do
        if (best_w == 0) exit
        call remove_neighbor(v1, u1, deg, nbr)
        call replace_neighbor(u1, v1, best_w, deg, nbr)
        deg(best_w) = deg(best_w) + 1
        nbr(best_w, deg(best_w)) = u1
        edge_list(1, e1) = u1
        edge_list(2, e1) = best_w
      end if
    end do

    deallocate(parent, root, non_tree)
  end subroutine ensure_graph_connected

end module random_network_mod
