!===============================================================================
! random_network_mod.f90
!   周期境界 2D/3D 立方格子の生成 (辺間引き・連結保証つき)、
!   ガウス距離重みづけリンク入れ替え (孤立防止 A案・連結保証つき)、
!   および次数保存シャッフル (Double-Edge Swap / ヌルモデル生成) モジュール
!===============================================================================
module random_network_mod
  use iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: make_cubic_lattice, rewire_cut_and_reconnect, rewire_double_edge_swap, &
            verify_simple_graph, count_connected_components

contains

  !-----------------------------------------------------------------------------
  ! 周期境界の 2D/3D 格子 (Lx x Ly x Lz) を生成する
  !   bond_prob < 1.0 で辺を間引き、分断された場合は元の格子辺を最小限復活して連結保証
  !-----------------------------------------------------------------------------
  subroutine make_cubic_lattice(Lx, Ly, Lz, V, E, edge_list, max_deg, bond_prob, seed)
    integer, intent(in) :: Lx, Ly, Lz
    integer, intent(out) :: V, E
    integer, allocatable, intent(out) :: edge_list(:, :)
    integer, intent(out), optional :: max_deg
    real(real64), intent(in), optional :: bond_prob
    integer, intent(in), optional :: seed

    integer :: lim(3), x, y, z, u, k, i, E_full, E_kept, n_drop, n_comp
    integer, allocatable :: kept(:, :), drop_idx(:), parent(:)
    real(real64) :: bp, r1

    if (Lx < 1 .or. Ly < 1 .or. Lz < 1) stop 'make_cubic_lattice: Lx, Ly, Lz must be >= 1'
    V = Lx * Ly * Lz
    if (V < 2) stop 'make_cubic_lattice: total vertices V must be >= 2'

    ! 単純グラフ保証のため軸長 L=2 の方向は多重辺を作らず 1 本のみ接続
    lim = [Lx, Ly, Lz]
    where (lim <= 1) lim = 0
    where (lim == 2) lim = 1

    E = lim(1) * Ly * Lz + Lx * lim(2) * Lz + Lx * Ly * lim(3)
    allocate(edge_list(2, E))

    k = 0
    do z = 0, Lz - 1
      do y = 0, Ly - 1
        do x = 0, Lx - 1
          u = 1 + x + Lx * (y + Ly * z)
          if (x < lim(1)) then
            k = k + 1; edge_list(:, k) = [u, 1 + mod(x + 1, Lx) + Lx * (y + Ly * z)]
          end if
          if (y < lim(2)) then
            k = k + 1; edge_list(:, k) = [u, 1 + x + Lx * (mod(y + 1, Ly) + Ly * z)]
          end if
          if (z < lim(3)) then
            k = k + 1; edge_list(:, k) = [u, 1 + x + Lx * (y + Ly * mod(z + 1, Lz))]
          end if
        end do
      end do
    end do

    bp = 1.0_real64
    if (present(bond_prob)) bp = bond_prob
    if (bp < 0.0_real64 .or. bp > 1.0_real64) stop 'make_cubic_lattice: bond_prob must be in [0, 1]'

    if (bp < 1.0_real64) then
      if (present(seed)) call init_rng(seed)
      E_full = E
      allocate(kept(2, E_full), drop_idx(E_full), parent(V))
      parent = [(i, i = 1, V)]
      n_comp = V; E_kept = 0; n_drop = 0

      do k = 1, E_full
        call random_number(r1)
        if (bp > 0.0_real64 .and. r1 < bp) then
          E_kept = E_kept + 1
          kept(:, E_kept) = edge_list(:, k)
          if (uf_union(parent, kept(1, E_kept), kept(2, E_kept))) n_comp = n_comp - 1
        else
          n_drop = n_drop + 1
          drop_idx(n_drop) = k
        end if
      end do

      ! 分断されていれば削除された元の格子辺から最小本数をランダムに復活して連結保証
      if (n_comp > 1 .and. n_drop > 0) then
        call shuffle_int(drop_idx(1:n_drop))
        do i = 1, n_drop
          if (n_comp <= 1) exit
          k = drop_idx(i)
          if (uf_union(parent, edge_list(1, k), edge_list(2, k))) then
            E_kept = E_kept + 1
            kept(:, E_kept) = edge_list(:, k)
            n_comp = n_comp - 1
          end if
        end do
      end if

      deallocate(edge_list, drop_idx, parent)
      E = E_kept
      allocate(edge_list(2, E))
      if (E > 0) edge_list = kept(:, 1:E)
      deallocate(kept)
    end if

    if (present(max_deg)) max_deg = min(2, Lx - 1) + min(2, Ly - 1) + min(2, Lz - 1)
  end subroutine make_cubic_lattice

  !-----------------------------------------------------------------------------
  ! ガウス距離重みづけリンク入れ替え (片端維持 / 孤立防止 A案 / 連結保証)
  !   各辺を確率 rewire_prob で選び切断後、距離 r に応じた重み exp(-r^2/(2*sigma^2))
  !   で近い空き頂点を優先的に再接続する。
  !-----------------------------------------------------------------------------
  subroutine rewire_cut_and_reconnect(V, E, edge_list, rewire_prob, Lx, Ly, Lz, sigma, &
                                      seed, max_deg, attempted_cuts, rewired_edges)
    integer, intent(in) :: V, E, Lx, Ly, Lz
    integer, intent(inout) :: edge_list(2, E)
    real(real64), intent(in) :: rewire_prob, sigma
    integer, intent(in), optional :: seed, max_deg
    integer, intent(out), optional :: attempted_cuts, rewired_edges

    integer, allocatable :: deg(:), nbr(:, :), reserved(:), avail(:), pos_avail(:)
    integer, allocatable :: cut_idx(:), eff_idx(:), anchor_u(:), old_v(:), cand_v(:)
    real(real64), allocatable :: cand_r2(:), cand_w(:)
    logical, allocatable :: selected(:), is_active(:)
    integer :: k, i, j, m, u, v_old, w, x, y, e_idx, e_act, tmp_i
    integer :: orig_max_deg, cap_deg, n_cut, n_cut_eff, n_avail, n_cand, n_rewired, start_j
    real(real64) :: r1, inv_2s2, min_r2, r2, arg_exp, total_w, target_w, acc_w
    logical :: connected

    if (present(seed)) call init_rng(seed)
    if (present(attempted_cuts)) attempted_cuts = 0
    if (present(rewired_edges))  rewired_edges  = 0
    if (V < 2 .or. E <= 0 .or. rewire_prob <= 0.0_real64) return
    if (rewire_prob > 1.0_real64) stop 'rewire_cut_and_reconnect: rewire_prob must be in [0, 1]'
    if (sigma <= 0.0_real64)      stop 'rewire_cut_and_reconnect: sigma must be > 0'
    if (Lx * Ly * Lz /= V)        stop 'rewire_cut_and_reconnect: Lx*Ly*Lz /= V'

    ! 現在の最大次数と隣接構造を構築
    allocate(deg(V))
    deg = 0
    do k = 1, E
      deg(edge_list(1, k)) = deg(edge_list(1, k)) + 1
      deg(edge_list(2, k)) = deg(edge_list(2, k)) + 1
    end do
    orig_max_deg = maxval(deg)
    cap_deg = orig_max_deg
    if (present(max_deg)) then
      if (max_deg < orig_max_deg) stop 'rewire_cut_and_reconnect: max_deg < existing max degree'
      cap_deg = max_deg
    end if
    cap_deg = min(cap_deg, V - 1)
    if (cap_deg <= 0) return

    call build_nbr(V, E, cap_deg, edge_list, deg, nbr)

    ! 確率 rewire_prob で対象辺を選択してシャッフル
    allocate(selected(E))
    selected = .false.; n_cut = 0
    do k = 1, E
      call random_number(r1)
      if (r1 < rewire_prob) then
        selected(k) = .true.
        n_cut = n_cut + 1
      end if
    end do
    if (n_cut == 0) return

    allocate(cut_idx(n_cut))
    i = 0
    do k = 1, E
      if (selected(k)) then
        i = i + 1; cut_idx(i) = k
      end if
    end do
    deallocate(selected)
    call shuffle_int(cut_idx)

    ! Phase 1: A案 (次数1の頂点側を維持端に固定、両端次数1ならスキップ) で一括切断
    allocate(eff_idx(n_cut), anchor_u(n_cut), old_v(n_cut))
    allocate(reserved(V), avail(V), pos_avail(V), is_active(E))
    allocate(cand_v(V), cand_r2(V), cand_w(V))
    reserved = 0; avail = 0; pos_avail = 0; is_active = .true.
    n_cut_eff = 0

    do i = 1, n_cut
      e_idx = cut_idx(i)
      call random_number(r1)
      if (r1 < 0.5_real64) then
        u = edge_list(1, e_idx); v_old = edge_list(2, e_idx)
      else
        u = edge_list(2, e_idx); v_old = edge_list(1, e_idx)
      end if

      if (deg(v_old) + reserved(v_old) <= 1) then
        if (deg(u) + reserved(u) >= 2) then
          tmp_i = u; u = v_old; v_old = tmp_i
        else
          cycle
        end if
      end if

      n_cut_eff = n_cut_eff + 1
      eff_idx(n_cut_eff)  = e_idx
      anchor_u(n_cut_eff) = u
      old_v(n_cut_eff)    = v_old
      call remove_neighbor(u, v_old, deg, nbr)
      call remove_neighbor(v_old, u, deg, nbr)
      is_active(e_idx) = .false.
      reserved(u) = reserved(u) + 1
    end do

    if (present(attempted_cuts)) attempted_cuts = n_cut_eff
    if (n_cut_eff == 0) return

    ! 空き枠のある頂点集合 avail を構築
    n_avail = 0
    do x = 1, V
      if (deg(x) + reserved(x) < cap_deg) then
        n_avail = n_avail + 1
        avail(n_avail) = x
        pos_avail(x) = n_avail
      end if
    end do

    ! Phase 2: ガウス距離重み W(r) = exp(-r^2 / (2*sigma^2)) で再接続
    inv_2s2 = 0.5_real64 / (sigma * sigma)
    n_rewired = 0

    do i = 1, n_cut_eff
      e_idx = eff_idx(i); u = anchor_u(i); v_old = old_v(i)
      connected = .false.

      ! (1) ガウス重みづけによる近距離優先サンプリング
      n_cand = 0; min_r2 = huge(1.0_real64)
      do m = 1, n_avail
        x = avail(m)
        if (x /= u .and. x /= v_old .and. .not. has_edge(u, x, deg, nbr)) then
          r2 = lattice_dist2(u, x, Lx, Ly, Lz)
          n_cand = n_cand + 1
          cand_v(n_cand) = x; cand_r2(n_cand) = r2
          if (r2 < min_r2) min_r2 = r2
        end if
      end do

      if (n_cand > 0) then
        total_w = 0.0_real64
        do m = 1, n_cand
          arg_exp = (cand_r2(m) - min_r2) * inv_2s2
          cand_w(m) = merge(0.0_real64, exp(-arg_exp), arg_exp > 50.0_real64)
          total_w = total_w + cand_w(m)
        end do
        call random_number(r1)
        target_w = r1 * total_w
        acc_w = 0.0_real64; w = cand_v(n_cand)
        do m = 1, n_cand
          acc_w = acc_w + cand_w(m)
          if (acc_w >= target_w) then
            w = cand_v(m); exit
          end if
        end do

        call connect_edge(e_idx, u, w, cap_deg, edge_list, deg, nbr, reserved, avail, pos_avail, n_avail, is_active)
        n_rewired = n_rewired + 1
        connected = .true.
      end if

      ! (2) 候補がない場合は元の辺 (u, v_old) を復元
      if (.not. connected) then
        if (deg(v_old) + reserved(v_old) < cap_deg .and. .not. has_edge(u, v_old, deg, nbr)) then
          call connect_edge(e_idx, u, v_old, cap_deg, edge_list, deg, nbr, reserved, avail, pos_avail, n_avail, is_active)
          connected = .true.
        end if
      end if

      ! (3) 稀な安全策: 正則グラフ終盤等で復元不可のときは既存辺1本を組み替えて辺数を保存
      if (.not. connected .and. n_avail > 0) then
        start_j = rand_int(E)
        outer_fix: do m = 1, n_avail
          w = avail(m)
          do j = 0, E - 1
            e_act = mod(start_j - 1 + j, E) + 1
            if (.not. is_active(e_act)) cycle
            x = edge_list(1, e_act); y = edge_list(2, e_act)
            if (x /= u .and. y /= w .and. .not. has_edge(u, x, deg, nbr) .and. .not. has_edge(w, y, deg, nbr)) then
              call replace_neighbor(x, y, u, deg, nbr); call replace_neighbor(y, x, w, deg, nbr)
              edge_list(:, e_act) = [w, y]
              deg(u) = deg(u) + 1; nbr(u, deg(u)) = x
              deg(w) = deg(w) + 1; nbr(w, deg(w)) = y
              reserved(u) = reserved(u) - 1
              edge_list(:, e_idx) = [u, x]; is_active(e_idx) = .true.
              if (deg(w) + reserved(w) >= cap_deg) call remove_from_avail(w, avail, pos_avail, n_avail)
              n_rewired = n_rewired + 1; connected = .true.; exit outer_fix
            end if
          end do
        end do outer_fix
      end if

      if (.not. connected) stop 'rewire_cut_and_reconnect: could not reconnect cut edge within max_deg'
    end do

    ! Phase 3: 分断が生じていれば非橋辺の 2-switch で連結グラフへ修復
    if (E >= V - 1) call ensure_graph_connected(V, E, edge_list, deg, nbr, Lx=Lx, Ly=Ly, Lz=Lz)

    if (present(rewired_edges)) rewired_edges = n_rewired
  end subroutine rewire_cut_and_reconnect

  !-----------------------------------------------------------------------------
  ! 次数保存ランダム化 (Double-Edge Swap / ヌルモデル生成用)
  !   全頂点の次数を完全に保存したまま 2-switch を繰り返し、連結性も保証する
  !-----------------------------------------------------------------------------
  subroutine rewire_double_edge_swap(V, E, edge_list, n_swaps, seed, accepted_swaps)
    integer, intent(in) :: V, E
    integer, intent(inout) :: edge_list(2, E)
    integer(int64), intent(in) :: n_swaps
    integer, intent(in), optional :: seed
    integer(int64), intent(out), optional :: accepted_swaps

    integer, allocatable :: deg(:), nbr(:, :)
    integer(int64) :: step, acc
    integer :: e1, e2, u, v_e, x, y, max_d
    real(real64) :: r1

    if (present(seed)) call init_rng(seed)
    acc = 0_int64
    if (E < 2 .or. n_swaps <= 0_int64) then
      if (present(accepted_swaps)) accepted_swaps = acc
      return
    end if

    allocate(deg(V))
    deg = 0
    do e1 = 1, E
      deg(edge_list(1, e1)) = deg(edge_list(1, e1)) + 1
      deg(edge_list(2, e1)) = deg(edge_list(2, e1)) + 1
    end do
    max_d = maxval(deg)
    call build_nbr(V, E, max_d, edge_list, deg, nbr)

    do step = 1_int64, n_swaps
      e1 = rand_int(E); e2 = rand_int(E)
      if (e1 == e2) cycle
      u = edge_list(1, e1); v_e = edge_list(2, e1)
      call random_number(r1)
      if (r1 < 0.5_real64) then
        x = edge_list(1, e2); y = edge_list(2, e2)
      else
        x = edge_list(2, e2); y = edge_list(1, e2)
      end if
      if (u == x .or. u == y .or. v_e == x .or. v_e == y) cycle
      if (has_edge(u, y, deg, nbr) .or. has_edge(x, v_e, deg, nbr)) cycle

      call replace_neighbor(u, v_e, y, deg, nbr); call replace_neighbor(v_e, u, x, deg, nbr)
      call replace_neighbor(x, y, v_e, deg, nbr); call replace_neighbor(y, x, u, deg, nbr)
      edge_list(:, e1) = [u, y]
      edge_list(:, e2) = [x, v_e]
      acc = acc + 1_int64
    end do

    ! 分断していれば次数を完全に保存した 2-switch で連結修復
    if (E >= V - 1) call ensure_graph_connected(V, E, edge_list, deg, nbr)
    if (present(accepted_swaps)) accepted_swaps = acc
  end subroutine rewire_double_edge_swap

  !-----------------------------------------------------------------------------
  ! 単純無向グラフ性・次数上限の検証
  !-----------------------------------------------------------------------------
  subroutine verify_simple_graph(V, E, max_deg, edge_list, is_valid, err_msg)
    integer, intent(in) :: V, E, max_deg, edge_list(2, E)
    logical, intent(out) :: is_valid
    character(len=*), intent(out) :: err_msg

    integer, allocatable :: deg(:), nbr(:, :)
    integer :: k, u, w

    is_valid = .false.; err_msg = ''
    if (V < 1) then; err_msg = 'V < 1'; return; end if
    if (E == 0) then; is_valid = .true.; err_msg = 'OK'; return; end if

    allocate(deg(V))
    deg = 0
    do k = 1, E
      u = edge_list(1, k); w = edge_list(2, k)
      if (u < 1 .or. u > V .or. w < 1 .or. w > V) then; err_msg = 'vertex out of range'; return; end if
      if (u == w) then; err_msg = 'self-loop detected'; return; end if
      deg(u) = deg(u) + 1; deg(w) = deg(w) + 1
      if (deg(u) > max_deg .or. deg(w) > max_deg) then; err_msg = 'degree exceeds max_deg'; return; end if
    end do

    allocate(nbr(V, maxval(deg)))
    deg = 0; nbr = 0
    do k = 1, E
      u = edge_list(1, k); w = edge_list(2, k)
      if (has_edge(u, w, deg, nbr)) then; err_msg = 'multiple edge detected'; return; end if
      deg(u) = deg(u) + 1; nbr(u, deg(u)) = w
      deg(w) = deg(w) + 1; nbr(w, deg(w)) = u
    end do

    is_valid = .true.; err_msg = 'OK'
  end subroutine verify_simple_graph

  !-----------------------------------------------------------------------------
  ! 連結成分数を返す (1 なら連結グラフ)
  !-----------------------------------------------------------------------------
  integer function count_connected_components(V, E, edge_list) result(n_comp)
    integer, intent(in) :: V, E, edge_list(2, E)
    integer, allocatable :: parent(:)
    integer :: i, k
    if (V <= 0) then; n_comp = 0; return; end if
    allocate(parent(V))
    parent = [(i, i = 1, V)]
    n_comp = V
    do k = 1, E
      if (uf_union(parent, edge_list(1, k), edge_list(2, k))) n_comp = n_comp - 1
    end do
  end function count_connected_components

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
    s = merge(123456789_int64, int(seed, int64), seed == 0)
    do i = 1, n
      s = ieor(s, ishft(s, -12)); s = ieor(s, ishft(s, 25)); s = ieor(s, ishft(s, -27))
      s = ieor(s, int(i, int64) * 1000003_int64)
      seed_arr(i) = int(ibits(s, 0, 31))
      if (seed_arr(i) == 0) seed_arr(i) = i
    end do
    call random_seed(put=seed_arr)
  end subroutine init_rng

  integer function rand_int(hi) result(val)
    integer, intent(in) :: hi
    real(real64) :: r
    call random_number(r)
    val = min(hi, max(1, int(r * real(hi, real64)) + 1))
  end function rand_int

  subroutine shuffle_int(arr)
    integer, intent(inout) :: arr(:)
    integer :: i, j, tmp
    do i = size(arr), 2, -1
      j = rand_int(i)
      tmp = arr(i); arr(i) = arr(j); arr(j) = tmp
    end do
  end subroutine shuffle_int

  subroutine build_nbr(V, E, cap_deg, edge_list, deg, nbr)
    integer, intent(in) :: V, E, cap_deg, edge_list(2, E)
    integer, intent(out) :: deg(V)
    integer, allocatable, intent(out) :: nbr(:, :)
    integer :: k, u, w
    allocate(nbr(V, cap_deg))
    deg = 0; nbr = 0
    do k = 1, E
      u = edge_list(1, k); w = edge_list(2, k)
      deg(u) = deg(u) + 1; nbr(u, deg(u)) = w
      deg(w) = deg(w) + 1; nbr(w, deg(w)) = u
    end do
  end subroutine build_nbr

  pure logical function has_edge(u, w, deg, nbr) result(res)
    integer, intent(in) :: u, w, deg(:), nbr(:, :)
    res = any(nbr(u, 1:deg(u)) == w)
  end function has_edge

  subroutine replace_neighbor(u, old_nbr, new_nbr, deg, nbr)
    integer, intent(in) :: u, old_nbr, new_nbr, deg(:)
    integer, intent(inout) :: nbr(:, :)
    integer :: i
    do i = 1, deg(u)
      if (nbr(u, i) == old_nbr) then
        nbr(u, i) = new_nbr; return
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
        nbr(u, i) = nbr(u, deg(u)); nbr(u, deg(u)) = 0; deg(u) = deg(u) - 1; return
      end if
    end do
    stop 'remove_neighbor: internal consistency error'
  end subroutine remove_neighbor

  subroutine remove_from_avail(v_node, avail, pos_avail, n_avail)
    integer, intent(in) :: v_node
    integer, intent(inout) :: avail(:), pos_avail(:), n_avail
    integer :: idx, last_v
    idx = pos_avail(v_node)
    if (idx <= 0 .or. idx > n_avail) return
    last_v = avail(n_avail)
    avail(idx) = last_v; pos_avail(last_v) = idx
    pos_avail(v_node) = 0; n_avail = n_avail - 1
  end subroutine remove_from_avail

  subroutine connect_edge(e_idx, u, w, cap_deg, edge_list, deg, nbr, reserved, avail, pos_avail, n_avail, is_active)
    integer, intent(in) :: e_idx, u, w, cap_deg
    integer, intent(inout) :: edge_list(:, :), deg(:), nbr(:, :), reserved(:), avail(:), pos_avail(:), n_avail
    logical, intent(inout) :: is_active(:)
    deg(u) = deg(u) + 1; nbr(u, deg(u)) = w
    deg(w) = deg(w) + 1; nbr(w, deg(w)) = u
    reserved(u) = reserved(u) - 1
    edge_list(:, e_idx) = [u, w]
    is_active(e_idx) = .true.
    if (deg(w) + reserved(w) >= cap_deg) call remove_from_avail(w, avail, pos_avail, n_avail)
  end subroutine connect_edge

  integer function uf_find(parent, x) result(r)
    integer, intent(inout) :: parent(:)
    integer, intent(in) :: x
    integer :: cur, nxt
    r = x
    do while (parent(r) /= r); r = parent(r); end do
    cur = x
    do while (parent(cur) /= r); nxt = parent(cur); parent(cur) = r; cur = nxt; end do
  end function uf_find

  logical function uf_union(parent, a, b) result(merged)
    integer, intent(inout) :: parent(:)
    integer, intent(in) :: a, b
    integer :: ra, rb
    ra = uf_find(parent, a); rb = uf_find(parent, b)
    merged = (ra /= rb)
    if (merged) parent(rb) = ra
  end function uf_union

  pure real(real64) function lattice_dist2(u, w, Lx, Ly, Lz) result(d2)
    integer, intent(in) :: u, w, Lx, Ly, Lz
    integer :: ku, kw, dx, dy, dz
    ku = u - 1; kw = w - 1
    dx = abs(mod(ku, Lx) - mod(kw, Lx));             dx = min(dx, Lx - dx)
    dy = abs(mod(ku / Lx, Ly) - mod(kw / Lx, Ly));   dy = min(dy, Ly - dy)
    dz = abs(ku / (Lx * Ly) - kw / (Lx * Ly));       dz = min(dz, Lz - dz)
    d2 = real(dx * dx + dy * dy + dz * dz, real64)
  end function lattice_dist2

  !-----------------------------------------------------------------------------
  ! 非連結グラフを非橋辺の 2-switch (次数・辺数完全保存) で連結グラフへ修復
  !-----------------------------------------------------------------------------
  subroutine ensure_graph_connected(V, E, edge_list, deg, nbr, Lx, Ly, Lz)
    integer, intent(in) :: V, E
    integer, intent(inout) :: edge_list(:, :), deg(:), nbr(:, :)
    integer, intent(in), optional :: Lx, Ly, Lz

    integer, allocatable :: parent(:), root(:), non_tree(:)
    integer :: iter, i, k, n_comp, n_nt, e1, e2, best_e2, u1, v1, x, y, c1, start_e
    real(real64) :: best_cost, cost_a, cost_b
    logical :: use_coords, best_flip

    if (V <= 1 .or. E < V - 1) return
    use_coords = present(Lx) .and. present(Ly) .and. present(Lz)
    allocate(parent(V), root(V), non_tree(E))

    do iter = 1, V
      parent = [(i, i = 1, V)]
      n_comp = V; n_nt = 0
      do k = 1, E
        if (uf_union(parent, edge_list(1, k), edge_list(2, k))) then
          n_comp = n_comp - 1
        else
          n_nt = n_nt + 1; non_tree(n_nt) = k
        end if
      end do
      if (n_comp <= 1 .or. n_nt == 0) exit

      do i = 1, V; root(i) = uf_find(parent, i); end do
      e1 = non_tree(rand_int(n_nt))
      u1 = edge_list(1, e1); v1 = edge_list(2, e1); c1 = root(u1)

      best_e2 = 0; best_flip = .false.; best_cost = huge(1.0_real64)
      if (use_coords) then
        do k = 1, E
          x = edge_list(1, k)
          if (root(x) == c1) cycle
          y = edge_list(2, k)
          cost_a = lattice_dist2(u1, y, Lx, Ly, Lz) + lattice_dist2(x, v1, Lx, Ly, Lz)
          cost_b = lattice_dist2(u1, x, Lx, Ly, Lz) + lattice_dist2(y, v1, Lx, Ly, Lz)
          if (cost_a < best_cost) then; best_cost = cost_a; best_e2 = k; best_flip = .false.; end if
          if (cost_b < best_cost) then; best_cost = cost_b; best_e2 = k; best_flip = .true.;  end if
        end do
      else
        start_e = rand_int(E)
        do i = 0, E - 1
          k = mod(start_e - 1 + i, E) + 1
          if (root(edge_list(1, k)) /= c1) then; best_e2 = k; exit; end if
        end do
      end if

      if (best_e2 == 0) exit
      e2 = best_e2; x = edge_list(1, e2); y = edge_list(2, e2)
      if (best_flip) then; k = x; x = y; y = k; end if
      call replace_neighbor(u1, v1, y, deg, nbr); call replace_neighbor(v1, u1, x, deg, nbr)
      call replace_neighbor(x, y, v1, deg, nbr);  call replace_neighbor(y, x, u1, deg, nbr)
      edge_list(:, e1) = [u1, y]
      edge_list(:, e2) = [x, v1]
    end do
  end subroutine ensure_graph_connected

end module random_network_mod
