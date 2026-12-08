!===============================================================================
! run_random.f90
!   ランダムネットワークおよび3次元立方格子を生成し、リンクの切断・再接続による
!   入れ替え (片端維持 / 元の最大次数を上限とする Watts-Strogatz 型) を行い、
!   検証結果・次数分布・入れ替え後の隣接リスト (adjacency list) を表示・保存する
!
!   コンパイル:
!     gfortran -O2 adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random
!
!   実行例:
!     ! 1) 立方格子 (周期境界条件, 3x3x3, V=27) + 確率 0.2 でリンク切断・再接続 + 全頂点の隣接リスト表示
!     ./run_random cubic --L 3 --rewire-p 0.2 --seed 42 --print-adj all
!
!     ! 2) 立方格子 (開放境界条件, 3x3x3) + 10本リンク入れ替え + 入れ替え前後を比較表示
!     ./run_random cubic --L 3 --bc open --rewire-n 10 --seed 42 --print-before --print-adj all
!
!     ! 3) 立方格子 (4x4x4, 周期境界条件) + 確率 0.1 で入れ替え + ファイル保存
!     ./run_random cubic --L 4 --bc periodic --rewire-p 0.1 --seed 42 --adj-out cubic_adj.txt
!
!     ! 4) ランダムネットワーク + リンク切断・再接続 + 隣接リスト確認
!     ./run_random --V 30 --E 45 --max-deg 4 --rewire-p 0.2 --seed 42 --print-adj all
!
!     ! 5) 従来の位置引数形式 (後方互換)
!     ./run_random                                    ! 既定: random, V=100, E=150, max_deg=4
!     ./run_random 1000 2000 4 777                    ! 4-正則ランダムグラフ
!     ./run_random 10000 15000 4 777 -1 none          ! ファイル出力省略ベンチマーク
!===============================================================================
program run_random
  use iso_fortran_env,     only: int64, real64
  use adjacency_list_mod,  only: build_adjacency_list, write_edge_list, &
                                 print_adjacency_list, write_adjacency_list, sort_adjacency_list
  use random_network_mod,  only: make_random_network, make_cubic_lattice, &
                                 rewire_cut_and_reconnect, verify_simple_graph, &
                                 count_connected_components
  implicit none

  integer, parameter :: DEFAULT_PREVIEW_MAX_V = 10
  integer, parameter :: AUTO_PRINT_ALL_THRESHOLD = 30

  character(len=32)  :: graph_type, bc_mode
  character(len=256) :: arg, val, edge_out, adj_out, err_msg
  integer :: V, E_target, max_deg, orig_max_deg, rewire_max_deg, rewire_cap_deg
  integer :: verify_max_deg, dist_max_deg, seed, rewire_seed, E, d, n_components
  integer :: Lx, Ly, Lz, print_adj_n, n_rewire, attempted_cuts, rewired_edges
  integer :: nargs, i, ios
  integer(int64) :: n_swaps_req, n_swaps_used, accepted_swaps
  integer(int64) :: t0, t1, t2, t3, clk_rate
  integer(int64) :: sparse_bytes, laplacian_bytes
  integer, allocatable :: edge_list(:, :), adj_list(:, :)
  real(real64) :: rewire_prob, rewire_sigma, bond_prob, t_gen, t_rewire, t_adj, acc_rate, avg_deg
  logical :: periodic, is_valid, is_connected, e_given, rewire_active, rewire_seed_given
  logical :: print_adj_given, print_before, use_legacy_positional
  logical :: edge_out_given, adj_out_given, is_planar_lattice

  ! 既定値
  graph_type        = 'random'
  bc_mode           = 'periodic'
  periodic          = .true.
  Lx                = 3
  Ly                = 3
  Lz                = 3
  V                 = 100
  max_deg           = 4
  E_target          = 3 * V / 2
  n_swaps_req       = -1_int64
  bond_prob         = 1.0_real64
  rewire_prob       = 0.0_real64
  rewire_sigma      = 2.0_real64
  n_rewire          = -1
  rewire_max_deg    = -1
  rewire_active     = .false.
  rewire_seed_given = .false.
  print_adj_n       = DEFAULT_PREVIEW_MAX_V
  print_adj_given   = .false.
  print_before      = .false.
  edge_out          = 'edge_list.txt'
  adj_out           = 'adjacency_list.txt'
  edge_out_given    = .false.
  adj_out_given     = .false.
  e_given           = .false.
  call system_clock(count=seed)
  rewire_seed       = seed

  nargs = command_argument_count()

  ! 従来の位置引数呼び出しか判定 (第1引数が数値で始まる場合)
  use_legacy_positional = .false.
  if (nargs >= 1) then
    call get_command_argument(1, arg)
    if (arg(1:1) /= '-' .and. trim(arg) /= 'cubic' .and. &
        trim(arg) /= 'random' .and. trim(arg) /= 'help') then
      use_legacy_positional = .true.
    end if
  end if

  if (use_legacy_positional) then
    if (nargs >= 1) then
      call get_command_argument(1, arg)
      read(arg, *) V
    end if
    if (nargs >= 2) then
      call get_command_argument(2, arg)
      read(arg, *) E_target
      e_given = .true.
    end if
    if (nargs >= 3) then
      call get_command_argument(3, arg)
      read(arg, *) max_deg
    end if
    if (nargs >= 4) then
      call get_command_argument(4, arg)
      read(arg, *) seed
    end if
    if (nargs >= 5) then
      call get_command_argument(5, arg)
      read(arg, *) n_swaps_req
    end if
    if (nargs >= 6) then
      call get_command_argument(6, edge_out)
      edge_out_given = .true.
      if (trim(edge_out) == 'none' .or. trim(edge_out) == '-') then
        adj_out = 'none'
        adj_out_given = .true.
      end if
    end if
  else
    i = 1
    do while (i <= nargs)
      call get_command_argument(i, arg)
      select case (trim(arg))
      case ('-h', '--help', 'help')
        call print_usage()
        stop
      case ('cubic')
        graph_type = 'cubic'
      case ('random')
        graph_type = 'random'
      case ('--type')
        call require_arg(i, nargs, '--type', graph_type)
        if (trim(graph_type) /= 'random' .and. trim(graph_type) /= 'cubic') then
          stop 'Error: --type must be "random" or "cubic"'
        end if
      case ('--L')
        call require_arg(i, nargs, '--L', val)
        read(val, *, iostat=ios) Lx
        if (ios /= 0 .or. Lx < 1) stop 'Error: invalid value for --L'
        Ly = Lx
        Lz = Lx
      case ('--size')
        if (i + 3 > nargs) stop 'Error: --size requires 3 integers (Lx Ly Lz)'
        call get_command_argument(i + 1, val); read(val, *, iostat=ios) Lx
        if (ios /= 0 .or. Lx < 1) stop 'Error: invalid Lx for --size'
        call get_command_argument(i + 2, val); read(val, *, iostat=ios) Ly
        if (ios /= 0 .or. Ly < 1) stop 'Error: invalid Ly for --size'
        call get_command_argument(i + 3, val); read(val, *, iostat=ios) Lz
        if (ios /= 0 .or. Lz < 1) stop 'Error: invalid Lz for --size'
        i = i + 3
      case ('--bc')
        call require_arg(i, nargs, '--bc', bc_mode)
        if (trim(bc_mode) == 'periodic') then
          periodic = .true.
        else if (trim(bc_mode) == 'open') then
          periodic = .false.
        else
          stop 'Error: --bc must be "periodic" or "open"'
        end if
      case ('--bond-p')
        call require_arg(i, nargs, '--bond-p', val)
        read(val, *, iostat=ios) bond_prob
        if (ios /= 0 .or. bond_prob < 0.0_real64 .or. bond_prob > 1.0_real64) then
          stop 'Error: --bond-p must be a real number in [0.0, 1.0]'
        end if
      case ('--V')
        call require_arg(i, nargs, '--V', val)
        read(val, *, iostat=ios) V
        if (ios /= 0 .or. V < 2) stop 'Error: invalid value for --V'
      case ('--E')
        call require_arg(i, nargs, '--E', val)
        read(val, *, iostat=ios) E_target
        if (ios /= 0 .or. E_target < 0) stop 'Error: invalid value for --E'
        e_given = .true.
      case ('--max-deg')
        call require_arg(i, nargs, '--max-deg', val)
        read(val, *, iostat=ios) max_deg
        if (ios /= 0 .or. max_deg < 0) stop 'Error: invalid value for --max-deg'
      case ('--swaps')
        call require_arg(i, nargs, '--swaps', val)
        read(val, *, iostat=ios) n_swaps_req
        if (ios /= 0) stop 'Error: invalid value for --swaps'
      case ('--seed')
        call require_arg(i, nargs, '--seed', val)
        read(val, *, iostat=ios) seed
        if (ios /= 0) stop 'Error: invalid value for --seed'
      case ('--rewire-p')
        call require_arg(i, nargs, '--rewire-p', val)
        read(val, *, iostat=ios) rewire_prob
        if (ios /= 0 .or. rewire_prob < 0.0_real64 .or. rewire_prob > 1.0_real64) then
          stop 'Error: --rewire-p must be a real number in [0.0, 1.0]'
        end if
        if (rewire_prob > 0.0_real64) rewire_active = .true.
      case ('--rewire-n')
        call require_arg(i, nargs, '--rewire-n', val)
        read(val, *, iostat=ios) n_rewire
        if (ios /= 0 .or. n_rewire < 0) then
          stop 'Error: --rewire-n must be an integer >= 0'
        end if
        if (n_rewire > 0) rewire_active = .true.
      case ('--rewire-seed')
        call require_arg(i, nargs, '--rewire-seed', val)
        read(val, *, iostat=ios) rewire_seed
        if (ios /= 0) stop 'Error: invalid value for --rewire-seed'
        rewire_seed_given = .true.
      case ('--rewire-max-deg')
        call require_arg(i, nargs, '--rewire-max-deg', val)
        read(val, *, iostat=ios) rewire_max_deg
        if (ios /= 0 .or. rewire_max_deg < 0) then
          stop 'Error: --rewire-max-deg must be an integer >= 0'
        end if
      case ('--rewire-sigma')
        call require_arg(i, nargs, '--rewire-sigma', val)
        read(val, *, iostat=ios) rewire_sigma
        if (ios /= 0 .or. rewire_sigma < 0.0_real64) then
          stop 'Error: --rewire-sigma must be a real number >= 0.0 (0: uniform)'
        end if
      case ('--print-adj')
        call require_arg(i, nargs, '--print-adj', val)
        print_adj_given = .true.
        if (trim(val) == 'all') then
          print_adj_n = -1
        else if (trim(val) == 'none') then
          print_adj_n = 0
        else
          read(val, *, iostat=ios) print_adj_n
          if (ios /= 0 .or. print_adj_n < 0) then
            stop 'Error: --print-adj must be "all", "none", or an integer >= 0'
          end if
        end if
      case ('--print-before')
        print_before = .true.
      case ('--edge-out')
        call require_arg(i, nargs, '--edge-out', edge_out)
        edge_out_given = .true.
      case ('--adj-out')
        call require_arg(i, nargs, '--adj-out', adj_out)
        adj_out_given = .true.
      case default
        write(*, '(a,a)') 'Unknown option: ', trim(arg)
        call print_usage()
        stop 1
      end select
      i = i + 1
    end do
  end if

  ! 出力ファイル名が未指定の場合、2D平面格子なら *_2D.txt を既定にする
  is_planar_lattice = (trim(graph_type) == 'cubic') .and. &
                      (count([Lx > 1, Ly > 1, Lz > 1]) == 2)
  if (is_planar_lattice) then
    if (.not. edge_out_given) edge_out = 'edge_list_2D.txt'
    if (.not. adj_out_given)  adj_out  = 'adjacency_list_2D.txt'
  end if

  if (.not. rewire_seed_given) then
    if (trim(graph_type) == 'cubic' .and. bond_prob >= 1.0_real64) then
      rewire_seed = seed
    else
      rewire_seed = seed + 1
    end if
  end if

  call system_clock(count_rate=clk_rate)

  !-----------------------------------------------------------------------------
  ! Step 1: 初期ネットワーク生成 (ランダムネットワーク or 立方格子)
  !-----------------------------------------------------------------------------
  accepted_swaps = 0_int64
  n_swaps_used   = 0_int64

  call system_clock(count=t0)
  if (trim(graph_type) == 'cubic') then
    call make_cubic_lattice(Lx, Ly, Lz, periodic, V, E, edge_list, &
                            max_deg=orig_max_deg, bond_prob=bond_prob, seed=seed)
    max_deg = orig_max_deg
  else
    if (.not. e_given) then
      E_target = int(min(int(3_int64 * int(V, int64) / 2_int64, int64), &
                         int(V, int64) * int(min(max_deg, V - 1), int64) / 2_int64))
    end if
    call make_random_network(V, E_target, max_deg, seed, E, edge_list, &
                             n_swaps=n_swaps_req, accepted_swaps=accepted_swaps)
    if (n_swaps_req < 0_int64) then
      n_swaps_used = 100_int64 * int(E, int64)
    else
      n_swaps_used = n_swaps_req
    end if
    ! 元の最大次数を実測 (生成グラフの最大次数)
    call build_adjacency_list(V, E, edge_list, adj_list)
    orig_max_deg = maxval(adj_list(:, 0))
    deallocate(adj_list)
  end if
  call system_clock(count=t1)

  if (.not. print_adj_given) then
    if (V <= AUTO_PRINT_ALL_THRESHOLD) then
      print_adj_n = V
    else
      print_adj_n = DEFAULT_PREVIEW_MAX_V
    end if
  else if (print_adj_n < 0) then
    print_adj_n = V
  end if

  ! 入れ替え前の隣接リスト表示 (要求時)
  if (print_before .and. rewire_active .and. print_adj_n > 0) then
    call build_adjacency_list(V, E, edge_list, adj_list)
    call sort_adjacency_list(adj_list)
    write(*, '(a,i0,a,i0,a)') '--- adjacency list BEFORE rewiring (', &
      min(V, print_adj_n), ' / ', V, ' vertices) ---'
    call print_adjacency_list(adj_list, nmax=print_adj_n)
    deallocate(adj_list)
  end if

  !-----------------------------------------------------------------------------
  ! Step 2: リンクの切断・再接続による入れ替え (片端維持 / 指定または元の最大次数を上限)
  !-----------------------------------------------------------------------------
  attempted_cuts = 0
  rewired_edges  = 0
  if (rewire_max_deg >= 0) then
    rewire_cap_deg = rewire_max_deg
  else
    rewire_cap_deg = orig_max_deg
  end if
  if (rewire_active) then
    if (trim(graph_type) == 'cubic') then
      if (n_rewire >= 0) then
        call rewire_cut_and_reconnect(V, E, edge_list, seed=rewire_seed, &
                                      max_deg=rewire_cap_deg, n_rewire=n_rewire, &
                                      attempted_cuts=attempted_cuts, rewired_edges=rewired_edges, &
                                      no_isolated=.true., ensure_connected=.true., &
                                      sigma=rewire_sigma, Lx=Lx, Ly=Ly, Lz=Lz, periodic=periodic)
      else
        call rewire_cut_and_reconnect(V, E, edge_list, rewire_prob=rewire_prob, seed=rewire_seed, &
                                      max_deg=rewire_cap_deg, &
                                      attempted_cuts=attempted_cuts, rewired_edges=rewired_edges, &
                                      no_isolated=.true., ensure_connected=.true., &
                                      sigma=rewire_sigma, Lx=Lx, Ly=Ly, Lz=Lz, periodic=periodic)
      end if
    else
      if (n_rewire >= 0) then
        call rewire_cut_and_reconnect(V, E, edge_list, seed=rewire_seed, &
                                      max_deg=rewire_cap_deg, n_rewire=n_rewire, &
                                      attempted_cuts=attempted_cuts, rewired_edges=rewired_edges, &
                                      no_isolated=.true., ensure_connected=.true.)
      else
        call rewire_cut_and_reconnect(V, E, edge_list, rewire_prob=rewire_prob, seed=rewire_seed, &
                                      max_deg=rewire_cap_deg, &
                                      attempted_cuts=attempted_cuts, rewired_edges=rewired_edges, &
                                      no_isolated=.true., ensure_connected=.true.)
      end if
    end if
  end if
  call system_clock(count=t2)

  !-----------------------------------------------------------------------------
  ! Step 3: 入れ替え後の隣接リスト構築・検証
  !-----------------------------------------------------------------------------
  call build_adjacency_list(V, E, edge_list, adj_list)
  call sort_adjacency_list(adj_list)
  call system_clock(count=t3)

  t_gen    = real(t1 - t0, real64) / real(clk_rate, real64)
  t_rewire = real(t2 - t1, real64) / real(clk_rate, real64)
  t_adj    = real(t3 - t2, real64) / real(clk_rate, real64)

  avg_deg = 2.0_real64 * real(E, real64) / real(V, real64)
  if (rewire_active) then
    verify_max_deg = rewire_cap_deg
  else
    verify_max_deg = orig_max_deg
  end if
  call verify_simple_graph(V, E, verify_max_deg, edge_list, is_valid, err_msg)
  n_components = count_connected_components(V, E, edge_list)
  is_connected = (n_components == 1)

  sparse_bytes    = int(size(edge_list, kind=int64) + size(adj_list, kind=int64), int64) * 4_int64
  laplacian_bytes = int(V, int64) * int(V, int64) * 8_int64

  !-----------------------------------------------------------------------------
  ! Step 4: 結果出力
  !-----------------------------------------------------------------------------
  if (trim(graph_type) == 'cubic') then
    if (bond_prob < 1.0_real64) then
      write(*, '(a,i0,a,i0,a,i0,a,a,a,f0.3)') &
        'type=cubic  size=', Lx, 'x', Ly, 'x', Lz, '  bc=', trim(bc_mode), '  bond_p=', bond_prob
    else
      write(*, '(a,i0,a,i0,a,i0,a,a)') &
        'type=cubic  size=', Lx, 'x', Ly, 'x', Lz, '  bc=', trim(bc_mode)
    end if
  else
    write(*, '(a)') 'type=random'
  end if
  dist_max_deg = maxval(adj_list(:, 0))
  write(*, '(a,i0,a,i0,a,f0.3,a,i0,a,i0)') &
    'V=', V, '  E=', E, '  avg_deg=', avg_deg, '  max_deg=', dist_max_deg, '  seed=', seed

  if (trim(graph_type) == 'random') then
    if (n_swaps_used > 0_int64) then
      acc_rate = 100.0_real64 * real(accepted_swaps, real64) / real(n_swaps_used, real64)
    else
      acc_rate = 0.0_real64
    end if
    write(*, '(a,i0,a,i0,a,f0.1,a)') &
      'init double-edge swaps: attempted=', n_swaps_used, '  accepted=', accepted_swaps, ' (', acc_rate, '%)'
  end if

  if (rewire_active) then
    if (n_rewire >= 0) then
      if (trim(graph_type) == 'cubic' .and. rewire_sigma > 0.0_real64) then
        write(*, '(a,i0,a,i0,a,i0,a,i0,a,f0.3,a,i0)') &
          'cut-and-reconnect rewire: requested_n=', n_rewire, '  cut=', attempted_cuts, &
          '  rewired=', rewired_edges, '  max_deg_cap=', rewire_cap_deg, &
          '  gaussian_sigma=', rewire_sigma, '  rewire_seed=', rewire_seed
      else
        write(*, '(a,i0,a,i0,a,i0,a,i0,a,i0)') &
          'cut-and-reconnect rewire: requested_n=', n_rewire, '  cut=', attempted_cuts, &
          '  rewired=', rewired_edges, '  max_deg_cap=', rewire_cap_deg, &
          '  weight=uniform  rewire_seed=', rewire_seed
      end if
    else
      if (trim(graph_type) == 'cubic' .and. rewire_sigma > 0.0_real64) then
        write(*, '(a,f0.3,a,i0,a,i0,a,i0,a,f0.3,a,i0)') &
          'cut-and-reconnect rewire: p=', rewire_prob, '  cut=', attempted_cuts, &
          '  rewired=', rewired_edges, '  max_deg_cap=', rewire_cap_deg, &
          '  gaussian_sigma=', rewire_sigma, '  rewire_seed=', rewire_seed
      else
        write(*, '(a,f0.3,a,i0,a,i0,a,i0,a,i0)') &
          'cut-and-reconnect rewire: p=', rewire_prob, '  cut=', attempted_cuts, &
          '  rewired=', rewired_edges, '  max_deg_cap=', rewire_cap_deg, &
          '  weight=uniform  rewire_seed=', rewire_seed
      end if
    end if
    if (attempted_cuts == 1 .and. rewired_edges == 0 .and. &
        int(V, int64) * int(rewire_cap_deg, int64) == 2_int64 * int(E, int64)) then
      write(*, '(a)') &
        'Note: 正則グラフで最大次数を維持したまま1本のみ切断した場合、他の全頂点が飽和しているため別頂点へ再接続できません (2本以上切断してください)。'
    end if
  end if

  write(*, '(a,l1,a,a,a,l1,a,i0,a)') &
    'simple graph check: valid=', is_valid, '  status=', trim(err_msg), &
    '  connected=', is_connected, ' (components=', n_components, ')'
  write(*, '(a,f0.4,a,f0.4,a,f0.4,a)') &
    'time: generate=', t_gen, ' s,  rewire=', t_rewire, ' s,  build_adj=', t_adj, ' s'
  write(*, '(a,f0.3,a,f0.2,a,f0.3,a)') &
    'memory: sparse(edge+adj)=', real(sparse_bytes, real64) / 1.0e6_real64, ' MB,  ' // &
    'dense Laplacian(8*V^2)=', real(laplacian_bytes, real64) / 1.0e6_real64, ' MB (', &
    real(laplacian_bytes, real64) / 1.0e9_real64, ' GB)'

  write(*, '(a)') '--- degree distribution ---'
  do d = 0, max(orig_max_deg, dist_max_deg)
    write(*, '(a,i0,a,i0)') 'deg=', d, ' : ', count(adj_list(:, 0) == d)
  end do

  if (print_adj_n > 0) then
    if (rewire_active) then
      write(*, '(a,i0,a,i0,a)') '--- adjacency list AFTER rewiring (', &
        min(V, print_adj_n), ' / ', V, ' vertices) ---'
    else
      write(*, '(a,i0,a,i0,a)') '--- adjacency list (', &
        min(V, print_adj_n), ' / ', V, ' vertices) ---'
    end if
    call print_adjacency_list(adj_list, nmax=print_adj_n)
  end if

  if (trim(edge_out) /= 'none' .and. trim(edge_out) /= '-') then
    call write_edge_list(trim(edge_out), E, edge_list)
    write(*, '(a,a)') 'saved edge list: ', trim(edge_out)
  end if

  if (trim(adj_out) /= 'none' .and. trim(adj_out) /= '-') then
    call write_adjacency_list(trim(adj_out), adj_list)
    write(*, '(a,a)') 'saved adjacency list: ', trim(adj_out)
  end if

contains

  subroutine require_arg(idx, total, opt_name, out_val)
    integer, intent(inout) :: idx
    integer, intent(in) :: total
    character(len=*), intent(in) :: opt_name
    character(len=*), intent(out) :: out_val
    if (idx + 1 > total) then
      write(*, '(a,a)') 'Error: missing value for ', trim(opt_name)
      stop 1
    end if
    idx = idx + 1
    call get_command_argument(idx, out_val)
  end subroutine require_arg

  subroutine print_usage()
    write(*, '(a)') 'Usage:'
    write(*, '(a)') '  run_random [cubic|random] [options]'
    write(*, '(a)') '  run_random V [E_target [max_deg [seed [n_swaps [edge_out]]]]]  (legacy)'
    write(*, '(a)') ''
    write(*, '(a)') 'Graph type options:'
    write(*, '(a)') '  cubic | --type cubic    3D cubic lattice (default L=3, periodic)'
    write(*, '(a)') '  random | --type random  Random simple graph (default)'
    write(*, '(a)') ''
    write(*, '(a)') 'Cubic lattice options:'
    write(*, '(a)') '  --L <int>               Cubic size L x L x L (default: 3)'
    write(*, '(a)') '  --size <Lx> <Ly> <Lz>   Box lattice size Lx x Ly x Lz'
    write(*, '(a)') '  --bc <periodic|open>    Boundary condition (default: periodic)'
    write(*, '(a)') '  --bond-p <real>         Keep probability per lattice bond in [0, 1] (default: 1.0)'
    write(*, '(a)') ''
    write(*, '(a)') 'Random network options:'
    write(*, '(a)') '  --V <int>               Number of vertices (default: 100)'
    write(*, '(a)') '  --E <int>               Target number of edges (default: 3*V/2)'
    write(*, '(a)') '  --max-deg <int>         Maximum degree (default: 4)'
    write(*, '(a)') '  --swaps <int>           Initial double-edge swaps (-1: 100*E)'
    write(*, '(a)') ''
    write(*, '(a)') 'Link rewiring options (connected & no isolated vertices guaranteed):'
    write(*, '(a)') '  --rewire-p <real>       Rewire probability per link in [0, 1]'
    write(*, '(a)') '  --rewire-n <int>        Exact number of links to cut and reconnect'
    write(*, '(a)') '  --rewire-max-deg <int>  Max degree cap during rewiring (default: initial max_deg)'
    write(*, '(a)') '  --rewire-sigma <real>   Gaussian distance width sigma for cubic (default: 2.0, 0: uniform)'
    write(*, '(a)') '  --rewire-seed <int>     Random seed for rewiring'
    write(*, '(a)') ''
    write(*, '(a)') 'Output & adjacency list options:'
    write(*, '(a)') '  --seed <int>            Random seed'
    write(*, '(a)') '  --print-adj <N|all|0>   Number of vertices to print (default: all if V<=30, else 10)'
    write(*, '(a)') '  --print-before          Also print adjacency list before rewiring'
    write(*, '(a)') '  --adj-out <file|none>   Save adjacency list (default: adjacency_list.txt / adjacency_list_2D.txt)'
    write(*, '(a)') '  --edge-out <file|none>  Save edge list (default: edge_list.txt / edge_list_2D.txt)'
  end subroutine print_usage

end program run_random
