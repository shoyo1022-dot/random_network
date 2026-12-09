!===============================================================================
! run_random.f90
!   周期境界 2D/3D 格子ネットワークを生成し、辺間引き (--bond-p)・
!   ガウス距離重みリワイヤリング (--rewire-p, --rewire-sigma)・
!   次数保存シャッフルによるヌルモデル生成 (--null-swaps) を行うプログラム
!
!   コンパイル:
!     gfortran -O2 adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random.exe
!
!   実行例:
!     .\run_random.exe --L 10 --bond-p 0.8 --rewire-p 0.2 --seed 42
!     .\run_random.exe --size 6 6 1 --bond-p 0.8 --rewire-p 0.2 --seed 42
!     .\run_random.exe --L 10 --bond-p 0.8 --rewire-p 0.2 --null-swaps -1 --edge-out edge_null.txt
!===============================================================================
program run_random
  use iso_fortran_env,    only: int64, real64
  use adjacency_list_mod, only: build_adjacency_list, write_edge_list, &
                                print_adjacency_list, write_adjacency_list, sort_adjacency_list
  use random_network_mod, only: make_cubic_lattice, rewire_cut_and_reconnect, &
                                rewire_double_edge_swap, verify_simple_graph, &
                                count_connected_components
  implicit none

  integer, parameter :: DEFAULT_PREVIEW_MAX_V = 10
  integer, parameter :: AUTO_PRINT_ALL_THRESHOLD = 30

  character(len=256) :: arg, val, edge_out, adj_out, err_msg
  integer :: Lx, Ly, Lz, V, E, orig_max_deg, rewire_max_deg, cap_deg, dist_max_deg
  integer :: seed, rewire_seed, print_adj_n, attempted_cuts, rewired_edges, n_components
  integer :: nargs, i, d, ios
  integer(int64) :: null_swaps_req, null_swaps_used, accepted_swaps
  integer(int64) :: t0, t1, t2, t3, clk_rate
  integer, allocatable :: edge_list(:, :), adj_list(:, :)
  real(real64) :: bond_prob, rewire_prob, rewire_sigma, t_gen, t_rewire, t_adj, avg_deg
  logical :: is_valid, is_connected, is_planar, rewire_seed_given
  logical :: print_adj_given, print_before, edge_out_given, adj_out_given

  ! 既定値
  Lx = 3; Ly = 3; Lz = 3
  bond_prob         = 1.0_real64
  rewire_prob       = 0.0_real64
  rewire_sigma      = 2.0_real64
  rewire_max_deg    = -1
  null_swaps_req    = 0_int64
  rewire_seed_given = .false.
  print_adj_n       = DEFAULT_PREVIEW_MAX_V
  print_adj_given   = .false.
  print_before      = .false.
  edge_out          = 'edge_list.txt'
  adj_out           = 'adjacency_list.txt'
  edge_out_given    = .false.
  adj_out_given     = .false.
  call system_clock(count=seed)
  rewire_seed       = seed

  nargs = command_argument_count()
  i = 1
  do while (i <= nargs)
    call get_command_argument(i, arg)
    select case (trim(arg))
    case ('-h', '--help', 'help')
      call print_usage(); stop
    case ('cubic')
      ! 互換性のためのプレースホルダ (常に周期境界格子)
    case ('--L')
      call require_arg(i, nargs, '--L', val)
      read(val, *, iostat=ios) Lx
      if (ios /= 0 .or. Lx < 1) stop 'Error: invalid value for --L'
      Ly = Lx; Lz = Lx
    case ('--size')
      if (i + 3 > nargs) stop 'Error: --size requires 3 integers (Lx Ly Lz)'
      call get_command_argument(i + 1, val); read(val, *, iostat=ios) Lx
      if (ios /= 0 .or. Lx < 1) stop 'Error: invalid Lx for --size'
      call get_command_argument(i + 2, val); read(val, *, iostat=ios) Ly
      if (ios /= 0 .or. Ly < 1) stop 'Error: invalid Ly for --size'
      call get_command_argument(i + 3, val); read(val, *, iostat=ios) Lz
      if (ios /= 0 .or. Lz < 1) stop 'Error: invalid Lz for --size'
      i = i + 3
    case ('--bond-p')
      call require_arg(i, nargs, '--bond-p', val)
      read(val, *, iostat=ios) bond_prob
      if (ios /= 0 .or. bond_prob < 0.0_real64 .or. bond_prob > 1.0_real64) then
        stop 'Error: --bond-p must be in [0.0, 1.0]'
      end if
    case ('--rewire-p')
      call require_arg(i, nargs, '--rewire-p', val)
      read(val, *, iostat=ios) rewire_prob
      if (ios /= 0 .or. rewire_prob < 0.0_real64 .or. rewire_prob > 1.0_real64) then
        stop 'Error: --rewire-p must be in [0.0, 1.0]'
      end if
    case ('--rewire-sigma')
      call require_arg(i, nargs, '--rewire-sigma', val)
      read(val, *, iostat=ios) rewire_sigma
      if (ios /= 0 .or. rewire_sigma <= 0.0_real64) then
        stop 'Error: --rewire-sigma must be > 0.0'
      end if
    case ('--rewire-max-deg')
      call require_arg(i, nargs, '--rewire-max-deg', val)
      read(val, *, iostat=ios) rewire_max_deg
      if (ios /= 0 .or. rewire_max_deg < 0) stop 'Error: invalid value for --rewire-max-deg'
    case ('--null-swaps')
      call require_arg(i, nargs, '--null-swaps', val)
      read(val, *, iostat=ios) null_swaps_req
      if (ios /= 0) stop 'Error: invalid value for --null-swaps'
    case ('--seed')
      call require_arg(i, nargs, '--seed', val)
      read(val, *, iostat=ios) seed
      if (ios /= 0) stop 'Error: invalid value for --seed'
    case ('--rewire-seed')
      call require_arg(i, nargs, '--rewire-seed', val)
      read(val, *, iostat=ios) rewire_seed
      if (ios /= 0) stop 'Error: invalid value for --rewire-seed'
      rewire_seed_given = .true.
    case ('--print-adj')
      call require_arg(i, nargs, '--print-adj', val)
      print_adj_given = .true.
      if (trim(val) == 'all') then
        print_adj_n = -1
      else if (trim(val) == 'none') then
        print_adj_n = 0
      else
        read(val, *, iostat=ios) print_adj_n
        if (ios /= 0 .or. print_adj_n < 0) stop 'Error: invalid value for --print-adj'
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
      call print_usage(); stop 1
    end select
    i = i + 1
  end do

  ! 2D平面格子 (3軸のうちちょうど2軸が長さ2以上) なら既定ファイル名を *_2D.txt に設定
  is_planar = (count([Lx > 1, Ly > 1, Lz > 1]) == 2)
  if (is_planar) then
    if (.not. edge_out_given) edge_out = 'edge_list_2D.txt'
    if (.not. adj_out_given)  adj_out  = 'adjacency_list_2D.txt'
  end if

  if (.not. rewire_seed_given) then
    rewire_seed = merge(seed, seed + 1, bond_prob >= 1.0_real64)
  end if

  call system_clock(count_rate=clk_rate)

  ! Step 1: 周期境界の 2D/3D 格子生成 (間引き・連結保証つき)
  call system_clock(count=t0)
  call make_cubic_lattice(Lx, Ly, Lz, V, E, edge_list, max_deg=orig_max_deg, &
                          bond_prob=bond_prob, seed=seed)
  call system_clock(count=t1)

  if (.not. print_adj_given) then
    print_adj_n = merge(V, DEFAULT_PREVIEW_MAX_V, V <= AUTO_PRINT_ALL_THRESHOLD)
  else if (print_adj_n < 0) then
    print_adj_n = V
  end if

  if (print_before .and. (rewire_prob > 0.0_real64 .or. null_swaps_req /= 0_int64) .and. print_adj_n > 0) then
    call build_adjacency_list(V, E, edge_list, adj_list)
    call sort_adjacency_list(adj_list)
    write(*, '(a,i0,a,i0,a)') '--- adjacency list BEFORE rewiring (', min(V, print_adj_n), ' / ', V, ' vertices) ---'
    call print_adjacency_list(adj_list, nmax=print_adj_n)
    deallocate(adj_list)
  end if

  ! Step 2: ガウス距離重みづけリワイヤリング ＆ 任意で次数保存シャッフル (ヌルモデル)
  cap_deg = merge(rewire_max_deg, orig_max_deg, rewire_max_deg >= 0)
  attempted_cuts = 0; rewired_edges = 0
  if (rewire_prob > 0.0_real64) then
    call rewire_cut_and_reconnect(V, E, edge_list, rewire_prob, Lx, Ly, Lz, rewire_sigma, &
                                  seed=rewire_seed, max_deg=cap_deg, &
                                  attempted_cuts=attempted_cuts, rewired_edges=rewired_edges)
  end if

  null_swaps_used = 0_int64; accepted_swaps = 0_int64
  if (null_swaps_req /= 0_int64) then
    null_swaps_used = merge(100_int64 * int(E, int64), null_swaps_req, null_swaps_req < 0_int64)
    call rewire_double_edge_swap(V, E, edge_list, null_swaps_used, seed=rewire_seed + 1000, &
                                 accepted_swaps=accepted_swaps)
  end if
  call system_clock(count=t2)

  ! Step 3: 隣接リスト構築・検証
  call build_adjacency_list(V, E, edge_list, adj_list)
  call sort_adjacency_list(adj_list)
  call system_clock(count=t3)

  t_gen    = real(t1 - t0, real64) / real(clk_rate, real64)
  t_rewire = real(t2 - t1, real64) / real(clk_rate, real64)
  t_adj    = real(t3 - t2, real64) / real(clk_rate, real64)
  avg_deg  = 2.0_real64 * real(E, real64) / real(V, real64)
  dist_max_deg = maxval(adj_list(:, 0))

  call verify_simple_graph(V, E, max(orig_max_deg, cap_deg), edge_list, is_valid, err_msg)
  n_components = count_connected_components(V, E, edge_list)
  is_connected = (n_components == 1)

  ! Step 4: 結果出力
  write(*, '(a,i0,a,i0,a,i0,a,f0.3)') &
    'type=cubic  size=', Lx, 'x', Ly, 'x', Lz, '  bc=periodic  bond_p=', bond_prob
  write(*, '(a,i0,a,i0,a,f0.3,a,i0,a,i0)') &
    'V=', V, '  E=', E, '  avg_deg=', avg_deg, '  max_deg=', dist_max_deg, '  seed=', seed

  if (rewire_prob > 0.0_real64) then
    write(*, '(a,f0.3,a,i0,a,i0,a,i0,a,f0.3,a,i0)') &
      'gaussian rewire: p=', rewire_prob, '  cut=', attempted_cuts, '  rewired=', rewired_edges, &
      '  max_deg_cap=', cap_deg, '  sigma=', rewire_sigma, '  rewire_seed=', rewire_seed
  end if
  if (null_swaps_used > 0_int64) then
    write(*, '(a,i0,a,i0,a,f0.1,a)') &
      'null-model double-edge swaps: attempted=', null_swaps_used, '  accepted=', accepted_swaps, &
      ' (', 100.0_real64 * real(accepted_swaps, real64) / real(null_swaps_used, real64), '%)'
  end if

  write(*, '(a,l1,a,a,a,l1,a,i0,a)') &
    'simple graph check: valid=', is_valid, '  status=', trim(err_msg), &
    '  connected=', is_connected, ' (components=', n_components, ')'
  write(*, '(a,f0.4,a,f0.4,a,f0.4,a)') &
    'time: generate=', t_gen, ' s,  rewire=', t_rewire, ' s,  build_adj=', t_adj, ' s'

  write(*, '(a)') '--- degree distribution ---'
  do d = 0, max(orig_max_deg, dist_max_deg)
    write(*, '(a,i0,a,i0)') 'deg=', d, ' : ', count(adj_list(:, 0) == d)
  end do

  if (print_adj_n > 0) then
    write(*, '(a,i0,a,i0,a)') '--- adjacency list (', min(V, print_adj_n), ' / ', V, ' vertices) ---'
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
    write(*, '(a)') 'Usage: run_random [cubic] [options]'
    write(*, '(a)') ''
    write(*, '(a)') 'Lattice options (periodic boundary, connected guaranteed):'
    write(*, '(a)') '  --L <int>               3D cubic size L x L x L (default: 3)'
    write(*, '(a)') '  --size <Lx> <Ly> <Lz>   Lattice size (Lz=1 for 2D planar lattice)'
    write(*, '(a)') '  --bond-p <real>         Keep probability per lattice bond in [0, 1] (default: 1.0)'
    write(*, '(a)') ''
    write(*, '(a)') 'Rewiring & null-model options (no isolated vertices & connected guaranteed):'
    write(*, '(a)') '  --rewire-p <real>       Gaussian rewire probability per link in [0, 1] (default: 0.0)'
    write(*, '(a)') '  --rewire-sigma <real>   Gaussian distance width sigma > 0 (default: 2.0)'
    write(*, '(a)') '  --rewire-max-deg <int>  Max degree cap during rewiring (default: lattice max_deg)'
    write(*, '(a)') '  --null-swaps <int>      Degree-preserving double-edge swaps (-1: 100*E, default: 0)'
    write(*, '(a)') '  --rewire-seed <int>     Random seed for rewiring'
    write(*, '(a)') ''
    write(*, '(a)') 'Output options:'
    write(*, '(a)') '  --seed <int>            Random seed'
    write(*, '(a)') '  --print-adj <N|all|0>   Vertices to print (default: all if V<=30, else 10)'
    write(*, '(a)') '  --print-before          Print adjacency list before rewiring'
    write(*, '(a)') '  --edge-out <file|none>  Edge list output (default: edge_list.txt / edge_list_2D.txt)'
    write(*, '(a)') '  --adj-out <file|none>   Adjacency list output (default: adjacency_list.txt / _2D.txt)'
  end subroutine print_usage

end program run_random
