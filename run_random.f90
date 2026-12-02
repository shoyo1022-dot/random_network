!===============================================================================
! run_random.f90
!   ランダムネットワークを生成し、辺の入れ替えで偏りを除去したうえで
!   検証結果・計算時間・メモリ見積もり・次数分布を表示し、エッジリストを保存する
!
!   コンパイル:
!     gfortran -O2 adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random
!
!   実行例:
!     ./run_random                                    ! 既定: V=100, E=150, max_deg=4 (Mathematica検算向け)
!     ./run_random 1000                               ! テスト用: V=1000, E=1500, max_deg=4
!     ./run_random 1000 2000 4 777                    ! 4-正則グラフ (V=1000, E=2000, seed=777)
!     ./run_random 10000 15000 4 777                  ! 大規模例 (V=10000, E=15000, seed=777)
!     ./run_random 10000 15000 4 777 -1 none          ! ファイル出力を省略してベンチマーク
!
!   引数 (すべて省略可):
!     1: V        頂点数             (既定: 100)
!     2: E_target 目標辺数           (既定: 3*V/2, 平均次数 3)
!     3: max_deg  次数の上限         (既定: 4)
!     4: seed     乱数シード         (既定: システム時刻)
!     5: n_swaps  入れ替え試行回数   (既定: -1 -> 自動で 100*E 回, 0 で入れ替えなし)
!     6: out_file 出力ファイル名     (既定: edge_list.txt, 'none' または '-' で出力しない)
!===============================================================================
program run_random
  use iso_fortran_env,     only: int64, real64
  use adjacency_list_mod,  only: build_adjacency_list, write_edge_list, print_adjacency_list
  use random_network_mod,  only: make_random_network, verify_simple_graph
  implicit none

  integer, parameter :: PREVIEW_MAX_V = 10
  integer :: V, E_target, max_deg, seed, E, d, nargs
  integer(int64) :: n_swaps_req, n_swaps_used, accepted_swaps
  integer(int64) :: t0, t1, t2, clk_rate
  integer(int64) :: sparse_bytes, laplacian_bytes
  integer, allocatable :: edge_list(:, :), adj_list(:, :)
  real(real64) :: t_gen, t_adj, acc_rate, avg_deg
  character(len=256) :: arg, out_file, err_msg
  logical :: is_valid, e_given

  ! 既定値 (Mathematica 等での検算に適したテスト規模: V = 100..1000)
  V           = 100
  max_deg     = 4
  E_target    = 3 * V / 2
  n_swaps_req = -1_int64
  out_file    = 'edge_list.txt'
  e_given     = .false.
  call system_clock(count=seed)

  nargs = command_argument_count()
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
    call get_command_argument(6, out_file)
  end if

  if (.not. e_given) then
    E_target = int(min(int(3_int64 * int(V, int64) / 2_int64, int64), &
                       int(V, int64) * int(min(max_deg, V - 1), int64) / 2_int64))
  end if

  call system_clock(count_rate=clk_rate)
  call system_clock(count=t0)
  call make_random_network(V, E_target, max_deg, seed, E, edge_list, &
                           n_swaps=n_swaps_req, accepted_swaps=accepted_swaps)
  call system_clock(count=t1)
  call build_adjacency_list(V, E, edge_list, adj_list)
  call system_clock(count=t2)

  t_gen = real(t1 - t0, real64) / real(clk_rate, real64)
  t_adj = real(t2 - t1, real64) / real(clk_rate, real64)

  if (n_swaps_req < 0_int64) then
    n_swaps_used = 100_int64 * int(E, int64)
  else
    n_swaps_used = n_swaps_req
  end if
  if (n_swaps_used > 0_int64) then
    acc_rate = 100.0_real64 * real(accepted_swaps, real64) / real(n_swaps_used, real64)
  else
    acc_rate = 0.0_real64
  end if
  avg_deg = 2.0_real64 * real(E, real64) / real(V, real64)

  call verify_simple_graph(V, E, max_deg, edge_list, is_valid, err_msg)

  ! メモリ使用量の見積もり (疎表現 vs 密な実数8バイトのグラフラプラシアン V x V)
  sparse_bytes    = int(size(edge_list, kind=int64) + size(adj_list, kind=int64), int64) * 4_int64
  laplacian_bytes = int(V, int64) * int(V, int64) * 8_int64

  write(*, '(a,i0,a,i0,a,f0.3,a,i0,a,i0)') &
    'V=', V, '  E=', E, '  avg_deg=', avg_deg, '  max_deg=', max_deg, '  seed=', seed
  write(*, '(a,i0,a,i0,a,f0.1,a)') &
    'swaps: attempted=', n_swaps_used, '  accepted=', accepted_swaps, ' (', acc_rate, '%)'
  write(*, '(a,l1,a,a)') &
    'simple graph check: valid=', is_valid, '  status=', trim(err_msg)
  write(*, '(a,f0.4,a,f0.4,a)') &
    'time: generate+rewire=', t_gen, ' s,  build_adj=', t_adj, ' s'
  write(*, '(a,f0.3,a,f0.2,a,f0.3,a)') &
    'memory: sparse(edge+adj)=', real(sparse_bytes, real64) / 1.0e6_real64, ' MB,  ' // &
    'dense Laplacian(8*V^2)=', real(laplacian_bytes, real64) / 1.0e6_real64, ' MB (', &
    real(laplacian_bytes, real64) / 1.0e9_real64, ' GB)'

  write(*, '(a)') '--- degree distribution ---'
  do d = 0, max_deg
    write(*, '(a,i0,a,i0)') 'deg=', d, ' : ', count(adj_list(:, 0) == d)
  end do

  write(*, '(a,i0,a)') '--- adjacency list (first ', min(V, PREVIEW_MAX_V), ' vertices) ---'
  call print_adjacency_list(adj_list, nmax=PREVIEW_MAX_V)

  if (trim(out_file) /= 'none' .and. trim(out_file) /= '-') then
    call write_edge_list(trim(out_file), E, edge_list)
    write(*, '(a,a)') 'saved edge list: ', trim(out_file)
  end if
end program run_random
