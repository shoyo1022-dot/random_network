!===============================================================================
! run_random.f90
!   ランダムネットワークを作り、隣接リストと次数分布を表示する
!   コンパイル:
!     gfortran -O2 adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random
!===============================================================================
program run_random
  use adjacency_list_mod,  only: build_adjacency_list, print_adjacency_list
  use random_network_mod,  only: make_random_network
  implicit none

  integer, parameter :: max_deg = 4      ! 次数の上限
  integer :: V, E_target, seed, E, d
  integer, allocatable :: edge_list(:, :), adj_list(:, :)
  character(len=32) :: arg

  V        = 16     ! 頂点数
  E_target = 24     ! 辺数 (平均次数 = 2*E/V = 3)
  ! seed: 既定では時刻から決める (実行のたびに別のネットワークになる)
  !       ./run_random 777 のように引数を渡すと、その値で固定できる (再現用)
  call system_clock(count=seed)
  if (command_argument_count() >= 1) then
    call get_command_argument(1, arg)
    read(arg, *) seed
  end if

  call make_random_network(V, E_target, max_deg, seed, E, edge_list)
  call build_adjacency_list(V, E, edge_list, adj_list)

  write(*, '(a,i0,a,i0,a,i0)') 'V=', V, '  E=', E, '  seed=', seed
  call print_adjacency_list(adj_list)

  write(*, '(a)') '--- degree distribution ---'
  do d = 0, max_deg
    write(*, '(a,i0,a,i0)') 'deg=', d, ' : ', count(adj_list(:, 0) == d)
  end do
end program run_random