!===============================================================================
! random_network_mod.f90
!   次数の上限つきランダムネットワークのエッジリストを作るモジュール
!
!   方法: ランダムに頂点ペア (u,w) を選び、
!         ・自己ループでない  ・すでに辺がない  ・両端の次数が max_deg 未満
!         を満たすときだけ辺を追加する。これを E_target 本になるまで繰り返す。
!   -> 次数は頂点ごとにばらつき、最大でも max_deg になる
!   seed を同じにすれば同じネットワークが再現される (変えれば別のネットワーク)
!===============================================================================
module random_network_mod
  implicit none
  private
  public :: make_random_network

contains

  subroutine make_random_network(V, E_target, max_deg, seed, E, edge_list)
    integer, intent(in)  :: V, E_target, max_deg, seed
    integer, intent(out) :: E                       ! 実際に作れた辺数
    integer, allocatable, intent(out) :: edge_list(:, :)
    integer, allocatable :: deg(:), nbr(:, :), tmp(:, :), seed_arr(:)
    integer :: n, i, u, w, attempts, max_attempts
    real :: r(2)

    if (V < 2) stop 'make_random_network: V must be >= 2'
    if (E_target > V * max_deg / 2) stop 'make_random_network: E_target is too large'

    ! 乱数の種を設定
    call random_seed(size=n)
    allocate(seed_arr(n))
    do i = 1, n
      seed_arr(i) = seed + 37 * i
    end do
    call random_seed(put=seed_arr)

    allocate(deg(V), nbr(V, max_deg), tmp(2, E_target))
    deg = 0
    nbr = 0
    E = 0
    attempts = 0
    max_attempts = 1000 * max(E_target, 1)

    do while (E < E_target .and. attempts < max_attempts)
      attempts = attempts + 1
      call random_number(r)
      u = min(V, int(r(1) * V) + 1)
      w = min(V, int(r(2) * V) + 1)
      if (u == w) cycle
      if (deg(u) >= max_deg .or. deg(w) >= max_deg) cycle
      if (any(nbr(u, 1:deg(u)) == w)) cycle        ! 多重辺を避ける

      deg(u) = deg(u) + 1
      nbr(u, deg(u)) = w
      deg(w) = deg(w) + 1
      nbr(w, deg(w)) = u
      E = E + 1
      tmp(1, E) = u
      tmp(2, E) = w
    end do

    if (E < E_target) print '(a,i0,a,i0)', 'Warning: could only create edges: requested=', E_target, ' created=', E

    allocate(edge_list(2, E))
    edge_list = tmp(:, 1:E)
  end subroutine make_random_network

end module random_network_mod