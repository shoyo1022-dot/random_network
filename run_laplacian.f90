!===============================================================================
! run_laplacian.f90
!   エッジリストファイルを読み込み、グラフラプラシアン行列と全固有値
!   (および任意で固有ベクトル / Fiedler ベクトル) を計算・出力するプログラム
!
!   コンパイル:
!     gfortran -O2 adjacency_list_mod.f90 laplacian_mod.f90 run_laplacian.f90 -o run_laplacian.exe -llapack -lblas
!     (高速版: -lopenblas)
!
!   実行例:
!     .\run_laplacian.exe edge_list.txt
!     .\run_laplacian.exe edge_list_2D.txt --out eigenvalues_2D.txt
!     .\run_laplacian.exe edge_list.txt --normalized
!     .\run_laplacian.exe edge_list.txt --fiedler-out fiedler.txt
!===============================================================================
program run_laplacian
  use iso_fortran_env,    only: int64, real64
  use adjacency_list_mod, only: read_edge_list
  use laplacian_mod,      only: build_laplacian_matrix, compute_laplacian_eigen, &
                                write_laplacian, write_eigenvalues, write_eigenvector
  implicit none

  real(real64), parameter :: ZERO_TOL = 1.0e-10_real64

  character(len=256) :: in_file, out_file, lap_file, fiedler_file, arg, val
  integer :: nargs, i, ios, V, V_req, E, k, n_zero, fiedler_idx, n_show
  integer(int64) :: t0, t1, t2, clk_rate
  integer, allocatable :: edge_list(:, :)
  real(real64), allocatable :: L(:, :), eigvals(:), eigvecs(:, :), resid(:)
  real(real64) :: trace_L, sum_eigs, max_resid, lambda2, t_build, t_eig
  logical :: use_norm, calc_vecs, in_given

  in_file      = 'edge_list.txt'
  out_file     = 'eigenvalues.txt'
  lap_file     = 'laplacian.txt'
  fiedler_file = ''
  V_req        = -1
  use_norm     = .false.
  calc_vecs    = .false.
  in_given     = .false.

  nargs = command_argument_count()
  i = 1
  do while (i <= nargs)
    call get_command_argument(i, arg)
    select case (trim(arg))
    case ('-h', '--help', 'help')
      call print_usage()
      stop
    case ('--in')
      call require_arg(i, nargs, '--in', in_file)
      in_given = .true.
    case ('--V')
      call require_arg(i, nargs, '--V', val)
      read(val, *, iostat=ios) V_req
      if (ios /= 0 .or. V_req < 1) stop 'Error: invalid value for --V'
    case ('--normalized')
      use_norm = .true.
    case ('--eigvecs')
      calc_vecs = .true.
    case ('--out')
      call require_arg(i, nargs, '--out', out_file)
    case ('--lap-out')
      call require_arg(i, nargs, '--lap-out', lap_file)
    case ('--fiedler-out')
      call require_arg(i, nargs, '--fiedler-out', fiedler_file)
      calc_vecs = .true.
    case default
      if (arg(1:1) /= '-' .and. .not. in_given) then
        in_file = trim(arg)
        in_given = .true.
      else
        write(*, '(a,a)') 'Unknown option: ', trim(arg)
        call print_usage()
        stop 1
      end if
    end select
    i = i + 1
  end do

  call read_edge_list(trim(in_file), V, E, edge_list)
  if (V_req > V) V = V_req
  if (V < 1) stop 'Error: empty graph (V < 1)'

  call system_clock(count_rate=clk_rate)
  call system_clock(count=t0)
  call build_laplacian_matrix(V, E, edge_list, L, normalized=use_norm)
  call system_clock(count=t1)

  if (calc_vecs) then
    call compute_laplacian_eigen(L, eigvals, eigvecs=eigvecs)
  else
    call compute_laplacian_eigen(L, eigvals)
  end if
  call system_clock(count=t2)

  t_build = real(t1 - t0, real64) / real(clk_rate, real64)
  t_eig   = real(t2 - t1, real64) / real(clk_rate, real64)

  trace_L = 0.0_real64
  do k = 1, V
    trace_L = trace_L + L(k, k)
  end do
  sum_eigs = sum(eigvals)

  n_zero = 0
  fiedler_idx = 0
  lambda2 = 0.0_real64
  do k = V, 1, -1
    if (abs(eigvals(k)) < ZERO_TOL) then
      n_zero = n_zero + 1
    else if (fiedler_idx == 0) then
      fiedler_idx = k
      lambda2 = eigvals(k)
    end if
  end do

  write(*, '(a,a)') 'input edge list: ', trim(in_file)
  if (use_norm) then
    write(*, '(a,i0,a,i0,a)') 'V=', V, '  E=', E, '  laplacian=normalized (I - D^-1/2 A D^-1/2)'
  else
    write(*, '(a,i0,a,i0,a)') 'V=', V, '  E=', E, '  laplacian=combinatorial (D - A)'
  end if
  write(*, '(a,i0,a,es12.4)') 'zero eigenvalues (components)=', n_zero, &
    '  trace_err=|sum(lambda)-Tr(L)|=', abs(sum_eigs - trace_L)
  if (fiedler_idx > 0) then
    write(*, '(a,f0.8,a,f0.8)') 'lambda_max=', eigvals(1), &
      '  lambda_min_nonzero (lambda2)=', lambda2
  else
    write(*, '(a,f0.8)') 'all eigenvalues are zero. lambda_max=', eigvals(1)
  end if

  if (calc_vecs .and. fiedler_idx > 0) then
    allocate(resid(V))
    resid = matmul(L, eigvecs(:, fiedler_idx)) - lambda2 * eigvecs(:, fiedler_idx)
    max_resid = maxval(abs(resid))
    write(*, '(a,i0,a,es12.4)') 'eigenvector check (mode ', fiedler_idx, '): max|L*v - lambda*v|=', max_resid
    deallocate(resid)
  end if

  write(*, '(a,f0.4,a,f0.4,a)') 'time: build_L=', t_build, ' s,  eigen=', t_eig, ' s'

  n_show = min(V, 10)
  write(*, '(a,i0,a)') '--- largest ', n_show, ' eigenvalues ---'
  do k = 1, n_show
    write(*, '(a,i4,a,f14.8)') '  mode ', k, ' : ', eigvals(k)
  end do

  if (V > n_show) then
    write(*, '(a)') '--- smallest 5 eigenvalues ---'
    do k = max(n_show + 1, V - 4), V
      write(*, '(a,i4,a,f14.8)') '  mode ', k, ' : ', eigvals(k)
    end do
  end if

  if (trim(lap_file) /= 'none' .and. trim(lap_file) /= '-') then
    call write_laplacian(trim(lap_file), L)
    write(*, '(a,a)') 'saved laplacian: ', trim(lap_file)
  end if

  if (trim(out_file) /= 'none' .and. trim(out_file) /= '-') then
    call write_eigenvalues(trim(out_file), eigvals)
    write(*, '(a,a)') 'saved eigenvalues: ', trim(out_file)
  end if

  if (len_trim(fiedler_file) > 0 .and. fiedler_idx > 0) then
    call write_eigenvector(trim(fiedler_file), eigvecs(:, fiedler_idx))
    write(*, '(a,a,a,i0,a)') 'saved Fiedler vector: ', trim(fiedler_file), &
      ' (mode ', fiedler_idx, ')'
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
    write(*, '(a)') '  run_laplacian [edge_file] [options]'
    write(*, '(a)') ''
    write(*, '(a)') 'Options:'
    write(*, '(a)') '  --in <file>           Input edge list file (default: edge_list.txt)'
    write(*, '(a)') '  --V <int>             Number of vertices (optional, useful if isolated vertices exist)'
    write(*, '(a)') '  --normalized          Use symmetric normalized Laplacian I - D^(-1/2) A D^(-1/2)'
    write(*, '(a)') '  --eigvecs             Also compute eigenvectors (for residual check / Fiedler vector)'
    write(*, '(a)') '  --lap-out <file|none> Save Laplacian matrix to file (default: laplacian.txt)'
    write(*, '(a)') '  --out <file|none>     Save eigenvalues to file (default: eigenvalues.txt)'
    write(*, '(a)') '  --fiedler-out <file>  Save smallest non-zero eigenvector (Fiedler vector) to file'
  end subroutine print_usage

end program run_laplacian
