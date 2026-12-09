!! Standalone Zero-Matrix-Storage Bielak DRM Physics Module for SEM3D V2.
!! Activates automatically when a `drm.input` file exists in the SEM3D workdir.
!! 100% OpenACC GPU-resident (identical physics to Stage 15.1 Gate 15.1a/b),
!! completely independent of coupling matrices C_B or CArl V1 carl.F90.
module carl_drm_v2
  use iso_fortran_env, only : real64
  use constants, only : fpp, DM_SOLID_CG, cMu, cLambda
  use sdomain, only : domain
  use dom_solid, only : domain_solid
  use scomm, only : comm_give_data, comm_take_data, exchange_sem_var
  use sem_mpi
  implicit none
#include "index.h"
  private
  public :: drm_v2_init, drm_v2_active, drm_v2_add_forces, drm_v2_finalize

  logical, save :: d_active = .false.
  integer, save :: d_mode2d = 0
  integer, save :: d_nt = 0, d_ndrm = 0
  real(real64), save :: d_box(5) = 0.0_real64
  real(real64), save :: d_zsurf = 0.0_real64, d_vp = 0.0_real64, d_vs = 0.0_real64, d_tshift = 0.0_real64
  real(real64), save :: d_t0_tab = 0.0_real64, d_dt_tab = 0.0_real64
  real(real64), allocatable, save :: d_xyz(:,:)         ! (0:2, 0:nn-1)
  real(real64), allocatable, save :: d_u(:,:), d_v(:,:), d_a(:,:) ! (0:2, nt)
  integer, allocatable, save :: d_lnum(:)               ! (ndrm)
  integer, allocatable, save :: d_is_b(:,:,:,:)         ! (0:ngll-1,0:ngll-1,0:ngll-1,ndrm)

contains

  logical function drm_v2_active()
    drm_v2_active = d_active
  end function drm_v2_active

  subroutine drm_v2_die(Td, msg)
    type(domain), intent(in) :: Td
    character(len=*), intent(in) :: msg
    integer :: ierr
    if (Td%rank == 0) write(*,'(2a)') "[carl-DRM-v2] ERROR: ", trim(msg)
    call MPI_Abort(Td%communicateur, 42, ierr)
  end subroutine drm_v2_die

  subroutine drm_v2_init(Td)
    type(domain), intent(inout) :: Td
    logical :: ex, hit_b
    integer :: u, ios, p, nt, i, j, k, n, nn, ne, ngll, bnum, ee, idx, ie, ierr
    integer :: loc_cnt(3), glob_cnt(3)
    character(len=512) :: line, key, val, drm_mode, drm_file
    real(real64) :: vals(10), xc, yc, zc, inv_n3, rb_err, rb_max
    real(real64) :: u_rb(0:8,0:8,0:8,0:2), ku_rb(0:8,0:8,0:8,0:2)
    logical, allocatable :: elem_int(:), node_int(:), node_ext(:), is_b(:)

    d_active = .false.
    inquire(file="drm.input", exist=ex)
    if (.not. ex) return

    drm_mode = "none"; drm_file = ""; d_mode2d = 0
    open(newunit=u, file="drm.input", status="old", action="read", iostat=ios)
    if (ios /= 0) call drm_v2_die(Td, "cannot open drm.input")
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      p = index(line, "#"); if (p > 0) line = line(1:p-1)
      line = adjustl(line); if (len_trim(line) == 0) cycle
      p = index(line, " "); if (p <= 1) cycle
      key = trim(line(1:p-1)); val = trim(adjustl(line(p:)))
      select case (trim(key))
      case ("drm_mode"); drm_mode = trim(val)
      case ("drm_file"); drm_file = trim(val)
      case ("drm_box");  read(val, *) d_box(1:5)
      case ("drm_phys"); read(val, *) d_zsurf, d_vp, d_vs, d_tshift
      case ("drm_2d")
        if (trim(val) == "none") then; d_mode2d = 0
        else if (trim(val) == "sh") then; d_mode2d = 1
        else if (trim(val) == "psv") then; d_mode2d = 2
        else; call drm_v2_die(Td, "unknown drm_2d: "//trim(val)); end if
      end select
    end do
    close(u)

    if (trim(drm_mode) == "none") return
    if (trim(drm_mode) /= "plane1d") call drm_v2_die(Td, "unsupported drm_mode: "//trim(drm_mode))
    if (len_trim(drm_file) == 0) call drm_v2_die(Td, "drm_file missing in drm.input")

    ngll = Td%sdom%ngll
    nn   = Td%sdom%nglltot
    ne   = Td%n_elem
    if (ngll > 9) call drm_v2_die(Td, "DRM supports ngll <= 9")

    ! 1. Read 10-column free-surface table (t ux uy uz vx vy vz ax ay az)
    open(newunit=u, file=trim(drm_file), status="old", action="read", iostat=ios)
    if (ios /= 0) call drm_v2_die(Td, "cannot open drm_file: "//trim(drm_file))
    nt = 0
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
      nt = nt + 1
    end do
    if (nt < 2) call drm_v2_die(Td, "drm_file has fewer than 2 samples")
    d_nt = nt
    allocate(d_u(0:2, nt), d_v(0:2, nt), d_a(0:2, nt))
    rewind(u)
    i = 0
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
      read(line, *) vals
      i = i + 1
      if (i == 1) d_t0_tab = vals(1)
      if (i == 2) d_dt_tab = vals(1) - d_t0_tab
      d_u(:, i) = vals(2:4); d_v(:, i) = vals(5:7); d_a(:, i) = vals(8:10)
    end do
    close(u)
    if (d_dt_tab <= 0.0_real64) call drm_v2_die(Td, "non-positive dt in drm_file")

    ! 2. Build solid GLL coordinates (0:2, 0:nn-1)
    allocate(d_xyz(0:2, 0:max(nn-1, 0)))
    d_xyz = 0.0_real64
    if (nn > 0) then
      do n = 0, ne - 1
        if (Td%specel(n)%domain /= DM_SOLID_CG) cycle
        bnum = Td%specel(n)%lnum / VCHUNK
        ee   = mod(Td%specel(n)%lnum, VCHUNK)
        do k = 0, ngll - 1
          do j = 0, ngll - 1
            do i = 0, ngll - 1
              idx = Td%sdom%Idom_(i, j, k, bnum, ee)
              if (idx < nn) then
                d_xyz(0:2, idx) = real(Td%GlobCoord(0:2, Td%specel(n)%Iglobnum(i, j, k)), real64)
              end if
            end do
          end do
        end do
      end do
    end if

    ! 3. Topological interior / exterior / Gamma_b partition (GPU/CPU safe MPI sync)
    allocate(elem_int(0:max(ne-1,0)), node_int(0:max(nn-1,0)), node_ext(0:max(nn-1,0)), is_b(0:max(nn-1,0)))
    elem_int = .false.; node_int = .false.; node_ext = .false.; is_b = .false.
    inv_n3 = 1.0_real64 / real(ngll * ngll * ngll, real64)

    do n = 0, ne - 1
      if (Td%specel(n)%domain /= DM_SOLID_CG) cycle
      bnum = Td%specel(n)%lnum / VCHUNK
      ee   = mod(Td%specel(n)%lnum, VCHUNK)
      xc = 0.0_real64; yc = 0.0_real64; zc = 0.0_real64
      do k = 0, ngll - 1
        do j = 0, ngll - 1
          do i = 0, ngll - 1
            idx = Td%sdom%Idom_(i, j, k, bnum, ee)
            xc = xc + d_xyz(0, idx); yc = yc + d_xyz(1, idx); zc = zc + d_xyz(2, idx)
          end do
        end do
      end do
      xc = xc * inv_n3; yc = yc * inv_n3; zc = zc * inv_n3
      if (xc > d_box(1) .and. xc < d_box(2) .and. &
          yc > d_box(3) .and. yc < d_box(4) .and. zc > d_box(5)) elem_int(n) = .true.
      do k = 0, ngll - 1
        do j = 0, ngll - 1
          do i = 0, ngll - 1
            idx = Td%sdom%Idom_(i, j, k, bnum, ee)
            if (idx < nn) then
              if (elem_int(n)) then; node_int(idx) = .true.; else; node_ext(idx) = .true.; end if
            end if
          end do
        end do
      end do
    end do

    ! Synchronize node_int/node_ext across MPI ranks via solid-only scomm!
    if (nn > 0) then
      Td%sdom%champs(1)%Veloc = 0.0_fpp
      do idx = 0, nn - 1
        if (node_int(idx)) Td%sdom%champs(1)%Veloc(idx, 0) = 1.0_fpp
        if (node_ext(idx)) Td%sdom%champs(1)%Veloc(idx, 1) = 1.0_fpp
      end do
      !$acc update device(Td%sdom%champs(1)%Veloc)
    end if
    call drm_v2_comm_solid(Td, Td%sdom%champs(1)%Veloc)
    if (nn > 0) then
      !$acc wait(1)
      !$acc update host(Td%sdom%champs(1)%Veloc)
      do idx = 0, nn - 1
        if (Td%sdom%champs(1)%Veloc(idx, 0) > 0.5_fpp) node_int(idx) = .true.
        if (Td%sdom%champs(1)%Veloc(idx, 1) > 0.5_fpp) node_ext(idx) = .true.
        is_b(idx) = (node_int(idx) .and. node_ext(idx))
      end do
      !$acc parallel loop async(1) present(Td, Td%sdom, Td%sdom%champs, Td%sdom%champs(1), Td%sdom%champs(1)%Veloc)
      do idx = 0, nn
        Td%sdom%champs(1)%Veloc(idx, 0) = 0.0_fpp
        Td%sdom%champs(1)%Veloc(idx, 1) = 0.0_fpp
        Td%sdom%champs(1)%Veloc(idx, 2) = 0.0_fpp
      end do
      !$acc wait(1)
    end if

    ! 4. Collect local DRM-layer elements (exterior elements touching Gamma_b)
    d_ndrm = 0
    do n = 0, ne - 1
      if (Td%specel(n)%domain /= DM_SOLID_CG .or. elem_int(n)) cycle
      bnum = Td%specel(n)%lnum / VCHUNK; ee = mod(Td%specel(n)%lnum, VCHUNK)
      hit_b = .false.
      chk1: do k = 0, ngll - 1
        do j = 0, ngll - 1
          do i = 0, ngll - 1
            idx = Td%sdom%Idom_(i, j, k, bnum, ee)
            if (idx < nn .and. is_b(idx)) then; hit_b = .true.; exit chk1; end if
          end do
        end do
      end do chk1
      if (hit_b) d_ndrm = d_ndrm + 1
    end do

    allocate(d_lnum(max(d_ndrm, 1)))
    allocate(d_is_b(0:ngll-1, 0:ngll-1, 0:ngll-1, max(d_ndrm, 1)))
    d_lnum = 0; d_is_b = 0

    ie = 0
    do n = 0, ne - 1
      if (Td%specel(n)%domain /= DM_SOLID_CG .or. elem_int(n)) cycle
      bnum = Td%specel(n)%lnum / VCHUNK; ee = mod(Td%specel(n)%lnum, VCHUNK)
      hit_b = .false.
      chk2: do k = 0, ngll - 1
        do j = 0, ngll - 1
          do i = 0, ngll - 1
            idx = Td%sdom%Idom_(i, j, k, bnum, ee)
            if (idx < nn .and. is_b(idx)) then; hit_b = .true.; exit chk2; end if
          end do
        end do
      end do chk2
      if (.not. hit_b) cycle
      ie = ie + 1
      d_lnum(ie) = Td%specel(n)%lnum
      do k = 0, ngll - 1
        do j = 0, ngll - 1
          do i = 0, ngll - 1
            idx = Td%sdom%Idom_(i, j, k, bnum, ee)
            if (idx < nn .and. is_b(idx)) d_is_b(i, j, k, ie) = 1
          end do
        end do
      end do
    end do

    ! 5. Rigid-body self-test K^(e) u_rb == 0
    rb_err = 0.0_real64
    if (d_ndrm > 0) then
      bnum = d_lnum(1) / VCHUNK; ee = mod(d_lnum(1), VCHUNK)
      u_rb = 0.0_real64
      u_rb(0:ngll-1, 0:ngll-1, 0:ngll-1, 0) = 1.0_real64
      u_rb(0:ngll-1, 0:ngll-1, 0:ngll-1, 1) = 2.0_real64
      u_rb(0:ngll-1, 0:ngll-1, 0:ngll-1, 2) = 3.0_real64
      call drm_v2_elem_Ku(Td%sdom, ngll, bnum, ee, u_rb, ku_rb)
      rb_err = maxval(abs(ku_rb(0:ngll-1, 0:ngll-1, 0:ngll-1, :))) / &
               max(real(Td%sdom%props(ee, 0, 0, 0, cMu, bnum), real64), 1.0_real64)
    end if
    call MPI_Allreduce(rb_err, rb_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, Td%communicateur, ierr)

    loc_cnt = (/ count(elem_int), d_ndrm, count(is_b) /)
    call MPI_Allreduce(loc_cnt, glob_cnt, 3, MPI_INTEGER, MPI_SUM, Td%communicateur, ierr)
    if (Td%rank == 0) then
      write(*,'(a,a,a,i0,a,i0,a,i0,a,i0,a,es10.2,a,i0)') &
        "[carl-DRM-v2] mode=", trim(drm_mode), ", 2d=", d_mode2d, &
        ", int_elems=", glob_cnt(1), ", drm_elems=", glob_cnt(2), &
        ", Gamma_b_rnodes=", glob_cnt(3), ", RB_check=", rb_max, ", nt=", d_nt
    end if
    if (glob_cnt(2) == 0) call drm_v2_die(Td, "DRM found 0 layer elements (check drm_box)")
    if (rb_max > 1e-10_real64) call drm_v2_die(Td, "DRM rigid-body check failed")

    ! Upload DRM tables to GPU (no-op on CPU)
    !$acc enter data copyin(d_xyz, d_lnum, d_is_b, d_u, d_v, d_a)
    d_active = .true.
    deallocate(elem_int, node_int, node_ext, is_b)
  end subroutine drm_v2_init

  pure real(real64) function drm_v2_interp_u(comp, tau, nt, t0_tab, dt_tab, du, dv, da) result(uval)
    !$acc routine seq
    integer, intent(in) :: comp, nt
    real(real64), intent(in) :: tau, t0_tab, dt_tab
    real(real64), intent(in) :: du(0:2, nt), dv(0:2, nt), da(0:2, nt)
    integer :: i0
    real(real64) :: h, s, s2, s3, s4, s5, h00, h10, h20, h01, h11, h21
    if (tau <= t0_tab) then; uval = 0.0_real64; return; end if
    h = dt_tab
    i0 = int((tau - t0_tab) / h) + 1
    if (i0 >= nt) then; uval = du(comp, nt); return; end if
    if (i0 < 1) i0 = 1
    s = (tau - (t0_tab + real(i0 - 1, real64) * h)) / h
    s2 = s * s; s3 = s2 * s; s4 = s3 * s; s5 = s4 * s
    h00 = 1.0_real64 - 10.0_real64 * s3 + 15.0_real64 * s4 - 6.0_real64 * s5
    h10 = s - 6.0_real64 * s3 + 8.0_real64 * s4 - 3.0_real64 * s5
    h20 = 0.5_real64 * s2 - 1.5_real64 * s3 + 1.5_real64 * s4 - 0.5_real64 * s5
    h01 = 10.0_real64 * s3 - 15.0_real64 * s4 + 6.0_real64 * s5
    h11 = -4.0_real64 * s3 + 7.0_real64 * s4 - 3.0_real64 * s5
    h21 = 0.5_real64 * s3 - s4 + 0.5_real64 * s5
    uval = h00 * du(comp, i0) + h10 * (h * dv(comp, i0)) + h20 * (h * h * da(comp, i0)) &
         + h01 * du(comp, i0 + 1) + h11 * (h * dv(comp, i0 + 1)) + h21 * (h * h * da(comp, i0 + 1))
  end function drm_v2_interp_u

  pure subroutine drm_v2_eval_u0(z, t, zsurf, vp, vs, tshift, mode2d, nt, t0_tab, dt_tab, du, dv, da, u0)
    !$acc routine seq
    real(real64), intent(in) :: z, t, zsurf, vp, vs, tshift, t0_tab, dt_tab
    integer, intent(in) :: mode2d, nt
    real(real64), intent(in) :: du(0:2, nt), dv(0:2, nt), da(0:2, nt)
    real(real64), intent(out) :: u0(0:2)
    real(real64) :: dz, ts, tp
    dz = zsurf - z; ts = dz / vs; tp = dz / vp
    if (mode2d == 2) then
      u0(0) = 0.0_real64
    else
      u0(0) = 0.5_real64 * (drm_v2_interp_u(0, t - tshift + ts, nt, t0_tab, dt_tab, du, dv, da) + &
                            drm_v2_interp_u(0, t - tshift - ts, nt, t0_tab, dt_tab, du, dv, da))
    end if
    if (mode2d == 1) then
      u0(1) = 0.0_real64; u0(2) = 0.0_real64
    else
      u0(1) = 0.5_real64 * (drm_v2_interp_u(1, t - tshift + ts, nt, t0_tab, dt_tab, du, dv, da) + &
                            drm_v2_interp_u(1, t - tshift - ts, nt, t0_tab, dt_tab, du, dv, da))
      u0(2) = 0.5_real64 * (drm_v2_interp_u(2, t - tshift + tp, nt, t0_tab, dt_tab, du, dv, da) + &
                            drm_v2_interp_u(2, t - tshift - tp, nt, t0_tab, dt_tab, du, dv, da))
    end if
  end subroutine drm_v2_eval_u0

  subroutine drm_v2_elem_Ku(dom, ngll, bnum, ee, u_loc, Ku)
    !$acc routine seq
    type(domain_solid), intent(in) :: dom
    integer, intent(in) :: ngll, bnum, ee
    real(real64), intent(in) :: u_loc(0:8, 0:8, 0:8, 0:2)
    real(real64), intent(out) :: Ku(0:8, 0:8, 0:8, 0:2)
    integer :: i, j, k, l
    real(real64) :: dux_xi, dux_et, dux_ze, duy_xi, duy_et, duy_ze, duz_xi, duz_et, duz_ze
    real(real64) :: j00, j01, j02, j10, j11, j12, j20, j21, j22
    real(real64) :: dxx, dxy, dxz, dyx, dyy, dyz, dzx, dzy, dzz
    real(real64) :: xmu, xla, xla2mu, sxx, sxy, sxz, syy, syz, szz
    real(real64) :: wjac, xt1, xt2, xt3, xt5, xt6, xt7, xt8, xt9, xt10, hp

    do k = 0, ngll - 1
      do j = 0, ngll - 1
        do i = 0, ngll - 1
          Ku(i, j, k, 0:2) = 0.0_real64
        end do
      end do
    end do

    do k = 0, ngll - 1
      do j = 0, ngll - 1
        do i = 0, ngll - 1
          dux_xi = 0.0_real64; dux_et = 0.0_real64; dux_ze = 0.0_real64
          duy_xi = 0.0_real64; duy_et = 0.0_real64; duy_ze = 0.0_real64
          duz_xi = 0.0_real64; duz_et = 0.0_real64; duz_ze = 0.0_real64
          do l = 0, ngll - 1
            hp = real(dom%hprime(l, i), real64)
            dux_xi = dux_xi + u_loc(l, j, k, 0) * hp
            duy_xi = duy_xi + u_loc(l, j, k, 1) * hp
            duz_xi = duz_xi + u_loc(l, j, k, 2) * hp
            hp = real(dom%hprime(l, j), real64)
            dux_et = dux_et + u_loc(i, l, k, 0) * hp
            duy_et = duy_et + u_loc(i, l, k, 1) * hp
            duz_et = duz_et + u_loc(i, l, k, 2) * hp
            hp = real(dom%hprime(l, k), real64)
            dux_ze = dux_ze + u_loc(i, j, l, 0) * hp
            duy_ze = duy_ze + u_loc(i, j, l, 1) * hp
            duz_ze = duz_ze + u_loc(i, j, l, 2) * hp
          end do

          j00 = real(dom%InvGrad_(0, 0, i, j, k, bnum, ee), real64)
          j01 = real(dom%InvGrad_(0, 1, i, j, k, bnum, ee), real64)
          j02 = real(dom%InvGrad_(0, 2, i, j, k, bnum, ee), real64)
          j10 = real(dom%InvGrad_(1, 0, i, j, k, bnum, ee), real64)
          j11 = real(dom%InvGrad_(1, 1, i, j, k, bnum, ee), real64)
          j12 = real(dom%InvGrad_(1, 2, i, j, k, bnum, ee), real64)
          j20 = real(dom%InvGrad_(2, 0, i, j, k, bnum, ee), real64)
          j21 = real(dom%InvGrad_(2, 1, i, j, k, bnum, ee), real64)
          j22 = real(dom%InvGrad_(2, 2, i, j, k, bnum, ee), real64)

          dxx = dux_xi * j00 + dux_et * j01 + dux_ze * j02
          dxy = dux_xi * j10 + dux_et * j11 + dux_ze * j12
          dxz = dux_xi * j20 + dux_et * j21 + dux_ze * j22
          dyx = duy_xi * j00 + duy_et * j01 + duy_ze * j02
          dyy = duy_xi * j10 + duy_et * j11 + duy_ze * j12
          dyz = duy_xi * j20 + duy_et * j21 + duy_ze * j22
          dzx = duz_xi * j00 + duz_et * j01 + duz_ze * j02
          dzy = duz_xi * j10 + duz_et * j11 + duz_ze * j12
          dzz = duz_xi * j20 + duz_et * j21 + duz_ze * j22

          xmu = real(dom%props(ee, i, j, k, cMu, bnum), real64)
          xla = real(dom%props(ee, i, j, k, cLambda, bnum), real64)
          xla2mu = xla + 2.0_real64 * xmu
          sxx = xla2mu * dxx + xla * (dyy + dzz)
          sxy = xmu * (dxy + dyx); sxz = xmu * (dxz + dzx)
          syy = xla2mu * dyy + xla * (dxx + dzz)
          syz = xmu * (dyz + dzy)
          szz = xla2mu * dzz + xla * (dxx + dyy)

          wjac = real(dom%Jacob_(i, j, k, bnum, ee), real64) * &
                 real(dom%GLLw(i), real64) * real(dom%GLLw(j), real64) * real(dom%GLLw(k), real64)
          xt1  = (sxx * j00 + sxy * j10 + sxz * j20) * wjac
          xt2  = (sxx * j01 + sxy * j11 + sxz * j21) * wjac
          xt3  = (sxx * j02 + sxy * j12 + sxz * j22) * wjac
          xt5  = (syy * j10 + sxy * j00 + syz * j20) * wjac
          xt6  = (syy * j11 + sxy * j01 + syz * j21) * wjac
          xt7  = (syy * j12 + sxy * j02 + syz * j22) * wjac
          xt8  = (szz * j20 + sxz * j00 + syz * j10) * wjac
          xt9  = (szz * j21 + sxz * j01 + syz * j11) * wjac
          xt10 = (szz * j22 + sxz * j02 + syz * j12) * wjac

          do l = 0, ngll - 1
            hp = real(dom%hprime(l, i), real64)
            Ku(l, j, k, 0) = Ku(l, j, k, 0) + hp * xt1
            Ku(l, j, k, 1) = Ku(l, j, k, 1) + hp * xt5
            Ku(l, j, k, 2) = Ku(l, j, k, 2) + hp * xt8
            hp = real(dom%hprime(l, j), real64)
            Ku(i, l, k, 0) = Ku(i, l, k, 0) + hp * xt2
            Ku(i, l, k, 1) = Ku(i, l, k, 1) + hp * xt6
            Ku(i, l, k, 2) = Ku(i, l, k, 2) + hp * xt9
            hp = real(dom%hprime(l, k), real64)
            Ku(i, j, l, 0) = Ku(i, j, l, 0) + hp * xt3
            Ku(i, j, l, 1) = Ku(i, j, l, 1) + hp * xt7
            Ku(i, j, l, 2) = Ku(i, j, l, 2) + hp * xt10
          end do
        end do
      end do
    end do
  end subroutine drm_v2_elem_Ku

  subroutine drm_v2_add_forces(Td, t_cur)
    type(domain), intent(inout) :: Td
    real(real64), intent(in) :: t_cur
    integer :: ie, ngll, ndrm, lnum, bnum, ee, i, j, k, idx, mode2d, nt
    real(real64) :: zsurf, vp, vs, tshift, t0_tab, dt_tab
    real(real64) :: u0(0:2)
    real(real64) :: u_ext(0:8, 0:8, 0:8, 0:2), u_bnd(0:8, 0:8, 0:8, 0:2)
    real(real64) :: ku_ext(0:8, 0:8, 0:8, 0:2), ku_bnd(0:8, 0:8, 0:8, 0:2)
    if (.not. d_active .or. d_ndrm <= 0) return
    ngll = Td%sdom%ngll; ndrm = d_ndrm; mode2d = d_mode2d; nt = d_nt
    zsurf = d_zsurf; vp = d_vp; vs = d_vs; tshift = d_tshift
    t0_tab = d_t0_tab; dt_tab = d_dt_tab
    !$acc parallel loop async(1) present(Td, Td%sdom, Td%sdom%champs, &
    !$acc& Td%sdom%champs(1), Td%sdom%champs(1)%Veloc, Td%sdom%m_Idom, &
    !$acc& Td%sdom%m_InvGrad, Td%sdom%m_Jacob, Td%sdom%GLLw, Td%sdom%hprime, &
    !$acc& Td%sdom%props, d_xyz, d_lnum, d_is_b, d_u, d_v, d_a) &
    !$acc& private(lnum, bnum, ee, i, j, k, idx, u0, u_ext, u_bnd, ku_ext, ku_bnd)
    do ie = 1, ndrm
      lnum = d_lnum(ie)
      bnum = lnum / VCHUNK; ee = mod(lnum, VCHUNK)
      do k = 0, ngll - 1
        do j = 0, ngll - 1
          do i = 0, ngll - 1
            idx = Td%sdom%Idom_(i, j, k, bnum, ee)
            call drm_v2_eval_u0(d_xyz(2, idx), t_cur, zsurf, vp, vs, tshift, &
                                mode2d, nt, t0_tab, dt_tab, d_u, d_v, d_a, u0)
            if (d_is_b(i, j, k, ie) == 1) then
              u_bnd(i, j, k, 0:2) = u0(0:2); u_ext(i, j, k, 0:2) = 0.0_real64
            else
              u_bnd(i, j, k, 0:2) = 0.0_real64; u_ext(i, j, k, 0:2) = u0(0:2)
            end if
          end do
        end do
      end do
      call drm_v2_elem_Ku(Td%sdom, ngll, bnum, ee, u_ext, ku_ext)
      call drm_v2_elem_Ku(Td%sdom, ngll, bnum, ee, u_bnd, ku_bnd)
      do k = 0, ngll - 1
        do j = 0, ngll - 1
          do i = 0, ngll - 1
            idx = Td%sdom%Idom_(i, j, k, bnum, ee)
            if (d_is_b(i, j, k, ie) == 1) then
              !$acc atomic update
              Td%sdom%champs(1)%Veloc(idx, 0) = Td%sdom%champs(1)%Veloc(idx, 0) - real(ku_ext(i, j, k, 0), fpp)
              !$acc atomic update
              Td%sdom%champs(1)%Veloc(idx, 1) = Td%sdom%champs(1)%Veloc(idx, 1) - real(ku_ext(i, j, k, 1), fpp)
              !$acc atomic update
              Td%sdom%champs(1)%Veloc(idx, 2) = Td%sdom%champs(1)%Veloc(idx, 2) - real(ku_ext(i, j, k, 2), fpp)
            else
              !$acc atomic update
              Td%sdom%champs(1)%Veloc(idx, 0) = Td%sdom%champs(1)%Veloc(idx, 0) + real(ku_bnd(i, j, k, 0), fpp)
              !$acc atomic update
              Td%sdom%champs(1)%Veloc(idx, 1) = Td%sdom%champs(1)%Veloc(idx, 1) + real(ku_bnd(i, j, k, 1), fpp)
              !$acc atomic update
              Td%sdom%champs(1)%Veloc(idx, 2) = Td%sdom%champs(1)%Veloc(idx, 2) + real(ku_bnd(i, j, k, 2), fpp)
            end if
          end do
        end do
      end do
    end do
  end subroutine drm_v2_add_forces

  subroutine drm_v2_comm_solid(Td, fld)
    type(domain), intent(inout) :: Td
    real(fpp), intent(inout) :: fld(0:, 0:)
    integer :: n, k
    if (Td%Comm_data%ncomm <= 0) return
    do n = 0, Td%Comm_data%ncomm - 1
      k = 0
      if (Td%Comm_data%Data(n)%nsol > 0) then
        call comm_give_data(Td%Comm_data%Data(n)%Give, Td%Comm_data%Data(n)%IGiveS, fld, k)
      end if
    end do
    call exchange_sem_var(Td, 105, Td%Comm_data)
    do n = 0, Td%Comm_data%ncomm - 1
      k = 0
      if (Td%Comm_data%Data(n)%nsol > 0) then
        call comm_take_data(Td%Comm_data%Data(n)%Take, Td%Comm_data%Data(n)%IGiveS, fld, k)
      end if
    end do
  end subroutine drm_v2_comm_solid

  subroutine drm_v2_finalize()
    if (.not. d_active) return
    !$acc exit data delete(d_xyz, d_lnum, d_is_b, d_u, d_v, d_a)
    if (allocated(d_xyz)) deallocate(d_xyz)
    if (allocated(d_lnum)) deallocate(d_lnum)
    if (allocated(d_is_b)) deallocate(d_is_b)
    if (allocated(d_u)) deallocate(d_u, d_v, d_a)
    d_active = .false.
  end subroutine drm_v2_finalize

end module carl_drm_v2
