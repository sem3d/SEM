!! CArl coupling mode of SEM3D (Time-PH, Prakash-Hjelmstad) on openacc-stable-carl.
!! Active when the run directory contains "carl.input".
!!
!! OpenACC GPU architecture (OPT_OPENACC=ON, OPT_CPML=OFF, VCHUNK=64):
!!   - All volumetric fields (sdom, spmldom, Comm_data, c_W0, c_W1, c_v, c_fint)
!!     remain 100% GPU-resident across FREE, APPLY, CORRECT, probes & strain monitor.
!!   - Only tiny O(band) staging buffers c_cb_band_v / c_cb_band_f (~45 KB for Gate C)
!!     and 4..6 scalar reductions cross PCIe/Infinity Fabric per macro step.
!!   - Halo APPLY/CORRECT uses SEM3D's native GPU dispatch_forces_int_iso/aniso on
!!     c_W0 -> c_W1 plus a dedicated GPU-resident comm_forces_solid_only (no move_alloc).
!!   - Also compiles and runs cleanly on CPU (OPT_OPENACC=OFF) and with CPML (OPT_CPML=ON).
module mcarl
    use iso_fortran_env, only : int32, int64, real64
#ifdef OPENACC
    use openacc
#endif
    use constants
    use sdomain
    use scomm, only : startup_init_done, comm_give_data, comm_take_data, exchange_sem_var
    use dom_solid
    use dom_solidpml, only : start_domain_solidpml, stop_domain_solidpml
    use dom_fluid, only : start_domain_fluid, stop_domain_fluid
    use dom_fluidpml, only : start_domain_fluidpml, stop_domain_fluidpml
    use sf_coupling, only : start_sf_coupling, stop_sf_coupling
    use champs_solid, only : champssolid
    use mtimestep, only : internal_forces, comm_forces, external_forces, Newmark_Predictor, Newmark_Corrector_S
    use msnapshots, only : write_snapshot_geom, save_field_h5
    use sem_mpi
    implicit none
#include "index.h"
    private
    public :: carl_active, carl_run, carl_set_intercomm

    character(len=*), parameter :: CARL_INPUT = "carl.input"
    integer(int32), parameter :: CB_MAGIC = 20260501_int32
    integer(int32), parameter :: HB_MAGIC = 20260502_int32
    integer, parameter :: CMD_STOP = 0, CMD_FREE = 1, CMD_APPLY = 2, CMD_CORRECT = 3

    ! MPMD inter-communicator (set by main_carl.F90 before calling sem())
    logical :: c_has_inter = .false.
    type(MPI_Comm) :: c_inter_comm

    ! Config
    character(len=32) :: c_mode = "free"
    real(fpp) :: c_dt = 0
    integer :: c_m = 0, c_nmacro = 0, c_every = 1, c_snap_every = 0, c_snap_isort = 1
    character(len=1024) :: c_load = "", c_series = "", c_out = "."
    character(len=1024) :: c_cb_file = "", c_apply_in = "", c_apply_out = ""
    character(len=1024) :: c_probes_file = "", c_probe_out = ""
    integer :: c_probe_c0 = 1, c_probe_c1 = 0
    logical :: c_write_mpmd = .false., c_write_free = .true., c_has_pml = .false.
    logical :: c_strain_mon = .false.
    real(real64) :: c_strain_limit = 0.0_real64, c_cb_checksum = 0.0_real64
    integer :: c_nsolid = 0, c_strain_unit = -1

    ! Compact halo element list for GPU strain monitor
    integer :: c_nhelem = 0
    integer, allocatable :: c_helem_lnum(:)       ! (c_nhelem) solid lnum
    integer, allocatable :: c_helem_is_band(:)    ! (c_nhelem) 1 if band element else 0

    ! External load: local solid indices and nodal values
    integer :: c_nl = 0
    integer, allocatable :: c_lidx(:)
    real(fpp), allocatable :: c_lf(:,:)
    real(fpp), allocatable :: c_ts(:), c_vs(:)

    ! Solid coordinates + O(N log N) sorted coordinate lookup
    real(fpp), allocatable :: c_xyz(:,:)          ! (0:2, 0:nglltot-1)
    integer(int64), allocatable :: c_kgrid(:,:)   ! (3, nglltot)
    integer, allocatable :: c_kord(:)             ! (nglltot), 0-based solid indices
    real(fpp), allocatable :: c_v(:,:)            ! collocated velocity scratch (0:nglltot-1, 0:2)
    real(fpp), allocatable :: c_inv_mult(:)       ! 1 / MPI rank multiplicity (0:nglltot-1)
    real(fpp), allocatable :: c_fint(:,:)         ! un-communicated -K u at j=m (0:nglltot-1, 0:2)

    ! Coupling matrix C_B (local CSC over band nodes present on this rank)
    logical :: c_has_cb = .false.
    integer(int32) :: c_L = 0, c_nband_glob = 0
    integer :: c_nband_loc = 0
    integer, allocatable :: c_cb_lidx(:)          ! (c_nband_loc) -> 0..nglltot-1
    logical, allocatable :: c_cb_owned(:)         ! (c_nband_loc) unique owner for C_B * v
    integer(int64), allocatable :: c_cb_ptr(:)    ! (0:3*c_nband_loc), 0-based into c_cb_row/val
    integer(int32), allocatable :: c_cb_row(:)    ! (loc_nnz), 0-based in 0..c_L-1
    real(real64), allocatable :: c_cb_val(:)      ! (loc_nnz)
    real(real64), allocatable :: c_dinvB_band(:)  ! (0:3*c_nband_glob-1) global 1/M on band cols
    real(real64), allocatable :: c_lam0(:)        ! (0:c_L-1) previous macro-step Lambda^0
    real(fpp), allocatable :: c_cb_band_v(:,:)    ! (max(c_nband_loc,1), 0:2) GPU<->host band v
    real(fpp), allocatable :: c_cb_band_f(:,:)    ! (max(c_nband_loc,1), 0:2) host->GPU band f

    ! Halo field pair (device-resident champssolid, zero move_alloc)
    logical :: c_has_halo = .false.
    type(champssolid) :: c_W0, c_W1
    integer :: c_nhblocks = 0, c_nhnodes = 0
    integer, allocatable :: c_hblocks(:)          ! (c_nhblocks) solid VCHUNK block indices
    integer, allocatable :: c_hnodes(:)           ! (c_nhnodes) 0..nglltot-1

    ! Optional seismograph probes ("probes" file with "x y z" lines)
    integer :: c_nprobes = 0, c_probes_unit = -1
    integer, allocatable :: c_pidx(:)             ! (c_nprobes) -> local solid idx or -1
    integer, allocatable :: c_pown_flag(:)        ! (c_nprobes) 1 if owned by this rank else 0
    real(real64), allocatable :: c_pbuf(:,:)      ! (6, c_nprobes) GPU->host probe staging

    ! Zero-matrix-storage Bielak DRM (Domain Reduction Method) in FREE only (H_B unchanged)
    logical :: c_drm_active = .false.
    character(len=32) :: c_drm_mode = "none"      ! "none" | "plane1d"
    character(len=1024) :: c_drm_file = ""        ! 10-col table: t ux uy uz vx vy vz ax ay az
    integer :: c_drm_2d = 0                       ! 0=3D, 1=2D antiplane SH (vy=vz=0), 2=2D P-SV (vx=0)
    real(real64) :: c_drm_box(5) = (/ -1e30_real64, 1e30_real64, -1e30_real64, 1e30_real64, -1e30_real64 /)
    real(real64) :: c_drm_zsurf = 0.0_real64, c_drm_vp = 0.0_real64, c_drm_vs = 0.0_real64, c_drm_tshift = 0.0_real64
    integer :: c_drm_nt = 0, c_ndrm = 0
    real(real64) :: c_drm_dt_tab = 0.0_real64, c_drm_t0_tab = 0.0_real64
    real(real64), allocatable :: c_drm_u(:,:), c_drm_v(:,:), c_drm_a(:,:) ! (0:2, c_drm_nt)
    integer, allocatable :: c_drm_lnum(:)         ! (max(c_ndrm,1)) solid lnum of DRM layer elems
    integer(int32), allocatable :: c_drm_is_b(:,:,:,:) ! (0:ngll-1,0:ngll-1,0:ngll-1,max(c_ndrm,1)) 1=Gamma_b else 0
    integer(int32), allocatable :: c_drm_node_int(:)   ! (0:max(nn-1,0)) 1 if interior/Gamma_b else 0

    logical :: c_acc_up = .false.

contains

    subroutine carl_set_intercomm(inter)
        type(MPI_Comm), intent(in) :: inter
        c_inter_comm = inter
        c_has_inter = .true.
    end subroutine carl_set_intercomm

    logical function carl_active()
        inquire(file=CARL_INPUT, exist=carl_active)
    end function carl_active

    subroutine carl_die(Tdomain, msg)
        type(domain), intent(in) :: Tdomain
        character(len=*), intent(in) :: msg
        integer :: ierr
        write(*,'(a,i0,2a)') "[carl] rank ", Tdomain%rank, " ERROR: ", trim(msg)
        call MPI_Abort(MPI_COMM_WORLD, 7, ierr)
    end subroutine carl_die

    subroutine read_config(Tdomain)
        type(domain), intent(in) :: Tdomain
        character(len=1100) :: line
        character(len=64) :: key
        character(len=1024) :: val
        integer :: u, ios, p, loc_src, glob_src, ierr
        open(newunit=u, file=CARL_INPUT, status="old", action="read")
        do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            p = index(line, "#"); if (p > 0) line = line(1:p-1)
            if (len_trim(line) == 0) cycle
            line = adjustl(line)
            p = index(line, " ")
            if (p <= 1) call carl_die(Tdomain, "bad line in carl.input: "//trim(line))
            key = line(1:p-1)
            val = adjustl(line(p:))
            if (len_trim(key) == 0 .or. len_trim(val) == 0) call carl_die(Tdomain, "bad line in carl.input: "//trim(line))
            select case (trim(key))
            case ("mode");       c_mode = trim(val)
            case ("dt");         read(val, *) c_dt
            case ("m");          read(val, *) c_m
            case ("nmacro");     read(val, *) c_nmacro
            case ("every");      read(val, *) c_every
            case ("load");       c_load = val
            case ("series");     c_series = val
            case ("out");        c_out = val
            case ("cb");         c_cb_file = val
            case ("apply_in");   c_apply_in = val
            case ("apply_out");  c_apply_out = val
            case ("probes");     c_probes_file = val
            case ("snap_every"); read(val, *) c_snap_every
            case ("probe_cols"); read(val, *) c_probe_c0, c_probe_c1
            case ("probe_out");  c_probe_out = val
            case ("strain_monitor"); read(val, *) c_strain_mon
            case ("strain_limit");   read(val, *) c_strain_limit
            case ("write_free"); read(val, *) c_write_free
            case ("write_mpmd"); read(val, *) c_write_mpmd
            case ("drm_mode");   c_drm_mode = trim(val)
            case ("drm_file");   c_drm_file = val
            case ("drm_box");    read(val, *) c_drm_box(1:5)
            case ("drm_phys");   read(val, *) c_drm_zsurf, c_drm_vp, c_drm_vs, c_drm_tshift
            case ("drm_2d")
                if (trim(val) == "none") then
                    c_drm_2d = 0
                else if (trim(val) == "sh") then
                    c_drm_2d = 1
                else if (trim(val) == "psv") then
                    c_drm_2d = 2
                else
                    call carl_die(Tdomain, "unknown drm_2d mode: "//trim(val))
                end if
            case default;        call carl_die(Tdomain, "unknown key in carl.input: "//trim(key))
            end select
        end do
        close(u)
        c_drm_active = (trim(c_drm_mode) /= "none")
        if (c_drm_active) then
            if (trim(c_drm_mode) /= "plane1d") call carl_die(Tdomain, "unknown drm_mode: "//trim(c_drm_mode))
            if (len_trim(c_drm_file) == 0) call carl_die(Tdomain, "drm_mode plane1d requires drm_file")
            if (c_drm_vp <= 0.0_real64 .or. c_drm_vs <= 0.0_real64) &
                call carl_die(Tdomain, "drm_mode plane1d requires drm_phys z_surf vp vs t_shift")
        end if
        if (c_dt <= 0 .or. c_m < 1) call carl_die(Tdomain, "carl.input needs dt and m")
        if (len_trim(c_load) > 0 .and. len_trim(c_series) == 0) &
            call carl_die(Tdomain, "carl.input load requires series")
        if (trim(c_mode) == "free") then
            if (c_nmacro < 1) call carl_die(Tdomain, "mode free needs nmacro")
            loc_src = merge(1, 0, Tdomain%logicD%any_source)
            call MPI_Allreduce(loc_src, glob_src, 1, MPI_INTEGER, MPI_SUM, Tdomain%communicateur, ierr)
            if (len_trim(c_load) == 0 .and. glob_src == 0 .and. .not. c_drm_active) &
                call carl_die(Tdomain, "mode free needs load+series, drm_mode, or SEM3D source")
        else if (trim(c_mode) == "apply_test") then
            if (len_trim(c_cb_file) == 0 .or. len_trim(c_apply_in) == 0 .or. len_trim(c_apply_out) == 0) &
                call carl_die(Tdomain, "mode apply_test needs cb, apply_in, apply_out")
        else if (trim(c_mode) == "probe_hb") then
            if (len_trim(c_cb_file) == 0 .or. len_trim(c_probe_out) == 0) &
                call carl_die(Tdomain, "mode probe_hb needs cb and probe_out")
        else if (trim(c_mode) == "mpmd") then
            if (len_trim(c_cb_file) == 0) call carl_die(Tdomain, "mode mpmd needs cb")
            if (.not. c_has_inter) call carl_die(Tdomain, "mode mpmd requires sem3d_carl.exe (intercomm not set)")
        else
            call carl_die(Tdomain, "unknown mode: "//trim(c_mode))
        end if
        if (Tdomain%rank == 0) then
#ifdef OPENACC
            write(*,'(6a)') "[carl-GPU] mode = ", trim(c_mode), ", load = ", trim(c_load), ", series = ", trim(c_series)
#else
            write(*,'(6a)') "[carl-CPU] mode = ", trim(c_mode), ", load = ", trim(c_load), ", series = ", trim(c_series)
#endif
        end if
    end subroutine read_config

    ! ------------------------------------------------ sorted coordinate lookup
    logical function key_lt(a, b)
        integer(int64), intent(in) :: a(3), b(3)
        if (a(1) /= b(1)) then
            key_lt = (a(1) < b(1))
        else if (a(2) /= b(2)) then
            key_lt = (a(2) < b(2))
        else
            key_lt = (a(3) < b(3))
        end if
    end function key_lt

    subroutine sift_down(n, root)
        integer, intent(in) :: n, root
        integer :: r, child, tmp
        r = root
        do
            child = 2 * r
            if (child > n) exit
            if (child + 1 <= n) then
                if (key_lt(c_kgrid(:, c_kord(child)+1), c_kgrid(:, c_kord(child+1)+1))) child = child + 1
            end if
            if (key_lt(c_kgrid(:, c_kord(r)+1), c_kgrid(:, c_kord(child)+1))) then
                tmp = c_kord(r); c_kord(r) = c_kord(child); c_kord(child) = tmp
                r = child
            else
                exit
            end if
        end do
    end subroutine sift_down

    subroutine build_coords(Tdomain)
        type(domain), intent(in) :: Tdomain
        integer :: n, i, j, k, ngll, bnum, ee, lnum, idx, nn, tmp
        nn = Tdomain%sdom%nglltot
        c_nsolid = nn
        allocate(c_xyz(0:2, 0:max(nn-1, 0)))
        c_xyz = huge(1.0_fpp)
        allocate(c_kgrid(3, max(nn, 1)), c_kord(max(nn, 1)))
        c_kgrid = 0; c_kord = 0
        if (nn == 0) return
        ngll = Tdomain%sdom%ngll
        do n = 0, Tdomain%n_elem-1
            if (Tdomain%specel(n)%domain /= DM_SOLID_CG) cycle
            lnum = Tdomain%specel(n)%lnum
            bnum = lnum/VCHUNK
            ee = mod(lnum, VCHUNK)
            do k = 0, ngll-1
                do j = 0, ngll-1
                    do i = 0, ngll-1
                        idx = Tdomain%sdom%Idom_(i,j,k,bnum,ee)
                        c_xyz(:, idx) = Tdomain%GlobCoord(:, Tdomain%specel(n)%Iglobnum(i,j,k))
                    end do
                end do
            end do
        end do
        do i = 1, nn
            c_kgrid(1, i) = nint(c_xyz(0, i-1) * 1.0d6, int64)
            c_kgrid(2, i) = nint(c_xyz(1, i-1) * 1.0d6, int64)
            c_kgrid(3, i) = nint(c_xyz(2, i-1) * 1.0d6, int64)
            c_kord(i) = i - 1
        end do
        do i = nn / 2, 1, -1
            call sift_down(nn, i)
        end do
        do i = nn, 2, -1
            tmp = c_kord(1); c_kord(1) = c_kord(i); c_kord(i) = tmp
            call sift_down(i - 1, 1)
        end do
    end subroutine build_coords

    integer function find_node_by_xyz(x, y, z) result(idx)
        real(fpp), intent(in) :: x, y, z
        integer(int64) :: q0(3), q(3), km(3)
        integer :: lo, hi, mid, cand, dx, dy, dz
        idx = -1
        if (c_nsolid == 0 .or. .not. allocated(c_kord)) return
        q0(1) = nint(x * 1.0d6, int64)
        q0(2) = nint(y * 1.0d6, int64)
        q0(3) = nint(z * 1.0d6, int64)
        do dz = 0, 2
          do dy = 0, 2
            do dx = 0, 2
              q(1) = q0(1) + merge(0_int64, merge(1_int64, -1_int64, dx == 1), dx == 0)
              q(2) = q0(2) + merge(0_int64, merge(1_int64, -1_int64, dy == 1), dy == 0)
              q(3) = q0(3) + merge(0_int64, merge(1_int64, -1_int64, dz == 1), dz == 0)
              lo = 1; hi = c_nsolid
              do while (lo <= hi)
                  mid = (lo + hi) / 2
                  cand = c_kord(mid)
                  km = c_kgrid(:, cand + 1)
                  if (all(km == q)) then
                      if (abs(c_xyz(0, cand) - x) < 1e-5_fpp .and. &
                          abs(c_xyz(1, cand) - y) < 1e-5_fpp .and. &
                          abs(c_xyz(2, cand) - z) < 1e-5_fpp) then
                          idx = cand
                          return
                      end if
                      exit
                  else if (key_lt(km, q)) then
                      lo = mid + 1
                  else
                      hi = mid - 1
                  end if
              end do
            end do
          end do
        end do
    end function find_node_by_xyz

    subroutine zero_pml_forces_host(Tdomain, f1)
        type(domain), intent(inout) :: Tdomain
        integer, intent(in) :: f1
        if (Tdomain%spmldom%nglltot <= 0) return
#ifdef CPML
        Tdomain%spmldom%champs(f1)%Forces = 0.0_fpp
#else
        Tdomain%spmldom%champs(f1)%ForcesPML = 0.0_fpp
#endif
    end subroutine zero_pml_forces_host

    !! compute exact MPI rank multiplicity per solid GLL node via one host comm_forces (before GPU upload)
    subroutine build_inv_mult(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: nn
        nn = Tdomain%sdom%nglltot
        allocate(c_inv_mult(0:max(nn-1, 0)))
        c_inv_mult = 1.0_fpp
        if (nn > 0) then
            Tdomain%sdom%champs(1)%Veloc = 0.0_fpp
            Tdomain%sdom%champs(1)%Veloc(0:nn-1, 0) = 1.0_fpp
        end if
        call zero_pml_forces_host(Tdomain, 1)
        call comm_forces(Tdomain, 1)
        if (nn > 0) then
            c_inv_mult(0:nn-1) = 1.0_fpp / Tdomain%sdom%champs(1)%Veloc(0:nn-1, 0)
            Tdomain%sdom%champs(1)%Veloc = 0.0_fpp
        end if
        call zero_pml_forces_host(Tdomain, 1)
    end subroutine build_inv_mult

    subroutine read_probes(Tdomain)
        type(domain), intent(in) :: Tdomain
        real(fpp), allocatable :: pxyz(:,:)
        real(fpp) :: r(3)
        integer :: u, ios, nfile, i, ierr
        integer, allocatable :: my_r(:), own_r(:)
        character(len=1200) :: fname
        if (len_trim(c_probes_file) == 0) return
        nfile = 0
        open(newunit=u, file=trim(c_probes_file), status="old", action="read")
        do
            read(u, *, iostat=ios) r
            if (ios /= 0) exit
            nfile = nfile + 1
        end do
        if (nfile == 0) then; close(u); return; end if
        allocate(pxyz(3, nfile), c_pidx(nfile), c_pown_flag(nfile), c_pbuf(6, nfile), my_r(nfile), own_r(nfile))
        rewind(u)
        do i = 1, nfile
            read(u, *) pxyz(:, i)
        end do
        close(u)
        do i = 1, nfile
            c_pidx(i) = find_node_by_xyz(pxyz(1, i), pxyz(2, i), pxyz(3, i))
            my_r(i) = merge(Tdomain%rank, Tdomain%nb_procs, c_pidx(i) >= 0)
        end do
        call check_all_found(Tdomain, c_pidx, nfile, "probes")
        call MPI_Allreduce(my_r, own_r, nfile, MPI_INTEGER, MPI_MIN, Tdomain%communicateur, ierr)
        do i = 1, nfile
            c_pown_flag(i) = merge(1, 0, own_r(i) == Tdomain%rank)
        end do
        c_pbuf = 0.0_real64
        c_nprobes = nfile
        if (Tdomain%rank == 0) then
            write(fname, '(a,"/probes.dat")') trim(c_out)
            open(newunit=c_probes_unit, file=trim(fname), status="replace", action="write")
            write(c_probes_unit, '(a)') "# step t probe_id ux uy uz vx vy vz"
            write(*,'(a,i0,2a)') "[carl] probes: ", c_nprobes, " stations -> ", trim(fname)
        end if
    end subroutine read_probes

    subroutine write_probes(Tdomain, step_n, t_cur)
        type(domain), intent(in) :: Tdomain
        integer, intent(in) :: step_n
        real(fpp), intent(in) :: t_cur
        real(real64), allocatable :: glob(:,:)
        integer :: i, idx, np, ierr
        if (c_nprobes == 0) return
        np = c_nprobes
        if (c_acc_up) then
            !$acc parallel loop async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, Tdomain%sdom%champs(0), &
            !$acc& Tdomain%sdom%champs(0)%Depla, c_v, c_pidx, c_pown_flag, c_pbuf) private(idx)
            do i = 1, np
                if (c_pown_flag(i) == 1) then
                    idx = c_pidx(i)
                    c_pbuf(1, i) = Tdomain%sdom%champs(0)%Depla(idx, 0)
                    c_pbuf(2, i) = Tdomain%sdom%champs(0)%Depla(idx, 1)
                    c_pbuf(3, i) = Tdomain%sdom%champs(0)%Depla(idx, 2)
                    c_pbuf(4, i) = c_v(idx, 0)
                    c_pbuf(5, i) = c_v(idx, 1)
                    c_pbuf(6, i) = c_v(idx, 2)
                else
                    c_pbuf(1:6, i) = 0.0_real64
                end if
            end do
            !$acc wait(1)
            !$acc update host(c_pbuf)
        else
            c_pbuf = 0.0_real64
            do i = 1, np
                if (c_pown_flag(i) /= 1) cycle
                idx = c_pidx(i)
                c_pbuf(1:3, i) = Tdomain%sdom%champs(0)%Depla(idx, :)
                c_pbuf(4:6, i) = c_v(idx, :)
            end do
        end if
        allocate(glob(6, np))
        call MPI_Allreduce(c_pbuf, glob, 6 * np, MPI_DOUBLE_PRECISION, MPI_SUM, Tdomain%communicateur, ierr)
        if (Tdomain%rank == 0) then
            do i = 1, np
                write(c_probes_unit, '(i6,es16.8,i5,6es18.9)') step_n, t_cur, i, glob(:, i)
            end do
            flush(c_probes_unit)
        end if
    end subroutine write_probes

    subroutine init_snapshots(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: n
        if (c_snap_every <= 0) return
        if (Tdomain%logicD%save_snapshots) &
            call carl_die(Tdomain, "set save_snap = false in input.spec when using snap_every in carl.input")
        do n = 0, Tdomain%n_elem - 1
            Tdomain%specel(n)%OUTPUT = (Tdomain%specel(n)%domain == DM_SOLID_CG)
        end do
        Tdomain%out_var_snap(:) = 0
        Tdomain%out_var_snap(OUT_DEPLA)   = 1
        Tdomain%out_var_snap(OUT_VITESSE) = 1
        Tdomain%ngroup = max(Tdomain%nb_procs, 1)
        Tdomain%TimeD%time_snapshots = real(c_snap_every * c_m, fpp) * c_dt
        call write_snapshot_geom(Tdomain, Tdomain%SnapData)
        Tdomain%logicD%save_snapshots = .true.
        c_snap_isort = 1
        if (Tdomain%rank == 0) then
            write(*,'(a,i0,a,es11.4,a,i0,a,i0,a)') "[carl] snapshots: solid-CG every ", c_snap_every, &
                " macro steps (dt_snap=", Tdomain%TimeD%time_snapshots, " s), ", &
                Tdomain%SnapData%ntot_nodes, " nodes, ", Tdomain%SnapData%ntot_cells, " sub-hexes -> res/mesh.xmf"
        end if
    end subroutine init_snapshots

    subroutine write_snapshot_carl(Tdomain, step_n)
        type(domain), intent(inout) :: Tdomain
        integer, intent(in) :: step_n
        real(fpp), allocatable :: v_save(:,:)
        integer :: nn
        if (c_snap_every <= 0) return
        nn = Tdomain%sdom%nglltot
        if (c_acc_up .and. nn > 0) then
            !$acc wait(1)
            !$acc update host(Tdomain%sdom%champs(0)%Depla, Tdomain%sdom%champs(0)%Veloc, c_v)
        end if
        if (nn > 0) then
            allocate(v_save(0:nn-1, 0:2))
            v_save = Tdomain%sdom%champs(0)%Veloc(0:nn-1, 0:2)
            Tdomain%sdom%champs(0)%Veloc(0:nn-1, 0:2) = c_v(0:nn-1, 0:2)
        end if
        call save_field_h5(Tdomain, c_snap_isort, Tdomain%SnapData)
        if (nn > 0) then
            Tdomain%sdom%champs(0)%Veloc(0:nn-1, 0:2) = v_save
            deallocate(v_save)
        end if
        if (Tdomain%rank == 0 .and. (c_snap_isort == 1 .or. mod(c_snap_isort, 20) == 0)) then
            write(*,'(a,i0,a,i0,a,f7.4,a)') "[carl] snapshot #", c_snap_isort, " written at macro step ", &
                step_n, " (t=", real(step_n * c_m, fpp) * c_dt, " s)"
        end if
        c_snap_isort = c_snap_isort + 1
    end subroutine write_snapshot_carl

    subroutine read_load(Tdomain)
        type(domain), intent(in) :: Tdomain
        real(fpp), allocatable :: buf(:,:)
        real(fpp) :: r(6)
        integer :: u, ios, nfile, i, idx, nmatch, ntot, ierr
        integer, allocatable :: tmp_idx(:)
        if (len_trim(c_load) == 0) then
            c_nl = 0; return
        end if
        nfile = 0
        open(newunit=u, file=trim(c_load), status="old", action="read")
        do
            read(u, *, iostat=ios) r
            if (ios /= 0) exit
            nfile = nfile + 1
        end do
        allocate(buf(6, nfile))
        rewind(u)
        do i = 1, nfile
            read(u, *) buf(:, i)
        end do
        close(u)
        allocate(tmp_idx(nfile)); tmp_idx = -1
        nmatch = 0
        do i = 1, nfile
            idx = find_node_by_xyz(buf(1, i), buf(2, i), buf(3, i))
            if (idx >= 0) then
                tmp_idx(i) = idx; nmatch = nmatch + 1
            end if
        end do
        c_nl = nmatch
        allocate(c_lidx(max(nmatch, 1)), c_lf(max(nmatch, 1), 0:2))
        c_lidx = 0; c_lf = 0.0_fpp
        nmatch = 0
        do i = 1, nfile
            if (tmp_idx(i) < 0) cycle
            nmatch = nmatch + 1
            c_lidx(nmatch) = tmp_idx(i)
            c_lf(nmatch, :) = buf(4:6, i)
        end do
        call MPI_Allreduce(c_nl, ntot, 1, MPI_INTEGER, MPI_SUM, Tdomain%communicateur, ierr)
        if (Tdomain%rank == 0) write(*,'(a,i0,a,i0,a)') "[carl] load: ", nfile, &
            " nodes in file, ", ntot, " (rank, node) matches (shared nodes counted per rank)"
        call check_all_found(Tdomain, tmp_idx, nfile, "load")
    end subroutine read_load

    subroutine check_all_found(Tdomain, tmp_idx, nfile, label)
        type(domain), intent(in) :: Tdomain
        integer, intent(in) :: nfile, tmp_idx(nfile)
        character(len=*), intent(in) :: label
        integer, allocatable :: found(:), gfound(:)
        integer :: ierr
        allocate(found(nfile), gfound(nfile))
        found = merge(1, 0, tmp_idx >= 0)
        call MPI_Allreduce(found, gfound, nfile, MPI_INTEGER, MPI_MAX, Tdomain%communicateur, ierr)
        if (any(gfound == 0)) call carl_die(Tdomain, trim(label)//" node(s) not found in the SEM3D mesh")
    end subroutine check_all_found

    subroutine read_series(Tdomain)
        type(domain), intent(in) :: Tdomain
        integer :: u, ios, n, i
        real(fpp) :: a, b
        if (len_trim(c_series) == 0) return
        n = 0
        open(newunit=u, file=trim(c_series), status="old", action="read")
        do
            read(u, *, iostat=ios) a, b
            if (ios /= 0) exit
            n = n + 1
        end do
        if (n < 2) call carl_die(Tdomain, "series too short")
        allocate(c_ts(n), c_vs(n))
        rewind(u)
        do i = 1, n
            read(u, *) c_ts(i), c_vs(i)
        end do
        close(u)
    end subroutine read_series

    real(fpp) function series(Tdomain, t)
        type(domain), intent(in) :: Tdomain
        real(fpp), intent(in) :: t
        real(fpp) :: eps, w
        integer :: i, n
        n = size(c_ts)
        eps = 1e-9_fpp * (c_ts(n) - c_ts(1))
        if (t < c_ts(1) - eps .or. t > c_ts(n) + eps) call carl_die(Tdomain, "load time outside the series")
        i = 2
        do while (i < n .and. c_ts(i) < t - eps)
            i = i + 1
        end do
        w = (t - c_ts(i-1)) / (c_ts(i) - c_ts(i-1))
        series = (1 - w) * c_vs(i-1) + w * c_vs(i)
    end function series

    ! ------------------------------------------- C_B reader + startup check
    subroutine read_cb(Tdomain)
        type(domain), intent(in) :: Tdomain
        integer :: u, k, c, loc_k, n_owned_loc, n_owned_tot, ierr
        integer(int32) :: magic, L_in, n_nodes
        integer(int64) :: nnz, p0, p1, loc_nnz, pos, cnt
        real(real64), allocatable :: xyz_in(:,:), val_in(:), col_sum(:), y_chk(:), dinv_loc(:)
        integer(int64), allocatable :: ptr_in(:)
        integer(int32), allocatable :: row_in(:)
        integer, allocatable :: bidx(:), my_rank_arr(:), owner_rank(:)
        real(real64) :: err, ref

        open(newunit=u, file=trim(c_cb_file), status="old", action="read", access="stream", form="unformatted")
        read(u) magic, L_in, n_nodes
        if (magic /= CB_MAGIC) call carl_die(Tdomain, "bad cb_sem.bin magic")
        read(u) nnz
        allocate(xyz_in(3, n_nodes), ptr_in(0:3*n_nodes), row_in(nnz), val_in(nnz), col_sum(0:L_in-1))
        read(u) xyz_in
        read(u) ptr_in
        read(u) row_in
        read(u) val_in
        read(u) col_sum
        close(u)

        c_L = L_in
        c_nband_glob = n_nodes
        c_cb_checksum = sum(abs(val_in))
        allocate(bidx(n_nodes), my_rank_arr(n_nodes), owner_rank(n_nodes))
        c_nband_loc = 0
        loc_nnz = 0
        do k = 1, n_nodes
            bidx(k) = find_node_by_xyz(xyz_in(1, k), xyz_in(2, k), xyz_in(3, k))
            if (bidx(k) >= 0) then
                my_rank_arr(k) = Tdomain%rank
                c_nband_loc = c_nband_loc + 1
                loc_nnz = loc_nnz + (ptr_in(3*k) - ptr_in(3*(k-1)))
            else
                my_rank_arr(k) = Tdomain%nb_procs
            end if
        end do
        call check_all_found(Tdomain, bidx, int(n_nodes), "C_B band")
        call MPI_Allreduce(my_rank_arr, owner_rank, int(n_nodes), MPI_INTEGER, MPI_MIN, Tdomain%communicateur, ierr)

        allocate(c_cb_lidx(max(c_nband_loc, 1)), c_cb_owned(max(c_nband_loc, 1)))
        allocate(c_cb_ptr(0:3*max(c_nband_loc, 0)), c_cb_row(max(loc_nnz, 1_int64)), c_cb_val(max(loc_nnz, 1_int64)))
        allocate(c_cb_band_v(max(c_nband_loc, 1), 0:2), c_cb_band_f(max(c_nband_loc, 1), 0:2))
        allocate(dinv_loc(0:3*n_nodes-1), c_dinvB_band(0:3*n_nodes-1), c_lam0(0:c_L-1))
        c_cb_lidx = 0; c_cb_owned = .false.; c_cb_band_v = 0.0_fpp; c_cb_band_f = 0.0_fpp
        dinv_loc = 0.0_real64
        c_lam0 = 0.0_real64

        loc_k = 0
        pos = 0
        c_cb_ptr(0) = 0
        do k = 1, n_nodes
            if (bidx(k) < 0) cycle
            loc_k = loc_k + 1
            c_cb_lidx(loc_k) = bidx(k)
            c_cb_owned(loc_k) = (owner_rank(k) == Tdomain%rank)
            if (c_cb_owned(loc_k)) then
                dinv_loc(3*(k-1) : 3*(k-1)+2) = Tdomain%sdom%MassMat(bidx(k))
            end if
            do c = 0, 2
                p0 = ptr_in(3*(k-1) + c)
                p1 = ptr_in(3*(k-1) + c + 1)
                cnt = p1 - p0
                if (cnt > 0) then
                    c_cb_row(pos+1 : pos+cnt) = row_in(p0+1 : p1)
                    c_cb_val(pos+1 : pos+cnt) = val_in(p0+1 : p1)
                    pos = pos + cnt
                end if
                c_cb_ptr(3*(loc_k-1) + c + 1) = pos
            end do
        end do
        call MPI_Allreduce(dinv_loc, c_dinvB_band, 3*int(n_nodes), MPI_DOUBLE_PRECISION, MPI_SUM, Tdomain%communicateur, ierr)
        c_has_cb = .true.

        ! Startup ownership & integrity check: C_B * 1 == col_sum
        allocate(y_chk(0:c_L-1))
        c_cb_band_v = 1.0_fpp
        call cb_matvec_from_band(Tdomain, y_chk)
        err = sqrt(sum((y_chk - col_sum)**2))
        ref = sqrt(sum(col_sum**2))
        n_owned_loc = 0
        do k = 1, c_nband_loc
            if (c_cb_owned(k)) n_owned_loc = n_owned_loc + 1
        end do
        call MPI_Allreduce(n_owned_loc, n_owned_tot, 1, MPI_INTEGER, MPI_SUM, Tdomain%communicateur, ierr)
        if (Tdomain%rank == 0) then
            write(*,'(a,i0,a,i0,a,i0,a,es11.3)') "[carl] C_B: L = ", c_L, &
                ", band nodes = ", n_nodes, " (owned sum ", n_owned_tot, &
                "), ||C_B*1 - ref|| / ||ref|| = ", err / max(ref, 1e-300_real64)
        end if
        if (n_owned_tot /= n_nodes .or. err > 1e-12_real64 * max(ref, 1.0_real64)) &
            call carl_die(Tdomain, "C_B ownership / column-sum startup check failed")
        c_cb_band_v = 0.0_fpp
    end subroutine read_cb

    !! y = C_B * c_cb_band_v (host O(band) SpMV + MPI_Allreduce)
    subroutine cb_matvec_from_band(Tdomain, y_out)
        type(domain), intent(in) :: Tdomain
        real(real64), intent(out) :: y_out(0:)
        real(real64) :: y_loc(0:c_L-1), vc
        integer :: k, c, ierr
        integer(int64) :: p, p0, p1
        y_loc = 0.0_real64
        do k = 1, c_nband_loc
            if (.not. c_cb_owned(k)) cycle
            do c = 0, 2
                vc = c_cb_band_v(k, c)
                if (vc == 0.0_real64) cycle
                p0 = c_cb_ptr(3*(k-1) + c)
                p1 = c_cb_ptr(3*(k-1) + c + 1)
                do p = p0 + 1, p1
                    y_loc(c_cb_row(p)) = y_loc(c_cb_row(p)) + c_cb_val(p) * vc
                end do
            end do
        end do
        call MPI_Allreduce(y_loc, y_out, int(c_L), MPI_DOUBLE_PRECISION, MPI_SUM, Tdomain%communicateur, ierr)
    end subroutine cb_matvec_from_band

    !! f_field += alpha * C_B^T * p_vec  (host O(band) SpMV -> tiny device upload -> GPU scatter)
    subroutine cb_tmatvec_add(p_vec, alpha, f_field)
        real(real64), intent(in) :: p_vec(0:), alpha
        real(fpp), intent(inout) :: f_field(0:, 0:)
        real(real64) :: s
        integer :: k, c, idx, nb
        integer(int64) :: p, p0, p1
        if (alpha == 0.0_real64 .or. c_nband_loc == 0) return
        nb = c_nband_loc
        if (c_acc_up) then
            !$acc wait(1)
        end if
        do k = 1, nb
            do c = 0, 2
                p0 = c_cb_ptr(3*(k-1) + c)
                p1 = c_cb_ptr(3*(k-1) + c + 1)
                s = 0.0_real64
                do p = p0 + 1, p1
                    s = s + c_cb_val(p) * p_vec(c_cb_row(p))
                end do
                c_cb_band_f(k, c) = alpha * s
            end do
        end do
        if (c_acc_up) then
            !$acc update device(c_cb_band_f)
            !$acc parallel loop collapse(2) async(1) present(f_field, c_cb_lidx, c_cb_band_f) private(idx)
            do c = 0, 2
                do k = 1, nb
                    idx = c_cb_lidx(k)
                    f_field(idx, c) = f_field(idx, c) + c_cb_band_f(k, c)
                end do
            end do
            !$acc wait(1)
        else
            do k = 1, nb
                idx = c_cb_lidx(k)
                f_field(idx, 0) = f_field(idx, 0) + c_cb_band_f(k, 0)
                f_field(idx, 1) = f_field(idx, 1) + c_cb_band_f(k, 1)
                f_field(idx, 2) = f_field(idx, 2) + c_cb_band_f(k, 2)
            end do
        end if
    end subroutine cb_tmatvec_add

    ! ----------------------------------------- m-layer synchronized element halo (host setup)
    subroutine build_halo(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: nn, nb, ne, ngll, hop, n, i, j, k, bnum, ee, idx, ierr
        integer :: loc_cnt(6), glob_cnt(6), n_pml_hit, n_pml_hit_glob
        logical, allocatable :: node_in(:), elem_in(:), blk_in(:), is_band_node(:), elem_band(:), elem_halo(:)
        logical :: hit

        nn = Tdomain%sdom%nglltot
        nb = Tdomain%sdom%nblocks
        ne = Tdomain%n_elem
        ngll = Tdomain%sdom%ngll

        allocate(node_in(0:max(nn-1,0)), elem_in(0:max(ne-1,0)), blk_in(0:max(nb-1,0)), is_band_node(0:max(nn-1,0)))
        node_in = .false.; elem_in = .false.; blk_in = .false.; is_band_node = .false.
        do k = 1, c_nband_loc
            node_in(c_cb_lidx(k)) = .true.
            is_band_node(c_cb_lidx(k)) = .true.
        end do

        do hop = 1, c_m
            if (nn > 0) then
                Tdomain%sdom%champs(1)%Veloc = 0.0_fpp
                do idx = 0, nn-1
                    if (node_in(idx)) Tdomain%sdom%champs(1)%Veloc(idx, 0) = 1.0_fpp
                end do
            end if
            call zero_pml_forces_host(Tdomain, 1)
            call comm_forces(Tdomain, 1)
            if (nn > 0) then
                do idx = 0, nn-1
                    if (Tdomain%sdom%champs(1)%Veloc(idx, 0) > 0.5_fpp) node_in(idx) = .true.
                end do
            end if
            do n = 0, ne-1
                if (Tdomain%specel(n)%domain /= DM_SOLID_CG) cycle
                if (elem_in(n)) cycle
                bnum = Tdomain%specel(n)%lnum / VCHUNK
                ee = mod(Tdomain%specel(n)%lnum, VCHUNK)
                hit = .false.
                outer: do k = 0, ngll-1
                    do j = 0, ngll-1
                        do i = 0, ngll-1
                            idx = Tdomain%sdom%Idom_(i,j,k,bnum,ee)
                            if (idx < nn .and. node_in(idx)) then
                                hit = .true.; exit outer
                            end if
                        end do
                    end do
                end do outer
                if (hit) elem_in(n) = .true.
            end do
            do n = 0, ne-1
                if (.not. elem_in(n)) cycle
                bnum = Tdomain%specel(n)%lnum / VCHUNK
                ee = mod(Tdomain%specel(n)%lnum, VCHUNK)
                do k = 0, ngll-1
                    do j = 0, ngll-1
                        do i = 0, ngll-1
                            idx = Tdomain%sdom%Idom_(i,j,k,bnum,ee)
                            if (idx < nn) node_in(idx) = .true.
                        end do
                    end do
                end do
            end do
        end do

        ! Mark VCHUNK blocks touching elem_in (diagnostic only; DO NOT expand node_in across VCHUNK=64!)
        do n = 0, ne-1
            if (elem_in(n)) blk_in(Tdomain%specel(n)%lnum / VCHUNK) = .true.
        end do
        if (nn > 0) then
            Tdomain%sdom%champs(1)%Veloc = 0.0_fpp
            do idx = 0, nn-1
                if (node_in(idx)) Tdomain%sdom%champs(1)%Veloc(idx, 0) = 1.0_fpp
            end do
        end if
        call zero_pml_forces_host(Tdomain, 1)
        call comm_forces(Tdomain, 1)
        if (nn > 0) then
            do idx = 0, nn-1
                if (Tdomain%sdom%champs(1)%Veloc(idx, 0) > 0.5_fpp) node_in(idx) = .true.
            end do
            Tdomain%sdom%champs(1)%Veloc = 0.0_fpp
        end if
        call zero_pml_forces_host(Tdomain, 1)

        ! Verify ZERO overlap between m-layer halo and solid/PML interface
        n_pml_hit = 0
        if (Tdomain%spmldom%nglltot > 0 .and. nn > 0) then
            do n = 0, Tdomain%intSolPml%surf0%nbtot - 1
                idx = Tdomain%intSolPml%surf0%map(n)
                if (idx >= 0 .and. idx < nn) then
                    if (node_in(idx)) n_pml_hit = n_pml_hit + 1
                end if
            end do
        end if
        call MPI_Allreduce(n_pml_hit, n_pml_hit_glob, 1, MPI_INTEGER, MPI_SUM, Tdomain%communicateur, ierr)
        if (Tdomain%rank == 0 .and. c_has_pml) then
            write(*,'(a,i0,a)') "[carl] PML active: halo-PML interface overlap = ", n_pml_hit_glob, " nodes"
        end if
        if (n_pml_hit_glob > 0) &
            call carl_die(Tdomain, "m-layer halo reached PML interface! Enlarge solid buffer or reduce m.")

        c_nhblocks = merge(count(blk_in(0:nb-1)), 0, nb > 0)
        c_nhnodes  = merge(count(node_in(0:nn-1)), 0, nn > 0)
        allocate(c_hblocks(max(c_nhblocks, 1)), c_hnodes(max(c_nhnodes, 1)))
        allocate(elem_band(0:max(ne-1, 0)), elem_halo(0:max(ne-1, 0)))
        elem_band = .false.; elem_halo = .false.
        c_nhelem = 0
        do n = 0, ne-1
            if (Tdomain%specel(n)%domain /= DM_SOLID_CG) cycle
            bnum = Tdomain%specel(n)%lnum / VCHUNK
            ee   = mod(Tdomain%specel(n)%lnum, VCHUNK)
            if (elem_in(n)) then
                elem_halo(n) = .true.
                c_nhelem = c_nhelem + 1
            end if
            band_chk: do k = 0, ngll-1
                do j = 0, ngll-1
                    do i = 0, ngll-1
                        idx = Tdomain%sdom%Idom_(i, j, k, bnum, ee)
                        if (idx < nn .and. is_band_node(idx)) then
                            elem_band(n) = .true.
                            exit band_chk
                        end if
                    end do
                end do
            end do band_chk
        end do
        allocate(c_helem_lnum(max(c_nhelem, 1)), c_helem_is_band(max(c_nhelem, 1)))
        c_helem_lnum = 0; c_helem_is_band = 0
        k = 0
        do n = 0, ne-1
            if (.not. elem_halo(n)) cycle
            k = k + 1
            c_helem_lnum(k) = Tdomain%specel(n)%lnum
            c_helem_is_band(k) = merge(1, 0, elem_band(n))
        end do

        k = 0
        do bnum = 0, nb-1
            if (blk_in(bnum)) then; k = k + 1; c_hblocks(k) = bnum; end if
        end do
        k = 0
        do idx = 0, nn-1
            if (node_in(idx)) then; k = k + 1; c_hnodes(k) = idx; end if
        end do

        allocate(c_W0%Depla(0:nn, 0:2), c_W0%Veloc(0:nn, 0:2))
        allocate(c_W1%Depla(0:nn, 0:2), c_W1%Veloc(0:nn, 0:2))
        c_W0%Depla = 0.0_fpp; c_W0%Veloc = 0.0_fpp
        c_W1%Depla = 0.0_fpp; c_W1%Veloc = 0.0_fpp
        c_has_halo = .true.

        loc_cnt = (/ c_nhblocks, nb, c_nhnodes, nn, Tdomain%sdom%nbelem, Tdomain%spmldom%nbelem /)
        call MPI_Allreduce(loc_cnt, glob_cnt, 6, MPI_INTEGER, MPI_SUM, Tdomain%communicateur, ierr)
        if (Tdomain%rank == 0) then
            write(*,'(a,i0,a,i0,a,i0,a,f5.1,a,i0,a,i0,a,f5.1,a,i0,a,i0,a)') &
                "[carl] halo (", c_m, " hops): ", &
                glob_cnt(1), "/", glob_cnt(2), " solid blocks (", 100.0*glob_cnt(1)/max(glob_cnt(2),1), &
                "%), ", glob_cnt(3), "/", glob_cnt(4), " solid rank-nodes (", 100.0*glob_cnt(3)/max(glob_cnt(4),1), &
                "%), total elems ", glob_cnt(5), " solid + ", glob_cnt(6), " PML"
        end if
    end subroutine build_halo

    ! ------------------------------------------------ OpenACC GPU data lifecycle
    subroutine carl_acc_enter(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: n

        !$acc enter data &
        !$acc& copyin(Tdomain) &
        !$acc& copyin(Tdomain%out_var_capt, Tdomain%out_var_offset) &
        !$acc& copyin(Tdomain%sSource) &
        !$acc& copyin(Tdomain%Comm_data) &
        !$acc& copyin(Tdomain%Comm_data%Data)

        do n = 0, Tdomain%Comm_data%ncomm - 1
            Tdomain%Comm_data%Data(n)%Give = 0.0_fpp
            Tdomain%Comm_data%Data(n)%Take = 0.0_fpp
            !$acc  enter data copyin(Tdomain%Comm_data%Data(n)%Give) &
            !$acc&            copyin(Tdomain%Comm_data%Data(n)%Take) &
            !$acc&            copyin(Tdomain%Comm_data%Data(n)) &
            !$acc&            copyin(Tdomain%Comm_data%Data(n)%IGiveF) &
            !$acc&            copyin(Tdomain%Comm_data%Data(n)%IGiveS) &
            !$acc&            copyin(Tdomain%Comm_data%Data(n)%IGiveSDG) &
            !$acc&            copyin(Tdomain%Comm_data%Data(n)%IGiveSPML) &
            !$acc&            copyin(Tdomain%Comm_data%Data(n)%IGiveFPML)
        end do

        call start_domain_solid(Tdomain, Tdomain%sdom)
        call start_domain_solidpml(Tdomain, Tdomain%spmldom)
        call start_domain_fluid(Tdomain, Tdomain%fdom)
        call start_domain_fluidpml(Tdomain, Tdomain%fpmldom)
        call start_sf_coupling(Tdomain)

        !$acc enter data copyin(c_v, c_fint, c_inv_mult, c_xyz)
        if (c_nl > 0) then
            !$acc enter data copyin(c_lidx, c_lf)
        end if
        if (c_has_cb) then
            !$acc enter data copyin(c_cb_lidx, c_cb_owned, c_cb_band_v, c_cb_band_f)
        end if
        if (c_has_halo) then
            !$acc enter data copyin(c_W0, c_W1, c_hnodes, c_hblocks, c_helem_lnum, c_helem_is_band)
            !$acc enter data copyin(c_W0%Depla, c_W0%Veloc, c_W1%Depla, c_W1%Veloc)
        end if
        if (c_nprobes > 0) then
            !$acc enter data copyin(c_pidx, c_pown_flag, c_pbuf)
        end if
        if (c_drm_active) then
            !$acc enter data copyin(c_drm_u, c_drm_v, c_drm_a, c_drm_lnum, c_drm_is_b, c_drm_node_int)
        end if

        startup_init_done = .true.
        c_acc_up = .true.
    end subroutine carl_acc_enter

    subroutine carl_acc_exit(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: n
        if (.not. c_acc_up) return
        !$acc wait(1)
        if (c_drm_active) then
            !$acc exit data delete(c_drm_u, c_drm_v, c_drm_a, c_drm_lnum, c_drm_is_b, c_drm_node_int)
        end if
        if (c_nprobes > 0) then
            !$acc exit data delete(c_pidx, c_pown_flag, c_pbuf)
        end if
        if (c_has_halo) then
            !$acc exit data delete(c_W0%Depla, c_W0%Veloc, c_W1%Depla, c_W1%Veloc)
            !$acc exit data delete(c_W0, c_W1, c_hnodes, c_hblocks, c_helem_lnum, c_helem_is_band)
        end if
        if (c_has_cb) then
            !$acc exit data delete(c_cb_lidx, c_cb_owned, c_cb_band_v, c_cb_band_f)
        end if
        if (c_nl > 0) then
            !$acc exit data delete(c_lidx, c_lf)
        end if
        !$acc exit data delete(c_v, c_fint, c_inv_mult, c_xyz)

        call stop_sf_coupling(Tdomain)
        call stop_domain_solid(Tdomain, Tdomain%sdom)
        call stop_domain_solidpml(Tdomain, Tdomain%spmldom)
        call stop_domain_fluid(Tdomain, Tdomain%fdom)
        call stop_domain_fluidpml(Tdomain, Tdomain%fpmldom)

        do n = 0, Tdomain%Comm_data%ncomm - 1
            !$acc  exit data &
            !$acc&      delete(Tdomain%Comm_data%Data(n)%Give) &
            !$acc&      delete(Tdomain%Comm_data%Data(n)%Take) &
            !$acc&      delete(Tdomain%Comm_data%Data(n)%IGiveF) &
            !$acc&      delete(Tdomain%Comm_data%Data(n)%IGiveS) &
            !$acc&      delete(Tdomain%Comm_data%Data(n)%IGiveSDG) &
            !$acc&      delete(Tdomain%Comm_data%Data(n)%IGiveSPML) &
            !$acc&      delete(Tdomain%Comm_data%Data(n)%IGiveFPML) &
            !$acc&      delete(Tdomain%Comm_data%Data(n))
        end do
        !$acc exit data &
        !$acc& delete(Tdomain%out_var_capt, Tdomain%out_var_offset) &
        !$acc& delete(Tdomain%sSource) &
        !$acc& delete(Tdomain%Comm_data%Data) &
        !$acc& delete(Tdomain%Comm_data)
        !$acc exit data delete(Tdomain)
        startup_init_done = .false.
        c_acc_up = .false.
    end subroutine carl_acc_exit

    !! Zero all physical state arrays on device (or host if not yet uploaded)
    subroutine zero_physical_state(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: nn, npml, d, idx, j, i, k, n1, n2, n3, n4, n5, b
        nn = Tdomain%sdom%nglltot
        npml = Tdomain%spmldom%nglltot
        if (nn > 0) then
            !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
            !$acc& Tdomain%sdom%champs(0), Tdomain%sdom%champs(1), &
            !$acc& Tdomain%sdom%champs(0)%Depla, Tdomain%sdom%champs(0)%Veloc, &
            !$acc& Tdomain%sdom%champs(1)%Depla, Tdomain%sdom%champs(1)%Veloc)
            do d = 0, 2
                do idx = 0, nn
                    Tdomain%sdom%champs(0)%Depla(idx, d) = 0.0_fpp
                    Tdomain%sdom%champs(0)%Veloc(idx, d) = 0.0_fpp
                    Tdomain%sdom%champs(1)%Depla(idx, d) = 0.0_fpp
                    Tdomain%sdom%champs(1)%Veloc(idx, d) = 0.0_fpp
                end do
            end do
            !$acc parallel loop collapse(2) async(1) present(c_v, c_fint)
            do d = 0, 2
                do idx = 0, nn - 1
                    c_v(idx, d) = 0.0_fpp
                    c_fint(idx, d) = 0.0_fpp
                end do
            end do
        end if
        if (npml > 0) then
#ifdef CPML
            !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%spmldom, Tdomain%spmldom%champs, &
            !$acc& Tdomain%spmldom%champs(0), Tdomain%spmldom%champs(1), &
            !$acc& Tdomain%spmldom%champs(0)%Depla, Tdomain%spmldom%champs(0)%Forces, &
            !$acc& Tdomain%spmldom%champs(1)%Depla, Tdomain%spmldom%champs(1)%Forces)
            do d = 0, 2
                do idx = 0, npml
                    Tdomain%spmldom%champs(0)%Depla(idx, d) = 0.0_fpp
                    Tdomain%spmldom%champs(0)%Forces(idx, d) = 0.0_fpp
                    Tdomain%spmldom%champs(1)%Depla(idx, d) = 0.0_fpp
                    Tdomain%spmldom%champs(1)%Forces(idx, d) = 0.0_fpp
                end do
            end do
            Tdomain%spmldom%champs(0)%Veloc = 0.0_fpp
            Tdomain%spmldom%champs(1)%Veloc = 0.0_fpp
#else
            !$acc parallel loop collapse(3) async(1) present(Tdomain, Tdomain%spmldom, Tdomain%spmldom%champs, &
            !$acc& Tdomain%spmldom%champs(0), Tdomain%spmldom%champs(1), &
            !$acc& Tdomain%spmldom%champs(0)%VelocPML, Tdomain%spmldom%champs(0)%ForcesPML, &
            !$acc& Tdomain%spmldom%champs(1)%VelocPML, Tdomain%spmldom%champs(1)%ForcesPML)
            do j = 0, 2
                do d = 0, 2
                    do idx = 0, npml
                        Tdomain%spmldom%champs(0)%VelocPML(idx, d, j) = 0.0_fpp
                        Tdomain%spmldom%champs(0)%ForcesPML(idx, d, j) = 0.0_fpp
                        Tdomain%spmldom%champs(1)%VelocPML(idx, d, j) = 0.0_fpp
                        Tdomain%spmldom%champs(1)%ForcesPML(idx, d, j) = 0.0_fpp
                    end do
                end do
            end do
            if (allocated(Tdomain%spmldom%m_Stress1)) then
                n1 = ubound(Tdomain%spmldom%m_Stress1, 1)
                n2 = ubound(Tdomain%spmldom%m_Stress1, 2)
                n3 = ubound(Tdomain%spmldom%m_Stress1, 3)
                n4 = ubound(Tdomain%spmldom%m_Stress1, 4)
                n5 = ubound(Tdomain%spmldom%m_Stress1, 5)
                b  = ubound(Tdomain%spmldom%m_Stress1, 6)
                !$acc parallel loop collapse(6) async(1) present(Tdomain, Tdomain%spmldom, &
                !$acc& Tdomain%spmldom%m_Stress1, Tdomain%spmldom%m_Stress2, Tdomain%spmldom%m_Stress3)
                do idx = 0, b
                    do k = 0, n5
                        do j = 0, n4
                            do i = 0, n3
                                do d = 0, n2
                                    do nn = 0, n1
                                        Tdomain%spmldom%m_Stress1(nn, d, i, j, k, idx) = 0.0_fpp
                                        Tdomain%spmldom%m_Stress2(nn, d, i, j, k, idx) = 0.0_fpp
                                        Tdomain%spmldom%m_Stress3(nn, d, i, j, k, idx) = 0.0_fpp
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
            end if
#endif
        end if
        !$acc wait(1)
    end subroutine zero_physical_state

    ! ------------------------------------------------ GPU-resident solid-only MPI comm
    subroutine comm_forces_solid_only(Tdomain, fld)
        type(domain), intent(inout) :: Tdomain
        real(fpp), intent(inout) :: fld(0:, 0:)
        integer :: n, k
        if (Tdomain%Comm_data%ncomm <= 0) return
        do n = 0, Tdomain%Comm_data%ncomm - 1
            k = 0
            if (Tdomain%Comm_data%Data(n)%nsol > 0) then
                call comm_give_data(Tdomain%Comm_data%Data(n)%Give, &
                    Tdomain%Comm_data%Data(n)%IGiveS, fld, k)
            end if
        end do
        call exchange_sem_var(Tdomain, 105, Tdomain%Comm_data)
        do n = 0, Tdomain%Comm_data%ncomm - 1
            k = 0
            if (Tdomain%Comm_data%Data(n)%nsol > 0) then
                call comm_take_data(Tdomain%Comm_data%Data(n)%Take, &
                    Tdomain%Comm_data%Data(n)%IGiveS, fld, k)
            end if
        end do
    end subroutine comm_forces_solid_only

    ! ------------------------------------------------ force & step kernels (100% GPU-resident)
    subroutine force_full(Tdomain, t, nstep, with_load, lam_weight, save_fint, with_pml)
        type(domain), intent(inout) :: Tdomain
        real(fpp), intent(in) :: t, lam_weight
        integer, intent(in) :: nstep
        logical, intent(in) :: with_load, save_fint, with_pml
        integer :: l, nn, d, idx, nl, npml, j
        real(fpp) :: s
        nn = Tdomain%sdom%nglltot
        npml = Tdomain%spmldom%nglltot
        if (with_pml) then
            call Newmark_Predictor(Tdomain)
            call internal_forces(Tdomain, 0, 1, nstep)
        else
            if (nn > 0) call newmark_predictor_solid(Tdomain%sdom, 0, 1)
            if (Tdomain%sdom%nbelem > 0) &
                call forces_int_solid_mainloop(Tdomain%sdom, 0, 1, Tdomain%nl_flag, .false., .false., .false., .false.)
            if (npml > 0) then
#ifdef CPML
                !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%spmldom, Tdomain%spmldom%champs, &
                !$acc& Tdomain%spmldom%champs(1), Tdomain%spmldom%champs(1)%Forces)
                do d = 0, 2
                    do idx = 0, npml
                        Tdomain%spmldom%champs(1)%Forces(idx, d) = 0.0_fpp
                    end do
                end do
#else
                !$acc parallel loop collapse(3) async(1) present(Tdomain, Tdomain%spmldom, Tdomain%spmldom%champs, &
                !$acc& Tdomain%spmldom%champs(1), Tdomain%spmldom%champs(1)%ForcesPML)
                do j = 0, 2
                    do d = 0, 2
                        do idx = 0, npml
                            Tdomain%spmldom%champs(1)%ForcesPML(idx, d, j) = 0.0_fpp
                        end do
                    end do
                end do
#endif
            end if
        end if
        if (save_fint .and. nn > 0) then
            !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
            !$acc& Tdomain%sdom%champs(1), Tdomain%sdom%champs(1)%Veloc, c_fint)
            do d = 0, 2
                do idx = 0, nn - 1
                    c_fint(idx, d) = Tdomain%sdom%champs(1)%Veloc(idx, d)
                end do
            end do
        end if
        if (with_load .and. Tdomain%logicD%any_source) then
            call external_forces(Tdomain, t - 0.5_fpp * c_dt, nstep, 1)
        end if
        if (with_load .and. c_drm_active) then
            call add_drm_forces(Tdomain, real(t, real64))
        end if
        call comm_forces(Tdomain, 1)
        if (c_drm_2d /= 0) then
            call apply_drm_2d_mask(Tdomain)
        end if
        if (with_load .and. c_nl > 0) then
            s = series(Tdomain, t)
            nl = c_nl
            if (Tdomain%rank == 0 .and. trim(c_mode) == "free" .and. mod(nint(t / c_dt), 50) == 0) &
                write(*,'(a,es14.6,a,es16.8,a,i0)') "[carl] trace t = ", t, "  series = ", s, "  nload = ", c_nl
            !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
            !$acc& Tdomain%sdom%champs(1), Tdomain%sdom%champs(1)%Veloc, c_lidx, c_lf) private(idx)
            do d = 0, 2
                do l = 1, nl
                    idx = c_lidx(l)
                    Tdomain%sdom%champs(1)%Veloc(idx, d) = Tdomain%sdom%champs(1)%Veloc(idx, d) + s * c_lf(l, d)
                end do
            end do
        end if
        if (c_has_cb .and. lam_weight /= 0.0_fpp .and. nn > 0) then
            call cb_tmatvec_add(c_lam0, real(lam_weight, real64), Tdomain%sdom%champs(1)%Veloc)
        end if
    end subroutine force_full

    !! Linear response force on c_W0 -> c_W1 with ramp alpha * C_B^T p_vec (100% GPU-resident)
    subroutine force_W(Tdomain, p_vec, alpha, use_halo, add_to_fint)
        type(domain), intent(inout) :: Tdomain
        real(real64), intent(in) :: p_vec(0:), alpha
        logical, intent(in) :: use_halo, add_to_fint
        integer :: i, nn, idx, d, nh
        nn = Tdomain%sdom%nglltot
        nh = c_nhnodes
        if (nn > 0) then
            !$acc parallel loop collapse(2) async(1) present(c_W1, c_W1%Veloc)
            do d = 0, 2
                do idx = 0, nn
                    c_W1%Veloc(idx, d) = 0.0_fpp
                end do
            end do
            if (Tdomain%sdom%nbelem > 0) then
                if (Tdomain%sdom%aniso) then
                    call dispatch_forces_int_aniso(Tdomain%sdom, c_W0, c_W1)
                else
                    call dispatch_forces_int_iso(Tdomain%sdom, c_W0, c_W1)
                end if
            end if
            if (add_to_fint) then
                if (use_halo) then
                    !$acc parallel loop collapse(2) async(1) present(c_fint, c_W1, c_W1%Veloc, c_hnodes) private(idx)
                    do d = 0, 2
                        do i = 1, nh
                            idx = c_hnodes(i)
                            c_fint(idx, d) = c_fint(idx, d) + c_W1%Veloc(idx, d)
                        end do
                    end do
                else
                    !$acc parallel loop collapse(2) async(1) present(c_fint, c_W1, c_W1%Veloc)
                    do d = 0, 2
                        do idx = 0, nn - 1
                            c_fint(idx, d) = c_fint(idx, d) + c_W1%Veloc(idx, d)
                        end do
                    end do
                end if
            end if
        end if
        call comm_forces_solid_only(Tdomain, c_W1%Veloc)
        if (nn > 0) then
            call cb_tmatvec_add(p_vec, alpha, c_W1%Veloc)
        end if
    end subroutine force_W

    subroutine corrector_W(Tdomain, use_halo)
        type(domain), intent(in) :: Tdomain
        logical, intent(in) :: use_halo
        integer :: i, idx, d, nn, nh
        real(fpp) :: a, dt_loc
        nn = Tdomain%sdom%nglltot
        if (nn == 0) return
        dt_loc = c_dt
        nh = c_nhnodes
        if (use_halo) then
            !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%MassMat, &
            !$acc& c_W0, c_W0%Depla, c_W0%Veloc, c_W1, c_W1%Veloc, c_hnodes) private(idx, a)
            do d = 0, 2
                do i = 1, nh
                    idx = c_hnodes(i)
                    a = c_W1%Veloc(idx, d) * Tdomain%sdom%MassMat(idx)
                    c_W0%Veloc(idx, d) = c_W0%Veloc(idx, d) + dt_loc * a
                    c_W0%Depla(idx, d) = c_W0%Depla(idx, d) + dt_loc * c_W0%Veloc(idx, d)
                end do
            end do
        else
            !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%MassMat, &
            !$acc& c_W0, c_W0%Depla, c_W0%Veloc, c_W1, c_W1%Veloc) private(a)
            do d = 0, 2
                do idx = 0, nn - 1
                    a = c_W1%Veloc(idx, d) * Tdomain%sdom%MassMat(idx)
                    c_W0%Veloc(idx, d) = c_W0%Veloc(idx, d) + dt_loc * a
                    c_W0%Depla(idx, d) = c_W0%Depla(idx, d) + dt_loc * c_W0%Veloc(idx, d)
                end do
            end do
        end if
    end subroutine corrector_W

    subroutine free_macro(Tdomain, n, y_out)
        type(domain), intent(inout) :: Tdomain
        integer, intent(in) :: n
        real(real64), intent(out), optional :: y_out(0:)
        integer :: j
        real(fpp) :: lw, tj
        Tdomain%TimeD%rtime = real(n * c_m, fpp) * c_dt
        call Newmark_Corrector_S(Tdomain)
        do j = 1, c_m
            lw = 1.0_fpp - real(j, fpp) / real(c_m, fpp)
            tj = real(n * c_m + j, fpp) * c_dt
            call force_full(Tdomain, tj, n * c_m + j - 1, .true., lw, (j == c_m), .true.)
            if (j < c_m) then
                Tdomain%TimeD%rtime = tj
                call Newmark_Corrector_S(Tdomain)
            end if
        end do
        if (present(y_out)) then
            call collocated_velocity_band(Tdomain, Tdomain%sdom%champs(0), Tdomain%sdom%champs(1), y_out)
        end if
    end subroutine free_macro

    subroutine apply_macro(Tdomain, p_vec, y_out, use_halo, add_to_fint)
        type(domain), intent(inout) :: Tdomain
        real(real64), intent(in) :: p_vec(0:)
        real(real64), intent(out) :: y_out(0:)
        logical, intent(in) :: use_halo, add_to_fint
        integer :: i, j, idx, nn, d, nh
        nn = Tdomain%sdom%nglltot
        nh = c_nhnodes
        if (nn > 0) then
            if (use_halo) then
                !$acc parallel loop collapse(2) async(1) present(c_W0, c_W0%Depla, c_W0%Veloc, c_hnodes) private(idx)
                do d = 0, 2
                    do i = 1, nh
                        idx = c_hnodes(i)
                        c_W0%Depla(idx, d) = 0.0_fpp
                        c_W0%Veloc(idx, d) = 0.0_fpp
                    end do
                end do
                !$acc parallel loop async(1) present(c_W0, c_W0%Depla, c_W0%Veloc)
                do d = 0, 2
                    c_W0%Depla(nn, d) = 0.0_fpp
                    c_W0%Veloc(nn, d) = 0.0_fpp
                end do
            else
                !$acc parallel loop collapse(2) async(1) present(c_W0, c_W0%Depla, c_W0%Veloc)
                do d = 0, 2
                    do idx = 0, nn
                        c_W0%Depla(idx, d) = 0.0_fpp
                        c_W0%Veloc(idx, d) = 0.0_fpp
                    end do
                end do
            end if
        end if
        do j = 1, c_m
            call force_W(Tdomain, p_vec, real(j, real64) / real(c_m, real64), use_halo, (add_to_fint .and. j == c_m))
            if (j < c_m) call corrector_W(Tdomain, use_halo)
        end do
        call collocated_velocity_band(Tdomain, c_W0, c_W1, y_out)
    end subroutine apply_macro

    subroutine correct_macro(Tdomain, lam_vec, y_corr, stats)
        type(domain), intent(inout) :: Tdomain
        real(real64), intent(in) :: lam_vec(0:)
        real(real64), intent(out) :: y_corr(0:), stats(6)
        real(real64) :: y_tmp(0:c_L-1), loc_s(3), glob_s(3), loc_m(2), glob_m(2)
        real(real64) :: ekin, epot, bvx, maxu2, maxv2
        integer :: i, idx, nn, k, d, nh, nb, ierr
        real(fpp) :: u2, v2, m_i, ux, uy, uz, vx, vy, vz
        call apply_macro(Tdomain, lam_vec, y_tmp, .true., .true.)
        nn = Tdomain%sdom%nglltot
        nh = c_nhnodes
        nb = c_nband_loc
        if (nn > 0 .and. nh > 0) then
            !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
            !$acc& Tdomain%sdom%champs(0), Tdomain%sdom%champs(1), &
            !$acc& Tdomain%sdom%champs(0)%Depla, Tdomain%sdom%champs(0)%Veloc, Tdomain%sdom%champs(1)%Veloc, &
            !$acc& c_W0, c_W0%Depla, c_W0%Veloc, c_W1, c_W1%Veloc, c_hnodes) private(idx)
            do d = 0, 2
                do i = 1, nh
                    idx = c_hnodes(i)
                    Tdomain%sdom%champs(0)%Depla(idx, d) = Tdomain%sdom%champs(0)%Depla(idx, d) + c_W0%Depla(idx, d)
                    Tdomain%sdom%champs(0)%Veloc(idx, d) = Tdomain%sdom%champs(0)%Veloc(idx, d) + c_W0%Veloc(idx, d)
                    Tdomain%sdom%champs(1)%Veloc(idx, d) = Tdomain%sdom%champs(1)%Veloc(idx, d) + c_W1%Veloc(idx, d)
                end do
            end do
        end if
        c_lam0 = lam_vec
        call collocated_velocity(Tdomain)

        ! Gather corrected band velocity (~45 KB) and compute GPU energy reductions
        if (nb > 0) then
            !$acc parallel loop collapse(2) async(1) present(c_v, c_cb_lidx, c_cb_band_v) private(idx)
            do d = 0, 2
                do k = 1, nb
                    idx = c_cb_lidx(k)
                    c_cb_band_v(k, d) = c_v(idx, d)
                end do
            end do
        end if

        ekin = 0.0_real64; epot = 0.0_real64; maxu2 = 0.0_real64; maxv2 = 0.0_real64; bvx = 0.0_real64
        if (nn > 0) then
            !$acc parallel loop async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
            !$acc& Tdomain%sdom%champs(0), Tdomain%sdom%champs(0)%Depla, Tdomain%sdom%MassMat, &
            !$acc& c_v, c_fint, c_inv_mult) &
            !$acc& reduction(+:ekin, epot) reduction(max:maxu2, maxv2) &
            !$acc& private(ux, uy, uz, vx, vy, vz, u2, v2, m_i)
            do idx = 0, nn - 1
                ux = Tdomain%sdom%champs(0)%Depla(idx, 0)
                uy = Tdomain%sdom%champs(0)%Depla(idx, 1)
                uz = Tdomain%sdom%champs(0)%Depla(idx, 2)
                vx = c_v(idx, 0)
                vy = c_v(idx, 1)
                vz = c_v(idx, 2)
                u2 = ux*ux + uy*uy + uz*uz
                v2 = vx*vx + vy*vy + vz*vz
                m_i = 1.0_fpp / Tdomain%sdom%MassMat(idx)
                ekin = ekin + 0.5_real64 * c_inv_mult(idx) * m_i * v2
                epot = epot - 0.5_real64 * (ux*c_fint(idx, 0) + uy*c_fint(idx, 1) + uz*c_fint(idx, 2))
                if (u2 > maxu2) maxu2 = u2
                if (v2 > maxv2) maxv2 = v2
            end do
        end if
        !$acc wait(1)
        if (nb > 0) then
            !$acc update host(c_cb_band_v)
            do k = 1, nb
                if (c_cb_owned(k)) bvx = bvx + c_cb_band_v(k, 0)
            end do
        end if
        call cb_matvec_from_band(Tdomain, y_corr)

        loc_s = (/ ekin, epot, bvx /)
        loc_m = (/ maxu2, maxv2 /)
        call MPI_Allreduce(loc_s, glob_s, 3, MPI_DOUBLE_PRECISION, MPI_SUM, Tdomain%communicateur, ierr)
        call MPI_Allreduce(loc_m, glob_m, 2, MPI_DOUBLE_PRECISION, MPI_MAX, Tdomain%communicateur, ierr)
        stats(1) = glob_s(1)
        stats(2) = glob_s(2)
        stats(3) = glob_s(3) / real(max(c_nband_glob, 1_int32), real64)
        stats(4) = sqrt(glob_m(1))
        stats(5) = sqrt(glob_m(2))
        stats(6) = glob_s(1) + glob_s(2)
    end subroutine correct_macro

    !! C_B * (V^{m-1/2} + dt/2 M^-1 F_m) gathered on GPU -> 45 KB host copy -> SpMV
    subroutine collocated_velocity_band(Tdomain, f0, f1, y_out)
        type(domain), intent(in) :: Tdomain
        type(champssolid), intent(in) :: f0, f1
        real(real64), intent(out) :: y_out(0:)
        integer :: k, d, idx, nb
        real(fpp) :: half_dt
        nb = c_nband_loc
        half_dt = 0.5_fpp * c_dt
        if (nb > 0) then
            !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%MassMat, &
            !$acc& f0, f0%Veloc, f1, f1%Veloc, c_cb_lidx, c_cb_band_v) private(idx)
            do d = 0, 2
                do k = 1, nb
                    idx = c_cb_lidx(k)
                    c_cb_band_v(k, d) = f0%Veloc(idx, d) + half_dt * Tdomain%sdom%MassMat(idx) * f1%Veloc(idx, d)
                end do
            end do
            !$acc wait(1)
            !$acc update host(c_cb_band_v)
        end if
        call cb_matvec_from_band(Tdomain, y_out)
    end subroutine collocated_velocity_band

    subroutine collocated_velocity(Tdomain)
        type(domain), intent(in) :: Tdomain
        integer :: d, idx, nn
        real(fpp) :: half_dt
        nn = Tdomain%sdom%nglltot
        if (nn == 0) return
        half_dt = 0.5_fpp * c_dt
        !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%MassMat, &
        !$acc& Tdomain%sdom%champs, Tdomain%sdom%champs(0), Tdomain%sdom%champs(1), &
        !$acc& Tdomain%sdom%champs(0)%Veloc, Tdomain%sdom%champs(1)%Veloc, c_v)
        do d = 0, 2
            do idx = 0, nn - 1
                c_v(idx, d) = Tdomain%sdom%champs(0)%Veloc(idx, d) &
                    + half_dt * Tdomain%sdom%MassMat(idx) * Tdomain%sdom%champs(1)%Veloc(idx, d)
            end do
        end do
    end subroutine collocated_velocity

    subroutine write_state(Tdomain, n)
        type(domain), intent(in) :: Tdomain
        integer, intent(in) :: n
        character(len=1200) :: fname
        integer :: u, idx, nn
        nn = Tdomain%sdom%nglltot
        if (c_acc_up .and. nn > 0) then
            !$acc wait(1)
            !$acc update host(Tdomain%sdom%champs(0)%Depla, c_v)
        end if
        write(fname, '(a,"/state_",i0,"_r",i0,".txt")') trim(c_out), n * c_m, Tdomain%rank
        open(newunit=u, file=trim(fname), status="replace", action="write")
        do idx = 0, nn - 1
            write(u, '(3es24.16,6es24.16)') c_xyz(:, idx), Tdomain%sdom%champs(0)%Depla(idx, :), c_v(idx, :)
        end do
        close(u)
    end subroutine write_state

    ! -------------------------------------------------- start-up self-tests (GPU-resident)
    subroutine self_test(Tdomain)
        type(domain), intent(inout) :: Tdomain
        real(real64) :: loc, glob
        integer :: nn, idx, d, ierr
        nn = Tdomain%sdom%nglltot
        loc = 0.0_real64
        if (nn > 0) then
            !$acc parallel loop async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
            !$acc& Tdomain%sdom%champs(0), Tdomain%sdom%champs(0)%Depla, c_xyz)
            do idx = 0, nn - 1
                Tdomain%sdom%champs(0)%Depla(idx, 0) = c_xyz(0, idx)**2 + c_xyz(1, idx) * c_xyz(2, idx)
                Tdomain%sdom%champs(0)%Depla(idx, 1) = 0.0_fpp
                Tdomain%sdom%champs(0)%Depla(idx, 2) = 0.0_fpp
            end do
        end if
        call force_full(Tdomain, 0.0_fpp, 0, .false., 0.0_fpp, .false., .false.)
        if (nn > 0) then
            !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
            !$acc& Tdomain%sdom%champs(1), Tdomain%sdom%champs(1)%Veloc) reduction(+:loc)
            do d = 0, 2
                do idx = 0, nn - 1
                    loc = loc + real(Tdomain%sdom%champs(1)%Veloc(idx, d), real64)**2
                end do
            end do
            !$acc wait(1)
        end if
        call MPI_Allreduce(loc, glob, 1, MPI_DOUBLE_PRECISION, MPI_SUM, Tdomain%communicateur, ierr)
        if (Tdomain%rank == 0) write(*,'(a,es12.4,a,i0)') "[carl] self-test ||K u|| = ", sqrt(glob), &
            " for a non-affine u, ngll = ", Tdomain%sdom%ngll
        if (.not. (glob > 0)) call carl_die(Tdomain, "internal forces are zero: no force kernel for this ngll")
    end subroutine self_test

    subroutine stability_check(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: it, d, n, idx, ierr
        real(real64) :: loc1, loc2, loc(2), glob(2), lam, dtc, inv_nrm, fv, uv, m_i
        n = Tdomain%sdom%nglltot
        if (n > 0) then
            call random_number(Tdomain%sdom%champs(0)%Depla(0:n-1, :))
            !$acc update device(Tdomain%sdom%champs(0)%Depla)
        end if
        lam = 0.0_real64
        do it = 1, 60
            call force_full(Tdomain, 0.0_fpp, 0, .false., 0.0_fpp, .false., .false.)
            loc1 = 0.0_real64; loc2 = 0.0_real64
            if (n > 0) then
                !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%MassMat, &
                !$acc& Tdomain%sdom%champs, Tdomain%sdom%champs(0), Tdomain%sdom%champs(1), &
                !$acc& Tdomain%sdom%champs(0)%Depla, Tdomain%sdom%champs(1)%Veloc) &
                !$acc& reduction(+:loc1, loc2) private(fv, uv, m_i)
                do d = 0, 2
                    do idx = 0, n - 1
                        fv = -Tdomain%sdom%MassMat(idx) * Tdomain%sdom%champs(1)%Veloc(idx, d)
                        Tdomain%sdom%champs(1)%Veloc(idx, d) = fv
                        uv = Tdomain%sdom%champs(0)%Depla(idx, d)
                        m_i = 1.0_fpp / Tdomain%sdom%MassMat(idx)
                        loc1 = loc1 + fv * fv * m_i
                        loc2 = loc2 + uv * uv * m_i
                    end do
                end do
                !$acc wait(1)
            end if
            loc = (/ loc1, loc2 /)
            call MPI_Allreduce(loc, glob, 2, MPI_DOUBLE_PRECISION, MPI_SUM, Tdomain%communicateur, ierr)
            lam = sqrt(glob(1) / glob(2))
            inv_nrm = 1.0_real64 / sqrt(glob(1))
            if (n > 0) then
                !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
                !$acc& Tdomain%sdom%champs(0), Tdomain%sdom%champs(1), &
                !$acc& Tdomain%sdom%champs(0)%Depla, Tdomain%sdom%champs(1)%Veloc)
                do d = 0, 2
                    do idx = 0, n - 1
                        Tdomain%sdom%champs(0)%Depla(idx, d) = Tdomain%sdom%champs(1)%Veloc(idx, d) * inv_nrm
                    end do
                end do
            end if
        end do
        !$acc wait(1)
        dtc = 2.0_real64 / sqrt(lam)
        if (Tdomain%rank == 0) write(*,'(a,es12.4,a,es12.4,a,f6.3)') "[carl] stability: lambda_max(M^-1 K) = ", lam, &
            ", dt_crit = ", dtc, ", dt / dt_crit = ", c_dt / dtc
        if (c_dt > 0.95_fpp * dtc) call carl_die(Tdomain, "dt too large for the leapfrog (dt > 0.95 dt_crit)")
    end subroutine stability_check

    ! -------------------------------------------------- mode: apply_test (A2)
    subroutine run_apply_test(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: u, iv
        integer(int32) :: nvec, Lin
        real(real64), allocatable :: P(:,:), Y(:,:), yh(:), yf(:)
        real(real64) :: err, ref, worst
        real(8) :: t0, t_h, t_f

        open(newunit=u, file=trim(c_apply_in), status="old", action="read", access="stream", form="unformatted")
        read(u) nvec, Lin
        if (Lin /= c_L) call carl_die(Tdomain, "apply_in L does not match C_B L")
        allocate(P(0:c_L-1, nvec), Y(0:c_L-1, nvec), yh(0:c_L-1), yf(0:c_L-1))
        read(u) P
        close(u)

        worst = 0.0_real64; t_h = 0.0d0; t_f = 0.0d0
        do iv = 1, nvec
            t0 = MPI_Wtime()
            call apply_macro(Tdomain, P(:, iv), yh, .true., .false.)
            t_h = t_h + (MPI_Wtime() - t0)
            t0 = MPI_Wtime()
            call apply_macro(Tdomain, P(:, iv), yf, .false., .false.)
            t_f = t_f + (MPI_Wtime() - t0)
            err = sqrt(sum((yh - yf)**2))
            ref = sqrt(sum(yf**2))
            if (ref > 0) err = err / ref
            if (err > worst) worst = err
            Y(:, iv) = yh
            if (Tdomain%rank == 0) write(*,'(a,i0,a,es11.3,a,es11.3)') &
                "[carl] apply_test vec ", iv, ": ||y_halo - y_full|| / ||y_full|| = ", err, ", ||y|| = ", ref
        end do
        if (Tdomain%rank == 0) then
            write(*,'(a,es11.3,a,f8.4,a,f8.4,a)') "[carl] apply_test worst halo diff = ", worst, &
                "  (halo ", t_h, " s vs full ", t_f, " s)"
            open(newunit=u, file=trim(c_apply_out), status="replace", action="write", access="stream", form="unformatted")
            write(u) nvec, c_L
            write(u) Y
            close(u)
        end if
        if (worst > 1e-12_real64) call carl_die(Tdomain, "halo APPLY differs from full-B APPLY")
    end subroutine run_apply_test

    ! -------------------------------------------------- mode: probe_hb
    subroutine run_probe_hb(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: c0, c1, ncols, col, u
        real(real64), allocatable :: e_col(:), y_out(:), cols(:,:)
        real(8) :: t0, dt_el
        c0 = max(1, c_probe_c0)
        if (c_probe_c1 <= 0) then
            c1 = int(c_L)
        else
            c1 = min(int(c_L), c_probe_c1)
        end if
        if (c0 > c1) call carl_die(Tdomain, "probe_cols empty range")
        ncols = c1 - c0 + 1
        allocate(e_col(0:c_L-1), y_out(0:c_L-1))
        e_col = 0.0_real64
        if (Tdomain%rank == 0) then
            allocate(cols(0:c_L-1, ncols))
            write(*,'(a,i0,a,i0,a,i0,a,es16.8)') "[carl] probe_hb: cols ", c0, "..", c1, &
                " / ", c_L, ", cb_checksum = ", c_cb_checksum
        end if
        t0 = MPI_Wtime()
        do col = c0, c1
            e_col(col - 1) = 1.0_real64
            call apply_macro(Tdomain, e_col, y_out, .true., .false.)
            e_col(col - 1) = 0.0_real64
            if (Tdomain%rank == 0) then
                cols(:, col - c0 + 1) = y_out
                if (mod(col - c0 + 1, 250) == 0 .or. col == c1) then
                    dt_el = MPI_Wtime() - t0
                    write(*,'(a,i0,a,i0,a,f7.2,a,f6.4,a)') "[carl] probe_hb: ", col - c0 + 1, "/", ncols, &
                        " done in ", dt_el, " s (", dt_el / real(col - c0 + 1, 8), " s/col)"
                    flush(6)
                end if
            end if
        end do
        if (Tdomain%rank == 0) then
            open(newunit=u, file=trim(c_probe_out), status="replace", action="write", access="stream", form="unformatted")
            write(u) HB_MAGIC, c_L, int(c_m, int32), int(Tdomain%sdom%ngll, int32), &
                int(Tdomain%nb_procs, int32), c_nband_glob, int(c0, int32), int(c1, int32)
            write(u) real(c_dt, real64), c_cb_checksum
            write(u) cols
            close(u)
            write(*,'(a,i0,a,i0,2a)') "[carl] probe_hb: wrote ", c_L, " x ", ncols, " -> ", trim(c_probe_out)
        end if
    end subroutine run_probe_hb

    ! -------------------------------------------------- GPU band & halo strain monitor
    subroutine init_strain_monitor(Tdomain)
        type(domain), intent(in) :: Tdomain
        character(len=1200) :: fname
        if (.not. c_strain_mon .or. .not. c_has_halo) return
        if (Tdomain%rank == 0) then
            write(fname, '(a,"/strain_envelope.dat")') trim(c_out)
            open(newunit=c_strain_unit, file=trim(fname), status="replace", action="write")
            write(c_strain_unit, '(a)') "# step t band_gamma_oct band_eps_max halo_gamma_oct halo_eps_max"
            write(*,'(2a,es11.3)') "[carl] strain_monitor active -> ", trim(fname), c_strain_limit
        end if
    end subroutine init_strain_monitor

    pure real(real64) function max_principal_strain(exx, eyy, ezz, exy, eyz, ezx) result(emax)
        !$acc routine seq
        real(real64), intent(in) :: exx, eyy, ezz, exy, eyz, ezx
        real(real64) :: q, p1, p2, p, r, phi, detB, b00, b11, b22, b01, b12, b02
        real(real64) :: eig1, eig2, eig3
        real(real64), parameter :: PI = 3.14159265358979323846_real64
        p1 = exy*exy + ezx*ezx + eyz*eyz
        if (p1 == 0.0_real64) then
            emax = max(abs(exx), abs(eyy), abs(ezz))
            return
        end if
        q = (exx + eyy + ezz) / 3.0_real64
        p2 = (exx - q)**2 + (eyy - q)**2 + (ezz - q)**2 + 2.0_real64 * p1
        p = sqrt(p2 / 6.0_real64)
        if (p <= 1e-30_real64) then
            emax = abs(q)
            return
        end if
        b00 = (exx - q) / p; b11 = (eyy - q) / p; b22 = (ezz - q) / p
        b01 = exy / p; b12 = eyz / p; b02 = ezx / p
        detB = b00*(b11*b22 - b12*b12) - b01*(b01*b22 - b12*b02) + b02*(b01*b12 - b11*b02)
        r = max(-1.0_real64, min(1.0_real64, 0.5_real64 * detB))
        phi = acos(r) / 3.0_real64
        eig1 = q + 2.0_real64 * p * cos(phi)
        eig3 = q + 2.0_real64 * p * cos(phi + 2.0_real64 * PI / 3.0_real64)
        eig2 = 3.0_real64 * q - eig1 - eig3
        emax = max(abs(eig1), abs(eig2), abs(eig3))
    end function max_principal_strain

    subroutine write_strain_monitor(Tdomain, step_n, t_cur)
        type(domain), intent(in) :: Tdomain
        integer, intent(in) :: step_n
        real(fpp), intent(in) :: t_cur
        integer :: ngll, nhe, e_idx, lnum, bnum, ee, i, j, k, ll, ind, is_b, ierr
        real(fpp) :: dux_xi, dux_et, dux_ze, duy_xi, duy_et, duy_ze, duz_xi, duz_et, duz_ze
        real(fpp) :: j00, j01, j02, j10, j11, j12, j20, j21, j22, hp
        real(real64) :: dux_dx, dux_dy, dux_dz, duy_dx, duy_dy, duy_dz, duz_dx, duz_dy, duz_dz
        real(real64) :: exx, eyy, ezz, exy, eyz, ezx, goct, emax
        real(real64) :: b_goct, b_emax, h_goct, h_emax
        real(real64) :: loc_m(4), glob_m(4)
        if (.not. c_strain_mon .or. .not. c_has_halo) return
        b_goct = 0.0_real64; b_emax = 0.0_real64; h_goct = 0.0_real64; h_emax = 0.0_real64
        nhe = c_nhelem
        if (Tdomain%sdom%nglltot > 0 .and. nhe > 0) then
            ngll = Tdomain%sdom%ngll
            !$acc parallel loop collapse(4) async(1) &
            !$acc& present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, Tdomain%sdom%champs(0), &
            !$acc& Tdomain%sdom%champs(0)%Depla, Tdomain%sdom%hprime, Tdomain%sdom%m_Idom, Tdomain%sdom%m_InvGrad, &
            !$acc& c_helem_lnum, c_helem_is_band) &
            !$acc& reduction(max:b_goct, b_emax, h_goct, h_emax) &
            !$acc& private(lnum, bnum, ee, is_b, ll, ind, hp, &
            !$acc& dux_xi, dux_et, dux_ze, duy_xi, duy_et, duy_ze, duz_xi, duz_et, duz_ze, &
            !$acc& j00, j01, j02, j10, j11, j12, j20, j21, j22, &
            !$acc& dux_dx, dux_dy, dux_dz, duy_dx, duy_dy, duy_dz, duz_dx, duz_dy, duz_dz, &
            !$acc& exx, eyy, ezz, exy, eyz, ezx, goct, emax)
            do e_idx = 1, nhe
                do k = 0, ngll - 1
                    do j = 0, ngll - 1
                        do i = 0, ngll - 1
                            lnum = c_helem_lnum(e_idx)
                            is_b = c_helem_is_band(e_idx)
                            bnum = lnum / VCHUNK
                            ee   = mod(lnum, VCHUNK)
                            dux_xi = 0.0_fpp; dux_et = 0.0_fpp; dux_ze = 0.0_fpp
                            duy_xi = 0.0_fpp; duy_et = 0.0_fpp; duy_ze = 0.0_fpp
                            duz_xi = 0.0_fpp; duz_et = 0.0_fpp; duz_ze = 0.0_fpp
                            do ll = 0, ngll - 1
                                ind = Tdomain%sdom%Idom_(ll, j, k, bnum, ee)
                                hp  = Tdomain%sdom%hprime(ll, i)
                                dux_xi = dux_xi + Tdomain%sdom%champs(0)%Depla(ind, 0) * hp
                                duy_xi = duy_xi + Tdomain%sdom%champs(0)%Depla(ind, 1) * hp
                                duz_xi = duz_xi + Tdomain%sdom%champs(0)%Depla(ind, 2) * hp

                                ind = Tdomain%sdom%Idom_(i, ll, k, bnum, ee)
                                hp  = Tdomain%sdom%hprime(ll, j)
                                dux_et = dux_et + Tdomain%sdom%champs(0)%Depla(ind, 0) * hp
                                duy_et = duy_et + Tdomain%sdom%champs(0)%Depla(ind, 1) * hp
                                duz_et = duz_et + Tdomain%sdom%champs(0)%Depla(ind, 2) * hp

                                ind = Tdomain%sdom%Idom_(i, j, ll, bnum, ee)
                                hp  = Tdomain%sdom%hprime(ll, k)
                                dux_ze = dux_ze + Tdomain%sdom%champs(0)%Depla(ind, 0) * hp
                                duy_ze = duy_ze + Tdomain%sdom%champs(0)%Depla(ind, 1) * hp
                                duz_ze = duz_ze + Tdomain%sdom%champs(0)%Depla(ind, 2) * hp
                            end do
                            j00 = Tdomain%sdom%InvGrad_(0, 0, i, j, k, bnum, ee)
                            j01 = Tdomain%sdom%InvGrad_(0, 1, i, j, k, bnum, ee)
                            j02 = Tdomain%sdom%InvGrad_(0, 2, i, j, k, bnum, ee)
                            j10 = Tdomain%sdom%InvGrad_(1, 0, i, j, k, bnum, ee)
                            j11 = Tdomain%sdom%InvGrad_(1, 1, i, j, k, bnum, ee)
                            j12 = Tdomain%sdom%InvGrad_(1, 2, i, j, k, bnum, ee)
                            j20 = Tdomain%sdom%InvGrad_(2, 0, i, j, k, bnum, ee)
                            j21 = Tdomain%sdom%InvGrad_(2, 1, i, j, k, bnum, ee)
                            j22 = Tdomain%sdom%InvGrad_(2, 2, i, j, k, bnum, ee)
                            dux_dx = dux_xi*j00 + dux_et*j01 + dux_ze*j02
                            dux_dy = dux_xi*j10 + dux_et*j11 + dux_ze*j12
                            dux_dz = dux_xi*j20 + dux_et*j21 + dux_ze*j22
                            duy_dx = duy_xi*j00 + duy_et*j01 + duy_ze*j02
                            duy_dy = duy_xi*j10 + duy_et*j11 + duy_ze*j12
                            duy_dz = duy_xi*j20 + duy_et*j21 + duy_ze*j22
                            duz_dx = duz_xi*j00 + duz_et*j01 + duz_ze*j02
                            duz_dy = duz_xi*j10 + duz_et*j11 + duz_ze*j12
                            duz_dz = duz_xi*j20 + duz_et*j21 + duz_ze*j22
                            exx = dux_dx; eyy = duy_dy; ezz = duz_dz
                            exy = 0.5_real64 * (dux_dy + duy_dx)
                            eyz = 0.5_real64 * (duy_dz + duz_dy)
                            ezx = 0.5_real64 * (duz_dx + dux_dz)
                            goct = (2.0_real64 / 3.0_real64) * sqrt( &
                                (exx - eyy)**2 + (eyy - ezz)**2 + (ezz - exx)**2 &
                                + 6.0_real64 * (exy*exy + eyz*eyz + ezx*ezx) )
                            emax = max_principal_strain(exx, eyy, ezz, exy, eyz, ezx)
                            if (goct > h_goct) h_goct = goct
                            if (emax > h_emax) h_emax = emax
                            if (is_b == 1) then
                                if (goct > b_goct) b_goct = goct
                                if (emax > b_emax) b_emax = emax
                            end if
                        end do
                    end do
                end do
            end do
            !$acc wait(1)
        end if
        loc_m = (/ b_goct, b_emax, h_goct, h_emax /)
        call MPI_Allreduce(loc_m, glob_m, 4, MPI_DOUBLE_PRECISION, MPI_MAX, Tdomain%communicateur, ierr)
        if (Tdomain%rank == 0) then
            write(c_strain_unit, '(i6,es16.8,4es18.9)') step_n, t_cur, glob_m
            flush(c_strain_unit)
            if (c_strain_limit > 0.0_real64 .and. (glob_m(1) > c_strain_limit .or. glob_m(3) > c_strain_limit)) then
                write(*,'(a,i0,a,es11.3,a,es11.3,a,es11.3)') "[carl] STRAIN GATE EXCEEDED at step ", step_n, &
                    ": band_goct=", glob_m(1), " halo_goct=", glob_m(3), " > limit=", c_strain_limit
            end if
        end if
    end subroutine write_strain_monitor

    ! -------------------------------------------------- Zero-Matrix-Storage Bielak DRM
    subroutine init_drm(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: u, ios, nt, i, j, k, n, nn, ne, ngll, bnum, ee, idx, ie, ierr
        integer :: loc_cnt(3), glob_cnt(3)
        real(real64) :: vals(10), xc, yc, zc, inv_n3, u_rb(0:8,0:8,0:8,0:2), ku_rb(0:8,0:8,0:8,0:2), rb_err, rb_max
        character(len=512) :: line
        logical, allocatable :: elem_int(:), node_int(:), node_ext(:), is_b(:)
        logical :: hit_b

        ngll = Tdomain%sdom%ngll
        nn   = Tdomain%sdom%nglltot
        ne   = Tdomain%n_elem
        if (ngll > 9) call carl_die(Tdomain, "DRM supports ngll <= 9")

        ! 1. Read 10-column free-surface table (t ux uy uz vx vy vz ax ay az)
        open(newunit=u, file=trim(c_drm_file), status="old", action="read", iostat=ios)
        if (ios /= 0) call carl_die(Tdomain, "cannot open drm_file: "//trim(c_drm_file))
        nt = 0
        do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
            nt = nt + 1
        end do
        if (nt < 2) call carl_die(Tdomain, "drm_file has fewer than 2 samples")
        c_drm_nt = nt
        allocate(c_drm_u(0:2, nt), c_drm_v(0:2, nt), c_drm_a(0:2, nt))
        rewind(u)
        i = 0
        do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
            read(line, *) vals
            i = i + 1
            if (i == 1) c_drm_t0_tab = vals(1)
            if (i == 2) c_drm_dt_tab = vals(1) - c_drm_t0_tab
            c_drm_u(:, i) = vals(2:4)
            c_drm_v(:, i) = vals(5:7)
            c_drm_a(:, i) = vals(8:10)
        end do
        close(u)
        if (c_drm_dt_tab <= 0.0_real64) call carl_die(Tdomain, "non-positive dt in drm_file")

        ! 2. Topological interior / exterior / Gamma_b partition (MPI-synchronized)
        allocate(elem_int(0:max(ne-1,0)), node_int(0:max(nn-1,0)), node_ext(0:max(nn-1,0)), is_b(0:max(nn-1,0)))
        allocate(c_drm_node_int(0:max(nn-1,0)))
        elem_int = .false.; node_int = .false.; node_ext = .false.; is_b = .false.; c_drm_node_int = 0
        inv_n3 = 1.0_real64 / real(ngll * ngll * ngll, real64)

        do n = 0, ne - 1
            if (Tdomain%specel(n)%domain /= DM_SOLID_CG) cycle
            bnum = Tdomain%specel(n)%lnum / VCHUNK
            ee   = mod(Tdomain%specel(n)%lnum, VCHUNK)
            xc = 0.0_real64; yc = 0.0_real64; zc = 0.0_real64
            do k = 0, ngll - 1
                do j = 0, ngll - 1
                    do i = 0, ngll - 1
                        idx = Tdomain%sdom%Idom_(i, j, k, bnum, ee)
                        xc = xc + real(c_xyz(0, idx), real64)
                        yc = yc + real(c_xyz(1, idx), real64)
                        zc = zc + real(c_xyz(2, idx), real64)
                    end do
                end do
            end do
            xc = xc * inv_n3; yc = yc * inv_n3; zc = zc * inv_n3
            if (xc > c_drm_box(1) .and. xc < c_drm_box(2) .and. &
                yc > c_drm_box(3) .and. yc < c_drm_box(4) .and. &
                zc > c_drm_box(5)) then
                elem_int(n) = .true.
            end if
            do k = 0, ngll - 1
                do j = 0, ngll - 1
                    do i = 0, ngll - 1
                        idx = Tdomain%sdom%Idom_(i, j, k, bnum, ee)
                        if (idx < nn) then
                            if (elem_int(n)) then
                                node_int(idx) = .true.
                            else
                                node_ext(idx) = .true.
                            end if
                        end if
                    end do
                end do
            end do
        end do

        ! Synchronize node_int and node_ext across MPI rank boundaries
        if (nn > 0) then
            Tdomain%sdom%champs(1)%Veloc = 0.0_fpp
            do idx = 0, nn - 1
                if (node_int(idx)) Tdomain%sdom%champs(1)%Veloc(idx, 0) = 1.0_fpp
                if (node_ext(idx)) Tdomain%sdom%champs(1)%Veloc(idx, 1) = 1.0_fpp
            end do
        end if
        call comm_forces_solid_only(Tdomain, Tdomain%sdom%champs(1)%Veloc)
        if (nn > 0) then
            do idx = 0, nn - 1
                if (Tdomain%sdom%champs(1)%Veloc(idx, 0) > 0.5_fpp) node_int(idx) = .true.
                if (Tdomain%sdom%champs(1)%Veloc(idx, 1) > 0.5_fpp) node_ext(idx) = .true.
                is_b(idx) = (node_int(idx) .and. node_ext(idx))
                if (node_int(idx)) c_drm_node_int(idx) = 1
            end do
            Tdomain%sdom%champs(1)%Veloc = 0.0_fpp
        end if

        ! 3. Collect local DRM-layer elements (exterior elements touching Gamma_b)
        c_ndrm = 0
        do n = 0, ne - 1
            if (Tdomain%specel(n)%domain /= DM_SOLID_CG) cycle
            if (elem_int(n)) cycle
            bnum = Tdomain%specel(n)%lnum / VCHUNK
            ee   = mod(Tdomain%specel(n)%lnum, VCHUNK)
            hit_b = .false.
            chk_b: do k = 0, ngll - 1
                do j = 0, ngll - 1
                    do i = 0, ngll - 1
                        idx = Tdomain%sdom%Idom_(i, j, k, bnum, ee)
                        if (idx < nn .and. is_b(idx)) then
                            hit_b = .true.; exit chk_b
                        end if
                    end do
                end do
            end do chk_b
            if (hit_b) c_ndrm = c_ndrm + 1
        end do

        allocate(c_drm_lnum(max(c_ndrm, 1)))
        allocate(c_drm_is_b(0:ngll-1, 0:ngll-1, 0:ngll-1, max(c_ndrm, 1)))
        c_drm_lnum = 0; c_drm_is_b = 0

        ie = 0
        do n = 0, ne - 1
            if (Tdomain%specel(n)%domain /= DM_SOLID_CG) cycle
            if (elem_int(n)) cycle
            bnum = Tdomain%specel(n)%lnum / VCHUNK
            ee   = mod(Tdomain%specel(n)%lnum, VCHUNK)
            hit_b = .false.
            chk_b2: do k = 0, ngll - 1
                do j = 0, ngll - 1
                    do i = 0, ngll - 1
                        idx = Tdomain%sdom%Idom_(i, j, k, bnum, ee)
                        if (idx < nn .and. is_b(idx)) then
                            hit_b = .true.; exit chk_b2
                        end if
                    end do
                end do
            end do chk_b2
            if (.not. hit_b) cycle
            ie = ie + 1
            c_drm_lnum(ie) = Tdomain%specel(n)%lnum
            do k = 0, ngll - 1
                do j = 0, ngll - 1
                    do i = 0, ngll - 1
                        idx = Tdomain%sdom%Idom_(i, j, k, bnum, ee)
                        if (idx < nn .and. is_b(idx)) c_drm_is_b(i, j, k, ie) = 1
                    end do
                end do
            end do
        end do

        ! Self-test: rigid translation (1, 2, 3) on first local DRM element gives K^(e) u == 0
        rb_err = 0.0_real64
        if (c_ndrm > 0) then
            bnum = c_drm_lnum(1) / VCHUNK
            ee   = mod(c_drm_lnum(1), VCHUNK)
            u_rb = 0.0_real64
            u_rb(0:ngll-1, 0:ngll-1, 0:ngll-1, 0) = 1.0_real64
            u_rb(0:ngll-1, 0:ngll-1, 0:ngll-1, 1) = 2.0_real64
            u_rb(0:ngll-1, 0:ngll-1, 0:ngll-1, 2) = 3.0_real64
            call drm_elem_Ku(Tdomain%sdom, ngll, bnum, ee, u_rb, ku_rb)
            rb_err = maxval(abs(ku_rb(0:ngll-1, 0:ngll-1, 0:ngll-1, :))) / &
                     max(real(Tdomain%sdom%props(ee, 0, 0, 0, cMu, bnum), real64), 1.0_real64)
        end if
        call MPI_Allreduce(rb_err, rb_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, Tdomain%communicateur, ierr)

        loc_cnt = (/ count(elem_int), c_ndrm, count(is_b) /)
        call MPI_Allreduce(loc_cnt, glob_cnt, 3, MPI_INTEGER, MPI_SUM, Tdomain%communicateur, ierr)
        if (Tdomain%rank == 0) then
            write(*,'(a,a,a,i0,a,i0,a,i0,a,i0,a,es10.2,a,i0)') &
                "[carl-DRM] mode=", trim(c_drm_mode), ", 2d=", c_drm_2d, &
                ", int_elems=", glob_cnt(1), ", drm_elems=", glob_cnt(2), &
                ", Gamma_b_rnodes=", glob_cnt(3), ", RB_check=", rb_max, ", nt=", c_drm_nt
        end if
        if (glob_cnt(2) == 0) call carl_die(Tdomain, "DRM found 0 layer elements (check drm_box!)")
        if (rb_max > 1e-10_real64) call carl_die(Tdomain, "DRM element K*u_rigid self-test failed!")
    end subroutine init_drm

    !! C^2-smooth Quintic Hermite interpolation of tabulated free-surface u(t)
    pure real(real64) function drm_interp_u(comp, tau, nt, t0_tab, dt_tab, du, dv, da) result(uval)
        !$acc routine seq
        integer, intent(in) :: comp, nt
        real(real64), intent(in) :: tau, t0_tab, dt_tab
        real(real64), intent(in) :: du(0:2, nt), dv(0:2, nt), da(0:2, nt)
        integer :: i0
        real(real64) :: h, s, s2, s3, s4, s5, h00, h10, h20, h01, h11, h21
        if (tau <= t0_tab) then
            uval = 0.0_real64
            return
        end if
        h = dt_tab
        i0 = int((tau - t0_tab) / h) + 1
        if (i0 >= nt) then
            uval = du(comp, nt)
            return
        end if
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
    end function drm_interp_u

    !! Exact 1D undamped flat-halfspace vertically incident + surface-reflected displacement
    pure subroutine drm_eval_u0(z, t, zsurf, vp, vs, tshift, mode2d, nt, t0_tab, dt_tab, du, dv, da, u0)
        !$acc routine seq
        real(real64), intent(in) :: z, t, zsurf, vp, vs, tshift, t0_tab, dt_tab
        integer, intent(in) :: mode2d, nt
        real(real64), intent(in) :: du(0:2, nt), dv(0:2, nt), da(0:2, nt)
        real(real64), intent(out) :: u0(0:2)
        real(real64) :: dz, ts, tp
        dz = zsurf - z
        ts = dz / vs
        tp = dz / vp
        if (mode2d == 2) then
            u0(0) = 0.0_real64
        else
            u0(0) = 0.5_real64 * (drm_interp_u(0, t - tshift + ts, nt, t0_tab, dt_tab, du, dv, da) + &
                                  drm_interp_u(0, t - tshift - ts, nt, t0_tab, dt_tab, du, dv, da))
        end if
        if (mode2d == 1) then
            u0(1) = 0.0_real64
            u0(2) = 0.0_real64
        else
            u0(1) = 0.5_real64 * (drm_interp_u(1, t - tshift + ts, nt, t0_tab, dt_tab, du, dv, da) + &
                                  drm_interp_u(1, t - tshift - ts, nt, t0_tab, dt_tab, du, dv, da))
            u0(2) = 0.5_real64 * (drm_interp_u(2, t - tshift + tp, nt, t0_tab, dt_tab, du, dv, da) + &
                                  drm_interp_u(2, t - tshift - tp, nt, t0_tab, dt_tab, du, dv, da))
        end if
    end subroutine drm_eval_u0

    !! Matrix-free element stiffness evaluation: Ku = +K^(e) u_loc (identical to SEM3D calcul_forces_iso)
    subroutine drm_elem_Ku(dom, ngll, bnum, ee, u_loc, Ku)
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
                    Ku(i, j, k, 0) = 0.0_real64
                    Ku(i, j, k, 1) = 0.0_real64
                    Ku(i, j, k, 2) = 0.0_real64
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
                    sxy = xmu * (dxy + dyx)
                    sxz = xmu * (dxz + dzx)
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
    end subroutine drm_elem_Ku

    !! Inject zero-matrix-storage Bielak DRM forces P_b = -K_be u0_e, P_e = +K_eb u0_b
    subroutine add_drm_forces(Tdomain, t_cur)
        type(domain), intent(inout) :: Tdomain
        real(real64), intent(in) :: t_cur
        integer :: ie, ngll, ndrm, lnum, bnum, ee, i, j, k, idx, mode2d, nt
        real(real64) :: zsurf, vp, vs, tshift, t0_tab, dt_tab
        real(real64) :: u0(0:2)
        real(real64) :: u_ext(0:8, 0:8, 0:8, 0:2), u_bnd(0:8, 0:8, 0:8, 0:2)
        real(real64) :: ku_ext(0:8, 0:8, 0:8, 0:2), ku_bnd(0:8, 0:8, 0:8, 0:2)
        if (c_ndrm <= 0) return
        ngll   = Tdomain%sdom%ngll
        ndrm   = c_ndrm
        mode2d = c_drm_2d
        nt     = c_drm_nt
        zsurf  = c_drm_zsurf
        vp     = c_drm_vp
        vs     = c_drm_vs
        tshift = c_drm_tshift
        t0_tab = c_drm_t0_tab
        dt_tab = c_drm_dt_tab
        !$acc parallel loop async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
        !$acc& Tdomain%sdom%champs(1), Tdomain%sdom%champs(1)%Veloc, Tdomain%sdom%m_Idom, &
        !$acc& Tdomain%sdom%m_InvGrad, Tdomain%sdom%m_Jacob, Tdomain%sdom%GLLw, Tdomain%sdom%hprime, &
        !$acc& Tdomain%sdom%props, c_xyz, c_drm_lnum, c_drm_is_b, c_drm_u, c_drm_v, c_drm_a) &
        !$acc& private(lnum, bnum, ee, i, j, k, idx, u0, u_ext, u_bnd, ku_ext, ku_bnd)
        do ie = 1, ndrm
            lnum = c_drm_lnum(ie)
            bnum = lnum / VCHUNK
            ee   = mod(lnum, VCHUNK)
            do k = 0, ngll - 1
                do j = 0, ngll - 1
                    do i = 0, ngll - 1
                        idx = Tdomain%sdom%Idom_(i, j, k, bnum, ee)
                        call drm_eval_u0(real(c_xyz(2, idx), real64), t_cur, zsurf, vp, vs, tshift, &
                                         mode2d, nt, t0_tab, dt_tab, c_drm_u, c_drm_v, c_drm_a, u0)
                        if (c_drm_is_b(i, j, k, ie) == 1) then
                            u_bnd(i, j, k, 0:2) = u0(0:2)
                            u_ext(i, j, k, 0:2) = 0.0_real64
                        else
                            u_bnd(i, j, k, 0:2) = 0.0_real64
                            u_ext(i, j, k, 0:2) = u0(0:2)
                        end if
                    end do
                end do
            end do
            call drm_elem_Ku(Tdomain%sdom, ngll, bnum, ee, u_ext, ku_ext)
            call drm_elem_Ku(Tdomain%sdom, ngll, bnum, ee, u_bnd, ku_bnd)
            do k = 0, ngll - 1
                do j = 0, ngll - 1
                    do i = 0, ngll - 1
                        idx = Tdomain%sdom%Idom_(i, j, k, bnum, ee)
                        if (c_drm_is_b(i, j, k, ie) == 1) then
                            !$acc atomic update
                            Tdomain%sdom%champs(1)%Veloc(idx, 0) = Tdomain%sdom%champs(1)%Veloc(idx, 0) - real(ku_ext(i, j, k, 0), fpp)
                            !$acc atomic update
                            Tdomain%sdom%champs(1)%Veloc(idx, 1) = Tdomain%sdom%champs(1)%Veloc(idx, 1) - real(ku_ext(i, j, k, 1), fpp)
                            !$acc atomic update
                            Tdomain%sdom%champs(1)%Veloc(idx, 2) = Tdomain%sdom%champs(1)%Veloc(idx, 2) - real(ku_ext(i, j, k, 2), fpp)
                        else
                            !$acc atomic update
                            Tdomain%sdom%champs(1)%Veloc(idx, 0) = Tdomain%sdom%champs(1)%Veloc(idx, 0) + real(ku_bnd(i, j, k, 0), fpp)
                            !$acc atomic update
                            Tdomain%sdom%champs(1)%Veloc(idx, 1) = Tdomain%sdom%champs(1)%Veloc(idx, 1) + real(ku_bnd(i, j, k, 1), fpp)
                            !$acc atomic update
                            Tdomain%sdom%champs(1)%Veloc(idx, 2) = Tdomain%sdom%champs(1)%Veloc(idx, 2) + real(ku_bnd(i, j, k, 2), fpp)
                        end if
                    end do
                end do
            end do
        end do
    end subroutine add_drm_forces

    !! Exact 2D antiplane SH (vy=vz=0) or plane-strain P-SV (vx=0) projection on prismatic x-slab
    subroutine apply_drm_2d_mask(Tdomain)
        type(domain), intent(inout) :: Tdomain
        integer :: nn, npml, idx, j
        nn   = Tdomain%sdom%nglltot
        npml = Tdomain%spmldom%nglltot
        if (c_drm_2d == 1) then
            if (nn > 0) then
                !$acc parallel loop async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
                !$acc& Tdomain%sdom%champs(1), Tdomain%sdom%champs(1)%Veloc)
                do idx = 0, nn - 1
                    Tdomain%sdom%champs(1)%Veloc(idx, 1) = 0.0_fpp
                    Tdomain%sdom%champs(1)%Veloc(idx, 2) = 0.0_fpp
                end do
            end if
            if (npml > 0) then
#ifdef CPML
                !$acc parallel loop async(1) present(Tdomain, Tdomain%spmldom, Tdomain%spmldom%champs, &
                !$acc& Tdomain%spmldom%champs(1), Tdomain%spmldom%champs(1)%Forces)
                do idx = 0, npml - 1
                    Tdomain%spmldom%champs(1)%Forces(idx, 1) = 0.0_fpp
                    Tdomain%spmldom%champs(1)%Forces(idx, 2) = 0.0_fpp
                end do
#else
                !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%spmldom, Tdomain%spmldom%champs, &
                !$acc& Tdomain%spmldom%champs(1), Tdomain%spmldom%champs(1)%ForcesPML)
                do j = 0, 2
                    do idx = 0, npml - 1
                        Tdomain%spmldom%champs(1)%ForcesPML(idx, 1, j) = 0.0_fpp
                        Tdomain%spmldom%champs(1)%ForcesPML(idx, 2, j) = 0.0_fpp
                    end do
                end do
#endif
            end if
        else if (c_drm_2d == 2) then
            if (nn > 0) then
                !$acc parallel loop async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
                !$acc& Tdomain%sdom%champs(1), Tdomain%sdom%champs(1)%Veloc)
                do idx = 0, nn - 1
                    Tdomain%sdom%champs(1)%Veloc(idx, 0) = 0.0_fpp
                end do
            end if
            if (npml > 0) then
#ifdef CPML
                !$acc parallel loop async(1) present(Tdomain, Tdomain%spmldom, Tdomain%spmldom%champs, &
                !$acc& Tdomain%spmldom%champs(1), Tdomain%spmldom%champs(1)%Forces)
                do idx = 0, npml - 1
                    Tdomain%spmldom%champs(1)%Forces(idx, 0) = 0.0_fpp
                end do
#else
                !$acc parallel loop collapse(2) async(1) present(Tdomain, Tdomain%spmldom, Tdomain%spmldom%champs, &
                !$acc& Tdomain%spmldom%champs(1), Tdomain%spmldom%champs(1)%ForcesPML)
                do j = 0, 2
                    do idx = 0, npml - 1
                        Tdomain%spmldom%champs(1)%ForcesPML(idx, 0, j) = 0.0_fpp
                    end do
                end do
#endif
            end if
        end if
    end subroutine apply_drm_2d_mask

    subroutine log_drm_energy(Tdomain, step_n, t_cur, ekin_all, epot_all)
        type(domain), intent(in) :: Tdomain
        integer, intent(in) :: step_n
        real(fpp), intent(in) :: t_cur
        real(real64), intent(in) :: ekin_all, epot_all
        integer :: nn, idx, ierr
        real(real64) :: ei, ee, loc(2), glob(2), vx, vy, vz, v2, m_i, ratio
        nn = Tdomain%sdom%nglltot
        ei = 0.0_real64; ee = 0.0_real64
        if (nn > 0) then
            !$acc parallel loop async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%MassMat, &
            !$acc& c_v, c_inv_mult, c_drm_node_int) reduction(+:ei, ee) private(vx, vy, vz, v2, m_i)
            do idx = 0, nn - 1
                vx = c_v(idx, 0); vy = c_v(idx, 1); vz = c_v(idx, 2)
                v2 = vx*vx + vy*vy + vz*vz
                m_i = 1.0_fpp / Tdomain%sdom%MassMat(idx)
                if (c_drm_node_int(idx) == 1) then
                    ei = ei + 0.5_real64 * c_inv_mult(idx) * m_i * v2
                else
                    ee = ee + 0.5_real64 * c_inv_mult(idx) * m_i * v2
                end if
            end do
            !$acc wait(1)
        end if
        loc = (/ ei, ee /)
        call MPI_Allreduce(loc, glob, 2, MPI_DOUBLE_PRECISION, MPI_SUM, Tdomain%communicateur, ierr)
        ratio = glob(2) / max(glob(1), 1e-30_real64)
        if (Tdomain%rank == 0) then
            write(*,'(a,i5,a,f7.4,a,es11.3,a,es11.3,a,es10.2,a,es11.3)') &
                "[carl-DRM] step ", step_n, " t=", t_cur, " E_int_kin=", glob(1), &
                " E_ext_kin=", glob(2), " ext/int=", ratio, " E_tot=", ekin_all + epot_all
        end if
    end subroutine log_drm_energy

    ! -------------------------------------------------- mode: mpmd
    subroutine run_mpmd(Tdomain, nsteps_done)
        type(domain), intent(inout) :: Tdomain
        integer, intent(out) :: nsteps_done
        integer(int32) :: hdr(3), cmd, step_n
        real(real64) :: dt_msg, stats(6)
        real(real64), allocatable :: buf(:), y_out(:)
        integer :: ierr, n_apply, n_free
        real(8) :: w0, t0, t_free, t_apply, t_corr

        if (Tdomain%rank == 0) then
            hdr = (/ c_L, c_nband_glob, int(c_m, int32) /)
            dt_msg = c_dt
            call MPI_Send(hdr, 3, MPI_INTEGER, 0, 100, c_inter_comm, ierr)
            call MPI_Send(dt_msg, 1, MPI_DOUBLE_PRECISION, 0, 101, c_inter_comm, ierr)
            call MPI_Send(c_dinvB_band, 3*int(c_nband_glob), MPI_DOUBLE_PRECISION, 0, 102, c_inter_comm, ierr)
            write(*,'(a,i0,a,i0,a,i0,a,es12.5)') "[carl-mpmd] handshake sent: L=", c_L, &
                " band_nodes=", c_nband_glob, " m=", c_m, " dt=", c_dt
        end if

        allocate(buf(0:c_L-1), y_out(0:c_L-1))
        n_free = 0; n_apply = 0; t_free = 0; t_apply = 0; t_corr = 0
        w0 = MPI_Wtime()
        if (c_write_mpmd) call write_state(Tdomain, 0)
        call write_probes(Tdomain, 0, 0.0_fpp)
        call write_strain_monitor(Tdomain, 0, 0.0_fpp)
        call write_snapshot_carl(Tdomain, 0)

        do
            if (Tdomain%rank == 0) then
                call MPI_Recv(cmd, 1, MPI_INTEGER, 0, 200, c_inter_comm, MPI_STATUS_IGNORE, ierr)
            end if
            call MPI_Bcast(cmd, 1, MPI_INTEGER, 0, Tdomain%communicateur, ierr)

            if (cmd == CMD_STOP) then
                exit
            else if (cmd == CMD_FREE) then
                if (Tdomain%rank == 0) then
                    call MPI_Recv(step_n, 1, MPI_INTEGER, 0, 201, c_inter_comm, MPI_STATUS_IGNORE, ierr)
                end if
                call MPI_Bcast(step_n, 1, MPI_INTEGER, 0, Tdomain%communicateur, ierr)
                t0 = MPI_Wtime()
                call free_macro(Tdomain, int(step_n), y_out)
                t_free = t_free + (MPI_Wtime() - t0)
                n_free = n_free + 1
                if (Tdomain%rank == 0) then
                    call MPI_Send(y_out, int(c_L), MPI_DOUBLE_PRECISION, 0, 202, c_inter_comm, ierr)
                end if
            else if (cmd == CMD_APPLY) then
                if (Tdomain%rank == 0) then
                    call MPI_Recv(buf, int(c_L), MPI_DOUBLE_PRECISION, 0, 203, c_inter_comm, MPI_STATUS_IGNORE, ierr)
                end if
                call MPI_Bcast(buf, int(c_L), MPI_DOUBLE_PRECISION, 0, Tdomain%communicateur, ierr)
                t0 = MPI_Wtime()
                call apply_macro(Tdomain, buf, y_out, .true., .false.)
                t_apply = t_apply + (MPI_Wtime() - t0)
                n_apply = n_apply + 1
                if (Tdomain%rank == 0) then
                    call MPI_Send(y_out, int(c_L), MPI_DOUBLE_PRECISION, 0, 204, c_inter_comm, ierr)
                end if
            else if (cmd == CMD_CORRECT) then
                if (Tdomain%rank == 0) then
                    call MPI_Recv(buf, int(c_L), MPI_DOUBLE_PRECISION, 0, 205, c_inter_comm, MPI_STATUS_IGNORE, ierr)
                end if
                call MPI_Bcast(buf, int(c_L), MPI_DOUBLE_PRECISION, 0, Tdomain%communicateur, ierr)
                t0 = MPI_Wtime()
                call correct_macro(Tdomain, buf, y_out, stats)
                t_corr = t_corr + (MPI_Wtime() - t0)
                if (c_write_mpmd .and. mod(n_free, c_every) == 0) call write_state(Tdomain, n_free)
                call write_probes(Tdomain, n_free, real(n_free * c_m, fpp) * c_dt)
                call write_strain_monitor(Tdomain, n_free, real(n_free * c_m, fpp) * c_dt)
                if (c_snap_every > 0 .and. mod(n_free, c_snap_every) == 0) call write_snapshot_carl(Tdomain, n_free)
                if (Tdomain%rank == 0) then
                    call MPI_Send(y_out, int(c_L), MPI_DOUBLE_PRECISION, 0, 206, c_inter_comm, ierr)
                    call MPI_Send(stats, 6, MPI_DOUBLE_PRECISION, 0, 207, c_inter_comm, ierr)
                end if
            else
                call carl_die(Tdomain, "unknown MPMD command")
            end if
        end do

        if (Tdomain%rank == 0) then
            write(*,'(a,i0,a,i0,a,f8.3,a,f7.3,a,f7.3,a,f7.3,a)') &
                "[carl-mpmd] done: ", n_free, " FREE, ", n_apply, " APPLY in ", &
                MPI_Wtime() - w0, " s (FREE ", t_free, " s, APPLY ", t_apply, " s, CORRECT ", t_corr, " s)"
        end if
        nsteps_done = n_free * c_m
    end subroutine run_mpmd

    ! -------------------------------------------------- entry point
    subroutine carl_run(Tdomain, ntime)
        type(domain), intent(inout) :: Tdomain
        integer, intent(out) :: ntime
        integer :: n, glob_sol, glob_pml, nn, idx, ierr
        real(8) :: w0
        real(real64) :: ekin, epot, loc_e(2), glob_e(2), v2, m_i
        real(fpp) :: ux, uy, uz, vx, vy, vz

        startup_init_done = .false.
        c_acc_up = .false.
        call read_config(Tdomain)
        call MPI_Allreduce(Tdomain%sdom%nglltot, glob_sol, 1, MPI_INTEGER, MPI_SUM, Tdomain%communicateur, ierr)
        call MPI_Allreduce(Tdomain%spmldom%nglltot, glob_pml, 1, MPI_INTEGER, MPI_SUM, Tdomain%communicateur, ierr)
        if (glob_sol == 0) call carl_die(Tdomain, "no solid CG nodes in domain")
        c_has_pml = (glob_pml > 0)
        if (Tdomain%fdom%nglltot /= 0 .or. Tdomain%sdomdg%nglltot /= 0 .or. Tdomain%fpmldom%nglltot /= 0) &
            call carl_die(Tdomain, "CArl mode: solid CG (+ optional solid PML) only (no fluid or DG)")
        if (Tdomain%sdom%n_dirich /= 0) call carl_die(Tdomain, "CArl mode: no Dirichlet nodes expected")
        if (Tdomain%nl_flag) call carl_die(Tdomain, "CArl mode: linear elasticity required for superposition")
        if (Tdomain%n_sls > 0) call carl_die(Tdomain, "CArl mode: anelastic attenuation (n_sls > 0) not yet halo-isolated")
        if (Tdomain%mirror_type /= -1) call carl_die(Tdomain, "CArl mode: mirror not supported (use_mirror = 0)")
        if (Tdomain%rank == 0) write(*,'(a,es14.6,a,es14.6,a,i0,a,i0,a,l1,a,i0)') "[carl] dt = ", c_dt, &
            " (SEM3D dtmin = ", Tdomain%TimeD%dtmin, "), m = ", c_m, ", ngll = ", Tdomain%sdom%ngll, &
            ", PML = ", c_has_pml, ", VCHUNK = ", VCHUNK
        Tdomain%TimeD%dtmin = c_dt
        Tdomain%sdom%dt = c_dt
        if (c_has_pml) Tdomain%spmldom%dt = c_dt

        call build_coords(Tdomain)
        call build_inv_mult(Tdomain)
        call read_load(Tdomain)
        call read_series(Tdomain)
        call read_probes(Tdomain)
        nn = Tdomain%sdom%nglltot
        allocate(c_v(0:max(nn-1, 0), 0:2))
        allocate(c_fint(0:max(nn-1, 0), 0:2))
        c_v = 0.0_fpp; c_fint = 0.0_fpp

        if (len_trim(c_cb_file) > 0) then
            call read_cb(Tdomain)
            call build_halo(Tdomain)
        end if

        call init_snapshots(Tdomain)
        call init_strain_monitor(Tdomain)
        if (c_drm_active) call init_drm(Tdomain)

        ! Upload all SEM3D + CArl arrays onto GPU (no-op on CPU build)
        call carl_acc_enter(Tdomain)

        call self_test(Tdomain)
        call stability_check(Tdomain)
        call zero_physical_state(Tdomain)

        if (trim(c_mode) == "free") then
            if (c_write_free) call write_state(Tdomain, 0)
            call write_probes(Tdomain, 0, 0.0_fpp)
            call write_snapshot_carl(Tdomain, 0)
            w0 = MPI_Wtime()
            do n = 0, c_nmacro-1
                call free_macro(Tdomain, n)
                call collocated_velocity(Tdomain)
                if (c_write_free .and. mod(n+1, c_every) == 0) call write_state(Tdomain, n+1)
                call write_probes(Tdomain, n+1, real((n+1) * c_m, fpp) * c_dt)
                if (c_snap_every > 0 .and. mod(n+1, c_snap_every) == 0) call write_snapshot_carl(Tdomain, n+1)
                if (mod(n+1, max(c_nmacro / 10, 1)) == 0 .or. n+1 == c_nmacro) then
                    ekin = 0.0_real64; epot = 0.0_real64
                    if (nn > 0) then
                        !$acc parallel loop async(1) present(Tdomain, Tdomain%sdom, Tdomain%sdom%champs, &
                        !$acc& Tdomain%sdom%champs(0), Tdomain%sdom%champs(0)%Depla, Tdomain%sdom%MassMat, &
                        !$acc& c_v, c_fint, c_inv_mult) reduction(+:ekin, epot) &
                        !$acc& private(ux, uy, uz, vx, vy, vz, v2, m_i)
                        do idx = 0, nn - 1
                            ux = Tdomain%sdom%champs(0)%Depla(idx, 0)
                            uy = Tdomain%sdom%champs(0)%Depla(idx, 1)
                            uz = Tdomain%sdom%champs(0)%Depla(idx, 2)
                            vx = c_v(idx, 0); vy = c_v(idx, 1); vz = c_v(idx, 2)
                            v2 = vx*vx + vy*vy + vz*vz
                            m_i = 1.0_fpp / Tdomain%sdom%MassMat(idx)
                            ekin = ekin + 0.5_real64 * c_inv_mult(idx) * m_i * v2
                            epot = epot - 0.5_real64 * (ux*c_fint(idx, 0) + uy*c_fint(idx, 1) + uz*c_fint(idx, 2))
                        end do
                        !$acc wait(1)
                    end if
                    loc_e = (/ ekin, epot /)
                    call MPI_Allreduce(loc_e, glob_e, 2, MPI_DOUBLE_PRECISION, MPI_SUM, Tdomain%communicateur, ierr)
                    if (c_drm_active) then
                        call log_drm_energy(Tdomain, n+1, real((n+1)*c_m, fpp)*c_dt, glob_e(1), glob_e(2))
                    else if (Tdomain%rank == 0) then
                        write(*,'(a,i4,a,f7.4,a,es12.4,a,es12.4,a,es12.4)') &
                            "[carl-free] step ", n+1, "  t=", real((n+1)*c_m, fpp)*c_dt, &
                            "  E_kin=", glob_e(1), "  E_pot=", glob_e(2), "  E_tot=", glob_e(1)+glob_e(2)
                    end if
                end if
            end do
            if (Tdomain%rank == 0) write(*,'(a,i0,a,f10.3,a)') "[carl] ", c_nmacro * c_m, &
                " sub-steps in ", MPI_Wtime() - w0, " s"
            ntime = c_nmacro * c_m
        else if (trim(c_mode) == "apply_test") then
            call run_apply_test(Tdomain)
            ntime = 0
        else if (trim(c_mode) == "probe_hb") then
            call run_probe_hb(Tdomain)
            ntime = 0
        else if (trim(c_mode) == "mpmd") then
            call run_mpmd(Tdomain, ntime)
        end if

        call carl_acc_exit(Tdomain)
        if (c_probes_unit >= 0 .and. Tdomain%rank == 0) close(c_probes_unit)
        if (c_strain_unit >= 0 .and. Tdomain%rank == 0) close(c_strain_unit)
    end subroutine carl_run

end module mcarl
