!! HBM-resident state snapshot module (SAVE / RESTORE / ZERO) and band geometry
!! extractor for non-intrusive CArl Time-PH (V2) in SEM3D.
!! Zero coupling matrices C_B, zero band permutations, zero duplicated halo stepper.
module carl_state_sem3d
  use iso_c_binding, only : c_double, c_int64_t
  use constants, only : fpp, DM_SOLID_CG
  use sdomain, only : domain
  use mtimestep, only : comm_forces
  use sem_mpi
  use carl_ph_client_f
  use carl_drm_v2, only : drm_v2_init, drm_v2_finalize
  implicit none
#include "index.h"
  private
  public :: carl_sem3d_set_dt, carl_sem3d_setup, carl_sem3d_state, &
            carl_sem3d_finalize, carl_sem3d_check_inert

  real(c_double), save :: g_dt_override = -1.0_c_double
  logical, save :: g_init = .false.
  real(fpp), save :: s_rtime = 0.0_fpp

  ! Solid CG device-resident snapshots (0:nn, 0:2)
  real(fpp), allocatable, save :: sD(:,:), sV(:,:), sF(:,:)

  ! Solid PML / CPML device-resident snapshots
#ifdef CPML
  real(fpp), allocatable, save :: spD0(:,:), spV0(:,:), spF0(:,:)
  real(fpp), allocatable, save :: spD1(:,:), spV1(:,:), spF1(:,:)
  real(fpp), allocatable, save :: sR1_0(:,:,:,:,:,:), sR2_0(:,:,:,:,:,:)
  real(fpp), allocatable, save :: sR1_1(:,:,:,:,:),   sR2_1(:,:,:,:,:)
  real(fpp), allocatable, save :: sR1_2(:,:,:,:,:),   sR2_2(:,:,:,:,:)
#else
  real(fpp), allocatable, save :: spVp0(:,:,:), spFp0(:,:,:), spVp1(:,:,:), spFp1(:,:,:)
  real(fpp), allocatable, save :: sSt1(:,:,:,:,:,:), sSt2(:,:,:,:,:,:), sSt3(:,:,:,:,:,:)
#endif

contains

  subroutine carl_sem3d_set_dt(dt_val)
    real(c_double), intent(in) :: dt_val
    g_dt_override = dt_val
    call carl_set_dt_override(dt_val)
  end subroutine

  ! Called once inside TIME_STEPPING right after start_domain_solid / start_domain_solidpml.
  ! Note: computes inv_mult using one host comm_forces before touching GPU fields, or via
  ! device-resident comm_forces (which already runs on GPU after start_domain_solid!).
  subroutine carl_sem3d_setup(Td)
    type(domain), intent(inout) :: Td
    integer :: nn, npml, n, i, j, k, ngll, bnum, ee, lnum, idx
    integer(c_int64_t) :: n0, n1
    real(c_double), allocatable :: xyz(:,:), inv_mult(:), mass(:)

    if (g_dt_override > 0.0_c_double) then
      Td%TimeD%dtmin = real(g_dt_override, fpp)
      Td%sdom%dt     = real(g_dt_override, fpp)
      if (Td%spmldom%nglltot > 0) Td%spmldom%dt = real(g_dt_override, fpp)
    end if
    ! Align buried point/moment source evaluation time with V1: rtime + 0.5*dt = (ntime + 1)*dt
    Td%TimeD%rtime = 0.5_fpp * Td%TimeD%dtmin

    nn   = Td%sdom%nglltot
    npml = Td%spmldom%nglltot

    ! 1. Extract solid GLL node coordinates (nn, 3) and assembled lumped mass (nn)
    allocate(xyz(max(nn, 1), 3), inv_mult(max(nn, 1)), mass(max(nn, 1)))
    xyz = 0.0_c_double; inv_mult = 1.0_c_double; mass = 1.0_c_double

    if (nn > 0) then
      ngll = Td%sdom%ngll
      do n = 0, Td%n_elem - 1
        if (Td%specel(n)%domain /= DM_SOLID_CG) cycle
        lnum = Td%specel(n)%lnum
        bnum = lnum / VCHUNK
        ee   = mod(lnum, VCHUNK)
        do k = 0, ngll - 1
          do j = 0, ngll - 1
            do i = 0, ngll - 1
              idx = Td%sdom%Idom_(i, j, k, bnum, ee)
              xyz(idx + 1, 1) = real(Td%GlobCoord(0, Td%specel(n)%Iglobnum(i, j, k)), c_double)
              xyz(idx + 1, 2) = real(Td%GlobCoord(1, Td%specel(n)%Iglobnum(i, j, k)), c_double)
              xyz(idx + 1, 3) = real(Td%GlobCoord(2, Td%specel(n)%Iglobnum(i, j, k)), c_double)
            end do
          end do
        end do
      end do

      do idx = 0, nn - 1
        mass(idx + 1) = 1.0_c_double / real(Td%sdom%MassMat(idx), c_double)
      end do

      ! Compute exact MPI rank multiplicity via one native comm_forces on champs(1)%Veloc
      !$acc parallel loop async(1) present(Td, Td%sdom, Td%sdom%champs, Td%sdom%champs(1), Td%sdom%champs(1)%Veloc)
      do idx = 0, nn
        Td%sdom%champs(1)%Veloc(idx, 0) = 1.0_fpp
        Td%sdom%champs(1)%Veloc(idx, 1) = 0.0_fpp
        Td%sdom%champs(1)%Veloc(idx, 2) = 0.0_fpp
      end do
      !$acc wait(1)
    end if
    call comm_forces(Td, 1)
    if (nn > 0) then
      !$acc wait(1)
      !$acc update host(Td%sdom%champs(1)%Veloc)
      do idx = 0, nn - 1
        inv_mult(idx + 1) = 1.0_c_double / real(Td%sdom%champs(1)%Veloc(idx, 0), c_double)
      end do
      !$acc parallel loop async(1) present(Td, Td%sdom, Td%sdom%champs, Td%sdom%champs(1), Td%sdom%champs(1)%Veloc)
      do idx = 0, nn
        Td%sdom%champs(1)%Veloc(idx, 0) = 0.0_fpp
        Td%sdom%champs(1)%Veloc(idx, 1) = 0.0_fpp
        Td%sdom%champs(1)%Veloc(idx, 2) = 0.0_fpp
      end do
      !$acc wait(1)
    end if

    ! 2. H0..H5 handshake with CArl_PH_v2 (CArl owns C_B; SEM3D only receives local idx & w)
    if (nn > 0) then
      call carl_register_band(xyz(1:nn, 1:3), .true., inv_mult(1:nn), CARL_W_OWNER, +1, &
                              real(Td%TimeD%dtmin, c_double), mass_scalar=mass(1:nn))
    else
      call carl_register_band(xyz(1:0, 1:3), .true., inv_mult(1:0), CARL_W_OWNER, +1, &
                              real(Td%TimeD%dtmin, c_double), mass_scalar=mass(1:0))
    end if
    deallocate(xyz, inv_mult, mass)

    ! 3. Allocate HBM-only snapshot arrays (host pages untouched -> zero host RSS bloat)
    if (nn > 0) then
      n0 = size(Td%sdom%champs(0)%Depla, 1, kind=c_int64_t)
      allocate(sD(0:n0-1, 0:2), sV(0:n0-1, 0:2), sF(0:n0-1, 0:2))
      !$acc enter data create(sD, sV, sF)
    end if

    if (npml > 0) then
#ifdef CPML
      n1 = size(Td%spmldom%champs(0)%Depla, 1, kind=c_int64_t)
      allocate(spD0(0:n1-1,0:2), spV0(0:n1-1,0:2), spF0(0:n1-1,0:2))
      allocate(spD1(0:n1-1,0:2), spV1(0:n1-1,0:2), spF1(0:n1-1,0:2))
      !$acc enter data create(spD0, spV0, spF0, spD1, spV1, spF1)
      if (allocated(Td%spmldom%R1_0)) then
        allocate(sR1_0, mold=Td%spmldom%R1_0); !$acc enter data create(sR1_0)
      end if
      if (allocated(Td%spmldom%R2_0)) then
        allocate(sR2_0, mold=Td%spmldom%R2_0); !$acc enter data create(sR2_0)
      end if
      if (allocated(Td%spmldom%R1_1)) then
        allocate(sR1_1, mold=Td%spmldom%R1_1); !$acc enter data create(sR1_1)
      end if
      if (allocated(Td%spmldom%R2_1)) then
        allocate(sR2_1, mold=Td%spmldom%R2_1); !$acc enter data create(sR2_1)
      end if
      if (allocated(Td%spmldom%R1_2)) then
        allocate(sR1_2, mold=Td%spmldom%R1_2); !$acc enter data create(sR1_2)
      end if
      if (allocated(Td%spmldom%R2_2)) then
        allocate(sR2_2, mold=Td%spmldom%R2_2); !$acc enter data create(sR2_2)
      end if
#else
      allocate(spVp0, mold=Td%spmldom%champs(0)%VelocPML)
      allocate(spFp0, mold=Td%spmldom%champs(0)%ForcesPML)
      allocate(spVp1, mold=Td%spmldom%champs(1)%VelocPML)
      allocate(spFp1, mold=Td%spmldom%champs(1)%ForcesPML)
      !$acc enter data create(spVp0, spFp0, spVp1, spFp1)
      if (allocated(Td%spmldom%m_Stress1)) then
        allocate(sSt1, mold=Td%spmldom%m_Stress1)
        allocate(sSt2, mold=Td%spmldom%m_Stress2)
        allocate(sSt3, mold=Td%spmldom%m_Stress3)
        !$acc enter data create(sSt1, sSt2, sSt3)
      end if
#endif
    end if

    g_init = .true.
    call drm_v2_init(Td)
    ! Save exact t=0 initial state so startup gates never perturb macro step 0!
    call carl_sem3d_state(Td, CARL_ACT_ZERO)
    call carl_sem3d_state(Td, CARL_ACT_SAVE)
  end subroutine

  subroutine carl_sem3d_state(Td, act)
    type(domain), intent(inout) :: Td
    integer, intent(in) :: act
    integer(c_int64_t) :: n
    if (.not. g_init .or. act == CARL_ACT_NONE) return

    select case (act)
    case (CARL_ACT_SAVE)
      s_rtime = Td%TimeD%rtime
      if (allocated(sD)) then
        n = size(sD, kind=c_int64_t)
        call acopy(n, sD, Td%sdom%champs(0)%Depla)
        call acopy(n, sV, Td%sdom%champs(0)%Veloc)
        call acopy(n, sF, Td%sdom%champs(1)%Veloc)
      end if
#ifdef CPML
      if (allocated(spD0)) then
        n = size(spD0, kind=c_int64_t)
        call acopy(n, spD0, Td%spmldom%champs(0)%Depla)
        call acopy(n, spV0, Td%spmldom%champs(0)%Veloc)
        call acopy(n, spF0, Td%spmldom%champs(0)%Forces)
        call acopy(n, spD1, Td%spmldom%champs(1)%Depla)
        call acopy(n, spV1, Td%spmldom%champs(1)%Veloc)
        call acopy(n, spF1, Td%spmldom%champs(1)%Forces)
      end if
      if (allocated(sR1_0)) call acopy(size(sR1_0, kind=c_int64_t), sR1_0, Td%spmldom%R1_0)
      if (allocated(sR2_0)) call acopy(size(sR2_0, kind=c_int64_t), sR2_0, Td%spmldom%R2_0)
      if (allocated(sR1_1)) call acopy(size(sR1_1, kind=c_int64_t), sR1_1, Td%spmldom%R1_1)
      if (allocated(sR2_1)) call acopy(size(sR2_1, kind=c_int64_t), sR2_1, Td%spmldom%R2_1)
      if (allocated(sR1_2)) call acopy(size(sR1_2, kind=c_int64_t), sR1_2, Td%spmldom%R1_2)
      if (allocated(sR2_2)) call acopy(size(sR2_2, kind=c_int64_t), sR2_2, Td%spmldom%R2_2)
#else
      if (allocated(spVp0)) then
        n = size(spVp0, kind=c_int64_t)
        call acopy(n, spVp0, Td%spmldom%champs(0)%VelocPML)
        call acopy(n, spFp0, Td%spmldom%champs(0)%ForcesPML)
        call acopy(n, spVp1, Td%spmldom%champs(1)%VelocPML)
        call acopy(n, spFp1, Td%spmldom%champs(1)%ForcesPML)
      end if
      if (allocated(sSt1)) then
        n = size(sSt1, kind=c_int64_t)
        call acopy(n, sSt1, Td%spmldom%m_Stress1)
        call acopy(n, sSt2, Td%spmldom%m_Stress2)
        call acopy(n, sSt3, Td%spmldom%m_Stress3)
      end if
#endif

    case (CARL_ACT_RESTORE)
      Td%TimeD%rtime = s_rtime
      if (allocated(sD)) then
        n = size(sD, kind=c_int64_t)
        call acopy(n, Td%sdom%champs(0)%Depla, sD)
        call acopy(n, Td%sdom%champs(0)%Veloc, sV)
        call acopy(n, Td%sdom%champs(1)%Veloc, sF)
      end if
#ifdef CPML
      if (allocated(spD0)) then
        n = size(spD0, kind=c_int64_t)
        call acopy(n, Td%spmldom%champs(0)%Depla,  spD0)
        call acopy(n, Td%spmldom%champs(0)%Veloc,  spV0)
        call acopy(n, Td%spmldom%champs(0)%Forces, spF0)
        call acopy(n, Td%spmldom%champs(1)%Depla,  spD1)
        call acopy(n, Td%spmldom%champs(1)%Veloc,  spV1)
        call acopy(n, Td%spmldom%champs(1)%Forces, spF1)
      end if
      if (allocated(sR1_0)) call acopy(size(sR1_0, kind=c_int64_t), Td%spmldom%R1_0, sR1_0)
      if (allocated(sR2_0)) call acopy(size(sR2_0, kind=c_int64_t), Td%spmldom%R2_0, sR2_0)
      if (allocated(sR1_1)) call acopy(size(sR1_1, kind=c_int64_t), Td%spmldom%R1_1, sR1_1)
      if (allocated(sR2_1)) call acopy(size(sR2_1, kind=c_int64_t), Td%spmldom%R2_1, sR2_1)
      if (allocated(sR1_2)) call acopy(size(sR1_2, kind=c_int64_t), Td%spmldom%R1_2, sR1_2)
      if (allocated(sR2_2)) call acopy(size(sR2_2, kind=c_int64_t), Td%spmldom%R2_2, sR2_2)
#else
      if (allocated(spVp0)) then
        n = size(spVp0, kind=c_int64_t)
        call acopy(n, Td%spmldom%champs(0)%VelocPML,  spVp0)
        call acopy(n, Td%spmldom%champs(0)%ForcesPML, spFp0)
        call acopy(n, Td%spmldom%champs(1)%VelocPML,  spVp1)
        call acopy(n, Td%spmldom%champs(1)%ForcesPML, spFp1)
      end if
      if (allocated(sSt1)) then
        n = size(sSt1, kind=c_int64_t)
        call acopy(n, Td%spmldom%m_Stress1, sSt1)
        call acopy(n, Td%spmldom%m_Stress2, sSt2)
        call acopy(n, Td%spmldom%m_Stress3, sSt3)
      end if
#endif

    case (CARL_ACT_ZERO)
      if (allocated(sD)) then
        n = size(sD, kind=c_int64_t)
        call azero(n, Td%sdom%champs(0)%Depla)
        call azero(n, Td%sdom%champs(0)%Veloc)
        call azero(n, Td%sdom%champs(1)%Veloc)
      end if
#ifdef CPML
      if (allocated(spD0)) then
        n = size(spD0, kind=c_int64_t)
        call azero(n, Td%spmldom%champs(0)%Depla)
        call azero(n, Td%spmldom%champs(0)%Veloc)
        call azero(n, Td%spmldom%champs(0)%Forces)
        call azero(n, Td%spmldom%champs(1)%Depla)
        call azero(n, Td%spmldom%champs(1)%Veloc)
        call azero(n, Td%spmldom%champs(1)%Forces)
      end if
      if (allocated(sR1_0)) call azero(size(sR1_0, kind=c_int64_t), Td%spmldom%R1_0)
      if (allocated(sR2_0)) call azero(size(sR2_0, kind=c_int64_t), Td%spmldom%R2_0)
      if (allocated(sR1_1)) call azero(size(sR1_1, kind=c_int64_t), Td%spmldom%R1_1)
      if (allocated(sR2_1)) call azero(size(sR2_1, kind=c_int64_t), Td%spmldom%R2_1)
      if (allocated(sR1_2)) call azero(size(sR1_2, kind=c_int64_t), Td%spmldom%R1_2)
      if (allocated(sR2_2)) call azero(size(sR2_2, kind=c_int64_t), Td%spmldom%R2_2)
#else
      if (allocated(spVp0)) then
        n = size(spVp0, kind=c_int64_t)
        call azero(n, Td%spmldom%champs(0)%VelocPML)
        call azero(n, Td%spmldom%champs(0)%ForcesPML)
        call azero(n, Td%spmldom%champs(1)%VelocPML)
        call azero(n, Td%spmldom%champs(1)%ForcesPML)
      end if
      if (allocated(sSt1)) then
        n = size(sSt1, kind=c_int64_t)
        call azero(n, Td%spmldom%m_Stress1)
        call azero(n, Td%spmldom%m_Stress2)
        call azero(n, Td%spmldom%m_Stress3)
      end if
#endif
    end select
  end subroutine

  ! Gate V2-G-inert check: verify solid/PML interface nodes stay identically 0.0 after LINKED
  real(c_double) function carl_sem3d_check_inert(Td) result(max_val)
    type(domain), intent(in) :: Td
    integer :: i, mlen, idx, ierr
    real(c_double) :: loc_max, v
    loc_max = 0.0_c_double
    if (Td%spmldom%nglltot > 0 .and. allocated(Td%intSolPml%surf0%map)) then
      mlen = size(Td%intSolPml%surf0%map)
      !$acc parallel loop async(1) present(Td, Td%sdom, Td%sdom%champs, Td%sdom%champs(0), &
      !$acc& Td%sdom%champs(0)%Depla, Td%sdom%champs(0)%Veloc, Td%intSolPml, Td%intSolPml%surf0, Td%intSolPml%surf0%map) &
      !$acc& reduction(max:loc_max) private(idx, v)
      do i = 1, mlen
        idx = Td%intSolPml%surf0%map(i)
        v = max(abs(Td%sdom%champs(0)%Depla(idx,0)), abs(Td%sdom%champs(0)%Depla(idx,1)), abs(Td%sdom%champs(0)%Depla(idx,2)), &
                abs(Td%sdom%champs(0)%Veloc(idx,0)), abs(Td%sdom%champs(0)%Veloc(idx,1)), abs(Td%sdom%champs(0)%Veloc(idx,2)))
        if (v > loc_max) loc_max = v
      end do
      !$acc wait(1)
    end if
    call MPI_Allreduce(loc_max, max_val, 1, MPI_DOUBLE_PRECISION, MPI_MAX, Td%communicateur, ierr)
  end function

  subroutine carl_sem3d_finalize()
    if (.not. g_init) return
    call drm_v2_finalize()
    if (allocated(sD)) then
      !$acc exit data delete(sD, sV, sF)
      deallocate(sD, sV, sF)
    end if
#ifdef CPML
    if (allocated(spD0)) then
      !$acc exit data delete(spD0, spV0, spF0, spD1, spV1, spF1)
      deallocate(spD0, spV0, spF0, spD1, spV1, spF1)
    end if
    if (allocated(sR1_0)) then; !$acc exit data delete(sR1_0); deallocate(sR1_0); end if
    if (allocated(sR2_0)) then; !$acc exit data delete(sR2_0); deallocate(sR2_0); end if
    if (allocated(sR1_1)) then; !$acc exit data delete(sR1_1); deallocate(sR1_1); end if
    if (allocated(sR2_1)) then; !$acc exit data delete(sR2_1); deallocate(sR2_1); end if
    if (allocated(sR1_2)) then; !$acc exit data delete(sR1_2); deallocate(sR1_2); end if
    if (allocated(sR2_2)) then; !$acc exit data delete(sR2_2); deallocate(sR2_2); end if
#else
    if (allocated(spVp0)) then
      !$acc exit data delete(spVp0, spFp0, spVp1, spFp1)
      deallocate(spVp0, spFp0, spVp1, spFp1)
    end if
    if (allocated(sSt1)) then
      !$acc exit data delete(sSt1, sSt2, sSt3)
      deallocate(sSt1, sSt2, sSt3)
    end if
#endif
    g_init = .false.
  end subroutine

  subroutine acopy(n, dst, src)
    integer(c_int64_t), intent(in) :: n
    real(fpp), intent(inout) :: dst(n)
    real(fpp), intent(in)    :: src(n)
    integer(c_int64_t) :: i
    !$acc parallel loop async(1) present(dst, src)
    do i = 1, n
      dst(i) = src(i)
    end do
  end subroutine

  subroutine azero(n, a)
    integer(c_int64_t), intent(in) :: n
    real(fpp), intent(inout) :: a(n)
    integer(c_int64_t) :: i
    !$acc parallel loop async(1) present(a)
    do i = 1, n
      a(i) = 0.0_fpp
    end do
  end subroutine

end module carl_state_sem3d
