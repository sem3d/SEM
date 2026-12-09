!>
!!\file nonlinear.f90
!!\brief Contains subroutines for nonlinear calculation
!!
!<

module nonlinear

    use sdomain
    use deriv3d
    use constants
    use invariants

    implicit none

    ! NONLINEAR SOLVER TOLERANCES
    real(KIND=8), parameter :: FTOL = 0.001D0  ! 1e-6
    real(KIND=8), parameter :: LTOL = 0.001D0  ! 1e-6
    real(KIND=8), parameter :: STOL = 0.0001D0  ! 1e-9
    real(KIND=8), parameter :: PSI  = one!5.0D0
    real(KIND=8), parameter :: OMEGA= zero!1.0D6

    ! VISCOPLASTIC (PERZYNA) LOCAL SOLVER
    ! VPTOL is relative to the largest admissible multiplier F_tr/(3*mu), so it
    ! is a dimensionless strain tolerance; VP_MAXIT bounds the safeguarded
    ! Newton iteration, which is bracketed and therefore always converges.
    real(KIND=8), parameter :: VPTOL = 1.0D-12
    integer,      parameter :: VP_MAXIT = 50

contains

    !****************************************************************************
    ! UPDATE STRESS
    !****************************************************************************

    subroutine update_stress(stress0,stress1,dincrement)
        implicit none
        ! intent IN
        real(fpp), dimension(0:5), intent(in)     :: stress0,dincrement
        ! intent INOUT
        real(fpp), dimension(0:5), intent(inout) :: stress1
        !
        ! dincrement = stress increment
        stress1 = zero
        stress1 = stress0 + dincrement
        !
        return
        !
    end subroutine update_stress

    !****************************************************************************
    ! UPDATE STRESS CRITICAL
    !****************************************************************************

    subroutine update_stress_critical(stress0,stress1,dincrement,lambda,mu)
        implicit none
        ! intent IN
        real(fpp),                      intent(in)     :: lambda,mu
        real(fpp), dimension(0:5), intent(in)     :: stress0,dincrement
        ! intent INOUT
        real(fpp), dimension(0:5), intent(inout) :: stress1
        !
        real(fpp), dimension(0:5,0:5)                :: DEL
        !
        ! dincrement = strain increment
        stress1 = zero
        call stiff_matrix_critical(stress0,dincrement,lambda,mu,DEL)
        stress1 = stress0 + matmul(DEL,dincrement)
        !
        return
        !
    end subroutine update_stress_critical

    !*********************************************************************************
    ! STIFFNESS MATRIX
    !*********************************************************************************

    subroutine stiff_matrix(lambda,mu,DEL)
        ! intent IN
        real(fpp),                            intent(in)  :: lambda,mu
        ! intent OUT
        real(fpp), dimension(0:5,0:5), intent(out) :: DEL

        DEL(0:5,0:5) = zero
        DEL(0:2,0:2) = DEL(0:2,0:2) + lambda*Mmatrix
        DEL(0:5,0:5) = DEL(0:5,0:5) + two*mu*A1matrix
        return
    end subroutine stiff_matrix

    !*********************************************************************************
    ! CRITICAL STATE STIFFNESS MATRIX
    !*********************************************************************************

    subroutine stiff_matrix_critical(stress0,dstrain,lambda,mu,DEL)
        ! intent IN
        real(fpp), intent(in) :: lambda,mu
        real(fpp), dimension(0:5) :: stress0,dstrain
        ! intent OUT
        real(fpp), intent(out), dimension(0:5,0:5) :: DEL
        !
        real(fpp) :: p0,devol,B,k,nu,spec_vol,mu_crit,lambda_crit
        spec_vol = one+0.7d0
        k = one
        ! pressure
        p0 = dot_product(stress0,Mvector)/three
        ! volumetric strain increment
        devol = dot_product(dstrain,Mvector)
        ! Bulk's modulus
        B = p0/devol*(exp(spec_vol*devol/k)-one)
        ! Poisson's ratio
        nu = half*lambda/(lambda+mu)
        ! NEW shear modulus
        mu_crit = three*half*(one-two*nu)*B/(one+nu)
        ! NEW lambda
        lambda_crit = two*mu_crit*nu/(one-two*nu)
        call stiff_matrix(lambda_crit,mu_crit,DEL)
        !
        return
        !
    end subroutine stiff_matrix_critical

    !****************************************************************************
    ! MISES YIELDING LOCUS AND GRADIENT
    !****************************************************************************

    subroutine mises_yld_locus(stress,center,radius,syld,FM,gradF)
        ! intent IN
        real(fpp),                      intent(in)  :: radius,syld
        real(fpp), dimension(0:5), intent(in)  :: stress,center
        ! intent OUT
        real(fpp),                      intent(out) :: FM
        real(fpp), dimension(0:5), intent(out) :: gradF
        !
        real(fpp), dimension(0:5) :: dev
        real(fpp)                 :: tau_eq,tau_min
        ! COMPUTE STRESS COMPONENTS
        call tensor_deviator(stress,dev)
        ! COMPUTE MISES FUNCTION
        call tau_mises(dev-center,tau_eq)
        FM = tau_eq - syld - radius
        ! COMPUTE MISES FUNCTION GRADIENT
        ! The direction is undefined at tau_eq = 0, but that state is always
        ! strictly inside the locus (FM = -syld-radius < 0), so no flow rule
        ! ever uses the gradient there: returning zero removes the 0/0 while
        ! leaving FM exact.  The floor is scaled on syld to stay unit free.
        tau_min = 1.0D-12*max(abs(syld),abs(radius),tiny(tau_eq))
        if (tau_eq > tau_min) then
            gradF = three*half*Avector*(dev-center)/tau_eq
        else
            gradF = zero
        endif
        !
        return
        !
    end subroutine mises_yld_locus

    !****************************************************************************
    ! OCTAHEDRAL SHEAR STRESS
    !****************************************************************************

    subroutine tau_mises(dev,J2M)
        ! intent IN
        real(fpp), dimension(0:5), intent(in) :: dev
        ! intent OUT
        real(fpp),                      intent(out):: J2M
        !
        ! real(fpp), dimension(0:5)                 :: temp
        ! real(fpp)                                      :: J2M2
        !
        ! temp = three*half*Avector*dev
        ! J2M2 = dot_product(dev,temp)
        ! J2M  = sqrt(J2M2)
        call second_deviator_invariant(dev,J2M)
        J2M = sqrt(three*J2M)
        !
        return
        !
    end subroutine

    !****************************************************************************
    ! CHECK PLASTIC CONSISTENCY (KKT CONDITIONS)
    !****************************************************************************

    subroutine check_plasticity(dtrial,stress0,center,radius,syld,st_epl,alpha_epl)
        ! intent IN
        real(fpp),                      intent(in)     :: radius,syld
        real(fpp), dimension(0:5), intent(in)     :: center,stress0
        ! intent INOUT
        real(fpp), dimension(0:5), intent(inout) :: dtrial
        ! intent OUT
        real(fpp),                      intent(out)    :: alpha_epl
        logical,                  intent(out)    :: st_epl
        !
        logical                                      :: flagxit
        real(fpp)                                          :: FS,FT,checkload
        real(fpp), dimension(0:5)                     :: gradFS,gradFT,stress1

        !
        ! PREDICTION STRESS
        call update_stress(stress0,stress1,dtrial)
        !
        ! CHECK MISES FUNCTION
        call mises_yld_locus(stress0,center,radius,syld,FS,gradFS)
        call mises_yld_locus(stress1,center,radius,syld,FT,gradFT)

        alpha_epl = zero
        if (FT.le.FTOL) then
            alpha_epl = one
            st_epl = .false.
            flagxit = .true.
        endif

        if ((FS.lt.-FTOL).and.(FT.gt.FTOL)) then
            st_epl = .true.
            call gotoFpegasus(stress0,dtrial,center,radius,syld,1,alpha_epl)
            flagxit = .true.
        endif

        if ((abs(FS).le.FTOL).and.(FT.gt.FTOL)) then
            ! CHECK LOAD DIRECTION
            checkload = dot_product(gradFS,dtrial)/&
                sqrt(dot_product(gradFS,gradFS)*dot_product(dtrial,dtrial))

            if (checkload.ge.-LTOL) then! PLASTIC LOADING
                alpha_epl = zero
            else! PLASTIC UNLOADING
                call gotoFpegasus(stress0,dtrial,center,radius,syld,10,alpha_epl)
            endif
            st_epl = .true.
            flagxit = .true.
        endif

        if (.not.flagxit)then
            write(*,*) "ERROR IN FINDING INTERSECTION!!  F = ",FS,FT
            alpha_epl=zero
        endif

        ! ON-LOCUS STRESS STATE
        call update_stress(stress0,stress1,alpha_epl*dtrial)
        dtrial = stress1
        call mises_yld_locus(dtrial,center,radius,syld,FS,gradFS)
        !
        return
        !
    end subroutine check_plasticity

    !****************************************************************************
    ! MISES EQUIVALENT SCALAR PRODUCT
    !
    !   <a,b> = 3/2 * sum_i Avector_i * a_i * b_i
    !
    ! built so that <a,a> = tau_mises(a)**2 for any deviatoric Voigt tensor.
    ! It is the natural pairing for the radial-return algebra below: the trial
    ! relative stress satisfies <xi,udir> = tau_mises(xi) when udir = xi/tau.
    !****************************************************************************

    subroutine mises_dot(a,b,res)
        ! intent IN
        real(fpp), dimension(0:5), intent(in)  :: a,b
        ! intent OUT
        real(fpp),                 intent(out) :: res
        !
        res = three*half*dot_product(Avector*a,b)
        !
        return
        !
    end subroutine mises_dot

    !****************************************************************************
    ! EQUIVALENT NORM OF A STRAIN-LIKE VOIGT TENSOR
    !
    !   eq(e) = sqrt(2/3 * e_ij e_ij)
    !
    ! With the engineering-shear Voigt convention used throughout SEM
    ! (e(3:5) = 2*e_12, 2*e_13, 2*e_23) the contraction e_ij e_ij reads
    ! sum_i A1vector_i * e_i**2, hence the weights below.
    !
    ! The flow direction gradF returned by mises_yld_locus is normalised in
    ! exactly this measure, eq(gradF) = 1, so that the Perzyna kernel phi is
    ! the equivalent viscoplastic strain rate and eta carries units of time.
    !****************************************************************************

    subroutine eq_strain_norm(e,res)
        ! intent IN
        real(fpp), dimension(0:5), intent(in)  :: e
        ! intent OUT
        real(fpp),                 intent(out) :: res
        !
        res = sqrt(two/three*dot_product(A1vector*e,e))
        !
        return
        !
    end subroutine eq_strain_norm

    !****************************************************************************
    ! CHECK VISCOPLASTICITY (PERZYNA OVERSTRESS MODEL, IMPLICIT INTEGRATION)
    !
    ! Rate-dependent counterpart of plastic_corrector: the consistency
    ! condition f = 0 is replaced by the Perzyna (1963) overstress flow rule
    !
    !    d(eps_vp)/dt = phi(F) * dg/dsigma ,   phi(F) = (1/eta) * <F/syld>**N
    !
    ! with <x> = max(0,x) the Macaulay bracket and associated flow
    ! (g = f = Mises locus).  phi vanishes for F <= 0, so no yield-surface
    ! intersection search is needed: the elastic branch comes out of the
    ! bracket on its own.
    !
    ! ---------------------------------------------------------------------------
    ! WHY THIS IS SOLVED IMPLICITLY
    ! ---------------------------------------------------------------------------
    ! Evaluating phi at the start-of-step state (forward Euler) is only stable
    ! for
    !
    !    dt < 2*eta*syld / (3*mu*N*<F/syld>**(N-1))
    !
    ! because the overstress relaxes with the characteristic time
    ! eta*syld/(3*mu*N).  With the parameters used for soft soils
    ! (eta = 1e-3 s, N = 4, syld ~ 2 kPa, mu ~ 1e8 Pa) that bound is of the
    ! order of 1e-9 s, i.e. five orders of magnitude below any usable SEM
    ! time step, and the explicit update diverges on the first loaded step.
    ! The flow rule is therefore integrated with backward Euler, which is
    ! unconditionally stable and has the two correct limits:
    !
    !    dt/eta -> 0    =>  dp -> 0           (elastic step)
    !    dt/eta -> inf  =>  F  -> 0           (rate-independent return map)
    !
    ! ---------------------------------------------------------------------------
    ! ALGORITHM
    ! ---------------------------------------------------------------------------
    ! (1) Elastic predictor          sigma_tr = sigma_n + DEL:dEps
    ! (2) Trial relative stress      xi_tr = dev(sigma_tr) - X_n
    !                                tau_tr = tau_mises(xi_tr)
    !                                udir   = xi_tr/tau_tr        (frozen)
    ! (3) If F_tr = tau_tr - syld - R_n <= 0 the step is elastic: return.
    ! (4) Solve the scalar residual for the equivalent viscoplastic strain
    !     increment dp >= 0
    !
    !        r(dp) = dp - dt*(1/eta)*<F(dp)/syld>**N = 0
    !
    !     with the closed-form backward-Euler updates in the frozen direction
    !
    !        tau(dp) = tau_tr - 3*mu*dp + dp*(kkin*Xu - Ckin)/(1 + dp*kkin)
    !        R(dp)   = (R_n + dp*biso*Rinf)/(1 + dp*biso)
    !        F(dp)   = tau(dp) - syld - R(dp)
    !        Xu      = <X_n,udir>
    !
    !     r is strictly increasing (dr/d(dp) >= 1), r(0) <= 0 and
    !     r(F_tr/(3*mu)) >= 0, so [0, F_tr/(3*mu)] brackets the unique root
    !     and a bisection-safeguarded Newton iteration cannot fail.
    ! (5) Close the state
    !
    !        dEps_vp = dp * gradF
    !        sigma   = sigma_tr - DEL:dEps_vp
    !        X       = (X_n + dp*Ckin*udir)/(1 + dp*kkin)
    !        R       = (R_n + dp*biso*Rinf)/(1 + dp*biso)
    !        eps_p   = eps_p + dEps_vp
    !
    ! Freezing the flow direction at udir is exact whenever X_n is coaxial
    ! with xi_tr, and is the usual radial-return approximation otherwise; it
    ! is the same assumption made by the rate-independent drift correction.
    !
    ! Reference
    ! ---------
    !   Perzyna P. (1963). The constitutive equations for rate sensitive
    !   plastic materials. Q. Appl. Math. 20(4), 321-332.
    !
    ! Arguments
    ! ---------
    !   dEps    : total strain increment (in)
    !   stress  : stress at start of step, updated on exit (inout)
    !   center  : back-stress tensor X (inout)
    !   radius  : isotropic hardening variable R (inout)
    !   pstrain : accumulated viscoplastic strain tensor (inout)
    !   syld    : initial yield stress            (> 0, else no-op)
    !   eta     : Perzyna viscosity [s]           (> 0, else no-op)
    !   vp_exp  : Perzyna exponent N              (>= 1)
    !   biso    : isotropic hardening rate
    !   Rinf    : saturation value of R
    !   Ckin    : Armstrong-Frederick kinematic modulus
    !   kkin    : Armstrong-Frederick recall parameter
    !   lambda  : first Lame constant
    !   mu      : shear modulus
    !   dt      : time-step size [s]
    !****************************************************************************

    subroutine check_viscoplasticity(dEps, stress, center, radius, &
        pstrain, syld, eta, vp_exp, biso, Rinf, Ckin, kkin, lambda, &
        mu, dt)

        implicit none

        ! ---- intent IN ---------------------------------------------------------
        real(fpp),                 intent(in)    :: syld, eta, vp_exp
        real(fpp),                 intent(in)    :: biso, Rinf, Ckin, kkin
        real(fpp),                 intent(in)    :: lambda, mu, dt
        real(fpp), dimension(0:5), intent(in)    :: dEps

        ! ---- intent INOUT ------------------------------------------------------
        real(fpp), dimension(0:5), intent(inout) :: stress, center, pstrain
        real(fpp),                 intent(inout) :: radius

        ! ---- local -------------------------------------------------------------
        real(fpp), dimension(0:5,0:5) :: DEL
        real(fpp), dimension(0:5)     :: strial, xitrial, udir, gradG, dEps_vp
        real(fpp)                     :: tau_tr, Ftrial, Xu, PlastM, PHI, Ckeff
        real(fpp)                     :: dp, dplo, dphi, dpnew, dpscale
        real(fpp)                     :: res, dres, Fvp, dFvp, den, denR
        integer                       :: it

        ! ------------------------------------------------------------------ (1)
        ! Elastic predictor.  The whole strain increment is applied first; the
        ! viscoplastic part is removed in step (5) once dp is known.
        ! ------------------------------------------------------------------ (1)
        call stiff_matrix(lambda, mu, DEL)
        stress(0:5) = stress(0:5) + matmul(DEL, dEps(0:5))

        ! Nothing to do when the law is disabled (syld <= 0 flags a purely
        ! elastic material) or when the viscosity is not usable.
        if (syld <= zero .or. eta <= zero .or. dt <= zero) return

        ! ------------------------------------------------------------------ (2)
        ! Trial relative stress and frozen flow direction.
        ! ------------------------------------------------------------------ (2)
        call tensor_deviator(stress, strial)
        xitrial(0:5) = strial(0:5) - center(0:5)
        call tau_mises(xitrial, tau_tr)

        Ftrial = tau_tr - syld - radius

        ! ------------------------------------------------------------------ (3)
        ! Elastic step: the Macaulay bracket vanishes at the trial state and,
        ! because F(dp) decreases with dp, at every admissible state.
        ! ------------------------------------------------------------------ (3)
        if (Ftrial <= zero) return
        if (tau_tr <= zero) return

        udir(0:5)  = xitrial(0:5)/tau_tr
        gradG(0:5) = three*half*Avector(0:5)*udir(0:5)   ! eq_strain_norm = 1
        call mises_dot(center, udir, Xu)

        ! Nonlinear kinematic modulus of Lemaitre-Chaboche, frozen at the
        ! start-of-step plastic strain exactly as hardening_increments does
        ! (PHI == 1 for the current PSI = 1, OMEGA = 0 parameter set).
        PlastM = sqrt(two/three*dot_product(pstrain,pstrain))
        PHI    = one+(PSI-one)*exp(-OMEGA*PlastM)
        Ckeff  = PHI*Ckin

        ! ------------------------------------------------------------------ (4)
        ! Bracket the root.  r(0) = -dt/eta*<F_tr/syld>**N < 0 and, since
        ! tau(dp) <= tau_tr - 3*mu*dp and R(dp) >= R_n, F(F_tr/(3*mu)) <= 0
        ! hence r(F_tr/(3*mu)) > 0.  The loop guards the corner case
        ! kkin*Xu > Ckin, where tau(dp) may decay slower than 3*mu*dp.
        ! ------------------------------------------------------------------ (4)
        dplo    = zero
        dphi    = Ftrial/(three*mu)
        dpscale = dphi
        do it = 1, 60
            den  = one + dphi*kkin
            denR = one + dphi*biso
            Fvp  = tau_tr - three*mu*dphi + dphi*(kkin*Xu - Ckeff)/den &
                 - syld - (radius + dphi*biso*Rinf)/denR
            if (Fvp <= zero) exit
            res = dphi - dt*(one/eta)*(Fvp/syld)**vp_exp
            if (res >= zero) exit
            dphi = two*dphi
        end do

        ! Explicit (forward-Euler) value as initial guess, clipped to the
        ! bracket: it is the exact answer in the dt -> 0 limit.
        dp = dt*(one/eta)*(Ftrial/syld)**vp_exp
        dp = max(dplo, min(dp, dphi))

        do it = 1, VP_MAXIT
            den  = one + dp*kkin
            denR = one + dp*biso
            Fvp  = tau_tr - three*mu*dp + dp*(kkin*Xu - Ckeff)/den &
                 - syld - (radius + dp*biso*Rinf)/denR

            if (Fvp > zero) then
                res  = dp - dt*(one/eta)*(Fvp/syld)**vp_exp
                dFvp = -three*mu + (kkin*Xu - Ckeff)/den**2 &
                     - biso*(Rinf - radius)/denR**2
                dres = one - dt*(vp_exp/(eta*syld))*(Fvp/syld)**(vp_exp-one)*dFvp
            else
                ! Beyond the root: the bracket vanishes and r(dp) = dp.
                res  = dp
                dres = one
            end if

            ! Keep the bracket around the root (r is strictly increasing).
            if (res > zero) then
                dphi = dp
            else
                dplo = dp
            end if

            if (abs(res) <= VPTOL*dpscale) exit
            if (dphi - dplo <= VPTOL*dpscale) exit

            ! Newton step, bisected whenever it leaves the bracket.
            dpnew = dp - res/dres
            if (dpnew <= dplo .or. dpnew >= dphi) dpnew = half*(dplo + dphi)
            dp = dpnew
        end do

        dp = max(zero, dp)

        ! ------------------------------------------------------------------ (5)
        ! Close the state with the converged multiplier.
        ! ------------------------------------------------------------------ (5)
        den  = one + dp*kkin
        denR = one + dp*biso

        dEps_vp(0:5) = dp*gradG(0:5)
        stress(0:5)  = stress(0:5) - matmul(DEL, dEps_vp(0:5))
        center(0:5)  = (center(0:5) + dp*Ckeff*udir(0:5))/den
        radius       = (radius + dp*biso*Rinf)/denR
        pstrain(0:5) = pstrain(0:5) + dEps_vp(0:5)

        return

    end subroutine check_viscoplasticity

    !****************************************************************************
    ! CHECK VISCOPLASTICITY, EXPLICIT VARIANT  (reference only)
    !
    ! Forward-Euler integration of the same Perzyna flow rule: phi and the
    ! flow direction are both evaluated at the start-of-step state.  Kept for
    ! verification against check_viscoplasticity in the small-dt regime, and
    ! NOT meant for production runs -- see the stability bound quoted in the
    ! header of check_viscoplasticity.
    !
    ! Unlike the original draft, the hardening increments are evaluated at the
    ! start-of-step stress, i.e. at the same state as gradF, so the scheme is
    ! a consistent first-order explicit step for every internal variable.
    !****************************************************************************

    subroutine check_viscoplasticity_expl(dEps, stress, center, radius, &
        pstrain, syld, eta, vp_exp, biso, Rinf, Ckin, kkin, lambda, &
        mu, dt)

        implicit none

        ! ---- intent IN ---------------------------------------------------------
        real(fpp),                 intent(in)    :: syld, eta, vp_exp
        real(fpp),                 intent(in)    :: biso, Rinf, Ckin, kkin
        real(fpp),                 intent(in)    :: lambda, mu, dt
        real(fpp), dimension(0:5), intent(in)    :: dEps

        ! ---- intent INOUT ------------------------------------------------------
        real(fpp), dimension(0:5), intent(inout) :: stress, center, pstrain
        real(fpp),                 intent(inout) :: radius

        ! ---- local -------------------------------------------------------------
        real(fpp), dimension(0:5)     :: dEps_vp, gradF, dcenter
        real(fpp), dimension(0:5,0:5) :: DEL
        real(fpp)                     :: FM, phi_F, dradius, overstress, dplast

        call stiff_matrix(lambda, mu, DEL)

        if (syld <= zero .or. eta <= zero) then
            stress(0:5) = stress(0:5) + matmul(DEL, dEps(0:5))
            return
        end if

        ! Yield function and flow direction at the start-of-step state.
        call mises_yld_locus(stress, center, radius, syld, FM, gradF)

        ! Perzyna kernel  phi(F) = (1/eta) * <F/syld>**N
        overstress = max(zero, FM/syld)
        phi_F      = (one/eta)*overstress**vp_exp
        dplast     = dt*phi_F

        ! Viscoplastic strain increment  dEps_vp = dt * phi(F) * gradF
        dEps_vp(0:5) = dplast*gradF(0:5)

        ! Hardening increments, evaluated BEFORE the stress is advanced so
        ! that every rate is taken at the same state as gradF.
        if (dplast > zero) then
            call hardening_increments(stress, radius, center, syld, &
                biso, Rinf, Ckin, kkin, dradius, dcenter, pstrain)
        else
            dradius    = zero
            dcenter    = zero
        end if

        ! Elastic stress update with the viscoplastic part removed.
        stress(0:5) = stress(0:5) + matmul(DEL, dEps(0:5) - dEps_vp(0:5))

        radius       = radius + dplast*dradius
        center(0:5)  = center(0:5) + dplast*dcenter(0:5)
        pstrain(0:5) = pstrain(0:5) + dEps_vp(0:5)

        return

    end subroutine check_viscoplasticity_expl

    !=========================================================================
    ! VISCO-ELASTO-PLASTIC DI PRISCO - NOVA - LANIER (1993) MODEL
    !
    ! Combines the Nova-Wood (1979) yield surface with mixed isotropic-
    ! kinematic hardening (Di Prisco, Nova & Lanier 1993) and the Perzyna
    ! (1963) overstress viscoplastic kernel.
    !
    ! STATUS: complete and self-consistent, but not yet wired into
    ! calcul_forces_solid_nl.inc, which still drives the Mises law through
    ! check_viscoplasticity.  Enabling it needs the extra state variables
    ! (pc) and parameters (bigM, bigMg, cp, C_af, k_af) in domain_solid.
    !
    ! References
    !   di Prisco C., Nova R., Lanier J. (1993). A mixed isotropic-kinematic
    !   hardening constitutive law for sand. In: Kolymbas D. (ed.) Modern
    !   Approaches to Plasticity, Elsevier, pp. 83-124.
    !   Perzyna P. (1963). The constitutive equations for rate sensitive
    !   plastic materials. Q. Appl. Math. 20(4), 321-332.
    !
    ! -----------------------------------------------------------------------
    ! YIELD SURFACE  (Nova-Wood, translated stress space)
    !
    !   F(sigma, alpha, pc) = qstar**2/bigM**2 + pstar*(pstar - pc)
    !
    !   sigmastar = sigma - alpha      back-stress shifted stress
    !   pstar     = -tr(sigmastar)/3   mean effective stress (compression +)
    !   qstar     = sqrt(3*J2(devstar))
    !   pc        = preconsolidation pressure (isotropic hardening variable)
    !   bigM      = slope of the critical state line in the (p,q) plane
    !
    ! -----------------------------------------------------------------------
    ! PLASTIC POTENTIAL  (non-associated, Nova 1977 stress-dilatancy)
    !
    !   G = qstar**2/bigMg**2 + pstar*(pstar - pcg),   pcg from G = 0
    !
    ! Same elliptic shape as F with slope bigMg <= bigM; bigMg = bigM
    ! recovers associated flow.  The volumetric part of dG/dsigma changes
    ! sign at etastar = qstar/pstar = bigMg: contractant below, dilatant
    ! above, which is the Nova stress-dilatancy rule.
    !
    ! -----------------------------------------------------------------------
    ! PERZYNA KERNEL AND FLOW RULE
    !
    !   phi(F) = (1/eta) * <F/pc**2>**N
    !   d(eps_vp)/dt = phi(F) * nflow,   nflow = gradG/eq_strain_norm(gradG)
    !
    ! F has units of Pa**2 and so does pc**2, so <F/pc**2> is dimensionless.
    ! gradG, in contrast, carries units of Pa (F is quadratic in stress), so
    ! it CANNOT be used as the flow direction directly: eta would have to
    ! absorb a stress unit.  Normalising gradG to unit equivalent strain
    ! norm makes phi the equivalent viscoplastic strain rate and leaves eta
    ! in seconds, exactly as in the Mises law above.
    !
    ! -----------------------------------------------------------------------
    ! HARDENING EVOLUTION  (per unit of the multiplier dp = dt*phi)
    !
    !   Isotropic (Nova-Wood compression law)
    !     dpc = (pc/cp)*(-nflow:Mvector),  cp = (lambda_c - kappa)/(1 + e_0)
    !     Compression of G (negative trace) therefore grows pc.
    !
    !   Kinematic (Armstrong-Frederick recall)
    !     dalpha = C_af*(2/3*A1vector*nflow - k_af*alpha)
    !     Saturates at |alpha| = C_af/k_af.
    !
    ! -----------------------------------------------------------------------
    ! SIGN CONVENTION
    !   Compression positive for pstar and pc.
    !   sigma(0:5) = [s11,s22,s33,s12,s13,s23] (Voigt, tension +),
    !   pstar = -dot(sigmastar,Mvector)/3 with Mvector = [1,1,1,0,0,0].
    !=========================================================================

    !*************************************************************************
    ! NOVA-WOOD STRESS INVARIANTS IN TRANSLATED SPACE
    !
    ! Invariants of the shifted stress sigmastar = sigma - alpha:
    !   pstar    mean effective stress (compression +)
    !   qstar    Mises equivalent deviator
    !   etastar  stress ratio qstar/pstar
    !
    ! The pressure floor keeps etastar and pcg finite as pstar -> 0.  It is
    ! taken relative to the local stress level rather than as an absolute
    ! value, so the routine behaves identically in Pa, kPa or MPa.
    !*************************************************************************

    subroutine nova_wood_invariants(stress, alpha, pstar, qstar, etastar)

        implicit none
        ! intent IN
        real(fpp), dimension(0:5), intent(in)  :: stress, alpha
        ! intent OUT
        real(fpp),                 intent(out) :: pstar, qstar, etastar
        !
        real(fpp), dimension(0:5) :: sstar, devstar
        real(fpp)                 :: pmin

        ! Translated stress  sigmastar = sigma - alpha
        sstar(0:5) = stress(0:5) - alpha(0:5)

        ! Mean effective stress (compression positive)
        pstar = -dot_product(sstar,Mvector)/three

        ! Deviatoric part of sigmastar, then its Mises norm
        call tensor_deviator(sstar,devstar)
        call tau_mises(devstar,qstar)
        qstar = max(qstar,zero)

        ! Pressure floor, relative to the local stress scale
        pmin  = 1.0D-9*max(abs(pstar),qstar,one)
        pstar = sign(max(abs(pstar),pmin),pstar)

        ! Stress ratio
        etastar = qstar/pstar

        return

    end subroutine nova_wood_invariants

    !*************************************************************************
    ! NOVA-WOOD YIELD FUNCTION AND GRADIENT
    !
    !   F = qstar**2/bigM**2 + pstar*(pstar - pc)
    !
    !   dF/dsigma_i = (3/bigM**2)*Avector_i*devstar_i
    !               - ((2*pstar - pc)/3)*Mvector_i
    !
    ! from  dF/dqstar * dqstar/dsigma = (2*qstar/bigM**2)
    !                                 * (3/2*Avector*devstar/qstar)
    ! and   dF/dpstar * dpstar/dsigma = (2*pstar - pc)*(-Mvector/3).
    !*************************************************************************

    subroutine nova_wood_yld_locus(stress, alpha, pc, bigM, FM, gradF)

        implicit none
        ! intent IN
        real(fpp), dimension(0:5), intent(in)  :: stress, alpha
        real(fpp),                 intent(in)  :: pc, bigM
        ! intent OUT
        real(fpp),                 intent(out) :: FM
        real(fpp), dimension(0:5), intent(out) :: gradF
        !
        real(fpp), dimension(0:5) :: sstar, devstar
        real(fpp)                 :: pstar, qstar, etastar

        call nova_wood_invariants(stress, alpha, pstar, qstar, etastar)

        sstar(0:5) = stress(0:5) - alpha(0:5)
        call tensor_deviator(sstar,devstar)

        FM = qstar**2/bigM**2 + pstar*(pstar - pc)

        gradF(0:5) = (three/bigM**2)*Avector(0:5)*devstar(0:5) &
                   - ((two*pstar - pc)/three)*Mvector(0:5)

        return

    end subroutine nova_wood_yld_locus

    !*************************************************************************
    ! NOVA-WOOD PLASTIC POTENTIAL AND GRADIENT  (non-associated)
    !
    !   G = qstar**2/bigMg**2 + pstar*(pstar - pcg)
    !
    ! pcg is the size of G through the current stress, from G = 0:
    !   pcg = pstar + qstar**2/(bigMg**2*pstar)
    !
    !   dG/dsigma_i = (3/bigMg**2)*Avector_i*devstar_i
    !               - ((2*pstar - pcg)/3)*Mvector_i
    !
    ! With that pcg, 2*pstar - pcg = pstar*(1 - (etastar/bigMg)**2), so the
    ! volumetric flow is contractant for etastar < bigMg and dilatant above.
    ! bigMg = bigM gives pcg = pc and dG/dsigma = dF/dsigma.
    !*************************************************************************

    subroutine nova_wood_potential(stress, alpha, bigMg, gradG, pcg)

        implicit none
        ! intent IN
        real(fpp), dimension(0:5), intent(in)  :: stress, alpha
        real(fpp),                 intent(in)  :: bigMg
        ! intent OUT
        real(fpp), dimension(0:5), intent(out) :: gradG
        real(fpp),                 intent(out) :: pcg
        !
        real(fpp), dimension(0:5) :: sstar, devstar
        real(fpp)                 :: pstar, qstar, etastar

        call nova_wood_invariants(stress, alpha, pstar, qstar, etastar)

        sstar(0:5) = stress(0:5) - alpha(0:5)
        call tensor_deviator(sstar,devstar)

        ! Size of G through the current stress point
        pcg = pstar + qstar**2/(bigMg**2*pstar)

        gradG(0:5) = (three/bigMg**2)*Avector(0:5)*devstar(0:5) &
                   - ((two*pstar - pcg)/three)*Mvector(0:5)

        return

    end subroutine nova_wood_potential

    !*************************************************************************
    ! NOVA-WOOD HARDENING RATES
    !
    ! Rates per unit of the viscoplastic multiplier dp = dt*phi(F), so the
    ! caller only has to multiply by dp.  nflow must be the NORMALISED flow
    ! direction, the same one used to build dEps_vp, otherwise the hardening
    ! and the plastic strain would be scaled differently.
    !
    !   dpc    = (pc/cp)*(-nflow:Mvector)
    !   dalpha = C_af*(2/3*A1vector*nflow - k_af*alpha)
    !*************************************************************************

    subroutine nova_wood_hardening(nflow, alpha, pc, cp, C_af, k_af, &
                                   dpc, dalpha)

        implicit none
        ! intent IN
        real(fpp), dimension(0:5), intent(in)  :: nflow, alpha
        real(fpp),                 intent(in)  :: pc, cp, C_af, k_af
        ! intent OUT
        real(fpp),                 intent(out) :: dpc
        real(fpp), dimension(0:5), intent(out) :: dalpha
        !
        real(fpp) :: deps_vp_vol

        ! Viscoplastic volumetric strain rate, compression positive
        deps_vp_vol = -dot_product(nflow,Mvector)

        ! Isotropic hardening (Nova-Wood compression law)
        dpc = (pc/cp)*deps_vp_vol

        ! Kinematic hardening (Armstrong-Frederick)
        dalpha(0:5) = C_af*((two/three)*A1vector(0:5)*nflow(0:5) &
                            - k_af*alpha(0:5))

        return

    end subroutine nova_wood_hardening

    !*************************************************************************
    ! CHECK NOVA-WOOD VISCOPLASTICITY  (entry point)
    !
    ! Perzyna overstress update on the Nova-Wood surface with non-associated
    ! flow, integrated with sub-cycled forward Euler.
    !
    ! A closed-form implicit step like the one used for the Mises law is not
    ! available here: the potential is non-associated and both hardening
    ! variables feed back on F through pstar, so the frozen-direction
    ! radial-return algebra does not close.  The overstress relaxation is
    ! still stiff, with local rate
    !
    !    d(3*mu*phi)/dF ~ H*N*phi/F ,  H = gradF : DEL : nflow
    !
    ! so the step is split into nsub forward-Euler substeps with
    !
    !    nsub = ceil(dt*H*N*phi/F)   clamped to [1, NW_MAXSUB]
    !
    ! which keeps each substep inside the explicit stability limit for the
    ! usual loading rates.  The clamp is reported through nsub_used so the
    ! caller can detect the (rare) saturated case.
    !
    ! Arguments
    ! ---------
    !   dEps(0:5)    : total strain increment
    !   stress(0:5)  : Cauchy stress at start of step, updated on exit
    !   alpha(0:5)   : back-stress tensor, updated on exit
    !   pc           : preconsolidation pressure, updated on exit
    !   pstrain(0:5) : accumulated viscoplastic strain, updated on exit
    !   bigM         : CSL slope of the yield surface
    !   bigMg        : plastic potential slope (bigMg <= bigM)
    !   cp           : plastic compressibility (lambda_c - kappa)/(1 + e_0)
    !   C_af, k_af   : Armstrong-Frederick modulus and recall parameter
    !   eta          : Perzyna viscosity [s]
    !   vp_exp       : Perzyna exponent N (>= 1)
    !   lambda, mu   : elastic Lame constants
    !   dt           : time-step size [s]
    !   nsub_used    : number of substeps actually taken (out, optional)
    !*************************************************************************

    subroutine check_nw_viscoplastic(dEps, stress, alpha, pc, pstrain, &
                                     bigM, bigMg, cp, C_af, k_af,      &
                                     eta, vp_exp, lambda, mu, dt, nsub_used)

        implicit none

        ! ---- intent IN ---------------------------------------------------------
        real(fpp), dimension(0:5), intent(in)    :: dEps
        real(fpp),                 intent(in)    :: bigM, bigMg
        real(fpp),                 intent(in)    :: cp, C_af, k_af
        real(fpp),                 intent(in)    :: eta, vp_exp
        real(fpp),                 intent(in)    :: lambda, mu, dt

        ! ---- intent INOUT ------------------------------------------------------
        real(fpp), dimension(0:5), intent(inout) :: stress, alpha, pstrain
        real(fpp),                 intent(inout) :: pc

        ! ---- intent OUT --------------------------------------------------------
        integer, optional,         intent(out)   :: nsub_used

        ! ---- local -------------------------------------------------------------
        real(fpp), dimension(0:5,0:5) :: DEL
        real(fpp), dimension(0:5)     :: gradF, gradG, nflow, dEps_vp
        real(fpp), dimension(0:5)     :: dEps_sub, dalpha
        real(fpp)                     :: FM, phi_F, pcg, dpc, gnorm
        real(fpp)                     :: overstress, pc2, Hstiff, dtsub, stiffrate
        integer                       :: isub, nsub
        integer, parameter            :: NW_MAXSUB = 1000

        call stiff_matrix(lambda, mu, DEL)

        ! Disabled law: plain elastic increment.
        if (pc <= zero .or. eta <= zero .or. cp <= zero .or. dt <= zero) then
            stress(0:5) = stress(0:5) + matmul(DEL, dEps(0:5))
            if (present(nsub_used)) nsub_used = 0
            return
        endif

        ! ------------------------------------------------------------------ (1)
        ! Substep count from the stiffness of the overstress relaxation at
        ! the start-of-step state.
        ! ------------------------------------------------------------------ (1)
        nsub = 1
        call nova_wood_yld_locus(stress, alpha, pc, bigM, FM, gradF)
        if (FM > zero) then
            pc2        = max(pc*pc,tiny(pc2))
            overstress = FM/pc2
            phi_F      = (one/eta)*overstress**vp_exp
            call nova_wood_potential(stress, alpha, bigMg, gradG, pcg)
            call eq_strain_norm(gradG,gnorm)
            if (gnorm > zero) then
                nflow(0:5) = gradG(0:5)/gnorm
                Hstiff     = dot_product(gradF,matmul(DEL,nflow))
                stiffrate  = abs(Hstiff)*vp_exp*phi_F/FM
                nsub       = max(1,min(NW_MAXSUB,int(dt*stiffrate)+1))
            endif
        endif
        if (present(nsub_used)) nsub_used = nsub

        dtsub        = dt/real(nsub,fpp)
        dEps_sub(0:5) = dEps(0:5)/real(nsub,fpp)

        ! ------------------------------------------------------------------ (2)
        ! Sub-cycled forward Euler.
        ! ------------------------------------------------------------------ (2)
        do isub = 1, nsub

            call nova_wood_yld_locus(stress, alpha, pc, bigM, FM, gradF)

            ! Perzyna kernel, normalised by the squared surface size so that
            ! <F/pc**2> is dimensionless for any exponent.
            pc2        = max(pc*pc,tiny(pc2))
            overstress = max(zero, FM/pc2)
            phi_F      = (one/eta)*overstress**vp_exp

            dEps_vp(0:5) = zero
            if (phi_F > zero) then
                ! Non-associated flow direction, normalised to unit
                ! equivalent strain so that phi is a strain rate.
                call nova_wood_potential(stress, alpha, bigMg, gradG, pcg)
                call eq_strain_norm(gradG,gnorm)
                if (gnorm > zero) then
                    nflow(0:5)   = gradG(0:5)/gnorm
                    dEps_vp(0:5) = dtsub*phi_F*nflow(0:5)

                    ! Hardening rates at the same state as the flow
                    ! direction, i.e. before the stress is advanced.
                    call nova_wood_hardening(nflow, alpha, pc, cp, C_af, k_af, &
                                             dpc, dalpha)
                    pc         = pc         + dtsub*phi_F*dpc
                    alpha(0:5) = alpha(0:5) + dtsub*phi_F*dalpha(0:5)
                endif
            endif

            stress(0:5)  = stress(0:5)  + matmul(DEL, dEps_sub(0:5) - dEps_vp(0:5))
            pstrain(0:5) = pstrain(0:5) + dEps_vp(0:5)

        enddo

        return

    end subroutine check_nw_viscoplastic

    !****************************************************************************
    ! CORRECT STRESS STATE
    !****************************************************************************

    subroutine plastic_corrector (dEps_alpha,stress,center,syld, &
        radius,biso,Rinf,Ckin,kkin,mu,lambda,pstrain)

        implicit none
        real(fpp), dimension(0:5), intent(inout) :: dEps_alpha,stress,center,pstrain
        real(fpp),                      intent(inout) :: radius
        real(fpp),                      intent(in)     :: syld,biso,Rinf,Ckin,kkin,mu,lambda
        real(fpp), dimension(0:5,0:5)                :: DEL
        real(fpp)                                          :: Ttot,deltaTk,qq,R1,dR1,dR2
        real(fpp)                                          :: err0,err1,err2,err3
        real(fpp)                                          :: FM,hard1,hard2,deltaTmin
        real(fpp)                                          :: Resk
        logical                                      :: flag_fail
        real(fpp), dimension(0:5)                     :: gradFM,S1,X1,Epl1
        real(fpp), dimension(0:5)                     :: dS1,dS2,dX1,dX2,dEpl1,dEpl2
        integer                                      :: counter
        call stiff_matrix(lambda,mu,DEL)
        deltaTk = one
        Ttot     = zero
        deltaTmin = 0.001d0 ! 1e-4
        flag_fail = .false.
        counter = 1
        do while ((Ttot.lt.one).and.counter.le.10)
            Resk      = zero
            dS1(0:5) = zero
            dX1(0:5) = zero
            dS2(0:5) = zero
            dX2(0:5) = zero
            dR1        = zero
            dR2        = zero
            dEpl1(0:5) = zero
            dEpl2(0:5) = zero
            Epl1(0:5)  = zero
            ! FIRST ORDER COMPUTATION
            call ep_integration(dEps_alpha*deltaTk,stress,center,radius,syld,&
                mu,lambda,biso,Rinf,Ckin,kkin,dS1,dX1,dR1,dEpl1,hard1,pstrain)

            S1 = stress + dS1
            X1 = center + dX1
            R1 = radius + dR1
            Epl1 = pstrain + dEpl1

            ! SECOND ORDER COMPUTATION
            call ep_integration(dEps_alpha*deltaTk,S1,X1,R1,syld,mu,lambda,&
                biso,Rinf,Ckin,kkin,dS2,dX2,dR2,dEpl2,hard2,Epl1)

            ! TEMPORARY VARIABLES
            S1 = stress + half*(dS1+dS2)
            X1 = center + half*(dX1+dX2)
            R1 = radius + half*(dR1+dR2)
            Epl1 = pstrain + half*(dEpl1+dEpl2)

            ! ERROR
            call tau_mises(dS2-dS1,err0)
            call tau_mises(S1,err1)
            call tau_mises(dX2-dX1,err2)
            call tau_mises(X1,err3)
            Resk = max(epsilon(Resk),half*err0/err1,half*err2/err3)

            ! CHECK CONVERGENCE
            if (Resk.le.STOL) then
                stress = S1
                center = X1
                radius = R1
                pstrain = Epl1

                call mises_yld_locus (stress, center,radius,syld,FM,gradFM)
                if (FM.gt.FTOL) then
                    call drift_corr(stress,center,radius,syld,&
                        biso,Rinf,Ckin,kkin,lambda,mu,pstrain)
                endif

                qq = min(0.9d0*sqrt(STOL/Resk),1.1d0)
                if (flag_fail) then
                    qq = min(qq,one)
                endif
                flag_fail=.false.
                counter=1
                Ttot=Ttot+deltaTk
                deltaTk=qq*deltaTk
                deltaTk=max(deltaTk,deltaTmin)
                deltaTk=min(deltaTk,one-Ttot)
            else
                counter = counter+1
                qq=max(0.90d0*sqrt(STOL/Resk),0.1d0)
                deltaTk=max(qq*deltaTk,deltaTmin)
                flag_fail=.true.
            end if
        end do
        if (counter.eq.10)then
            write(*,*) "FAILED CORRECTION"
            stop
        endif
        !
        return
        !
    end subroutine plastic_corrector

    !****************************************************************************
    ! ELASTO-PLASTIC INTEGRATOR
    !****************************************************************************

    subroutine ep_integration(dStrain,Stress,center,radius,syld,mu,lambda,biso,Rinf,&
        Ckin,kkin,dStress,dcenter,dradius,dpstrain,hard,pstrain)
        ! intent IN
        real(fpp)                     , intent(in) :: radius,syld,mu,lambda,biso,Rinf,Ckin,kkin
        real(fpp), dimension(0:5), intent(in) :: dstrain,stress,center,pstrain
        ! intent INOUT
        real(fpp), dimension(0:5), intent(inout):: dstress,dcenter,dpstrain
        real(fpp),                      intent(inout):: dradius
        ! intent OUT
        real(fpp),                      intent(out)  :: hard
        real(fpp), dimension(0:5)                 :: gradF
        real(fpp), dimension(0:5,0:5)            :: DEL
        real(fpp)                                      :: Fmises,dPlast

        ! PREDICTION
        call mises_yld_locus (Stress,center,radius,syld,Fmises,gradF)
        call stiff_matrix(lambda,mu,DEL)

        ! PLASTIC MULTIPLIER
        call compute_plastic_modulus(dStrain,Stress,center,radius,mu,lambda,syld, &
            biso,Rinf,Ckin,kkin,dPlast,hard,pstrain)

        ! INCREMENTS
        call hardening_increments(Stress,radius,center,syld, &
            biso,Rinf,Ckin,kkin,dradius,dcenter,pstrain)

        dradius        = dPlast*dradius
        dcenter(0:5) = dPlast*dcenter(0:5)
        dpstrain(0:5) = dPlast*gradF(0:5)
        dstress = matmul(DEL,dstrain-dpstrain)
        !
        return
        !
    end subroutine ep_integration

    !****************************************************************************
    ! PLASTIC MULTIPLIER
    !****************************************************************************

    subroutine compute_plastic_modulus(dstrain,stress,center,radius,mu,lambda, &
        syld,biso,Rinf,Ckin,kkin,dPlastM,hard,pstrain)
        ! intent IN
        real(fpp),                      intent(in) :: mu,lambda,syld
        real(fpp),                      intent(in) :: radius,biso,Rinf,Ckin,kkin
        real(fpp), dimension(0:5), intent(in) :: dstrain,stress,center,pstrain
        ! intent OUT
        real(fpp),                      intent(out):: dPlastM,hard
        !
        real(fpp)                                      :: Ah,FM,PHI,PlastM
        real(fpp), dimension(0:5)                 :: tempv,gradFM
        real(fpp), dimension(0:5,0:5)            :: DEL

        call stiff_matrix(lambda,mu,DEL)

        call mises_yld_locus(stress,center,radius,syld,FM,gradFM)

        PlastM = sqrt(two/three*dot_product(pstrain,pstrain))
        PHI  = one+(PSI-one)*exp(-OMEGA*PlastM)
        hard = PHI*Ckin+biso*(Rinf-radius)
        hard = hard-kkin*dot_product(center,gradFM)

        dPlastM = zero
        tempv(0:5) = zero
        !
        tempv(0:5) = gradFM
        tempv(0:5) = matmul(DEL,tempv)
        Ah = dot_product(tempv,gradFM)
        !
        tempv(0:5) = zero
        tempv(0:5) = matmul(DEL,dstrain)
        dPlastM = dot_product(gradFM,tempv)
        dPlastM = dPlastM/(Ah+hard)
        dPlastM = max(zero,dPlastM)
        !
        return
        !
    end subroutine compute_plastic_modulus


    !****************************************************************************
    ! HARDENING INCREMENTS
    !****************************************************************************

    subroutine hardening_increments(stress,radius,center,syld, &
        biso,rinf,ckin,kkin,dradius,dcenter,pstrain)

        ! INCREMENTS OF INTRINSIC STATIC VARIABLES
        ! intent IN
        real(fpp),                      intent(in) :: syld,radius
        real(fpp),                      intent(in) :: biso,rinf,ckin,kkin
        real(fpp), dimension(0:5), intent(in) :: stress,center,pstrain
        ! intent OUT
        real(fpp),                      intent(out):: dradius
        real(fpp), dimension(0:5), intent(out):: dcenter
        !
        real(fpp)                                      :: FM,PlastM,PHI
        real(fpp), dimension(0:5)                 :: gradFM

        ! INCREMENT IN ISOTROPIC HARDENING VARIABLES (R)
        dradius = biso*(rinf-radius)

        ! INCREMENT IN KINEMATIC HARDENING VARIABLES (Xij)
        PlastM = sqrt(two/three*dot_product(pstrain,pstrain))
        PHI  = one+(PSI-one)*exp(-OMEGA*PlastM)
        call mises_yld_locus (stress,center,radius,syld,FM,gradFM)
        dcenter(0:5) = (two*PHI*ckin/three)*A1vector(0:5)*gradFM(0:5)-kkin*center(0:5)
        !
        return
        !
    end subroutine hardening_increments

    !****************************************************************************
    ! DRIFT CORRECTION (RADIAL RETURN)
    !****************************************************************************

    subroutine drift_corr(stress,center,radius,syld, &
        biso,Rinf,Ckin,kkin,lambda,mu,pstrain)
        ! intent IN
        real(fpp),                      intent(in)     :: lambda,mu,syld,biso,Rinf,Ckin,kkin
        ! intent INOUT
        real(fpp), dimension(0:5), intent(inout) :: stress,center,pstrain
        real(fpp),                      intent(inout) :: radius
        real(fpp)                                          :: F0,F1,beta,hard,radiust,PlastM,PHI
        real(fpp), dimension(0:5)                     :: gradF0,gradF1,dstress,stresst,centert,tempv
        real(fpp), dimension(0:5,0:5)                :: DEL
        integer                                      :: counter
        real(fpp), parameter                            :: FTOL_DRIFT =    0.000001D0
        ! INITIAL PLASTIC CONDITION
        call mises_yld_locus(stress,center,radius,syld,F0,gradF0)
        call stiff_matrix(lambda,mu,DEL)

        do counter=0,4
            ! MISES FUNCTION
            call mises_yld_locus(stress,center,radius,syld,F0,gradF0)
            ! COMPUTE HARDENING INCREMENTS
            PlastM = sqrt(two/three*dot_product(pstrain,pstrain))
            PHI  = one+(PSI-one)*exp(-OMEGA*PlastM)
            hard = biso*(Rinf-radius)
            hard = hard + PHI*Ckin
            hard = hard - kkin*dot_product(gradF0,center)
            ! COMPUTE BETA FOR DRIFT CORRECTION
            beta = zero
            tempv(0:5) = gradF0(0:5)
            tempv(0:5) = matmul(DEL,gradF0)
            beta = dot_product(tempv,gradF0)
            beta=F0/(hard+beta)
            ! STRESS-STRAIN-HARDENING CORRECTION
            dstress(0:5) = zero
            dstress(0:5) = -beta*tempv
            call update_stress(stress,stresst,dstress)
            centert = center+beta*((two*PHI*Ckin/three)*A1vector*gradF0-center*kkin)
            radiust = radius+beta*(Rinf-radius)*biso

            ! CHECK DRIFT
            call mises_yld_locus(stresst,centert,radiust,syld,F1,gradF1)
            if (abs(F1).gt.abs(F0)) then
                beta    = F0/dot_product(gradF0,gradF0)
                dstress = -beta*gradF0
                call update_stress(stress,stresst,dstress)
                centert = center
                radiust = radius
                call mises_yld_locus(stresst,centert,radiust,syld,F1,gradF1)
            endif
            stress = stresst
            center = centert
            radius = radiust
            pstrain = pstrain+beta*gradF0
            if (abs(F1).le.FTOL_DRIFT) then
                write(*,*) 'drift',F1
                exit
            endif
        enddo
        if (abs(F1).gt.FTOL) then
            write(*,*) "DRIFT NOT CORRECTED"
        endif
        !
        return
        !
    end subroutine drift_corr

    subroutine gotoFtan(start0,dtrial0,F0,Ftrial,center,radius,s0,alpha)
        real(fpp), dimension(0:5), intent(in)     :: start0,dtrial0,center
        real(fpp),                      intent(in)     :: radius,s0
        real(fpp),                      intent(inout) :: F0,Ftrial
        real(fpp),                      intent(out)    :: alpha
        real(fpp), dimension(0:5)                     :: start,gradF,dev,dev_temp,temp,dev0
        real(fpp)                                          :: Fstart,err0,err1,beta
        integer                                      :: counter
        call tensor_deviator(start0,dev0)
        alpha=F0/(F0-Ftrial)
        start(0:5)=start0(0:5)
        temp=start+alpha*dtrial0
        do counter=0,9
            call tensor_deviator(temp, dev_temp)
            call tensor_deviator(start,dev)
            call tau_mises(-dev+dev_temp,err0)
            call tau_mises(dev-dev0,err1)
            err0=err0/err1
            start(0:5)=temp(0:5)
            call mises_yld_locus(start,center,radius,s0,Fstart,gradF)
            if (abs(Fstart).le.FTOL .or. err0.lt.0.000001) then
                exit
            end if
            beta=sum(gradF(0:5)*dtrial0(0:5))
            alpha=alpha-Fstart/beta
            temp(0:5)=start(0:5)-(Fstart/beta)*dtrial0(0:5)
        end do
    end subroutine gotoFtan

    subroutine gotoFsec(start0,dtrial0,F0,Ftrial,center,radius,s0,alpha)
        real(fpp), dimension(0:5), intent(in)     :: start0,dtrial0,center
        real(fpp),                      intent(in)     :: radius,s0
        real(fpp),                      intent(inout) :: F0,Ftrial
        real(fpp),                      intent(out)    :: alpha
        real(fpp), dimension(0:5)                     :: start,gradF,dev,dev_temp,temp,dev0
        real(fpp)                                          :: alphanew,err0,err1,beta
        integer                                      :: counter
        call tensor_deviator(start0,dev0)
        alpha=F0/(F0-Ftrial)
        beta=0d0
        alphanew=0d0
        start(0:5)=start0(0:5)
        temp(0:5)=start(0:5)+alpha*dtrial0(0:5)
        do counter=0,9
            call tensor_deviator(temp, dev_temp)
            call tensor_deviator(start,dev)
            call tau_mises(-dev+dev_temp,err0)
            call tau_mises(dev-dev0,err1)
            err0=err0/err1
            call mises_yld_locus(start,center,radius,s0,F0,gradF)
            call mises_yld_locus(temp,center,radius,s0,Ftrial,gradF)
            start(0:5)=temp(0:5)
            if (abs(Ftrial).le.FTOL .or. err0.lt.0.0000001) exit
            alphanew=alpha-(Ftrial/(Ftrial-F0))*(alpha-beta)
            beta=alpha
            alpha=alphanew
            temp(0:5)=start(0:5)-(alpha-beta)*dtrial0(0:5)

        enddo

    end subroutine gotoFsec

    !****************************************************************************
    ! FIND INTERSECTION
    !****************************************************************************

    subroutine gotoFpegasus(start0,dtrial,center,radius,s0,nsub,alpha)
        real(fpp), dimension(0:5), intent(in)     :: start0,dtrial,center
        real(fpp),                      intent(in)     :: radius,s0
        integer,                  intent(in)     :: nsub
        real(fpp),                      intent(out)    :: alpha
        real(fpp), dimension(0:5)                     :: stress0,stress1,stress,gradF
        real(fpp)                                          :: dalpha,alpha0,alpha1,F0,F1,FM,Fsave
        integer                                      :: counter0,counter1
        logical                                      :: flagxit

        alpha0  = zero
        alpha1  = one
        call update_stress(start0,stress0,alpha0*dtrial)
        call update_stress(start0,stress1,alpha1*dtrial)

        call mises_yld_locus(stress0,center,radius,s0,F0,gradF)
        call mises_yld_locus(stress1,center,radius,s0,F1,gradF)

        ! LOAD REVERSAL
        if (nsub.gt.1) then
            Fsave=F0
            do counter0=0,2
                dalpha = (alpha1-alpha0)/nsub
                flagxit=.false.
                do counter1=0,nsub-1
                    alpha  = alpha0+dalpha
                    call update_stress(start0,stress,alpha*dtrial)
                    call mises_yld_locus(stress,center,radius,s0,FM,gradF)
                    if (FM.gt.FTOL) then
                        alpha1=alpha
                        if (F0.lt.-FTOL) then
                            F1=FM
                            flagxit=.true.
                        else
                            alpha0=zero
                            F0=Fsave
                        endif
                        exit
                    else
                        alpha0=alpha
                        F0=FM
                    endif
                end do
                if (flagxit) then
                    exit
                endif
            end do
            call update_stress(start0,stress0,alpha0*dtrial)
            call update_stress(start0,stress1,alpha1*dtrial)
            call mises_yld_locus(stress0,center,radius,s0,F0,gradF)
            call mises_yld_locus(stress1,center,radius,s0,F1,gradF)

!                if ((F0.lt.-FTOL).and.(F1.gt.FTOL)) then
!
!                endif
        endif

        ! ORIGINAL PEGASUS ALGORITHM
        do counter0=0,9
            alpha  = alpha1-F1*(alpha1-alpha0)/(F1-F0)
            call update_stress(start0,stress,alpha*dtrial)

            call mises_yld_locus(stress,center,radius,s0,FM,gradF)
            if (abs(FM).le.FTOL) then ! abs(FS)<=FTOL ---> INTERSECTION FOUND
                exit ! INTERSECTION FOUND
            else
                if (FM*F0.lt.zero) then
                    alpha1=alpha0
                    F1=F0
                else
                    F1 = F1*F0/(FM+F0)
                endif
                F0=FM
                alpha0=alpha
            endif
        end do
!          if (FM.gt.FTOL) then
!                write(*,*) "WARNING: F>TOL!!!!!!!!!"
!          endif
    end subroutine gotoFpegasus

end module nonlinear

!! Local Variables:
!! mode: f90
!! show-trailing-whitespace: t
!! End:
!! vim: set sw=4 ts=8 et tw=80 smartindent : !!
