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
        real(fpp), intent(in)  :: radius,syld
        real(fpp), dimension(0:5), intent(in)  :: stress,center
        ! intent OUT
        real(fpp), intent(out) :: FM
        real(fpp), dimension(0:5), intent(out) :: gradF
        !
        real(fpp), dimension(0:5) :: dev
        real(fpp) :: tau_eq
        ! COMPUTE STRESS COMPONENTS
        call tensor_deviator(stress,dev)
        ! COMPUTE MISES FUNCTION
        call tau_mises(dev-center,tau_eq)
        ! COMPUTE MISES FUNCTION GRADIENT
        FM     = tau_eq - syld - radius
        gradF = three*half*Avector*(dev-center)/(max(tau_eq,0.00000001d0))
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
    ! CHECK VISCOPLASTICITY (PERZYNA OVERSTRESS MODEL)
    !
    ! Instead of enforcing the consistency condition f = 0, the viscoplastic
    ! strain increment is computed directly as:
    !
    !    deltaepsilon_vp = deltat * phi(F) * gradg
    !
    ! where the Perzyna kernel is:
    !
    !    phi(F) = (1/eta) * < F / syld >**N
    !
    ! with <x> = max(0, x) (Macaulay bracket).
    !
    ! The stress is then updated elastically from the total strain minus the
    ! viscoplastic part, and hardening variables are incremented in the same
    ! way as in ep_integration.
    !
    ! Arguments
    ! ---------
    !    dEps         : total strain increment (in)
    !    stress       : stress at start of step, updated on exit (inout)
    !    center       : back-stress tensor (inout)
    !    radius       : isotropic hardening variable (inout)
    !    pstrain      : accumulated plastic strain tensor (inout)
    !    syld         : initial yield stress
    !    eta          : viscosity parameter  (> 0)
    !    vp_exp       : Perzyna exponent N    (>= 1)
    !    biso,Rinf    : isotropic hardening parameters
    !    Ckin,kkin    : kinematic hardening parameters
    !    lambda,mu    : elastic Lame constants
    !    dt           : time-step size
    !    dEps_vp      : viscoplastic strain increment (out)
    !****************************************************************************

    subroutine check_viscoplasticity(dEps, stress, center, radius, &
        pstrain, syld, eta, vp_exp, biso, Rinf, Ckin, kkin, lambda, &
        mu, dt)

        implicit none

        ! ---- intent IN ---------------------------------------------------------
        real(fpp), intent(in)  :: syld, eta, vp_exp
        real(fpp), intent(in)  :: biso, Rinf, Ckin, kkin
        real(fpp), intent(in)  :: lambda, mu, dt
        real(fpp), dimension(0:5), intent(in) :: dEps

        ! ---- intent INOUT ------------------------------------------------------
        real(fpp), dimension(0:5), intent(inout)    :: stress, center, pstrain
        real(fpp), intent(inout)                    :: radius

        ! ---- local -------------------------------------------------------------
        real(fpp), dimension(0:5)     :: dEps_vp
        real(fpp), dimension(0:5,0:5) :: DEL
        real(fpp), dimension(0:5)     :: gradF, dstress, dcenter
        real(fpp)                     :: FM, phi_F, dradius
        real(fpp)                     :: overstress, hard

        ! ------------------------------------------------------------------ (1)
        ! Evaluate the yield function F at the current stress state.
        ! gradF = df/dsigma = dg/dsigma  (associated flow rule, Mises surface)
        ! ------------------------------------------------------------------ (1)
        call mises_yld_locus(stress, center, radius, syld, FM, gradF)

        ! ------------------------------------------------------------------ (2)
        ! Perzyna kernel  phi(F) = (1/eta) * < F/syld >**N
        ! Macaulay bracket ensures phi = 0 whenever F le 0.
        ! ------------------------------------------------------------------ (2)
        overstress = max(zero, FM / syld) ! <F/syld>  (dimensionless)
        phi_F      = (one / eta) * overstress**vp_exp
        ! write(*,*) "phi_F =", phi_F, ", overstress =", overstress, ", FM = ", FM
        ! ------------------------------------------------------------------ (3)
        ! Viscoplastic strain increment  deltaeps_vp = deltat * phi(F) * gradg
        ! ------------------------------------------------------------------ (3)
        dEps_vp(0:5) = dt * phi_F * gradF(0:5)

        ! ------------------------------------------------------------------ (4)
        ! Elastic stress update with the visco-plastic part removed:
        !    delta sigma= DEL : (deltaeps - deltaeps_vp)
        ! ------------------------------------------------------------------ (4)
        call stiff_matrix(lambda, mu, DEL)
        dstress(0:5) = matmul(DEL, dEps(0:5) - dEps_vp(0:5))
        stress(0:5)  = stress(0:5) + dstress(0:5)

        ! ------------------------------------------------------------------ (5)
        ! Hardening increments (same evolution laws as ep_integration).
        ! The scalar multiplier here is  deltat * phi(F)  instead of dPlast.
        ! ------------------------------------------------------------------ (5)
        if (phi_F > zero) then
            call hardening_increments(stress, radius, center, syld, &
                biso, Rinf, Ckin, kkin, dradius, dcenter, pstrain)
            radius        = radius       + dt * phi_F * dradius
            center(0:5)   = center(0:5)  + dt * phi_F * dcenter(0:5)
            
        end if
        pstrain(0:5)  = pstrain(0:5) + dEps_vp(0:5)
        return

    end subroutine check_viscoplasticity

!=========================================================================
    ! VISCOELASTOPLASTIC DI PRISCO – NOVA – LANIER (1993) MODEL
    !
    ! Combines the Nova–Wood (1979) yield surface with mixed isotropic–
    ! kinematic hardening (Di Prisco, Nova & Lanier 1993) and the Perzyna
    ! (1963) overstress viscoplastic kernel.
    !
    ! Reference:
    !   di Prisco C., Nova R., Lanier J. (1993). A mixed isotropic–kinematic
    !   hardening constitutive law for sand. In: Kolymbas D. (ed.) Modern
    !   Approaches to Plasticity, Elsevier, pp. 83–124.
    !   Perzyna P. (1963). The constitutive equations for rate sensitive
    !   plastic materials. Q. Appl. Math. 20(4), 321–332.
    !
    ! -----------------------------------------------------------------------
    ! YIELD SURFACE  (Nova–Wood, translated stress space)
    !
    !   F(stress, alpha, p_c) = q***2 / M**2 + p* * (p* - p_c)
    !
    ! where:
    !   stress*  = stress - alpha          back-stress shifted stress
    !   p*  = -tr(stress*) / 3    mean effective stress (compression positive)
    !   q*  = √(3*J₂(s*))   Mises deviator of stress*
    !   p_c = preconsolidation pressure  (isotropic hardening variable)
    !   M   = slope of critical state line in (p',q) space
    !
    ! -----------------------------------------------------------------------
    ! PLASTIC POTENTIAL  (non-associated, Nova 1977 stress-dilatancy)
    !
    !   G = q***2 / Mg**2 + p* * (p* - p_cg)
    !
    ! Same elliptic shape as F but with slope Mg <= M.
    ! p_cg is defined implicitly so G passes through the current stress:
    !   p_cg = p* + q***2 / (Mg**2 * p*)
    ! Setting Mg = M recovers associated flow.
    !
    ! -----------------------------------------------------------------------
    ! PERZYNA OVERSTRESS KERNEL
    !
    !   phi(F) = (1/eta) * ⟨F / p_c**2⟩**N
    !
    ! where:
    !   ⟨x⟩ = max(0, x)     Macaulay bracket
    !   eta    = viscosity parameter  [s * Pa**(2N-2)]  (time unit: seconds)
    !   N    = Perzyna exponent     (dimensionless, >= 1)
    !   p_c**2 = normalisation by the squared surface size (dimensional consistency:
    !          F has units Pa**2, so F/p_c**2 is dimensionless)
    !
    ! When F <= 0 the bracket vanishes => phi = 0 => purely elastic response.
    ! No yield-surface intersection search is needed.
    !
    ! -----------------------------------------------------------------------
    ! VISCOPLASTIC STRAIN RATE
    !
    !   epṡ_vp = phi(F) * dG/dstress
    !
    ! Integrated over time step deltat (explicit Euler):
    !   deltaeps_vp = deltat * phi(F) * dG/dstress
    !
    ! -----------------------------------------------------------------------
    ! STRESS UPDATE
    !
    !   deltastress = D_el : (deltaeps - deltaeps_vp)
    !
    ! where D_el is the constant isotropic elastic stiffness (Lame).
    !
    ! -----------------------------------------------------------------------
    ! HARDENING EVOLUTION  (scaled by deltat * phi(F) instead of dlambda)
    !
    !   Isotropic (volumetric compression law):
    !     deltap_c = (p_c / c_p) * deltaeps_vp_vol
    !          = (p_c / c_p) * (-Mvector * dG/dstress) * deltat * phi(F)
    !     where c_p = (lambda_c - kappa)/(1+e_0)  plastic compressibility
    !
    !   Kinematic (Armstrong–Frederick recall):
    !     deltaalpha = C_af * [2/3 * A1vector * dG/dstress - k_af * alpha] * deltat * phi(F)
    !     Saturates at alpha_inf = C_af / k_af
    !
    ! -----------------------------------------------------------------------
    ! PARAMETERS
    !   M      : CSL slope in (p',q)  ≈ 6sinphi/(3-sinphi)
    !   Mg     : plastic potential slope  (Mg <= M)
    !   c_p    : plastic compressibility  = (lambda_c - kappa)/(1+e_0)
    !   C_af   : A-F kinematic modulus
    !   k_af   : A-F recall parameter   (alpha_inf = C_af/k_af)
    !   eta    : Perzyna viscosity  [s * Pa**(2N-2)]
    !   vp_exp : Perzyna exponent N
    !   lambda, mu : elastic Lame constants
    !
    ! -----------------------------------------------------------------------
    ! SIGN CONVENTION
    !   Compression positive for p', p_c.
    !   stress(0:5) = [stress₁₁, stress₂₂, stress₃₃, stress₁₂, stress₁₃, stress₂₃]  (Voigt, tension +).
    !   p* = -dot(stress*, Mvector)/3   with Mvector = [1,1,1,0,0,0].
    !=========================================================================


    !*************************************************************************
    ! NOVA-WOOD STRESS INVARIANTS IN TRANSLATED SPACE
    !
    ! Computes the stress invariants of the shifted stress stress* = stress - alpha:
    !   p*      mean effective stress (compression +)
    !   q*      Mises equivalent deviator
    !   eta*      stress ratio q*/p*
    !
    ! A small pressure floor avoids division by zero when p* => 0.
    !*************************************************************************

    subroutine nova_wood_invariants(stress, alpha, pstar, qstar, etastar)

        implicit none
        real(fpp), dimension(0:5), intent(in)  :: stress, alpha
        real(fpp),                 intent(out) :: pstar, qstar, etastar
        !
        real(fpp), dimension(0:5) :: sstar, devstar
        real(fpp)                 :: pmin

        ! Translated stress  stress* = stress - alpha
        sstar(0:5) = stress(0:5) - alpha(0:5)

        ! Mean effective stress (compression positive)
        pstar = -dot_product(sstar, Mvector) / three

        ! Pressure floor: avoid p* = 0 singularity in stress-ratio and pcg
        pmin  = 1.0D-6 * max(abs(pstar), one)
        pstar = sign(max(abs(pstar), pmin), pstar)

        ! Deviatoric part of stress*, then Mises norm
        call tensor_deviator(sstar, devstar)
        call tau_mises(devstar, qstar)
        qstar = max(qstar, zero)

        ! Stress ratio
        etastar = qstar / pstar

        return

    end subroutine nova_wood_invariants


    !*************************************************************************
    ! NOVA-WOOD YIELD FUNCTION AND GRADIENT
    !
    !   F = q***2 / M**2 + p*(p* - p_c)
    !
    ! Gradient in Voigt notation:
    !   dF/dstress_i = (3/M**2) * Avector_i * s*_i
    !             - (2p* - p_c)/3 * Mvector_i
    !
    ! Derivation:
    !   dF/dq* * dq*/dstress = (2q*/M**2) * (3/2 * Avector * s* / q*)
    !                    = (3/M**2) * Avector * s*
    !   dF/dp* * dp*/dstress = (2p*-p_c) * (-Mvector/3)
    !*************************************************************************

    subroutine nova_wood_yld_locus(stress, alpha, pc, bigM, FM, gradF)

        implicit none
        real(fpp), dimension(0:5), intent(in)  :: stress, alpha
        real(fpp),                 intent(in)  :: pc, bigM
        real(fpp),                 intent(out) :: FM
        real(fpp), dimension(0:5), intent(out) :: gradF
        !
        real(fpp), dimension(0:5) :: sstar, devstar
        real(fpp)                 :: pstar, qstar, etastar

        call nova_wood_invariants(stress, alpha, pstar, qstar, etastar)

        sstar(0:5) = stress(0:5) - alpha(0:5)
        call tensor_deviator(sstar, devstar)

        ! Yield function value
        FM = qstar**2 / bigM**2 + pstar * (pstar - pc)

        ! Gradient  dF/dstress
        gradF(0:5) = (three / bigM**2) * Avector(0:5) * devstar(0:5) &
                   - ((two*pstar - pc) / three) * Mvector(0:5)

        return

    end subroutine nova_wood_yld_locus


    !*************************************************************************
    ! NOVA-WOOD PLASTIC POTENTIAL AND GRADIENT  (non-associated)
    !
    !   G = q***2 / Mg**2 + p*(p* - p_cg)
    !
    ! p_cg is the implicit size of G at the current stress point:
    !   p_cg = p* + q***2 / (Mg**2 * p*)
    !   (obtained by imposing G = 0 at current stress)
    !
    ! Gradient:
    !   dG/dstress_i = (3/Mg**2) * Avector_i * s*_i
    !             - (2p* - p_cg)/3 * Mvector_i
    !
    ! When Mg = M: p_cg = p_c and dG/dstress = dF/dstress  (associated flow).
    !*************************************************************************

    subroutine nova_wood_potential(stress, alpha, bigMg, gradG, pcg)

        implicit none
        real(fpp), dimension(0:5), intent(in)  :: stress, alpha
        real(fpp),                 intent(in)  :: bigMg
        real(fpp), dimension(0:5), intent(out) :: gradG
        real(fpp),                 intent(out) :: pcg
        !
        real(fpp), dimension(0:5) :: sstar, devstar
        real(fpp)                 :: pstar, qstar, etastar

        call nova_wood_invariants(stress, alpha, pstar, qstar, etastar)

        sstar(0:5) = stress(0:5) - alpha(0:5)
        call tensor_deviator(sstar, devstar)

        ! Implicit size of G passing through current stress
        pcg = pstar + qstar**2 / (bigMg**2 * pstar)

        ! Gradient  dG/dstress
        gradG(0:5) = (three / bigMg**2) * Avector(0:5) * devstar(0:5) &
                   - ((two*pstar - pcg) / three) * Mvector(0:5)

        return

    end subroutine nova_wood_potential


    !*************************************************************************
    ! NOVA-WOOD HARDENING INCREMENTS  (unit increments per unit multiplier)
    !
    ! Returns the hardening rates per unit of the viscoplastic multiplier
    ! (dt * phi(F)) -- identical in form to those used in the rate-independent
    ! model but applied here as dt*phi(F) rather than dlambda.
    !
    ! Isotropic (Nova–Wood compression law):
    !   dp_c = (p_c / c_p) * deps_vp_vol
    !        = (p_c / c_p) * (-Mvector * dG/dstress)
    !   Sign: volumetric compression of G (negative trace) => p_c increases.
    !
    ! Kinematic (Armstrong–Frederick):
    !   dalpha = C_af * [2/3 * A1vector * dG/dstress - k_af * alpha]
    !   Saturates at alpha_inf = C_af / k_af.
    !*************************************************************************

    subroutine nova_wood_hardening(gradG, alpha, pc, cp, C_af, k_af, &
                                    dpc, dalpha)

        implicit none
        real(fpp), dimension(0:5), intent(in)  :: gradG, alpha
        real(fpp),                 intent(in)  :: pc, cp, C_af, k_af
        real(fpp),                 intent(out) :: dpc
        real(fpp), dimension(0:5), intent(out) :: dalpha
        !
        real(fpp) :: deps_vp_vol

        ! Plastic volumetric strain rate (compression positive => positive dpc)
        deps_vp_vol = -dot_product(gradG, Mvector)

        ! Isotropic hardening
        dpc = (pc / cp) * deps_vp_vol

        ! Kinematic hardening (Armstrong–Frederick)
        dalpha(0:5) = C_af * ((two/three) * A1vector(0:5) * gradG(0:5) &
                              - k_af * alpha(0:5))

        return

    end subroutine nova_wood_hardening


    !*************************************************************************
    ! CHECK NOVA-WOOD VISCOPLASTICITY  (entry point)
    !
    ! Viscoelastoplastic update following Perzyna (1963) overstress theory
    ! with the Nova–Wood yield surface and non-associated flow rule.
    !
    ! Algorithm (one-pass, no iteration required):
    !   (1) Evaluate F(stress, alpha, p_c) and dF/dstress
    !   (2) Compute Perzyna kernel  phi = (1/eta)*⟨F/p_c**2⟩**N
    !   (3) Compute flow direction  dG/dstress  (non-associated)
    !   (4) Viscoplastic strain increment  deltaeps_vp = deltat * phi * dG/dstress
    !   (5) Elastic stress update  deltastress = D_el:(deltaeps - deltaeps_vp)
    !   (6) Update hardening variables  p_c, alpha  (scaled by deltat * phi)
    !
    ! When F <= 0: phi = 0 => deltaeps_vp = 0 => purely elastic step.
    ! No yield-surface intersection search, no drift correction.
    !
    ! Arguments
    ! ---------
    !   dEps(0:5)   : total strain increment
    !   stress(0:5) : Cauchy stress at start of step, updated on exit
    !   alpha(0:5)  : back-stress tensor, updated on exit
    !   pc          : preconsolidation pressure, updated on exit
    !   pstrain(0:5): accumulated viscoplastic strain tensor, updated on exit
    !   bigM        : CSL slope (yield surface)
    !   bigMg       : plastic potential slope (Mg <= M; Mg = M => associated)
    !   cp          : plastic compressibility  = (lambda_c - kappa)/(1 + e_0)
    !   C_af        : Armstrong–Frederick kinematic modulus
    !   k_af        : Armstrong–Frederick recall parameter
    !   eta         : Perzyna viscosity  [s * Pa**(2N-2)]
    !   vp_exp      : Perzyna exponent N  (>= 1)
    !   lambda, mu  : elastic Lame constants
    !   dt          : time step size  [s]
    !*************************************************************************

    subroutine check_nw_viscoplastic(dEps, stress, alpha, pc, pstrain, &
                                      bigM, bigMg, cp, C_af, k_af,     &
                                      eta, vp_exp, lambda, mu, dt)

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

        ! ---- local -------------------------------------------------------------
        real(fpp), dimension(0:5,0:5) :: DEL
        real(fpp), dimension(0:5)     :: gradF, gradG, dEps_vp, dstress, dalpha
        real(fpp)                     :: FM, phi_F, pcg, dpc
        real(fpp)                     :: overstress, pc2

        ! ------------------------------------------------------------------ (1)
        ! Yield function F and gradient dF/dstress in translated stress space.
        ! ------------------------------------------------------------------ (1)
        call nova_wood_yld_locus(stress, alpha, pc, bigM, FM, gradF)

        ! ------------------------------------------------------------------ (2)
        ! Perzyna kernel  phi(F) = (1/eta) * ⟨F / p_c**2⟩**N
        !
        ! Normalisation: F has units [Pa**2], p_c**2 has units [Pa**2].
        ! The ratio F/p_c**2 is dimensionless -- correct for any N.
        ! The Macaulay bracket max(0,*) ensures phi = 0 when F <= 0,
        ! so no explicit yield-surface check is required.
        ! ------------------------------------------------------------------ (2)
        pc2        = max(pc * pc, 1.0D-20)   ! avoid division by zero
        overstress = max(zero, FM / pc2)      ! max(0, F / p_c**2) dimensionless
        phi_F      = (one / eta) * overstress**vp_exp

        ! ------------------------------------------------------------------ (3)
        ! Flow direction  dG/dstress  (non-associated Nova–Wood potential).
        ! pcg is the implicit size of G at the current stress (returned for
        ! information; not used further).
        ! ------------------------------------------------------------------ (3)
        call nova_wood_potential(stress, alpha, bigMg, gradG, pcg)

        ! ------------------------------------------------------------------ (4)
        ! Viscoplastic strain increment  deltaeps_vp = deltat * phi(F) * dG/dstress
        ! ------------------------------------------------------------------ (4)
        dEps_vp(0:5) = dt * phi_F * gradG(0:5)

        ! ------------------------------------------------------------------ (5)
        ! Elastic stress update with viscoplastic part subtracted:
        !   deltastress = D_el : (deltaeps - deltaeps_vp)
        ! ------------------------------------------------------------------ (5)
        call stiff_matrix(lambda, mu, DEL)
        dstress(0:5) = matmul(DEL, dEps(0:5) - dEps_vp(0:5))
        stress(0:5)  = stress(0:5) + dstress(0:5)

        ! ------------------------------------------------------------------ (6)
        ! Hardening variable updates scaled by  deltat * phi(F).
        !
        ! nova_wood_hardening returns unit increments per unit multiplier:
        !   dpc    = (pc/cp) * (-Mvector * gradG)
        !   dalpha = C_af * (2/3 * A1vector * gradG - k_af * alpha)
        !
        ! These are then multiplied by the actual multiplier  deltat * phi(F).
        ! The branch on phi_F > 0 is not strictly necessary (multiplying
        ! zero gives zero) but avoids calling hardening_increments when
        ! the step is purely elastic, keeping diagnostics clean.
        ! ------------------------------------------------------------------ (6)
        if (phi_F > zero) then
            call nova_wood_hardening(gradG, alpha, pc, cp, C_af, k_af, &
                                      dpc, dalpha)
            pc           = pc          + dt * phi_F * dpc
            alpha(0:5)   = alpha(0:5)  + dt * phi_F * dalpha(0:5)
            pstrain(0:5) = pstrain(0:5)+ dEps_vp(0:5)
        end if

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
        real(fpp)                     :: Ah,FM,PHI,PlastM
        real(fpp), dimension(0:5)     :: tempv,gradFM
        real(fpp), dimension(0:5,0:5) :: DEL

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
        real(fpp),                 intent(in) :: syld,radius
        real(fpp),                 intent(in) :: biso,rinf,ckin,kkin
        real(fpp), dimension(0:5), intent(in) :: stress,center,pstrain
        ! intent OUT
        real(fpp),                 intent(out) :: dradius
        real(fpp), dimension(0:5), intent(out) :: dcenter
        !
        real(fpp)                  :: FM,PlastM,PHI
        real(fpp), dimension(0:5)  :: gradFM

        ! INCREMENT IN ISOTROPIC HARDENING VARIABLES (R)
        dradius = biso*(rinf-radius)

        ! INCREMENT IN KINEMATIC HARDENING VARIABLES (Xij)
        PlastM = sqrt(two/three*dot_product(pstrain,pstrain))
        PHI  = one+(PSI-one)*exp(-OMEGA*PlastM)
        call mises_yld_locus(stress,center,radius,syld,FM,gradFM)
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
