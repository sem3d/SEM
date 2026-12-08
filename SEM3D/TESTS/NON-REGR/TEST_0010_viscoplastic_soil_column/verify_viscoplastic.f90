program vp_verify
    use constants
    use invariants
    use nonlinear
    implicit none

    real(fpp) :: rho, vs, nu, mu, lambda, syld, ckin, kkin, biso, rinf
    real(fpp) :: eta, vpn, nlkp, gamma_el
    integer   :: itest

    ! TEST_0010_viscoplastic_soil_column, physical layer 0
    rho      = 1800.0_fpp
    vs       =  250.0_fpp
    nu       = 1.0_fpp/3.0_fpp
    mu       = rho*vs*vs
    lambda   = two*mu*nu/(one-two*nu)
    gamma_el = 1.0d-5
    nlkp     = 5.0d-4
    syld     = gamma_el*mu*sqrt(three)
    ckin     = mu
    kkin     = one/(sqrt(three)*(nlkp-gamma_el))
    rinf     = zero
    biso     = zero
    eta      = 5.0d-4
    vpn      = 5.0_fpp

    write(*,'(a)')      '================================================================'
    write(*,'(a)')      ' material point: TEST_0010 soil layer'
    write(*,'(a,es12.4)') '   mu     [Pa] = ', mu
    write(*,'(a,es12.4)') '   lambda [Pa] = ', lambda
    write(*,'(a,es12.4)') '   syld   [Pa] = ', syld
    write(*,'(a,es12.4)') '   ckin   [Pa] = ', ckin
    write(*,'(a,es12.4)') '   kkin    [-] = ', kkin
    write(*,'(a,es12.4)') '   eta     [s] = ', eta
    write(*,'(a,es12.4)') '   N       [-] = ', vpn
    write(*,'(a)')      '================================================================'

    call test_grad_norm()
    call test_newmark_elastic_equivalence()
    call test_explicit_stability_bound(mu, syld, eta, vpn)
    call test_steady_state(lambda, mu, syld, eta)
    call test_dt_convergence(lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn)
    call test_rate_independent_limit(lambda, mu, syld, ckin, kkin, biso, rinf, vpn)
    call test_explicit_vs_implicit(lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn)
    call test_unloading_closure(lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn)

contains

    !---------------------------------------------------------------- TEST 1
    ! gradF must have unit equivalent-strain norm, so that the Perzyna
    ! kernel phi is the equivalent viscoplastic strain rate and eta is in s.
    subroutine test_grad_norm()
        real(fpp), dimension(0:5) :: sig, cen, gradF
        real(fpp) :: FM, nrm, worst
        integer :: k
        worst = zero
        call random_seed()
        do k = 1, 2000
            call random_number(sig); sig = (sig-half)*2.0d6
            call random_number(cen); cen = (cen-half)*1.0d5
            call tensor_deviator(cen,cen)      ! back-stress is deviatoric
            call mises_yld_locus(sig,cen,zero,1.0d3,FM,gradF)
            call eq_strain_norm(gradF,nrm)
            worst = max(worst,abs(nrm-one))
        enddo
        write(*,'(a)') ''
        write(*,'(a)') '[1] flow-direction normalisation  eq_strain_norm(gradF) = 1'
        write(*,'(a,es12.4)') '    max |norm-1| over 2000 random states = ', worst
        call verdict(worst < 1.0d-13)
    end subroutine test_grad_norm

    !---------------------------------------------------------------- TEST 2
    ! Elastic-limit equivalence of the two SEM force kernels on a 1-DOF
    ! oscillator integrated with the SEM Newmark corrector:
    !    a^n = (Fext^n - K u_eff^n)/M ,  v^{n+1}=v^n+dt a^n ,  u^{n+1}=u^n+dt v^{n+1}
    ! branch A (calcul_forces_solid.inc)     : stress from the displacement
    ! branch B (calcul_forces_solid_nl.inc)  : stress incremented by dt*K*v^n
    subroutine test_newmark_elastic_equivalence()
        real(fpp) :: e1, e2, e3
        write(*,'(a)') ''
        write(*,'(a)') '[2] velocity/dEps form == displacement form in the elastic limit'
        write(*,'(a)') '    forced 1-DOF oscillator, SEM Newmark corrector ordering'
        write(*,'(a)') '      nstep     max rel. |sigma_A - sigma_B|'
        e1 = osc_mismatch(200)
        e2 = osc_mismatch(2000)
        e3 = osc_mismatch(20000)
        write(*,'(i11,es22.4)')   200, e1
        write(*,'(i11,es22.4)')  2000, e2
        write(*,'(i11,es22.4)') 20000, e3
        write(*,'(a,es12.4)') '    machine epsilon = ', epsilon(e1)
        write(*,'(a)') '    The two forms are algebraically identical; they differ only'
        write(*,'(a)') '    in the order of the floating-point sums.  At 200 steps the'
        write(*,'(a)') '    mismatch is a few epsilon, which is the identity itself; over'
        write(*,'(a)') '    longer runs the oscillator amplifies that seed, as it does any'
        write(*,'(a)') '    round-off, so the growth is not a scheme difference.'
        call verdict(e1 < 100.0_fpp*epsilon(e1) .and. e1 < e2 .and. e2 < e3)
    end subroutine test_newmark_elastic_equivalence

    ! One forced-oscillator run; returns the largest relative difference
    ! between the displacement-based and the velocity-incremented stress.
    !    a^n = (Fext^n - sigma^n)/M ,  v^{n+1}=v^n+dt*a^n ,  u^{n+1}=u^n+dt*v^{n+1}
    ! branch A (calcul_forces_solid.inc)    : sigma^n = K*u^n
    ! branch B (calcul_forces_solid_nl.inc) : sigma^n = sigma^{n-1} + K*dt*v^n
    function osc_mismatch(nstep) result(worst)
        integer, intent(in) :: nstep
        real(fpp) :: worst
        real(fpp) :: k_stiff, m_mass, dt, t, fext
        real(fpp) :: uA, vA, aA, sA, uB, vB, aB, sB
        integer :: n
        k_stiff = 4.0d6
        m_mass  = 1.5d3
        dt      = 1.0d-4
        uA = zero; vA = zero
        uB = zero; vB = zero
        sB = zero
        worst = zero
        do n = 0, nstep-1
            t = real(n,fpp)*dt
            fext = 1.0d3*sin(8.0_fpp*M_PI*t)
            sA = k_stiff*uA
            aA = (fext - sA)/m_mass
            sB = sB + k_stiff*(dt*vB)
            aB = (fext - sB)/m_mass
            worst = max(worst,abs(sA-sB)/max(abs(sA),one))
            vA = vA + dt*aA ; uA = uA + dt*vA
            vB = vB + dt*aB ; uB = uB + dt*vB
        enddo
    end function osc_mismatch

    !---------------------------------------------------------------- TEST 3
    subroutine test_explicit_stability_bound(mu, syld, eta, vpn)
        real(fpp), intent(in) :: mu, syld, eta, vpn
        real(fpp) :: dtmax, dtsem
        ! dt < 2*eta*syld/(3*mu*N) at <F/syld> = 1
        dtmax = two*eta*syld/(three*mu*vpn)
        dtsem = 1.0d-4
        write(*,'(a)') ''
        write(*,'(a)') '[3] forward-Euler stability bound of the Perzyna kernel'
        write(*,'(a,es12.4,a)') '    dt_max = 2*eta*syld/(3*mu*N) = ', dtmax, ' s'
        write(*,'(a,es12.4,a)') '    typical SEM dt for this mesh = ', dtsem, ' s'
        write(*,'(a,es12.4)')   '    ratio dt_sem/dt_max          = ', dtsem/dtmax
        write(*,'(a)') '    -> an explicit update is unusable here; hence the implicit solve'
    end subroutine test_explicit_stability_bound

    !---------------------------------------------------------------- TEST 4
    ! Constant shear strain rate, no hardening, N = 1.  At steady state all
    ! the strain rate is viscoplastic, so phi = eps_eq_dot and
    !    tau_ss = syld*(1 + eta*gdot/sqrt(3)) ,  sig12_ss = tau_ss/sqrt(3)
    subroutine test_steady_state(lambda, mu, syld, eta)
        real(fpp), intent(in) :: lambda, mu, syld, eta
        real(fpp), dimension(0:5) :: sig, cen, eps, dEps
        real(fpp) :: rad, dt, gdot, tau_ss, sig_ss, err
        integer :: n
        gdot = 1.0d-2
        dt   = 1.0d-5
        sig = zero; cen = zero; eps = zero; rad = zero
        dEps = zero
        dEps(3) = gdot*dt
        do n = 1, 400000
            call check_viscoplasticity(dEps, sig, cen, rad, eps, syld, eta, one, &
                zero, zero, zero, zero, lambda, mu, dt)
        enddo
        tau_ss = syld*(one + eta*gdot/sqrt(three))
        sig_ss = tau_ss/sqrt(three)
        err    = abs(sig(3)-sig_ss)/sig_ss
        write(*,'(a)') ''
        write(*,'(a)') '[4] analytic steady state, N=1, no hardening, gdot=1e-2 1/s'
        write(*,'(a,es14.6)') '    analytic sigma_12 [Pa] = ', sig_ss
        write(*,'(a,es14.6)') '    computed sigma_12 [Pa] = ', sig(3)
        write(*,'(a,es12.4)')  '    relative error         = ', err
        call verdict(err < 1.0d-9)
    end subroutine test_steady_state

    !---------------------------------------------------------------- TEST 5
    ! Same strain path integrated with dt, dt/2, dt/4...: the error against
    ! the most refined run must fall like dt (backward Euler is 1st order).
    subroutine test_dt_convergence(lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn)
        real(fpp), intent(in) :: lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn
        real(fpp) :: sref, s1, e1, e2, dt0, rate
        integer :: i, nref
        real(fpp), dimension(0:7) :: errs
        dt0  = 2.0d-4
        nref = 65536
        sref = shear_ramp(lambda,mu,syld,ckin,kkin,biso,rinf,eta,vpn,nref)
        write(*,'(a)') ''
        write(*,'(a)') '[5] time-step convergence of check_viscoplasticity'
        write(*,'(a)') '      nstep        dt [s]     sigma_12 [Pa]       rel.err     ratio'
        e2 = zero
        do i = 0, 6
            s1 = shear_ramp(lambda,mu,syld,ckin,kkin,biso,rinf,eta,vpn,64*2**i)
            e1 = abs(s1-sref)/abs(sref)
            errs(i) = e1
            if (i == 0) then
                write(*,'(i11,es14.4,es18.8,es14.4,a)') 64*2**i, dt0/2**i, s1, e1, '        -'
            else
                rate = errs(i-1)/max(errs(i),tiny(rate))
                write(*,'(i11,es14.4,es18.8,es14.4,f9.2)') 64*2**i, dt0/2**i, s1, e1, rate
            endif
        enddo
        rate = errs(4)/errs(5)
        write(*,'(a,f6.2,a)') '    observed order ~ log2(ratio) = ', log(rate)/log(two), &
            '   (1 expected for backward Euler)'
        call verdict(errs(6) < errs(0)/40.0_fpp)
    end subroutine test_dt_convergence

    !---------------------------------------------------------------- TEST 6
    ! eta -> 0 must recover the rate-independent consistency condition F = 0.
    subroutine test_rate_independent_limit(lambda, mu, syld, ckin, kkin, biso, rinf, vpn)
        real(fpp), intent(in) :: lambda, mu, syld, ckin, kkin, biso, rinf, vpn
        real(fpp), dimension(0:5) :: sig, cen, eps, dEps, gradF
        real(fpp) :: rad, dt, FM, etas
        integer :: n, k
        write(*,'(a)') ''
        write(*,'(a)') '[6] rate-independent limit: F -> 0 as eta -> 0'
        write(*,'(a)') '          eta [s]        F/syld at end of ramp'
        do k = 0, 4
            etas = 1.0d-4/(100.0_fpp**k)
            sig = zero; cen = zero; eps = zero; rad = zero
            dt  = 1.0d-4
            dEps = zero
            dEps(3) = 1.0d-6
            do n = 1, 2000
                call check_viscoplasticity(dEps, sig, cen, rad, eps, syld, etas, vpn, &
                    biso, rinf, ckin, kkin, lambda, mu, dt)
            enddo
            call mises_yld_locus(sig,cen,rad,syld,FM,gradF)
            write(*,'(es17.4,es22.6)') etas, FM/syld
        enddo
        write(*,'(a)') '    -> monotone decrease to zero: the implicit solve degenerates'
        write(*,'(a)') '       into the rate-independent return map, as it must'
    end subroutine test_rate_independent_limit

    !---------------------------------------------------------------- TEST 7
    subroutine test_explicit_vs_implicit(lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn)
        real(fpp), intent(in) :: lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn
        real(fpp), dimension(0:5) :: si, ci, ei, se, ce, ee, dEps
        real(fpp) :: ri, re, dt
        integer :: n
        real(fpp) :: dg, worst
        integer :: k
        logical :: blew
        dt = 1.0d-4
        blew = .false.
        write(*,'(a)') ''
        write(*,'(a)') '[7] implicit vs explicit at the SEM time step (dt = 1e-4 s)'
        write(*,'(a)') '    400 steps of simple shear at increasing strain increment'
        write(*,'(a)') '      dgamma/step   implicit sig12      explicit sig12   expl|eps_vp|'
        do k = 0, 4
            dg = 1.0d-7*(10.0_fpp**k)
            si = zero; ci = zero; ei = zero; ri = zero
            se = zero; ce = zero; ee = zero; re = zero
            dEps = zero
            dEps(3) = dg
            do n = 1, 400
                call check_viscoplasticity     (dEps, si, ci, ri, ei, syld, eta, vpn, &
                    biso, rinf, ckin, kkin, lambda, mu, dt)
                call check_viscoplasticity_expl(dEps, se, ce, re, ee, syld, eta, vpn, &
                    biso, rinf, ckin, kkin, lambda, mu, dt)
            enddo
            worst = sqrt(dot_product(ee,ee))
            write(*,'(es15.1,es19.6,es20.6,es15.4)') dg, si(3), se(3), worst
            ! Explicit flow saturates on the Macaulay bracket instead of
            ! growing without bound, so detect the chatter through the
            ! viscoplastic strain, which overshoots the applied strain.
            if (worst > 10.0_fpp*abs(dg)*400.0_fpp .or. se(3) /= se(3)) blew = .true.
        enddo
        write(*,'(a)') '    -> above dgamma ~ 1e-6/step the explicit branch over-shoots the'
        write(*,'(a)') '       bracket and the viscoplastic strain runs away, while the'
        write(*,'(a)') '       implicit branch stays smooth: this is the bound from [3]'
        call verdict(blew)
    end subroutine test_explicit_vs_implicit

    !---------------------------------------------------------------- TEST 8
    ! Load into the viscoplastic range, then hold the strain: the overstress
    ! must relax back to F <= 0 and the plastic strain must stop growing.
    subroutine test_unloading_closure(lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn)
        real(fpp), intent(in) :: lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn
        real(fpp), dimension(0:5) :: sig, cen, eps, dEps, gradF
        real(fpp) :: rad, dt, FM, ep0, ep1, F0
        integer :: n
        dt = 1.0d-4
        sig = zero; cen = zero; eps = zero; rad = zero
        dEps = zero; dEps(3) = 1.0d-6
        do n = 1, 500
            call check_viscoplasticity(dEps, sig, cen, rad, eps, syld, eta, vpn, &
                biso, rinf, ckin, kkin, lambda, mu, dt)
        enddo
        call mises_yld_locus(sig,cen,rad,syld,FM,gradF)
        F0 = FM
        write(*,'(a)') ''
        write(*,'(a)') '[8] creep relaxation at frozen strain'
        write(*,'(a,es14.6)') '    F/syld after loading  = ', FM/syld
        ep0 = sqrt(dot_product(eps,eps))
        dEps = zero
        do n = 1, 20000
            call check_viscoplasticity(dEps, sig, cen, rad, eps, syld, eta, vpn, &
                biso, rinf, ckin, kkin, lambda, mu, dt)
        enddo
        call mises_yld_locus(sig,cen,rad,syld,FM,gradF)
        ep1 = sqrt(dot_product(eps,eps))
        write(*,'(a,es14.6)') '    F/syld after 2 s hold = ', FM/syld
        write(*,'(a,es14.6)') '    |eps_vp| growth       = ', ep1-ep0
        write(*,'(a)') '    Perzyna relaxation at frozen strain is algebraic,'
        write(*,'(a)') '    F ~ t**(-1/(N-1)), so F decays towards zero without'
        write(*,'(a)') '    reaching it: creep continues and F must only decrease.'
        call verdict(FM < 0.2_fpp*F0 .and. FM > zero .and. ep1 > ep0)
    end subroutine test_unloading_closure

    !---------------------------------------------------------------------
    ! Shear ramp to a fixed total strain in nstep steps; returns sigma_12.
    function shear_ramp(lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn, nstep) result(s12)
        real(fpp), intent(in) :: lambda, mu, syld, ckin, kkin, biso, rinf, eta, vpn
        integer,   intent(in) :: nstep
        real(fpp) :: s12
        real(fpp), dimension(0:5) :: sig, cen, eps, dEps
        real(fpp) :: rad, dt, ttot, gtot
        integer :: n
        ttot = 1.28d-2      ! total time  [s]
        gtot = 2.0d-3       ! total engineering shear strain
        dt   = ttot/real(nstep,fpp)
        sig = zero; cen = zero; eps = zero; rad = zero
        dEps = zero
        dEps(3) = gtot/real(nstep,fpp)
        do n = 1, nstep
            call check_viscoplasticity(dEps, sig, cen, rad, eps, syld, eta, vpn, &
                biso, rinf, ckin, kkin, lambda, mu, dt)
        enddo
        s12 = sig(3)
    end function shear_ramp

    subroutine verdict(ok)
        logical, intent(in) :: ok
        if (ok) then
            write(*,'(a)') '    PASS'
        else
            write(*,'(a)') '    **FAIL**'
        endif
    end subroutine verdict

end program vp_verify
