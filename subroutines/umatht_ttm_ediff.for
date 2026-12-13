C ======================================================================
C  UMATHT - Two Temperature Model (TTM) with Electron Heat Diffusion
C  for Gold Nanoparticles
C
C  Abaqus temperature DOF (NT11) = lattice temperature Tl
C  State variable SDV1           = electron temperature Te
C
C  Electrons (local at integration point):
C     gam*Te * dTe/dt = S(t) - G*(Te - Tl)
C  Lattice + Electron Diffusion (solved by Abaqus):
C     rho*cl * dTl/dt = div((k_l + k_e(Te,Tl)) * grad Tl) + G*(Te - Tl)
C  where k_e(Te, Tl) = k_e0 * (Te / Tl)
C
C  PROPS:
C   1 GAM    electron heat capacity coeff     [J/m3/K2] (Au ~ 66)
C   2 GEP    electron-phonon coupling G       [W/m3/K]  (Au ~ 2.2e16)
C   3 CL     lattice specific heat            [J/kg/K]  (Au ~ 129)
C   4 AK_L   lattice thermal conductivity     [W/m/K]   (Au ~ 2.0)
C   5 S0     peak volumetric laser power      [W/m3]
C   6 T0     laser pulse peak time            [s]
C   7 TAU    laser pulse FWHM                 [s]
C   8 RHO    density (= *DENSITY)             [kg/m3]
C   9 DTEMX  max Te jump per increment        [K]       (e.g. 50)
C  10 KE0    equilibrium electron conductivity [W/m/K]  (Au ~ 315)
C
C  SDV: 1 = Te, 2 = G*(Te-Tl) [W/m3], 3 = S [W/m3], 4 = k_e [W/m/K]
C ======================================================================
      SUBROUTINE UMATHT(U,DUDT,DUDG,FLUX,DFDT,DFDG,
     1 STATEV,TEMP,DTEMP,DTEMDX,TIME,DTIME,PREDEF,DPRED,
     2 CMNAME,NTGRD,NSTATV,PROPS,NPROPS,COORDS,PNEWDT,
     3 NOEL,NPT,LAYER,KSPT,KSTEP,KINC)
C
      INCLUDE 'ABA_PARAM.INC'
C
      CHARACTER*80 CMNAME
      DIMENSION DUDG(NTGRD),FLUX(NTGRD),DFDT(NTGRD),
     1 DFDG(NTGRD,NTGRD),STATEV(NSTATV),DTEMDX(NTGRD),
     2 TIME(2),PREDEF(1),DPRED(1),PROPS(NPROPS),COORDS(3)
C
      GAM   = PROPS(1)
      GEP   = PROPS(2)
      CL    = PROPS(3)
      AK_L  = PROPS(4)
      S0    = PROPS(5)
      T0    = PROPS(6)
      TAU   = PROPS(7)
      RHO   = PROPS(8)
      DTEMX = PROPS(9)
      KE0   = PROPS(10)
C
C --- lattice temperatures at start / end of increment
      TL0 = TEMP
      TL1 = TEMP + DTEMP
C
C --- Te at start of increment (initialized to Tl on first call)
      TE0 = STATEV(1)
      IF (TE0 .LE. 0.D0) TE0 = TL0
C
C --- Gaussian laser source evaluated at end of increment (total time)
      T1  = TIME(2) + DTIME
      ARG = 4.D0*LOG(2.D0)*((T1 - T0)/TAU)**2
      S   = 0.D0
      IF (ARG .LT. 200.D0) S = S0*EXP(-ARG)
C
C --- Implicit Euler on electron energy:
C     gam/2*(Te1^2 - Te0^2) = dt*(S - G*(Te1 - Tl1))
      B   = DTIME*GEP
      C0  = 0.5D0*GAM*TE0**2 + DTIME*(S + GEP*TL1)
      TE1 = (-B + SQRT(B*B + 2.D0*GAM*C0))/GAM
      DTEDTL = B/(GAM*TE1 + B)
C
C --- volumetric energy transferred from electrons to lattice
      QEX = B*(TE1 - TL1)
C
C --- lattice internal energy
      U    = U + CL*DTEMP - QEX/RHO
      DUDT = CL + (B/RHO)*(1.D0 - DTEDTL)
C
C --- isotropic Fourier + electron heat diffusion: k_e = KE0 * (Te1 / Tl1)
      AK_E   = KE0 * (TE1 / MAX(TL1, 1.0D0))
      AK_TOT = AK_L + AK_E
      DO I = 1, NTGRD
        DUDG(I) = 0.D0
        FLUX(I) = -AK_TOT*DTEMDX(I)
        DFDT(I) = 0.D0
        DO J = 1, NTGRD
          DFDG(I,J) = 0.D0
        END DO
        DFDG(I,I) = -AK_TOT
      END DO
C
C --- update state variables
      STATEV(1) = TE1
      IF (NSTATV .GE. 2) STATEV(2) = QEX/MAX(DTIME,1.D-30)
      IF (NSTATV .GE. 3) STATEV(3) = S
      IF (NSTATV .GE. 4) STATEV(4) = AK_E
C
C --- cut time step if Te changes too fast
      IF (ABS(TE1 - TE0) .GT. DTEMX) PNEWDT = 0.5D0
C
      RETURN
      END
