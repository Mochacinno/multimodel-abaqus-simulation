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
      DOUBLE PRECISION GAMMA, CL, GEP, COND_L, RHO, TE0
      DOUBLE PRECISION S0, T0_P, TAU_P, T_END, SRC
      DOUBLE PRECISION TE_OLD, TL_NEW, TE_NEW, DTEDTL
      DOUBLE PRECISION AA, BB, CC, DISC, DU, RES_VOL, DUDT_VOL
      DOUBLE PRECISION ARG
      INTEGER I, J
C
C     Material parameters from *User Material, type=thermal
C     Units: mm - tonne - ps - mJ - K
      GAMMA  = PROPS(1)
      CL     = PROPS(2)
      GEP    = PROPS(3)
      COND_L = PROPS(4)
      RHO    = PROPS(5)
      TE0    = PROPS(6)
      S0     = PROPS(7)
      T0_P   = PROPS(8)
      TAU_P  = PROPS(9)
C
C     Initialize gradient and temperature derivatives of U and FLUX
      DO I = 1, NTGRD
        DUDG(I) = 0.0D0
        DFDT(I) = 0.0D0
        FLUX(I) = -COND_L * DTEMDX(I)
        DO J = 1, NTGRD
          DFDG(I,J) = 0.0D0
        END DO
        DFDG(I,I) = -COND_L
      END DO
C
C     Datacheck / zero-time guard
      IF (DTIME .LE. 0.0D0) THEN
        STATEV(1) = TE0
        STATEV(2) = 0.0D0
        DUDT      = CL / RHO
        RETURN
      END IF
C
C     Retrieve converged electron temperature from start of increment
      IF (KSTEP .EQ. 1 .AND. KINC .EQ. 1) THEN
        TE_OLD = TE0
      ELSE
        TE_OLD = STATEV(1)
      END IF
C
      TL_NEW = TEMP + DTEMP
      T_END  = TIME(1) + DTIME
C
C     Optional Gaussian volumetric laser source S(t)
      IF (S0 .GT. 0.0D0 .AND. TAU_P .GT. 0.0D0) THEN
        ARG = -4.0D0 * LOG(2.0D0) * ((T_END - T0_P) / TAU_P)**2
        IF (ARG .GT. -100.0D0) THEN
          SRC = S0 * EXP(ARG)
        ELSE
          SRC = 0.0D0
        END IF
      ELSE
        SRC = 0.0D0
      END IF
C
C     Energy-conserving implicit electron update:
C       (GAMMA / 2*DTIME) * (TE_NEW^2 - TE_OLD^2)
C         = -GEP * (TE_NEW - TL_NEW) + SRC
      AA   = 0.5D0 * GAMMA / DTIME
      BB   = GEP
      CC   = AA * TE_OLD * TE_OLD + GEP * TL_NEW + SRC
      DISC = SQRT(BB * BB + 4.0D0 * AA * CC)
C
      TE_NEW = (-BB + DISC) / (2.0D0 * AA)
      DTEDTL = GEP / DISC
C
      STATEV(1) = TE_NEW
      STATEV(2) = SRC
C
C     Effective lattice internal energy increment and consistent tangent
      DU       = (CL * DTEMP - DTIME * GEP * (TE_NEW - TL_NEW)) / RHO
      U        = U + DU
      DUDT_VOL = CL + DTIME * GEP * (1.0D0 - DTEDTL)
      DUDT     = DUDT_VOL / RHO
      RES_VOL  = RHO * DU / DTIME
C
C     Diagnostic printout at element 1, Gauss point 1 into .dat (unit 6)
      IF (NOEL .EQ. 1 .AND. NPT .EQ. 1) THEN
        WRITE(6,200) KINC, T_END, TL_NEW, TE_NEW, RES_VOL,
     1               DUDT_VOL / DTIME
  200   FORMAT(' TTM UMATHT: KINC=',I3,' T=',F7.3,' TL=',F9.4,
     1         ' TE=',F10.4,' RES=',E12.4,' K=',F9.5)
      END IF
C
      RETURN
      END
