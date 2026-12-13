C ======================================================================
C  UMATHT - Two Temperature Model (TTM) pour nanoparticules d'or
C
C  DDL temperature d'Abaqus (NT11)  = temperature du reseau Tl
C  Variable d'etat SDV1             = temperature electronique Te
C
C  Electrons (local, au point d'integration) :
C     gam*Te * dTe/dt = S(t) - G*(Te - Tl)
C  Reseau (resolu par Abaqus) :
C     rho*cl * dTl/dt = div(k grad Tl) + G*(Te - Tl)
C
C  Le terme d'echange G(Te-Tl) est injecte dans l'energie interne U.
C  Te est integre par Euler implicite sur l'energie gam*Te^2/2
C  (solution analytique d'une equation du 2nd degre -> pas de Newton).
C
C  PROPS :
C   1 GAM   coefficient de chaleur electronique   [J/m3/K2]  (Au ~ 66)
C   2 GEP   couplage electron-phonon G            [W/m3/K]   (Au ~ 2.2e16)
C   3 CL    chaleur massique du reseau            [J/kg/K]   (Au ~ 129)
C   4 AK    conductivite (voir remarque)          [W/m/K]    (Au ~ 317)
C   5 S0    puissance volumique absorbee max      [W/m3]
C   6 T0    instant du pic de l'impulsion         [s]
C   7 TAU   largeur a mi-hauteur de l'impulsion   [s]
C   8 RHO   masse volumique (= *DENSITY)          [kg/m3]
C   9 DTEMX saut max de Te par increment          [K]  (ex. 50)
C
C  SDV : 1 = Te, 2 = puissance echangee G(Te-Tl) [W/m3], 3 = source S
C
C  Remarque : la diffusion electronique dans la particule est
C  negligee (temps de diffusion ~ R^2*gam*Te/ke ~ dizaines de fs pour
C  R ~ 10-50 nm). On met donc la conductivite totale de l'or dans AK
C  pour que la particule reste quasi isotherme apres equilibre e-ph.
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
      AK    = PROPS(4)
      S0    = PROPS(5)
      T0    = PROPS(6)
      TAU   = PROPS(7)
      RHO   = PROPS(8)
      DTEMX = PROPS(9)
C
C --- temperatures du reseau debut / fin d'increment
      TL0 = TEMP
      TL1 = TEMP + DTEMP
C
C --- Te debut d'increment (initialisee a Tl au premier appel)
      TE0 = STATEV(1)
      IF (TE0 .LE. 0.D0) TE0 = TL0
C
C --- source laser gaussienne evaluee en fin d'increment
      T1  = TIME(2) + DTIME
      ARG = 4.D0*LOG(2.D0)*((T1 - T0)/TAU)**2
      S   = 0.D0
      IF (ARG .LT. 200.D0) S = S0*EXP(-ARG)
C
C --- Euler implicite sur l'energie electronique :
C     gam/2*(Te1^2 - Te0^2) = dt*(S - G*(Te1 - Tl1))
      B   = DTIME*GEP
      C0  = 0.5D0*GAM*TE0**2 + DTIME*(S + GEP*TL1)
      TE1 = (-B + SQRT(B*B + 2.D0*GAM*C0))/GAM
C     derivee dTe1/dTl1 (pour la tangente)
      DTEDTL = B/(GAM*TE1 + B)
C
C --- energie volumique cedee par les electrons au reseau [J/m3]
      QEX = B*(TE1 - TL1)
C
C --- energie interne massique du reseau (source incluse)
C     rho*dU = rho*cl*dTl - G*(Te-Tl)*dt
      U    = U + CL*DTEMP - QEX/RHO
      DUDT = CL + (B/RHO)*(1.D0 - DTEDTL)
C
C --- conduction de Fourier isotrope
      DO I = 1, NTGRD
        DUDG(I) = 0.D0
        FLUX(I) = -AK*DTEMDX(I)
        DFDT(I) = 0.D0
        DO J = 1, NTGRD
          DFDG(I,J) = 0.D0
        END DO
        DFDG(I,I) = -AK
      END DO
C
C --- mise a jour des variables d'etat
      STATEV(1) = TE1
      IF (NSTATV .GE. 2) STATEV(2) = QEX/MAX(DTIME,1.D-30)
      IF (NSTATV .GE. 3) STATEV(3) = S
C
C --- reduction du pas si Te varie trop vite
      IF (ABS(TE1 - TE0) .GT. DTEMX) PNEWDT = 0.5D0
C
      RETURN
      END
