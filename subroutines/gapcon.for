      SUBROUTINE GAPCON(AK,D,FLOWM,TEMP,PREDEF,TIME,CINAME,SLNAME,
     1 MSNAME,COORDS,NOEL,NODE,NPRED,KSTEP,KINC)
C
      INCLUDE 'ABA_PARAM.INC'
C
      CHARACTER*80 CINAME,SLNAME,MSNAME
      DIMENSION AK(5),D(2),FLOWM(2),TEMP(2),PREDEF(2,*),
     1 TIME(2),COORDS(3)
C
      DOUBLE PRECISION GK0, DMG, DIST, TINC, TMAT, DT, QFLUX
C
C     Case Study 2A: Constant Kapitza interfacial conductance G_K0
C     Units: mm-tonne-s-mW-K  =>  mW/(mm^2*K)
      GK0 = 4.0D0
      DMG = 0.0D0
      DIST = D(1)
C
C     Initialize all output slots cleanly
      AK(1) = 0.0D0
      AK(2) = 0.0D0
      AK(3) = 0.0D0
      AK(4) = 0.0D0
      AK(5) = 0.0D0
C
C     Active Kapitza conductance when surfaces are in thermal contact
C     (Phase 3 hook: DMG from PREDEF/CZM gives G_K(d) = GK0*(1 - d))
      IF (DIST .LE. 1.0D-6) THEN
        AK(1) = GK0 * (1.0D0 - DMG)
      ELSE
        AK(1) = 0.0D0
      END IF
C
C     Diagnostic print to .dat file (unit 6), matching Case Study 1
      TINC  = TEMP(1)
      TMAT  = TEMP(2)
      DT    = TINC - TMAT
      QFLUX = AK(1) * DT
      WRITE(6,100) KINC, NODE, TINC, TMAT, DT, AK(1), QFLUX
  100 FORMAT(' KAPITZA GAPCON: KINC=',I3,' NODE=',I4,
     1       ' T_INC=',F8.3,' T_MAT=',F8.3,' DT=',F8.3,
     2       ' AK1=',F7.3,' QFLUX=',F9.3)
C
      RETURN
      END
