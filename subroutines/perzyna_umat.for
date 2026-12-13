      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     1 RPL,DDSDDT,DRPLDE,DRPLDT,
     2 STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     3 NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,
     4 CELENT,DFGRD0,DFGRD1,NOEL,NPT,LAYER,KSPT,JSTEP,KINC)
C
      INCLUDE 'ABA_PARAM.INC'
C
      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(NSTATV),
     1 DDSDDE(NTENS,NTENS),DDSDDT(NTENS),DRPLDE(NTENS),
     2 STRAN(NTENS),DSTRAN(NTENS),TIME(2),PREDEF(1),DPRED(1),
     3 PROPS(NPROPS),COORDS(3),DROT(3,3),DFGRD0(3,3),DFGRD1(3,3),
     4 JSTEP(4)
C
      DOUBLE PRECISION E, XNU, SY0, H, ETA
      DOUBLE PRECISION G, BK, XLAM, THREEG
      DOUBLE PRECISION SIGTR(4), SDEV(4), ANHAT(4)
      DOUBLE PRECISION PTR, SNORM2, SNORM, QTR, SYCUR
      DOUBLE PRECISION DGAMMA, BETA, COEFF_N, CEL(4,4)
      INTEGER I, J
C
C     Material parameters from PROPS
      E   = PROPS(1)
      XNU = PROPS(2)
      SY0 = PROPS(3)
      H   = PROPS(4)
      ETA = PROPS(5)
C
      G      = E / (2.0D0 * (1.0D0 + XNU))
      THREEG = 3.0D0 * G
      BK     = E / (3.0D0 * (1.0D0 - 2.0D0 * XNU))
      XLAM   = BK - (2.0D0 / 3.0D0) * G
C
C     1. Build 4x4 Elastic Stiffness Matrix C_el
      DO I = 1, 4
        DO J = 1, 4
          CEL(I,J) = 0.0D0
        END DO
      END DO
      DO I = 1, 3
        DO J = 1, 3
          CEL(I,J) = XLAM
        END DO
        CEL(I,I) = XLAM + 2.0D0 * G
      END DO
      CEL(4,4) = G
C
C     2. Elastic Trial Stress: sigma_tr = sigma_old + C_el * dstran
      DO I = 1, 4
        SIGTR(I) = STRESS(I)
        DO J = 1, 4
          SIGTR(I) = SIGTR(I) + CEL(I,J) * DSTRAN(J)
        END DO
      END DO
C
C     3. Volumetric-Deviatoric Split
      PTR = (SIGTR(1) + SIGTR(2) + SIGTR(3)) / 3.0D0
      SDEV(1) = SIGTR(1) - PTR
      SDEV(2) = SIGTR(2) - PTR
      SDEV(3) = SIGTR(3) - PTR
      SDEV(4) = SIGTR(4)
C
      SNORM2 = SDEV(1)**2 + SDEV(2)**2 + SDEV(3)**2 + 2.0D0*SDEV(4)**2
      QTR    = SQRT(1.5D0 * SNORM2)
C
C     Current yield stress with isotropic hardening
      SYCUR = SY0 + H * STATEV(1)
C
C     4. Yield Check
      IF (QTR .LE. SYCUR .OR. DTIME .LE. 0.0D0) THEN
C       Purely Elastic Step
        DO I = 1, 4
          STRESS(I) = SIGTR(I)
          DO J = 1, 4
            DDSDDE(I,J) = CEL(I,J)
          END DO
        END DO
      ELSE
C       Perzyna Viscoplastic Radial Return
        DGAMMA = (QTR - SYCUR) / ((ETA * SY0 / DTIME) + THREEG + H)
        BETA   = 1.0D0 - (THREEG * DGAMMA) / QTR
C
C       Update Stress
        STRESS(1) = PTR + BETA * SDEV(1)
        STRESS(2) = PTR + BETA * SDEV(2)
        STRESS(3) = PTR + BETA * SDEV(3)
        STRESS(4) = BETA * SDEV(4)
C
C       Update Equivalent Viscoplastic Strain
        STATEV(1) = STATEV(1) + DGAMMA
C
C       Unit deviatoric normal n_hat
        SNORM = SQRT(SNORM2)
        DO I = 1, 4
          ANHAT(I) = SDEV(I) / SNORM
        END DO
C
C       Consistent Algorithmic Tangent (DDSDDE)
        COEFF_N = 2.0D0 * G * (1.0D0 - BETA -
     1            THREEG / ((ETA * SY0 / DTIME) + THREEG + H))
C
        DO I = 1, 4
          DO J = 1, 4
            DDSDDE(I,J) = 0.0D0
          END DO
        END DO
C
        DO I = 1, 3
          DO J = 1, 3
            DDSDDE(I,J) = BK - (2.0D0 / 3.0D0) * G * BETA
          END DO
          DDSDDE(I,I) = DDSDDE(I,I) + 2.0D0 * G * BETA
        END DO
        DDSDDE(4,4) = G * BETA
C
        DO I = 1, 4
          DO J = 1, 4
            DDSDDE(I,J) = DDSDDE(I,J) + COEFF_N * ANHAT(I) * ANHAT(J)
          END DO
        END DO
      END IF
C
      RETURN
      END