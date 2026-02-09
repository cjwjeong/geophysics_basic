        !COMPILER-GENERATED INTERFACE MODULE: Fri Jan  2 14:13:36 2026
        ! This source file is for reference only and may not completely
        ! represent the generated interface used by the compiler.
        MODULE FDGAUS__genmod
          INTERFACE 
            SUBROUTINE FDGAUS(W,CUTOFF,DT,NT)
              INTEGER(KIND=4), INTENT(IN) :: NT
              REAL(KIND=4), INTENT(OUT) :: W(NT)
              REAL(KIND=4), INTENT(IN) :: CUTOFF
              REAL(KIND=4), INTENT(IN) :: DT
            END SUBROUTINE FDGAUS
          END INTERFACE 
        END MODULE FDGAUS__genmod
