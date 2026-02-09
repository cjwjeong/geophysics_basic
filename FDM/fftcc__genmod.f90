        !COMPILER-GENERATED INTERFACE MODULE: Fri Jan  2 14:13:36 2026
        ! This source file is for reference only and may not completely
        ! represent the generated interface used by the compiler.
        MODULE FFTCC__genmod
          INTERFACE 
            SUBROUTINE FFTCC(A,N,IWK,WK)
              INTEGER(KIND=4) :: N
              COMPLEX(KIND=4) :: A(N)
              INTEGER(KIND=4) :: IWK(1)
              REAL(KIND=4) :: WK(1)
            END SUBROUTINE FFTCC
          END INTERFACE 
        END MODULE FFTCC__genmod
