        !COMPILER-GENERATED INTERFACE MODULE: Fri Jan  2 14:13:36 2026
        ! This source file is for reference only and may not completely
        ! represent the generated interface used by the compiler.
        MODULE ASSEMBLE_HELEMHOLTZ_MATRIX__genmod
          INTERFACE 
            SUBROUTINE ASSEMBLE_HELEMHOLTZ_MATRIX(VAL,ROW,COL,NODE,W,NX,&
     &NZ,DX,DZ,VMAX)
              COMPLEX(KIND=4), INTENT(OUT) :: VAL(:)
              INTEGER(KIND=4), INTENT(OUT) :: ROW(:)
              INTEGER(KIND=4), INTENT(OUT) :: COL(:)
              INTEGER(KIND=4), INTENT(OUT) :: NODE
              COMPLEX(KIND=4), INTENT(IN) :: W
              INTEGER(KIND=4), INTENT(IN) :: NX
              INTEGER(KIND=4), INTENT(IN) :: NZ
              REAL(KIND=4), INTENT(IN) :: DX
              REAL(KIND=4), INTENT(IN) :: DZ
              REAL(KIND=4), INTENT(IN) :: VMAX
            END SUBROUTINE ASSEMBLE_HELEMHOLTZ_MATRIX
          END INTERFACE 
        END MODULE ASSEMBLE_HELEMHOLTZ_MATRIX__genmod
