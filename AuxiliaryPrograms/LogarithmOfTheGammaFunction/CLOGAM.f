C Taken from:
C Manuscript Title: Programs for computing the logarithm of the gamma function and the digamma function for complex argument.
C Authors: K.S. Kolbig
C Program title: CLOGAM AND CDIGAM
C Catalogue identifier: ACRG_v1_0
C Journal reference: Comput. Phys. Commun. 4(1972)221
      COMPLEX*16 FUNCTION CLOGAM(Z)                                     ACRG0063
C                                                                       ACRG0064
C     THIS ROUTINE COMPUTES THE LOGARITHM OF THE GAMMA FUNCTION GAMMA(Z)ACRG0065
C     FOR ANY COMPLEX ARGUMENT Z.                                       ACRG0066
C                                                                       ACRG0067
      implicit doubleprecision(A-H,O-Z)
      COMPLEX*16 Z,V,H,R                                                ACRG0068
      DIMENSION B(10)                                                   ACRG0069
C                                                                       ACRG0070
      DATA LERR /2/                                                     ACRG0071
      DATA PI /3.141592653589793d0/                                     ACRG0072
      DATA B(1),B(2),B(3),B(4),B(5),B(6),B(7),B(8),B(9),B(10)           ACRG0073
     1       /+8.33333333333333d-2, -2.77777777777778d-3,               ACRG0074
     2        +7.93650793650794d-4, -5.95238095238095d-4,               ACRG0075
     3        +8.41750841750842d-4, -1.91752691752692d-3,               ACRG0076
     4        +6.41025641025641d-3, -2.95506535947712d-2,               ACRG0077
     5        +1.79644372368831d-1, -1.39243221690590d+0/               ACRG0078
C                                                                       ACRG0079
      X=DREAL(Z)                                                        ACRG0080
      T=DIMAG(Z)                                                        ACRG0081
      IF(-DABS(X) .EQ. DINT(X) .AND. T .EQ. 0d0) GO TO 5                ACRG0082
      F=DABS(T)                                                         ACRG0083
      V=DCMPLX(X,F)                                                     ACRG0084
      IF(X .LT. 0d0) V=1d0-V                                            ACRG0085
      H=0d0                                                             ACRG0086
      C=DREAL(V)                                                        ACRG0087
      IF(C .GE. 7d0) GO TO 3                                            ACRG0088
      N=6-DINT(C)                                                       ACRG0089
      H=V                                                               ACRG0090
      D=DIMAG(V)                                                        ACRG0091
      A=DATAN2(D,C)                                                     ACRG0092
      IF(N .EQ. 0) GO TO 2                                              ACRG0093
      DO 1 I = 1,N                                                      ACRG0094
      C=C+1d0                                                           ACRG0095
      V=DCMPLX(C,D)                                                     ACRG0096
      H=H*V                                                             ACRG0097
    1 A=A+DATAN2(D,C)                                                   ACRG0098
    2 H=DCMPLX(0.5d0*DLOG(DREAL(H)**2+DIMAG(H)**2),A)                   ACRG0099
      V=V+1d0                                                           ACRG0100
    3 R=1d0/V**2                                                        ACRG0101
      CLOGAM=0.918938533204673d0+(V-0.5d0)*CDLOG(V)-V+(B(1)+R*(B(2)+R*
	1(B(3)+R*(B(4)+R*(B(5)+R*(B(6)+R*(B(7)+R*(B(8)+R*(B(9)+R*
     2B(10))))))))))/V-H                                                ACRG0104
      IF(X .GE. 0d0) GO TO 4                                            ACRG0105
C                                                                       ACRG0106
      A=DINT(X)-1d0                                                     ACRG0107
      C=PI*(X-A)                                                        ACRG0108
      D=PI*F                                                            ACRG0109
      E=DEXP(-2d0*D)                                                    ACRG0110
      F=DSIN(C)                                                         ACRG0111
      E=D+0.5d0*DLOG(E*F**2+0.25d0*(1d0-E)**2)                          ACRG0112
      F=DATAN2(DCOS(C)*DTANH(D),F)-A*PI                                 ACRG0113
      CLOGAM=1.144729885849400d0-DCMPLX(E,F)-CLOGAM                     ACRG0114
C                                                                       ACRG0115
    4 IF(DSIGN(1d0,T) .EQ. -1d0) CLOGAM=DCONJG(CLOGAM)                  ACRG0116
      RETURN                                                            ACRG0117
C                                                                       ACRG0118
    5 WRITE(LERR,100) X                                                 ACRG0119
      CLOGAM=0d0                                                        ACRG0120
      RETURN                                                            ACRG0121
  100 FORMAT(1X,46HCLOGAM ... ARGUMENT IS NON POSITIVE INTEGER = ,F20.2)ACRG0122
C                                                                       ACRG0123
      END                                                               ACRG0124
