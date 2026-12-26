rm -f *.o
rm -f *.mod
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpfuna.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpfunb.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpfunc.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpfund.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpfune.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpfunf.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpfung1.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpfunh1.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpmask13.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/mpmodule.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultiplePrecisionPackage/second.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/QuadruplePrecisionPackage/quad_df_QC.f90 -ffree-line-length-300
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/3j/F3J.f -ffixed-line-length-80
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/3j/F3J_QP_MP.f -ffixed-line-length-80
gfortran-12 -c -O3 ../AuxiliaryPrograms/ExponentialIntegral/D1MACH.f
gfortran-12 -c -O3 ../AuxiliaryPrograms/ExponentialIntegral/DCSEVL.f
gfortran-12 -c -O3 ../AuxiliaryPrograms/ExponentialIntegral/de1.f
gfortran-12 -c -O3 ../AuxiliaryPrograms/ExponentialIntegral/INITDS.f -ffixed-line-length-80
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/FirstOrderODEs/DHPCG.F
gfortran-12 -c -O3 ../AuxiliaryPrograms/FirstOrderODEs/rksuite.f
gfortran-12 -c -O3 ../AuxiliaryPrograms/HypergeometricSeries/acpa.f
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/LogarithmOfTheGammaFunction/CLOGAM.f
gfortran-12 -c -O3 ../AuxiliaryPrograms/LogarithmOfTheGammaFunction/DLOGAM.f
gfortran-12 -c -O3 ../AuxiliaryPrograms/LogarithmOfTheGammaFunction/q_lngam.f90 -ffree-line-length-300
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/MatrixInversion/DMINV.FOR
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/MatrixInversion/QMINV.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../AuxiliaryPrograms/MultidimensionalQuadrature/adapt.f
gfortran-12 -c -O3 ../AuxiliaryPrograms/RandomNumberGenerator/RAND.f
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/Smoothing/DSG13.F
gfortran-12 -c -O3 ../AuxiliaryPrograms/SphericalBesselFunctions/types.f90 -ffree-line-length-300
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/SphericalBesselFunctions/SphBes.f90 -ffree-line-length-300
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/SystemOfLinearEquations/DGELS.f
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/SystemOfLinearEquations/QGELS.f90 -ffree-line-length-300
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/IntegrationOverSemi-infiniteInterval/dqagi.f
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/IntegrationOverSemi-infiniteInterval/dqagie.f
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/IntegrationOverSemi-infiniteInterval/dqelg.f
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/IntegrationOverSemi-infiniteInterval/dqk15i.f
gfortran-12 -c -O3 -std=legacy ../AuxiliaryPrograms/IntegrationOverSemi-infiniteInterval/dqpsrt.f
gcc -c -O3 ../File_time/File_time.c
gfortran-12 -c -O3 ../FitExp.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../Brems_common.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../Born_SM_appr.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../S_integrals.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../Bremsstrahlung.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../Brems_fit.f90 -ffree-line-length-300
gfortran-12 -c -O3 ../Brems_CS_interp.f90 -ffree-line-length-300
gfortran-12 -O3 ../Brems.f90 *.o -o Brems.exe -ffree-line-length-300
gfortran-12 -O3 ../Read_S_integrals/Read_S_integrals.f90 mp*.o second.o quad_df_QC.o Brems_common.o D1MACH.o DCSEVL.o de1.o INITDS.o acpa.o CLOGAM.o DLOGAM.o q_lngam.o DMINV.o QMINV.o DGELS.o QGELS.o dq*.o adapt.o File_time.o -o Read_S_integrals.exe -ffree-line-length-300
