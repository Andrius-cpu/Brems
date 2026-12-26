@echo off
mode 235

echo Z = 79, T1 = 100 keV, k = 10 keV. Using the Kohn-Sham potential...
@echo on

..\Brems.exe Z=79 T1=0.1 Ep=0.01   suffix=_KS   del_S_int=0

@echo off
echo .
echo Z = 79, T1 = 100 keV, k = 0. Using the Kohn-Sham potential...
@echo on

..\Brems.exe Z=79 T1=0.1 Ep=0  suffix=_KS   del_S_int=1

pause
