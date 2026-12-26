echo "Z = 79, T1 = 100 keV, k = 10 keV. Using the Kohn-Sham potential..."
./Brems.exe Z=79 T1=0.1 Ep=0.01   suffix=_KS   dir_V=../V/Kohn-Sham/ dir_3j=../3j   del_S_int=0
echo " "
echo "Z = 79, T1 = 100 keV, k = 0. Using the Kohn-Sham potential..."
./Brems.exe Z=79 T1=0.1 Ep=0  suffix=_KS   dir_V=../V/Kohn-Sham/ dir_3j=../3j   del_S_int=1
