# BREMS

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Language: Fortran 90](https://img.shields.io/badge/Language-Fortran%2090-734f96.svg)](https://fortran-lang.org)
[![Platform: Windows | Linux](https://img.shields.io/badge/Platform-Windows%20%7C%20Linux-lightgrey.svg)](#operation-instructions)
[![Version: v1.5.8.10](https://img.shields.io/badge/Version-v1.5.8.10-green.svg)](#)

**A program for calculating spectra and angular distributions of bremsstrahlung at electron energies less than 30 MeV**

* **Author:** Andrius Poškus
* **Affiliation:** Institute of Chemical Physics, Vilnius University, Saulėtekio al. 9, build. III, 10222 Vilnius, Lithuania
* **Contact:** andrius.poskus@ff.vu.lt
* **Date:** December 26, 2026

---

## Overview

Program **BREMS** calculates the single and double differential cross sections (SDCS and DDCS, respectively) of atomic-field bremsstrahlung caused by the interaction of fast electrons with neutral atoms or ions.

### Minimal Calculation Parameters
The minimal set of calculation parameters that must be specified by the user is:
* **`Z`**: Atomic number of the target material
* **`T1`**: Kinetic energy of the incident electron (in MeV)
* **`Ep`**: Energy of the emitted photon (in MeV)

### Minimal Output Files
The minimal set of output files includes:
* The values of the **scaled SDCS** (expressed in $\text{mb}$)
* The values of the **scaled DDCS** (expressed in $\text{mb/sr}$) and the **shape function** (defined as the ratio $\text{DDCS} / \text{SDCS}$) for a predefined set of values of the angle $\theta$ between the directions of motion of the photon and the incident electron

The scaled DCS is equal to the product of the true DCS and the scaling factor $E_p / Z^2$. A larger set of files (including intermediate data and additional output data) may be produced depending on the calculation parameters specified by the user.

### Specifying Parameters
Each parameter of the calculation process may be specified either on the command line or in a parameter file using the format (with no spaces before or after the equality sign):
```text
<parameter_name>=<parameter_value>
```
For example, `IV=1` specifies that the point-Coulomb potential (corresponding to the unscreened nucleus) should be used. If a parameter value is not specified on the command line or in a parameter file, a default value is used (for example, the default potential function is the Kohn-Sham potential, corresponding to `IV=3`).

To use a parameter file, specify its name on the command line:
```text
in=<parameter_file_name>
```

Sample output files and the Windows batch file used to create them are located in the `Test_runs/` subfolder.

---

## Operation Instructions 

1. **Obtain the source code:** Clone the repository (`git clone <repository-url>`) or download and extract the archive into a local folder named `Brems`.
2. **Compile and build the executable (`Brems.exe`):**
   * **Windows:** Open `Brems.sln` in Microsoft Visual Studio 2022 with the integrated Intel Fortran compiler and build the solution.
   * **Linux:** Execute the bash commands in `Linux_executables/Compile.sh`.
3. **Run the program:** Execute `Brems.exe` from the command line with the BREMS installation folder set as the current working directory. At least one command-line argument must be specified after the executable name:
   ```bash
   ./Brems.exe Z=79 T1=0.1 Ep=0.01
   ```
4. **Inspect the minimal output files:**
   * **`CS.txt`**: Physical parameters, main control parameters, and values of the scaled SDCS before extrapolation (fitting).
   * **`CS_fitted.txt`**: Physical parameters and extrapolated (fitted) scaled SDCS.
   * **`DCS_fitted_<Z_T.TE+/-XX_k.kkkE+/-YY><suffix>.txt`**: Values of the original and fitted scaled DDCS.
   * **`ShapeFn_fitted_<Z_T.TE+/-XX_k.kkkE+/-YY><suffix>.txt`**: Values of the original and fitted shape function, defined as the ratio of the corresponding DDCS and the angular integral of the same DDCS with respect to the solid angle of photon emission.

   #### Output Filename Notation
   * **`Z`**: Atomic number consisting of 1, 2, or 3 digits
   * **`T.TE+/-XX`**: Kinetic energy of the incident electron (MeV) rounded to 2 significant digits in scientific notation
   * **`k.kkkE+/-YY`**: Kinetic energy of the bremsstrahlung photon (MeV) rounded to 4 significant digits in scientific notation
   * **`E+/-XX` and `E+/-YY`**: Respective decimal exponents
   * **`<suffix>`**: Optional file name suffix

---

## Citation

If you use **BREMS** or data generated with it in your research, please cite the relevant publications below:

1. **Main software paper:**
   > A. Poškus, "BREMS: A program for calculating spectra and angular distributions of bremsstrahlung at electron energies less than 3 MeV," *Computer Physics Communications*, Vol. 232, pp. 237–255 (2018). DOI: `10.1016/j.cpc.2018.04.030`

2. **Extension to electron energies greater than 3 MeV (up to 30 MeV) and tabulated data libraries ($Z = 1\text{–}100$):**
   > A. Poškus, "Shape functions and singly differential cross sections of bremsstrahlung at electron energies from 10 eV to 3 MeV for $Z = 1\text{–}100$," *Atomic Data and Nuclear Data Tables*, Vol. 129–130, art. No. 101277, pp. 1–39 (2019). DOI: `10.1016/j.adt.2019.03.002`
   >
   > A. Poškus, "Calculation of double differential cross sections of electron–atom bremsstrahlung by the relativistic partial-wave method at electron energies greater than 3 MeV," *Nuclear Instruments and Methods in Physics Research Section B*, Vol. 508, pp. 49–62 (2021). DOI: `10.1016/j.nimb.2021.10.003`
   >
   > A. Poškus, "Double and single differential cross sections of electron-atom bremsstrahlung at electron energies up to 30 MeV for $Z = 1\text{–}100$," *Atomic Data and Nuclear Data Tables*, Vol. 166, art. No. 101734, pp. 1–40 (2025). DOI: `10.1016/j.adt.2025.101734`

### BibTeX
```bibtex
@article{Poskus2018_BREMS,
  author  = {Po{\v{s}}kus, Andrius},
  title   = {{BREMS}: A program for calculating spectra and angular distributions of bremsstrahlung at electron energies less than 3 {MeV}},
  journal = {Computer Physics Communications},
  volume  = {232},
  pages   = {237--255},
  year    = {2018},
  doi     = {10.1016/j.cpc.2018.04.030}
}

@article{Poskus2019_ADNDT,
  author  = {Po{\v{s}}kus, Andrius},
  title   = {Shape functions and singly differential cross sections of bremsstrahlung at electron energies from 10 {eV} to 3 {MeV} for {Z = 1--100}},
  journal = {Atomic Data and Nuclear Data Tables},
  volume  = {129--130},
  pages   = {101277},
  year    = {2019},
  doi     = {10.1016/j.adt.2019.03.002}
}

@article{Poskus2021_NIMB,
  author  = {Po{\v{s}}kus, Andrius},
  title   = {Calculation of double differential cross sections of electron--atom bremsstrahlung by the relativistic partial-wave method at electron energies greater than 3 {MeV}},
  journal = {Nuclear Instruments and Methods in Physics Research Section B},
  volume  = {508},
  pages   = {49--62},
  year    = {2021},
  doi     = {10.1016/j.nimb.2021.10.003}
}

@article{Poskus2025_ADNDT,
  author  = {Po{\v{s}}kus, Andrius},
  title   = {Double and single differential cross sections of electron-atom bremsstrahlung at electron energies up to 30 {MeV} for {Z = 1--100}},
  journal = {Atomic Data and Nuclear Data Tables},
  volume  = {166},
  pages   = {101734},
  year    = {2025},
  doi     = {10.1016/j.adt.2025.101734}
}
```

---

## Files in the Repository

### Root Directory
| File | Description |
| :--- | :--- |
| `README.md` | Program overview, operation instructions, and package inventory. |
| `LICENSE` | Text of the GNU General Public License. |
| `CONTRIBUTING.md` | Additional contributor information (build output conventions, etc.). |
| `Brems.f90` | Main program source code for BREMS. |
| `S_integrals.f90` | Subroutine `S_integrals` for calculating radial integrals and helper subroutines (excluding third-party codes). |
| `Bremsstrahlung.f90` | Subroutine `Bremsstrahlung` for calculating cross sections from truncated infinite series of products of radial integrals and helper subroutines (excluding third-party codes). |
| `Brems_fit.f90` | Subroutine `Brems_fit` for partial-wave series extrapolation and angular spline fitting/extrapolation of DDCS vs. photon emission angle, plus helper subroutines (excluding third-party codes). |
| `Born_SM_appr.f90` | Subroutine `Born_SM_appr` for approximate DDCS and SDCS using the Born approximation (with or without screening) or Sommerfeld-Maue approximation (with or without additive screening correction), plus helper subroutines (excluding third-party codes). |
| `FitExp.f90` | Subroutine `FitExp` for fitting a tabulated screening function by a linear combination of up to 200 decaying exponentials, plus helper subroutines (excluding third-party codes). |
| `Brems_CS_interp.f90` | Subroutine `Brems_CS_interp` for cubic spline fitting and interpolation of $\ln(\text{scaled SDCS})$ vs. $\ln(T_1)$ for a given $Z$ and fixed $E_p / T_1$, as well as creating the input grid data files. |
| `Brems_common.f90` | Subroutines used in two or more stages or modes of operation of BREMS (excluding third-party codes). |
| `Brems.vfproj` | Intel Visual Fortran project file for compiling and building the 64-bit Windows executable of BREMS. |
| `Brems.sln` | Microsoft Visual Studio solution file organizing the three related projects (`Brems`, `File_time`, and `Read_S_integrals`). |
| `Brems_defaults.inp` | BREMS parameter file with default values for all parameters when $T_1 = 100\text{ keV}$ and $E_p = 10\text{ keV}$. |
| `SplitInfo.txt` | Sample input file for use with `split_n=1` or `split_a=1`. |
| `CS_int_T1.txt` | ASCII file listing incident electron kinetic energy values (in MeV) for cubic spline fitting and interpolation of scaled SDCS. |
| `Brems.pdf` | User manual in PDF format. |
| `List of changes - BREMS.pdf` | Chronological list of changes in BREMS in PDF format. |

### `File_time/`
Subfolder containing the C source code used to determine the exact last modification time of a file:
* `File_time.c`: C source code for determining the last modification time of a file.
* `File_time.vcxproj`: Microsoft Visual C++ project file for compiling and building the static library `File_time.lib`.

### `V/`
Subfolder containing atomic interaction potential data:
* **`V/Kohn-Sham/`**: Contains 100 ASCII files with Kohn-Sham potential function data for elements $Z = 1$ to $100$, plus five summary/coefficient files:
  * `FitData.txt` and `FitData_lo.txt`: "High" and "low" parts (respectively) of quadruple-precision coefficients of linear combinations of up to 50 decaying exponentials approximating the Kohn-Sham screening function ($Z = 1$ to $100$).
  * `FitData_all.txt`: Summary of exponential fitting results (including root-mean-square and maximum relative residuals).
  * `TaylorCoefs.txt`: Values of the 201 lowest-order coefficients of the Taylor series expansion of the exponential approximations ($Z = 1$ to $100$).
  * `r_spline.txt`: Default values of the first radial breakpoint in the interaction potential table ($Z = 1$ to $100$), used with `IV=3 Taylor=0`, `IV=2 appr=3`, and `IV=2 appr=4`.
* **`V/Kohn-Sham_appr/`**: Contains 100 ASCII files with approximated Kohn-Sham screening function values evaluated from the exponential coefficients in `V/Kohn-Sham/FitData.txt` and `V/Kohn-Sham/FitData_lo.txt`.

### `Read_S_integrals/`
Subfolder containing the source code for `Read_S_integrals`, used to display data stored in binary $S$-integral files created by `Brems.exe`:
* `Read_S_integrals.f90`: Source code for `Read_S_integrals`.
* `Read_S_integrals.vfproj`: Intel Visual Fortran project file for building the 64-bit Windows executable.

### `Test_runs/`
Subfolder containing two Windows batch files, one binary file (`.dat`), seventeen ASCII output files (`.txt`), and one ASCII screen-output log:
* `Brems_79_100keV_KS.bat`: Runs full SDCS and DDCS calculations for gold ($Z=79$), $T_1 = 100\text{ keV}$, $E_p = 10\text{ keV}$ or $0$, using the Kohn-Sham (KS) potential.
* `Read_S_integrals_79_100keV_10keV_KS.bat`: Displays data from the binary $S$-integral file generated by `Brems_79_100keV_KS.bat`.
* `Screen_output_Z=79_T1=0.1_Ep=0.01.txt`: Complete screen output displayed during the first call to `Brems.exe` in `Brems_79_100keV_KS.bat`.
* **Generated Output Files:**
  * `S_integrals_79_1.0E-01_1.000E-02_KS.dat`
  * `_CS_79_1.0E-01_1.000E-02.txt`
  * `DCS_79_1.0E-01_1.000E-02.txt`
  * `DCS_Born_screened_79_1.0E-01_1.000E-02.txt`
  * `ShapeFn_Born_screened_79_1.0E-01_1.000E-02.txt`
  * `DCS_SM_NLO_screened_79_1.0E-01_1.000E-02.txt`
  * `ShapeFn_SM_NLO_screened_79_1.0E-01_1.000E-02.txt`
  * `DCS_fitted_79_1.0E-01_1.000E-02_KS.txt`
  * `ShapeFn_fitted_79_1.0E-01_1.000E-02_KS.txt`
  * `_CS_79_1.0E-01_0.000E+00.txt`
  * `DCS_79_1.0E-01_0.000E+00.txt`
  * `DCS_Born_screened_79_1.0E-01_0.000E+00.txt`
  * `ShapeFn_Born_screened_79_1.0E-01_0.000E+00.txt`
  * `DCS_fitted_79_1.0E-01_0.000E+00_KS.txt`
  * `ShapeFn_fitted_79_1.0E-01_0.000E+00_KS.txt`
  * `CS.txt`
  * `CS_Born_SM.txt`
  * `CS_fitted.txt`

### `Linux_executables/`
Subfolder containing Linux bash scripts:
* `Compile.sh`: Bash commands to compile `Brems.exe` and `Read_S_integrals.exe` on Linux using GNU Fortran.
* `Brems_79_100keV_KS.sh`, `Read_S_integrals_79_100keV_10keV_KS.sh`: Linux counterparts of the Windows batch files in `Test_runs/`.

### `CS_int/`
Subfolder containing 100 ASCII files with scaled SDCS values on a two-dimensional grid defined by fixed values of incident electron energy ($T_1$) and the ratio $E_p / T_1$ for each atomic number $Z = 1$ to $100$.

### `AuxiliaryPrograms/`
Subfolder containing third-party Fortran source codes and documentation:
* **`MultiplePrecisionPackage/`**: `mpfuna.f90`, `mpfunb.f90`, `mpfunc.f90`, `mpfund.f90`, `mpfune.f90`, `mpfunf.f90`, `mpfung1.f90`, `mpfunh1.f90`, `mpmask13.f90`, `mpmodule.f90`, `second.f90`, and `Changes.txt` (routines and data structures of the multiple-precision package, plus a summary of changes compared to the original `MPFUN2020` package).
* **`QuadruplePrecisionPackage/`**: `quad_df_QC.f90` (routines and data structures of the quadruple-precision package).
* **`3j/`**: `F3J.f` and `F3J_QP_MP.f` (calculation of Wigner 3j coefficients in double and multiple precision, respectively).
* **`ExponentialIntegral/`**: `D1MACH.f`, `DCSEVL.f`, `de1.f`, and `INITDS.f` (exponential integral routines).
* **`IntegrationOverSemi-infiniteInterval/`**: `dqagi.f`, `dqagie.f`, `dqelg.f`, `dqk15i.f`, and `dqpsrt.f` (1D numerical quadrature over a semi-infinite interval from `QUADPACK`).
* **`FirstOrderODEs/`**: `DHPCG.F` (from IBM System/360 Scientific Subroutine Package, SSP) and `rksuite.f` with `rksuite.doc` (`RKSUITE` Release 1.0, Nov 1991, by R.W. Brankin, I. Gladwell, and L.F. Shampine) for solving coupled radial Dirac equations.
* **`HypergeometricSeries/`**: `acpa.f` (subroutine `PFQ` for calculating the hypergeometric series).
* **`LogarithmOfTheGammaFunction/`**: `DLOGAM.f`, `CLOGAM.f`, and `q_lngam.f90` (natural logarithm of the gamma function for real/complex arguments in double precision and real arguments in quadruple precision).
* **`RandomNumberGenerator/`**: `RAND.f` (random number generator `RAND` from the `PENELOPE` code system).
* **`Smoothing/`**: `DSG13.F` (subroutine `DSG13` from IBM SSP for smoothing a function).
* **`SphericalBesselFunctions/`**: `SphBes.f90` and `types.f90` (spherical Bessel functions of the first and second kinds for arguments $< 5000$).
* **`MatrixInversion/`**: `DMINV.FOR` (from IBM SSP) and its quadruple-precision counterpart `QMINV.f90`.
* **`SystemOfLinearEquations/`**: `DGELS.f` (from IBM SSP) and its quadruple-precision counterpart `QGELS.f90` for solving a system of linear equations with a symmetric coefficient matrix.
* **`MultidimensionalQuadrature/`**: `adapt.f` (subroutine `ADAPT` for adaptive multidimensional quadrature by Alan Genz).
