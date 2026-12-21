@echo off
rem Build dist\trng-suite.exe from suite\trng_suite_gui.py with PyInstaller.
rem Run from the repository root:  build_exe.bat
rem Set PY to choose the interpreter, for example  set PY=C:\Python312\python.exe
rem
rem The program in the .exe runs without numba: numba's compiled functions are
rem cached next to the .py files, which a one-file executable does not have.
rem The results are identical, the non-IID part and T_irn only take longer.
setlocal
if "%PY%"=="" set PY=python
cd /d "%~dp0"

"%PY%" -c "import numpy, scipy, matplotlib, tkinter, PyInstaller" 2>nul
if errorlevel 1 (
    echo Installing the missing packages: numpy scipy matplotlib pyinstaller
    "%PY%" -m pip install --quiet numpy scipy matplotlib pyinstaller
    "%PY%" -c "import numpy, scipy, matplotlib, tkinter, PyInstaller" 2>nul
    if errorlevel 1 goto nopkg
)

"%PY%" -m PyInstaller --onefile --windowed --clean --noconfirm ^
    --name trng-suite --version-file version_info.txt --paths suite --collect-data matplotlib ^
    --hidden-import matplotlib.backends.backend_tkagg ^
    --hidden-import trng_suite --hidden-import trng_suite_view ^
    --hidden-import sp80022 --hidden-import sp80022_ref --hidden-import sp80022_fix --hidden-import cephes_ref ^
    --hidden-import sp80090b --hidden-import sp80090b_ref --hidden-import sp80090b_nb --hidden-import sp80090b_iid ^
    --hidden-import sp90b_health --hidden-import sp90b_predictors --hidden-import suffix_est ^
    --hidden-import ais31_v3 --hidden-import ais31_online ^
    --exclude-module numba --exclude-module llvmlite ^
    --exclude-module matplotlib.tests --exclude-module PyQt5 --exclude-module PyQt6 --exclude-module PySide6 ^
    suite\trng_suite_gui.py
if errorlevel 1 goto fail
echo.
echo Built dist\trng-suite.exe
exit /b 0

:nopkg
echo.
echo numpy, scipy, matplotlib, tkinter and PyInstaller must be installed for "%PY%".
echo pip could not install them; on a network that inspects HTTPS, ask the
echo administrator for the certificate or install them on another network.
exit /b 1

:fail
echo.
echo Build FAILED
exit /b 1
