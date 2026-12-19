@echo off
rem Builds OpenPIC in Release and runs the C++ test suite on Windows.
rem
rem Usage, from any directory and any command prompt:
rem     tools\build_and_test.cmd
rem
rem Requires Visual Studio 2026 (version 18) or newer with the x64 C++ tools.
rem If its x64 environment is not loaded yet, the script finds the installation
rem through vswhere and loads vcvars64.bat.
rem Results: build\bin\Release\open-pic.exe and build-tests\bin\Release\openpic_tests.exe.
setlocal
cd /d "%~dp0.." || exit /b 1

if defined VSCMD_ARG_TGT_ARCH goto :check_env

set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if not exist "%VSWHERE%" (
    echo error: vswhere.exe not found: Visual Studio is not installed.
    exit /b 1
)
set "VSDIR="
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -prerelease -products * -version 18.0 -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSDIR=%%i"
if not defined VSDIR (
    echo error: Visual Studio 2026 or newer with the x64 C++ tools is not installed.
    exit /b 1
)
if not exist "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" (
    echo error: "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" not found.
    exit /b 1
)
rem vcvars64.bat can return a non-zero code after loading the environment
rem successfully, so the result is judged by the checks below, not by that code.
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul 2>nul

:check_env
if /i not "%VSCMD_ARG_TGT_ARCH%"=="x64" (
    echo error: the loaded compiler environment targets "%VSCMD_ARG_TGT_ARCH%", not x64.
    echo        Run the script from a plain command prompt or after vcvars64.bat.
    exit /b 1
)
if not defined VisualStudioVersion (
    echo error: the Visual Studio environment did not load.
    exit /b 1
)
set "VS_MAJOR=%VisualStudioVersion:~0,2%"
if %VS_MAJOR% LSS 18 (
    echo error: the loaded environment is Visual Studio %VisualStudioVersion%; version 18 ^(2026^) or newer is required.
    echo        Run the script from a plain command prompt.
    exit /b 1
)
for %%t in (cl cmake ninja ctest) do (
    where %%t >nul 2>nul || (
        echo error: %%t is not in PATH after loading Visual Studio %VisualStudioVersion%.
        exit /b 1
    )
)
echo Visual Studio %VisualStudioVersion%, target x64.

rem A build directory configured earlier keeps its generator; a new one gets Ninja.
set "GEN_BUILD=-G Ninja"
if exist build\CMakeCache.txt set "GEN_BUILD="
set "GEN_TESTS=-G Ninja"
if exist build-tests\CMakeCache.txt set "GEN_TESTS="

rem build\ holds the serial open-pic.exe that the verification runner uses; MPI
rem builds go to build-mpi\. A build\ once configured with MPI keeps that in its
rem cache, builds only open-pic_mpi.exe and leaves an old open-pic.exe next to
rem it, so MPI is switched off here on every run.
cmake -S . -B build %GEN_BUILD% -DCMAKE_BUILD_TYPE=Release -DOPENPIC_ENABLE_MPI=OFF || exit /b 1
cmake --build build --config Release || exit /b 1

cmake -S . -B build-tests %GEN_TESTS% -DCMAKE_BUILD_TYPE=Release -DOPENPIC_ENABLE_MPI=OFF -DOPENPIC_BUILD_TESTS=ON || exit /b 1
cmake --build build-tests --config Release --target openpic_tests || exit /b 1
ctest --test-dir build-tests -C Release --output-on-failure || exit /b 1

echo All tests passed.
