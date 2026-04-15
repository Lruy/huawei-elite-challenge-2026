@echo off
setlocal

set SOLUTION=.\demos\initial\Solution_NFP_Minkowski_exacter.cpp
set EXE=.\demos\Solution.exe
set TIMEOUT_MS=5000
set DATA_PATH=.\data\knockout\

echo ========================================
echo Compiling once...
echo ========================================

g++ -std=c++11 %SOLUTION% -o %EXE% -O2 -lpthread
if errorlevel 1 (
    echo [ERROR] Compilation failed
    pause
    exit /b 1
)

echo Compilation success.
echo.

for /l %%i in (1,1,3) do (
    echo ========================================
    echo Running practice %%i ...
    echo ========================================

    Runner.exe %DATA_PATH%practice_%%i.in %DATA_PATH%practice_%%i.out CPP .\demos Solution "%TIMEOUT_MS%"

    if errorlevel 1 (
        echo [ERROR] Test %%i failed, stopping.
        pause
        exit /b 1
    )

    echo Test %%i completed.
    echo.
)

echo All tests passed.
