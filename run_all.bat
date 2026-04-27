@echo off
setlocal

set SOLUTION=.\demos\semi_offi\Solution_finish_for_practice1_fix_kimi1.cpp
set EXE=.\demos\Solution.exe
set TIMEOUT_MS=50000
set DATA_PATH=.\data\semifinal\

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

for /l %%i in (0,1,3) do (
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
