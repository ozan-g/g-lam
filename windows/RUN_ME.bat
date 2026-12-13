@echo off
rem g-lam Windows campaign: double-click this file. It starts windows\kit.ps1 (see windows\README.md).
setlocal
title g-lam test run
cd /d "%~dp0"
set "K=%~dp0windows\kit.ps1"
if not exist "%K%" set "K=%~dp0kit.ps1"
if exist "%K%" goto run
echo.
echo   This was started from inside the zip file, which does not work.
echo.
echo   1. Close this window.
echo   2. Right-click the zip file and choose "Extract All...", then "Extract".
echo   3. Open the extracted folder and double-click RUN_ME.bat there.
echo.
pause
exit /b 1
:run
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%K%" %*
echo.
echo   You can close this window now.
pause
