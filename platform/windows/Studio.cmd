@echo off
setlocal
"%~dp0ariadne-studio.exe" %*
if errorlevel 1 (
  echo.
  echo Ariadne Studio could not finish. See the message above.
  pause
  exit /b 1
)
endlocal
