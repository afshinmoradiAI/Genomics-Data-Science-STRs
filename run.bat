@echo off
echo.
echo ============================================================
echo   STR Logistic Regression - Launcher
echo ============================================================
echo.

docker info >nul 2>&1
if %errorlevel% == 0 (
    echo [Docker] Starting via container...
    docker compose run --rm str-app
) else (
    echo [Python] Docker not running - starting directly...
    python -X utf8 app\form.py
)
