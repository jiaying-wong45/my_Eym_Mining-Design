@echo off
setlocal
pushd "%~dp0" || exit /b 1

python tools\cci_job.py --check-ssh-config
if errorlevel 1 (
    echo Open this launcher from the Windows user session that owns the CCI SSH configuration.
    popd
    pause
    exit /b 1
)

python run_agent.py web %*
set "AGENT_EXIT_CODE=%ERRORLEVEL%"
popd
if not "%AGENT_EXIT_CODE%"=="0" pause
exit /b %AGENT_EXIT_CODE%
