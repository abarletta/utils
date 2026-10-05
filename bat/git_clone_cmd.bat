@echo off
setlocal

set "CFG=%~1"
if "%CFG%"=="" set "CFG=%~dp0clone.cfg"
if not exist "%CFG%" (
    echo Config file not found: %CFG%
    echo Usage: %~nx0 [config-file]
    exit /b 1
)

rem Load KEY=VALUE lines into CFG_KEY variables; lines starting with # are comments.
for /f "usebackq eol=# tokens=1,* delims==" %%a in ("%CFG%") do set "CFG_%%a=%%b"

if not defined CFG_USER  goto missing
if not defined CFG_REPO  goto missing
if not defined CFG_TOKEN goto missing

set "PROXYARG="
if defined CFG_PROXY set "PROXYARG=-c http.proxy=%CFG_PROXY%"

git %PROXYARG% clone --depth 1 https://%CFG_USER%:%CFG_TOKEN%@github.com/%CFG_USER%/%CFG_REPO%.git
if errorlevel 1 (
    echo Clone failed.
    exit /b 1
)
rmdir /s /q "%CFG_REPO%\.git"
echo Done. Now revoke the token on GitHub.
endlocal
exit /b 0

:missing
echo The config file must define USER, REPO and TOKEN.
exit /b 1
