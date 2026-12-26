@echo off
setlocal enableextensions

if "%~1"=="" (
    echo Usage: %~n0 [gap-options] ^<script.g^> [...]
    exit /b 1
)

set "TERM="
set "CHERE_INVOKING=1"
set "GAP_WIN_CWD=%CD%"
set "PATH=%LOCALAPPDATA%\GAP-4.16.1\runtime\bin;%PATH%"

"%LOCALAPPDATA%\GAP-4.16.1\runtime\bin\bash.exe" --login -c "d=$(cygpath -u \"$GAP_WIN_CWD\") && cd \"$d\" || exit 1; args=(); raw=0; for a in \"$@\"; do if [ $raw -eq 1 ]; then args+=(\"$a\"); raw=0; elif [ \"$a\" = -c ]; then args+=(\"$a\"); raw=1; elif [[ \"$a\" == *\\* || \"$a\" == [A-Za-z]:* ]]; then p=$(cygpath -u \"$a\"); args+=(\"$p\"); else args+=(\"$a\"); fi; done; exec /opt/gap-4.16.1/gap -q --quitonbreak \"${args[@]}\" -c 'QUIT;' </dev/null" gap-cli %*

exit /b %ERRORLEVEL%
