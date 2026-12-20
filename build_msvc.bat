@echo off
setlocal
cl /nologo /c /O2 /std:c17 /W4 /WX /fp:precise ppi_q16_tu.c /Foppi_q16_tu.obj
if errorlevel 1 exit /b 1
dumpbin /nologo /disasm ppi_q16_tu.obj > ppi_q16_tu_msvc.asm
if errorlevel 1 exit /b 1
cl /nologo /O2 /std:c17 /W4 /WX /fp:precise ppi_bench.c ppi_q16_tu.obj /Fe:ppi_bench.exe
if errorlevel 1 exit /b 1
ppi_bench.exe
if errorlevel 1 exit /b 1
echo BUILD_AND_RUN_OK
