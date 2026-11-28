@echo off
REM Copy run results, run history and figure outputs from the working
REM project folder into this repository folder (no manuscript files).
REM Author: Hoang Nhut Huynh
set SRC=D:\Nhut\EIT_IdxUQ
set DST=%~dp0..
robocopy "%SRC%\runs" "%DST%\runs" /E /NFL /NDL
robocopy "%SRC%\figures\out" "%DST%\figures\out" /E /NFL /NDL
robocopy "%SRC%\figures" "%DST%\figures" fig_real_images.mat fig_real_images.pdf fig_real_images.png /NFL /NDL
echo Done. Results copied to %DST%
pause
