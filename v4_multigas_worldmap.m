%% VERSION 4: CALIBRATED CO2 HOTSPOT MAPPING, FLUX & MULTI-GAS (CH4) CHECK
clear; clc; close all;
dataFolder = 'C:\Users\User\Downloads\co2 detection data';
tifFiles = dir(fullfile(dataFolder, '**', '*2704*.tif'));
co2File = fullfile(tifFiles(1).folder, tifFiles(1).name);
info = georasterinfo(co2File); R_geo = info.RasterReference;
[co2Raw, ~] = readgeoraster(co2File); co2Geo = double(co2Raw(:, :, 1)); co2Geo(co2Geo <= -9999) = NaN;
