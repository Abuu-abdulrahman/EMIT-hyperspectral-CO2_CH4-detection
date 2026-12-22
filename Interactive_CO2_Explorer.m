%[text] # INTERACTIVE EMIT CO2 PLUME & EMISSION FLUX EXPLORER
clear; clc; close all;
choice = questdlg('Select EMIT Satellite Scene to Analyze:', 'EMIT CO2 Explorer', 'Site 1: Mailiao, Taiwan', 'Site 2: Shanxi, China', 'Site 1: Mailiao, Taiwan');
if strcmp(choice, 'Site 2: Shanxi, China'), siteChoice = 2; else, siteChoice = 1; end
ansParams = inputdlg({'High-CO2 Threshold (ppm*m):', 'Effective Wind Speed (m/s):'}, 'Plume & Flux Parameters', [1 40], {'25000', '3.5'});
if isempty(ansParams), return; end
co2Threshold = str2double(ansParams{1}); windSpeed_ms = str2double(ansParams{2});
dataFolder = 'C:\Users\User\Downloads\co2 detection data';
sceneIDs = {'20250531T025218', '20250727T054351'};
siteTitles = {'Mailiao Industrial Complex, Taiwan (May 31, 2025)', 'Hejin/Yuncheng Industrial Zone, Shanxi, China (Jul 27, 2025)'};
sid = sceneIDs{siteChoice};
tifList = dir(fullfile(dataFolder, '**', ['EMIT_L2B_CO2PLM_*', sid, '*.tif']));
co2File = fullfile(tifList(1).folder, tifList(1).name);
info = georasterinfo(co2File); R_geo = info.RasterReference;
[co2Raw, ~] = readgeoraster(co2File); co2Geo = double(co2Raw(:, :, 1)); co2Geo(co2Geo <= -9999) = NaN;
allPlumeMask = co2Geo > 0; highPlumeMask = co2Geo > co2Threshold;
plumeVals = co2Geo(allPlumeMask); highVals = co2Geo(highPlumeMask);
areaTotal_km2 = numel(plumeVals) * 3600 / 1e6; areaHigh_km2 = numel(highVals) * 3600 / 1e6;
ime_tonnes = (sum(plumeVals) * 3600 * 1.80e-6) / 1000;
L_meters = sqrt(numel(plumeVals) * 3600);
flux_tph = ((ime_tonnes * 1000) * windSpeed_ms / L_meters) * 3.6;
fprintf('==============================================================\n');
fprintf('ACTIVE SITE        : %s\n', siteTitles{siteChoice});
fprintf('Total Plume Area   : %.2f km^2 (%d pixels)\n', areaTotal_km2, numel(plumeVals));
fprintf('Hotspot (>%d) : %.2f km^2 (%d pixels)\n', co2Threshold, areaHigh_km2, numel(highVals));
fprintf('Median Enhancement : %.0f ppm*m (Peak: %.0f ppm*m)\n', median(plumeVals), max(plumeVals));
fprintf('Estimated Flux     : %.1f tonnes CO2/hr (at U = %.1f m/s)\n', flux_tph, windSpeed_ms);
fprintf('==============================================================\n');
figure('Position', [100, 120, 1100, 440], 'Visible', 'on');
gx = geoaxes; co2Vis = co2Geo; co2Vis(~allPlumeMask) = 0;
geoimage(gx, co2Vis, R_geo, MissingDataIndicator=0); hold(gx, 'on'); geobasemap(gx, 'satellite');
colormap(gx, hot); cb = colorbar(gx); cb.Label.String = '\DeltaCO_2 Enhancement (ppm\cdotm)';
clim(gx, [0, max(co2Threshold * 1.8, prctile(plumeVals, 95))]);
geolimits(gx, R_geo.LatitudeLimits, R_geo.LongitudeLimits);
title(gx, sprintf('%s\nFlux: %.1f tonnes CO_2/hr | Hotspot (>%d ppm\\cdotm): %d px', siteTitles{siteChoice}, flux_tph, co2Threshold, numel(highVals)));

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
