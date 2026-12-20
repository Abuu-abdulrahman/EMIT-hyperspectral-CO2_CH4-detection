%% VERSION 2: ALBEDO-NORMALIZED SLIDING-WINDOW MATCHED FILTER
clear; clc; close all;
dataFolder = 'C:\Users\User\Downloads\co2 detection data';
ncFiles = dir(fullfile(dataFolder, 'plume_2704_L1B', 'EMIT_L1B_RAD_*.nc'));
ncFile = fullfile(ncFiles(1).folder, ncFiles(1).name);
rad = ncread(ncFile, 'radiance');
wl = double(ncread(ncFile, 'sensor_band_parameters/wavelengths'));
land_mask = squeeze(rad(230, :, :)) > 0.035;
co2_bands = 217:233; sub_wl = wl(co2_bands); sub_rad = double(rad(co2_bands, :, :));
[nb, n_samples, n_lines] = size(sub_rad);
k_co2 = -1.35e-5 * (exp(-0.5*((sub_wl-2006)/7.5).^2) + 0.65*exp(-0.5*((sub_wl-2058)/7.5).^2));
co2_ppmm = nan(n_samples, n_lines); half_win = 7;
for col = 1:n_samples
    c1 = max(1, col - half_win); c2 = min(n_samples, col + half_win);
    win_data = reshape(permute(sub_rad(:, c1:c2, :), [2, 3, 1]), [], nb);
    Xv = win_data(reshape(land_mask(c1:c2, :), [], 1), :);
    if size(Xv, 1) < 200, continue; end
    mu = mean(Xv, 1); t = mu .* k_co2(:)';
    Sigma_reg = 0.85 * cov(Xv) + 0.15 * diag(diag(cov(Xv)));
    w = (Sigma_reg \ t') / (t * (Sigma_reg \ t'));
    Xc = squeeze(sub_rad(:, col, :))'; c_val = land_mask(col, :);
    co2_ppmm(col, c_val) = ((Xc(c_val, :) - mu) * w) ./ ((Xc(c_val, :) * mu') / (mu * mu'));
end
co2_clean = co2_ppmm' - median(co2_ppmm', 1, 'omitnan');
co2_clean = co2_clean - median(co2_clean, 2, 'omitnan');
co2_clean(:, [1:15, end-14:end]) = NaN;
fprintf('[v2] Land Noise (1-sigma): %.0f ppm*m\n', std(co2_clean(:),'omitnan'));
figure('Name', 'v2: Sliding MF'); imagesc(co2_clean); axis image; colormap(hot); colorbar; clim([-8000, 20000]);
