%% VERSION 3: K-MEANS SURFACE-CLUSTERED MATCHED FILTER & NULL TEST
clear; clc; close all;
dataFolder = 'C:\Users\User\Downloads\co2 detection data';
ncFiles = dir(fullfile(dataFolder, 'plume_2704_L1B', 'EMIT_L1B_RAD_*.nc'));
ncFile = fullfile(ncFiles(1).folder, ncFiles(1).name);
rad = ncread(ncFile, 'radiance');
wl = double(ncread(ncFile, 'sensor_band_parameters/wavelengths'));
lat = double(ncread(ncFile, 'location/lat'))'; lon = double(ncread(ncFile, 'location/lon'))';
[n_lines, n_samples] = size(lat);
tifFiles = dir(fullfile(dataFolder, '**', '*2704*.tif'));
[ref_img, R_ref] = readgeoraster(fullfile(tifFiles(1).folder, tifFiles(1).name));
ref_2d = double(ref_img(:, :, 1));
[r_tif, c_tif] = geographicToIntrinsic(R_ref, lat, lon); r_tif = round(r_tif); c_tif = round(c_tif);
in_b = r_tif >= 1 & r_tif <= size(ref_2d,1) & c_tif >= 1 & c_tif <= size(ref_2d,2);
nasa_co2 = nan(n_lines, n_samples); nasa_co2(in_b) = ref_2d(sub2ind(size(ref_2d), r_tif(in_b), c_tif(in_b)));
nasa_co2(nasa_co2 <= 0) = NaN; plume_mask = isfinite(nasa_co2);
land_mask = (squeeze(rad(230, :, :)) > 0.035)';
co2_bands = 224:233; sub_wl = wl(co2_bands); sub_rad = double(rad(co2_bands, :, :)); nb = length(co2_bands);
k_co2 = -1.10e-5 * exp(-0.5 * ((sub_wl - 2058) / 8.0).^2);
X_all = reshape(permute(sub_rad, [3, 2, 1]), n_lines * n_samples, nb);
land_vec = land_mask(:); plume_vec = plume_mask(:); finite_vec = all(isfinite(X_all), 2);
bg_vec = land_vec & ~plume_vec & finite_vec; valid_vec = land_vec & finite_vec;
X_bg_norm = X_all(bg_vec, :) ./ max(mean(X_all(bg_vec, :), 2), eps);
K = 6; rng(42); [~, C_clust] = kmeans(X_bg_norm, K, 'MaxIter', 200, 'Replicates', 3);
X_val = X_all(valid_vec, :); X_val_norm = X_val ./ max(mean(X_val, 2), eps);
[~, clust_val] = min(pdist2(X_val_norm, C_clust), [], 2); bg_in_val = ~plume_vec(valid_vec);
co2_clust_vec = nan(size(X_val, 1), 1);
for k = 1:K
    idx_bg_k = (clust_val == k) & bg_in_val; idx_all_k = (clust_val == k);
    if sum(idx_bg_k) < 100, continue; end
    Xk_bg = X_val(idx_bg_k, :); mu_k = mean(Xk_bg, 1); t_k = mu_k .* k_co2(:)';
    Sigma_reg = 0.85 * cov(Xk_bg) + 0.15 * diag(diag(cov(Xk_bg)));
    w_k = (Sigma_reg \ t_k') / (t_k * (Sigma_reg \ t_k'));
    Xk_all = X_val(idx_all_k, :);
    co2_clust_vec(idx_all_k) = ((Xk_all - mu_k) * w_k) ./ ((Xk_all * mu_k') / (mu_k * mu_k'));
end
co2_clust_map = nan(n_lines, n_samples); co2_clust_map(valid_vec) = co2_clust_vec;
for c = 1:n_samples, co2_clust_map(:, c) = co2_clust_map(:, c) - median(co2_clust_map(~plume_mask(:, c), c), 'omitnan'); end
co2_clust_map = co2_clust_map - median(co2_clust_map(~plume_mask), 'omitnan');
real_med = median(co2_clust_map(plume_mask), 'omitnan'); noise_std = std(co2_clust_map(~plume_mask), 'omitnan');
rng(42); null_meds = nan(20, 1);
for t_i = 1:20, sh = circshift(plume_mask, [randi([60, n_lines-60]), randi([60, n_samples-60])]); null_meds(t_i) = median(co2_clust_map(sh & ~plume_mask & isfinite(co2_clust_map)), 'omitnan'); end
p_val = mean(null_meds >= real_med);
fprintf('[v3] Clustered (K=6) -> Median: %+.0f | Noise: %.0f | SNR: %.2f | p = %.3f\n', real_med, noise_std, real_med/noise_std, p_val);
