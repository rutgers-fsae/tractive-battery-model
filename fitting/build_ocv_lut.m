%% Build OCV(SOC) Lookup Table from Slow Discharge Data
clear; clc;

raw = load('data/raw/ocv_slow_discharge.mat');

% Sort SOC ascending (0 -> 1) and remove any duplicate points
[soc_sorted, idx] = sort(raw.SOC(:));
v_sorted = raw.V(idx);
[soc_unique, unique_idx] = unique(soc_sorted, 'stable');
v_unique = v_sorted(unique_idx);

% Resample onto a clean, uniform 0 to 1 grid (0.5% steps)
soc_grid = linspace(max(0, min(soc_unique)), min(1, max(soc_unique)), 201)';
ocv_grid = interp1(soc_unique, v_unique, soc_grid, 'pchip');

save('data/fitted/ocv_lut.mat', 'soc_grid', 'ocv_grid');
fprintf('Saved data/fitted/ocv_lut.mat (%d points, V range: %.3f V to %.3f V)\n', ...
    length(soc_grid), min(ocv_grid), max(ocv_grid));

figure;
plot(soc_grid, ocv_grid, 'LineWidth', 1.5); grid on;
xlabel('SOC (0 to 1)'); ylabel('V_{OCV} (V)');
title('VTC5A V1 OCV Lookup Table');