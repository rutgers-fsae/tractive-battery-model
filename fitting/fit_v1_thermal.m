%% Fit V1 Thermal Parameters (C_core, C_surf, R_cond) to Batemo 25C Pulse Data
clear; clc;
addpath('models');

% 1. Load raw pulse data, OCV lookup, and fitted electrical parameters
raw = load('data/raw/pulse_discharge_25C.mat');
lut = load('data/fitted/ocv_lut.mat');
load('data/fitted/v1_params.mat', 'p');

t_data     = raw.t(:);
I_pos      = -raw.I(:);       % Flip Batemo sign so I > 0 is discharge
Tcore_data = raw.T_inner(:);  % degC
Tsurf_data = raw.T_surf(:);   % degC

I_func   = @(t) interp1(t_data, I_pos, t, 'previous', 'extrap');
ocv_func = @(soc) interp1(lut.soc_grid, lut.ocv_grid, soc, 'pchip', 'extrap');

y0 = [raw.SOC(1); 0; Tcore_data(1); Tsurf_data(1)];

% 2. Initial guess and physical bounds: x = [C_core (J/K), C_surf (J/K), R_cond (K/W)]
x0 = [40, 10, 2.0];
lb = [5,  1,  0.1];
ub = [150, 80, 20.0];

fprintf('Fitting C_core, C_surf, R_cond using locked electrical params...\n');

% 3. Run lsqnonlin against BOTH T_inner and T_surf simultaneously
opts = optimoptions('lsqnonlin', 'Display', 'iter');
x_fit = lsqnonlin(@(x) calc_temp_residual(x, t_data, y0, Tcore_data, Tsurf_data, I_func, ocv_func, p), ...
                  x0, lb, ub, opts);

% 4. Update and save v1_params.mat with all 6 fitted parameters
p.C_core = x_fit(1);
p.C_surf = x_fit(2);
p.R_cond = x_fit(3);
save('data/fitted/v1_params.mat', 'p');

% 5. Evaluate final thermal fit & print error metrics
[Tcore_mod, Tsurf_mod] = simulate_temps(x_fit, t_data, y0, I_func, ocv_func, p);
rmse_core = sqrt(mean((Tcore_mod - Tcore_data).^2));
rmse_surf = sqrt(mean((Tsurf_mod - Tsurf_data).^2));

fprintf('\n--- V1 Thermal Fit Results ---\n');
fprintf('C_core = %.2f J/K | C_surf = %.2f J/K | R_cond = %.2f K/W\n', ...
    p.C_core, p.C_surf, p.R_cond);
fprintf('T_core RMSE = %.2f degC | T_surf RMSE = %.2f degC\n', rmse_core, rmse_surf);

% 6. Plot V1 Thermal Model vs. Batemo
figure;
subplot(2,1,1);
plot(t_data, Tcore_data, 'w', 'LineWidth', 1.4); hold on;
plot(t_data, Tcore_mod, 'r--', 'LineWidth', 1.2);
plot(t_data, Tsurf_data, 'c', 'LineWidth', 1.2);
plot(t_data, Tsurf_mod, 'y--', 'LineWidth', 1.2); grid on;
ylabel('Temperature (°C)');
title(sprintf('V1 Thermal Fit vs. Batemo (Core RMSE = %.2f°C, Surf RMSE = %.2f°C)', rmse_core, rmse_surf));
legend('Batemo T_{inner}', 'V1 T_{core}', 'Batemo T_{surf}', 'V1 T_{surf}', 'Location', 'northwest');

subplot(2,1,2);
plot(t_data, Tcore_mod - Tcore_data, 'r', 'LineWidth', 1.1); hold on;
plot(t_data, Tsurf_mod - Tsurf_data, 'c', 'LineWidth', 1.1); grid on;
xlabel('Time (s)'); ylabel('Error (°C)');
title('Temperature Residuals (T_{model} - T_{Batemo})');
legend('T_{core} Error', 'T_{surf} Error', 'Location', 'best');

%% Helper Functions
function [Tcore_mod, Tsurf_mod] = simulate_temps(x, t_data, y0, I_func, ocv_func, p)
    p.C_core = x(1); p.C_surf = x(2); p.R_cond = x(3);
    ode_opts = odeset('RelTol', 1e-4, 'AbsTol', 1e-6);
    [~, Y] = ode45(@(t, y) v1_cell_ode(t, y, I_func, ocv_func, p), t_data, y0, ode_opts);
    Tcore_mod = Y(:,3);
    Tsurf_mod = Y(:,4);
end

function res = calc_temp_residual(x, t_data, y0, Tcore_data, Tsurf_data, I_func, ocv_func, p)
    [Tcore_mod, Tsurf_mod] = simulate_temps(x, t_data, y0, I_func, ocv_func, p);
    res = [Tcore_mod - Tcore_data; Tsurf_mod - Tsurf_data];
end