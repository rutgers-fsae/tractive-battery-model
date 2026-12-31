%% Validate Locked V1 Model Against Unseen Batemo Data (No Re-Fitting)
clear; clc;
addpath('models');

% --- Change this filename to test any new Batemo export ---
test_file = 'data/raw/const_10A_25C.mat';

% 1. Load unseen test data, OCV lookup, and LOCKED V1 parameters
raw = load(test_file);
lut = load('data/fitted/ocv_lut.mat');
load('data/fitted/v1_params.mat', 'p');

t_data     = raw.t(:);
I_pos      = -raw.I(:);       % Flip Batemo sign so I > 0 is discharge
if isscalar(I_pos)
    I_pos = repmat(I_pos, size(t_data));
end
V_data     = raw.V(:);
SOC_data   = raw.SOC(:);
if SOC_data(1) > 1.5
    SOC_data = SOC_data / 100;
end
Tcore_data = raw.T_inner(:);
Tsurf_data = raw.T_surf(:);

% Auto-convert Kelvin to degC if needed
if Tcore_data(1) > 150
    Tcore_data = Tcore_data - 273.15;
    Tsurf_data = Tsurf_data - 273.15;
end

I_func   = @(t) interp1(t_data, I_pos, t, 'previous', 'extrap');
ocv_func = @(soc) interp1(lut.soc_grid, lut.ocv_grid, soc, 'pchip', 'extrap');

% 2. Run V1 ODE forward with locked parameters
y0 = [SOC_data(1); 0; Tcore_data(1); Tsurf_data(1)];
ode_opts = odeset('RelTol', 1e-4, 'AbsTol', 1e-6);
[~, Y] = ode45(@(t, y) v1_cell_ode(t, y, I_func, ocv_func, p), t_data, y0, ode_opts);

SOC_mod   = min(max(Y(:,1), 0), 1);
V1_mod    = Y(:,2);
Tcore_mod = Y(:,3);
Tsurf_mod = Y(:,4);
V_mod     = ocv_func(SOC_mod) - I_pos .* p.R0 - V1_mod;

% 3. Compute out-of-sample error metrics
err_V_mV  = (V_mod - V_data) * 1000;
rmse_V    = sqrt(mean(err_V_mV.^2));
max_V     = max(abs(err_V_mV));
rmse_Tc   = sqrt(mean((Tcore_mod - Tcore_data).^2));
rmse_Ts   = sqrt(mean((Tsurf_mod - Tsurf_data).^2));

fprintf('=== V1 Out-of-Sample Validation: %s ===\n', test_file);
fprintf('Voltage RMSE = %.2f mV | Max Error = %.2f mV\n', rmse_V, max_V);
fprintf('T_core  RMSE = %.2f degC | T_surf RMSE = %.2f degC\n', rmse_Tc, rmse_Ts);

% 4. Plot Voltage & Temperature vs. Batemo (Light-Mode / Docs Friendly)
figure('Name', test_file, 'Theme', 'light');

subplot(2,2,1);
plot(t_data, V_data, 'b', 'LineWidth', 1.4); hold on;
plot(t_data, V_mod, 'r--', 'LineWidth', 1.3); grid on;
ylabel('Voltage (V)');
title(sprintf('Voltage (RMSE = %.1f mV)', rmse_V));
legend('Batemo', 'V1 Locked', 'Location', 'southwest');

subplot(2,2,3);
plot(t_data, err_V_mV, 'Color', [0.4940 0.1840 0.5560], 'LineWidth', 1.2); grid on; % Purple
xlabel('Time (s)'); ylabel('Error (mV)');
title('Voltage Residual (V_{model} - V_{Batemo})');

subplot(2,2,2);
plot(t_data, Tcore_data, 'k', 'LineWidth', 1.4); hold on;                           % Black
plot(t_data, Tcore_mod, 'r--', 'LineWidth', 1.3);                                  % Red dashed
plot(t_data, Tsurf_data, 'b', 'LineWidth', 1.3);                                   % Blue
plot(t_data, Tsurf_mod, '--', 'Color', [0 0.55 0.2], 'LineWidth', 1.3); grid on;   % Dark green dashed
ylabel('Temperature (°C)');
title(sprintf('Temp (Core = %.2f°C, Surf = %.2f°C)', rmse_Tc, rmse_Ts));
legend('Batemo T_{core}', 'V1 T_{core}', 'Batemo T_{surf}', 'V1 T_{surf}', 'Location', 'northwest');

subplot(2,2,4);
plot(t_data, Tcore_mod - Tcore_data, 'r', 'LineWidth', 1.2); hold on;
plot(t_data, Tsurf_mod - Tsurf_data, 'b', 'LineWidth', 1.2); grid on;
xlabel('Time (s)'); ylabel('Error (°C)');
title('Temp Residuals (T_{model} - T_{Batemo})');
legend('T_{core} Error', 'T_{surf} Error', 'Location', 'best');