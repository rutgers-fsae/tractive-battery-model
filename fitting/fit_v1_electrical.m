%% Fit V1 Electrical Parameters (R0, R1, C1) to Batemo 25C Pulse Data
clear; clc;
addpath('models');

% 1. Load raw pulse data and OCV lookup table
raw = load('data/raw/pulse_discharge_25C.mat');
lut = load('data/fitted/ocv_lut.mat');

t_data   = raw.t(:);
I_pos    = -raw.I(:);      % Flip Batemo sign so I > 0 is discharge
V_data   = raw.V(:);
SOC_data = raw.SOC(:);

% Interpolators for current I(t) and OCV(SOC)
I_func   = @(t) interp1(t_data, I_pos, t, 'previous', 'extrap');
ocv_func = @(soc) interp1(lut.soc_grid, lut.ocv_grid, soc, 'pchip', 'extrap');

% 2. Base parameter struct (thermal values are placeholders for this step)
p.eta     = 1.0;
% Match exact discharged capacity from Batemo so SOC stays locked in phase
p.Q_nom = 2.50;
p.dOCV_dT = 0;
p.C_core  = 40;
p.C_surf  = 10;
p.R_cond  = 2.0;
p.Q_rej   = 0;

y0 = [SOC_data(1); 0; raw.T_inner(1); raw.T_surf(1)];

% 3. Initial guess and physical bounds: x = [R0 (Ohm), R1 (Ohm), C1 (F)]
x0 = [0.020, 0.015, 2000];
lb = [0.001, 0.001, 50];
ub = [0.200, 0.200, 50000];

fprintf('Fitting R0, R1, C1 (Q_nom = %.3f Ah)...\n', p.Q_nom);

% 4. Run optimizer (uses lsqnonlin if installed, otherwise fminsearch)
if exist('lsqnonlin', 'file') == 2
    opts = optimoptions('lsqnonlin', 'Display', 'iter');
    x_fit = lsqnonlin(@(x) calc_residual(x, t_data, y0, I_pos, V_data, I_func, ocv_func, p), ...
                      x0, lb, ub, opts);
else
    fprintf('Optimization Toolbox not found — using built-in fminsearch.\n');
    cost_fn = @(x) bounded_cost(x, lb, ub, t_data, y0, I_pos, V_data, I_func, ocv_func, p);
    opts = optimset('Display', 'iter', 'MaxIter', 200);
    x_fit = fminsearch(cost_fn, x0, opts);
end

% 5. Save fitted electrical parameters
p.R0 = x_fit(1);
p.R1 = x_fit(2);
p.C1 = x_fit(3);
save('data/fitted/v1_params.mat', 'p');

% 6. Evaluate final fit & print error metrics
V_model = simulate_voltage(x_fit, t_data, y0, I_pos, I_func, ocv_func, p);
err_mV  = (V_model - V_data) * 1000;
rmse_mV = sqrt(mean(err_mV.^2));
max_mV  = max(abs(err_mV));

fprintf('\n--- V1 Electrical Fit Results ---\n');
fprintf('R0 = %.4f Ohm | R1 = %.4f Ohm | C1 = %.1f F (tau = %.1f s)\n', ...
    p.R0, p.R1, p.C1, p.R1 * p.C1);
fprintf('Voltage RMSE = %.2f mV | Max Error = %.2f mV\n', rmse_mV, max_mV);

% 7. Plot V1 vs Batemo
figure;
subplot(2,1,1);
plot(t_data, V_data, 'c', 'LineWidth', 1.4); hold on;
plot(t_data, V_model, 'r--', 'LineWidth', 1.2); grid on;
ylabel('Voltage (V)');
title(sprintf('V1 Electrical Fit vs. Batemo (RMSE = %.1f mV)', rmse_mV));
legend('Batemo Truth', 'V1 Fitted Model', 'Location', 'southwest');

subplot(2,1,2);
plot(t_data, err_mV, 'y', 'LineWidth', 1.1); grid on;
xlabel('Time (s)'); ylabel('Error (mV)');
title('Voltage Residual (V_{model} - V_{Batemo})');

%% Helper Functions
function V_mod = simulate_voltage(x, t_data, y0, I_pos, I_func, ocv_func, p)
    p.R0 = x(1); p.R1 = x(2); p.C1 = x(3);
    ode_opts = odeset('RelTol', 1e-4, 'AbsTol', 1e-6);
    [~, Y] = ode45(@(t, y) v1_cell_ode(t, y, I_func, ocv_func, p), t_data, y0, ode_opts);
    SOC_mod = min(max(Y(:,1), 0), 1);
    V1_mod  = Y(:,2);
    V_mod   = ocv_func(SOC_mod) - I_pos .* p.R0 - V1_mod;
end

function res = calc_residual(x, t_data, y0, I_pos, V_data, I_func, ocv_func, p)
    res = simulate_voltage(x, t_data, y0, I_pos, I_func, ocv_func, p) - V_data;
end

function cost = bounded_cost(x, lb, ub, t_data, y0, I_pos, V_data, I_func, ocv_func, p)
    if any(x < lb) || any(x > ub)
        cost = 1e9;
        return;
    end
    res  = calc_residual(x, t_data, y0, I_pos, V_data, I_func, ocv_func, p);
    cost = sum(res.^2);
end