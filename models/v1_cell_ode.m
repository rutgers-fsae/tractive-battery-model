function dydt = v1_cell_ode(t, y, I_func, ocv_func, p)
% V1_CELL_ODE  4-state electrical-thermal ODE system for VTC5A cell.
%   States: y = [SOC; V1; T_core; T_surf]
%   Sign convention: I > 0 is discharge, I < 0 is charge.
%   Temperatures T_core and T_surf are in degC.

SOC    = min(max(y(1), 0), 1); % Clamp SOC to [0, 1] for lookup safety
V1     = y(2);
T_core = y(3);
T_surf = y(4);

% Evaluate current (A) and open-circuit voltage (V) at time t
I     = I_func(t);
V_ocv = ocv_func(SOC);

% 1. State of Charge ODE
dSOC_dt = -(p.eta * I) / (3600 * p.Q_nom);

% 2. 1-RC Polarization Voltage ODE
dV1_dt = -V1 / (p.R1 * p.C1) + I / p.C1;

% Terminal voltage & Bernardi heat generation (W)
V_term  = V_ocv - I * p.R0 - V1;
Q_irrev = I * (V_ocv - V_term);                 % Ohmic + polarization
Q_rev   = I * (T_core + 273.15) * p.dOCV_dT;    % Entropic (Kelvin)
Q_gen   = Q_irrev + Q_rev;

% 3. Core Temperature ODE (degC/s)
dTcore_dt = (Q_gen - (T_core - T_surf) / p.R_cond) / p.C_core;

% 4. Surface Temperature ODE (degC/s; p.Q_rej = 0 for adiabatic Batemo fit)
dTsurf_dt = ((T_core - T_surf) / p.R_cond - p.Q_rej) / p.C_surf;

dydt = [dSOC_dt; dV1_dt; dTcore_dt; dTsurf_dt];
end