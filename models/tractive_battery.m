function [TB_SOC, DC_Voltage, TB_Temp] = tractive_battery(DC_Current_in, TB_SOC_in, TB_Temp_in, SOH)
% TRACTIVE_BATTERY V1 pack model (90s8p Murata VTC5A) for Simulink.
%   Inputs:
%     DC_Current_in : Pack current (A), positive = discharge, negative = regen
%     TB_SOC_in     : Pack State of Charge (0 to 1)
%     TB_Temp_in    : Pack temperature (degC)
%     SOH           : State of Health (0 to 1, e.g. 1.0 = fresh cell)
%   Outputs:
%     TB_SOC        : Updated SOC (0 to 1)
%     DC_Voltage    : Pack terminal voltage (V)
%     TB_Temp       : Updated temperature (degC)

    %% 1. Parameters & Persistent State
    dt    = 0.01;     % match Simulink fixed-step / block sample time
    N_s   = 90;       % Cells in series
    N_p   = 8;        % Cells in parallel

    % Fitted V1 single-cell parameters (Batemo fresh VTC5A)
    % Parameters will be adjusted
    Q_nom   = 2.50;   % [Ah] Nominal cell capacity
    eta     = 1.0;    % [-]  Coulombic efficiency
    R0      = 0.0098; % [Ohm] Ohmic internal resistance
    R1      = 0.0150; % [Ohm] RC polarization resistance
    C1      = 1993.2; % [F]   RC polarization capacitance
    C_total = 36.35;  % [J/K] Lumped thermal mass (C_core 29.08 + C_surf 7.27)

    % Remember RC polarization voltage V1 between timesteps
    persistent V1
    if isempty(V1)
        V1 = 0;
    end

    %% 2. Pack-to-Cell Current Scaling
    I_cell = DC_Current_in / N_p;

    %% 3. OCV Lookup Table (replace ocv_bp with your exact vector from ocv_lut.mat)
    soc_clamped = min(max(TB_SOC_in, 0), 1);

    soc_bp = 0:0.1:1;
    ocv_bp = [2.75, 3.22, 3.44, 3.52, 3.64, 3.73, 3.80, 3.90, 3.98, 4.08, 4.20];

    V_ocv = interp1(soc_bp, ocv_bp, soc_clamped, 'linear');

    %% 4. Electrical Update (Euler Step)
    Q_eff   = Q_nom * max(SOH, 0.01);
    dSOC_dt = -(eta * I_cell) / (3600 * Q_eff);
    TB_SOC  = min(max(soc_clamped + dSOC_dt * dt, 0), 1);

    dV1_dt  = -V1 / (R1 * C1) + I_cell / C1;
    V1      = V1 + dV1_dt * dt;

    V_cell     = V_ocv - I_cell * R0 - V1;
    DC_Voltage = V_cell * N_s;

    %% 5. Thermal Update (Euler Step)
    Q_gen   = I_cell * (V_ocv - V_cell);
    Q_rej   = heat_removal(TB_Temp_in);
    dT_dt   = (Q_gen - Q_rej) / C_total;
    TB_Temp = TB_Temp_in + dT_dt * dt;
end

function Q_rej = heat_removal(TB_Temp)
% HEAT_REMOVAL  Placeholder for cooling equation (return Watts rejected PER CELL).
%   Note: If computing total pack cooling (W), divide by 720 (90*8) before returning.
    Q_rej = 0; 
end