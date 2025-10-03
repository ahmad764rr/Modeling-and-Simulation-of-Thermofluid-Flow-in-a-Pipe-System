clear; close all;


fig = uifigure('Name','Long-Pipe Interactive Simulator','Position',[100 50 1200 750]);


ctrlPanel = uipanel(fig, ...
    'Title','Input Parameters','Position',[10 10 340 680]);


gl = uigridlayout(ctrlPanel,[14,2]);
gl.RowHeight   = repmat({30},1,14);
gl.ColumnWidth = {'1x','1x'};


paramNames = { ...
    'L (m)',           '500'; ...
    'D (m)',           '0.10'; ...
    'eps (m)',         '1e-5'; ...
    'Q_{vol} (m^3/s)', '0.010'; ...
    'rho (kg/m^3)',    '1000'; ...
    'mu (Pa·s)',       '1e-3'; ...
    'c_p (J/(kg·K))',  '4180'; ...
    'T_{amb} (°C)',    '15'; ...
    'T_{in} (°C)',     '70'; ...
    'P_0 (bar)',       '3'; ...
    'H (m)',           '50'; ...
    'eta_p (-)',       '0.75'; ...
    'h (W/(m^2·K))',   '15'; ...
    'g (m/s^2)',       '9.81' ...
    };

hField = gobjects(14,1);


for i = 1:14

    lbl = uilabel(gl);
    lbl.Text = paramNames{i,1};
    lbl.HorizontalAlignment = 'right';
    fld = uieditfield(gl,'numeric');
    fld.Value = str2double(paramNames{i,2});
    fld.Layout.Row    = i;
    fld.Layout.Column = 2;
    hField(i) = fld;
end

% Axes for Plots
axT  = uiaxes(fig,'Position',[370 380 800 300]);
xlabel(axT,'x (m)');
ylabel(axT,'Temperature (°C)');
title(axT,'Temperature Profile (°C)');

axP  = uiaxes(fig,'Position',[370 40 380 300]);
xlabel(axP,'x (m)');
ylabel(axP,'Gauge Pressure (Pa)');
title(axP,'Pressure Profile (Pa)');

axPw = uiaxes(fig,'Position',[800 40 370 300]);
xlabel(axPw,'Component');
ylabel(axPw,'Power (W)');
title(axPw,'Hydraulic Power (W)');

% Results Table
tbl = uitable(fig,'Position',[370 680 800 180]);
tbl.ColumnName = {'Parameter','Value'};

% Collect handles into a struct for callbacks
handles = struct('hField',{hField}, 'axT',axT, 'axP',axP, 'axPw',axPw, 'tbl',tbl);

% Set each edit field's callback to redraw with updated handles
for i = 1:14
    hField(i).ValueChangedFcn = @(src,evt) redraw(handles);
end

% === NEW: Parameter Sweep Button ===
btnSweep = uibutton(fig,'push',...
    'Text','Parameter Sweep','Position',[10 700 120 25],...
    'ButtonPushedFcn',@(src,evt) parameterSweep(handles));

% === NEW: 3D Pipe Visualizer Button ===
btn3D = uibutton(fig,'push',...
    'Text','Show 3D Pipe','Position',[140 700 120 25],...
    'ButtonPushedFcn',@(src,evt) visualize3DPipe(handles));

% Initial draw
redraw(handles);

%% 2) LOCAL FUNCTION: REDRAW
function redraw(handles)
    % Extract handles
    hField = handles.hField;
    axT    = handles.axT;
    axP    = handles.axP;
    axPw   = handles.axPw;
    tbl    = handles.tbl;

    % -------------- Read input values ----------------
    L       = hField(1).Value;       % m
    D       = hField(2).Value;       % m
    eps     = hField(3).Value;       % m
    Q_vol   = hField(4).Value;       % m^3/s
    rho     = hField(5).Value;       % kg/m^3
    mu      = hField(6).Value;       % Pa·s
    cp      = hField(7).Value;       % J/(kg·K)
    T_amb_C = hField(8).Value;       % °C
    T_in_C  = hField(9).Value;       % °C
    P0_bar  = hField(10).Value;      % bar
    H       = hField(11).Value;      % m
    eta_p   = hField(12).Value;      % (-)
    h_ext   = hField(13).Value;      % W/(m^2·K)
    g       = hField(14).Value;      % m/s^2

    % Convert units
    T_amb = T_amb_C + 273.15;    % [K]
    T_in  = T_in_C  + 273.15;    % [K]
    P0    = P0_bar * 1e5;        % [Pa]
    mdot  = rho * Q_vol;         % [kg/s]
    A     = pi*(D/2)^2;          % [m^2]
    V     = Q_vol / A;           % [m/s]
    if mu == 0
        Re = Inf;
    else
        Re = rho * V * D / mu;    % Reynolds number
    end
    aR    = eps / D;             % Relative roughness
    P_per = pi * D;              % [m]

    % -------------- Friction factor f ----------------
    if Re < 2300
        f = 64 / Re;
        flow_type = 'Laminar';
    else
        colebrook = @(ff) 1/sqrt(ff) + 2*log10(aR/3.7 + 2.51/(Re*sqrt(ff)));
        f = fzero(colebrook, 0.02);
        flow_type = 'Turbulent';
    end

    % -------------- Temperature ODE approach ----------------
    q_fric = f * rho * V^3 / 2;  % W/m, simplified heat due to friction
    odefun = @(x, T) (q_fric - h_ext * P_per * (T - T_amb)) / (mdot * cp);
    [x_ode, T_ode] = ode45(odefun, [0 L], T_in);
    T_ode_C = T_ode - 273.15;  % convert to °C

    % -------------- Plot temperature ----------------
    plot(axT, x_ode, T_ode_C, 'b-', 'LineWidth', 1.5);
    title(axT, sprintf('T_{in} = %.1f°C  →  T_{out} = %.1f°C', T_in_C, T_ode_C(end)));
    xlabel(axT, 'x (m)');
    ylabel(axT, 'Temperature (°C)');
    grid(axT, 'on');

    % -------------- Pressure profile ----------------
    dpdx_f = f * (rho * V^2) / (2 * D);       % [Pa/m]
    dpdx_e = rho * g * (H / L);               % [Pa/m]
    x = linspace(0, L, 500);
    P_tot  = P0 - (dpdx_f + dpdx_e) .* x;     % [Pa]
    P_f    = P0 - dpdx_f .* x;                % friction-only
    P_e    = P0 - dpdx_e .* x;                % elevation-only

    cla(axP); hold(axP,'on');
    plot(axP, x, P_tot, 'r-',  'LineWidth',1.3);
    plot(axP, x, P_f,   'm--', 'LineWidth',1.2);
    plot(axP, x, P_e,   'c-.', 'LineWidth',1.2);
    hold(axP,'off');
    legend(axP,{'P_{total}','P_{fric}','P_{elev}'}, 'Location','northeast','Interpreter','none');
    title(axP, sprintf('P_{0} = %.2f bar  →  P_{out} = %.2f bar', P0_bar, P_tot(end)/1e5));
    xlabel(axP, 'x (m)');
    ylabel(axP, 'Pressure (Pa)');
    grid(axP, 'on');

    % -------------- Hydraulic power (W) ----------------
    DeltaP_f = dpdx_f * L;
    DeltaP_e = rho * g * H;
    DeltaP_t = DeltaP_f + DeltaP_e;
    P_hyd  = DeltaP_t * Q_vol;
    P_fric = DeltaP_f * Q_vol;
    P_elev = DeltaP_e * Q_vol;

    % -------------- Plot hydraulic power bars ----------------
    cla(axPw);
    bar(axPw, [P_fric, P_elev, P_hyd], 0.6);
    axPw.XTickLabel = {'Friction','Elevation','Total'};
    title(axPw, sprintf('W_{hyd} = %.1f W  →  W_{motor} = %.1f W', P_hyd, P_hyd/eta_p));
    ylim(axPw, [0, max(P_hyd, P_elev)*1.2]);
    text(axPw, 1:3, [P_fric, P_elev, P_hyd] + 0.02*P_hyd, compose('%.0f W', [P_fric, P_elev, P_hyd]), 'HorizontalAlignment','center', 'FontSize', 10);
    grid(axPw, 'on');

    % -------------- Update results table ----------------
    tableData = { ...
        'Re',                   Re; ...
        'Flow regime',          flow_type; ...
        'f (friction factor)',  f; ...
        'ΔP_{fric} (Pa)',       DeltaP_f; ...
        'ΔP_{elev} (Pa)',       DeltaP_e; ...
        'ΔP_{tot} (Pa)',        DeltaP_t; ...
        'Q (m^3/s)',            Q_vol; ...
        'V (m/s)',              V; ...
        'W_{hyd} (W)',          P_hyd; ...
        'W_{motor} (W)',        P_hyd/eta_p; ...
        'T_{in} (°C)',          T_in_C; ...
        'T_{out} (°C)',         T_ode_C(end) ...
        };

    tbl.Data       = tableData;
    tbl.ColumnName = {'Parameter','Value'};
    tbl.RowName    = [];

    drawnow;
end


%% NEW FUNCTION: PARAMETER SWEEP (ΔP vs. Q)
function parameterSweep(handles)
    % Read current inputs from UI
    hField = handles.hField;

    L       = hField(1).Value;    % m
    D       = hField(2).Value;    % m
    eps     = hField(3).Value;    % m
    rho     = hField(5).Value;    % kg/m^3
    mu      = hField(6).Value;    % Pa·s
    H       = hField(11).Value;   % m
    g       = hField(14).Value;   % m/s^2

    % Prompt user for sweep range [Qmin, Qmax, Npts]
    answer = inputdlg({'Q_{min} (m^3/s):','Q_{max} (m^3/s):','Num. points:'}, ...
                       'Parameter Sweep', [1 35], {'0.001','0.02','50'});
    if isempty(answer), return; end
    Qmin = str2double(answer{1});
    Qmax = str2double(answer{2});
    Npts = round(str2double(answer{3}));

    Qvals = linspace(Qmin, Qmax, Npts);
    DPtot = zeros(size(Qvals));
    Power = zeros(size(Qvals));

    for i = 1:Npts
        Q = Qvals(i);
        A = pi*(D/2)^2;
        if A == 0
            DPtot(i) = NaN;
            Power(i) = NaN;
            continue;
        end
        V = Q / A;
        Re = rho * V * D / mu;
        if Re < 2300
            f = 64 / Re;
        else
            aR = eps / D;
            colebrook = @(ff) 1/sqrt(ff) + 2*log10(aR/3.7 + 2.51/(Re*sqrt(ff)));
            f = fzero(colebrook, 0.02);
        end
        dpdx_f = f * (rho * V^2) / (2 * D);
        dpdx_e = rho * g * (H / L);
        DeltaP_f = dpdx_f * L;
        DeltaP_e = rho * g * H;
        DP = DeltaP_f + DeltaP_e;
        DPtot(i) = DP;
        Power(i) = DP * Q; % Hydraulic Power in Watts
    end

    % Example pump data
    Hpump = 70 - 0.005 * (Qvals * 1000).^2;   % head in m
    Ppump = rho * g .* Hpump;               % convert to Pa
    PowerPump = Ppump .* Qvals;             % power to achieve Hpump

% === Combined Figure with Subplots ===
fig = figure('Name','System Behavior vs Motor Power','NumberTitle','off');

% ---- Subplot 1: Pressure Curves ----
subplot(2,1,1);
plot(Power, DPtot, 'b-', 'LineWidth', 1.5); hold on;
plot(PowerPump, Ppump, 'r--', 'LineWidth', 1.5);
xlabel('Motor Power (W)');
ylabel('Pressure (Pa)');
title('System vs Pump Pressure');
legend('System ΔP', 'Pump Pressure', 'Location', 'best');
grid on;
hold off;

% ---- Subplot 2: Flow Rate Curve ----
subplot(2,1,2);
plot(Power, Qvals, 'g-.', 'LineWidth', 1.5);
xlabel('Motor Power (W)');
ylabel('Flow Rate Q (m^3/s)');
title('Flow Rate vs Motor Power');
grid on;

end



%% NEW FUNCTION: 3D PIPE VISUALIZATION
function visualize3DPipe(handles)
    % Reads UI inputs and plots a 3D mesh of the pipe, colored by T(x).

    % 1) Extract input values
    hField = handles.hField;
    
    L       = hField(1).Value;    % Pipe length [m]
    D       = hField(2).Value;    % Pipe diameter [m]
    eps     = hField(3).Value;    % Roughness [m]
    Q_vol   = hField(4).Value;    % Volumetric flow [m^3/s]
    rho     = hField(5).Value;    % Density [kg/m^3]
    mu      = hField(6).Value;    % Viscosity [Pa·s]
    cp      = hField(7).Value;    % Heat capacity [J/(kg·K)]
    T_amb_C = hField(8).Value;    % Ambient temp [°C]
    T_in_C  = hField(9).Value;    % Inlet temp [°C]
    H       = hField(11).Value;   % Elevation [m]
    h_ext   = hField(13).Value;   % External h [W/(m^2·K)]
    g       = hField(14).Value;   % Gravity [m/s^2]

    % 2) Convert temps to Kelvin
    T_amb = T_amb_C + 273.15;
    T_in  = T_in_C  + 273.15;

    % 3) Basic sanity checks
    if D <= 0
        uialert(handles.axT,'Diameter must be > 0','Input Error');
        return;
    end
    if Q_vol <= 0
        uialert(handles.axT,'Flow rate must be > 0','Input Error');
        return;
    end

    % 4) Velocity and Reynolds number
    A = pi*(D/2)^2;
    V = Q_vol / A;
    if mu == 0
        Re = Inf;
    else
        Re = rho * V * D / mu;
    end

    % 5) Friction factor (Hagen-Poiseuille for laminar, Colebrook for turbulent)
    if Re < 2300
        f = 64 / Re;
    else
        aR = eps / D;
        colebrook = @(ff) 1/sqrt(ff) + 2*log10(aR/3.7 + 2.51/(Re*sqrt(ff)));
        f = fzero(colebrook, 0.02);
    end

    % 6) Temperature ODE constants
    a = (f * V^2) / (2 * D * cp);             % [K/m]
    b = (h_ext * pi * D) / ((rho * Q_vol) * cp); % [1/m]

    % 7) Generate 1-D temperature profile (200 points along length)
    Nx = 200;
    x = linspace(0, L, Nx);
    T = T_amb + (T_in - T_amb - a/b).*exp(-b * x) + a/b;  % K
    T_C = T - 273.15;  % °C (for coloring)

    % 8) Build cylindrical mesh: theta × x
    Ntheta = 60;
    theta = linspace(0, 2*pi, Ntheta);
    R = D/2;

    % Preallocate coordinate arrays
    Xc = zeros(Ntheta, Nx);
    Yc = zeros(Ntheta, Nx);
    Zc = zeros(Ntheta, Nx);
    Cdata = zeros(Ntheta, Nx);

    for i = 1:Nx
        Xc(:, i) = x(i);             % axial coordinate
        Yc(:, i) = R * cos(theta(:));% y = R cos(theta)
        Zc(:, i) = R * sin(theta(:));% z = R sin(theta)
        Cdata(:, i) = T_C(i);        % color = T(x) in °C
    end

    % 9) Plot the pipe in a new figure
    fig3D = figure('Name','3D Pipe Temperature','NumberTitle','off');
    ax3D = axes(fig3D);

    % Use mesh() so that grid lines show up
    meshHandle = mesh(ax3D, Xc, Yc, Zc, Cdata);
    shading(ax3D, 'interp');           % smooth shading
    colormap(ax3D, 'jet');
    colorbar(ax3D);
    xlabel(ax3D, 'x (m)');
    ylabel(ax3D, 'Y (m)');
    zlabel(ax3D, 'Z (m)');
    title(ax3D, 'Pipe Surface Temperature (°C)');

    % Ensure circular cross‐section isn’t squashed
    axis(ax3D, 'equal');

    % Box on, so you see the edges of the pipe
    box(ax3D, 'on');

    % Set a camera viewpoint that lets you see both axial and radial directions
    view(ax3D, [45 20]);

    % Add a light to create shading
    camlight(ax3D, 'headlight');
    lighting(ax3D, 'gouraud');
end
