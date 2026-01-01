% =====================================================================
%  figure3_faraday_scintillation_final_RS.m
%
%  Synthetic Faraday-rotation scintillation experiment (Figure 3)
%  for Radio Science manuscript submission.
%
%  Written by:
%      Tibor Durgonics and Sarah Beeck
%      DTU Space – Technical University of Denmark
%
%  This script generates manuscript-ready outputs saved in:
%      fig/figure3_faraday_scintillation_final_RS.png  (300 dpi)
%      fig/figure3_faraday_scintillation_final_RS.pdf  (vector)
%      fig/figure3_faraday_scintillation_final_RS.fig  (MATLAB figure)
%
%  Last updated: 2025-12-07
% =====================================================================

clear; close all; clc;
rng(1);  % Fix random seed for reproducibility (Radio Science figure)


%% ==============================================================
%  CONSTANTS AND SETUP
%% ==============================================================

% GNSS L-band frequencies
f_L1 = 1.57542e9;
f_L2 = 1.22760e9;
f_L5 = 1.17645e9;
f     = [f_L1, f_L2, f_L5];
nf    = numel(f);

% Physical constants
K = 2.3648e4;        % Faraday constant
Bpar_true = 50e-6;   % true LOS magnetic field [T] = 50 µT

% Time axis
dt = 1.0;            % 1 Hz sampling
t  = 0:dt:600;       % 10 minutes
nt = numel(t);

% Plot colors (consistent L1–L2–L5)
cmap = lines(3);

%% ==============================================================
%  SYNTHETIC TEC(t): multi-scale density fluctuations
%% ==============================================================

TEC0 = 30e16;         % baseline TEC [electrons/m^2]

% 1D spectrum for synthetic irregularities (Kolmogorov-like)
dk    = 1/(nt * dt);
k     = (-nt/2:nt/2-1) * dk;
PhiNe = abs(k).^(-11/3);
PhiNe(k == 0) = 0;
phi_rand = 2*pi*rand(size(k));

fluct_raw = real(ifft(ifftshift(sqrt(PhiNe).*exp(1j*phi_rand))));
fluct_raw = detrend(fluct_raw);
fluct_raw = fluct_raw ./ std(fluct_raw);

% Multi-scale modulation
fluct_slow  = 0.2 * sin(2*pi*t/600);
fluct_med   = 0.1 * sin(2*pi*t/90);
fluct_fast  = 0.05 * randn(size(t));

fluct_multi = 0.3*fluct_raw + fluct_slow + fluct_med + fluct_fast;

TEC_true = TEC0 .* (1 + 0.10 * fluct_multi);

% Add measurement noise
TEC_obs  = TEC_true .* (1 + 0.01 * randn(size(TEC_true)));  % 1% noise

%% ==============================================================
%  FARADAY ROTATION ψ(f,t)
%% ==============================================================

psi_true = zeros(nf, nt);
for i = 1:nf
    psi_true(i,:) = (K / f(i)^2) .* TEC_true .* Bpar_true;
end

% No additional noise: ψ reflects TEC fluctuations
psi_meas = psi_true;

%% ==============================================================
%  VARIANCE AND NORMALIZATION
%% ==============================================================

win_sec  = 30;                      % 30-second sliding window
win_samp = round(win_sec / dt);

varpsi = zeros(nf, nt);
for i = 1:nf
    varpsi(i,:) = movvar(psi_meas(i,:), win_samp, 0, 2, 'omitnan');
end

% Frequency-normalized quantity Var[ψ] f^4
varpsi_f4 = varpsi .* (f(:).^4);

%% ==============================================================
%  B_parallel RETRIEVAL (L1)
%% ==============================================================

idxL1  = 1;
psi_L1 = psi_meas(idxL1,:);
TEC_L1 = TEC_obs;

Bpar_est      = (f_L1^2 / K) .* (psi_L1 ./ TEC_L1);
Bpar_est_mean = movmean(Bpar_est, 60, 2);   % 60-s running mean

% Convert to microtesla for plotting
Bpar_true_uT     = Bpar_true * 1e6 * ones(size(t));
Bpar_est_uT      = Bpar_est      * 1e6;
Bpar_est_mean_uT = Bpar_est_mean * 1e6;

%% ==============================================================
%  PLOTTING (Radio Science style)
%% ==============================================================

figure('Color','w','Position',[100 100 1400 900]);

% ---------- (a) Faraday angle ψ(t) ----------
subplot(2,2,1);
hold on; box on; grid on;
plot(t, rad2deg(psi_meas(1,:)), 'Color', cmap(1,:), 'LineWidth', 1.2);
plot(t, rad2deg(psi_meas(2,:)), 'Color', cmap(2,:), 'LineWidth', 1.2);
plot(t, rad2deg(psi_meas(3,:)), 'Color', cmap(3,:), 'LineWidth', 1.2);
hold off;

xlabel('Time [s]', 'FontSize', 12, 'Interpreter','latex');
ylabel('$\psi$ [deg]', 'FontSize', 12, 'Interpreter','latex');
title('Synthetic Faraday rotation $\psi(t)$', ...
      'FontSize', 13, 'Interpreter','latex');

leg = legend({'L1','L2','L5'}, 'Location','best', 'Interpreter','latex');
set(leg,'FontSize',10,'Box','on','EdgeColor','black','Color',[1 1 1 0.90]);

set(gca,'FontSize',11, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',1.0);

% ---------- (b) Var[ψ] ----------
subplot(2,2,2);
hold on; box on; grid on;
plot(t, varpsi(1,:), 'Color', cmap(1,:), 'LineWidth', 1.2);
plot(t, varpsi(2,:), 'Color', cmap(2,:), 'LineWidth', 1.2);
plot(t, varpsi(3,:), 'Color', cmap(3,:), 'LineWidth', 1.2);
hold off;

xlabel('Window center time [s]', 'FontSize', 12, 'Interpreter','latex');
ylabel('Var[$\psi$] [rad$^2$]', 'FontSize', 12, 'Interpreter','latex');
title('Variance of $\psi$ (per band)', ...
      'FontSize', 13, 'Interpreter','latex');

leg = legend({'L1','L2','L5'}, 'Location','best', 'Interpreter','latex');
set(leg,'FontSize',10,'Box','on','EdgeColor','black','Color',[1 1 1 0.90]);

set(gca,'FontSize',11, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',1.0);

% ---------- (c) Var[ψ] f^4 collapse ----------
subplot(2,2,3);
hold on; box on; grid on;
plot(t, varpsi_f4(1,:), 'Color', cmap(1,:), 'LineWidth', 1.2);
plot(t, varpsi_f4(2,:), 'Color', cmap(2,:), 'LineWidth', 1.2);
plot(t, varpsi_f4(3,:), 'Color', cmap(3,:), 'LineWidth', 1.2);
hold off;

xlabel('Window center time [s]', 'FontSize', 12, 'Interpreter','latex');
ylabel('Var[$\psi$] $f^4$ [rad$^2$ Hz$^4$]', ...
       'FontSize', 12, 'Interpreter','latex');
title('Collapse of Var[$\psi$] $f^{4}$ across L1/L2/L5', ...
      'FontSize', 13, 'Interpreter','latex');

leg = legend({'L1','L2','L5'}, 'Location','best', 'Interpreter','latex');
set(leg,'FontSize',10,'Box','on','EdgeColor','black','Color',[1 1 1 0.90]);

set(gca,'FontSize',11, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',1.0);

% ---------- (d) B_parallel retrieval ----------
subplot(2,2,4);
hold on; box on; grid on;
plot(t, Bpar_est_uT,      '-', 'Color',[0.3 0.3 0.8], 'LineWidth',0.8);
plot(t, Bpar_true_uT,     'r--',                      'LineWidth',1.5);
plot(t, Bpar_est_mean_uT, 'g-',                      'LineWidth',1.8);
hold off;

xlabel('Time [s]', 'FontSize', 12, 'Interpreter','latex');
ylabel('$B_{\parallel}$ [$\mu$T]', 'FontSize', 12, 'Interpreter','latex');
title('Retrieved vs.\ true $B_{\parallel}$ from $\psi$ + TEC (L1)', ...
      'FontSize', 13, 'Interpreter','latex');

leg = legend({'Instantaneous retrieval', ...
              'True $B_{\parallel}$', ...
              '1-min running mean'}, ...
              'Interpreter','latex','Location','best');
set(leg,'FontSize',10,'Box','on','EdgeColor','black','Color',[1 1 1 0.90]);

set(gca,'FontSize',11, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',1.0);

%% ==============================================================
%  EXPORT MANUSCRIPT-READY FIGURES INTO fig/
%% ==============================================================

if ~exist('fig','dir')
    mkdir fig;
end

out_png = 'fig/figure3_faraday_scintillation_final_RS.png';
out_pdf = 'fig/figure3_faraday_scintillation_final_RS.pdf';
out_fig = 'fig/figure3_faraday_scintillation_final_RS.fig';

exportgraphics(gcf, out_png, 'Resolution', 300);
exportgraphics(gcf, out_pdf, 'ContentType','vector');
savefig(gcf, out_fig);

fprintf('Saved manuscript-ready Figure 3 to:\n  %s\n  %s\n  %s\n', ...
        out_png, out_pdf, out_fig);
