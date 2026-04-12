% =====================================================================
%  figure3_faraday_scintillation_final_RS.m
%
%  Synthetic Faraday-rotation scintillation experiment (Figure 3)
%  for the Radio Science manuscript:
%  "A Unified Vector Electromagnetic Framework for Ionospheric
%   Scintillation and Polarization Effects in GNSS"
%
%  Written by:
%      Tibor Durgonics and Sarah Beeck
%      DTU Space – Technical University of Denmark, 2025
%
%  PURPOSE OF THIS SCRIPT
%  ----------------------
%  This script generates a controlled synthetic example illustrating:
%
%    (1) frequency-dependent Faraday rotation psi(t) at GNSS L-band,
%    (2) detrended Faraday-rotation fluctuations psi_d(t),
%    (3) the expected weak-scatter scaling Var[psi_d] ~ f^(-4),
%    (4) recovery of the electron-density-weighted LOS magnetic field
%        <B_parallel>_Ne from psi / TEC.
%
%  IMPORTANT SCOPE NOTE
%  --------------------
%  This is a diagnostic and illustrative synthetic experiment, not a
%  full wave-optics or end-to-end forward model of GNSS scintillation.
%  The goal is to demonstrate the physical scaling relations discussed
%  in the manuscript under controlled conditions.
%
%  In particular:
%    - psi(t) is generated directly from synthetic TEC(t) and a prescribed
%      true LOS magnetic field B_parallel,true.
%    - the scintillation-like quantity is represented through detrended
%      Faraday rotation psi_d(t) = psi(t) - psi_hat(t),
%      where psi_hat(t) is a slow background estimate.
%    - the magnetometric retrieval uses the non-detrended psi(t), because
%      large-scale Faraday rotation carries the magnetometric information,
%      whereas psi_d(t) is used for the polarization-scintillation
%      diagnostic.
%
%  OUTPUT FILES
%  ------------
%      fig/figure3_faraday_scintillation_final_RS.png  (300 dpi)
%      fig/figure3_faraday_scintillation_final_RS.pdf  (vector)
%      fig/figure3_faraday_scintillation_final_RS.fig  (MATLAB figure)
%
%  Last updated: 2026-04-12
% =====================================================================

clear; close all; clc;
rng(1);   % Fixed seed for exact reproducibility


%% =====================================================================
%  1. CONSTANTS, FREQUENCIES, AND BASIC SETUP
% ======================================================================

% GNSS L-band carrier frequencies [Hz]
f_L1 = 1.57542e9;
f_L2 = 1.22760e9;
f_L5 = 1.17645e9;
f     = [f_L1, f_L2, f_L5];
nf    = numel(f);

% Faraday rotation constant K [SI-compatible scaling used in manuscript]
% The script follows the same constant convention as the manuscript.
K = 2.3648e4;

% Prescribed true electron-density-weighted LOS magnetic field [T]
% Here kept constant to isolate the TEC-driven Faraday fluctuations.
Bpar_true = 50e-6;   % 50 microtesla

% Time axis
dt = 1.0;            % sampling interval [s]
t  = 0:dt:600;       % 10 minutes
nt = numel(t);

% Plot colors for L1/L2/L5
cmap = lines(3);


%% =====================================================================
%  2. SYNTHETIC TEC(t): MULTI-SCALE ELECTRON-DENSITY VARIABILITY
% ======================================================================

% Baseline TEC [electrons/m^2]
TEC0 = 30e16;   % 30 TECU

% Construct a 1D synthetic fluctuation field with a Kolmogorov-like slope.
% This is not a full physical 3D plasma model; it is a convenient way to
% impose broadband, scale-dependent variability.
dk    = 1 / (nt * dt);
k     = (-nt/2:nt/2-1) * dk;

PhiNe = abs(k).^(-11/3);
PhiNe(k == 0) = 0;   % avoid singularity at k = 0

phi_rand = 2*pi*rand(size(k));

fluct_raw = real(ifft(ifftshift(sqrt(PhiNe) .* exp(1j * phi_rand))));
fluct_raw = detrend(fluct_raw);
fluct_raw = fluct_raw ./ std(fluct_raw);

% Add simple deterministic multi-scale components to make the time series
% visually interpretable and to ensure that both slow and faster structure
% are present.
fluct_slow = 0.20 * sin(2*pi*t/600);   % very slow component
fluct_med  = 0.10 * sin(2*pi*t/90);    % intermediate component
fluct_fast = 0.05 * randn(size(t));    % small fast noise-like term

% Combined fluctuation
fluct_multi = 0.30 * fluct_raw + fluct_slow + fluct_med + fluct_fast;

% True TEC time series
TEC_true = TEC0 .* (1 + 0.10 * fluct_multi);

% Add modest measurement noise to the observed TEC used in the magnetic
% retrieval panel. This keeps the retrieval realistic enough to show small
% deviations from the imposed truth, without turning the figure into a
% full measurement-noise study.
TEC_obs = TEC_true .* (1 + 0.01 * randn(size(TEC_true)));   % 1% noise


%% =====================================================================
%  3. FARADAY ROTATION psi(f,t)
% ======================================================================

% Generate synthetic true Faraday rotation directly from TEC_true and the
% prescribed constant LOS magnetic field.
%
%     psi(f,t) = (K / f^2) * TEC_true(t) * Bpar_true
%
% This enforces the expected f^(-2) scaling exactly in the synthetic setup.
psi_true = zeros(nf, nt);
for i = 1:nf
    psi_true(i,:) = (K / f(i)^2) .* TEC_true .* Bpar_true;
end

% Optional receiver/polarimetric noise term for psi.
% Set to zero here so that the scaling behavior remains transparent.
psi_noise_std = 0.0;   % [rad]
psi_meas = psi_true + psi_noise_std * randn(size(psi_true));


%% =====================================================================
%  4. BACKGROUND / DRENTRENDING DECOMPOSITION
% ======================================================================

% In the manuscript, polarization scintillation is defined from detrended
% Faraday rotation:
%
%     psi_d(t) = psi(t) - psi_hat(t)
%
% where psi_hat(t) is a slow background estimate.
%
% Here we construct psi_hat with a moving-average low-pass estimate.
% The precise window is illustrative; it separates the slowly varying
% magnetometric component from the faster scintillation-like fluctuations.
trend_sec  = 120;                          % 120-s slow background window
trend_samp = max(3, round(trend_sec / dt));

psi_hat = zeros(size(psi_meas));
psi_d   = zeros(size(psi_meas));

for i = 1:nf
    psi_hat(i,:) = movmean(psi_meas(i,:), trend_samp, 2, 'omitnan');
    psi_d(i,:)   = psi_meas(i,:) - psi_hat(i,:);
end


%% =====================================================================
%  5. SLIDING-WINDOW VARIANCE OF DETRENDED FARADAY ROTATION
% ======================================================================

% This panel now corresponds directly to the manuscript definition of
% polarization scintillation based on detrended Faraday-rotation
% fluctuations.
win_sec  = 30;                          % 30-s sliding variance window
win_samp = max(3, round(win_sec / dt));

varpsi_d = zeros(nf, nt);
for i = 1:nf
    varpsi_d(i,:) = movvar(psi_d(i,:), win_samp, 0, 2, 'omitnan');
end

% Frequency-normalized diagnostic:
%
%   Var[psi_d] * f^4
%
% which should collapse approximately across bands under the assumed
% weak-scatter scaling.
varpsi_d_f4 = varpsi_d .* (f(:).^4);


%% =====================================================================
%  6. MAGNETOMETRIC RETRIEVAL FROM NON-DETRENTED psi AND TEC
% ======================================================================

% The magnetometric quantity is recovered from the non-detrended Faraday
% observable, not from psi_d.
%
% We use L1 here for illustration, but any band can be used in principle.
idxL1  = 1;
psi_L1 = psi_meas(idxL1,:);
TEC_L1 = TEC_obs;

Bpar_est      = (f_L1^2 / K) .* (psi_L1 ./ TEC_L1);
Bpar_est_mean = movmean(Bpar_est, 60, 2);    % 60-s running mean

% Convert to microtesla for plotting
Bpar_true_uT     = Bpar_true * 1e6 * ones(size(t));
Bpar_est_uT      = Bpar_est      * 1e6;
Bpar_est_mean_uT = Bpar_est_mean * 1e6;


%% =====================================================================
%  7. PLOTTING (MANUSCRIPT STYLE)
% ======================================================================

figure('Color','w','Position',[100 100 1400 900]);

% ----------------------------------------------------------------------
% (a) Raw Faraday rotation psi(t)
% ----------------------------------------------------------------------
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

% ----------------------------------------------------------------------
% (b) Variance of detrended Faraday rotation Var[psi_d]
% ----------------------------------------------------------------------
subplot(2,2,2);
hold on; box on; grid on;
plot(t, varpsi_d(1,:), 'Color', cmap(1,:), 'LineWidth', 1.2);
plot(t, varpsi_d(2,:), 'Color', cmap(2,:), 'LineWidth', 1.2);
plot(t, varpsi_d(3,:), 'Color', cmap(3,:), 'LineWidth', 1.2);
hold off;

xlabel('Window center time [s]', 'FontSize', 12, 'Interpreter','latex');
ylabel('Var[$\psi_d$] [rad$^2$]', 'FontSize', 12, 'Interpreter','latex');
title('Variance of detrended Faraday rotation', ...
      'FontSize', 13, 'Interpreter','latex');

leg = legend({'L1','L2','L5'}, 'Location','best', 'Interpreter','latex');
set(leg,'FontSize',10,'Box','on','EdgeColor','black','Color',[1 1 1 0.90]);

set(gca,'FontSize',11, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',1.0);

% ----------------------------------------------------------------------
% (c) Cross-frequency collapse of Var[psi_d] f^4
% ----------------------------------------------------------------------
subplot(2,2,3);
hold on; box on; grid on;
plot(t, varpsi_d_f4(1,:), 'Color', cmap(1,:), 'LineWidth', 1.2);
plot(t, varpsi_d_f4(2,:), 'Color', cmap(2,:), 'LineWidth', 1.2);
plot(t, varpsi_d_f4(3,:), 'Color', cmap(3,:), 'LineWidth', 1.2);
hold off;

xlabel('Window center time [s]', 'FontSize', 12, 'Interpreter','latex');
ylabel('Var[$\psi_d$] $f^4$ [rad$^2$ Hz$^4$]', ...
       'FontSize', 12, 'Interpreter','latex');
title('Collapse of Var[$\psi_d$] $f^{4}$ across L1/L2/L5', ...
      'FontSize', 13, 'Interpreter','latex');

leg = legend({'L1','L2','L5'}, 'Location','best', 'Interpreter','latex');
set(leg,'FontSize',10,'Box','on','EdgeColor','black','Color',[1 1 1 0.90]);

set(gca,'FontSize',11, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',1.0);

% ----------------------------------------------------------------------
% (d) Retrieval of <B_parallel>_Ne from raw psi + TEC
% ----------------------------------------------------------------------
subplot(2,2,4);
hold on; box on; grid on;
plot(t, Bpar_est_uT,      '-',  'Color',[0.3 0.3 0.8], 'LineWidth',0.8);
plot(t, Bpar_true_uT,     'r--',                        'LineWidth',1.5);
plot(t, Bpar_est_mean_uT, 'g-',                         'LineWidth',1.8);
hold off;

xlabel('Time [s]', 'FontSize', 12, 'Interpreter','latex');
ylabel('$\langle B_{\parallel}\rangle_{N_e}$ [$\mu$T]', ...
       'FontSize', 12, 'Interpreter','latex');
title('Retrieved vs.\ true $\langle B_{\parallel}\rangle_{N_e}$ from $\psi$ + TEC (L1)', ...
      'FontSize', 13, 'Interpreter','latex');

leg = legend({'Instantaneous retrieval', ...
              'True imposed value', ...
              '1-min running mean'}, ...
              'Interpreter','latex','Location','best');
set(leg,'FontSize',10,'Box','on','EdgeColor','black','Color',[1 1 1 0.90]);

set(gca,'FontSize',11, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',1.0);


%% =====================================================================
%  8. EXPORT MANUSCRIPT-READY FILES
% ======================================================================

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