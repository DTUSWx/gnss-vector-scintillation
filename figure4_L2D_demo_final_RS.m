% ======================================================================
%  figure4_L2D_demo_RS.m
%
%  Conceptual limb-to-disc (L2D) mapping for S4
%  for the Radio Science manuscript:
%  "A Unified Vector Electromagnetic Framework for Ionospheric
%   Scintillation and Polarization Effects in GNSS"
%
%  Written by:
%     Tibor Durgonics, DTU Space
%     Sarah Beeck, DTU Space
%     DTU Space – Technical University of Denmark, 2025
%
%  PURPOSE OF THIS SCRIPT
%  ----------------------
%  This script generates a deliberately schematic figure illustrating how
%  geometric viewing differences alone can produce different apparent
%  scintillation strengths in limb-view and disc-view observations, even
%  when both sample a common underlying irregularity volume.
%
%  IMPORTANT SCOPE NOTE
%  --------------------
%  This is NOT a quantitative forward model of weak-scatter scintillation,
%  and it is NOT intended as an event-specific predictive implementation of
%  the manuscript's L2D proportionality. Instead, it visualizes the role of:
%
%      - slant-path geometry,
%      - anisotropy / aspect dependence,
%      - a prescribed effective scattering height,
%      - a reference limb scintillation level.
%
%  OUTPUT FILES
%  ------------
%      fig/figure4_L2D_demo_RS.png
%      fig/figure4_L2D_demo_RS.pdf
%      fig/figure4_L2D_demo_RS.fig
%
%  Last updated: 2026-04-12
% ======================================================================

clear; close all; clc;


%% ----------------------------------------------------------------------
%  1. USER-DEFINED SCHEMATIC PARAMETERS
% -----------------------------------------------------------------------

% Ground-view elevation angle [deg]
E_G = linspace(5, 85, 400);

% Reference limb scintillation level (schematic)
S4_L = 0.40;

% Effective scattering height [km]
% Included for annotation and conceptual interpretation.
h_eff = 320;

% Reference ground elevation [deg]
% Chosen so that the disc-view curve is normalized to equal the limb-view
% scintillation at this elevation.
E_ref = 40;


%% ----------------------------------------------------------------------
%  2. CONSTRUCT A PURELY SCHEMATIC GEOMETRY FACTOR G(E_G)
% -----------------------------------------------------------------------

% (a) Slant-path amplification factor
% Stronger apparent path length at low elevation.
G_slant = 1 ./ sind(E_G);

% (b) Simple anisotropy / aspect factor
% This is only a conceptual stand-in for the type of projection dependence
% discussed in the manuscript. It is not a calibrated physical model.
G_aniso = cosd(E_G - E_ref).^2;
G_aniso(G_aniso < 0) = 0;

% Combined raw factor
G_raw = G_slant .* G_aniso;

% Normalize so that the disc-view level equals the limb reference at E_ref
G_ref = interp1(E_G, G_raw, E_ref, 'linear', 'extrap');
G     = G_raw ./ G_ref;

% Disc-view scintillation curve
S4_D = S4_L .* G;


%% ----------------------------------------------------------------------
%  3. PLOT
% -----------------------------------------------------------------------

figure('Color','w','Position',[200 200 1200 700]);
hold on; box on; grid on;

% Disc-view schematic curve
plot(E_G, S4_D, 'b', 'LineWidth', 2);

% Constant limb reference
plot(E_G, S4_L * ones(size(E_G)), 'k--', 'LineWidth', 1.4);

% Equality point
plot(E_ref, S4_L, 'ro', 'MarkerFaceColor','r', 'MarkerSize', 6);

xlabel('Ground elevation angle $E_{\mathrm{G}}$ [deg]', ...
       'FontSize', 13, 'Interpreter','latex');
ylabel('$S_{4}$ index (schematic)', ...
       'FontSize', 13, 'Interpreter','latex');

title('Conceptual limb-to-disc (L2D) mapping for $S_{4}$', ...
      'FontSize', 14, 'Interpreter','latex');

lg = legend({'Disc $S_{4}^{(D)}(E_{\mathrm{G}})$', ...
             'Reference limb $S_{4}^{(L)}$', ...
             '$E_{\mathrm{ref}}$: $S_{4}^{(D)} = S_{4}^{(L)}$'}, ...
             'Interpreter','latex', 'Location','NorthEast');
set(lg,'FontSize',11,'Box','on','EdgeColor','black','Color',[1 1 1 0.90]);

% Annotation
text(45, 0.45, ...
    sprintf('Effective scattering height  $h_{\\mathrm{eff}} = %d$ km', h_eff), ...
    'FontSize', 12, 'Interpreter','latex', 'Color',[0.3 0 0], ...
    'HorizontalAlignment','left', 'VerticalAlignment','middle');

set(gca,'FontSize',11, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',1.0);

xlim([5 90]);
ylim([0.1 2.0]);


%% ----------------------------------------------------------------------
%  4. EXPORT
% -----------------------------------------------------------------------

if ~exist('fig','dir')
    mkdir('fig');
end

exportgraphics(gcf, 'fig/figure4_L2D_demo_RS.png', 'Resolution', 300);
exportgraphics(gcf, 'fig/figure4_L2D_demo_RS.pdf', 'ContentType','vector');
savefig(gcf,       'fig/figure4_L2D_demo_RS.fig');

fprintf('Saved figure4_L2D_demo_RS in PNG, PDF, and FIG formats.\n');