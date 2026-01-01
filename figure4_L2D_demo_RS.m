% ======================================================================
%  figure4_L2D_demo_RS.m
%
%  Conceptual limb-to-disc (L2D) mapping for S4
%  Written by:
%     Tibor Durgonics, DTU Space
%     Sarah Beeck, DTU Space
%
%  Generates:
%     fig/figure4_L2D_demo_RS.png
%     fig/figure4_L2D_demo_RS.pdf
%     fig/figure4_L2D_demo_RS.fig
%
%  This schematic figure illustrates how geometric effects alone can cause
%  systematic differences between limb-view (RO) and disc (ground) S4
%  scintillation when sampling a common irregularity volume.
%
%  Last updated: 2025-12-07
% ======================================================================

clear; close all; clc;

%% ---------------------------------------------------------------
%  Parameters
%% ---------------------------------------------------------------
E_G   = linspace(5,85,400);   % Ground elevation angle [deg]
S4_L  = 0.40;                 % Reference limb scintillation (schematic)
h_eff = 320;                  % Effective scattering height [km]
E_ref = 40;                   % Elevation where S4^(D) = S4^(L)

%% ---------------------------------------------------------------
%  Geometry factor G(E_G)  (schematic, not physical)
%% ---------------------------------------------------------------

% 1) Slant-path factor (1/sin(E))
G_slant = 1 ./ sind(E_G);

% 2) Simple anisotropy / aspect function
G_aniso = cosd(E_G - E_ref).^2;
G_aniso(G_aniso < 0) = 0;

% Combined unnormalized geometry factor
G_raw = G_slant .* G_aniso;

% Normalize so that G(E_ref) = 1
G_ref = interp1(E_G, G_raw, E_ref, 'linear', 'extrap');
G     = G_raw ./ G_ref;

% Disc scintillation S4 as seen from ground
S4_D = S4_L .* G;

%% ---------------------------------------------------------------
%  Plot (Radio Science formatting)
%% ---------------------------------------------------------------

figure('Color','w','Position',[200 200 1200 700]);
hold on; box on;

% Disc curve
plot(E_G, S4_D, 'b', 'LineWidth', 2);

% Reference limb level
plot(E_G, S4_L * ones(size(E_G)), 'k--', 'LineWidth', 1.4);

% Reference equality point
plot(E_ref, S4_L, 'ro', 'MarkerFaceColor','r', 'MarkerSize', 6);

% Labels and title
xlabel('Ground elevation angle $E_{\mathrm{G}}$ [deg]', ...
       'FontSize', 13, 'Interpreter','latex');
ylabel('$S_{4}$ index (schematic)', ...
       'FontSize', 13, 'Interpreter','latex');

title('Conceptual limb-to-disc (L2D) mapping for $S_{4}$', ...
      'FontSize', 14, 'Interpreter','latex');

% Legend (upper right, RS style)
lg = legend({'Disc $S_{4}^{(D)}(E_{\mathrm{G}})$', ...
             'Reference limb $S_{4}^{(L)}$', ...
             '$E_{\mathrm{ref}}$: $S_{4}^{(D)} = S_{4}^{(L)}$'}, ...
             'Interpreter','latex', 'Location','NorthEast');
set(lg,'FontSize',11,'Box','on','EdgeColor','black','Color',[1 1 1 0.90]);

% Annotation: move it higher so it does not intersect the curves
text(45, 0.45, ...
    sprintf('Effective scattering height  $h_{\\mathrm{eff}} = %d$ km', h_eff), ...
    'FontSize', 12, 'Interpreter','latex', 'Color',[0.3 0 0], ...
    'HorizontalAlignment','left', 'VerticalAlignment','middle');

% Axis formatting
set(gca,'FontSize',11, ...
        'TickLabelInterpreter','latex', ...
        'LineWidth',1.0);

xlim([5 90]);
ylim([0.1 2.0]);

%% ---------------------------------------------------------------
%  Save outputs
%% ---------------------------------------------------------------
if ~exist('fig','dir')
    mkdir('fig');
end

exportgraphics(gcf, 'fig/figure4_L2D_demo_RS.png', 'Resolution', 300);
exportgraphics(gcf, 'fig/figure4_L2D_demo_RS.pdf', 'Resolution', 300);
savefig(gcf,       'fig/figure4_L2D_demo_RS.fig');

fprintf('Saved figure4_L2D_demo_RS in PNG, PDF, and FIG formats.\n');
