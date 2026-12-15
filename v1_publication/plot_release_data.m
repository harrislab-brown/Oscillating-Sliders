% plot_release_data.m
% Place this script in the same folder as the release .mat files.

clear; close all; clc;

%% Constants
rho = 997.4;      % water density [kg/m^3]
mu  = 1.002e-3;   % dynamic viscosity [Pa*s]

% file, legend text, spring constant [N/m], marker
sets = {
    'R=16mm_release_data.mat',         'R = 16 mm', 0.0441, 'o';
    'R=16mm_medium_release_data.mat',  'R = 16 mm', 0.0441, 'o';
    'R=16mm_heavy_release_data.mat',   'R = 16 mm', 0.0441, 'o';
    'R=20mm_release_data.mat',         'R = 20 mm', 0.0445, 'o';
    'R=25mm_release_data.mat',         'R = 25 mm', 0.0446, 'o';
    'square_release_data.mat',         'square',    0.0445, 's';
    'ellipse_release_data.mat',        'ellipse',   0.0445, 'd';
};

nSets  = size(sets, 1);

% Color scheme
cMap1 = cool(3);
cMap2 = parula(3);
colors = [
    cMap1(1,:);   % R=16mm  (default mass)
    cMap2(3,:);   % R=16mm  (light)
    cMap2(2,:);   % R=16mm  (heavy)
    cMap1(2,:);   % R=20mm
    cMap1(3,:);   % R=25mm
    cMap1(2,:);   % square
    cMap1(2,:);   % ellipse
];

%% Load data
D = struct([]);
for s = 1:nSets
    D(s).file   = sets{s,1};
    D(s).name   = sets{s,2};
    D(s).k      = sets{s,3};
    D(s).marker = sets{s,4};

    [D(s).f, D(s).BoverA, D(s).phi, D(s).R, D(s).m] = loadReleaseData(D(s).file);

    D(s).omega_n = sqrt(D(s).k/D(s).m);
    D(s).label   = sprintf('%s, m = %.2f g', D(s).name, 1e3*D(s).m);
end

%% Added-mass and damping coefficients
figure('Position', [820 100 700 700]);
axCA = subplot(2,1,1); hold(axCA, 'on'); box(axCA, 'on');
axCD = subplot(2,1,2); hold(axCD, 'on'); box(axCD, 'on');

alphaInvTheory = linspace(0, 0.05, 200);
plot(axCA, alphaInvTheory, alphaInvTheory/sqrt(2), '-k', ...
    'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(axCD, alphaInvTheory, alphaInvTheory/sqrt(2), '-k', ...
    'LineWidth', 1.5, 'HandleVisibility', 'off');

hLeg2 = gobjects(nSets, 1);

for s = 1:nSets
    [alphaInv, CA, CD] = responseCoefficients( ...
        D(s).f, D(s).BoverA, D(s).phi, D(s).k, D(s).m, D(s).R, rho, mu);

    hLeg2(s) = scatter(axCA, alphaInv, CA, 40, ...
        'Marker', D(s).marker, 'MarkerFaceColor', colors(s,:), ...
        'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.65, ...
        'DisplayName', D(s).label);
    scatter(axCD, alphaInv, CD, 40, ...
        'Marker', D(s).marker, 'MarkerFaceColor', colors(s,:), ...
        'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.65);
end

xlabel(axCA, '$\alpha^{-1}$', 'Interpreter', 'latex');
ylabel(axCA, '$C_A$', 'Interpreter', 'latex');
xlim(axCA, [0 0.05]); ylim(axCA, [0 0.08]);
set(axCA, 'FontSize', 13, 'TickLabelInterpreter', 'latex', 'LineWidth', 1.2);
legend(axCA, hLeg2, 'Location', 'northwest', 'FontSize', 9, 'Interpreter', 'none');
text(axCA, 0.0009, 0.015/sqrt(2)-0.003, '$C_A = 1/(\sqrt{2}\,\alpha)$', ...
    'Interpreter', 'latex', 'FontSize', 12);

xlabel(axCD, '$\alpha^{-1}$', 'Interpreter', 'latex');
ylabel(axCD, '$C_D$', 'Interpreter', 'latex');
xlim(axCD, [0 0.05]); ylim(axCD, [0 0.08]);
set(axCD, 'FontSize', 13, 'TickLabelInterpreter', 'latex', 'LineWidth', 1.2);
text(axCD, 0.0009, 0.015/sqrt(2)-0.003, '$C_D = 1/(\sqrt{2}\,\alpha)$', ...
    'Interpreter', 'latex', 'FontSize', 12);

%% Local functions
function [f, BoverA, phi, R, m] = loadReleaseData(matPath)
% Read scalar trial quantities from releaseData.entries.
    S = load(matPath);
    releaseData = S.releaseData;
    entries = releaseData.entries;

    R = releaseData.slider_radius_m;
    m = releaseData.slider_mass_kg;

    f      = [entries.frequency_Hz].';
    BoverA = [entries.B_over_A].';
    phi    = [entries.phi_rad].';

    keep = isfinite(f) & isfinite(BoverA) & isfinite(phi);
    f = f(keep); BoverA = BoverA(keep); phi = phi(keep);

    [f, order] = sort(f);
    BoverA = BoverA(order);
    phi    = phi(order);
end

function [BoverA, phi] = boundaryLayerResponse(f, k, m, R, rho, mu)
    omega   = 2*pi*f;
    omega_n = sqrt(k/m);
    r       = omega/omega_n;
    beta    = omega*R^2/(mu/rho);
    rhoBar  = rho*pi*R^3/m;

    c1 = -1 + 1./r.^2 - rhoBar./sqrt(2*beta);
    c2 = rhoBar./sqrt(2*beta);

    BoverA = 1./(r.^2.*sqrt(c1.^2 + c2.^2));
    phi    = atan2(-c2, c1);
end

function [alphaInv, CA, CD] = responseCoefficients(f, BoverA, phi, k, m, R, rho, mu)
    omega   = 2*pi*f;
    omega_n = sqrt(k/m);
    r       = omega/omega_n;

    alphaInv = 1./sqrt(omega*R^2/(mu/rho));
    rhoBar   = rho*pi*R^3/m;

    c1 = cos(phi)./(BoverA.*r.^2);
    c2 = -sin(phi)./(BoverA.*r.^2);

    CA = (-1 + 1./r.^2 - c1)/rhoBar;
    CD = c2/rhoBar;
end