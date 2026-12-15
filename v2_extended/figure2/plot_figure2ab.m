% Figure 2(a,b) — each point is one trial.
folder = fullfile(fileparts(mfilename('fullpath')),'..','R=20mm','tracked_trajectories');
files = dir(fullfile(folder,'*Hz.mat'));
assert(~isempty(files),'No frequency files found in %s.',folder)
byFrequency = cell(numel(files),1);
for k = 1:numel(files)
    S = load(fullfile(files(k).folder,files(k).name),'trials');
    byFrequency{k} = S.trials;
end
% Each row is one frequency. Each column is one trial.
trials = vertcat(byFrequency{:});
freq = zeros(1,numel(trials));
data = zeros(2,numel(trials));
for j = 1:numel(trials)
    d = trials(j);
    f = d.frequency_Hz;
    freq(j) = f;
    % Fit the measured drive frequency over 18 steady-state cycles.
    cycles = f*d.t_s;
    keep = cycles >= 16 & cycles < 34;
    t = d.t_s(keep);
    y = d.x_carriage_m(keep);
    M = @(w) [cos(w*t) sin(w*t) ones(size(t))];
    w = fminbnd(@(w) norm(y - M(w)*(M(w)\y)),.98*2*pi*f,1.02*2*pi*f,optimset('TolX',1e-9));
    p = M(w)\[y d.x_slider_m(keep)];
    z = p(1,:) - 1i*p(2,:);
    response = z(2)/z(1);
    data(:,j) = [abs(response); -angle(response)];
end

m = 1.49e-3; k = 0.0445; R = 0.020; rho = 997.4; mu = 1.002e-3;
wn = sqrt(k/m); w = 2*pi*linspace(.2,2.3,1000);
H = k./(k - m*w.^2 + (1i-1)*pi*R^2*sqrt(rho*mu/2)*w.^1.5);
theory = [abs(H); -angle(H)];

colors = cool(3);
figure('Color','w','Position',[100 100 700 700])
tiledlayout(2,1,'TileSpacing','compact','Padding','compact')
for i = 1:2
    nexttile
    plot(w/wn,theory(i,:),'k','LineWidth',1.5)
    hold on
    scatter(2*pi*freq/wn,data(i,:),40,colors(2,:),'filled', ...
        'MarkerFaceAlpha',.65,'MarkerEdgeColor','k')
    xlim([.2 2.6]); box on
    set(gca,'FontSize',13,'TickLabelInterpreter','latex','LineWidth',1.2)
    if i == 1
        ylabel('$B/A$','Interpreter','latex'); ylim([0 5.5]); xticklabels({})
    else
        ylabel('$\phi$','Interpreter','latex'); ylim([0 pi]); yticks(0:pi/4:pi)
        yticklabels({'0','$\pi/4$','$\pi/2$','$3\pi/4$','$\pi$'})
        xlabel('$\omega/\omega_n$','Interpreter','latex')
    end
end
