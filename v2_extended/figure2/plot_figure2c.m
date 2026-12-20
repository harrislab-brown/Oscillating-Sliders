% Figure 2(c) — trial 1, normalized by the carriage amplitude.
folder = fullfile(fileparts(mfilename('fullpath')),'..','R=20mm','R=20mm_by_frequency');
figure('Color','w','Position',[100 100 700 690])
layout = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
for f = [0.30 0.75 1.30]
    S = load(fullfile(folder,sprintf('%.*fHz.mat',2-(f>=1),f)),'trials');
    d = S.trials(1);
    % Fit the measured drive frequency over 18 steady-state cycles.
    cycles = f*d.t_s;
    keep = cycles >= 16 & cycles < 34;
    t = d.t_s(keep);
    y = d.x_carriage_m(keep);
    M = @(w) [cos(w*t) sin(w*t) ones(size(t))];
    w = fminbnd(@(w) norm(y - M(w)*(M(w)\y)),.98*2*pi*f,1.02*2*pi*f,optimset('TolX',1e-9));
    p = M(w)\y;
    A = hypot(p(1),p(2));
    [s,drive,x] = basset(f);
    nexttile
    scatter(cycles,d.x_slider_m/A,15,[0 .45 .74],'filled','MarkerFaceAlpha',.3)
    hold on
    plot(s,drive,'Color',[.83 .14 .14],'LineWidth',1.5)
    plot(s,x,'k','LineWidth',1.5)
    xlim([0 12]); ylim padded; box on
    title(sprintf('%.2f Hz',f),'FontWeight','normal')
    set(gca,'FontSize',13,'TickLabelInterpreter','latex','LineWidth',1.2)
end
xlabel(layout,'$t/T$','Interpreter','latex')
ylabel(layout,'$x_i/A$','Interpreter','latex')

function [s,drive,x] = basset(f)
% Linear equation in x/A. Use a unit drive and zero initial history.
dt = 2^-9; m = 1.49e-3; alpha = .0445/m;
beta = sqrt(997.4*1.002e-3*pi)*.020^2/m;
s = f*(0:dt:ceil(12/f)); drive = -sin(2*pi*s);
N = numel(s)-1;
x = zeros(1,N+4); v = x; a = x; q = x;
ab = dt*[55 -59 37 -9]/24;  % Four-step Adams-Bashforth for x and v.
kernel = 1./sqrt(dt*(1:N));
w = 2 + 2*mod(0:N-1,2); w(1) = 1;
for j = 1:N-1
    n = j+4; past = n:-1:n-3;
    % Simpson weights times the centered velocity difference and dt/3.
    q(j) = w(j)*(v(n)-v(n-2))/6;
    a(n) = alpha*(drive(j+1)-x(n)) - beta*dot(q(1:j),kernel(j:-1:1));
    x(n+1) = x(n) + dot(ab,v(past));
    v(n+1) = v(n) + dot(ab,a(past));
end
x = x(4:end);
end
