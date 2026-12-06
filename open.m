%% Gömböc_wave


clear; close all; clc;

%% ===================== User-adjustable typography ======================
FontName = 'Times New Roman';
FS = 20;          % Adjustable font size
LW = 1.8;         % Line width
MS = 8;           % Marker size

set(groot,'defaultAxesFontName',FontName);
set(groot,'defaultTextFontName',FontName);
set(groot,'defaultAxesFontSize',FS);
set(groot,'defaultTextFontSize',FS);
set(groot,'defaultLineLineWidth',LW);

set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

%% ===================== Parameters: Gömböc morphology (analytic) =========
c = 0.275;
d = 5e-5;

Nth = 140;
Nph = 120;
theta = linspace(0,2*pi,Nth);
phi   = linspace(-pi/2,pi/2,Nph);
[TH,PH] = meshgrid(theta,phi);

ux = cos(PH).*cos(TH);
uy = cos(PH).*sin(TH);
uz = sin(PH);

DeltaR = deltaR_domokos_varkonyi(TH,PH,c);
r = 1 + d*DeltaR;

PX = r .* ux;
PY = r .* uy;
PZ = r .* uz;

P = [PX(:)'; PY(:)'; PZ(:)'];
Npts = size(P,2); %#ok<NASGU>

rad_mean = mean(r(:));
rad_min  = min(r(:));
rad_max  = max(r(:));

%% ===================== Read STL Gömböc ==
stlFile = 'gomboc.stl';
if ~exist(stlFile,'file')
    error('File not found: %s. Place gomboc.stl in the current folder.', stlFile);
end

[Fstl, Vstl] = read_stl_any(stlFile);

Vstl = Vstl - mean(Vstl,1);
rV = sqrt(sum(Vstl.^2,2));
s = max(rV);
if s <= 0
    error('STL normalization failed: degenerate vertex set.');
end
Vstl = Vstl ./ s;

maxVertsForSupport = 35000;
if size(Vstl,1) > maxVertsForSupport
    idx = round(linspace(1,size(Vstl,1),maxVertsForSupport));
    Vsup = Vstl(idx,:);
else
    Vsup = Vstl;
end
Pstl = Vsup';

%% ===================== Traveling wave parameters =======================
A     = 0.12;
k     = 2*pi/1.0;
Omega = 2*pi/2.0;

%% ===================== Simulation parameters ===========================
dt = 2.0e-3;
T  = 4.0;
Nt = floor(T/dt);

gamma = 18.0;
epsang = 2.5e-4;

Q = eye(3);
x = 0.0;

ts   = (0:Nt-1)*dt;
xs   = zeros(Nt,1);
psis = zeros(Nt,1);
omeg = zeros(Nt,1);

nxw  = zeros(Nt,1);
nzw  = zeros(Nt,1);

nubx = zeros(Nt,1);
nuby = zeros(Nt,1);
nubz = zeros(Nt,1);

pcwx = zeros(Nt,1);
pcwy = zeros(Nt,1);
pcwz = zeros(Nt,1);

zsurf = zeros(Nt,1);
Vt    = zeros(Nt,1);
vx    = zeros(Nt,1);
dpsi  = zeros(Nt,1);

Gnorm_t = zeros(Nt,1);

%% ===================== Representative simulation ===============
for i=1:Nt
    t = ts(i);

    psi = k*x - Omega*t;
    zx  = A*k*cos(psi);

    n = [-zx; 0; 1];
    n = n / norm(n);

    zsurf(i) = A*sin(psi);
    nxw(i) = n(1);
    nzw(i) = n(3);

    nu_b = -Q' * n;
    nubx(i) = nu_b(1);
    nuby(i) = nu_b(2);
    nubz(i) = nu_b(3);

    [~, hval] = support_contact(nu_b, P);
    Vt(i) = hval;

    G = zeros(3,1);
    for ax=1:3
        e = zeros(3,1); e(ax)=1;

        Qp = Q * axang2rotm(epsang*e);
        Qm = Q * axang2rotm(-epsang*e);

        nu_bp = -Qp' * n;
        nu_bm = -Qm' * n;

        hp = support_value(nu_bp, P);
        hm = support_value(nu_bm, P);

        G(ax) = (hp - hm)/(2*epsang);
    end

    Gnorm_t(i) = norm(G);

    omega_b = -gamma * G;
    omega_w = Q * omega_b;

    Q = Q * axang2rotm(norm(omega_b)*dt * safe_unit(omega_b));

    nu_b = -Q' * n;
    pc_b = support_contact(nu_b, P);
    pc_w = Q * pc_b;

    pcwx(i) = pc_w(1);
    pcwy(i) = pc_w(2);
    pcwz(i) = pc_w(3);

    v_w = cross(omega_w, pc_w);
    vx(i) = v_w(1);

    dpsi(i) = k*vx(i) - Omega;

    x = x + v_w(1)*dt;

    xs(i)   = x;
    psis(i) = psi;
    omeg(i) = norm(omega_w);
end

Tw = 2*pi/Omega;
mask = ts > (T - Tw);
pfit = polyfit(ts(mask), xs(mask), 1);
vbar_est = pfit(1);

%% ===================== Figure group 1: STL geometry + analytic fields ===
fig1 = figure('Name','Group 1: Geometry','Color','w');
tiledlayout(fig1,2,2,'TileSpacing','compact','Padding','compact');

nexttile;
patch('Faces',Fstl,'Vertices',Vstl,'FaceColor',[0.85 0.85 0.85], ...
    'EdgeColor','none','FaceLighting','gouraud');
axis equal; grid on; view(35,20);
xlabel('$x$'); ylabel('$y$'); zlabel('$z$');
title('G\"{o}mb\"{o}c geometry (normalized)');
camlight headlight; lighting gouraud;

    xlim([-1 1]);
    xticks([-1:1:1]);
    ylim([-1 1]);
    yticks([-1:1:1]);
    zlim([-1 1]);
    zticks([-1:1:1]);    

nexttile;
NthP = 120; NphP = 100;
thetaP = linspace(0,2*pi,NthP);
phiP   = linspace(-pi/2,pi/2,NphP);
[THP,PHP] = meshgrid(thetaP,phiP);
DeltaRP = deltaR_domokos_varkonyi(THP,PHP,c);

imagesc(thetaP,phiP,DeltaRP); axis xy;
xlabel('$\theta$'); ylabel('$\varphi$');
title('$\Delta R(\theta,\varphi;c)$ from analytic construction');
cb = colorbar; cb.Label.Interpreter = 'latex'; cb.Label.String = '$\Delta R$';
set(gca,'TickDir','in');

    ylim([-1.57 1.57]);
    yticks([-1.57,-1,-0.5,0,0.5,1,1.57]);
    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);


nexttile;
rV_all = sqrt(sum(Vstl.^2,2));
plot(Vstl(:,3), rV_all, '.', 'MarkerSize',MS);
xlabel('$z$'); ylabel('$\|\mathbf{v}\|$');
title('Radius vs. height');
grid on;

    xlim([-1 1]);
    xticks([-1:0.5:1]);
    ylim([0.6 1]);
    yticks([0.6:0.2:1]);

nexttile;
Ns_th = 84; Ns_ph = 42;
ths = linspace(0,2*pi,Ns_th);
phs = linspace(-pi/2,pi/2,Ns_ph);
[THS,PHS] = meshgrid(ths,phs);

nus = [cos(PHS(:)).*cos(THS(:)) ...
       cos(PHS(:)).*sin(THS(:)) ...
       sin(PHS(:))]';

hs_stl = zeros(1,size(nus,2));
for j=1:size(nus,2)
    hs_stl(j) = support_value(nus(:,j), Pstl);
end
HSstl = reshape(hs_stl,size(THS));
HdevStl = HSstl - mean(HSstl(:));

imagesc(ths,phs,HdevStl); axis xy;
xlabel('$\theta_{\nu}$'); ylabel('$\varphi_{\nu}$');
title('Deviation: $h(\nu)-\langle h\rangle$');
cb = colorbar; 

    ylim([-1.57 1.57]);
    yticks([-1.57,-1,-0.5,0,0.5,1,1.57]);
    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);

    clim([-0.2 0.1]);
    cb.Ticks = -0.2:0.05:0.1;

cb.Label.Interpreter = 'latex'; cb.Label.String = '$h(\nu)-\langle h\rangle$';
set(gca,'TickDir','in');

pause(0.5);
drawnow;
pause(0.5);
%% ===================== Figure group 2: Phase loop diagnostics ===========
fig2 = figure('Name','Group 2: Support and contact vs phase','Color','w');
tiledlayout(fig2,2,2,'TileSpacing','compact','Padding','compact');

Npsi = 360;
psiLoop = linspace(0,2*pi,Npsi);
Qref = eye(3);

hLoop  = zeros(1,Npsi);
pcLoop = zeros(3,Npsi);
idxLoop= zeros(1,Npsi);

for j=1:Npsi
    zx = A*k*cos(psiLoop(j));
    n  = [-zx;0;1]; n = n/norm(n);
    nu = -Qref' * n;
    [pc, h, idx] = support_contact_with_index(nu, P);
    pcLoop(:,j) = pc;
    hLoop(j) = h;
    idxLoop(j)= idx;
end
switchFlag = [0, abs(diff(idxLoop))>0];

nexttile;
dh = gradient(hLoop, psiLoop(2)-psiLoop(1));
plot(psiLoop, abs(dh), '-', 'LineWidth',LW); hold on;
plot(psiLoop(logical(switchFlag)), abs(dh(logical(switchFlag))), 'o', ...
    'MarkerSize',MS, 'LineWidth',LW);
xlabel('$\psi$'); ylabel('$|{\rm d}h/{\rm d}\psi|$');
title('Support sensitivity along phase with switching events');
grid on;
legend({'$|{\rm d}h/{\rm d}\psi|$','Switch'},'Location','best');


    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);

nexttile;
Ns_th = 90; Ns_ph = 46;
ths = linspace(0,2*pi,Ns_th);
phs = linspace(-pi/2,pi/2,Ns_ph);
[THS,PHS]=meshgrid(ths,phs);
nus = [cos(PHS(:)).*cos(THS(:)) ...
       cos(PHS(:)).*sin(THS(:)) ...
       sin(PHS(:))]';

hs = zeros(1,size(nus,2));
for j=1:size(nus,2)
    hs(j) = support_value(nus(:,j), P);
end
HS = reshape(hs,size(THS));
Hdev = HS - mean(HS(:));

imagesc(ths,phs,Hdev); axis xy;
xlabel('$\theta_{\nu}$'); ylabel('$\varphi_{\nu}$');
title('$h(\nu)-\langle h\rangle$ from analytic support');
cb = colorbar; 
cb.Label.Interpreter = 'latex'; cb.Label.String='$h(\nu)-\langle h\rangle$';
set(gca,'TickDir','in');

    ylim([-1.57 1.57]);
    yticks([-1.57,-1,-0.5,0,0.5,1,1.57]);
    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);
    clim([-2e-4 1e-4]);
    cb.Ticks = -2e-4:1e-4:1e-4;

nexttile;
px = pcLoop(1,:); pz = pcLoop(3,:);
dx1 = gradient(px); dz1 = gradient(pz);
ddx = gradient(dx1); ddz = gradient(dz1);
kappa = abs(dx1.*ddz - dz1.*ddx) ./ max((dx1.^2 + dz1.^2).^(3/2), 1e-12);
plot(psiLoop, kappa, '-', 'LineWidth',LW);
xlabel('$\psi$'); ylabel('$\kappa$');
title('Curvature proxy of contact loop in $(p_{c,x},p_{c,z})$');
grid on;

    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);
ylim([0 1.5]);
yticks([0,1]);

nexttile;
stem(psiLoop, switchFlag, 'Marker','none');
xlabel('$\psi$'); ylabel('Switch event');
title('Support maximizer switching events');
ylim([0 1.5]);
yticks([0,1]);


grid on;

    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);
pause(0.5);
drawnow;
pause(0.5);
%% ===================== Figure group 3: Trajectory diagnostics ===========
fig3 = figure('Name','Group 3: Trajectory diagnostics','Color','w');
tiledlayout(fig3,2,2,'TileSpacing','compact','Padding','compact');

nexttile;
plot(psis, xs, '.', 'MarkerSize',MS); hold on;
pp = polyfit(psis(:), xs(:), 1);
[psisS, ordS] = sort(psis);
plot(psisS, polyval(pp, psisS), '-', 'LineWidth',LW);
xlabel('$\psi$'); ylabel('$x$');
title('Trajectory phase portrait: $x$ vs. $\psi$');
grid on;
legend({'Data','Linear fit'},'Location','best');

    xlim([-12 0]);
    xticks([-12:2:0]);
ylim([-0.02 0.1]);
yticks([-0.02:0.02:0.1]);

nexttile;
plot(psis, vx, '.', 'MarkerSize',MS); hold on;
nb = 60;
edges = linspace(min(psis), max(psis), nb+1);
bc = 0.5*(edges(1:end-1)+edges(2:end));
mV = nan(1,nb); sV = nan(1,nb);
for j=1:nb
    m = (psis>=edges(j)) & (psis<edges(j+1));
    if any(m)
        mV(j) = mean(vx(m));
        sV(j) = std(vx(m));
    end
end
plot(bc, mV, '-', 'LineWidth',LW);
plot(bc, mV+sV, '--', 'LineWidth',LW);
plot(bc, mV-sV, '--', 'LineWidth',LW);
xlabel('$\psi$'); ylabel('$\dot{x}$');
title('Instantaneous drift proxy: $\dot{x}$ vs. $\psi$ with binned statistics');
grid on;
legend({'Samples','Mean','Mean$+$std','Mean$-$std'},'Location','best');

    xlim([-12 0]);
    xticks([-12:2:0]);
ylim([-0.3 0.3]);
yticks([-0.3:0.1:0.3]);


nexttile;
plot(dpsi, omeg, '.', 'MarkerSize',MS); hold on;
nb2 = 55;
edges2 = linspace(min(dpsi), max(dpsi), nb2+1);
bc2 = 0.5*(edges2(1:end-1)+edges2(2:end));
mO = nan(1,nb2); sO = nan(1,nb2);
for j=1:nb2
    m = (dpsi>=edges2(j)) & (dpsi<edges2(j+1));
    if any(m)
        mO(j) = mean(omeg(m));
        sO(j) = std(omeg(m));
    end
end
plot(bc2, mO, '-', 'LineWidth',LW);
plot(bc2, mO+sO, '--', 'LineWidth',LW);
plot(bc2, mO-sO, '--', 'LineWidth',LW);
xlabel('$\dot{\psi}$'); ylabel('$\|\omega\|$');
title('Coupling scatter with binned statistics');
grid on;
legend({'Samples','Mean','Mean$+$std','Mean$-$std'},'Location','best');

nexttile;
tcol = ts(:);
scatter(xs, zsurf, 12, tcol, 'filled');
xlabel('$x$'); ylabel('$z_s$');
title('Surface elevation along path in $(x,z_s)$ colored by $t$');
cb = colorbar; cb.Label.Interpreter = 'latex'; cb.Label.String = '$t$';
grid on;

    xlim([0 0.09]);
    xticks([0:0.03:0.09]);
ylim([-0.15 0.15]);
yticks([-0.15:0.05:0.15]);
    clim([0 4]);
    cb.Ticks = 0:1:4;
pause(0.5);
    drawnow;
pause(0.5);
%% ===================== Figure group 4: Dynamics time series ============
fig4 = figure('Name','Group 4: Dynamics time series','Color','w');
tiledlayout(fig4,2,2,'TileSpacing','compact','Padding','compact');

nexttile;
plot(ts,xs,'-'); hold on;
pAll = polyfit(ts, xs, 1);
plot(ts, polyval(pAll, ts), '--', 'LineWidth',LW);
xlabel('$t$'); ylabel('$x$');
title('Longitudinal displacement');
grid on;
legend({'Data','Linear fit'},'Location','best');

    xlim([0 4]);
    xticks([0:1:4]);

nexttile;
plot(ts, dpsi, '-', 'LineWidth',LW); hold on;
nbT2 = 55;
edgesT2 = linspace(min(ts), max(ts), nbT2+1);
bcT2 = 0.5*(edgesT2(1:end-1)+edgesT2(2:end));
mP = nan(1,nbT2); sP = nan(1,nbT2);
for j=1:nbT2
    m = (ts>=edgesT2(j)) & (ts<edgesT2(j+1));
    if any(m)
        mP(j) = mean(dpsi(m));
        sP(j) = std(dpsi(m));
    end
end
plot(bcT2, mP, '-', 'LineWidth',LW);
plot(bcT2, mP+sP, '--', 'LineWidth',LW);
plot(bcT2, mP-sP, '--', 'LineWidth',LW);
xlabel('$t$'); ylabel('$\dot{\psi}$');
title('Phase rate along the trajectory with binned statistics');
grid on;
legend({'$\dot{\psi}(t)$','Mean','Mean$+$std','Mean$-$std'},'Location','best');
    xlim([0 4]);
    xticks([0:1:4]);


nexttile;
plot(ts, Gnorm_t, '-', 'LineWidth',LW); hold on;

psiMod = mod(psis, 2*pi);
nbinG = 60;
edgesG = linspace(0,2*pi,nbinG+1);
binCG  = 0.5*(edgesG(1:end-1)+edgesG(2:end));
Gmean = nan(1,nbinG);
Gstd  = nan(1,nbinG);
for j=1:nbinG
    m = (psiMod>=edgesG(j)) & (psiMod<edgesG(j+1));
    if any(m)
        Gmean(j) = mean(Gnorm_t(m));
        Gstd(j)  = std(Gnorm_t(m));
    end
end
tPhase = (binCG/(2*pi))*ts(end);
plot(tPhase, Gmean, '-', 'LineWidth',LW);
plot(tPhase, Gmean+Gstd, '--', 'LineWidth',LW);
plot(tPhase, Gmean-Gstd, '--', 'LineWidth',LW);

xlabel('$t$'); ylabel('$\|G\|$');
title('Gradient norm $\|G\|$ with phase-binned statistics');
grid on;
legend({'$\|G(t)\|$','Mean','Mean$+$std','Mean$-$std'},'Location','best');

    xlim([0 4]);
    xticks([0:1:4]);
ylim([-5e-3 15e-3]);
yticks([-5e-3:5e-3:15e-3]);


nexttile;
dVdt = gradient(Vt, dt);
plot(ts, dVdt, '-', 'LineWidth',LW); hold on;
nbT = 55;
edgesT = linspace(min(ts), max(ts), nbT+1);
bcT = 0.5*(edgesT(1:end-1)+edgesT(2:end));
mD = nan(1,nbT); sD = nan(1,nbT);
for j=1:nbT
    m = (ts>=edgesT(j)) & (ts<edgesT(j+1));
    if any(m)
        mD(j) = mean(dVdt(m));
        sD(j) = std(dVdt(m));
    end
end
plot(bcT, mD, '-', 'LineWidth',LW);
plot(bcT, mD+sD, '--', 'LineWidth',LW);
plot(bcT, mD-sD, '--', 'LineWidth',LW);
xlabel('$t$'); ylabel('${\rm d}V/{\rm d}t$');
title('Time derivative of support height proxy with binned statistics');
grid on;
legend({'${\rm d}V/{\rm d}t$','Mean','Mean$+$std','Mean$-$std'},'Location','best');

    xlim([0 4]);
    xticks([0:1:4]);
ylim([-0.03 0.03]);
yticks([-0.03:0.01:0.03]);
pause(0.5);
drawnow;
pause(0.5);
%% ===================== Figure group 5: Attitude landscape ==============
Nyaw = 80; Npit = 60;
yaw  = linspace(-pi,pi,Nyaw);
pit  = linspace(-pi/2,pi/2,Npit);

x0 = 0.3; t0 = 0.25;
psi0 = k*x0 - Omega*t0;
zx0  = A*k*cos(psi0);
n0   = [-zx0;0;1]; n0 = n0/norm(n0);

Vmap = zeros(Npit,Nyaw);
Gmap = zeros(Npit,Nyaw);
for ip=1:Npit
    for iy=1:Nyaw
        Qsl = eulZYX_to_R(yaw(iy), pit(ip), 0.0);
        nu  = -Qsl' * n0;
        Vmap(ip,iy) = support_value(nu, P);

        epsS = 3e-4;
        Gtmp = zeros(3,1);
        for ax=1:3
            e = zeros(3,1); e(ax)=1;
            Qp = Qsl * axang2rotm(epsS*e);
            Qm = Qsl * axang2rotm(-epsS*e);
            vp = support_value(-Qp'*n0, P);
            vm = support_value(-Qm'*n0, P);
            Gtmp(ax) = (vp - vm)/(2*epsS);
        end
        Gmap(ip,iy) = norm(Gtmp);
    end
end

fig5 = figure('Name','Group 5: Attitude landscape','Color','w');
tiledlayout(fig5,2,2,'TileSpacing','compact','Padding','compact');

nexttile;
imagesc(yaw,pit,Gmap); axis xy;
xlabel('$\alpha$'); ylabel('$\beta$');
title('$\|G(\mathbf{Q})\|$ proxy in attitude slice');
cb=colorbar; 

cb.Label.Interpreter='latex'; cb.Label.String='$\|G(\mathbf{Q})\|$';
set(gca,'TickDir','in');

    xlim([-3.14 3.14]);
    xticks([-3.14,-2,-1,0,1,2,3.14]);
    ylim([-1.57,1.57]);
    yticks([-1.57,-1,0,1,1.57]);
    clim([0 0.025]);
    cb.Ticks = 0:0.005:0.025;


nexttile;
Vmin = min(Vmap(:));
imagesc(yaw,pit,Vmap - Vmin); axis xy;
xlabel('$\alpha$'); ylabel('$\beta$');
title('$V(\mathbf{Q})-\min V$ in attitude slice');
cb=colorbar; cb.Label.Interpreter='latex'; cb.Label.String='$V-\min V$';
set(gca,'TickDir','in');

    xlim([-3.14 3.14]);
    xticks([-3.14,-2,-1,0,1,2,3.14]);
    ylim([-1.57,1.57]);
    yticks([-1.57,-1,0,1,1.57]);
    clim([0 4e-4]);
    cb.Ticks = 0:1e-4:4e-4;

nexttile;
[~,idxMin] = min(Vmap,[],1);
pitMin = pit(idxMin);
plot(yaw,pitMin,'-');
xlabel('$\alpha$'); ylabel('$\beta$ minimizing $V$');
title('Minimizer branch proxy in the slice');
grid on;

    xlim([-3.14 3.14]);
    xticks([-3.14,-2,-1,0,1,2,3.14]);

nexttile;
gap = zeros(1,Nyaw);
for iy=1:Nyaw
    vv = sort(Vmap(:,iy),'ascend');
    if numel(vv) >= 2
        gap(iy) = vv(2) - vv(1);
    else
        gap(iy) = NaN;
    end
end
plot(yaw, gap, '-');
xlabel('$\alpha$'); ylabel('Energy gap');
title('Energy gap between best and second-best minima');
grid on;

    xlim([-3.14 3.14]);
    xticks([-3.14,-2,-1,0,1,2,3.14]);
pause(0.5);
drawnow;
pause(0.5);
%% ===================== Parameter scan ======================
Ascan = linspace(0.04,0.18,25);
Oscan = linspace(2*pi/3,2*pi/1.2,22);

dtS = 3.5e-3;
TS  = 1.2;
NS  = floor(TS/dtS);

vmap  = zeros(numel(Oscan), numel(Ascan));
vmap2 = zeros(numel(Oscan), numel(Ascan));

gammaS = gamma;
epsS   = epsang;

Q0a = eye(3);
Q0b = axang2rotm([0;0;pi]);
x0S = 0.0;

for io = 1:numel(Oscan)
    Om = Oscan(io);
    for ia = 1:numel(Ascan)
        AA = Ascan(ia);
        vmap(io,ia)  = short_run_drift(Q0a, x0S, AA, k, Om, gammaS, epsS, P, dtS, NS);
        vmap2(io,ia) = short_run_drift(Q0b, x0S, AA, k, Om, gammaS, epsS, P, dtS, NS);
    end
end

bimap = abs(vmap - vmap2);

vmapS  = smooth2d_gauss(vmap, 1.0);
bimapS = smooth2d_gauss(bimap, 1.0);

[AAgrid, OMgrid] = meshgrid(Ascan, Oscan);

%% ===================== Figure group 6: Drift and bistability ===========
fig6 = figure('Name','Group 6: Drift and bistability','Color','w');
tiledlayout(fig6,2,2,'TileSpacing','compact','Padding','compact');

nexttile;
surf(AAgrid, OMgrid, vmapS, 'EdgeColor','none');
xlabel('$A$'); ylabel('$\Omega$'); zlabel('$\bar{v}$');
title('Smoothed drift surface $\bar{v}(A,\Omega)$');
grid on; view(35,25); camlight headlight; lighting gouraud;

    zlim([0 0.08]);
    zticks([0:0.02:0.08]);

nexttile;
surf(AAgrid, OMgrid, bimapS, 'EdgeColor','none');
xlabel('$A$'); ylabel('$\Omega$'); zlabel('$|\bar{v}_A-\bar{v}_B|$');
title('Smoothed bistability proxy surface');
grid on; view(35,25); camlight headlight; lighting gouraud;

Ascan7 = linspace(min(Ascan), max(Ascan), 45);
Oscan7 = linspace(min(Oscan), max(Oscan), 40);
[AAgrid7, OMgrid7] = meshgrid(Ascan7, Oscan7);
v7  = interp2(AAgrid, OMgrid, vmapS,  AAgrid7, OMgrid7, 'spline');
v7  = smooth2d_gauss(v7, 1.0);
dA7 = Ascan7(2)-Ascan7(1);
dO7 = Oscan7(2)-Oscan7(1);
[dv_dA7, dv_dO7] = gradient(v7, dA7, dO7);
gradMag7 = sqrt(dv_dA7.^2 + dv_dO7.^2);
[d2v_dA2_7, ~] = gradient(dv_dA7, dA7, dO7);
[~, d2v_dO2_7] = gradient(dv_dO7, dA7, dO7);
lapV7 = d2v_dA2_7 + d2v_dO2_7;

nexttile;
surf(AAgrid7, OMgrid7, gradMag7, 'EdgeColor','none');
xlabel('$A$'); ylabel('$\Omega$'); zlabel('$\|\nabla\bar{v}\|$');
title('Scan diagnostic: $\|\nabla\bar{v}\|$');
grid on; view(35,25); camlight headlight; lighting gouraud;

nexttile;
surf(AAgrid7, OMgrid7, lapV7, 'EdgeColor','none');
xlabel('$A$'); ylabel('$\Omega$'); zlabel('$\Delta\bar{v}$');
title('Scan diagnostic: $\Delta\bar{v}$');
grid on; view(35,25); camlight headlight; lighting gouraud;

    zlim([-750 250]);
    zticks([-750:250:250]);
pause(0.5);
drawnow;
pause(0.5);
%% ===================== Figure group 7: Time-series structure =
fig7 = figure('Name','Group 7: Time-series structure (4 panels)','Color','w');
tiledlayout(fig7,2,2,'TileSpacing','compact','Padding','compact');

psiMod = mod(psis, 2*pi);

nexttile;
nbPsi = 110;
nbVx  = 110;
edgesPsi = linspace(0, 2*pi, nbPsi+1);
edgesVx  = linspace(min(vx), max(vx), nbVx+1);
H = histcounts2(psiMod, vx, edgesPsi, edgesVx);
H = smooth2d_gauss(H, 1.2);

psiC = 0.5*(edgesPsi(1:end-1) + edgesPsi(2:end));
vxC  = 0.5*(edgesVx(1:end-1)  + edgesVx(2:end));
[PSIgrid, VXgrid] = meshgrid(psiC, vxC);

surf(PSIgrid, VXgrid, H', 'EdgeColor','none');
xlabel('$\psi$');
ylabel('$v_x$');
zlabel('$\rho$');
title('3D occupancy density in $(\psi,v_x)$');
grid on; view(35,25); camlight headlight; lighting gouraud;

vx0 = vx - mean(vx);

    zlim([0 2.5]);
    zticks([0:0.5:2.5]);

    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);
    ylim([-0.3 0.3]);
    yticks([-0.3:0.15:0.3]);


nexttile;
nbPc = 110;
edgesPc = linspace(min(pcwx), max(pcwx), nbPc+1);
Hpc = histcounts2(psiMod, pcwx, edgesPsi, edgesPc);
Hpc = smooth2d_gauss(Hpc, 1.2);

pcC  = 0.5*(edgesPc(1:end-1) + edgesPc(2:end));
[PSIgridPc, PCXgrid] = meshgrid(psiC, pcC);

surf(PSIgridPc, PCXgrid, Hpc', 'EdgeColor','none');
xlabel('$\psi$'); ylabel('$p_{c,x}$'); zlabel('$\rho$');
title('3D occupancy density in $(\psi,p_{c,x})$');
grid on; view(35,25); camlight headlight; lighting gouraud;

    zlim([0 8]);
    zticks([0:2:8]);

    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);
    ylim([-0.7 0.7]);
    yticks([-0.7:0.35:0.7]);

nexttile;
nbOm = 110;
edgesOm = linspace(min(omeg), max(omeg), nbOm+1);
Hom = histcounts2(psiMod, omeg, edgesPsi, edgesOm);
Hom = smooth2d_gauss(Hom, 1.2);

omC  = 0.5*(edgesOm(1:end-1) + edgesOm(2:end));
[PSIgrid2, OMgrid2] = meshgrid(psiC, omC);

surf(PSIgrid2, OMgrid2, Hom', 'EdgeColor','none');
xlabel('$\psi$'); ylabel('$\|\omega\|$'); zlabel('$\rho$');
title('3D occupancy density in $(\psi,\|\omega\|)$');
grid on; view(35,25); camlight headlight; lighting gouraud;

    zlim([0 1.5]);
    zticks([0:0.5:1.5]);

    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);

nexttile;
nbNu = 110;
edgesNu = linspace(min(nubz), max(nubz), nbNu+1);
Hnu = histcounts2(psiMod, nubz, edgesPsi, edgesNu);
Hnu = smooth2d_gauss(Hnu, 1.2);

nuC  = 0.5*(edgesNu(1:end-1) + edgesNu(2:end));
[PSIgridNu, NUgrid] = meshgrid(psiC, nuC);

surf(PSIgridNu, NUgrid, Hnu', 'EdgeColor','none');
xlabel('$\psi$'); ylabel('$\nu_{b,z}$'); zlabel('$\rho$');
title('3D occupancy density in $(\psi,\nu_{b,z})$');
grid on; view(35,25); camlight headlight; lighting gouraud;

    zlim([0 6]);
    zticks([0:2:6]);

    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);
pause(0.5);
drawnow;
pause(0.5);
%% ===== Group 9: 3D scan over (A, gamma) ===
AscanG = linspace(0.06,0.18,18);
gscan  = linspace(0.6*gamma, 1.4*gamma, 18);
[AA_G, GG_G] = meshgrid(AscanG, gscan);

dtG = 4.0e-3;
TG  = 1.0;
NG  = floor(TG/dtG);

vAGa = zeros(size(AA_G));
vAGb = zeros(size(AA_G));

Q0gA = eye(3);
Q0gB = axang2rotm([0;0;pi]);
x0g  = 0.0;

for ig = 1:numel(gscan)
    for ia = 1:numel(AscanG)
        vAGa(ig,ia) = short_run_drift(Q0gA, x0g, AscanG(ia), k, Omega, gscan(ig), epsang, P, dtG, NG);
        vAGb(ig,ia) = short_run_drift(Q0gB, x0g, AscanG(ia), k, Omega, gscan(ig), epsang, P, dtG, NG);
    end
end

vAGaS = smooth2d_gauss(vAGa, 1.0);
vAGbS = smooth2d_gauss(vAGb, 1.0);
bAG   = abs(vAGaS - vAGbS);

dAa = AscanG(2)-AscanG(1);
dGg = gscan(2)-gscan(1);
[dv_dA_ag, dv_dG_ag] = gradient(vAGaS, dAa, dGg);
gradAG = sqrt(dv_dA_ag.^2 + dv_dG_ag.^2);

[d2v_dA2_ag, ~] = gradient(dv_dA_ag, dAa, dGg);
[~, d2v_dG2_ag] = gradient(dv_dG_ag, dAa, dGg);
lapAG = d2v_dA2_ag + d2v_dG2_ag;

fig9 = figure('Name','Group 9: 3D scan over $(A,\gamma)$','Color','w');
tiledlayout(fig9,2,2,'TileSpacing','compact','Padding','compact');

nexttile;
surf(AA_G, GG_G, vAGaS, 'EdgeColor','none');
xlabel('$A$'); ylabel('$\gamma$'); zlabel('$\bar{v}$');
title('3D scan: $\bar{v}(A,\gamma)$ at fixed $\Omega$');
grid on; view(35,25); camlight headlight; lighting gouraud;

    zlim([-5e-3 20e-3]);
    zticks([-5e-3:5e-3:20e-3]);

nexttile;
surf(AA_G, GG_G, bAG, 'EdgeColor','none');
xlabel('$A$'); ylabel('$\gamma$'); zlabel('$|\bar{v}_A-\bar{v}_B|$');
title('3D scan: bistability proxy');
grid on; view(35,25); camlight headlight; lighting gouraud;

    zlim([0 8e-3]);
    zticks([0:2e-3:8e-3]);

nexttile;
surf(AA_G, GG_G, gradAG, 'EdgeColor','none');
xlabel('$A$'); ylabel('$\gamma$'); zlabel('$\|\nabla\bar{v}\|$');
title('3D scan: $\|\nabla\bar{v}\|$ in $(A,\gamma)$');
grid on; view(35,25); camlight headlight; lighting gouraud;

    zlim([0 0.8]);
    zticks([0:0.2:0.8]);

nexttile;
surf(AA_G, GG_G, lapAG, 'EdgeColor','none');
xlabel('$A$'); ylabel('$\gamma$'); zlabel('$\Delta\bar{v}$');
title('3D scan: $\Delta\bar{v}$ in $(A,\gamma)$');
grid on; view(35,25); camlight headlight; lighting gouraud;

    zlim([-70 70]);
    zticks([-70:35:70]);
pause(0.5);
drawnow;
pause(0.5);

%% ===================== Figure group 8: Additional diagnostics ===========
fig8 = figure('Name','Group 8: Additional diagnostics','Color','w');
tiledlayout(fig8,2,2,'TileSpacing','compact','Padding','compact');

nexttile;
Gnorm = omeg(:) ./ gamma;
histogram(Gnorm, 70, 'Normalization','PDF');
xlabel('$\|G\|$'); ylabel('$\mathrm{PDF}$');
title('Distribution of $\|G\|$ inferred from $\|\omega\|=\gamma\|G\|$');
grid on;

    ylim([0 120]);
    yticks([0:30:120]);

nexttile;
maxLag = min(2000, Nt-1);
ac = xcorr(vx0, maxLag, 'coeff');
lags = (-maxLag:maxLag)*dt;
plot(lags, ac, '-');
xlabel('Lag'); ylabel('Autocorr');
title('Autocorrelation of $v_x(t)$');
grid on;

    ylim([-0.2 1]);
    yticks([-0.2:0.2:1]);


nexttile;
maxLag2 = min(1500, Nt-1);
cc = xcorr(vx0, zsurf-mean(zsurf), maxLag2, 'coeff');
lags2 = (-maxLag2:maxLag2)*dt;
plot(lags2, cc, '-', 'LineWidth',LW);
xlabel('Lag'); ylabel('Crosscorr');
title('Cross-correlation between $v_x$ and $z_s$');
grid on;

nexttile;
nbin = 60;
edges = linspace(0,2*pi,nbin+1);
binC = 0.5*(edges(1:end-1)+edges(2:end));
omMean = nan(1,nbin);
omStd  = nan(1,nbin);
psiMod = mod(psis, 2*pi);
for j=1:nbin
    m = (psiMod>=edges(j)) & (psiMod<edges(j+1));
    if any(m)
        omMean(j) = mean(omeg(m));
        omStd(j)  = std(omeg(m));
    end
end
plot(binC, omMean, '-', 'LineWidth',LW); hold on;
plot(binC, omMean+omStd, '--', 'LineWidth',LW);
plot(binC, omMean-omStd, '--', 'LineWidth',LW);
xlabel('$\psi$'); ylabel('$\langle \|\omega\|\rangle$');
title('Phase-averaged $\|\omega\|$ with one-standard-deviation band');
grid on;
legend({'Mean','Mean$+$std','Mean$-$std'},'Location','best');

    ylim([-0.1 0.4]);
    yticks([-0.1:0.1:0.4]);
    xlim([0 6.28]);
    xticks([0,1,2,3,4,5,6.28]);
pause(0.5);
drawnow;
pause(0.5);
set(findall(groot,'Type','axes'),'FontName',FontName,'FontSize',FS);
set(findall(groot,'Type','text'),'FontName',FontName,'FontSize',FS);



%% ===================== Console summary ================================
fprintf('\nAnalytic geometry (radial graph): mean r = %.8f, min r = %.8f, max r = %.8f\n', ...
    rad_mean, rad_min, rad_max);
fprintf('Representative simulation: estimated drift vbar = %.6g\n', vbar_est);
fprintf('STL geometry normalized: max vertex radius = 1.0 by construction\n');
fprintf('Generated grouped figures: 1..6, 7 (4 panels), 8, and 9 (A,gamma scan).\n');

%% ===================== Local functions ================================
function DR = deltaR_domokos_varkonyi(TH, PH, c)
    f  = phi_map(PH, c);
    f1 = sin(f);
    f2 = -sin(phi_map(-PH, c));

    num = (cos(TH).^2) .* (1 - f1.^2);
    den = num + (sin(TH).^2) .* (1 - f2.^2);
    a = num ./ max(den, 1e-15);

    DR = a.*f1 + (1-a).*f2;

    DR(PH >=  pi/2 - 1e-12) =  1;
    DR(PH <= -pi/2 + 1e-12) = -1;
end

function f = phi_map(phi, c)
    den = exp(1/c) - 1;
    f = pi * ( (exp((phi/pi + 0.5)/c) - 1)./den - 0.5 );
end

function h = support_value(nu, P)
    dots = nu' * P;
    h = max(dots);
end

function [pc, h] = support_contact(nu, P)
    dots = nu' * P;
    [h, idx] = max(dots);
    pc = P(:,idx);
end

function [pc, h, idx] = support_contact_with_index(nu, P)
    dots = nu' * P;
    [h, idx] = max(dots);
    pc = P(:,idx);
end

function R = axang2rotm(v)
    ang = norm(v);
    if ang < 1e-14
        R = eye(3);
        return;
    end
    ax = v/ang;
    K = [   0   -ax(3)  ax(2);
          ax(3)   0    -ax(1);
         -ax(2) ax(1)    0  ];
    R = eye(3) + sin(ang)*K + (1-cos(ang))*(K*K);
end

function u = safe_unit(x)
    n = norm(x);
    if n < 1e-14
        u = [1;0;0];
    else
        u = x/n;
    end
end

function R = eulZYX_to_R(yaw, pitch, roll)
    cy = cos(yaw);   sy = sin(yaw);
    cp = cos(pitch); sp = sin(pitch);
    cr = cos(roll);  sr = sin(roll);

    Rz = [cy -sy 0; sy cy 0; 0 0 1];
    Ry = [cp 0 sp; 0 1 0; -sp 0 cp];
    Rx = [1 0 0; 0 cr -sr; 0 sr cr];

    R = Rz*Ry*Rx;
end

function vhat = short_run_drift(Q0, x0, A, k, Omega, gamma, epsang, P, dt, N)
    Q = Q0;
    x = x0;
    tvec = (0:N-1)*dt;
    xrec = zeros(N,1);

    for i=1:N
        t = tvec(i);
        psi = k*x - Omega*t;
        zx  = A*k*cos(psi);

        n = [-zx;0;1]; n = n/norm(n);

        G = zeros(3,1);
        for ax=1:3
            e = zeros(3,1); e(ax)=1;
            Qp = Q * axang2rotm(epsang*e);
            Qm = Q * axang2rotm(-epsang*e);

            nu_bp = -Qp' * n;
            nu_bm = -Qm' * n;

            hp = support_value(nu_bp, P);
            hm = support_value(nu_bm, P);

            G(ax) = (hp - hm)/(2*epsang);
        end

        omega_b = -gamma * G;
        omega_w = Q * omega_b;

        Q = Q * axang2rotm(norm(omega_b)*dt * safe_unit(omega_b));

        nu_b = -Q' * n;
        pc_b = support_contact(nu_b, P);
        pc_w = Q * pc_b;

        v_w = cross(omega_w, pc_w);
        x   = x + v_w(1)*dt;

        xrec(i)=x;
    end

    mid = floor(N/2);
    pp = polyfit(tvec(mid:end), xrec(mid:end), 1);
    vhat = pp(1);
end

function M = smooth2d_gauss(A, sigma)
    if sigma <= 0
        M = A;
        return;
    end
    rad = max(1, ceil(3*sigma));
    xx = (-rad:rad);
    g = exp(-(xx.^2)/(2*sigma^2));
    g = g / sum(g);

    M = conv2(A, g, 'same');
    M = conv2(M, g', 'same');
end

function [F, V] = read_stl_any(filename)
    if exist('stlread','file') == 2
        try
            TR = stlread(filename);
            V = TR.Points;
            F = TR.ConnectivityList;
            return;
        catch
        end
    end
    [F, V] = read_stl_fallback(filename);
end

function [F,V] = read_stl_fallback(filename)
    fid = fopen(filename,'r');
    if fid < 0
        error('Cannot open STL file: %s', filename);
    end

    firstLine = fgetl(fid);
    frewind(fid);

    isASCII = false;
    if ischar(firstLine) && startsWith(strtrim(firstLine),'solid','IgnoreCase',true)
        isASCII = true;
    end

    if isASCII
        try
            [F,V] = read_stl_ascii(fid);
            fclose(fid);
            if isempty(F) || isempty(V)
                error('Empty ASCII parse');
            end
            return;
        catch
            frewind(fid);
        end
    end

    fseek(fid,80,'bof');
    nTri = fread(fid,1,'uint32');
    if isempty(nTri) || nTri <= 0
        fclose(fid);
        error('Binary STL parse failed: invalid triangle count.');
    end

    V = zeros(3*nTri,3);
    F = reshape(1:(3*nTri),3,[])';
    for i=1:nTri
        fread(fid,3,'float32');
        v1 = fread(fid,3,'float32')';
        v2 = fread(fid,3,'float32')';
        v3 = fread(fid,3,'float32')';
        fread(fid,1,'uint16');
        V(3*i-2,:) = v1;
        V(3*i-1,:) = v2;
        V(3*i,:)   = v3;
    end
    fclose(fid);

    [V,~,ic] = unique(round(V,8),'rows','stable');
    F = reshape(ic(F(:)),size(F));
end

function [F,V] = read_stl_ascii(fid)
    Vraw = [];
    while ~feof(fid)
        line = strtrim(fgetl(fid));
        if startsWith(line,'vertex','IgnoreCase',true)
            nums = sscanf(line(7:end),'%f %f %f');
            if numel(nums)==3
                Vraw(end+1,:) = nums.'; %#ok<AGROW>
            end
        end
    end
    if isempty(Vraw) || mod(size(Vraw,1),3)~=0
        error('ASCII STL parse failed.');
    end
    V = Vraw;
    nTri = size(V,1)/3;
    F = reshape(1:(3*nTri),3,[])';
    [V,~,ic] = unique(round(V,8),'rows','stable');
    F = reshape(ic(F(:)),size(F));
end
