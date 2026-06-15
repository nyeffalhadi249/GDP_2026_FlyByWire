MODEL_PARAMS;
%% Control Loop Rate
dt = 0.005;

%% Roll Controller
maxRollRate = 1;
rollControlEffectiveness = 1/(3*aileronTimeConst);

%% Pitch Controller
maxPitchRate = 1;
pitchControlEffectiveness = 1/(3*elevatorTimeConst);

%% Yaw Controller
maxYawRate = 1;
yawControlEffectiveness = 1/(3*rudderTimeConst);

%% Throttle
maxThrust = 58e3;

%% Auto Trim
autoTrimGain = 40*trimTimeConst*dt;
trimTau = 1/10;
maxTrimRate = 30*pi/180;
maxTrim = 7*pi/180;

%% Rate Differentiators
roll_tau = 1/(2*pi*3);
pitch_tau = 1/(2*pi*3);
yaw_tau = 1/(2*pi*3);

%% MEKF Parameters
gpsInterval = 0.2;
sigma_g  = 1e-6;
sigma_a  = 2.5e-5;
sigmaMag = 5e-3;

sigma_bg = 2e-7;
sigma_ba = 1.5e-6;
sigma_bp = 0.01;

Racc = 2 ^ 2 * eye(3);
Rmag = 0.5 ^ 2 * eye(3);

RgpsPos = diag([2^2 2^2 4^2]);
RgpsVel = diag([0.15^2 0.15^2 0.25^2]);

Qc = diag([sigma_g^2  * ones(1,3)*dt, ... 
           sigma_a^2  * ones(1,3)*dt, ... 
           sigma_bg^2 * ones(1,3)*dt, ... 
           sigma_ba^2 * ones(1,3)*dt, ... 
           sigma_bp^2 * ones(1,3)*gpsInterval   
          ]);


%% --- rate-loop design gain (a DESIGN choice, NOT the actuator bandwidth) ---
C = zeros(3,9);  C(1,6)=1;  C(2,3)=1;  C(3,7)=1;      % rows -> p, q, r
Bd = B(:,1:3);                 % surface columns of B = [dE dA dR] (throttle dropped)
G  = C*Bd;                     % 3x3 effectiveness:  xidot = C*A*x + G*u
Ginv = G\eye(3);
% Actuator bandwidths, ordered to match u = [dE dA dR]
La = diag([1/elevatorTimeConst, 1/aileronTimeConst, 1/rudderTimeConst]);
% Augmented plant+actuator, state z = [x; u] (12), input nu (3)
% Ordered [p q r] to match C; tune these to set each channel's bandwidth.
Kw = 1/3*diag([1/elevatorTimeConst, 1/aileronTimeConst, 1/rudderTimeConst]);         % [Kp Kq Kr]

% rebuild with the corrected Kw (your La line stays as the actuator bandwidths)
Acl = [ A,                       Bd;
       -La*Ginv*(C*A + Kw*C),   -La ];
Bcl = [ zeros(9,3);
        La*Ginv*Kw ];

%% --- linear closed-loop response to a pitch-rate step ---
sys = ss(Acl, Bcl, eye(12), zeros(12,3));      % output the full state z = [x; u]

t     = 0:1e-3:5;
qStep = deg2rad(2);                            % pitch-rate step [rad/s]; scales linearly
wcmd  = zeros(numel(t),3);  wcmd(:,2) = qStep; % column 2 = q-command  (order [p q r])

z = lsim(sys, wcmd, t);

ip=6; iq=3; ir=7; idE=10; idA=11; idR=12;      % indices into z = [x(1:9) u(1:3)]

figure('Color','w');
subplot(2,1,1); hold on; grid on; box on;
plot(t, rad2deg(z(:,iq)),  'LineWidth',1.6);
plot(t, rad2deg(z(:,ip)),  '--','LineWidth',1.2);
plot(t, rad2deg(z(:,ir)),  ':', 'LineWidth',1.2);
plot(t, rad2deg(wcmd(:,2)),'k-.','LineWidth',1.0);
ylabel('Body rate [deg/s]');
legend('q','p','r','q_{cmd}','Location','best');
title('Linear closed-loop response to a pitch-rate step');

subplot(2,1,2); hold on; grid on; box on;
plot(t, rad2deg(z(:,idE)), 'LineWidth',1.6);
plot(t, rad2deg(z(:,idA)), '--','LineWidth',1.2);
plot(t, rad2deg(z(:,idR)), ':', 'LineWidth',1.2);
xlabel('Time [s]'); ylabel('Surface deflection [deg]');
legend('\delta_E','\delta_A','\delta_R','Location','best');

%% ================= TIME-DOMAIN PERFORMANCE METRICS =================
% On-axis step metrics for each rate channel, taken from the SAME
% closed-loop state-space model that produced the step plot above.
% A separate unit-consistent step is applied per axis so that roll,
% pitch and yaw are all characterised, not just the pitch step plotted.

cmdMag = deg2rad(2);                 % step size [rad/s] (metrics are amplitude-independent)
rateIdx = [ip iq ir];                % z-indices of [p q r]
cmdCol  = [1  2  3];                 % command columns of wcmd in [p q r] order
axName  = {'Roll  (p)','Pitch (q)','Yaw   (r)'};

stepMetrics = struct('axis',{},'RiseTime',{},'SettlingTime',{}, ...
                     'Overshoot',{},'PeakRatio',{},'PeakTime',{},'SSerror',{});

fprintf('\n================== INDI rate-loop step metrics ==================\n');
fprintf('(2%% settling, 10-90%% rise; on-axis command -> on-axis rate)\n\n');
fprintf('%-11s %9s %9s %9s %9s %9s %9s\n', ...
        'Axis','Rise[s]','Sett[s]','OS[%]','Peak[-]','Tpk[s]','SSerr[%]');

for a = 1:3
    u = zeros(numel(t),3);  u(:,cmdCol(a)) = cmdMag;
    za = lsim(sys, u, t);
    y  = za(:,rateIdx(a));                       % on-axis rate response [rad/s]

    Si = stepinfo(y, t, y(end), ...
                  'SettlingTimeThreshold', 0.02, ...
                  'RiseTimeLimits', [0.1 0.9]);

    peakRatio = Si.Peak / cmdMag;                % peak rate / commanded rate
    ssErr     = 100*(cmdMag - y(end)) / cmdMag;  % steady-state tracking error [%]

    stepMetrics(a) = struct('axis',axName{a}, ...
        'RiseTime',Si.RiseTime,'SettlingTime',Si.SettlingTime, ...
        'Overshoot',Si.Overshoot,'PeakRatio',peakRatio, ...
        'PeakTime',Si.PeakTime,'SSerror',ssErr);

    fprintf('%-11s %9.3f %9.3f %9.2f %9.3f %9.3f %9.2f\n', ...
        axName{a}, Si.RiseTime, Si.SettlingTime, Si.Overshoot, ...
        peakRatio, Si.PeakTime, ssErr);
end

% Worst-case steady-state cross-axis coupling from the DC response.
% (Robust to the marginal attitude/heading integrators: built from the
%  rate-output transfer functions, evaluated at a very low frequency.)
Crate = zeros(3,12);  Crate(1,ip)=1;  Crate(2,iq)=1;  Crate(3,ir)=1;
sysRate = ss(Acl, Bcl, Crate, zeros(3,3));        % cmd[p q r] -> rate[p q r]
Kdc = abs(freqresp(sysRate, 1e-4));               % near-DC gain magnitude
coupling = 100 * Kdc ./ diag(Kdc);                % off-diagonal = % of on-axis
fprintf('\nSteady-state cross-axis coupling [%% of on-axis gain]:\n');
fprintf('%11s %10s %10s %10s\n','cmd\\rate','p','q','r');
for a = 1:3
    fprintf('%11s %10.2f %10.2f %10.2f\n', axName{a}, ...
        coupling(1,a), coupling(2,a), coupling(3,a));
end

tauAct = [elevatorTimeConst, aileronTimeConst, rudderTimeConst];  % [E A R]
tauF   = pitch_tau;                           % sync-filter time constant [s]  (set to yours)

w  = logspace(-2, 3, 800);               % rad/s
I9 = eye(9);  I3 = eye(3);
T  = zeros(3,3,numel(w));                % wcmd -> [p q r]
for k = 1:numel(w)
    s  = 1i*w(k);
    Ls = diag(1./(tauAct*s + 1));        % actuator TF  (surface order)
    Hs = 1/(tauF*s + 1);                 % scalar sync filter
    R  = Bd*((I3 - Ls*Hs)\(Ls*Ginv));
    Tx = (s*I9 - A + R*(Kw + s*Hs)*C)\(R*Kw);
    T(:,:,k) = C*Tx;
end

qq = squeeze(T(2,2,:));  pp = squeeze(T(1,1,:));  rr = squeeze(T(3,3,:));

%% =============== REPORT-STYLED CLOSED-LOOP BODE PLOT ===============
% Typography and palette chosen to match the LaTeX report (serif/LaTeX
% text, Imperial-blue line colours) and exported as a vector PDF that
% drops straight into Figures/.

magdB  = @(H) 20*log10(abs(H));
phsDeg = @(H) rad2deg(unwrap(angle(H)));

col_q = [0.00 0.20 0.63];   % Imperial blue  -> pitch (q)
col_p = [0.78 0.24 0.16];   % brick red      -> roll  (p)
col_r = [0.13 0.50 0.30];   % green          -> yaw   (r)
lw    = 1.4;
fs    = 10;                 % base font size [pt]

figBode = figure('Color','w','Units','centimeters', ...
                 'Position',[2 2 15 11]);

% ---- Magnitude ----
ax1 = subplot(2,1,1); hold(ax1,'on'); box(ax1,'on'); grid(ax1,'on');
set(ax1,'XScale','log');
plot(ax1, w, magdB(qq), '-' ,'Color',col_q,'LineWidth',lw);
plot(ax1, w, magdB(pp), '--','Color',col_p,'LineWidth',lw);
plot(ax1, w, magdB(rr), ':' ,'Color',col_r,'LineWidth',lw+0.3);
ylim(ax1,[-40 5]);
ylabel(ax1,'Magnitude [dB]','Interpreter','latex');
leg = legend(ax1, {'$q$','$p$','$r$'}, ...
             'Interpreter','latex','Location','southwest');
leg.Box = 'off';

% ---- Phase ----
ax2 = subplot(2,1,2); hold(ax2,'on'); box(ax2,'on'); grid(ax2,'on');
set(ax2,'XScale','log');
plot(ax2, w, phsDeg(qq), '-' ,'Color',col_q,'LineWidth',lw);
plot(ax2, w, phsDeg(pp), '--','Color',col_p,'LineWidth',lw);
plot(ax2, w, phsDeg(rr), ':' ,'Color',col_r,'LineWidth',lw+0.3);
xlabel(ax2,'Frequency [rad/s]','Interpreter','latex');
ylabel(ax2,'Phase [deg]','Interpreter','latex');

% ---- Shared axis styling ----
axs = [ax1 ax2];
set(axs, 'FontName','Times', 'FontSize',fs, ...
         'TickLabelInterpreter','latex', ...
         'XMinorGrid','on','YMinorGrid','on', ...
         'GridAlpha',0.12, 'MinorGridAlpha',0.05, ...
         'LineWidth',0.6, 'XLim',[w(1) w(end)]);
linkaxes(axs,'x');

% ---- Export as vector PDF for the report ----
if ~exist('Figures','dir'); mkdir('Figures'); end
exportgraphics(figBode,'Figures/indi_bode.pdf','ContentType','vector');

%% ============== FREQUENCY-DOMAIN PERFORMANCE METRICS ==============
% Extracted from the detailed closed-loop TF (actuator lag + sync
% filter included), i.e. the curves plotted just above.

fchan = {pp, qq, rr};                 % roll, pitch, yaw  (T(1,1),T(2,2),T(3,3))
fName = {'Roll  (p)','Pitch (q)','Yaw   (r)'};

freqMetrics = struct('axis',{},'DCgain_dB',{},'Bandwidth',{}, ...
                     'ResPeak_dB',{},'PeakFreq',{});

fprintf('\n============== INDI closed-loop frequency metrics ==============\n');
fprintf('%-11s %11s %13s %12s %12s\n', ...
        'Axis','DC [dB]','BW(-3dB)','Mr [dB]','f_peak');
fprintf('%-11s %11s %13s %12s %12s\n', ...
        '','','[rad/s]','','[rad/s]');

for a = 1:3
    H  = fchan{a};
    bw = bw_3db(w, H);
    [Mr, wr] = res_peak(w, H);
    dc = 20*log10(abs(H(1)));

    freqMetrics(a) = struct('axis',fName{a},'DCgain_dB',dc, ...
        'Bandwidth',bw,'ResPeak_dB',Mr,'PeakFreq',wr);

    fprintf('%-11s %11.2f %13.2f %12.2f %12.2f\n', ...
        fName{a}, dc, bw, Mr, wr);
end
fprintf('\n');

% Convenience: keep both metric tables available in the workspace as tables
stepMetricsTable = struct2table(stepMetrics);
freqMetricsTable = struct2table(freqMetrics);

%% ===================== local helper functions =====================
function bw = bw_3db(w, H)
% First frequency at which |H| has dropped 3 dB below its DC value.
    w   = w(:);
    mdb = 20*log10(abs(H(:)));
    thr = mdb(1) - 3;
    k   = find(mdb <= thr, 1, 'first');
    if isempty(k) || k == 1
        bw = NaN;                       % no crossing in the swept band
        return;
    end
    % log-frequency linear interpolation onto the -3 dB threshold
    lw = log10(w(k-1)) + (thr - mdb(k-1)) * ...
         (log10(w(k)) - log10(w(k-1))) / (mdb(k) - mdb(k-1));
    bw = 10^lw;
end

function [Mr, wr] = res_peak(w, H)
% Resonant peak (max magnitude in dB) and the frequency at which it occurs.
    mdb     = 20*log10(abs(H(:)));
    [Mr, i] = max(mdb);
    wr      = w(i);
end