function drone_pid_sim
% DRONE_PID_SIM  Interactive quadrotor PID tuning simulator (X-frame).
%   Sliders: roll / pitch setpoints, throttle (ArduPilot AltHold style:
%   50% = hold altitude, above/below = climb/descend), and Kp/Ki/Kd for
%   the roll, pitch and climb-rate loops. Runs in real time.
%   Requires MATLAB R2020b or newer (uifigure + uigridlayout).

%% ---------------- Parameters ----------------
P.m     = 1.5;            % kg
P.g     = 9.81;
P.Ixx   = 0.02;           % kg*m^2
P.Iyy   = 0.02;
P.Ipm   = 0.02/1.5;      % inertia per kg (scales with mass)
P.L     = 0.25;           % arm length, m
P.d     = P.L/sqrt(2);    % moment arm in X frame
P.Fmax  = 8;              % max thrust per motor, N
P.tauM  = 0.04;           % motor/ESC time constant, s
P.dt    = 0.002;          % physics + control step (500 Hz)
P.tick  = 0.03;           % GUI/timer period, s
P.logDiv = 10;            % log every 10 steps (50 Hz)
P.Tview = 10;             % seconds shown on plots
P.maxVz = 3;              % m/s at full stick
P.kickTorque = 0.5;       % N*m disturbance
P.kickTime   = 0.05;      % s

% motor order: 1 FR, 2 FL, 3 RL, 4 RR
sR = [-1  1  1 -1];       % +1 = left side  (raises roll torque)
sP = [ 1  1 -1 -1];       % +1 = front      (raises pitch torque)

%% ---------------- Settings ----------------
gains.roll  = [40 5 8];
gains.pitch = [40 5 8];
gains.alt   = [4 2 0.2];
gainNames   = {'Kp','Ki','Kd'};
sp.roll = 0; sp.pitch = 0; sp.thr = 50;
linkOn = true; noiseOn = false; stepOn = false; paused = false;

N = round(P.Tview/(P.dt*P.logDiv));
S = initState();
L = struct();
resetLog();

%% ---------------- UI ----------------
fig = uifigure('Name','Drone PID simulator','Position',[40 40 1380 880]);
fig.CloseRequestFcn = @onClose;
main = uigridlayout(fig,[1 2]);
main.ColumnWidth = {350,'1x'};

ctl = uigridlayout(main,[27 2]);
ctl.ColumnWidth = {120,'1x'};
ctl.RowHeight = repmat({24},1,27);
ctl.RowSpacing = 5;

row = 1;
heading('Setpoints');
addSlider('Roll, deg',  [-35 35], 0,  @(v) setSp('roll',v));
addSlider('Pitch, deg', [-35 35], 0,  @(v) setSp('pitch',v));
addSlider('Throttle, %',[0 100],  50, @(v) setSp('thr',v));

heading('Airframe');
addSlider('Mass, kg',       [0.3 5], P.m,    @(v) setMass(v));
addSlider('Thrust/motor, N',[1 40],  P.Fmax, @(v) setThrust(v));
infoLbl = uilabel(ctl); infoLbl.Layout.Row = row; infoLbl.Layout.Column = [1 2]; row = row + 1;
updateInfo();

GS = struct(); GL = struct();
gainBlock('roll',  'Roll PID (angle)',  [150 50 20]);
gainBlock('pitch', 'Pitch PID (angle)', [150 50 20]);
gainBlock('alt',   'Climb-rate PID',    [20 10 2]);

addCheck('Link roll = pitch gains', linkOn, @(v) setFlag('link',v));
addCheck('Sensor noise',            noiseOn,@(v) setFlag('noise',v));
addCheck('Step test (roll 0/15 deg)',stepOn,@(v) setFlag('step',v));
addButtons('Kick roll',@(~,~) doKick(1), 'Kick pitch',@(~,~) doKick(2));
btnPause = addButtons('Reset',@(~,~) doReset(), 'Pause',@(~,~) togglePause());

plots = uigridlayout(main,[3 2]);
plots.RowHeight = {'1x','1x','1x'};
axR = mkAx(1,1,'Roll, deg',[-45 45]);
axP = mkAx(1,2,'Pitch, deg',[-45 45]);
axV = mkAx(2,1,'Climb rate, m/s',[-4 4]);
axZ = mkAx(2,2,'Altitude, m',[]);
axU = mkAx(3,[1 2],'Motor output, %',[0 105]);

hR  = plot(axR,L.t,L.phi,'LineWidth',1.5);  hRs = plot(axR,L.t,L.phiSp,'--k');
hP  = plot(axP,L.t,L.th,'LineWidth',1.5);   hPs = plot(axP,L.t,L.thSp,'--k');
hV  = plot(axV,L.t,L.vz,'LineWidth',1.5);   hVs = plot(axV,L.t,L.vzSp,'--k');
hZ  = plot(axZ,L.t,L.z,'LineWidth',1.5);
hU  = gobjects(1,4);
for k = 1:4, hU(k) = plot(axU,L.t,L.u(k,:),'LineWidth',1.2); end
legend(axR,{'actual','setpoint'},'Location','northwest');
legend(axU,{'M1 FR','M2 FL','M3 RL','M4 RR'},'Location','northwest','NumColumns',4);

tmr = timer('ExecutionMode','fixedRate','Period',P.tick, ...
            'BusyMode','drop','TimerFcn',@tick);
start(tmr);

%% ================= Nested functions =================
    function s = initState()
        s.t = 0; s.phi = 0; s.th = 0; s.p = 0; s.q = 0;
        s.z = 2; s.vz = 0;
        s.f = repmat(P.m*P.g/4,1,4);
        s.iR = 0; s.iP = 0; s.iV = 0;
        s.vzPrev = 0; s.accF = 0;
        s.kickT = 0; s.kickAxis = 0;
        s.phiSp = 0; s.thSp = 0; s.vzSp = 0; s.u = s.f/P.Fmax;
        s.logCnt = 0;
    end

    function resetLog()
        L.t = linspace(-P.Tview,0,N); nv = nan(1,N);
        L.phi = nv; L.phiSp = nv; L.th = nv; L.thSp = nv;
        L.vz = nv; L.vzSp = nv; L.z = nv; L.u = nan(4,N);
    end

    function step()
        % --- sensors ---
        nA = noiseOn*deg2rad(0.3); nW = noiseOn*deg2rad(2); nV = noiseOn*0.05;
        phiM = S.phi + nA*randn;  thM = S.th + nA*randn;
        pM   = S.p   + nW*randn;  qM  = S.q  + nW*randn;
        vzM  = S.vz  + nV*randn;

        % --- setpoints ---
        S.phiSp = deg2rad(sp.roll);
        if stepOn, S.phiSp = deg2rad(15)*(mod(S.t,4) < 2); end
        S.thSp  = deg2rad(sp.pitch);
        S.vzSp  = thrToVz(sp.thr);

        % --- attitude PIDs (output = angular accel, D on gyro rate) ---
        [aR, S.iR] = pidAngle(S.phiSp - phiM, pM, S.iR, gains.roll);
        [aP, S.iP] = pidAngle(S.thSp  - thM,  qM, S.iP, gains.pitch);

        % --- climb-rate PID (D on measured accel, filtered) ---
        e = S.vzSp - vzM;
        if ~(S.z <= 0 && e < 0)
            S.iV = clamp(S.iV + gains.alt(2)*e*P.dt, -5, 5);
        end
        acc = (vzM - S.vzPrev)/P.dt; S.vzPrev = vzM;
        S.accF = S.accF + (P.dt/0.02)*(acc - S.accF);
        aZ = gains.alt(1)*e + S.iV - gains.alt(3)*S.accF;
        T  = P.m*(P.g + aZ)/max(cos(phiM)*cos(thM),0.5);

        % --- mixer ---
        fCmd = T/4 + sR*(P.Ixx*aR)/(4*P.d) + sP*(P.Iyy*aP)/(4*P.d);
        S.u  = clamp(fCmd/P.Fmax, 0, 1);

        % --- motors ---
        S.f = S.f + P.dt/P.tauM*(S.u*P.Fmax - S.f);

        % --- rigid body (decoupled small-angle attitude) ---
        tR = P.d*sum(sR.*S.f) - 0.005*S.p;
        tP = P.d*sum(sP.*S.f) - 0.005*S.q;
        if S.kickT > 0
            if S.kickAxis == 1, tR = tR + P.kickTorque; else, tP = tP + P.kickTorque; end
            S.kickT = S.kickT - P.dt;
        end
        S.p = S.p + P.dt*tR/P.Ixx;  S.phi = S.phi + P.dt*S.p;
        S.q = S.q + P.dt*tP/P.Iyy;  S.th  = S.th  + P.dt*S.q;

        Fz = sum(S.f)*cos(S.phi)*cos(S.th) - P.m*P.g - 0.3*S.vz;
        S.vz = S.vz + P.dt*Fz/P.m;
        S.z  = S.z  + P.dt*S.vz;
        if S.z <= 0, S.z = 0; S.vz = max(S.vz,0); end
        S.t = S.t + P.dt;
    end

    function [out, I] = pidAngle(e, rate, I, k)
        I   = clamp(I + k(2)*e*P.dt, -20, 20);
        out = k(1)*e + I - k(3)*rate;
    end

    function v = thrToVz(t)
        x = (t - 50)/50;
        if abs(x) < 0.1, x = 0; else, x = (x - sign(x)*0.1)/0.9; end
        v = x*P.maxVz;
    end

    function logSample()
        sh = @(a,v) [a(:,2:end) v];
        L.t = sh(L.t,S.t);
        L.phi = sh(L.phi,rad2deg(S.phi)); L.phiSp = sh(L.phiSp,rad2deg(S.phiSp));
        L.th  = sh(L.th, rad2deg(S.th));  L.thSp  = sh(L.thSp, rad2deg(S.thSp));
        L.vz  = sh(L.vz,S.vz); L.vzSp = sh(L.vzSp,S.vzSp); L.z = sh(L.z,S.z);
        L.u   = sh(L.u,100*S.u(:));
    end

    function tick(~,~)
        if paused || ~isvalid(fig), return; end
        for k = 1:round(P.tick/P.dt)
            step();
            S.logCnt = S.logCnt + 1;
            if S.logCnt >= P.logDiv, S.logCnt = 0; logSample(); end
        end
        set([hR hRs hP hPs hV hVs hZ hU],'XData',L.t);
        hR.YData = L.phi; hRs.YData = L.phiSp;
        hP.YData = L.th;  hPs.YData = L.thSp;
        hV.YData = L.vz;  hVs.YData = L.vzSp;
        hZ.YData = L.z;
        for k = 1:4, hU(k).YData = L.u(k,:); end
        xl = [L.t(end)-P.Tview L.t(end)];
        set([axR axP axV axZ axU],'XLim',xl);
        drawnow limitrate
    end

    % ---------- UI helpers ----------
    function heading(txt)
        h = uilabel(ctl,'Text',txt,'FontWeight','bold');
        h.Layout.Row = row; h.Layout.Column = [1 2]; row = row + 1;
    end

    function [s, lb] = addSlider(name, lims, val, cb)
        lb = uilabel(ctl,'Text',sprintf('%s: %.2f',name,val));
        lb.Layout.Row = row; lb.Layout.Column = 1;
        s = uislider(ctl,'Limits',lims,'Value',val,'MajorTicks',[],'MinorTicks',[]);
        s.Layout.Row = row; s.Layout.Column = 2; row = row + 1;
        s.ValueChangingFcn = @(~,ev) apply(ev.Value);
        s.ValueChangedFcn  = @(src,~) apply(src.Value);
        function apply(v)
            lb.Text = sprintf('%s: %.2f',name,v);
            cb(v);
        end
    end

    function gainBlock(ax, title, maxv)
        heading(title);
        GS.(ax) = cell(1,3); GL.(ax) = cell(1,3);
        for i = 1:3
            ii = i;
            [GS.(ax){i}, GL.(ax){i}] = addSlider(gainNames{i}, [0 maxv(i)], ...
                gains.(ax)(i), @(v) setGain(ax,ii,v));
        end
    end

    function addCheck(txt, val, cb)
        c = uicheckbox(ctl,'Text',txt,'Value',val,'ValueChangedFcn',@(src,~) cb(src.Value));
        c.Layout.Row = row; c.Layout.Column = [1 2]; row = row + 1;
    end

    function b2 = addButtons(t1,f1,t2,f2)
        b1 = uibutton(ctl,'Text',t1,'ButtonPushedFcn',f1);
        b1.Layout.Row = row; b1.Layout.Column = 1;
        b2 = uibutton(ctl,'Text',t2,'ButtonPushedFcn',f2);
        b2.Layout.Row = row; b2.Layout.Column = 2; row = row + 1;
    end

    function ax = mkAx(r,c,ttl,yl)
        ax = uiaxes(plots); ax.Layout.Row = r; ax.Layout.Column = c;
        title(ax,ttl); grid(ax,'on'); hold(ax,'on'); xlabel(ax,'t, s');
        if ~isempty(yl), ylim(ax,yl); end
    end

    % ---------- callbacks ----------
    function setSp(k,v), sp.(k) = v; end

    function setMass(v)
        P.m = v; P.Ixx = P.Ipm*v; P.Iyy = P.Ipm*v; updateInfo();
    end

    function setThrust(v)
        P.Fmax = v; updateInfo();
    end

    function updateInfo()
        tw = 4*P.Fmax/(P.m*P.g);
        infoLbl.Text = sprintf('T/W = %.2f   hover throttle = %.0f%%   I = %.3f kg*m^2', ...
            tw, 100*P.m*P.g/(4*P.Fmax), P.Ixx);
        if tw < 1.2, infoLbl.FontColor = [0.85 0 0]; else, infoLbl.FontColor = [0 0 0]; end
    end

    function setGain(ax,i,v)
        gains.(ax)(i) = v;
        if linkOn && any(strcmp(ax,{'roll','pitch'}))
            other = 'pitch'; if strcmp(ax,'pitch'), other = 'roll'; end
            gains.(other)(i) = v;
            GS.(other){i}.Value = v;
            GL.(other){i}.Text = sprintf('%s: %.2f',gainNames{i},v);
        end
    end

    function setFlag(k,v)
        switch k
            case 'link',  linkOn = v;
            case 'noise', noiseOn = v;
            case 'step',  stepOn = v;
        end
    end

    function doKick(axis)
        S.kickAxis = axis; S.kickT = P.kickTime;
    end

    function doReset()
        S = initState(); resetLog();
    end

    function togglePause()
        paused = ~paused;
        if paused, btnPause.Text = 'Resume'; else, btnPause.Text = 'Pause'; end
    end

    function onClose(~,~)
        try, stop(tmr); delete(tmr); catch, end
        delete(fig);
    end
end

function y = clamp(x,a,b)
y = min(max(x,a),b);
end
