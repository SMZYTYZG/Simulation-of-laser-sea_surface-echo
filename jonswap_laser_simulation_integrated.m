function [eta, X, Y, beamInfo] = jonswap_laser_simulation_integrated(p)
% JONSWAP_LASER_SIMULATION_INTEGRATED
% 一个文件版：JONSWAP线性滤波法海面 + 激光反射 + 海水透射/衰减
%
% 运行示例：
%   p = struct();
%   p.U = 10;                 % 风速 m/s
%   p.fetch = 10e3;           % 风区长度 m
%   p.Nx = 128;               % x方向网格数
%   p.Ny = 128;               % y方向网格数
%   p.dx = 1;                 % x方向网格间距 m
%   p.dy = 1;                 % y方向网格间距 m
%   p.windDirDeg = 45;        % 主风向/主传播方向 deg
%   p.incAngleDeg = 15;       % 入射角：相对竖直向下方向 deg
%   p.azimuthDeg = 0;         % 激光水平面方位角 deg
%   p.beamPoint = [0, 0];     % 激光照射点附近坐标 [x,y]
%   p.seed = 1;               % 随机种子
%   p.doPlot = true;          % 是否绘图
%
%   % 海水传输参数
%   p.water.enable = true;    % 是否考虑海水传输
%   p.water.type = 2;         % 1=一类海水，2=二类海水，3=三类海水
%   p.water.depth = 5;        % 计算到水下垂直深度 m
%   p.water.Pin = 1;          % 入射光归一化功率
%   p.water.rho = 0.05;       % 水下等效后向散射/反射系数
%
%   [eta, X, Y, beamInfo] = jonswap_laser_simulation_integrated(p);
%
% 输出：
%   eta       海面高度矩阵
%   X, Y      海面网格坐标
%   beamInfo  激光反射、透射和功率衰减信息
%
% 说明：
%   本代码把所有函数都整合在一个 .m 文件中，不需要单独的 demo 文件。

    if nargin < 1
        p = struct();
    end
    p = applyDefaults(p);
    rng(p.seed);

    % 1. 生成JONSWAP线性滤波法海面
    [eta, X, Y, specInfo] = generateSeaSurface(p);

    % 2. 找到激光照射点附近的网格点
    [ix, iy] = findNearestGridIndex(X, Y, p.beamPoint(1), p.beamPoint(2));
    hitPoint = [X(iy, ix), Y(iy, ix), eta(iy, ix)];

    % 3. 由高度场梯度计算局部单位法向量
    [dzdy, dzdx] = gradient(eta, p.dy, p.dx);
    n = [-dzdx(iy, ix), -dzdy(iy, ix), 1];
    n = n / norm(n);

    % 4. 构造入射光方向 k，k指向海面
    theta = p.incAngleDeg * pi / 180;
    phi   = p.azimuthDeg * pi / 180;
    k = [sin(theta)*cos(phi), sin(theta)*sin(phi), -cos(theta)];
    k = k / norm(k);

    % 5. 反射方向：r = k - 2(k·n)n
    r = k - 2 * dot(k, n) * n;
    r = r / norm(r);

    % 6. 计算海水透射和传播衰减
    if p.water.enable
        waterInfo = computeWaterTransmission(k, n, p.water);
    else
        waterInfo = struct();
        waterInfo.enable = false;
        waterInfo.t = [NaN, NaN, NaN];
    end

    % 7. 组织光线绘图点
    Lair = p.beamLength;
    incStart = hitPoint - Lair * k;
    incEnd   = hitPoint;
    refStart = hitPoint;
    refEnd   = hitPoint + Lair * r;
    normalEnd = hitPoint + 0.35 * Lair * n;

    transStart = hitPoint;
    if p.water.enable && all(isfinite(waterInfo.t))
        transEnd = hitPoint + p.water.drawLength * waterInfo.t;
    else
        transEnd = [NaN, NaN, NaN];
    end

    % 8. 输出结果
    beamInfo = struct();
    beamInfo.hitPoint = hitPoint;
    beamInfo.normal = n;
    beamInfo.k = k;
    beamInfo.r = r;
    beamInfo.t = waterInfo.t;
    beamInfo.incStart = incStart;
    beamInfo.incEnd = incEnd;
    beamInfo.refStart = refStart;
    beamInfo.refEnd = refEnd;
    beamInfo.transStart = transStart;
    beamInfo.transEnd = transEnd;
    beamInfo.normalEnd = normalEnd;
    beamInfo.localSlopeX = dzdx(iy, ix);
    beamInfo.localSlopeY = dzdy(iy, ix);
    beamInfo.specInfo = specInfo;
    beamInfo.water = waterInfo;

    % 9. 绘图
    if p.doPlot
        drawScene(X, Y, eta, beamInfo, p);
    end
end

%% ========================= 默认参数 =========================
function p = applyDefaults(p)
    p = setDefault(p, 'U', 10);
    p = setDefault(p, 'fetch', 10e3);
    p = setDefault(p, 'Nx', 128);
    p = setDefault(p, 'Ny', 128);
    p = setDefault(p, 'dx', 1);
    p = setDefault(p, 'dy', 1);
    p = setDefault(p, 'windDirDeg', 45);
    p = setDefault(p, 'gamma', 3.3);
    p = setDefault(p, 'g', 9.8);
    p = setDefault(p, 'incAngleDeg', 15);
    p = setDefault(p, 'azimuthDeg', 0);
    p = setDefault(p, 'beamPoint', [0, 0]);
    p = setDefault(p, 'beamLength', 6);
    p = setDefault(p, 'seed', 1);
    p = setDefault(p, 'targetHs', []);
    p = setDefault(p, 'doPlot', true);
    p = setDefault(p, 'showNormal', false);
    p = setDefault(p, 'showTransmitted', true);
    p = setDefault(p, 'showWaterText', true);
    p = setDefault(p, 'titlePrefix', 'JONSWAP海面激光束模拟');

    if ~isfield(p, 'water') || isempty(p.water)
        p.water = struct();
    end
    p.water = setDefault(p.water, 'enable', true);
    p.water = setDefault(p.water, 'type', 2);          % 1、2、3类海水
    p.water = setDefault(p.water, 'depth', 5);         % 水下垂直深度 m
    p.water = setDefault(p.water, 'Pin', 1);           % 入射光归一化功率
    p.water = setDefault(p.water, 'rho', 0.05);        % 简化后向散射/反射系数
    p.water = setDefault(p.water, 'nAir', 1.0003);     % 空气折射率
    p.water = setDefault(p.water, 'nWater', 1.333);    % 海水折射率
    p.water = setDefault(p.water, 'a', []);            % 可手动指定吸收系数
    p.water = setDefault(p.water, 'b', []);            % 可手动指定散射系数
    p.water = setDefault(p.water, 'c', []);            % 可手动指定总衰减系数
    p.water = setDefault(p.water, 'drawLength', 5);    % 图中水下透射光长度
end

function s = setDefault(s, name, value)
    if ~isfield(s, name) || isempty(s.(name))
        s.(name) = value;
    end
end

%% ========================= 海面生成：JONSWAP + SWOP + IFFT =========================
function [eta, X, Y, info] = generateSeaSurface(p)
    Lx = p.Nx * p.dx;
    Ly = p.Ny * p.dy;

    x = ((0:p.Nx-1) - floor(p.Nx/2)) * p.dx;
    y = ((0:p.Ny-1) - floor(p.Ny/2)) * p.dy;
    [X, Y] = meshgrid(x, y);

    dkx = 2*pi / Lx;
    dky = 2*pi / Ly;

    if mod(p.Nx, 2) == 0
        kx = (-p.Nx/2 : p.Nx/2-1) * dkx;
    else
        kx = (-(p.Nx-1)/2 : (p.Nx-1)/2) * dkx;
    end

    if mod(p.Ny, 2) == 0
        ky = (-p.Ny/2 : p.Ny/2-1) * dky;
    else
        ky = (-(p.Ny-1)/2 : (p.Ny-1)/2) * dky;
    end

    [KX, KY] = meshgrid(kx, ky);
    K = sqrt(KX.^2 + KY.^2);
    Theta = wrapToPiLocal(atan2(KY, KX) - p.windDirDeg*pi/180);

    % 深水波色散关系：omega = sqrt(g*k)
    Omega = sqrt(p.g * K);
    Omega(K == 0) = eps;

    % JONSWAP频率谱
    Sj = jonswapSpectrum(Omega, p.U, p.fetch, p.gamma, p.g);

    % SWOP方向扩展函数
    D = swopDirectional(Omega, Theta, p.U, p.fetch, p.g);

    % 频率谱映射到波数谱：S(k,theta)=S(omega)*D*domega/dk
    domega_dk = p.g ./ (2 * Omega);
    S2 = Sj .* D .* domega_dk;
    S2(K == 0) = 0;

    % 复高斯白噪声，经频域滤波后IFFT得到海面高度
    Ar = (randn(p.Ny, p.Nx) + 1i * randn(p.Ny, p.Nx)) / sqrt(2);
    H = Ar .* sqrt(max(S2, 0)) * sqrt(dkx * dky) * 2*pi;

    eta = real(ifft2(ifftshift(H))) * p.Nx * p.Ny;
    eta = eta - mean(eta(:));

    % 可选：强行缩放到指定有效波高
    Hs0 = 4 * std(eta(:));
    if ~isempty(p.targetHs) && Hs0 > 0
        eta = eta * (p.targetHs / Hs0);
    end

    info = struct();
    info.Lx = Lx;
    info.Ly = Ly;
    info.kx = kx;
    info.ky = ky;
    info.KX = KX;
    info.KY = KY;
    info.K = K;
    info.Theta = Theta;
    info.Omega = Omega;
    info.Sj = Sj;
    info.D = D;
    info.S2 = S2;
    info.Hs = 4 * std(eta(:));
    info.maxHeight = max(eta(:));
    info.minHeight = min(eta(:));
    info.meanHeight = mean(eta(:));

    xbar = p.g * p.fetch / p.U^2;
    alpha = 0.076 * xbar^(-0.22);
    omega_p = 22 * (p.g^2 / (p.U * p.fetch))^(1/3);

    info.xbar = xbar;
    info.alpha = alpha;
    info.omega_p = omega_p;
    info.Tp = 2*pi / omega_p;
end

function Sj = jonswapSpectrum(omega, U, fetch, gamma, g)
    xbar = g * fetch / U^2;
    alpha = 0.076 * xbar^(-0.22);
    omega_p = 22 * (g^2 / (U * fetch))^(1/3);

    sigma = 0.07 * ones(size(omega));
    sigma(omega > omega_p) = 0.09;

    r = exp(-(omega - omega_p).^2 ./ (2 * sigma.^2 * omega_p^2));
    Sj = alpha * g^2 .* omega.^(-5) .* ...
         exp(-(5/4) * (omega_p ./ omega).^4) .* gamma.^r;

    Sj(~isfinite(Sj)) = 0;
    Sj(omega <= 0) = 0;
end

function D = swopDirectional(omega, theta, U, fetch, g)
    omega_p = 22 * (g^2 / (U * fetch))^(1/3);

    pcoef = 0.5 + 0.82 * exp(-0.5 * (omega ./ omega_p).^4);
    qcoef = 0.32 * exp(-0.5 * (omega ./ omega_p).^4);

    D = zeros(size(theta));
    mask = abs(theta) <= pi/2;

    D(mask) = (1/pi) * (0.5 + ...
              pcoef(mask).*cos(2*theta(mask)) + ...
              qcoef(mask).*cos(4*theta(mask)));

    D(D < 0) = 0;
end

%% ========================= 海水透射与衰减 =========================
function waterInfo = computeWaterTransmission(k, n, water)
    k = k(:).';%先把向量拉平（竖直），然后取非共轭转置
    n = n(:).';
    k = k / norm(k);
    n = n / norm(n);

    n1 = water.nAir;
    n2 = water.nWater;
    Pin = water.Pin;
    depth = water.depth;
    rho = water.rho;

    [a, b, c, waterName] = getWaterCoefficients(water);

    % 局部入射角：k指向海面，n指向空气侧
    cosI = -dot(k, n);
    if cosI < 0
        n = -n;
        cosI = -dot(k, n);
    end
    cosI = max(min(cosI, 1), 0);
    thetaI = acos(cosI);

    % Snell公式：n1*sin(theta_i)=n2*sin(theta_t)
    etaRel = n1 / n2;
    sinT2 = etaRel^2 * max(0, 1 - cosI^2);

    if sinT2 > 1
        % 全反射，空气到海水通常不会出现，这里只是保护程序
        totalInternalReflection = true;
        cosT = NaN;
        thetaT = NaN;
        t = [NaN, NaN, NaN];
        RF = 1;
        TF = 0;
        P_reflected = Pin;
        P_trans0 = 0;
        pathDown = Inf;
        P_underwater_depth = 0;
        P_echo_underwater = 0;
        P_echo_total = P_reflected;
    else
        totalInternalReflection = false;
        cosT = sqrt(max(0, 1 - sinT2));
        thetaT = acos(cosT);

        % 折射方向，指向海水内部
        t = etaRel * k + (etaRel*cosI - cosT) * n;
        t = t / norm(t);

        % Fresnel非偏振反射率
        Rs = ((n1*cosI - n2*cosT) / (n1*cosI + n2*cosT))^2;
        Rp = ((n1*cosT - n2*cosI) / (n1*cosT + n2*cosI))^2;
        RF = 0.5 * (Rs + Rp);  %海面反射率
        TF = 1 - RF;           %海面透射率

        % 界面反射功率和刚进入海水的功率
        P_reflected = Pin * RF;
        P_trans0 = Pin * TF;

        % 到达垂直深度depth时，实际斜向路程 l=depth/|t_z|
        pathDown = depth / max(abs(t(3)), eps);

        % Beer-Lambert衰减：P(l)=P0*exp(-c*l)
        P_underwater_depth = P_trans0 * exp(-c * pathDown);

        % 简化水下返回项：下行和上行都衰减一次
        P_echo_underwater = P_trans0 * rho * exp(-c * (2*pathDown));
        P_echo_total = P_reflected + P_echo_underwater;%海面上总的回波功率
    end

    waterInfo = struct();
    waterInfo.enable = true;
    waterInfo.waterType = water.type;
    waterInfo.waterName = waterName;
    waterInfo.a = a;
    waterInfo.b = b;
    waterInfo.c = c;
    waterInfo.nAir = n1;
    waterInfo.nWater = n2;
    waterInfo.thetaI = thetaI;
    waterInfo.thetaIDeg = thetaI * 180/pi;
    waterInfo.thetaT = thetaT;
    waterInfo.thetaTDeg = thetaT * 180/pi;
    waterInfo.cosI = cosI;
    waterInfo.cosT = cosT;
    waterInfo.t = t;
    waterInfo.RF = RF;
    waterInfo.TF = TF;
    waterInfo.Pin = Pin;
    waterInfo.P_reflected = P_reflected;
    waterInfo.P_trans0 = P_trans0;
    waterInfo.depth = depth;
    waterInfo.pathDown = pathDown;
    waterInfo.P_underwater_depth = P_underwater_depth;
    waterInfo.P_echo_underwater = P_echo_underwater;
    waterInfo.P_echo_total = P_echo_total;
    waterInfo.totalInternalReflection = totalInternalReflection;
end

function [a, b, c, waterName] = getWaterCoefficients(water)
    switch water.type
        case 1
            a0 = 0.031; b0 = 0.032; c0 = 0.063;
            waterName = '1类海水';
        case 2
            a0 = 0.081; b0 = 0.070; c0 = 0.151;
            waterName = '2类海水';
        case 3
            a0 = 0.135; b0 = 0.112; c0 = 0.247;
            waterName = '3类海水';
        otherwise
            warning('water.type应取1、2或3，当前自动采用2类海水。');
            a0 = 0.081; b0 = 0.070; c0 = 0.151;
            waterName = '2类海水';
    end

    if isfield(water, 'a') && ~isempty(water.a)
        a = water.a;
    else
        a = a0;
    end

    if isfield(water, 'b') && ~isempty(water.b)
        b = water.b;
    else
        b = b0;
    end

    if isfield(water, 'c') && ~isempty(water.c)
        c = water.c;
    else
        c = a + b;
    end
end

%% ========================= 绘图 =========================
function drawScene(X, Y, eta, beamInfo, p)
    figure('Name', 'JONSWAP Laser Simulation Integrated', 'Color', 'w');

    surf(X, Y, eta, 'EdgeColor', 'none');
    shading interp;
    hold on;
    axis tight;
    view(45, 28);

    % 坐标轴标签：英文和数字用 Times New Roman
    xlabel('x / m', 'FontName', 'Times New Roman', 'FontSize', 12);
    ylabel('y / m', 'FontName', 'Times New Roman', 'FontSize', 12);
    zlabel('z / m', 'FontName', 'Times New Roman', 'FontSize', 12);

    % 坐标轴刻度数字用 Times New Roman
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);

    colormap(parula);
    colorbar;
    grid on;

    % 入射光：蓝色
    plot3([beamInfo.incStart(1), beamInfo.incEnd(1)], ...
          [beamInfo.incStart(2), beamInfo.incEnd(2)], ...
          [beamInfo.incStart(3), beamInfo.incEnd(3)], ...
          'b-', 'LineWidth', 4);

    % 反射光：黑色
    plot3([beamInfo.refStart(1), beamInfo.refEnd(1)], ...
          [beamInfo.refStart(2), beamInfo.refEnd(2)], ...
          [beamInfo.refStart(3), beamInfo.refEnd(3)], ...
          'k-', 'LineWidth', 4);

    % 透射进入海水的光：红色虚线
    if p.water.enable && p.showTransmitted && all(isfinite(beamInfo.transEnd))
        plot3([beamInfo.transStart(1), beamInfo.transEnd(1)], ...
              [beamInfo.transStart(2), beamInfo.transEnd(2)], ...
              [beamInfo.transStart(3), beamInfo.transEnd(3)], ...
              'r--', 'LineWidth', 3);
    end

    % 命中点
    plot3(beamInfo.hitPoint(1), beamInfo.hitPoint(2), beamInfo.hitPoint(3), ...
          'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);

    % 法向量：绿色虚线
    if p.showNormal
        plot3([beamInfo.hitPoint(1), beamInfo.normalEnd(1)], ...
              [beamInfo.hitPoint(2), beamInfo.normalEnd(2)], ...
              [beamInfo.hitPoint(3), beamInfo.normalEnd(3)], ...
              'g--', 'LineWidth', 1.8);
    end

    % 标题：中文用宋体，英文 JONSWAP 用 Times New Roman
    titleStr = sprintf(['\\fontname{Times New Roman}JONSWAP' ...
                        '\\fontname{SimSun}海面激光束模拟：入射角 ' ...
                        '\\fontname{Times New Roman}%g°' ...
                        '\\fontname{SimSun}，%s'], ...
                        p.incAngleDeg, beamInfo.water.waterName);

    title(titleStr, ...
          'FontSize', 14, ...
          'Interpreter', 'tex');

    % 图例：中文用宋体
    legendText = {'海面', '入射光', '反射光'};

    if p.water.enable && p.showTransmitted
        legendText{end+1} = '透射入海光';
    end

    legend(legendText, ...
           'Location', 'best', ...
           'FontName', 'SimSun', ...
           'FontSize', 11);

    % 给 z 方向留一点空间，避免标题或光线显示太挤
    zLimits = zlim;
    zPad = 0.25 * max(1, zLimits(2) - zLimits(1));
    zlim([zLimits(1), zLimits(2) + zPad]);

    hold off;
end

%% ========================= 小工具函数 =========================
function [ix, iy] = findNearestGridIndex(X, Y, x0, y0)
    D2 = (X - x0).^2 + (Y - y0).^2;
    [~, idx] = min(D2(:));
    [iy, ix] = ind2sub(size(X), idx);
end

function a = wrapToPiLocal(a)
    a = mod(a + pi, 2*pi) - pi;
end
