function result = jonswap_echo_power_multiwind_angle_fixed(p)%主程序
% JONSWAP_ECHO_POWER_MULTIWIND_ANGLE_FIXED
% =============================================================
% 功能：
%   在原 jonswap_laser_simulation_integrated.m 的 JONSWAP 线性滤波法海面、
%   局部法向量、镜面反射和 Fresnel 反射思想基础上，进一步计算：
%       1）不同海面风速 U 下的随机 JONSWAP 海面；
%       2）不同探测倾角 theta_d 下的激光照明区域；
%       3）每个有效海面面元的峰值回波功率 P_{ri,0}；
%       4）按传播时延和时间高斯脉冲 q(t) 累加得到 P_r(t)；
%       5）输出峰值功率、积分能量、半高宽 FWHM 和有效面元数量。
%
% 运行方式一：直接运行默认参数
%   result = jonswap_echo_power_multiwind_angle_fixed();
%
% 运行方式二：自定义风速和探测倾角
% p = struct();
% 
%  p.windSpeeds      = [5 7 10];       % 海面风速，单位 m/s
%    p.detectAnglesDeg = [0 30 45 60];
% 
% p.echoMode = 'hybtid';
% p.useFovWeight = false;
% p.useFresnel = false;
% p.rhoConst = 0.03;
% 
% p.normalizeIlluminationPower = false;
% 
% p.dx = 0.1;
% p.dy = 0.1;
% p.Nx = 512;
% p.Ny = 512;
% 
% p.minBeamRadius = 0.02;
% p.minFootprintRadius = 0.02;
% 
% p.receiverFOVDeg = 8;
% p.divergenceDeg = 8;
% 
% p.seed = 1;
% p.doPlot = true;
% 
% result = jonswap_echo_power_multiwind_angle_fixed(p);

% 注意：
%   这里的“探测倾角”定义为：激光光轴与竖直向下方向之间的夹角。
%   theta_d=0 deg 表示近似垂直向下探测；theta_d 越大，光束越倾斜。
%
% 主要物理模型：
%   1. JONSWAP + SWOP 方向扩展函数 + 线性滤波法生成海面；
%   2. 用梯度法计算每个海面面元法向量；
%   3. 用光束圆锥和最小离散光斑半径判断“面元是否被照亮”；
%   4. 用接收视场判断“回波是否能被接收”，并可选加入镜面方向增强；
%   5. 用单面元峰值回波功率公式计算 P_{ri,0}；
%   6. 用用户给定的时间高斯功率 q(t) 按传播时延累加 P_r(t)。
%
% =============================================================

    if nargin < 1
        p = struct();
    end

    % 补充默认参数。所有重要参数都集中在 applyEchoDefaults 里面，方便修改。
    p = applyEchoDefaults(p);

    % 为了让每次运行可复现，固定随机种子。
    % 如果希望每次随机海面不同，可以把 p.seed 设置为空 [] 或者每次换一个数。
    if ~isempty(p.seed)
        rng(p.seed);
    end

    % 时间轴：用于把各个面元回波按传播时延叠加为 P_r(t)
    % 若用户没有给定 timeAxis，则按 tau/20 的时间步长和默认窗口自动生成。
    if isempty(p.timeAxis)
        p.dt = p.tau / p.samplesPerPulseWidth;
        p.timeAxis = 0:p.dt:p.timeWindow;
    else
        p.dt = p.timeAxis(2) - p.timeAxis(1);
    end

    nU = numel(p.windSpeeds);
    nA = numel(p.detectAnglesDeg);

    % 结果矩阵，便于后续画图或写三线表。
    peakMatrix   = zeros(nU, nA);    % 峰值功率
    energyMatrix = zeros(nU, nA);    % 积分能量
    fwhmMatrix   = zeros(nU, nA);    % 半高宽
    neffMatrix   = zeros(nU, nA);    % 有效面元数量
    hsVector     = zeros(nU, 1);     % 每个风速下的有效波高

    % result.case(iu,ia) 存放每一个风速-倾角工况的完整回波曲线和统计量。
    result = struct();%创建一个结构体数组
    result.p = p;  %把仿真参数p放在结构体里面
    result.case = repmat(struct(), nU, nA);

    fprintf('\n========== JONSWAP 多风速-多探测倾角激光回波功率仿真开始 ==========%s', newline);

    for iu = 1:nU
        U = p.windSpeeds(iu);

        % ---------------------------------------------------------
        % 1. 当前风速下生成 JONSWAP 随机海面
        % ---------------------------------------------------------
        pSea = p;
        pSea.U = U;

        % 如果 p.sameRandomPhaseForDifferentWind=true，则每个风速用同一个随机相位，
        % 这样更容易比较“只改变风速”造成的影响。
        % 如果设置为 false，则不同风速使用不同随机海面。
        if ~isempty(p.seed)
            if p.sameRandomPhaseForDifferentWind
                rng(p.seed);
            else
                rng(p.seed + iu - 1);
            end
        end

        [eta, X, Y, specInfo] = generateJonswapSea(pSea);
        hsVector(iu) = specInfo.Hs;

        % ---------------------------------------------------------
        % 2. 当前海面的所有面元法向量和面积
        % ---------------------------------------------------------
        facet = computeFacetGeometry(eta, p.dx, p.dy);

        fprintf('风速 U = %.2f m/s：Hs = %.4f m，开始扫描探测倾角...\n', U, specInfo.Hs);

        for ia = 1:nA
            thetaD = p.detectAnglesDeg(ia);

            % -----------------------------------------------------
            % 3. 对当前探测倾角计算回波功率曲线
            % -----------------------------------------------------
            echo = simulateOneEchoCase(X, Y, eta, facet, thetaD, pSea); %在当前海面 eta 上，使用当前探测倾角 thetaD，计算一次完整的回波结果

            % 保存完整工况结果
            result.case(iu, ia).U = U;
            result.case(iu, ia).thetaD = thetaD;
            result.case(iu, ia).timeAxis = p.timeAxis;%保存时间轴
            result.case(iu, ia).PrSurface = echo.PrSurface;%海气界面反射/散射形成的回波功率曲线
            result.case(iu, ia).PrWater = echo.PrWater;%水下返回分量
            result.case(iu, ia).PrTotal = echo.PrTotal;%总回波
            result.case(iu, ia).Ppeak = echo.Ppeak;%峰值功率
            result.case(iu, ia).Energy = echo.Energy;%积分得到能量
            result.case(iu, ia).FWHM = echo.FWHM;  %半高全宽
            result.case(iu, ia).Neff = echo.Neff;  %有效面元数量
            result.case(iu, ia).Nillum = echo.Nillum;%被照亮的面元
            result.case(iu, ia).Nfov = echo.Nfov;
            result.case(iu, ia).maxPri0 = echo.maxPri0;
            result.case(iu, ia).meanCosI = echo.meanCosI;
            result.case(iu, ia).meanR = echo.meanR;
            result.case(iu, ia).meanRho = echo.meanRho;
            result.case(iu, ia).specInfo = specInfo;

            % 保存矩阵结果
            peakMatrix(iu, ia)   = echo.Ppeak;
            energyMatrix(iu, ia) = echo.Energy;
            fwhmMatrix(iu, ia)   = echo.FWHM;
            neffMatrix(iu, ia)   = echo.Neff;

            fprintf('  theta_d = %5.1f deg：Ppeak = %.4e W，E = %.4e J，FWHM = %.4e s，Neff = %d，Nillum = %d\n', ...
                    thetaD, echo.Ppeak, echo.Energy, echo.FWHM, echo.Neff, echo.Nillum);
        end
    end

    % 汇总结果
    result.windSpeeds = p.windSpeeds;
    result.detectAnglesDeg = p.detectAnglesDeg;%探测倾角
    result.timeAxis = p.timeAxis;
    result.peakMatrix = peakMatrix;  %保存峰值功率矩阵
    result.energyMatrix = energyMatrix;
    result.fwhmMatrix = fwhmMatrix;  
    result.neffMatrix = neffMatrix;
    result.hsVector = hsVector;

    % 用 table 输出更适合写论文三线表的数据
    result.summaryTable = makeSummaryTable(result);

    % 绘图
    if p.doPlot
        plotEchoWaveforms(result);
        plotEchoMetrics(result);
    end

    % 可选保存 mat 文件
    if p.saveMat
        save(p.matFileName, 'result');
        fprintf('结果已经保存到 MAT 文件：%s\n', p.matFileName);
    end

    fprintf('========== 仿真结束 ==========%s\n', newline);
end

%% =============================================================
%  默认参数
% =============================================================
function p = applyEchoDefaults(p)
    % ---------------- 多工况扫描参数 ----------------
    p = setDefault(p, 'windSpeeds', [5 7 10]);          % 风速集合，单位 m/s
    p = setDefault(p, 'detectAnglesDeg', [0 45 60]);    % 探测倾角集合，单位 deg
    p = setDefault(p, 'sameRandomPhaseForDifferentWind', true);

    % ---------------- JONSWAP 海面参数 ----------------
    p = setDefault(p, 'fetch', 10e3);       % 风区长度，单位 m
    p = setDefault(p, 'gamma', 3.3);        % JONSWAP 谱峰增强因子
    p = setDefault(p, 'g', 9.8);            % 重力加速度，单位 m/s^2
    p = setDefault(p, 'windDirDeg', 45);    % 主风向/主传播方向，单位 deg
    p = setDefault(p, 'Nx', 128);           % x 方向网格数
    p = setDefault(p, 'Ny', 128);           % y 方向网格数
    p = setDefault(p, 'dx', 1);             % x 方向网格间隔，单位 m
    p = setDefault(p, 'dy', 1);             % y 方向网格间隔，单位 m
    p = setDefault(p, 'targetHs', []);      % 若非空，则把海面缩放到指定有效波高
    p = setDefault(p, 'seed', 1);           % 随机种子
    p = setDefault(p, 'useJacobianOverK', true); % 频率谱映射到二维波数谱时是否除以 K

    % ---------------- 激光和接收系统参数 ----------------
    p = setDefault(p, 'H', 5);              % 发射/接收系统距离平均海面的高度，单位 m
    p = setDefault(p, 'sensorXY', [0 0]);   % 发射/接收系统水平位置，单位 m
    p = setDefault(p, 'azimuthDeg', 0);     % 激光倾斜方向在水平面的方位角，单位 deg
    p = setDefault(p, 'divergenceDeg', 8);  % 激光束散角，全角，单位 deg
    p = setDefault(p, 'receiverFOVDeg', 8); % 接收视场角，全角，单位 deg
    p = setDefault(p, 'minBeamRadius', 0.02); % 避免 theta=0 且 R 很小时光斑面积为 0
    p = setDefault(p, 'minFootprintRadius', 1.5*max(p.dx, p.dy)); % 网格较粗时，保证光斑至少覆盖若干面元，避免有效面元为0

    % 回波模型选择：
    %   'scatter'  ：海面散射回波模型，只要面元被照亮且位于接收视场内就贡献回波。推荐用于海杂波功率仿真。
    %   'hybrid'   ：散射 + 镜面增强，镜面方向越接近接收器，权重越大。
    %   'specular' ：严格镜面反射返回模型，只有镜面反射方向进入接收器才贡献回波，容易出现全零。
    p = setDefault(p, 'echoMode', 'scatter');
    p = setDefault(p, 'normalizeIlluminationPower', true); % 把照亮面元的入射峰值功率归一化到总峰值功率P0
    p = setDefault(p, 'specularExponent', 20);     % hybrid模式下的镜面增强指数
    p = setDefault(p, 'diffuseFloor', 0.05);       % hybrid模式下的最低散射背景权重
    p = setDefault(p, 'P0', 100);           % 发射脉冲峰值功率，单位 W
    p = setDefault(p, 'tau', 5e-9);         % 高斯脉冲宽度参数，单位 s
    p = setDefault(p, 'lambda', 905e-9);    % 激光波长，单位 m；本代码暂不直接使用
    p = setDefault(p, 'tauT', 0.95);        % 发射光学系统透过率
    p = setDefault(p, 'tauR', 0.95);        % 接收光学系统透过率
    p = setDefault(p, 'tauA', 0.97);        % 往返大气透过率等效系数
    p = setDefault(p, 'receiverDiameter', 0.03); % 接收孔径直径，单位 m
    p.receiverArea = pi * (p.receiverDiameter/2)^2;

    % 反射率设置：
    % useFresnel=true 表示每个面元都根据局部入射角计算 Fresnel 反射率；
    % useFresnel=false 表示所有面元使用固定等效反射率 rhoConst。
    p = setDefault(p, 'useFresnel', true);
    p = setDefault(p, 'rhoConst', 0.03);
    p = setDefault(p, 'nAir', 1.0003);
    p = setDefault(p, 'nWater', 1.333);

    % 距离筛选。Inf 表示不限制最大距离。
    p = setDefault(p, 'minRange', 0);
    p = setDefault(p, 'maxRange', Inf);

    % 是否使用平滑接收视场权重。
    % false：只要反射方向落入视场就接收，视场内权重为 1；
    % true ：视场边缘权重按 Gaussian 下降，更接近实际接收系统。
    p = setDefault(p, 'useFovWeight', false);

    % ---------------- 时间采样参数 ----------------
    p = setDefault(p, 'c0', 3e8);            % 空气中光速，单位 m/s
    p = setDefault(p, 'samplesPerPulseWidth', 20); % 一个脉宽内采样点数
    p = setDefault(p, 'timeWindow', 150e-9); % 默认采样窗口，单位 s
    p = setDefault(p, 'timeAxis', []);       % 用户可手动指定时间轴，例如 0:0.1e-9:200e-9

    % ---------------- 可选水下返回项 ----------------
    % 本主模型以海面气-海界面回波为主。若需要把透射入海后的水下返回也叠加，
    % 可把 enableWaterReturn 改为 true。这里采用固定深度、近似原路返回的工程模型。
    p = setDefault(p, 'enableWaterReturn', false);
    p = setDefault(p, 'waterDepth', 5);      % 等效水下散射深度，单位 m
    p = setDefault(p, 'waterRho', 0.02);     % 水下等效后向散射/反射系数
    p = setDefault(p, 'waterC', 0.151);      % 海水总衰减系数，单位 1/m；二类海水约 0.151

    % ---------------- 绘图与保存 ----------------
    p = setDefault(p, 'doPlot', true);
    p = setDefault(p, 'plotNormalizedWaveform', false); % true 时绘制归一化波形，false 时绘制实际功率
    p = setDefault(p, 'saveMat', false);
    p = setDefault(p, 'matFileName', 'jonswap_echo_power_result.mat');
end

function s = setDefault(s, name, value)
    if ~isfield(s, name) || isempty(s.(name))
        s.(name) = value;
    end
end

%% =============================================================
%  JONSWAP 线性滤波法生成海面
% =============================================================
function [eta, X, Y, info] = generateJonswapSea(p)
    % 计算区域物理长度
    Lx = p.Nx * p.dx;
    Ly = p.Ny * p.dy;

    % 空间网格，中心放在 (0,0)，便于激光从中心附近入射
    x = ((0:p.Nx-1) - floor(p.Nx/2)) * p.dx;
    y = ((0:p.Ny-1) - floor(p.Ny/2)) * p.dy;
    [X, Y] = meshgrid(x, y);

    % 波数分辨率
    dkx = 2*pi / Lx;
    dky = 2*pi / Ly;

    % 构造二维波数网格。为了和 ifftshift 配合，这里使用中心化波数。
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

    % 波浪传播方向相对于主风向的偏离角
    Theta = wrapToPiLocal(atan2(KY, KX) - deg2radLocal(p.windDirDeg));

    % 深水波色散关系：omega = sqrt(gK)
    Omega = sqrt(p.g * K);
    Omega(K == 0) = eps;

    % 一维 JONSWAP 频率谱 S_J(omega)
    Sj = jonswapSpectrum(Omega, p.U, p.fetch, p.gamma, p.g);

    % SWOP 方向扩展函数 D(omega,theta)
    D = swopDirectional(Omega, Theta, p.U, p.fetch, p.g);

    % 由频率谱映射到二维波数谱。
    % 文档建议 S2D = S_J * D * (domega/dK) / K。
    % 原始代码里是 S2 = S_J * D * domega_dk，这里保留开关，方便对比。
    domega_dk = p.g ./ (2 * Omega);
    if p.useJacobianOverK
        S2 = Sj .* D .* domega_dk ./ max(K, eps);
    else
        S2 = Sj .* D .* domega_dk;
    end
    S2(K == 0) = 0;
    S2(~isfinite(S2)) = 0;
    S2(S2 < 0) = 0;

    % 复高斯白噪声，经 sqrt(S2) 滤波后 IFFT 得到海面高度。
    Ar = (randn(p.Ny, p.Nx) + 1i * randn(p.Ny, p.Nx)) / sqrt(2);
    H = Ar .* sqrt(S2) * sqrt(dkx * dky) * 2*pi;

    % MATLAB ifft2 自带 1/(NxNy) 归一化，因此乘回 NxNy。
    eta = real(ifft2(ifftshift(H))) * p.Nx * p.Ny;

    % 去掉平均高度，避免海面整体上移或下移。
    eta = eta - mean(eta(:));

    % 若给定 targetHs，则把海面有效波高缩放到目标值。
    Hs0 = 4 * std(eta(:));
    if ~isempty(p.targetHs) && Hs0 > 0
        eta = eta * (p.targetHs / Hs0);
    end

    % 输出谱信息，便于检查风速对海面谱峰和有效波高的影响。
    xbar = p.g * p.fetch / p.U^2;
    alpha = 0.076 * xbar^(-0.22);
    omega_p = 22 * (p.g^2 / (p.U * p.fetch))^(1/3);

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
    info.xbar = xbar;
    info.alpha = alpha;
    info.omega_p = omega_p;
    info.Tp = 2*pi / omega_p;
end

function Sj = jonswapSpectrum(omega, U, fetch, gamma, g)
    % JONSWAP 频率谱：
    % S_J(omega)=alpha*g^2*omega^(-5)*exp[-5/4*(omega_p/omega)^4]*gamma^r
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
    % SWOP 方向扩展函数：
    % D = C * [1/2 + p cos(2theta) + q cos(4theta)], |theta|<=pi/2
    omega_p = 22 * (g^2 / (U * fetch))^(1/3);

    pcoef = 0.5 + 0.82 * exp(-0.5 * (omega ./ omega_p).^4);
    qcoef = 0.32 * exp(-0.5 * (omega ./ omega_p).^4);

    D = zeros(size(theta));
    mask = abs(theta) <= pi/2;

    % 这里采用 C=1/pi，与原上传代码保持一致。
    D(mask) = (1/pi) * (0.5 + ...
              pcoef(mask).*cos(2*theta(mask)) + ...
              qcoef(mask).*cos(4*theta(mask)));

    % 方向函数不应为负，负值裁剪为 0。
    D(D < 0) = 0;
end

%% =============================================================
%  面元法向量和面积
% =============================================================
function facet = computeFacetGeometry(eta, dx, dy)
    % gradient(eta,dy,dx)：第一个输出是 y 方向导数，第二个输出是 x 方向导数。
    [eta_y, eta_x] = gradient(eta, dy, dx);

    denom = sqrt(eta_x.^2 + eta_y.^2 + 1);

    % 海面局部法向量，方向指向空气侧。
    nx = -eta_x ./ denom;
    ny = -eta_y ./ denom;
    nz =  1     ./ denom;

    % 面元实际面积近似：S_i = dx*dy*sqrt(1+eta_x^2+eta_y^2)
    area = dx * dy * denom;

    facet = struct();
    facet.eta_x = eta_x;
    facet.eta_y = eta_y;
    facet.nx = nx;
    facet.ny = ny;
    facet.nz = nz;
    facet.area = area;
end

%% =============================================================
%  单个风速 + 单个探测倾角下的回波功率仿真
% =============================================================
function echo = simulateOneEchoCase(X, Y, eta, facet, thetaD, p)
    % -------------------------------------------------------------
    % 1. 发射/接收系统位置和光轴方向
    % -------------------------------------------------------------
    O = [p.sensorXY(1), p.sensorXY(2), p.H];

    theta = deg2radLocal(thetaD);
    phi = deg2radLocal(p.azimuthDeg);

    % 光轴方向 k0 指向海面。thetaD 是相对竖直向下方向的夹角。
    k0 = [sin(theta)*cos(phi), sin(theta)*sin(phi), -cos(theta)];
    k0 = k0 / norm(k0);

    % 接收光轴方向为从海面返回到接收器的方向，即 -k0。
    recvAxis = -k0;

    % -------------------------------------------------------------
    % 2. 每个面元相对于传感器的几何量
    % -------------------------------------------------------------
    VX = X - O(1);
    VY = Y - O(2);
    VZ = eta - O(3);
    R = sqrt(VX.^2 + VY.^2 + VZ.^2);

    % kx,ky,kz 是从传感器指向面元的单位方向。
    kx = VX ./ max(R, eps);
    ky = VY ./ max(R, eps);
    kz = VZ ./ max(R, eps);

    % -------------------------------------------------------------
    % 3. 照明条件：面元是否落在激光束圆锥内
    % -------------------------------------------------------------
    % 原版本直接用 cosBeam >= cos(beta/2) 判断。这个判断本身没有错，
    % 但当 H=5 m、束散角=8°、网格间隔 dx=dy=1 m 时，海面处光斑半径
    % 只有约 5*tan(4°)=0.35 m，比一个网格还小，离散网格很容易没有面元被照亮。
    % 因此这里改成“光轴距离 + 最小有效光斑半径”的写法：
    %   axisDist  ：传感器到面元向量在光轴方向上的投影距离；
    %   perpDist  ：面元到光轴的垂直距离；
    %   beamRadius：真实几何光斑半径；
    %   effectiveBeamRadius：用于离散网格计算的有效光斑半径。
    % 当网格足够细时，effectiveBeamRadius≈beamRadius；当网格较粗时，
    % 用 p.minFootprintRadius 保证至少有若干面元参与计算，避免输出全零。
    beamHalfAngle = deg2radLocal(p.divergenceDeg / 2);
    axisDist = VX*k0(1) + VY*k0(2) + VZ*k0(3);
    perpDist = sqrt(max(R.^2 - axisDist.^2, 0));%perpDist 是面元到光轴的垂直距离

    beamRadius = axisDist .* tan(beamHalfAngle);   %   w=beamRadius
    beamRadius = max(beamRadius, p.minBeamRadius); %如果按几何公式算出来的光束半径太小，就强制给它一个最小半径。


    effectiveBeamRadius = max(beamRadius, p.minFootprintRadius);%光斑比网格还小，就可能没有任何网格点被照亮。这样后面的有效面元数量就是 0，回波功率也会全是 0

    illuminated = (axisDist > 0) & (perpDist <= effectiveBeamRadius);

    % 光斑内部采用高斯空间权重，使靠近光轴的面元权重大，边缘权重小。
    % 这里的高斯权重是空间照明权重，不是时间高斯脉冲；时间高斯脉冲仍在
    % accumulateGaussianEcho() 中用 q(t-t_i) 处理。
    beamWeight = exp(-2 * (perpDist ./ max(effectiveBeamRadius, eps)).^2);
    beamWeight(~illuminated) = 0;

    % 光束截面积：S_f = pi*w^2。这里使用 effectiveBeamRadius，
    % 与上面的离散光斑面积保持一致，避免粗网格下功率分配过大。
    Sf = pi * effectiveBeamRadius.^2;

    % -------------------------------------------------------------
    % 4. 局部入射角：cos(theta_i)=max(0,-k·n)
    % -------------------------------------------------------------
    dotKN = kx.*facet.nx + ky.*facet.ny + kz.*facet.nz;
    cosI = max(0, -dotKN);
    frontSide = cosI > 0;

    % -------------------------------------------------------------
    % 5. 镜面反射方向 r = k - 2(k·n)n
    % -------------------------------------------------------------
    rx = kx - 2*dotKN.*facet.nx;
    ry = ky - 2*dotKN.*facet.ny;
    rz = kz - 2*dotKN.*facet.nz;
    rNorm = sqrt(rx.^2 + ry.^2 + rz.^2);
    rx = rx ./ max(rNorm, eps);
    ry = ry ./ max(rNorm, eps);
    rz = rz ./ max(rNorm, eps);

    % -------------------------------------------------------------
    % 6. 接收判定
    % -------------------------------------------------------------
    % 这里要区分三个方向：
    %
    %   dirToReceiver = s_i ：从第 i 个面元指向接收器的方向
    %   r_i           = [rx, ry, rz] ：第 i 个面元的镜面反射方向
    %   recvAxis      = a_r ：接收器的接收光轴方向
    %
    % 如果研究严格镜面反射回波，则不能只判断“面元是否在接收视场内”，
    % 而应该判断：
    %
    %   1）镜面反射方向 r_i 是否指向接收器方向 s_i；
    %   2）镜面反射方向 r_i 是否落入接收器接收光轴 a_r 的视场范围内。
    %
    % 对应公式为：
    %
    %   r_i · s_i >= cos(delta_max)
    %
    %   r_i · a_r >= cos(Theta_FOV/2)
    %
    % 其中：
    %   delta_max 是允许的镜面返回角误差；
    %   Theta_FOV 是接收视场角。
    %
    % 注意：
    %   scatter 模式仍然可以只按照“接收器是否看得到该面元”来判断；
    %   specular 模式必须使用镜面反射方向判断；
    %   hybrid 模式介于二者之间，通常保留视场判断，并给镜面方向更高权重。

    % -------------------------------------------------------------
    % 6.1 面元指向接收器的方向 s_i
    % -------------------------------------------------------------
    % k_i = [kx, ky, kz] 是从传感器指向面元的入射方向。
    % 因此从面元指向接收器的方向为：
    %
    %   s_i = -k_i
    %
    dirToReceiverX = -kx;
    dirToReceiverY = -ky;
    dirToReceiverZ = -kz;

    % -------------------------------------------------------------
    % 6.2 面元方向是否位于接收器视场内
    % -------------------------------------------------------------
    % 这一项判断的是：
    %
    %   s_i · a_r >= cos(Theta_FOV/2)
    %
    % 它表示“接收器是否看得到这个面元”。
    % 对 scatter 模式有用。
    %
    cosPointToAxis = dirToReceiverX .* recvAxis(1) + ...
                     dirToReceiverY .* recvAxis(2) + ...
                     dirToReceiverZ .* recvAxis(3); %recvAxis为接收光轴方向为从海面返回到接收器的方向，即 -k0

    cosPointToAxis = max(min(cosPointToAxis, 1), -1);

    % -------------------------------------------------------------
    % 6.3 镜面反射方向是否指向接收器
    % -------------------------------------------------------------
    % 这一项判断的是：
    %
    %   r_i · s_i >= cos(delta_max)
    %
    % 其中 r_i = [rx, ry, rz] 是镜面反射方向，
    % s_i = dirToReceiver 是面元指向接收器的方向。
    %
    % 如果 r_i 和 s_i 越接近，说明反射光越可能真正打到接收器。
    %
    mirrorCos = rx .* dirToReceiverX + ...
                ry .* dirToReceiverY + ...
                rz .* dirToReceiverZ;

    mirrorCos = max(min(mirrorCos, 1), -1);%把余弦值锁定在-1到1

    % -------------------------------------------------------------
    % 6.4 镜面反射光是否落入接收视场
    % -------------------------------------------------------------
    % 这一项判断的是你刚才指出的关键问题：
    %
    %   r_i · a_r >= cos(Theta_FOV/2)
    %
    % 也就是说，真正用于接收视场判断的应该是“反射光方向 r_i”，
    % 而不是单纯的面元方向 s_i。
    %
    cosReflectToAxis = rx .* recvAxis(1) + ...
                       ry .* recvAxis(2) + ...
                       rz .* recvAxis(3);

    cosReflectToAxis = max(min(cosReflectToAxis, 1), -1);

    % -------------------------------------------------------------
    % 6.5 视场半角和镜面允许误差角
    % -------------------------------------------------------------
    fovHalfAngle = deg2radLocal(p.receiverFOVDeg / 2);%把接收视场角的一半，从“角度制”转换成“弧度制”

    % 如果没有单独设置镜面角容差，就默认用接收视场半角作为容差。
    % 如果你觉得镜面反射应该更严格，可以在默认参数中加入：
    %
    %   p.specularTolDeg = 1;
    %
    % 然后这里会使用 1° 作为镜面返回容差。
    %
    if isfield(p, 'specularTolDeg') && ~isempty(p.specularTolDeg)
        specHalfAngle = deg2radLocal(p.specularTolDeg);
    else
        specHalfAngle = fovHalfAngle;
    end

    % 面元是否位于接收器视场内
    inPointFOV = cosPointToAxis >= cos(fovHalfAngle);

    % 镜面反射方向是否真正指向接收器
    inMirrorReturn = mirrorCos >= cos(specHalfAngle);

    % 镜面反射光方向是否落入接收光轴视场内
    inReflectFOV = cosReflectToAxis >= cos(fovHalfAngle);

    % -------------------------------------------------------------
    % 6.6 根据回波模型选择接收判定方式
    % -------------------------------------------------------------
    switch lower(p.echoMode)

        case {'scatter', 'diffuse'}
            % scatter 模式：
            % 用于海面散射/海杂波功率仿真。
            % 此时不要求严格镜面反射返回，只要求接收器能够看到该面元。
            %
            % 判断条件：
            %   s_i · a_r >= cos(Theta_FOV/2)
            %
            inFOV = inPointFOV;
            angularWeight = ones(size(R));

        case {'specular', 'mirror'}
            % specular 模式：
            % 用于严格镜面反射回波。
            %
            % 必须同时满足：
            %   1）r_i · s_i >= cos(delta_max)
            %      即反射光真正指向接收器；
            %
            %   2）r_i · a_r >= cos(Theta_FOV/2)
            %      即反射光方向落入接收视场。
            %
            inFOV = inMirrorReturn & inReflectFOV;
            angularWeight = ones(size(R));

        case {'hybrid'}
            % hybrid 模式：
            % 在散射背景基础上加入镜面增强。
            %
            % 基础接收条件仍然用 inPointFOV，即接收器先要看得到该面元；
            % 然后根据 mirrorCos 增加镜面方向权重。
            %
            % mirrorCos 越接近 1，说明镜面反射方向越接近接收器方向，
            % 权重越大。
            %
            inFOV = inPointFOV;

            angularWeight = p.diffuseFloor + ...
                (1 - p.diffuseFloor) .* ...
                max(mirrorCos, 0).^p.specularExponent .* ...
                double(inReflectFOV);

        otherwise
            % 如果用户没有正确设置 echoMode，则默认按 scatter 处理。
            inFOV = inPointFOV;
            angularWeight = ones(size(R));
    end

    
% 可选：视场边缘加权。若不启用，则视场内权重为 1。
if p.useFovWeight

    switch lower(p.echoMode)
        case {'scatter', 'diffuse'}
            % 散射模式：接收器是否看得到该面元，用面元到接收器方向
            viewCos = cosPointToAxis;

        case {'specular', 'mirror'}
            % 镜面模式：用镜面反射方向是否进入接收轴
            viewCos = cosReflectToAxis;

        case {'hybrid'}
            % 混合模式：基础视场仍按面元方向，镜面增强由 angularWeight 控制
            viewCos = cosPointToAxis;

        otherwise
            viewCos = cosPointToAxis;
    end

    psi = acos(max(min(viewCos, 1), -1));
    sigmaFov = max(fovHalfAngle/2, eps);
    fovWeight = exp(-(psi./sigmaFov).^2) .* double(inFOV) .* angularWeight;

else
    fovWeight = double(inFOV) .* angularWeight;
end
    % 距离条件
    inRange = (R >= p.minRange) & (R <= p.maxRange);

    % 有效面元：被照亮 + 正面入射 + 位于接收视场 + 距离有效，按元素的逻辑与。
    valid = illuminated & frontSide & inFOV & inRange;

    % -------------------------------------------------------------
    % 7. Fresnel 反射率或固定反射率
    % -------------------------------------------------------------
    if p.useFresnel
        rho = fresnelReflectance(cosI, p.nAir, p.nWater); %程序就根据每个面元的局部入射角来计算 Fresnel 反射率
    else
        rho = p.rhoConst * ones(size(cosI)); %程序就不用 Fresnel 公式，而是把所有面元的反射率都设成同一个固定值
    end

    % -------------------------------------------------------------
    % 8. 单面元峰值回波功率 P_{ri,0}
    % -------------------------------------------------------------
    % 文档公式：
    % P_{ri,0}=P0*rho_i*tauT*tauR*tauA*(S_i cos(theta_i)/S_f)*(A_r/(pi R_i^2))
    % 这里的 P0 是发射脉冲峰值功率，时间变化不在这里重复计算，
    % 而是在后面用 q(t-t_i) 加入。
    geomReceive = p.receiverArea ./ (pi * max(R, eps).^2);

    % 入射功率分配项。理论公式中为 S_i*cos(theta_i)/S_f。
    % 在离散网格较粗时，直接使用该项可能出现两个问题：
    %   1）光斑比网格小，照亮面元数为0，导致回波全零；
    %   2）少数面元面积大于光斑面积，导致分配功率不稳定。
    % 因此默认使用 normalizeIlluminationPower=true，把照亮区域内的功率权重归一化，
    % 保证所有照亮面元分到的峰值功率之和不超过 P0；若要完全按公式直接计算，可设为 false。
    incidentRaw = facet.area .* cosI .* beamWeight ./ max(Sf, eps);%面元接收到的入射功率比例 = 面元有效投影面积 ÷ 光束截面积，再乘以光束空间分布权重
    incidentRaw(~(illuminated & frontSide)) = 0;
    incidentRaw(~isfinite(incidentRaw)) = 0;

    if p.normalizeIlluminationPower
        sumIncident = sum(incidentRaw(:));
        if sumIncident > 0
            incidentFrac = incidentRaw ./ sumIncident;%此处采用归一化
        else
            incidentFrac = zeros(size(incidentRaw));
        end
    else
        incidentFrac = incidentRaw;
    end

    Pri0 = p.P0 .* rho .* p.tauT .* p.tauR .* p.tauA .* incidentFrac .* geomReceive .* fovWeight;%p0表示激光发射脉冲的峰值发射功率，incidentFrac表示表示这个面元分到的入射功率比例
    Pri0(~valid) = 0;  %valid = illuminated & frontSide & inFOV & inRange;
    Pri0(~isfinite(Pri0)) = 0;

    % -------------------------------------------------------------
    % 9. 按传播时延累加海面回波 P_surface(t)
    % -------------------------------------------------------------
    % 单站近似：发射距离 R_t=R，接收距离 R_r=R，时延 t_i=2R/c0。
    delaySurface = 2 * R / p.c0;
    PrSurface = accumulateGaussianEcho(p.timeAxis, delaySurface(valid), Pri0(valid), p.tau);%时间轴，有效面元传播时延，有效面元的峰值回波功率，高斯脉冲宽度

    % -------------------------------------------------------------
    % 10. 可选水下返回项 P_water(t)
    % -------------------------------------------------------------
    if p.enableWaterReturn
        PrWater = simulateWaterReturn(p.timeAxis, R, cosI, rho, Pri0, valid, p);
    else
        PrWater = zeros(size(PrSurface));
    end

    PrTotal = PrSurface + PrWater;

    % -------------------------------------------------------------
    % 11. 提取峰值、能量、半高宽等指标
    % simulateOneEchoCase(...) 这一轮仿真的结果保存打包在一个结构体echo里面
    echo = struct();
    echo.PrSurface = PrSurface;
    echo.PrWater = PrWater;
    echo.PrTotal = PrTotal;
    echo.Ppeak = max(PrTotal);
    echo.Energy = trapz(p.timeAxis, PrTotal);
    echo.FWHM = calcFWHM(p.timeAxis, PrTotal);
    echo.Neff = nnz(valid);
    echo.Nillum = nnz(illuminated & frontSide);
    echo.Nfov = nnz(inFOV & inRange);
    echo.maxPri0 = max(Pri0(:));

    if nnz(valid) > 0
        echo.meanCosI = mean(cosI(valid));
        echo.meanR = mean(R(valid));
        echo.meanRho = mean(rho(valid));
    else
        echo.meanCosI = NaN;
        echo.meanR = NaN;
        echo.meanRho = NaN;
    end
end

%% =============================================================
%  Fresnel 非偏振平均反射率
% =============================================================
function RF = fresnelReflectance(cosI, n1, n2)
    % cosI 已经是 cos(theta_i)，theta_i 是空气入射到海水界面的局部入射角。
    cosI = max(min(cosI, 1), 0);

    etaRel = n1 / n2;
    sinT2 = etaRel^2 .* max(0, 1 - cosI.^2);

    % 空气到海水通常不会全反射，但这里仍然写保护。
    totalInternal = sinT2 > 1;
    cosT = sqrt(max(0, 1 - sinT2));

    Rs = ((n1*cosI - n2*cosT) ./ max(n1*cosI + n2*cosT, eps)).^2;
    Rp = ((n1*cosT - n2*cosI) ./ max(n1*cosT + n2*cosI, eps)).^2;
    RF = 0.5 * (Rs + Rp);

    RF(totalInternal) = 1;
    RF(~isfinite(RF)) = 0;
end

%% =============================================================
%  时间高斯脉冲回波累加
% =============================================================
function Pr = accumulateGaussianEcho(t, delays, amps, tau)
    % t      : 时间轴，行向量或列向量均可
    % delays : 每个有效面元的传播时延 t_i
    % amps   : 每个有效面元峰值回波功率 P_{ri,0}
    % tau    : 用户给定的脉宽参数
    %
    % 用户给定的归一化时间高斯功率：
    % q(t)=exp[-(4/ln2)*((t-tau/2)/(tau/2))^2]
    % 面元 i 的回波写成 P_{ri,0} q(t-t_i)。

    t = t(:).'; %转换为行向量
    Pr = zeros(size(t));%先创建一个全0的回波功率曲线

    if isempty(delays)
        return;
    end

    delays = delays(:);  %转为列向量
    amps = amps(:);

    % 为了避免一次性建立 “有效面元数 × 时间点数” 的超大矩阵，采用分块累加。
    chunkSize = 1000;  %每次只计算1000个有效面元
    n = numel(delays); %有效面元的总数量
    for i1 = 1:chunkSize:n
        i2 = min(i1 + chunkSize - 1, n);
        d = delays(i1:i2);
        a = amps(i1:i2);%峰值功率

        % 每一行对应一个面元在整个时间轴上的高斯回波。
        % bsxfun(@minus, t, d) 的作用是将数组 t 和数组 d 进行对齐后，执行逐元素的减法运算。
        arg = bsxfun(@minus, t, d) - tau/2;
        q = exp(-(4/log(2)) * (arg/(tau/2)).^2);

        Pr = Pr + sum(bsxfun(@times, a, q), 1);
    end
end

%% =============================================================
%  可选：固定深度水下返回工程近似模型
% =============================================================
function PrWater = simulateWaterReturn(t, R, cosI, rhoSurface, Pri0Surface, valid, p)
    % 这个模块是可选扩展，默认关闭。
    % 目的：把“进入海水后在固定深度 h 处发生等效后向散射/反射，并近似原路返回”的水下返回叠加进去。
    % rhoSurface气-海界面的 Fresnel 反射率，也就是海面反射掉的比例。
    % Pri0Surface为峰值回波功率，valid为有效面元矩阵
    % 简化处理：
    %   1. 入水透射率 T_aw = 1 - rhoSurface；
    %   2. 下行和上行水中距离近似相等；
    %   3. 水中往返衰减 exp[-c(l_down+l_up)]；
    %   4. 水中光速为 c0/nWater，因此水中传播时延乘 nWater/c0。

    PrWater = zeros(size(t));
    if ~any(valid(:))
        return;
    end

    % Snell 折射，求水中折射角 cosT。
    n1 = p.nAir;
    n2 = p.nWater;
    etaRel = n1/n2;
    sinT2 = etaRel^2 .* max(0, 1 - cosI.^2);
    cosT = sqrt(max(0, 1 - sinT2));

    lDown = p.waterDepth ./ max(cosT, eps);
    lUp = lDown;
    waterPath = lDown + lUp;

    T_aw = 1 - rhoSurface;

    % 这里用 Pri0Surface 反推同量级的入射几何项，得到一个工程近似的水下返回峰值。
    % 若要更精确，应单独根据透射入海功率、出水透射率和接收视场重新计算。
    ampWater = Pri0Surface .* T_aw .* p.waterRho .* exp(-p.waterC .* waterPath);
    ampWater(~valid) = 0;  %只有前面已经满足照明、正面入射、视场、距离等条件的面元，才允许产生水下返回贡献。

    delayWater = 2*R/p.c0 + p.nWater .* waterPath / p.c0;

    PrWater = accumulateGaussianEcho(t, delayWater(valid), ampWater(valid), p.tau);
end

%% =============================================================
%  半高宽 FWHM
% =============================================================
function fwhm = calcFWHM(t, y)
    y = y(:).';
    t = t(:).';

    ymax = max(y);
    if ymax <= 0 || ~isfinite(ymax)
        fwhm = 0;
        return;
    end

    half = 0.5 * ymax;
    idx = find(y >= half);

    if isempty(idx)
        fwhm = 0;
    else
        fwhm = t(idx(end)) - t(idx(1));
    end
end

%% =============================================================
%  汇总表
% =============================================================
function T = makeSummaryTable(result)
    nU = numel(result.windSpeeds);
    nA = numel(result.detectAnglesDeg);

    U_col = zeros(nU*nA, 1);
    theta_col = zeros(nU*nA, 1);
    Hs_col = zeros(nU*nA, 1);
    Ppeak_col = zeros(nU*nA, 1);
    Energy_col = zeros(nU*nA, 1);
    FWHM_ns_col = zeros(nU*nA, 1);
    Neff_col = zeros(nU*nA, 1);

    row = 0;
    for iu = 1:nU
        for ia = 1:nA
            row = row + 1;
            U_col(row) = result.windSpeeds(iu);
            theta_col(row) = result.detectAnglesDeg(ia);
            Hs_col(row) = result.hsVector(iu);
            Ppeak_col(row) = result.peakMatrix(iu, ia);
            Energy_col(row) = result.energyMatrix(iu, ia);
            FWHM_ns_col(row) = result.fwhmMatrix(iu, ia) * 1e9;
            Neff_col(row) = result.neffMatrix(iu, ia);
        end
    end

    T = table(U_col, theta_col, Hs_col, Ppeak_col, Energy_col, FWHM_ns_col, Neff_col, ...
        'VariableNames', {'WindSpeed_mps', 'DetectAngle_deg', 'Hs_m', 'Ppeak_W', 'Energy_J', 'FWHM_ns', 'Neff'});
end

%% =============================================================
%  绘制不同时域回波曲线
% =============================================================
function plotEchoWaveforms(result)
    p = result.p;
    t_ns = result.timeAxis * 1e9;

    for iu = 1:numel(result.windSpeeds)
        U = result.windSpeeds(iu);

        figure('Name', sprintf('Echo waveform U=%.1f m/s', U), 'Color', 'w');
        hold on;
        grid on;
        box on;

        for ia = 1:numel(result.detectAnglesDeg)
            thetaD = result.detectAnglesDeg(ia);
            Pr = result.case(iu, ia).PrTotal;

            if p.plotNormalizedWaveform
                if max(Pr) > 0
                    plot(t_ns, Pr/max(Pr), 'LineWidth', 1.6);
                else
                    plot(t_ns, Pr, 'LineWidth', 1.6);
                end
                ylabel('归一化回波功率', 'FontName', 'SimSun', 'FontSize', 12);
            else
                plot(t_ns, Pr, 'LineWidth', 1.6);
                ylabel('回波功率 / W', 'FontName', 'SimSun', 'FontSize', 12);
            end
        end

        xlabel('时间 / ns', 'FontName', 'SimSun', 'FontSize', 12);
        set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);

        legendText = cell(1, numel(result.detectAnglesDeg));
        for ia = 1:numel(result.detectAnglesDeg)
            legendText{ia} = sprintf('\\theta_d = %g°', result.detectAnglesDeg(ia));
        end
        legend(legendText, 'Location', 'northeastoutside', 'FontName', 'Times New Roman', 'FontSize', 10);

        title(sprintf('不同探测倾角下的激光回波功率，风速 U = %.1f m/s', U), ...
              'FontName', 'SimSun', 'FontSize', 13);
        hold off;
    end
end

%% =============================================================
%  绘制峰值、能量、半高宽和热力图
% =============================================================
function plotEchoMetrics(result)
    theta = result.detectAnglesDeg;
    U = result.windSpeeds;

    % 1. 峰值功率随探测倾角变化
    figure('Name', 'Peak echo power versus detect angle', 'Color', 'w');
    hold on; grid on; box on;
    for iu = 1:numel(U)
        plot(theta, result.peakMatrix(iu, :), '-o', 'LineWidth', 1.6);
    end
    xlabel('探测倾角 / deg', 'FontName', 'SimSun', 'FontSize', 12);
    ylabel('峰值回波功率 / W', 'FontName', 'SimSun', 'FontSize', 12);
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    legend(makeWindLegend(U), 'Location', 'northeastoutside', 'FontName', 'Times New Roman', 'FontSize', 10);
    title('峰值回波功率随探测倾角变化', 'FontName', 'SimSun', 'FontSize', 13);
    hold off;

    % 2. 积分能量随探测倾角变化
    figure('Name', 'Echo energy versus detect angle', 'Color', 'w');
    hold on; grid on; box on;
    for iu = 1:numel(U)
        plot(theta, result.energyMatrix(iu, :), '-o', 'LineWidth', 1.6);
    end
    xlabel('探测倾角 / deg', 'FontName', 'SimSun', 'FontSize', 12);
    ylabel('积分回波能量 / J', 'FontName', 'SimSun', 'FontSize', 12);
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    legend(makeWindLegend(U), 'Location', 'northeastoutside', 'FontName', 'Times New Roman', 'FontSize', 10);
    title('积分回波能量随探测倾角变化', 'FontName', 'SimSun', 'FontSize', 13);
    hold off;

    % 3. 半高宽随探测倾角变化
    figure('Name', 'FWHM versus detect angle', 'Color', 'w');
    hold on; grid on; box on;
    for iu = 1:numel(U)
        plot(theta, result.fwhmMatrix(iu, :) * 1e9, '-o', 'LineWidth', 1.6);
    end
    xlabel('探测倾角 / deg', 'FontName', 'SimSun', 'FontSize', 12);
    ylabel('半高宽 / ns', 'FontName', 'SimSun', 'FontSize', 12);
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    legend(makeWindLegend(U), 'Location', 'northeastoutside', 'FontName', 'Times New Roman', 'FontSize', 10);
    title('回波脉冲半高宽随探测倾角变化', 'FontName', 'SimSun', 'FontSize', 13);
    hold off;

    % 4. 峰值功率热力图：横轴探测倾角，纵轴风速
    figure('Name', 'Peak echo power heatmap', 'Color', 'w');
    imagesc(theta, U, result.peakMatrix);
    set(gca, 'YDir', 'normal');
    xlabel('探测倾角 / deg', 'FontName', 'SimSun', 'FontSize', 12);
    ylabel('风速 / (m/s)', 'FontName', 'SimSun', 'FontSize', 12);
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    cb = colorbar;
    cb.Label.String = '峰值回波功率 / W';
    cb.Label.FontName = 'SimSun';
    title('不同风速和探测倾角下的峰值回波功率热力图', 'FontName', 'SimSun', 'FontSize', 13);
end

function legendText = makeWindLegend(U)
    legendText = cell(1, numel(U));
    for i = 1:numel(U)
        legendText{i} = sprintf('U = %g m/s', U(i));
    end
end

%% =============================================================
%  工具函数
% =============================================================
function a = deg2radLocal(d)
    a = d * pi / 180;
end

function ang = wrapToPiLocal(ang)
    ang = mod(ang + pi, 2*pi) - pi;
end

