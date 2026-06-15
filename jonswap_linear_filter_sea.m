function [eta, X, Y, info] = jonswap_linear_filter_sea(params)
%JONSWAP_LINEAR_FILTER_SEA  基于 JONSWAP-SWOP 谱的线性滤波法海面建模
%
% 使用示例：
%   params.U = 10;              % 风速，m/s
%   params.fetch = 10e3;        % 风区长度，m，例如 10 km
%   params.Nx = 128;            % x 方向网格数
%   params.Ny = 128;            % y 方向网格数
%   params.dx = 1;              % x 方向网格间距，m
%   params.dy = 1;              % y 方向网格间距，m
%   params.windDirDeg = 45;     % 主风向/主传播方向，deg，0 表示 +x 方向
%   params.seed = 1;            % 随机种子
%   params.targetHs = [];       % 可选：指定有效波高 Hs，m；空值表示不额外缩放
%   params.doPlot = true;       % 是否画图
%   [eta, X, Y, info] = jonswap_linear_filter_sea(params);
%
% 输出：
%   eta  : 海面高度矩阵，大小 Ny × Nx，单位 m
%   X,Y  : 网格坐标，单位 m
%   info : 谱参数、波高统计、法向量等信息
%
% 说明：
%   该程序采用“白噪声复幅值 + JONSWAP-SWOP 频域滤波 + IFFT”的思路，
%   对应论文中线性滤波法的核心公式：H(kx,ky)=Ar*sqrt(S(kx,ky))。
%   为了把一维频率谱 S(omega) 转成二维波数谱 S(kx,ky)，默认加入深水
%   色散关系 omega=sqrt(g*k) 的雅可比变换项 dω/dk/k。

    if nargin < 1 || isempty(params)
        params = struct();
    end
    p = fill_defaults(params);

    if ~isempty(p.seed)
        rng(p.seed);
    end

    % -------------------- 1. 空间网格 --------------------
    x = ((0:p.Nx-1) - floor(p.Nx/2)) * p.dx;
    y = ((0:p.Ny-1) - floor(p.Ny/2)) * p.dy;
    [X, Y] = meshgrid(x, y);

    Lx = p.Nx * p.dx;
    Ly = p.Ny * p.dy;
    dkx = 2*pi / Lx;
    dky = 2*pi / Ly;

    % FFT 顺序下的离散波数
    kx = fft_wavenumbers(p.Nx, p.dx);
    ky = fft_wavenumbers(p.Ny, p.dy);
    [KX, KY] = meshgrid(kx, ky);
    K = sqrt(KX.^2 + KY.^2);

    % 深水色散关系 omega^2 = g*k
    omega = sqrt(p.g * K);

    % -------------------- 2. JONSWAP 频率谱 --------------------
    [S_omega, alpha, omega_p] = jonswap_spectrum(omega, p.U, p.fetch, p.g, p.gamma);

    % -------------------- 3. SWOP 方向扩展函数 --------------------
    theta = wrap_to_pi_local(atan2(KY, KX) - deg2rad_local(p.windDirDeg));
    D = swop_direction(theta, omega, omega_p, p.normalizeD);

    % -------------------- 4. 一维频率谱转二维波数谱 --------------------
    S2D = zeros(size(K));
    valid = K > 0 & omega > 0 & isfinite(S_omega) & isfinite(D);

    if p.useJacobian
        % 能量守恒：S(omega,theta)domega dtheta = S(kx,ky)dkx dky
        % 深水波：domega/dk = g/(2omega)，且 dkx dky = k dk dtheta
        domega_dk = p.g ./ (2 * omega(valid));
        S2D(valid) = S_omega(valid) .* D(valid) .* domega_dk ./ K(valid);
    else
        % 简化写法
        S2D(valid) = S_omega(valid) .* D(valid);
    end
    S2D(~isfinite(S2D)) = 0;
    S2D(S2D < 0) = 0;
    S2D(1,1) = 0;   % 去掉直流分量

    % 为得到实值海面，高度谱需要满足 H(-k)=conj(H(k))。
    % 这里对谱密度做对称化，保留主风向对应的海浪条纹方向。
    S2D = make_symmetric_spectrum(S2D);

    % -------------------- 5. 频域随机滤波并 IFFT --------------------
    deltaKArea = dkx * dky;
    amp = sqrt(S2D * deltaKArea);
    H = hermitian_random_field(amp);

    eta = real(ifft2(H)) * p.Nx * p.Ny;
    eta = fftshift(eta);       % 只为显示时让坐标中心位于图中央
    eta = eta - mean(eta(:));

    % 让离散海面的方差与谱积分 m0 对应
    m0 = sum(S2D(:), 'all') * deltaKArea;
    targetStd = sqrt(max(m0, 0));
    rawStd = std(eta(:));
    if rawStd > eps && targetStd > 0
        eta = eta * (targetStd / rawStd);
    end

    % 可选：按指定有效波高 Hs 缩放。有效波高常近似 Hs = 4*std(eta)。
    if ~isempty(p.targetHs) && isnumeric(p.targetHs) && p.targetHs > 0
        currentHs = 4 * std(eta(:));
        if currentHs > eps
            eta = eta * (p.targetHs / currentHs);
        end
    end

    % -------------------- 6. 计算坡度和面元法向量，便于后续激光反射 --------------------
    [eta_y, eta_x] = gradient(eta, p.dy, p.dx);
    nx = -eta_x;
    ny = -eta_y;
    nz = ones(size(eta));
    n_norm = sqrt(nx.^2 + ny.^2 + nz.^2);
    nx = nx ./ n_norm;
    ny = ny ./ n_norm;
    nz = nz ./ n_norm;

    % -------------------- 7. 输出统计信息 --------------------
    info = struct();
    info.U = p.U;
    info.fetch = p.fetch;
    info.gamma = p.gamma;
    info.alpha = alpha;
    info.omega_p = omega_p;
    info.peakPeriod = 2*pi / omega_p;
    info.Lx = Lx;
    info.Ly = Ly;
    info.dkx = dkx;
    info.dky = dky;
    info.S2D = fftshift(S2D);
    info.KX = fftshift(KX);
    info.KY = fftshift(KY);
    info.K = fftshift(K);
    info.omega = fftshift(omega);
    info.meanHeight = mean(eta(:));
    info.stdHeight = std(eta(:));
    info.Hs = 4 * std(eta(:));
    info.maxHeight = max(eta(:));
    info.minHeight = min(eta(:));
    info.peakToTrough = max(eta(:)) - min(eta(:));
    info.normalX = nx;
    info.normalY = ny;
    info.normalZ = nz;

    % -------------------- 8. 绘图 --------------------
    if p.doPlot
    fontCN = 'SimSun';              % 中文宋体
    fontEN = 'Times New Roman';     % 英文和数字

    % -------------------- 三维海面图 --------------------
    figure('Name', 'JONSWAP linear-filter sea surface');

    surf(X, Y, eta, 'EdgeColor', 'none');
    shading interp;

    xlabel('x / m', 'FontName', fontEN, 'FontSize', 12);
    ylabel('y / m', 'FontName', fontEN, 'FontSize', 12);
    zlabel('\eta / m', 'FontName', fontEN, 'FontSize', 12);

    title(sprintf('JONSWAP线性滤波法海面：U=%.1f m/s，网格=%d×%d，dx=%.2f m，dy=%.2f m', ...
        p.U, p.Nx, p.Ny, p.dx, p.dy), ...
        'FontName', fontCN, 'FontSize', 13);

    set(gca, 'FontName', fontEN, 'FontSize', 11);   % 坐标轴刻度数字
    axis tight;
    view(45, 30);

    cb = colorbar;
    set(cb, 'FontName', fontEN, 'FontSize', 11);

    % -------------------- 二维海面高度图 --------------------
    figure('Name', 'Sea surface height map');

    imagesc(x, y, eta);
    set(gca, 'YDir', 'normal');
    axis image;

    xlabel('x / m', 'FontName', fontEN, 'FontSize', 12);
    ylabel('y / m', 'FontName', fontEN, 'FontSize', 12);

    title('海面高度二维图', ...
        'FontName', fontCN, 'FontSize', 13);

    set(gca, 'FontName', fontEN, 'FontSize', 11);   % 坐标轴刻度数字

    cb = colorbar;
    set(cb, 'FontName', fontEN, 'FontSize', 11);
   end
    
end

% ========================================================================
%                              子函数
% ========================================================================
function p = fill_defaults(params)
    p.U = 10;              % m/s
    p.fetch = 10e3;        % m
    p.gamma = 3.3;
    p.g = 9.8;             % m/s^2
    p.Nx = 128;
    p.Ny = 128;
    p.dx = 1;
    p.dy = 1;
    p.windDirDeg = 45;
    p.seed = 1;
    p.targetHs = [];
    p.normalizeD = true;
    p.useJacobian = true;
    p.doPlot = true;

    names = fieldnames(params);
    for i = 1:numel(names)
        p.(names{i}) = params.(names{i});
    end

    p.Nx = round(p.Nx);
    p.Ny = round(p.Ny);
    if p.Nx < 8 || p.Ny < 8
        error('Nx 和 Ny 建议至少大于等于 8。');
    end
    if p.dx <= 0 || p.dy <= 0
        error('dx 和 dy 必须为正数。');
    end
    if p.U <= 0 || p.fetch <= 0
        error('风速 U 和风区长度 fetch 必须为正数。');
    end
end

function k = fft_wavenumbers(N, d)
    if mod(N, 2) == 0
        idx = [0:(N/2), (-N/2+1):-1];
    else
        idx = [0:((N-1)/2), (-(N-1)/2):-1];
    end
    k = 2*pi/(N*d) * idx;
end

function [S, alpha, omega_p] = jonswap_spectrum(omega, U, fetch, g, gammaVal)
    % JONSWAP 谱参数：Xbar = g*x/U^2
    Xbar = g * fetch / (U^2);
    alpha = 0.076 * Xbar^(-0.22);
    omega_p = 22 * (g^2 / (U * fetch))^(1/3);

    S = zeros(size(omega));
    valid = omega > 0;
    sigma = 0.07 * ones(size(omega));
    sigma(omega > omega_p) = 0.09;

    peakShape = exp(-((omega - omega_p).^2) ./ (2 * sigma.^2 * omega_p^2));
    S(valid) = alpha * g^2 ./ (omega(valid).^5) .* ...
        exp(-5/4 * (omega_p ./ omega(valid)).^4) .* ...
        gammaVal .^ peakShape(valid);
    S(~isfinite(S)) = 0;
end

function D = swop_direction(theta, omega, omega_p, normalizeD)
    % SWOP 方向扩展函数：D = C * [1/2 + p cos(2theta) + q cos(4theta)]
    % 论文形式中 C=1/pi。若 normalizeD=true，则用 C=2/pi，使常数项
    % 在 [-pi/2, pi/2] 上积分约为 1，更便于保持谱能量。
    pcoef = 0.5 + 0.82 * exp(-0.5 * (omega ./ omega_p).^4);
    qcoef = 0.32 * exp(-0.5 * (omega ./ omega_p).^4);

    if normalizeD
        C = 2/pi;
    else
        C = 1/pi;
    end

    D = zeros(size(theta));
    inside = abs(theta) <= pi/2;
    D(inside) = C * (0.5 + pcoef(inside).*cos(2*theta(inside)) + ...
        qcoef(inside).*cos(4*theta(inside)));

    % 方向谱密度不能为负，数值上做截断处理。
    D(D < 0) = 0;
    D(~isfinite(D)) = 0;
end

function A = make_symmetric_spectrum(A)
    [Ny, Nx] = size(A);
    idxX = mod(-(0:Nx-1), Nx) + 1;
    idxY = mod(-(0:Ny-1), Ny) + 1;
    Aneg = A(idxY, idxX);
    A = 0.5 * (A + Aneg);
    A(1,1) = 0;
end

function H = hermitian_random_field(amp)
    [Ny, Nx] = size(amp);
    Z = (randn(Ny, Nx) + 1i * randn(Ny, Nx)) / sqrt(2);
    H = zeros(Ny, Nx);
    visited = false(Ny, Nx);

    for iy = 1:Ny
        for ix = 1:Nx
            jy = mod(-(iy-1), Ny) + 1;
            jx = mod(-(ix-1), Nx) + 1;
            if ~visited(iy, ix) && ~visited(jy, jx)
                val = amp(iy, ix) * Z(iy, ix);
                if iy == jy && ix == jx
                    val = real(val);
                end
                H(iy, ix) = val;
                H(jy, jx) = conj(val);
                visited(iy, ix) = true;
                visited(jy, jx) = true;
            end
        end
    end
    H(1,1) = 0;
end

function a = wrap_to_pi_local(a)
    a = mod(a + pi, 2*pi) - pi;
end

function r = deg2rad_local(d)
    r = d * pi / 180;
end
